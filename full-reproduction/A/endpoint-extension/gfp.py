"""Recount published engrafted flags and audit the integrated and Fig. 5d denominators."""
import argparse
from pathlib import Path
import hashlib
import re

from anndata.io import read_elem
import pandas as pd
import zarr

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("cache", type=Path)
p.add_argument("author", type=Path)
p.add_argument("--out", type=Path, required=True)
a = p.parse_args()
a.out.mkdir(parents=True, exist_ok=True)
root = a.cache / "xenium-gbo-tables"
manifest = pd.read_csv(root / "manifest.tsv", sep="\t")
assert len(manifest) == manifest.specimen.nunique() == 40
records, organs, keys, input_rows = [], [], [], []
for row in manifest.itertuples():
    path = root / row.file
    with path.open("rb") as stream:
        assert hashlib.file_digest(stream, "sha256").hexdigest() == row.sha256
    match = re.search(r"(AT410-BRA-5-ORG-.*?)__", row.source_table)
    assert match
    batch = match[1]
    with zarr.storage.ZipStore(path, mode="r") as store:
        obs = zarr.open_group(store, mode="r")["obs"]
        frame = pd.DataFrame({k:read_elem(obs[k]) for k in ("cell_id", "ID", "engrafted", "predictions")})
    assert frame.cell_id.notna().all() and frame.cell_id.is_unique
    assert frame.engrafted.notna().all() and set(frame.engrafted.unique()) <= {False, True}
    organ = frame.loc[frame.ID.notna()].copy()
    line = row.biosample.split("-")[-1]
    day = int(row.day)
    for universe, block in [("all_table_cells", frame), ("organoid_id_present", organ),
                            ("organoid_id_and_state_present", organ.loc[organ.predictions.notna()])]:
        records.append((row.specimen,batch,line,day,universe,len(block),int(block.engrafted.sum())))
    counts = organ.groupby("ID", observed=True).engrafted.agg(total="size", positive="sum").reset_index()
    organs.append(counts.assign(batch=batch, line=line, day=day))
    keys.append(frame.assign(batch=batch, line=line, day=day))
    input_rows.append((row.specimen,batch,row.file,row.sha256,len(frame),int(frame.predictions.notna().sum())))
section = pd.DataFrame(records,columns=["specimen","batch","line","day","universe","total","positive"])
section["rate"] = section.positive / section.total
section.to_csv(a.out/"section_rates.tsv",sep="\t",index=False)
pd.DataFrame(input_rows,columns=["specimen","batch","file","sha256","table_cells","annotated_cells"]).to_csv(
    a.out/"gfp_inputs.tsv",sep="\t",index=False)
time = section.groupby(["line","day","universe"]).agg(sections=("batch","size"),total=("total","sum"),
    positive=("positive","sum"),section_mean=("rate","mean"),section_median=("rate","median")).reset_index()
time["pooled_rate"] = time.positive / time.total
time.to_csv(a.out/"time_rates.tsv",sep="\t",index=False)
organ_table = pd.concat(organs,ignore_index=True)
organ_table["rate"] = organ_table.positive/organ_table.total
organ_table.to_csv(a.out/"organoid_rates.tsv",sep="\t",index=False)

public = pd.read_csv(a.cache/"GBO_published_obs.tsv.gz",sep="\t",
                     usecols=["study","batch_category","cell_id","predictions","sample_name"])
public = public.loc[public.study.eq("xenium_GFP_data")].rename(columns={"batch_category":"batch","predictions":"integrated_state"})
qualified = public.cell_id.str.split("#", n=1, expand=True)
assert qualified[0].eq(public.batch).all() and qualified[1].notna().all()
public["publisher_cell_id"] = public.cell_id
public["cell_id"] = qualified[1]
raw = pd.concat(keys,ignore_index=True)
assert not raw.duplicated(["batch","cell_id"]).any() and not public.duplicated(["batch","cell_id"]).any()
merged = raw.merge(public.drop(columns="study"),on=["batch","cell_id"],how="outer",validate="one_to_one",indicator=True)
coverage = merged.assign(integrated=merged._merge.ne("left_only"), raw=merged._merge.ne("right_only"),
                         shared=merged._merge.eq("both"))
coverage["flagged"] = coverage.engrafted.eq(True)
coverage["shared_flagged"] = coverage.shared & coverage.flagged
coverage["shared_label_agree"] = coverage.shared & coverage.predictions.eq(coverage.integrated_state)
coverage.groupby("batch")[["integrated","raw","shared","flagged","shared_flagged","shared_label_agree"]].sum().to_csv(
    a.out/"integrated_batch_overlap.tsv",sep="\t")
figure = pd.read_csv(a.author/"data/Fig5/Fig5d.csv").set_index("sample_name").stack().rename("author_fraction")
positive = raw.loc[raw.engrafted & raw.ID.notna()].copy()
positive["sample_name"] = positive.line + ": Day " + positive.day.astype(str) + " (0.25)"
observed = positive.groupby(["sample_name","predictions"],observed=True).size().unstack(fill_value=0)
observed = observed.reindex(columns=figure.index.get_level_values(1).unique(),fill_value=0)
figure = figure.rename_axis(["sample_name","state"])
observed.to_csv(a.out/"fig5d_raw_state_counts.tsv",sep="\t")
observed = observed.div(observed.sum(axis=1),axis=0).rename_axis(columns="state").stack().rename("raw_flagged_state_fraction")
comparison = figure.to_frame().join(observed)
comparison["difference"] = comparison.raw_flagged_state_fraction-comparison.author_fraction
comparison.to_csv(a.out/"fig5d_composition_comparison.tsv",sep="\t",na_rep="NA")
