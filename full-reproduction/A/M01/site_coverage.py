"""Map processed metacell state coverage back to published snRNA site denominators."""
import argparse
import json
from pathlib import Path

import pandas as pd


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("coverage", type=Path)
    p.add_argument("sample_map", type=Path)
    p.add_argument("nuclei_groups", type=Path)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    sn = pd.read_csv(args.sample_map, sep="\t").query("modality == 'snRNA'")
    library = sn[["patient","library","site"]]
    assert not library.duplicated(["patient","library"]).any()
    pairs = pd.read_csv(args.coverage, sep="\t")
    matched = pairs.merge(library, on=["patient","library"], how="left",
                          validate="many_to_one", indicator=True)
    matched.to_csv(args.out/"library_join.tsv", sep="\t", index=False, na_rep="NA")
    keys = ["patient","site","state"]
    agg = matched[matched._merge.eq("both")].groupby(keys).paired_n.sum()
    nuclei = pd.read_csv(args.nuclei_groups, sep="\t").query("cell_status == 'Malignant'")
    nuclei = nuclei.rename(columns={"donor_id":"patient","site_id":"site","annotation_coarse":"state"})
    checked = nuclei[keys+["n_nuclei"]].merge(agg,on=keys,how="outer",validate="one_to_one",indicator=True)
    assert checked.n_nuclei.sum() == nuclei.n_nuclei.sum()
    assert checked.paired_n.sum() == agg.sum()
    checked.to_csv(args.out/"site_state.tsv",sep="\t",index=False,na_rep="NA")
    audit = {"metacell_pairs": int(pairs.paired_n.sum()),
             "mapped_pairs": int(agg.sum()), "rna_sites": nuclei.site.nunique(),
             "mapped_sites": checked.loc[checked.paired_n.notna(),"site"].nunique(),
             "metacell_state_groups_without_rna_nuclei": int(checked._merge.eq("right_only").sum())}
    (args.out/"audit.json").write_text(json.dumps(audit,indent=2)+"\n")
    print(json.dumps(audit))


if __name__ == "__main__":
    main()
