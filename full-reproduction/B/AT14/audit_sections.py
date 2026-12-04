"""核对公开 H5AD 的门户键和 S14 实体切片候选。"""
from pathlib import Path

import anndata as ad
import pandas as pd

HERE = Path(__file__).resolve().parent
PUBLIC = HERE.parents[2] / "data/cache/public_sources"
workbook = PUBLIC / "41586_2026_11234_MOESM5_ESM.xlsx"
plan = pd.read_excel(workbook, sheet_name="Table S14")
plan = plan.loc[plan.tumor_id.eq("AT14") & plan.method.eq("Visium")]
records = []
for path in sorted((PUBLIC / "unpacked/visium/anndata").glob("AT14-*.h5ad")):
    a = ad.read_h5ad(path, backed="r")
    try:
        site = path.stem.rsplit("_", 1)[0]
        candidates = plan.loc[plan.section_id.str.startswith(site + "-", na=False)]
        project_name, = a.obs.sample_name.unique()
        library, = a.obs["sample"].unique()
        spatial, = a.uns["spatial"]
        assert path.stem == project_name == spatial
        assert a.obs.index.str.endswith("_" + library).all()
        use = a.obs.loc[a.obs.in_tissue.eq(1)]
        assert use.index.is_unique and not use[["array_row", "array_col"]].duplicated().any()
        records.append(dict(section=path.stem, library=library, embedded_spatial_key=spatial,
                            spots=len(use), gene_features=int(a.var.feature_types.eq("Gene Expression").sum()),
                            candidate_physical=" | ".join(candidates.section_id),
                            candidate_slide=" | ".join(candidates.slide_id),
                            physical_status="同部位多候选，未见逐片交叉键"))
    finally:
        a.file.close()
audit = pd.DataFrame(records)
assert len(audit) == 4 and audit.spots.sum() == 13387
audit.to_csv(HERE / "input_sections.tsv", sep="\t", index=False)
