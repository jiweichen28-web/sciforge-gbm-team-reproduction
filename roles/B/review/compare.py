"""仅在独立结果封存后读取作者汇总，按语义键对照。"""
from pathlib import Path
import pandas as pd
import yaml

B = Path(__file__).resolve().parents[1]
ROOT = B.parents[1]
AUTHOR = ROOT / "data/cache/author_code/data"
OUT = B / "review"


def compare_fig3():
    config = yaml.safe_load((ROOT / "config/analysis.yaml").read_text())["spatial"]
    original = pd.read_csv(AUTHOR / "Fig3/Fig3a3.csv").rename(
        columns={"index": "state_name", "proportion": "author_proportion", "r": "author_r", "p": "author_p"}
    ).drop(columns="Unnamed: 0")
    original["metric"] = original.state_name.map({label: key for key, label in config["states"].items()})
    original["region"] = original.histopath_feature.map({label: key for key, label in config["regions"].items()})
    raw = pd.read_csv(B / "results/section_region_metrics.tsv.gz", sep="\t")
    raw = raw.query("threshold == 0.9 and evidence == 'relative'")
    combined = raw.groupby(["rule", "region", "metric"], as_index=False)[["count", "sum"]].sum()
    combined["B_proportion"] = combined["sum"] / combined["count"]
    result = original.merge(combined, on=["region", "metric"], how="left", validate="1:m")
    if result.B_proportion.isna().any() or len(result) != 2 * len(original):
        raise ValueError("Fig. 3 的状态或区域键未完整对齐")
    result["B_minus_author"] = result.B_proportion - result.author_proportion
    result.to_csv(OUT / "fig3_comparison.tsv", sep="\t", index=False, float_format="%.12g")


def compare_fig2():
    author = pd.read_csv(AUTHOR / "Fig2/Fig2d_network_plot.csv").drop(columns="Unnamed: 0")
    author[["left", "right"]] = pd.DataFrame(
        [sorted(pair) for pair in author[["clusterA", "clusterB"]].itertuples(index=False, name=None)],
        index=author.index)
    independent = pd.read_csv(B / "results/fig2_niche_edges.tsv", sep="\t")
    match = author.merge(independent, on=["left", "right"], how="outer", validate="1:1", indicator=True)
    match.to_csv(OUT / "fig2_edge_keys.tsv", sep="\t", index=False, na_rep="NA", float_format="%.12g")


if __name__ == "__main__":
    compare_fig3()
    compare_fig2()
