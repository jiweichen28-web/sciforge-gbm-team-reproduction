# 丙扩围图件 v1 复画

甲的派图原件为 `full-reproduction/incoming/figures-267db5c-C.md`（26739f738a2ec474fb92b2e339206139a5466225271be6248b5f35ca4fba766f），Gliosis v2 验收原件同目录下 `review-267db5c-C.md`（8312cb20521935e5a929e6eda80b4ffeee6f20c93cd179e3745f5cb4173a8f04）。两件均来自 `267db5c`。

从仓库根目录复画。首次使用其他工作区时，安装 Matplotlib 3.11.2、pandas 3.1.2、NumPy 2.5.5、Pillow 13.0.0、Arial 和 Poppler。PDF 内嵌 Arial，编辑 SVG 的机器须可访问 Arial。印刷使用 183 mm 宽，此时最小文字为 8.5 pt。

```sh
figure_dir=full-reproduction/C/figures-v1
plot_python=.c-env.uMHjRl/venv/bin/python
export MPLCONFIGDIR="$PWD/.c-env.uMHjRl/mpl"
shasum -a 256 -c "$figure_dir/sources.sha256"
shasum -a 256 -c "$figure_dir/output.sha256"
replay_dir=$(mktemp -d)
"$plot_python" "$figure_dir/plot.py" --output "$replay_dir"
for plot in gbo-outlines gbo-radial clone-space at3-roi latent-time; do
  for format in svg pdf png; do
    cmp "$figure_dir/$plot.$format" "$replay_dir/$plot.$format" || exit 1
  done
done
"$plot_python" "$figure_dir/verify.py"
```

五组图已按 183 mm 版宽预览检查。独立复画的 15 份 SVG、PDF、PNG 与交件逐字节一致。各 SVG/PDF 均无栅格对象，保留可编辑文字及矢量色标。PNG 为 300 dpi，详细回执见 [verification.tsv](verification.tsv)。

## 输入和键

| 图 | 冻结出图输入与关联键 |
|---|---|
| G04 轮廓 | `gbo_outline_input.tsv.gz`，按 specimen × organoid × ratio × vertex 绘制。 |
| G04/G05 径向 | `gbo_state_input.tsv` 按 specimen × GFP × ratio × state。 `gbo_marker_input.tsv` 按 specimen × gene × ratio × UMI quantile。原始逐器官分析及 40 份逐切片细胞键的 SHA-256 在 `../gbo/G05_marker_radial_all.tsv` 与 `../gbo/G04_G05_manifest_verification.tsv`。 |
| K03/K04 克隆 | `../special/K03_*.tsv.gz` 的发布点及 `../spacetree/spot_predictions.tsv`，后者通过完整 spot_id 与 `k04_coordinates.tsv` 一对一连接。 |
| K05 AT3 ROI | `../special/K05_parent_vector.tsv` 和 `K05_roi_correlations.tsv`，按发布克隆索引。 `K05_lcm_roi.tsv` 保留 35 个组织 ROI 的分母。 |
| T01/T02 潜时 | T01 用 `t01_unique_nuclear_site.tsv`，每患者、克隆和采样部位以唯一核键计数。T02 用 `../special/T02_pathology.tsv`，完整切片键及 17 列在 `T02_AT15-BRA-4-FO-C2-S27_module_keys.tsv.gz`。 |

若需重建出图输入，从相同的经核验公开缓存运行以下命令。GBO 的 `verified-sections/<specimen>/cells.tsv.gz` 及 K04 门户 H5AD 保存在本地输入缓存。AT10 H5AD 的 SHA-256 为 `b034b622e1c5533d88d39730c789ab19139d86cb95867f4df6b44cff41d0d6e6`。全量细胞键保留在本地输入缓存，GBO 脚本逐片核对 40 个 SHA。归档 ZIP 与成员信息见 `data/cache/public_sources/xenium-gbo-tables/manifest.tsv` 及相邻 JSON。出图直接使用冻结 TSV 和现有版本库源表。

```sh
full-reproduction/C/gbo/.venv/bin/python "$figure_dir/build_gbo.py"
"$plot_python" "$figure_dir/extract_k04.py"
"$plot_python" "$figure_dir/build_t01.py"
```
