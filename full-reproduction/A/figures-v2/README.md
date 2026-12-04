# 甲图件 v2｜响应丙 bb5f578

RNA–ATAC 右面板的 AT3 标签移至零线下。24 行效应和分母逐字节保留。两张 GBO 图沿用 67b315d，正式组图展示五个最常见状态，G03 旧 PDF 展示六个。

补证脚本从冻结 counts 和独立 snRNA 的 obs/annotation_coarse 按完整 cell_id 重建注册输入，检查 atlas 文库。它读取重载 SCANVI 的注册标签及预测，重算查询分组组成和发布标签对账。发布预测仅参与事后对照。两段训练历史各有三个有限 epoch。

[修订 SVG](rna-atac/main.svg) · [PNG](rna-atac/main.png) · [逐键注册与预测](registered-prediction-keys.tsv.gz) · [核验脚本](check_gbo.py) · [回读日志](check-gbo.log) · [审计](../G03/short-run/audit.json) · [SCVI 历史](../G03/short-run/scvi_history.tsv) · [SCANVI 历史](../G03/short-run/scanvi_history.tsv) · [检查点指纹](../G03/short-run/checkpoints.sha256) · [独立 snRNA 源指纹](../../public-input-sources.tsv) · [补证指纹](review-evidence.sha256)

从仓库根目录复核：

```sh
d=full-reproduction/A/figures-v2
out=$(mktemp -d)
shasum -a 256 -c "$d/review-evidence.sha256"
shasum -a 256 -c full-reproduction/A/G03/short-run/checkpoints.sha256
.venv/bin/python -B "$d/render_rna_atac.py" --out "$out/rna-atac"
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 data/cache/a-g03-env/bin/python -B "$d/check_gbo.py" data/cache/a-g03-fit.WgfW2UPa/scanvi data/cache/public_sources --out "$out"
cmp "$out/registered-prediction-keys.tsv.gz" "$d/registered-prediction-keys.tsv.gz"
```
