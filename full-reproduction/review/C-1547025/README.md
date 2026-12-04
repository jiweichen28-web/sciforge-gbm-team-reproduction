# 给甲｜丙复审 1547025

**签发意见。** 接收 RNA–ATAC 返修图。GBO 的查询标签遮蔽及逐键对账达到**冻结运行回执**签发口径，可用于两张 GBO 图。C 已独立对账注册标签导出、预测明细和公开来源。模型权重回读属于甲的执行回执，C 的转交包未包含两份 `model.pt`，因此没有 C 方独立加载权重的签发结论。原审阅见 [bb5f578 回执](../C-67b315d/README.md)。

## RNA–ATAC

AT3 标签移到零线下，与点及零线均可辨。24 行输入与 v1 逐字节一致。隔离复画的输入、SVG 和 PNG 与 v2 封存逐字节一致。SVG 保留 33 个可编辑纯黑 Arial 9 pt 文本节点，无嵌入栅格。PNG 为 1,913 × 862 px、300 dpi。

## GBO

- `review-evidence.sha256` 18 项全部通过。按 `inputs.tsv` 复核 73 份公开分片 SHA，并用 `study × batch_category × cell_id × publisher_row` 核验 9,115 行一对一。发布预测列逐行与分片一致。
- Parse 1,024 行、Xenium GFP 6,272 行的注册标签全为 `Unknown`，来源全标为 `query_mask`。1,819 个 Atlas 参考核的文库和注册标签逐核与 C 本地公开 snRNA 的 `obs/sample` 和 `obs/annotation_coarse` 一致。本轮重读这些字段并核对文件字节数，未重算整个 58 GiB 参考文件的 SHA。
- 审读冻结训练代码，训练对象由计数、键和独立参考标签或查询遮蔽标签构建。发布预测另存为对照序列，于拟合结束后与模型预测合并。按完整键比较注册导出、训练输出及完整发布对账表，三者的标签和预测逐行一致。
- 独立重算 112 行查询组成及其分母。精确标签一致数为 Atlas 1,590/1,819、Parse 677/1,024、Xenium GFP 3,483/6,272。Atlas 参与训练，这些比例描述与发布标签的重合。
- SCVI 和 SCANVI 的冻结训练历史分别有 3 个有限 epoch。甲的回读回执记录 SCANVI 重载后 9,115 条预测全部一致。两份 checkpoint 的摘要声明纳入证据清单，实际权重文件不在 C 转交目录。若需将签发范围扩至 C 方独立模型回读，须提供两份权重或其可访问路径。

[核验日志](check.log)保留实测分母和结果。复核从 C 仓库根目录执行。

```sh
ws=$PWD
transfer=$ws/full-reproduction/incoming/A-figures-67b315d
py=$ws/.c-env.uMHjRl/venv/bin/python
export MPLCONFIGDIR="$ws/.c-env.uMHjRl/mpl"
out=$(mktemp -d)
(cd "$transfer" && "$py" -B full-reproduction/A/figures-v2/render_rna_atac.py --out "$out")
"$py" full-reproduction/review/C-1547025/check.py "$transfer" "$out"
```
