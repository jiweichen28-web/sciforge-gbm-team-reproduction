# 甲方扩围图与短结论

| 图 | 短结论与图注 |
| --- | --- |
| [患者组成](patient-composition/main.svg) | 合并取样部位后，12 位患者呈现五种不同的主导恶性粗状态。各条为本患者全部入选恶性核的组成。 |
| [同患者部位差异](site-variation/main.svg) | 部位间组成差异在排除低核数部位后仍普遍可见。点为同一患者的部位对，蓝色表示两部位各有至少 100 个恶性核。低核数过滤后，8 位患者仍检出主导状态切换。 |
| [AT13 反例](at13-composition/main.svg) | FO-2 的 Hypoxic 占 50%，但只来自 16 个恶性核。两个达到 100 核的部位均由 AC-progenitor-like 主导，AT13 的切换结论依赖低核数部位。 |
| [配对 RNA–ATAC](rna-atac/main.svg) | Hypoxic 的 HILPDA 在 12 位患者的 RNA 表达和 ATAC 基因评分中均升高。Gliosis-like 的 AQP4 在 5/12 位患者呈跨模态反向。每点是患者内目标状态减其余恶性状态的均值差，两个轴使用各自发布矩阵的单位。 |
| [类器官独立预测组成](gbo-predictions/main.svg) | 固定抽样中，独立短训对 Parse 最常分配 Proliferative，对 Xenium GFP 最常分配 OPC-like。构成基于查询预测，展示合计最常见五类，其余合并。抽样与平台不同，组间差不能用于推断生物变化。 |
| [类器官发布标签对账](gbo-agreement/main.svg) | 独立短训的查询结果与发布标签仅部分重合，Parse 为 66.1%，Xenium GFP 为 55.5%。Atlas 是参与拟合的参考。发布标签用于事后对账，图中的比例为标签一致率。 |
| [生存对照](survival/main.svg) | NPC-OPC-like 1 对 Gliosis-hypoxia 的生存差异在 TCGA-CDR 中出现，Wang CPTAC 原终点未复现。曲线为队列内上四分位、仅单模块高分分组。加号记删失。 |
| [Ivy 组织验证](ivy/main.svg) | 同肿瘤 CTpan 相比 CT，五个标记的平均配对差均为正。VEGFA、HILPDA、AKAP12 和 BNIP3L 均在 8/8 个肿瘤升高，ANXA2 为 7/8。 |

## 复核附表

| 端点 | 冻结证据与分母 |
| --- | --- |
| 逐核组成 | [逐患者汇总](../../../roles/A/results/patient_summary.tsv) · [逐部位计数](../../../roles/A/results/composition.tsv) · [阈值及分母](../../../roles/A/results/support.tsv)。患者等权汇总的部位对总变差典型值为粗状态 32.78、细状态 42.61 个百分点。主导粗状态切换 9/12，过滤后 8/12。 |
| RNA–ATAC | [配对审计](../M01/output/audit.json) · [逐患者差及分母](rna-atac/input.tsv)。按完整 metacell ID 对齐，16,761 对中 9,464 对为恶性。RNA 3,192、ATAC 24,919 个唯一发布特征 ID，精确交集 3,160；方向来自发布配对矩阵，ATAC 为基因评分。 |
| GBO | [训练与标签来源](../G03/README.md) · [短训对账](gbo-agreement/input.tsv) · [完整发布注释覆盖](../G03/full-key-check/public_key_coverage.tsv)。16/8/49 批次共 9,115 细胞、5,100 特征，甲方 scVI/SCANVI 各 3 epoch。拟合使用 1,819 个 atlas 参考核，Parse 1,024、Xenium GFP 6,272 个查询训练标签遮蔽。完整发布注释 2,346,252 行单独审计。 |
| 生存 | [Wang 原终点及 GDC 替换核对](../V01/wang-original.md) · [比较分母及检验表](../V01/wang-original/logrank.tsv)。TCGA-CDR 283 例可用，Wang 发表临床 97 例可用。NPC-OPC-like 1 比较的 log-rank p 分别为 0.0401、0.4929；另一项 OPC-like 比较为 0.0923、0.8453。扩充 CPTAC 队列及论文联合队列另列。 |
| Ivy | [配对覆盖](../S10/output/paired_coverage.tsv) · [标记效应及组织分母](ivy/input.tsv) · [独立对账](../../review/B-3792f96.md)。按肿瘤等权汇总 CTpan 减 CT 的 log1p(FPKM) 差。 |

## 图件复跑

从仓库根目录运行。环境为 matplotlib 3.11.2，系统安装 Arial。每个图目录包含 SVG、300 dpi PNG 和实际输入 TSV。

```sh
d=full-reproduction/A/figures
shasum -a 256 -c "$d/sources.sha256"
shasum -a 256 -c "$d/output.sha256"
out=$(mktemp -d)
.venv/bin/python "$d/render.py" --out "$out"
```
