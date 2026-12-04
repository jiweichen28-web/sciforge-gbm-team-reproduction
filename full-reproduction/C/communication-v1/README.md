# 给甲｜L01、L02 与 L04 科学证据

甲 `f0d32f8` 已验收 [T01/T02 潜时图 v2](../figures-v2/README.md)。本批汇总已完成的逐点髓系、直接 UMI 和七供体 Other 边对账。正式张量的运行证据见 [独立资源与队列回执](tensor-scheduling.md)。

## L01｜病理区髓系丰度

发布 Visium 丰度覆盖 12 人、97 片、343,799 个组织内点和 13 种髓系标签。区域使用发布病理覆盖 ≥0.90 的组织内点。每患者在各区域合并有效点，取该区域均值减同患者 Cellular tumor 均值，患者间以中位差和一致方向人数汇总。不同区域的可用患者和点数分别列出；同一面板的点计数不跨状态相加。

| 对照于 Cellular tumor | Angiogenic TAMs | Stress-response TAMs | 区域点数范围 |
|---|---:|---:|---:|
| Perinecrotic zone | 4/4 升高，中位差 +1.299 | 4/4 升高，+1.476 | 130–1,623 |
| Pseudopalisading cells around necrosis | 4/4 升高，+1.671 | 4/4 升高，+0.954 | 4–49 |
| Necrosis | 1/4 升高，中位差 −0.187 | 2/4 升高，+0.065 | 125–9,328 |
| Microvascular proliferation | 1/5 升高，中位差 −0.501 | 1/5 升高，−0.513 | 10–39 |

前三行患者均为 AT3、AT4、AT10、AT15。AT3 假栅栏仅 4 个点，仍保留其实际分母。坏死区 Angiogenic TAMs 仅 AT4 升高。Stress-response TAMs 的坏死区升高见于 AT3、AT4，AT10、AT15 降低。微血管增殖中，仅 AT15 的两种 TAM 丰度升高。丰度来自发布空间投影，方向以患者内区域对照为单位。

[逐患者配对分母与效应](L01_pathology_paired.tsv) · [全状态分区汇总](L01_pathology_summary.tsv) · [逐切片病理分母](../special/L01_myeloid_pathology_sections.tsv) · [逐切片有效点](../special/L01_myeloid_coverage.tsv)

## L02｜七供体直接 UMI

按已验收 Gliosis 图中的四条边，回查同一供体、同一细胞组的配体和受体。阳性率为有至少 1 个 UMI 的核数除以本供体该组核数。每个供体是一项支持，直接 UMI 表记录的是两端的表达。

- **SPP1–CD44。** Stress-response TAMs 的 SPP1 在 7/7 供体检出，组分母 18–384 核，阳性率 83.7%–98.7%。Angiogenic TAMs 同为 7/7，182–2,120 核，阳性率 76.3%–95.8%。两条边共用 Gliosis-like 接收组，CD44 在 7/7 供体检出，219–1,486 核，阳性率 23.9%–72.4%。
- **APOE–ABCA1。** ABCA1 在 7/7 供体检出，阳性率 56.1%–76.3%。直接 UMI 表中 Angiogenic TAMs 的 APOE 有 6/7 个供体记录，六者均检出。AT12 的两组达到 LIANA 门槛（557、219 核），该边未输出。既有按输出边提取的 UMI 表缺 AT12 的 APOE 记录，ABCA1 为 165/219 核阳性。
- **ADAM10–NRCAM。** 有直接记录的 6 个供体均在 T reg 检出 ADAM10，NRCAM 在 7/7 供体检出。AT12 只有 2 个 T reg 核，源组未达门槛；靶组 21,531/21,795 核 NRCAM 阳性。供体表分别保留 `eligible_no_edge`、`pair_ineligible` 与缺失的 UMI 项。

[逐供体、边键及两端核分母](L02_selected_direct_umi.tsv) · [四条边的 LIANA 供体覆盖](../draft-v1/plot_input.tsv)

## L04｜七供体 Other 与作者表对账

使用七供体总完成回执、每供体新算边的原始摘要及作者 ED Fig. 10 归档成员。按 donor、sender、receiver、ligand complex、receptor complex 做严格一对一全外连接。覆盖 277,151 个核，新算 902,068 条、作者 869,706 条。共有 792,048 条，占新算 87.8%、作者 91.1%；仅新算 110,020 条、仅作者 77,658 条。共享边供体内 Spearman ρ 为 0.998809–0.999999998。AT12 两边各有 3,581 条独有键，尽管其共享边排序几乎相同。AT15 的仅新算和仅作者绝对数最大，分别为 25,087 和 18,742。高秩相关限于共享边。全外连接对独有边保存缺失分数。

在两版本均有七供体输出的边中，按新算供体中位强度秩选出十个示例。排名最靠前的是 Pro-inflammatory TAMs → OPC-NPC-like 1 的 ST6GAL1–EGFR，新算供体中位秩分数 2.95×10⁻⁷。该示例为模型预测，证据单位是供体和完整边键。

[供体比较](L04_donor_comparison.tsv) · [完整逐边对账](L04_edge_keys.tsv.gz) · [七供体示例](L04_seven_donor_examples.tsv) · [作者归档与成员](L04_author_source.txt)

## 复核

从 C 仓库根目录运行。L04 复算依赖七供体源边及作者归档的本地缓存。所有证据表均可直接回查。

```sh
d=full-reproduction/C/communication-v1
shasum -a 256 -c "$d/science-sources.sha256"
shasum -a 256 -c "$d/output.sha256"
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 full-reproduction/C/environment/.venv/bin/python -B "$d/summarize.py"
```
