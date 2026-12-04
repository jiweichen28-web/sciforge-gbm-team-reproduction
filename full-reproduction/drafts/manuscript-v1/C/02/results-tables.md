# 正文配套分母、阈值及例外

## L01 与 L02

L01 丙方原丰度覆盖 12 人、97 片、343,799 个组织内点、13 种髓系标签，区域覆盖 ≥0.90。假栅栏区两类 TAM 各 4/4 人升高，中位差依序 +1.671、+0.954。微血管增殖中仅 AT15 两类均升高。AT10 同掩码的份额／原丰度对照来自甲方共同稿与验收索引所引乙方实审结果。[丙方逐患者分母及效应](../../../../C/communication-v1/L01_pathology_paired.tsv)

| 端点 | 实际供体 | 每供体组核数 | UMI 阳性率 |
|---|---:|---:|---:|
| Stress-response TAMs / SPP1 | 7/7 | 18–384 | 83.7%–98.7% |
| Angiogenic TAMs / SPP1 | 7/7 | 182–2,120 | 76.3%–95.8% |
| Gliosis-like / CD44 | 7/7 | 219–1,486 | 23.9%–72.4% |

AT12 的 APOE–ABCA1 两组为 557/219 核，ABCA1 为 165/219 核阳性。ADAM10–NRCAM 两组为 2/21,795 核，NRCAM 为 21,531/21,795 核阳性。两条边的来源 UMI 均为缺项。[供体、边和两端计数](../../../../C/communication-v1/L02_selected_direct_umi.tsv)

L04 先按 `donor_id × source × target × ligand_complex × receptor_complex` 一对一对账，取共同输出边；去掉 donor 维后只保留两表均在七个供体输出的键，按七份新算 `magnitude_rank` 的中位数升序选十条示例。该选择适用于示例表。[生成代码](../../../../C/communication-v1/summarize.py) · [七供体排序示例](../../../../C/communication-v1/L04_seven_donor_examples.tsv)

## K02 与 K03

| chr17 共有位点 | 位点数 | 平均折叠 BAF L1−L0 | 正／负／持平 |
|---|---:|---:|---:|
| p | 485 | +0.3615 | 472 / 7 / 6 |
| q | 2,073 | +0.0558 | 1,368 / 654 / 51 |

[位点与相位源表](../../../../C/special/K02_chr17_loci.tsv)

| K03 发布图完整切片键 | 匹配点 | 最高分 ≥0.90 |
|---|---:|---:|
| AT10-BRA-5-FO-1_2 | 3,884 | 327 |
| AT15-BRA-4-FO-C2-S27 | 8,374 | 2,156 |

[完整点分母与多个门槛](../../../../C/special/K03_dominance.tsv)

## T02 与 G05

T02 在指定单片的 4,244 个点有 17 个模块、6 个区域，102 项相关全部有定义。坏死周边对 Module 10、7 的 ρ 为 −0.431、−0.412。[区域×模块全表](../../../../C/special/T02_pathology.tsv)

| E25 直接 UMI 标记 | 主口径反向切片，省略 AT410-BRA-5-ORG-E25 前缀 |
|---|---|
| OLIG1 | 无 |
| AQP4 | D7-S63-D1 |
| HILPDA | D7-S3-A1 |
| SERPINE1 | D14-S3-A1、D7-S53-C2 |

主口径为凹包 0.05、原始 UMI。0.15 或 P95 剪尾时中位方向一致。P90 剪尾后 SERPINE1 在两种包络各仅一片可估。[逐片两包络及剪尾](../../../../C/figures-v1/gbo_marker_input.tsv)
