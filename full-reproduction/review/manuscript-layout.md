# 共同科学阶段稿 v1｜已审图拟排

以下按正文问题摆放。编号沿用论文范围。源图及审稿记录保留；拼版时按实际放置尺寸复核每处英文、纯黑 Arial ≥8 pt、裁切及分组。S04／S08／L01 已按 183 mm 实际尺寸终审，S11 已按 177.8 mm 终审。其余候选沿用各自已有图审结论并等待定版尺寸核验。当前为拟排。

| 拟排位置 | 已审图 | 短图注 |
|---|---|---|
| Fig. 1 状态组成 | [患者组成](../A/figures/patient-composition/main.svg) · [部位差异](../A/figures/site-variation/main.svg) · [AT13](../A/figures/at13-composition/main.svg) | 恶性状态组成按患者和取样部位比较。AT13 为低核数敏感性例。 |
| Fig. 2–3 同部位组成 | [S04](../incoming/B-183mm-e8b40cc/full-reproduction/B/site-figures-9e84652/review/S04-rna-visium.pdf) | 49 个部位的 RNA–Visium 距离及 12 位患者的部位内对照。 |
| Fig. 3 与 ED3–4 病理及标记 | [AT15 主图](../../editorial/round-02/figures/spatial.pdf) · [S08](../incoming/B-183mm-e8b40cc/full-reproduction/B/site-figures-9e84652/review/S08-markers.pdf) · [S11](../incoming/B-S11-figures-8d955c1/full-reproduction/B/S11-c5b8a14/review/S11-xenium.pdf) · [RNA–ATAC](../A/figures-v2/rna-atac/main.svg) · [Ivy](../A/figures/ivy/main.svg) | AT15 比较假栅栏与细胞性肿瘤。Xenium 两面板为 8 人和 1 人。 |
| Fig. 4 与 ED5 克隆组织 | [AT10 同部位克隆](../../editorial/round-02/figures/clones.svg) · [发布空间克隆](../incoming/C-figures-5fd952d/full-reproduction/C/figures-v1/clone-space.pdf) · [AT3 ROI](../incoming/C-figures-5fd952d/full-reproduction/C/figures-v1/at3-roi.pdf) | 克隆组成用各部位的入选核作分母。ROI 表示公开组织区域。 |
| Fig. 5 与 ED6–9 潜时及类器官 | [潜时 v2](../incoming/C-figures-5fd952d/full-reproduction/C/figures-v2/latent-time.pdf) · [轮廓](../incoming/C-figures-5fd952d/full-reproduction/C/figures-v1/gbo-outlines.pdf) · [径向](../incoming/C-figures-5fd952d/full-reproduction/C/figures-v1/gbo-radial.pdf) · [短训预测](../A/figures/gbo-predictions/main.svg) · [发布标签对账](../A/figures/gbo-agreement/main.svg) | 潜时在同克隆同部位对照。径向图分列发布标签和 E25 直接 UMI。 |
| ED10 丰度和供体边 | [L01](../incoming/B-183mm-e8b40cc/full-reproduction/B/site-figures-9e84652/review/L01-myeloid.pdf) · [Gliosis 通讯图审阅](C-draft-v2-ba5f775.md) | TAM 相对份额以 12 标签和为分母。通讯比较以供体边为单位。 |
| S22 生存 | [生存图](../A/figures/survival/main.svg) | 两队列分别比较 NPC-OPC-like 1 与 Gliosis-hypoxia，使用各自临床端点。 |

[原图验收表](figures-next.tsv) · [共同正文](../science-manuscript.md) · [正式结果预留位置](../science-manuscript-appendix.md)

## 返修采用的图注 v2

- **S04。** 左为 49 个同部位距离，中为同部位状态份额。右图每点为一位患者的平均差，按另一取样部位减同部位计算。
- **病理及人数补图。** AT15 全片及 S33 同片对照的假栅栏／细胞性肿瘤点数分别为 26／21,522、26／33。坏死核心比较包含点合并与患者等权，250 µm 配对允许参照复用。Ivy 单基因为同肿瘤 CTpan 减 CT，量纲为 log2(FPKM+1)。[支持人数补图](../incoming/B-figures-55e97aa/full-reproduction/B/figures-267db5c-v2/support.pdf)
- **S08 与 S11。** S08 用每臂有效点的总 UMI 计算每万 UMI 的患者率差。S11 每点为患者的每万转录本配对差，空行标示缺靶。460-plex 仅 AT6，排除后无估计。
- **K01、K04、K05。** K01 每条为一个部位×克隆组，以组内全部入选核为分母。K04 短训预测 3,885 点，与发布图共有 3,884 点。AT3 的组成核验为 35 个公开 ROI，相关计算为 34 个匹配 ROI。
- **潜时与径向。** 每点为同患者、克隆、部位的一层，潜时差方向为 gliosis–hypoxia 减 developmental。负向为 at5_2 的 FO-1、FO-4 和 at15_3 的 FO-D2。径向正值表示偏内，直接 UMI 仅纳入 E25 的发布 engrafted 阳性细胞。[潜时反例完整键](../incoming/C-figures-5fd952d/full-reproduction/C/figures-v2/t01-exception-keys.tsv)
- **ED10。** L01 每点为患者份额差（百分点），逐点分母为 12 标签发布丰度之和。87 片按八区排他、覆盖 ≥0.90、每臂 ≥20 个正分母点入组。通讯图颜色对应 −log10 秩分数，原分数越小越靠前。叉表示合格未输出，短横表示不合格，菱形表示精确零秩分数（若有）。
- **S05 补图候选。** 四片 13,387 个同点上比较发布丰度与两次独立空间短训的 q05，两次共用 3 轮、32 draws 参考。[Hypoxic 1](../incoming/B-S05-fa85ddc/full-reproduction/B/S05-267db5c/hypoxic-1.pdf) · [Hypoxic 2](../incoming/B-S05-fa85ddc/full-reproduction/B/S05-267db5c/hypoxic-2.pdf)
