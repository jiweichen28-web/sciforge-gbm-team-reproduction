# 乙方阶段稿附录 v2

## 分工与范围

按甲 f254e53 和甲库 full-reproduction/panel-acceptance.tsv 的 B 行处理 S03–S09、S11、L01。Fig. 1 为同部位输入背景，Fig. 4–5 为跨角色衔接。其终点分别由甲和丙的逐核组成、推定克隆、潜时和类器官记录承担。参见甲库 full-reproduction/science-manuscript.md、review/C-11fc995.md、review/C-latent-1918ea5.md、review/C-figures-5fd952d.md。Ivy S10 主结果归甲，乙交独立复核 206a4cf。拟排按甲库 full-reproduction/review/figures-next.tsv，终审版、短跑复核候选和未到件图在 figures.tsv 明示。TSV 中的 B 与 A 路径均相对于各自工作区根目录。

## 分母与参数

- **S03。** 发布丰度独立搜秩为 10／12／14／16／20／25／30／40／50、种子 0–9、每次迭代上限 20,000、tol 1e−5。已验本地代码配方用 cell2location 0.1.5、sklearn 1.9.1，coordinate descent／Frobenius，alpha_W=0.01，alpha_H='same'，l1_ratio=0.5。每秩一次全局种子 0，同秩十次消耗同一个 RNG。wrapper 请求 init_1，本地实际导出 init_10。独立 seed 0 对照 alpha_W=0。载荷按各状态跨因子总和缩放，在 37 个精确键上以最大总余弦作一对一匹配。作者仓库版本 75049439e7ee24ab4c10e5a807a3cadb5bddade0 的 notebook 2.3 可定位，作者运行包版本、原始 W/H 和实际导出槽仍缺。
- **S04。** 每个部位取所有对应切片共有的恶性状态，RNA 核数与 Visium 丰度各自归一化。患者内比较对同一 RNA 部位的匹配／另一部位使用相同状态交集，Jensen–Shannon 底数 2。发布生态位距离以逐片坐标经标称 55 µm spot 直径换算，汇总有向最近邻的距离下四分位。四张 AT7 文件因坐标键冲突而排除物理距离。例如 section 和 obs_sample_name 均为 AT7-BRA-3-FO-2_3，embedded_spatial_key 为 AT7-BRA-3-FO-3_1。按 section、obs_sample_name、embedded_spatial_key 见 spatial/section_denominators.tsv。取样部位级组成使用已核部位键，此排除不改变该比较。
- **S05–S06。** S05 种子 0，32,488 核参考实训 3 轮并导出 32 draws 的 q05 签名。两个空间分支各自独立训练 3 或 35 轮，四片 13,387 点、12,338 个共同基因。训练/含导出墙钟分别为参考 838.277/969.222 秒，空间 3 轮 216.216/265.180 秒，空间 35 轮 2679.718/2730.246 秒。126.06 小时是从短跑轮速推算的 6000 轮情景估计。S06 按甲 f842f17 固定 CPU、种子 0、400 轮参考的原官方 32-draw q05 签名，四片联合 6000 轮，sample 批次、batch 3,347、lr 0.002、N_cells_per_location=30、detection_alpha=200。空间 q05 采用分位模式。论文参考为 10,000 draws，本轮在同一正式模型另导出签名对照，spatial_fit=false。进行中优化器逐步续训等价性尚未成立。
- **S07–S09。** 病理覆盖、区域排他、每臂最少点数及同片限制在表中枚举。六状态丰度和必须为正才计算 Hypoxic 1 份额。UMI 正深度判定用于直接分子率，独立于六状态分母。按每患者每臂先汇总全部分子与 UMI 后再求率。97 片共有 343,799 个组织内点，55 点全 UMI 为零，5,084 点六状态总丰度为零，两者交集 2 点，六状态缺失 0 点。每个有效核心点从同片选一个最近细胞性肿瘤参照。参照可复用，配对数按核心点数记，另列独立参照数。
- **S10–S11 与 L01。** Ivy 程序投影按每肿瘤 CT 配对，精确符号及 log1p(FPKM)。病理图 D 的单基因另用 log2(FPKM+1)，两组数值尺度独立。Xenium 按标本内成对类别计数，患者与面板内先汇总分子和总转录本，再取每万转录本差值。L01 的逐点份额按 12 状态总丰度归一化。绝对丰度、血管类别、供体边和张量须有各自分母及输入。乙方严格口径覆盖 87 片、八区排他、覆盖 ≥0.90、每臂至少 20 个髓系正分母点，核心与周边各四位患者。

## 重算入口

从 B 库根调用 data/cache/b-full-env/bin/python（Xenium 原始读表使用 b-xenium-env）。审阅复跑置于新临时目录，固定各封存提交的脚本和 SHA；历史脚本带写入工作目录的在隔离工作树运行。

| 端点 | 脚本及复跑说明（B 库路径，full-reproduction/B/ 下） |
|---|---|
| S03 | NMF/colocated-95c22c2/版本与复跑.md；全患者独立入口 NMF/publisher.py 与 NMF/search.py |
| S04/S08/L01 | site-validation/S04-S08-L01-回执.md；visium.py 与 verify.py；最终版 site-figures-9e84652/plot.py |
| S05 | S05-267db5c/reproduce.md，使用原短跑、四片冻结发布输入和 audit.py |
| S06 | AT14/S06抽样接续回执.md、probe_s06_draws.py、continue_joint_v3.py、compare_s06_draws.py；正式进程继续等到件 |
| S07/S09 | spatial/publisher_scan.py、summarize.py、core_caliper.py；figures-267db5c-v1/reproduce.md、figures-267db5c-v2/reproduce.md |
| S10/S11 | review-A-endpoints-5a817af/verify_ivy.py；verification/xenium_sections.py、site-validation/xenium.py；S11-c5b8a14/回执.md |

## 正式到件位置

| 阶段 | 甲库接口 | 当前可写证据与验收条件 |
|---|---|---|
| S03 十二人发布丰度 | full-reproduction/incoming/B-S03-formal-<提交>/ | 当前两患者 rank 16 另列。到件核验十二人、97 片、九秩各十次、稳定性、因子和原键。 |
| S06 400 轮／6000 轮主线 | full-reproduction/incoming/B-S06-formal-<提交>/ | 等原参考模型、官方 32-draw q05、四片 6000 轮、逐片有效后验和下游 NMF，均核 SHA。 |
| S06 同模型 10,000 draws | 甲正式收件目录内独立的签名对照回执 | 签名键、模型 SHA、分位数、绝对和相对差，明确 spatial_fit=false。 |
| 甲审稿反馈、乙方修订 | 独立反馈与后续版本 | 保留本版和逐处改动，采用决定由甲记录。 |

审阅快照为参考 270/400 轮。乙返修核验时记录 278/400，AT10 搜索日志到 rank 30、71 个种子文件。两项都是进度记录，十二人完成件、S06 正式四片和正式 10,000 draws 签名仍待各自回执。

## 正文配套数值表

| rank 16 对发表展示状态 | AT14 配对数／余弦中位数 | AT3 配对数／余弦中位数 |
|---|---:|---:|
| CoLocated 实际导出 init_10 | 13/16／0.928401 | 14/16／0.964903 |
| CoLocated init_1 | 13/16／0.911737 | 16/16／0.935200 |
| 独立 sklearn seed 0 | 16/16／0.976140 | 16/16／0.934803 |

AT14 和 AT3 分别用四片 13,387×89 及八片 14,589×97 矩阵，各十次 CoLocated。实际导出槽未匹配的发表因子分别为 AT14_6、AT14_11、AT14_13 和 AT3_4、AT3_15。中位数分母是实际配对数。匹配未用于挑选重启。

| S05 35 轮减发布片均值 | 原量纲差 |
|---|---:|
| Hypoxic 1 四片 | −5.04324 至 −0.12437 |
| Hypoxic 2，FO-2_2 | −0.03143 |
| Hypoxic 2，其余三片 | +0.10786 至 +0.22583 |
