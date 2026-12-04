# 扩围报告｜组织证据与模型阶段

## 逐核状态、配对信号与跨队列验证

患者的主导恶性状态不同，同一患者的取样部位也可呈现不同组成。排除低核数部位后，仍有 8 位患者发生主导粗状态切换。AT13 的表观切换依赖一个仅有 16 个恶性核的部位。[患者组成、部位差异及 AT13 图](A/figures/README.md)

在患者内比较相同 metacell 的两种模态，Hypoxic 的 HILPDA 在所有患者中方向一致，Gliosis-like 的 AQP4 则有五位患者呈跨模态反向。类器官独立短训在 Parse 和 Xenium GFP 抽样中的最常见预测不同，与发布标签仅部分重合。模型结果与发布注释的证据层级及关键分母见图件附表。[采用图：RNA–ATAC v2](A/figures-v2/rna-atac/main.svg) · [GBO 独立预测组成](A/figures/gbo-predictions/main.svg) · [GBO 发布标签对账](A/figures/gbo-agreement/main.svg)

TCGA 的 NPC-OPC-like 1 与 Gliosis-hypoxia 生存差异在 Wang CPTAC 原临床终点中未复现。独立 Ivy 组织对照中，假栅栏相关缺氧标记整体升高，支持该标记与组织区域的关联。[生存与 Ivy 图](A/figures/README.md) · [病例级生存终审](review/B-survival-bb761cd.md)

RNA 逐核组成与 Visium 发布丰度在同一取样部位仍有明显差异，49 个共同部位的 Jensen–Shannon 距离中位数为 0.543。将同一 RNA 部位分别配对同部位和同患者另一 Visium 部位，12 位患者的平均距离均以同部位更小。比较以取样部位为单位，物理切片配准另行核对。[S04 组成与患者内对照](review/B-endpoints-48e2252.md)

## 类器官边缘与内部

40 片 Xenium 的发布状态径向对照中，Hypoxic 在 38/40 片偏内，Gliosis-like 在 40/40 片偏内，Proliferative 在 40/40 片偏外。E25 的 16 片 GFP 阳性细胞提供直接分子对照，HILPDA 与 AQP4 各有 15/16 片偏内，OLIG1 在 16/16 片偏外。两类读数共同支持部分缺氧和胶质相关信号偏向内部。直接 UMI 的结论限于 E25。SERPINE1 在未剪尾时有 14/16 片偏内，P90 剪尾后只有一片可估。[径向图与证据范围](review/C-figures-5fd952d.md)

## 组织病理与缺氧状态

按覆盖 ≥0.90、八区排他且患者每臂 ≥20 点，假栅栏比较只剩 AT15，全片差为 +17.41 个百分点。坏死核心在全片的点合并差为 −5.56 个百分点，患者等权差为 +27.48 个百分点，四人中三人为正。同片最近邻配对中，AT10、AT15 分别为 −0.67、−0.29 个百分点，限制在 250 µm 后两人均转正，分别为 +0.04 和 +1.96 个百分点。独立 Ivy 组织证据中，同肿瘤 CTpan 对 CT 的比较有 8 位患者，HILPDA、BNIP3L、VEGFA 和 AKAP12 均在 8/8 患者中升高，ANXA2 为 7/8。Ivy 区域尺度支持假栅栏相关组织的缺氧标记表达，无法逐区对应 Visium 的核心、周边和假栅栏。[乙阶段回执](review/B-3792f96.md) · [近邻复算](review/B-draft-c3f53c0.md) · [采用图：乙 1ffe83a 支持人数补图](incoming/B-figures-55e97aa/full-reproduction/B/figures-267db5c-v2/support.pdf) · [补图复审](review/B-support-1ffe83a.md)

在 315-plex Xenium 的同患者、同取样部位细胞类别对照中，Hypoxic 相对 AC-progenitor-like 的 HILPDA、BNIP3L 和 VEGFA 每万转录本计数率在 8/8 位患者均升高，逐一排除任一患者后，患者等权均差仍为正。Ivy 在同肿瘤 CTpan 对细胞性肿瘤的比较中也显示这三种标记均升高。Visium 则在严格病理口径下支持 AT15 假栅栏的 Hypoxic 1 发布丰度升高。三者依次提供细胞类别直接分子、解剖区表达与病理区模型丰度证据。18 个 Xenium 对象均可回查同取样部位，逐片仍缺病理空间配准，无法将上述分子差定位到假栅栏。460-plex 仅一位患者，BNIP3L 缺靶。[S11 科学复核与配准表](review/B-s11-dd618a4.md)

Visium 直接计数在 AT15 假栅栏支持 HILPDA、BNIP3L、VEGFA 和 AKAP12 升高，ANXA2 略低。坏死周边对细胞性肿瘤的 AQP4、SLC1A3 和 ALDH1L1 在四位可比患者均降低。直接计数排除零 UMI 点，六状态相对丰度另用自己的正分母；两类零分母甚少重合。[S08 直接计数及深度](review/B-endpoints-48e2252.md)

## 克隆组织证据与发布潜时投影

AT3 的 34 个共有 ROI 中，根克隆与 OPC–NPC-like、AC–gliosis–hypoxia 的相关分别为 +0.603、−0.660，末端克隆方向相反（−0.608、+0.637）。这是由公开 LCM 克隆比例、树与状态表重算的组织关联，受控 WGS 变异调用未重做。AT10 与 AT15 发布克隆图分别有 3,884 和 8,374 个点能匹配至门户坐标。AT15 单片的时间模块相关来自 4,244 点、17 列发布投影。SpaceTree 独立短训的核监督留出命中 780/910（85.7%）。与作者空间图共有的点中，最高分克隆标签一致 1,431/3,884（36.8%）。核留出衡量同切片监督预测，点级对账衡量与发布映射的重合。作者原图、完整空间克隆模型及 Cell2fate 重训另验。[丙 K/T 证据分层](review/C-11fc995.md) · [K04 短训验收](review/C-spacetree-671e1ad.md)

发布潜时表的 95,014 行按完整逐核键折合 88,495 核，重复键在核内先取中位数。在同患者、同克隆、同采样部位的 90 个双状态层中，87 层的 gliosis–hypoxia 潜时更晚，公开高多样性子集为 28/29。AT10、AT15、AT4、AT5 的支持分别为 8/8、65/66、12/12、2/4。三个反例为 AT5 at5_2 的 FO-1 和 FO-4，以及 AT15 at15_3 的 FO-D2。AT15 C2-S27 的发布投影中，Module 13 与细胞性肿瘤正相关、与坏死周边负相关。这些比较基于发布潜时与模块投影。[采用图：丙 1918ea5 潜时 v2](incoming/C-figures-5fd952d/full-reproduction/C/figures-v2/latent-time.svg) · [潜时复审](review/C-latent-1918ea5.md)

## 后续空间模型及通讯张量

空间 NMF 分两条并行验收。S03 以 12 人、97 片发布逐点丰度重拟合候选秩并对账因子。S06 以新训练的 AT14 四片联合模型后验单独重跑 NMF。模型效应及载荷待实际回执后补入。[乙补充任务](drafts/task-B-nmf.md)

AT14 的分阶段切换已在公开计数子集验证。参考与空间各 10 epoch，空间四片共 48 点，产出独立后验并接通下游 NMF。诊断 NMF 为 rank 2、10 次重启。正式新后验的候选秩全搜索和固定 rank 16 对照分别待验。32 与 10,000 次抽样的比较只适用于该诊断。正式参考在 MPS 测试出现 Pyro NaN 后继续 CPU，完整输入 S05 和全长度 S06 各自待验。[乙切换诊断](review/B-46e8716.md)

发布 Visium 髓系丰度中，血管生成型和应激反应型 TAM 在坏死周边及假栅栏均为 4/4 位可比患者升高，坏死核心方向不一致。假栅栏的一位患者仅有 4 点。独立的逐核 UMI 回查显示，两类 TAM 的 SPP1 与 Gliosis-like 的 CD44 在七位供体均检出，支持两端表达。AT12 的 APOE 和 ADAM10 缺相应直接记录，分别对应合格未输出和来源组不合格。[病理丰度与直接 UMI 复核](review/C-communication-dd248d2.md)

以 12 类髓系丰度和为分母时，乙观察到两类 TAM 在四位患者的坏死核心份额都增加。丙的 13 标签路线记录的是原发布丰度，坏死核心方向不一。即使固定乙的点集合，AT10 核心中两类 TAM 的份额增加、原丰度下降，同时髓系总丰度下降。份额变化衡量群体内部构成，组织点的原丰度变化回答各类型的投影量。[L01 同掩码对照](review/B-48e2252-l01-bridge.tsv)

Gliosis 的 36,450 条供体边与作者键全部重合。Other 的七供体对账有 792,048 条共享键、110,020 条仅在新算表输出、77,658 条仅在作者表输出。共享边的供体内秩相关为 0.998809–0.999999998。共有和独有按完整供体边键定义，缺侧的分数保留为空。[Other 逐边对账](review/C-communication-dd248d2.md) · [Gliosis 通讯图](review/C-draft-v2-ba5f775.md)

Gliosis 正式搜秩封存快照为 121/300，选秩后为 0/100。Other 输入齐备，COO 执行器通过代数和短基准复核。真实 Other 的四轮诊断与正式搜秩分别登记，Other 按共用锁排队，Gliosis 继续使用原官方执行器。[执行器复核](review/C-tensor-executor-41f40af.md)两路因子、稳定性和作者载荷的结果待完整张量回执。

## 新增公开输入与复跑

后勤包的原脚本、依赖及校验和随扩围归档。GBO 类目、Day0、三模态分片、GDC 计数和 Wang 临床表按实际依赖列入源清单。各角色计算和互审见各自回执。[源清单](public-input-sources.tsv) · [复跑附录](public-input-replay.md)

## 图件终审与独立复核

丙在 e705776 独立复画 RNA–ATAC v2，确认 AT3 标签与零线均可辨、24 行输入原样保留。GBO 两图按冻结运行回执接收。丙逐键核对 9,115 行注册与预测，确认 7,296 个查询标签均为 Unknown、1,819 个参考标签与独立公开单核注释一致，并重算查询组成和发布标签一致数。甲完成实际权重回读，丙核验的是注册与预测导出、训练历史和检查点摘要。[图件终审表](review/figures-next.tsv) · [丙独立复审回执](review/C-rereview-e705776.md)
