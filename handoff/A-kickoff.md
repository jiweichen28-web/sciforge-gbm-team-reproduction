# GBM-Space Fig. 1–4 复现立项单 v1

## 三个问题

1. Fig. 1d 与部位异质性。同一患者不同取样部位的恶性状态组成相差多少？在粗类和细类层次，哪些患者发生主导状态切换，哪些部位对保留同一主导状态？保留每个部位核数、状态分子及分母，以患者为证据单位。
2. 空间缺氧。坏死核心、坏死周边与假栅栏的 Hypoxic 1、Hypoxic 2 丰度如何变化？以 cellular tumor 和三病理区域间的配对差为参照，报告患者及切片覆盖，并评估 0.75/0.90 overlap、不同最小 spot 数及 exclusive/author_overlap 规则的敏感性。
3. 同一推定克隆内能否观察到多状态共存？丙以 AT10 为主，按患者、部位、文库和完整 `cell_id` 审计克隆连接，按配置比较置信阈值与状态支持。跨模态候选沿用八个预设基因，以同键的 RNA/ATAC metacell 方向一致作为候选种子，明确匹配覆盖和同部位比较的样本限制。空间克隆结果按实际切片和可连接证据报告。

## 冻结与字典

- 工作区 A，分支 `role/A`，输入基线 Git `2ec244b7106249848bbb06a350669e36278919d7`。主持人数据包 `sciforge-input-v1.1.tar.gz`，门户快照 2026-12-03，作者代码提交 `75049439e7ee24ab4c10e5a807a3cadb5bddade0`。源和快照记录见 `data/sources.tsv`、`data/manifest.tsv`。
- `python3 scripts/prepare/freeze_inputs.py --verify` 在恢复前已退出 0，共 210 项。清单 `data/frozen_inputs.tsv` 的 SHA-256 为 `d8aa00b43a5f96057acc19be3e5a4bf58ce75de1c4899eca4ed90acbbdbbcd3c`。参数为 `config/analysis.yaml` v1，依赖锁为 `requirements.lock`。
- `handoff/state-dictionary-v1.tsv` 的分类来自补表 3，覆盖按门户冻结 TSV 的实际列核对。恶性以 `cell_status=Malignant` 判定，OPCs、Undefined、CNA-associated endothelial 等按补表归入 TME。单核细类计数按字典求和到粗类。保留精确拼写，例如粗类 `AC-progenitor-like` 对应 `AC progenitor-like 1–4`。
- 97 张门户 Visium 切片覆盖 12 位患者、49 个部位、343,799 个 spots。Hypoxic 1/2 的空间列分别是 `Cell state abundances::Hypoxic 1 (cell state)` 和 `Cell state abundances::Hypoxic 2 (cell state)`，均 97/97 张且列内无缺值。生态位丰度使用独立命名空间 `Spatial niche abundances::`。八个恶性细类只在 79–93 张切片有建模列，切片 ID 和影响 spot 数见字典。
- 空间用 `section + spot_id`。保留数值零，缺列或缺测记 NA。空间粗类总量仅在所需细类齐全时求和，完整分母分析须记录因此排除的切片或 spots。部位匹配与物理切片映射分别见 `data/sample_map.tsv`、`data/physical_section_plan.tsv`。门户切片的 S14 映射有 7 张编号确认、12 张病理相容推断、6 张共享单一候选、70 张多候选、2 张缺 S14 Visium 记录。原位组学之间的同部位关联以采样区为粒度。RNA 键使用完整 `sample#barcode`。

## 分工与互审

甲产出状态字典、立项单、逐核 Fig. 1d 组成、部位配对效应和主持整合稿。乙产出空间病理映射、每患者/切片覆盖、区域效应和敏感性表。丙产出克隆连接审计、克隆-状态组成、跨模态一致性及同部位限制评估。各角色保存代码、环境、命令、带键结果、图及初稿。

甲先交字典，乙向丙传递预先约定的病理规则。各角色在各自工作区独立封存初稿，协调人再交换主分析及效应表。乙核查字典，丙独立复算假栅栏效应，甲抽查核与克隆连接。甲在首轮仅访问 A；互审时使用协调人提供的产物。共同报告记录面板、分母、患者支持数、效应、范围、反例、证据层级、文件和表键、复核人及修订记录。
