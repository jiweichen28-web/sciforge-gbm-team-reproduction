# 甲｜公开端点追加复算

## S02 / S12｜整数 UMI 与公开基因程序

将 Table S5 各细状态的发布 top 10 上调基因按轴取并集。发育轴合并四个 OPC/NPC 粗状态的细状态列表；胶质轴合并 Gliosis-like 与 AC-gliosis-like；缺氧轴合并 Hypoxic 1/2。三轴分别为 80、34、19 个唯一基因。分别运行保留、去除轴间交叠的基因集。Table S10 的模块 2、7、11 为另一套发布程序，单列对照。轴并集和分数为本复算定义。S5 来自同一来源的已发布状态，因而是表达层对账。

从 S02 冻结 raw/X 整数 pseudobulk 出发，以全基因 UMI 作分母，对各基因每百万 UMI 取 log1p 后等权平均。同符号列先合计。每位患者与同一患者其余恶性状态比较；同部位层另用同一部位其余恶性状态作对照。7,200 条对照带核数、UMI 与效应；附按患者汇总的同部位中位数及[八标记直接 UMI](../S12/output/site_marker_effects.tsv)。

- NPC-neuronal-like 的 S5 发育程序在 12/12 患者、47/57 同部位对照升高；去交叠后为 12/12、50/57。合并程序并未覆盖所有发育状态的方向，OPC-NPC-like 患者层仅 3/12 正向。
- AC-gliosis-like 的胶质程序在 12/12 患者、44/54 同部位升高；Hypoxic 的缺氧程序在 12/12、52/56 升高。两项去交叠后仍支持。
- 胶质和缺氧列表共享 7 个基因（Jaccard 0.152）。Gliosis-like 的缺氧程序从 12/12 患者、40/54 同部位正向，降为 9/12、37/54；AC-gliosis-like 的缺氧程序改用独占基因后，部位中位效应从 +0.151 转为 −0.069。交叠部分解释跨轴信号，仍有残余的共同表达。横断面聚合不能区分同核共表达、状态混合或转变方向。

[程序成员](program_members.tsv) · [交叠](program_overlap.tsv) · [基因覆盖](program_coverage.tsv) · [UMI 对照](umi_program_effects.tsv.gz) · [方向汇总](umi_summary.tsv) · [同部位按患者汇总](site_within_patient.tsv)

## S10｜外部组织程序对照

GSE107559 解剖区与同肿瘤 CT 配对，共 10 个肿瘤覆盖至少一种非 CT 区域；CTpan 对 CT 的分母为 8。逐样本对可用符号的 log1p(FPKM) 取基因均值，先在肿瘤内按区平均，再作差。同符号 FPKM 在变换前合计。CTpan 中 S5 缺氧程序在 8/8 增高，发育在 0/8 增高。胶质全列表为 4/8，去交叠为 0/8。S10 Gliosis-hypoxia 匹配 74/83 个基因，在 8/8 增高；两个发育模块均为 0/8。Ivy 验收限于公开列表的外部组织投影。论文以 Ivy 解剖分类标注 Visium；发布材料未确认存在可逐项对账的作者 Ivy 程序评分对象。受控原始层及作者模型对象缺项不支持逐读段、模型重训或原图分值一致的主张。

[逐肿瘤程序效应](ivy_program_effects.tsv) · [区域汇总](ivy_summary.tsv) · [既有直接标记](../S10/output/gene_effects.tsv.gz)

## G01｜40 片阳性率与 Fig. 5d

按 BioStudies 清单逐片校验并直接读取 Zarr obs，核验完整切片键、唯一 cell_id 与非缺失布尔 engrafted。915,398 行全部有器官 ID 和状态，52,940 行为阳性。分母为 40 份**公开表内**细胞。各组 8 片，合并率 E25 D7/D14 为 14.46%/3.57%，E30 D7/D14/D28 为 3.55%/1.18%/0.13%。同时附切片等权与中位数，跨时点切片值描述抽样构成。阳性为发布 engrafted 标志，独立 EGFP GMM 重训、原始分割和表外母群覆盖另验。

整合发布 xenium_GFP_data 有 49 批、1,236,788 行，包含而不限于 GFP 阳性。其 cell_id 的批次前缀先与 batch_category 对账，再按完整批次与本地 cell_id 连接。共有 40 批，公开切片的 915,398 行完整匹配且预测标签全同。整合对象另有 8 个 E25 D28 及 1 个 E25 D14 MOI 0.5 批次，40 片母群缺这些切片。Fig. 5d 五个移植后 MOI 0.25 组，以阳性细胞内九状态的**组成**为分母，45 个比例逐项精确匹配。两组 Parse 基线独立沿用 G02 回执。Fig. 5d 的分母与本次表内阳性率各自登记。

[逐切片阳性率](section_rates.tsv) · [时间聚合](time_rates.tsv) · [器官分层](organoid_rates.tsv) · [49 批键审计](integrated_batch_overlap.tsv) · [Fig. 5d 对账](fig5d_composition_comparison.tsv)

## 复跑与互审

用甲环境运行 programs.py，用丙已有 anndata/Zarr 环境运行 gfp.py。仓库根目录下指定 data/cache/public_sources 为公开缓存，第二脚本另传解包作者目录 GBM_space_paper-75049439e7ee24ab4c10e5a807a3cadb5bddade0。两者均以 --out 指定新目录。来源清单含输入版本，gfp_inputs.tsv 逐片记录对象指纹。新增结果单列，已审报告图件保留冻结版。

[独立复核任务](../../drafts/review-A-endpoint-extension.md) · [输入指纹](sources.sha256) · [交付指纹](output.sha256)
