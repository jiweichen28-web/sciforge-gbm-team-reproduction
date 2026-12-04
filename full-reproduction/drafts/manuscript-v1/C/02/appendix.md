# 丙方阶段稿附录

正文按 Fig. 1–5 组织，ED10 通讯段放在病理背景之后。独立实审及发布派生复算见 [逐项证据](evidence.tsv)，本稿采用图见 [版位与短图注](figures.tsv)。图的封存路径为仓库根相对路径。183 mm 版心下最小字号 8.5 pt，使用可编辑纯黑 Arial；按比例排版应至少约 172.24 mm 宽，以保留 8 pt。已审的完整英文图注见各图封存包。

## 版本与收件边界

本版依据甲 `e4cf189` [逐段实审原件](review-e4cf189.md)，原稿 [01](../01/results.md) 留存。甲方正文、验收表和拟排索引已收到，复核目录为 `A-f254e53-manuscript-reference/`。M01 采用甲 `1547025` 返修图，丙已独立复画。K01 采用甲库已审的 `editorial/round-02/figures/clones.svg` 版位和状态；本次转交只包含该图索引，实际字节尚未随包提供。两张跨方图的最终版位字号由拼版时复核。

## 转入附录的分母及方法

- M01 按完整 metacell 键配对 16,761 对，其中 9,464 对用于恶性状态比较。K01 为 85,983 个 AT10 RNA 核中与 26,791 个发布克隆键匹配，匹配者中 19,643 个为 RNA 恶性。5 个编号克隆的 20 个作者粗状态汇总比例一致。FO-2 两个一致种子组分别为 731、399 核。
- T01 的 95,014 条发布行折合 88,495 个核。重复核先取核内中位潜时。高多样性先按原发布行的状态频率对 11 个患者克隆算 Shannon 熵，严格高于中位数 0.7556501141 nats 才入组。在去重后比较中，高多样性层 28/29 正向，其余 59/61。at5_2 位于熵中位数，归入其余组。
- G04 在 40 片 72 个器官区域重建 0.05、0.15 两套凹包。主比较选 0.05，发布状态和其余标注细胞各至少 10 个。Hypoxic、Gliosis-like、Proliferative 的切片中位秩差为 +0.452、+0.211、−0.232。
- L01、L02、L04 及 K02、K03、T02、G05 的具体分母和例外汇入[补表](results-tables.md)。

## 回查与重算

以下路径从仓库根目录解析。长作业仍在运行，现有正式目录以只读检查为准；若复算表或复画，沿原命令逆向追踪并在隔离工作区用相同输入。

| 对象 | 可定位入口 |
|---|---|
| AT10 克隆、chr17 BAF | `roles/C/运行.md`、`roles/C/analyze.py`、`roles/C/independent-clone-marker.sha256`。扩围公开派生计算入口 `full-reproduction/C/special/rebuild.py`。 |
| 发布克隆空间与 AT3 ROI | `full-reproduction/C/special/rebuild.py`。输出包括分数阈值、逐区熵与最高分、ROI Bray–Curtis 距离及 linkage、发布父向量。 |
| 独立 SpaceTree 短训 | `full-reproduction/C/spacetree/run_spacetree.py`、`verify_training.py`、`K04-training-verification.json`。AT10 稀疏 counts 先按 Gene Expression 筛列再校验整数。 |
| 潜时 | `full-reproduction/C/special/extra.py`、`figures-v1/build_t01.py`、`figures-v2/plot_latent.py`。高多样性针对冻结发布行，按 11 个克隆原标签频率计算 Shannon 熵，严格高于中位数 0.7556501141。at5_2 等于阈值。潜时统计使用去重核。 |
| G04/G05 | `full-reproduction/C/gbo/G04_G05_manifest_verification.tsv`、`gbo/ingest_verified.py`、`figures-v1/build_gbo.py`。核验 40 个公开 ZIP、逐片全键、两种包络。Spearman 相关先在器官内计算，再取切片中位数。 |
| L01/L02/L04 | `full-reproduction/C/communication-v1/README.md`、`summarize.py`、`science-sources.sha256`。L01 用发布模型丰度，L02 用整数直接计数，L04 使用新算边与封存作者 ZIP。 |
| L03 | `full-reproduction/C/draft-v2/reproduce.md`、`plot_input.tsv`、`sources.sha256`。配对合格为论文分组允许且两端各至少 5 核，其他表达过滤按原 LIANA 配置。 |
| 封存绘图 | `full-reproduction/C/draft-v2/reproduce.md`、`full-reproduction/C/figures-v1/reproduce.md` 与 `full-reproduction/C/figures-v2/README.md` 有复跑命令和 SHA。 |
| 正式张量只读检查 | `python3 full-reproduction/C/status.py`。停止规则、锁和种子审阅见 `tensor-review-7fbc2d5/README.md`，Other 短基准见 `tensor-diagnostic-v1/README.md`。 |

## L05/L06 正式到件位置

两路输入是七供体的新算边，值为 1−magnitude_rank，轴及缺失掩码沿用冻结设定。Gliosis 为 7 × 687 × 4 × 3，观测 22,982/57,708。Other 为 7 × 1,889 × 20 × 24，观测 866,373/6,347,040。诊断性 Gliosis rank 5 达 500 轮，遮罩损失 0.38258795。Other COO 的真实输入对照为 ranks 1、8、15 各两个种子、四轮短测。全长官方哨兵受共用锁和当时资源限制延期。两项均留作技术证据。

- **L05 Gliosis**　`full-reproduction/C/tensor-gliosis/`。待追加正式 300 个搜秩键、选秩后 100 个种子、四轴载荷、种子匹配稳定性及作者载荷对账。
- **L06 Other**　`full-reproduction/C/tensor-other/`。待追加同样的正式交付，加写者拿锁/释放、PID、实际用时和峰值、首末种子摘要。两路正式停止误差与最终遮罩误差分列。

正式结果的甲方收件索引是共同拟排表所链接的 `full-reproduction/science-manuscript-appendix.md` 的对应 L05/L06 位置。具体收件子目录在本次参考包中未提供；交付时以甲指定目录为准，同时保留上列本地生产路径。

下表保留作者初稿封存时的只读状态。甲在 `e4cf189` 二审前的只读快照为 L05 277/300、选秩后 0/100，L06 0/300、0/100。两个时间层均为进度，完整官方哨兵未运行。

```text
stage	phase	verified	required	fact
liana-gliosis	patient	7	7	88069 nuclei; 36450 edges
tensor-gliosis	quick	1	1	500 recorded iterations
tensor-gliosis	search	270	300	134302 recorded iterations
tensor-gliosis	final	0	100	0 recorded iterations
liana-other	patient	7	7	277151 nuclei; 902068 edges
tensor-other	quick	0	1	0 recorded iterations
tensor-other	search	0	300	0 recorded iterations
tensor-other	final	0	100	0 recorded iterations
gbo	Xenium sections	40	40	G04: unique CRC/local or Range section receipts
gbo	E25 UMI sections	16	16	G05: unique section receipts
```
