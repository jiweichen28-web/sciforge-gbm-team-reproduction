# 丙方阶段稿附录

正文按 Fig. 1–5 组织，ED10 通讯段放在病理背景之后。独立实审及发布派生复算见 [逐项证据](evidence.tsv)，本稿采用图见 [版位与短图注](figures.tsv)。图的封存路径为仓库根相对路径。183 mm 版心下最小字号 8.5 pt，使用可编辑纯黑 Arial；按比例排版应至少约 172.24 mm 宽，以保留 8 pt。已审的完整英文图注见各图封存包。

## 版本与收件边界

甲 `f254e53` 的任务原件在 `full-reproduction/incoming/task-BC-manuscript-f254e53.md`。派单所指的 `panel-acceptance.tsv`、`science-manuscript.md` 与 `review/figures-next.tsv` 当前未转交到 C 工作区。端点图号依据已转交的 `incoming/coverage-targets.tsv` 与本任务角色清单，版位依据 `review-267db5c-C.md`、`review-6710d9e-C-figures.md`、`review-f0d32f8-C-latent.md` 的验收原件。总稿采用确认留待甲对照三份主索引完成。未提供已审矢量图的 K01/K02 以冻结表回查。Fig. 1 和 Fig. 2 的背景不替代相应责任人的完整回执。本稿在 C 本地封存供甲审阅。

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

快照进度随硬件运行变化，以本稿封存时实际核验结果为准，见下表。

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
