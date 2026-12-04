# 丙方最终会签

**判定：同意签发。** 丙负责的独立复算及互审范围内，候选稿的主要效应、方向、分母、患者范围和证据限定与封存结果一致。以下两处措辞建议用于提高可复查性，无需重算，也不影响签发判定。

- 候选报告 `handoff/incoming/final-candidate.md`，SHA-256 `7fe378cebe899638379994e351255f39882044067f401c9dfb647aa379730959`。
- 丙独立封存 `292c83bcddfd7f1fe6b23b77bdc00ef7c57c1cc0`，丙互审 `65dd8077371103f9d34f0c3232175b8bb191eb25`。两版本的输出 SHA-256 清单均通过复核。
- 候选稿第 66 行提供乙首轮短提交号 `86a9bf3`。C 本地没有该 Git 对象。丙对乙首轮结果的核验依据仍为 `review/input.sha256` 固定的交接代码与效应表。

## 逐项核对

| 候选稿行 | 丙方核对结果 | 丙方封存依据 |
| --- | --- | --- |
| 8、21 | 97 片、343,799 个组织内点，六状态和为零 5,084 点，六状态分母有效 338,715 点，乙丙重放的逐点有效性和比例一致。六状态依次为 Hypoxic 1、Gliosis-like、AC-gliosis-like 1、AC progenitor-like 1、AC progenitor-like 2、OPC-NPC-like 1。主口径为覆盖 ≥0.90、八区排他、每患者每臂 ≥20，同片先每臂 ≥5。 | `spatial.py`、`review/denominator_check.tsv`、`review/section_reconciliation.tsv` |
| 23–35 | 全片严格边界乙为 26/14,435、+17.9414 个百分点，丙和容差为 26/21,522、+17.4100。两边仅 AT15 合格，排除 AT15 后为 NA。36 片八个预设区域有 44,082 个略超 1 的覆盖值，最大超量约 1.11×10⁻¹⁵。AT15 的 7,087 个新增点及均值变化匹配。2×10⁻¹⁵ 保留法和 10⁻¹² 夹回法在冻结数据保留相同达阈值标签，0.90 阈值保持。AT4 的双命中取消与 AT15 S33 的 26/33、+14.9203 均核对一致。第 33 行完整示例点键与原始覆盖字符串已核对。重叠及 0.75 敏感性的人数和方向一致。 | `review/patient_equal_reconciliation.tsv`、`review/patient_reconciliation.tsv`、`review/overlap_bounds.tsv`、`review/changed_spot_keys.tsv.gz` |
| 9、48–55、69 | 26,791 条克隆记录全匹配，AT10 RNA 共 85,983 核、59,192 无克隆记录，匹配核恶性 19,643、TME 7,148。核对 9,990 行组成表。种子为 RNA 恶性、概率严格 >0.90，再要求 `joint_clone == predicted`。支持门槛为同克隆同层内 ≥10 核且 ≥3%。FO-1 和 FO-2 的克隆 1、2 核数及达标粗状态分别为 537/7、182/5 和 731/4、399/5。克隆 0、3、4 的反例及横断面共存限定吻合。作者 Fig. 4b 的 20 个汇总比例一致。 | `tables/clone_join_audit.tsv`、`tables/clone_eligibility.tsv`、`tables/clone_composition.tsv`、`tables/author_fig4b_comparison.tsv` |
| 55 | 2,558 个共有 chr17 位点。折叠 BAF 的 L1−L0 在 17p 为 +0.3615（485 个，472 正、7 负、6 持平），17q 为 +0.0558（2,073 个）。遗传证据限于发布 BAF 支持的等位基因不平衡差异。 | `tables/baf_summary.tsv` |
| 57 | 16,761 个完整 metacell 键配对，12 名患者，恶性层 9,464 对。Hypoxic 四标记的汇总方向均为正，跨模态方向一致的患者数依序为 12、11、12、10。Gliosis-like 的 AQP4、SLC1A3 在汇总 RNA 为负、ATAC 为正。数据范围为八基因投影。 | `tables/metacell_join_audit.tsv`、`tables/marker_effects.tsv` |
| 61、67、73–75 | Fig. 4b 作者汇总于 2026-12-04 04:06:30 UTC 首读，晚于丙独立计算落盘和哈希。公开派生输入及跨模态、克隆推断限制表述相符。 | `author-contrast-read-utc.txt`、`independent-clone-marker.sha256`、`运行.md` |

甲的全队列状态组成、甲方复核执行细节、乙的坏死核心及周边修订、Fig. 2 网络和协调人的统一复跑清单由相应责任人会签。此处的丙方交叉复算覆盖假栅栏 Hypoxic 1 对照。

## 建议澄清

- 第 21 行建议改为“全体组织内点中有 5,084 点六状态和为零。这些点即使满足某病理组的纳入条件，也不计算 Hypoxic 1 比例。”5,084 是全片组织内点的审计总数，改写可避免读者将其误解为主对照两臂的排除数。
- 第 57 行建议在符号结果前加“以各目标粗状态分别对比其余恶性粗状态”。这一对照下，Hypoxic 为 1,191/8,273 对，Gliosis-like 为 613/8,851 对。加上参照可使符号和患者一致数直接对应 `reference=other_malignant` 的表行。
