# 乙方第二轮 v1 收件与复跑

任务单和简报均为本工作区 `editorial/round-02/incoming/` 收件版本。以文件 SHA-256 固定此次收件。

| 收件或源表 | SHA-256 |
| --- | --- |
| `brief.md` | `5422b9be5c2302f27667bc80e8f50f34fba1a30a9745fc9c46013fa00d302695` |
| `task-B.md` | `98a5193c94daebe83445ab2426827997c0b910b5e86981e058e388e0c68e9d38` |
| 首轮锁定候选 | `5e6002ffb9bf29d037ccf52e6176577fa9651ff50a04d81c27dc92534e70e2a4` |
| 乙修订 `contrast_summary.tsv` | `6c3dc47d6c1df4cff562efa2e0cdad573b8f0992293bfb54312ea219ecc03cea` |
| 丙随互审转交的 `spatial_summary.tsv` | `ca9d7949f41e68b4193383a42af11ab29ffbb122f5cdda3091c04847c65482d2` |

绘图数据逐行来自乙 `8f0ed5e` 的 `roles/B/peer_review/revised/contrast_summary.tsv`，行键顺序为 `threshold / rule / evidence / metric / first / second / scope / minimum`。两点均取 `0.90 / exclusive / relative / hypoxic1 / pseudopalisade / cellular` 且 `minimum=20`，依次取 `all_sections` 和 `same_section` 的 `equal` 原表精度。乘 100 后作图，图面文字保留两位小数。修订 `section_contrasts.tsv.gz` 中同键下唯一同片为 `AT15-BRA-4-FO-C3-S33`。正文模型丰度取相同主阈值的 `abundance`，区域键为 `necrosis` 或 `perinecrotic` 对 `cellular`。

丙 `65dd807` 的整合核对入口是 `roles/C/review/patient_equal_reconciliation.tsv`，取 `0.90 / exclusive / minimum=20 / model=tolerant`，范围为全片和同片。该路径在 B 工作区没有副本。本次实际用收到的 `handoff/incoming/C-sealed/tables/spatial_summary.tsv` 核对两行，范围分别为 `all_sections` 与 `paired_sections`，`ratio_patient_equal` 和两臂计数与乙修订值一致（比例在丙表的保存精度内）。乙方首轮 [互审报告](../../../../roles/B/peer_review/互审报告.md)记录了两套边界口径在冻结数据上的逐片对账。

从 B 工作区根目录复跑，使用锁定环境中的 Python 3.12 和 Matplotlib 3.11.2。

```sh
.venv-b/bin/python editorial/round-02/B/v1/plot_main.py
```

脚本读同目录 `plot_input.tsv`，导出 89 × 47 mm 的 RGB 矢量 PDF 和 300 dpi PNG。默认在 macOS 使用系统黑体，其他环境可用 `--font` 指定含简体中文字形的无衬线字体。标签为 6–7 pt。PDF 保留文字并嵌入 TrueType 字体，蓝色圆点和橙色菱形同时区分比较范围。
