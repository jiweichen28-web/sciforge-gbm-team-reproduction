# 给甲｜丙扩围阶段初稿 v1

依据本工作区 `full-reproduction/incoming/expansion-draft-task-C.md`，SHA-256 `44cbfaeb005e84aba4c5a4f26f3015f280a09b35167f1880caacd038dc690578`。正文和图使用已完成的 Gliosis LIANA 路线，后台状态在 `stage.tsv` 固定交稿快照。可复跑的 K/T 图表计划另见 `KT-plan.md`。

从仓库根目录使用 Python 3.12 的丙科学环境执行。

```sh
shasum -a 256 -c full-reproduction/C/draft-v1/sources.sha256
full-reproduction/C/environment/.venv/bin/python full-reproduction/C/draft-v1/plot_main.py --extract
```

加 `--extract` 重建两张输入表。不加该参数只复画。父回执、每供体回执、配对表、边表及 consensus 库均有独立 SHA。七供体按 AT4、AT5、AT6、AT10、AT12、AT14、AT15 排列。键为 `donor_id + source + target + ligand_complex + receptor_complex`。每条边先计输出供体数、合格细胞对供体数和已输出的强度秩中位数。图选七个供体均支持的前两条、七个细胞对合格但有缺边的第一条、以及 4–6 个细胞对合格且全支持的第一条。各类按强度秩中位数由小到大，平手按完整边键。判定强度秩的目的为取例，不能据此推断异常有多罕见。缺边或细胞对不合格时图上不给强度值。

制图采用 183 × 94 mm，SVG 保留可编辑英文文本，实际使用 Arial.ttf，全部图中文字 8.5 pt、纯黑。PNG 为 300 dpi。已检查本地图面中的轴、组、标尺和缺测标记，极低秩分数显示在同一色标。

GBO 新到 ZIP 由 `../gbo/ingest_verified.py` 对发布目录和传输回执核 SHA-256、成员 CRC 和大小后才计算，部分文件不入分析。输入原件在发布方目录中保持只读。已完成的切片按 specimen 归档，缺件清单保留 40 个预期切片。已自行完成的 Range 切片与新 ZIP 输出在回执中去重。
