# 乙方扩围补图 v1

甲签发版本为 `267db5c`，工作区收件 `figures-267db5c-B.md` 的 SHA-256 为 `e8fd2d2110f0a054f0a86c6658e0409ad61273f36636d2808e80daa533e41b92`。

病理主分母和逐点配对、Ivy 比较源自乙 `3792f968`。250 µm 汇总另与 `eb74eed` 对账。源表内容及确切 SHA-256 见 `source_inputs.sha256`。作图输入分表及导出文件见 `files.sha256`。

| 面板 | 输入字段与条件 |
| --- | --- |
| A | `pseudopalisade.tsv` 以 `scope` 区分全片和同片，使用 `equal × 100`、`n1/n2`、`n_patients/cohort`。两行同属 AT15，分母 12 为 Visium 全队列，两个估计不代表两位独立患者。 |
| B | `core_weights.tsv` 以 `patient` 定位，点取 `delta × 100`，两臂点数为 `valid_region/valid_ct`，并保留患者权重。方块和菱形取 `core_summary.tsv` 的 `pooled/equal × 100`。 |
| C | `core_nearest_250um.tsv` 由逐点匹配表过滤 `distance_um <= 250`。以 `patient` 汇总。两臂配对次数见 `core_n/control_assignments`，并报告不同与重复使用的对照数、超过首次使用的匹配次数、配对距离中位数和最大值。 |
| D | `ivy_markers.tsv` 按 `gene_symbol` 取解剖区域 CTpan 的病例内平均差 `equal_mean`，分母为 `patients`，支持数为 `positive`。单位 log2(FPKM + 1)。 |

S03、S05、S06 未达到本批出图条件，分别列于 [验收表](model-figure-acceptance.tsv)。S03 发布丰度独立 NMF、S05 以及 S06 正式参考仍在运行，源日志分别为 `data/cache/b-full-runs/NMF-publisher.log`、`S05-full-short-seed0.log` 和 `AT14-seed0.log`。病理图使用公开发布丰度和 Ivy 区域 FPKM。英文图注见 [caption.md](caption.md)。

从 B 工作区根目录执行，Python 3.12、Matplotlib 3.11.2。默认 Arial Regular 使用 macOS `/System/Library/Fonts/Supplemental/Arial.ttf`，也可用 `--font` 指定。成图 183 × 126 mm，PNG 300 dpi，实测 PDF 文字为 9 pt、纯黑、可编辑，字体子集为 ArialMT。

```sh
d=full-reproduction/B/figures-267db5c-v1
shasum -a 256 -c "$d/source_inputs.sha256"
.venv-b/bin/python "$d/prepare_inputs.py"
out=$(mktemp -d)
.venv-b/bin/python "$d/plot_pathology.py" --out "$out"
cmp "$d/pathology.pdf" "$out/pathology.pdf"
cmp "$d/pathology.png" "$out/pathology.png"
pdffonts "$out/pathology.pdf"
pdftohtml -xml -zoom 1 -stdout "$out/pathology.pdf"
shasum -a 256 -c "$d/files.sha256"
```
