# 乙方扩围初稿 v1｜来源与复跑

甲方任务来源为 `ff9ba6b`。B 收到的 `full-reproduction/incoming/expansion-draft-task-B.md` SHA-256 为 `ac345f9a3b5ea8e93c6d3876147a17190c86b04c838968a03ba5e21ae582afd2`。

| 用途 | 源提交、路径与 SHA-256 |
| --- | --- |
| 主图 | `3792f968`，`full-reproduction/B/spatial/nearest_core_patients.tsv`，`0e2902f66148ca9b059f9a2fb80a08f4f48d0e1742b2d5376ff0a919a90cecb2` |
| 全片及同片主比较 | `3792f968`，`full-reproduction/B/spatial/publisher_pathology_contrasts.tsv`，`6b40c7c29efa3223a89221a9bfc02678ca37a1b907714923cdddca4ce4428df9` |
| 最近邻距离窗 | `eb74eed`，`full-reproduction/B/spatial/nearest_core_calipers.tsv`，`6d54d086e37be6d5454d7748a927c7754d1e2d426eb88c0cd1dac93b8e5da19e` |
| 全局点分母 | `3792f968`，`full-reproduction/B/spatial/section_denominators.tsv`，`05d0903ca81d4bd5642b7a683a8f4dcc05dffce4aae26dc0cfa1e44657347bc1` |

逐患者主图输入 `plot_input.tsv` 是源表的字节副本。表键 `patient`，作图值 `mean_delta × 100`，单位为百分点。均值分母为每行的 `n_core` 个有效坏死核心点对。 `unique_controls` 为不同细胞性肿瘤点数；`median_distance_um` 是同片最近距离的中位数。源点对表按 `patient + section + core_spot_id` 定位，记录配对的 `cellular_spot_id`。纳入采用 ≥0.90、八区排他、六状态分母有限且正的点。AT7 内嵌空间键不一致的四片排除坐标分析。主图不施加距离上限。

正文全片对照按 `threshold + rule + region + scope + minimum` 取 `0.90 / exclusive / necrosis 或 pseudopalisade / all_sections / 20`。S33 结果取 `pseudopalisade / same_section`，其他键相同。近邻阈值取 `patient + max_um`。Ivy、Xenium 逐行依据见 [阶段回执](../阶段回执.md)。

从 B 工作区根目录复跑。脚本默认采用 macOS Arial Regular `/System/Library/Fonts/Supplemental/Arial.ttf`（ArialMT），其他环境可用 `--font` 指定该字体。环境为锁定 Python 3.12、Matplotlib 3.11.2。

```sh
out=$(mktemp -d)
.venv-b/bin/python full-reproduction/B/draft-v1/plot_main.py --out "$out"
cmp full-reproduction/B/draft-v1/main.pdf "$out/main.pdf"
cmp full-reproduction/B/draft-v1/main.png "$out/main.png"
pdffonts "$out/main.pdf"
pdftohtml -xml -zoom 1 -stdout "$out/main.pdf"
```

最终画布 89 × 57 mm，PNG 300 dpi。PDF 可提取文字并嵌入 ArialMT CID TrueType。文字均为英文及数字、9 pt、纯黑 `#000000`，数据点采用深蓝圆和橙色菱形，同时以零线、标记形状和符号明确方向。
