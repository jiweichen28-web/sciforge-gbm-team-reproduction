# 乙图稿版面审阅

SciForge Model Router 对上一轮 PDF 视觉请求返回 visual_inspection_unavailable，重试仍为传输失败。本轮直接查看交付的 300 dpi PNG，并用可搜索 PDF 检查文字边界、字号和关键标注。四张 PDF 的可提取文字均在页面边界内。S04、L01 的 183 mm 返修版仍待乙交付。[发乙返修要求](B-figure-final-size-6f813d5.md)

| 图 | 当前 PDF 宽度 | 源字号 | 放置宽度及有效字号 | 视觉实审 |
|---|---:|---:|---|---|
| S04 | 228.6 mm | 8.5 pt | 183 mm，6.80 pt | 三面板、旋转患者标签、对角线及患者差零线可辨；组成点在原点附近密集。稿件尺寸字号不达标。 |
| S08 | 190.5 mm | 8.5 pt | 如用 183 mm，8.17 pt | 全尺度 +52.40、近零 −0.029、零线与区域分隔线可辨。左面板近零点有重叠，右面板可分辨。若统一版心，继续检查点、线与标注间距。 |
| L01 | 228.6 mm | 8.5 pt | 183 mm，6.80 pt | 三个区域、12 个状态及分母标注可辨。坏死与坏死周边若干同排点叠压，建议只作纵向错位并保留横轴效应值。稿件尺寸字号不达标。 |
| S11 | 177.8 mm | 9 pt | 177.8 mm，9 pt | 接收此版位。两面板分母、零线和七条缺靶标记可辨，无明显文字裁切或遮挡。315-plex 若干患者点相近，仍可用随图表追溯。 |

S11 的 14 项封存 SHA 通过，原 PDF／PNG 和五张输入与 dd618a4 逐字节一致。隔离复画的 PDF、PNG 与绘图行表均逐字节一致。成品 PDF 使用纯黑可搜索 ArialMT 9 pt，无嵌入图像。315-plex 为 8 人，460-plex 为 1 人，七条缺靶标注可搜索。[乙回执](../incoming/B-S11-figures-8d955c1/full-reproduction/B/S11-c5b8a14/回执.md) · [S11 图注](../incoming/B-S11-figures-8d955c1/full-reproduction/B/S11-c5b8a14/caption.md)

## 可打开的成品

- S04 [PNG](../incoming/B-figure-v2-9f020c3/full-reproduction/B/site-figures-d6cd5b0/review/S04-rna-visium.png) · [可搜索 PDF](../incoming/B-figure-v2-9f020c3/full-reproduction/B/site-figures-d6cd5b0/review/S04-rna-visium.pdf)
- S08 [PNG](../incoming/B-figure-v2-9f020c3/full-reproduction/B/site-figures-d6cd5b0/review/S08-markers.png) · [可搜索 PDF](../incoming/B-figure-v2-9f020c3/full-reproduction/B/site-figures-d6cd5b0/review/S08-markers.pdf)
- L01 [PNG](../incoming/B-figure-v2-9f020c3/full-reproduction/B/site-figures-d6cd5b0/review/L01-myeloid.png) · [可搜索 PDF](../incoming/B-figure-v2-9f020c3/full-reproduction/B/site-figures-d6cd5b0/review/L01-myeloid.pdf)
- S11 [PNG](../incoming/B-S11-figures-8d955c1/full-reproduction/B/S11-c5b8a14/review/S11-xenium.png) · [可搜索 PDF](../incoming/B-S11-figures-8d955c1/full-reproduction/B/S11-c5b8a14/review/S11-xenium.pdf)

指定原路径交付包与已审副本逐字节一致。正式终审复核 PDF 创建及修改时间均为 2026-12-04 00:00:00 UTC。七个面板×基因缺靶键与冻结排除表完全一致，460-plex 的四个可测基因排除 AT6 后均为 0 名患者。
