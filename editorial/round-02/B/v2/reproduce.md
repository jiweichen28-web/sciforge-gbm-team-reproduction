# 乙方第二轮 v2 逐项响应与复跑

v1 封存提交为 `658ff10`。本次读到的甲方 `incoming/reviews/v1.md` SHA-256 为 `36fc535d23ef4f5d1c69df84a0ba1d2004d81be3ead9f4c799a31cdfd381209e`，`incoming/reviews/v2-revision.md` 为 `33de8db8b644e83b3fa5cfd5e8f59b55bafe9e5470c3016e7dde487552c64275`。

| 返修项 | 修改与实测 |
| --- | --- |
| 英文图中文字 | 英文行名、轴标题、方向和两处效应标注均可从 PDF 提取。刻度保留负号与零，图内没有中文或面板名。 |
| Arial、纯黑、至少 8 pt | 脚本按文件路径加载 Arial Regular，检查 PostScript 字形名 `ArialMT`，并对每个 Matplotlib 文字对象应用该字体文件及 9 pt。按最终 PDF 页面以 `pdftohtml -xml -zoom 1 -stdout main.pdf` 核验 13 个文字片段，包括单独导出的负号，均为 `ArialMT`、`#000000`、9 pt。 |
| 色块及方向 | 蓝圆 `#0072B2` 对应全片，橙菱 `#E69F00` 对应同片。预览的像素含两个 RGB 原色值。保留同一有符号横轴与灰色零线。 |
| 成图与裁切 | 保留 89 × 47 mm。PDF 页面为 252.283 × 133.228 pt，PNG 为 1051 × 555 px、300 dpi。扩大左边距，轴标题及方向按画布居中。所有文字框在 PDF 页内，检查约 336 px 单栏预览时无重叠或裁切。 |
| 数据与文字 | 逐行向冻结修订汇总表核对原精度及分母。全片 26／21,522 点、+17.41 个百分点，同片 26／33 点、+14.92 个百分点，两点均来自 AT15。图注明确相减方向。正文将权重解释改为“两区域的比例差”，舍入数值移入口径说明。 |
| 矢量与重绘 | `pdffonts` 确认两个字体子集均为嵌入的 ArialMT CID TrueType，带 Unicode 映射。重绘 PDF、PNG 分别与交付文件逐字节一致。 |

绘图行键和科学来源见 [v1 复跑说明](../v1/reproduce.md)。v2 输入的行名和显示单位改用英文，冻结源键、分母和比例差保留原值。

从 B 工作区根目录执行。使用 Python 3.12 和 Matplotlib 3.11.2，脚本默认读取 macOS `/System/Library/Fonts/Supplemental/Arial.ttf`，SHA-256 为 `525979822591a3447cfc49d943d6f7683508e25543407871c0ed8fed05fd2bd9`。其他系统可用 `--font` 传入 Arial Regular 文件。

```sh
out=$(mktemp -d)
.venv-b/bin/python editorial/round-02/B/v2/plot_main.py --out "$out"
cmp editorial/round-02/B/v2/main.pdf "$out/main.pdf"
cmp editorial/round-02/B/v2/main.png "$out/main.png"
pdffonts "$out/main.pdf"
pdftohtml -xml -zoom 1 -stdout "$out/main.pdf"
pdfinfo "$out/main.pdf"
```

交付 PDF SHA-256 为 `3c5d912716680e2b244c63f00cbbefc76be21dae1716a01c1e8b1e775f19a25f`，PNG 为 `fb5c64db734f8f4cf07bfada5b68d90e6c937c7d8f820b816e2347c9c1d64546`。
