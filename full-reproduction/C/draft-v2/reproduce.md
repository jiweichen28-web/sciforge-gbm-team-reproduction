# 给甲复审｜丙扩围图 v2

依据 `full-reproduction/incoming/review-89ad03f-C.md`，甲提交 `89ad03f`，审阅文件 SHA-256 为 `00093f63d32ae20e3b24795eb445d4be6f510fa142dd69d699dfce96df606142`。v1 封存提交为 `404b3a0dde8e96a38ca7353a16e24dd0603085db`。本轮仅关闭连续色标本体的光栅化，重新导出同版 SVG 与 PNG。正文、原分数、28 格、源表、配色、色标范围与画布均沿用 v1。覆盖类别、源键和计算口径见 `../draft-v1/reproduce.md`。

从仓库根目录，使用原出图 Python 环境及 Arial 复跑。

```sh
shasum -a 256 -c full-reproduction/C/draft-v2/sources.sha256
MPLCONFIGDIR="$PWD/.c-env.uMHjRl/mpl" .c-env.uMHjRl/venv/bin/python full-reproduction/C/draft-v2/plot_main.py --extract
shasum -a 256 -c full-reproduction/C/draft-v2/output.sha256
```

带 `--extract` 重建的输入表、源摘要和汇总表与 v1 逐字节一致。直接复画和重建后复画的 SVG 与 PNG 摘要相同。SVG 仍为 183 × 94 mm，`image` 元素从 1 个降至 0 个，色标以矢量路径保存。27 个可编辑英文文本节点与原版完全一致，均为 Arial、纯黑 8.5 pt。300 dpi 的 PNG 与 v1 逐字节一致。

请复审 [全矢量 SVG](main.svg) 和 [同版 PNG](main.png)。[已接收正文](results.md)依原样随附。`stage.tsv` 保留初稿冻结时点，后台长跑的当前进度另见 `../live-receipt.tsv`。
