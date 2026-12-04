# 丙方第二轮 v2 逐项响应与复画

v1 保留在 `../v1/`，本轮基于提交 `a638bb405759673bf82d3e2c3534fd81cf4d62ff`。两份退修文件来自本工作区 `editorial/round-02/incoming/reviews/`。

| 收件文件 | SHA-256 |
| --- | --- |
| `v1.md` | `32ea2215c6194bdfa872f72f8fa7f2be9c9e6f2523988d329f4fb6548adbbb4f` |
| `v2-revision.md` | `d88d042361baaccbf19624c2ffaa1230f5063f83ed27c915d4391d2ca0161350` |

1. 四组及九个粗状态沿用 v1 固定顺序，计数、分母、比例和支持标记逐行一致。数据块改用实色和 0.22 pt 白色分隔线，移除纹理并放大九项图例色块。查看约 692 px 宽的 183 mm 等效本地预览，轴、分组、图例均无叠字或裁切。灰阶和绿色弱模拟中，主要色带可用亮度、边界及固定层序区分。极细色带保持原比例，按输入表识别。SciForge 视觉路由两次均未连接，本地完成图面检查。
2. 图注合并统计单位和四组分母，仅保留简短种子定义。核键、概率筛选及达标门槛已移到紧邻的方法说明。正文保留 FO-1 的达标数、反例、病例范围与图号。
3. 随稿提供完整冻结 `marker_effects.tsv`，与丙封存 `292c83bcddfd7f1fe6b23b77bdc00ef7c57c1cc0` 中的 `roles/C/tables/marker_effects.tsv` 逐字节相同。原表 SHA-256 为 `2b757b5a7f03497426806a1416f3c138c942d6faf1f180c09c79d91764832bce`。以 `patient + gene + reference` 定位，`patient=pooled` 且 `reference=other_malignant` 有八行。复核正文所述六个基因的方向。
4. 英文 SVG 使用可编辑文本，画布 **183 × 98 mm**，同版 PNG 为 **2161 × 1157 px、300 dpi**。SVG 共 21 个英文文字节点，包含轴、刻度、组名、克隆名和图例。全部使用 Arial、有效字号 **8.5 pt**、纯黑（SVG 默认填色），变换仅为旋转。运行时实际解析为 macOS 的 `/System/Library/Fonts/Supplemental/Arial.ttf`。使用同字体编辑或渲染 SVG。实色 RGB 值随绘图输入保留。

从仓库根目录使用 Python 3.12 和锁定依赖运行。脚本会报告 Arial 的实际解析路径，Arial 缺失时终止。直接使用随稿输入复画。

```sh
python editorial/round-02/C/v2/plot_main.py
```

加 `--extract` 从同一封存提交的 `roles/C/tables/clone_composition.tsv` 重建输入，原表 SHA-256 为 `3522277bd8653c3073c7f91f4321a7a303862540015d7e3c98bb51fa6bef4039`。输入键和科学基线沿用 v1。运行 `python editorial/round-02/C/v2/verify_v2.py` 复核数据、SVG、PNG 与表。带和不带 `--extract` 的两次输出 SHA-256 一致，验收输出见 `verification.log`。
