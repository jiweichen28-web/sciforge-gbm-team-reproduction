# 丙方第二轮 v1 交付与复画

收件文件为本工作区的 `editorial/round-02/incoming/brief.md` 和 `task-C.md`。派单文件未标注独立修订号，本稿用文件 SHA-256 标识收件版本。

| 文件 | SHA-256 |
| --- | --- |
| `brief.md` | `5422b9be5c2302f27667bc80e8f50f34fba1a30a9745fc9c46013fa00d302695` |
| `task-C.md` | `4e3eb8b290fb9e7486eabb63cba194a49a46129c000c0cea34dcc2f7e5991b5c` |
| 锁定候选 | `5e6002ffb9bf29d037ccf52e6176577fa9651ff50a04d81c27dc92534e70e2a4` |
| `roles/C/tables/clone_composition.tsv` | `3522277bd8653c3073c7f91f4321a7a303862540015d7e3c98bb51fa6bef4039` |
| `roles/C/tables/marker_effects.tsv` | `2b757b5a7f03497426806a1416f3c138c942d6faf1f180c09c79d91764832bce` |

科学基线为丙封存 `292c83bcddfd7f1fe6b23b77bdc00ef7c57c1cc0`、甲克隆互审 `49ad417`（派单及锁定报告所列）与丙锁定会签 `0e9aeb7455380623c661011687b20aa60b49612f`。

复画使用 Python 3.12 和仓库 `requirements.lock` 的 Matplotlib，从仓库根目录执行。系统需有支持中文的无衬线字体，本次使用 Arial Unicode MS。SVG 保留文字节点，可用同字体编辑，PNG 为同版预览。

```sh
python editorial/round-02/C/v1/plot_main.py
```

加 `--extract` 可从封存表重建绘图输入。键为 `probability_gt + site + selection + clone + level + state`，取 `0.90 / joint_seed / coarse`、完整 FO-1 和 FO-2 部位键及克隆 1、2。原核数、组内分母和支持标记直接复制，比例以原整数相除后用 17 位有效数字保存，可回读为原浮点值。九状态固定顺序、RGB 十六进制色值及纹理由输入表记录。纹理、轮廓和固定次序为颜色外的识别线索。极细的段按比例绘制，精确计数与支持状态见输入表。

验收自检以 183 × 96 mm 的 SVG 检查可编辑文字与 7 pt 标签，并查看同版 PNG、灰阶及绿色弱模拟。主要色带在模拟下可按纹理及位置区分，极细段以输入表核对。SciForge 视觉路由不可用，本地预览完成图面检查。
