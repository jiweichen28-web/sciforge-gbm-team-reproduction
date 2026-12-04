# 给甲｜L05 Gliosis rank 5 正式验收

按 [1469a66 派单](task-1469a66.md)只读核验完成件，供甲独立复审。**300/300 搜秩、100/100 最终拟合均通过。** 生产选择 rank 5，按 100 个种子的最低最终遮罩损失选 seed 12（0.3767650674）。最终损失中位数 0.381369319、最大 0.394156785。100 份回执与 NPZ 一一对账，重算最终损失最大差 5.55×10⁻¹⁷。100 次均触及 500 轮上限，末轮均未达到停止阈值。停止误差采用 TensorLy 的末轴内积与原始全张量范数，选模采用观测掩码内残差的相对 Frobenius 范数。末两轮、变化及两种误差分别见 [final-seeds.tsv](final-seeds.tsv)。

## 配置、轴和执行记录

轴为 7 × 687 × 4 × 3，二值掩码内 22,982/57,708 单元。[配置](config.json)、[冻结轴](axes.tsv)、[指纹](input-fingerprint.json)和[完成回执](done.json)均与生产对齐。原 [搜秩验收](../L05-search-v1/README.md)（56ea118）和[固定复跑](../L05-search-portable-v1/README.md)（a49c6e3）保留。首末拟合的进程回执、SHA 和停止状态位于逐种子表首末行。

原官方进程 PID 45357 的启动观测为 13:41:18 +08:00。最终 seed 000、099 的文件时间为 16:58:56、17:41:14，完成回执 17:41:15。旧写者无程序级精确加锁／释放时间。Other PID 79863 实际拿到同一把锁的自身回执为 09:41:15.361519 UTC。生产报告的最终种子耗时中位 22.75 秒（15.86–63.67 秒，含评分、保存），进程峰值 RSS 378,290,176 B。旧回执没有单列纯拟合时间。实读时 Other 正在搜秩，Gliosis 的提交式监督进程另起 PID 95710 后在同锁上等待；两进程及输出均保持原状。[只读快照](progress.log)

## 与作者 ED Fig. 10／Supplementary Fig. 21 的四轴对照

公开作者提交 `75049439e7ee24ab4c10e5a807a3cadb5bddade0` 的 Gliosis loadings 工作簿提供四轴五因子。供体、LR、来源、靶群分别有 7、687、4、3 个精确共同键，双方分母相同。无单边键、未匹配因子或零范数。原轴名与标签沿用发布值，无别名。丙方 CP 每因子各轴列为 L2 单位范数，尺度留在 [CP 权重](factor_weights.tsv)。作者列亦为单位范数，工作簿未提供独立权重；对账使用共同键上的列余弦，比较载荷方向及排序。

用四轴等权的余弦矩阵做一次 Hungarian 全局匹配，1–5 分别对应作者 1–5，五对均有四个有效轴。各轴单独匹配的指派相同。20 个匹配的最小轴余弦为 **0.999999993958**（因子 5 的 LR 轴）。每轴前五个可用标签（来源仅四个、靶群仅三个）的集合和顺序均一致。细粒度尾部仍有差异，如因子 2 的 LAMA2–DAG1，丙为约 1.60×10⁻²⁰⁸、作者为零（最小并列名次 687／668）。作者逐种子损失、逐秩曲线和 CP 权重尚缺。

论文在 Gliosis–hypoxia 路线报告 VEGFA、VCAN、ANXA1 等候选，并在 Methods 指向 Gliosis 的因子 1。因子 1 中，VEGFA–EGFR、VCAN–EGFR、ANXA1–EGFR 在两版 LR 轴的名次分别同为 41、54、151。该因子首位供体为 AT10、首位 LR 为 SDC2–PTPRJ，来源 Naïve T cells 和 T reg 载荷接近（0.700673／0.700177），靶群首位为 AC-gliosis-like 1。四轴首位标签拼接的 SDC2–PTPRJ／Naïve T cells／AC-gliosis-like 1 在 7 位供体均为掩码外。轴向排序可以定位因子特征，组装成具体通讯边还需回查掩码与供体原边。

L03 两条已检出的 SPP1–CD44 边在 7/7 供体均属于张量观测单元。按丙方 rank 5 最优分解，Stress-response TAMs → Gliosis-like 的因子 2 贡献在七供体的中位数为 0.542379，因子 1 为 0.004820。Angiogenic TAMs → Gliosis-like 对应为 0.472353 和 0.033929。表中单因子贡献为 `weight[f] × donor[i,f] × LR[j,f] × sender[k,f] × receiver[l,f]`，仅为拟合值分量；掩码外项保留标记。因作者缺独立权重，本表只算丙方分量。

- [双侧载荷的四轴键与分母](axis-key-coverage.tsv) · [各列范数](axis-norms.tsv) · [无配对项清单](author-unmatched.tsv)
- [全局与逐轴匹配](author-matches.tsv) · [全部候选相似度](author-cosine-grid.tsv) · [逐因子逐标签排序](author-label-ranks.tsv)
- 原尺度载荷 [供体](axis-0-loadings.tsv) · [LR](axis-1-loadings.tsv) · [来源](axis-2-loadings.tsv) · [靶群](axis-3-loadings.tsv)
- [作者工作簿定位与 SHA](author-source.json) · [供体边分量及掩码](candidate-components.tsv)

## 跨重启稳定性与例外

100 个重启均对齐至 seed 12 的降权重顺序；固定四轴等权的一套全局指派。每种子平均匹配余弦中位数 **0.888672**，P05 **0.844747**，最低为 seed 5 的 **0.818950**（损失 0.394157）。没有零支持因子。2,000 个轴×参考因子×种子记录中，有 650 项在改用逐轴指派时改配，有 1,145 项在全局对齐后首位标签发生变化。两类事件分别记录。同样的最佳模型可与作者高度一致，而重启分布仍显示具体标签对初值敏感。

- 相对稳定的例子为因子 1 的靶轴，中位余弦 0.999668，P05 0.996978。seed 9 保留首位 AC-gliosis-like 1（该因子靶轴余弦 0.999228），全局指派至原组件 1，若只看该轴则匹配原组件 4。
- 对齐规则无法解释全部变化。seed 40 的因子 4 在四轴的局部与全局指派均选组件 3，LR 首位仍由 GAS6–AXL 改为 LAMC1–ITGA1，余弦 0.740656，前五仅共有 1 个；供体 AT5、来源 Stress-response TAMs 和目标 AC-gliosis-like 1 首位保持。
- seed 99 的因子 1 在 LR 轴的单轴和全局都选组件 5，首位由 SDC2–PTPRJ 变为 PDGFC–PDGFRB，前五无重合，余弦 0.346604。全表最弱单轴为 seed 65 因子 1 来源轴（0.200596），首位从 Naïve T cells 转为 Angiogenic TAMs。

[逐种子逐轴对齐与首位标签](restart-stability.tsv) · [逐轴逐因子分布及最低值](stability-summary.tsv) · [种子误差与匹配强度](restart-summary.tsv)

## 图注

**Gliosis rank-5 agreement and sensitivity to initialization.** A, one minus cosine for each loading vector after a single four-axis match to the published model. B, final masked loss and mean matched cosine for 100 restarts relative to the minimum-loss fit (seed 12). C–F, axis-specific aligned cosines across 100 seeds per factor. Boxes span Q1–Q3, lines indicate medians, and whiskers span the observed range.

[SVG](main.svg) · [可搜索 PDF](main.pdf) · [300 dpi PNG](main.png)

## 隔离复跑

从仓库根调用。分析环境沿用 L05 搜秩的已验版本，绘图用 Python 3.12.14、冻结 17 包、系统 Arial。输出目录新建并独立缓存。

```sh
d=full-reproduction/C/L05-formal-v1
work=$(mktemp -d)
uv venv --python 3.12.14 "$work/plot"
uv pip sync --python "$work/plot/bin/python" "$d/plot-requirements.lock"
sh "$d/replay.sh" full-reproduction/C/environment/.venv/bin/python "$work/plot/bin/python" "$work/replay"
(cd "$d" && shasum -a 256 -c output.sha256)
```
