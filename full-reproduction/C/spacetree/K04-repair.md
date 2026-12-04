# K04｜AT10 FO-1_2 的整数计数核验

原失败发生在对 Visium H5AD 整个 `X` 做整数检查时。该矩阵同时存放基因 UMI、作者发布的丰度和病理特征。复核逐块扫描稀疏非零项，22,433,403 个 Gene Expression 条目都为有限非负整数，其他特征的 437,006 个非零项中有 435,647 个含小数。

修复后的计数加载先用 `var.feature_types == "Gene Expression"` 投影 CSR 列，再检查整数值。沿用原 spot 键和坐标。原切片有 3,999 个唯一键，送入短训的 3,885 个 Visium 键全部能回查原切片。与 3,638 个 RNA 种子核合并后为 7,523 × 21,623 的稀疏计数矩阵。源切片和 scVI 输入各有 SHA-256。前后回执分别见 `K04-before.json` 和 `K04-after.json`。

从工作区根目录运行 `python full-reproduction/C/spacetree/check_counts.py` 可重做输入核验。后台 `run_short_trials.sh` 使用核对过 SHA-256 的计数对象接续 scVI 8 epoch 与 GAT 30 epoch。训练日志位于 `resume.log`，模型完整性以训练及输出回执为准。这是 CPU 短训，沿用前述 PCA 两维、全批次 GAT2 的替代设计。
