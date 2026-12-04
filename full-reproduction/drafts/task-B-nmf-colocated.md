# 给乙｜S03/S06 独立 NMF 与作者配置对账

保留已运行的 sklearn 独立重估、所有检查点、种子、输入与运行指纹。该路线用 sklearn 默认 alpha_W=0 和独立 random_state 0–9。以独立重估名义交付完整 12 人、97 片范围；不要因本补单中断或覆盖它。S06 32 draws 空间主线照已裁定设置运行。

公开提交 75049439e7ee24ab4c10e5a807a3cadb5bddade0 的 notebook 2.3（SHA d8bbbafbb261bbf9da486e1f0a6a3d4f7dc11da8611cb82479ac92ba3a57b12f）零起始单元 3–4 调用 run_colocation / CoLocatedGroupsSklearnNMF，九个秩 10/12/14/16/20/25/30/40/50，各 10 次 restart，20,000 迭代上限，init=random，random_state=0，tol=1e−5，未传 alpha 或展示槽。乙当前 cell2location 0.1.5、sklearn 1.9.1 环境的源码默认 alpha=0.01，经 alpha_W 传入；每秩初始化一次全局 RNG，同秩 10 次 restart 连续消耗，展示槽默认 init_1。当前安装源码证据与作者运行环境身份分开。

请查作者实际 cell2location、sklearn 版本或提交及源码指纹。核对默认正则、RNG 重置位置、restart 顺序、求解器和损失、展示槽与载荷缩放。若作者版本无法锁定，将实测结果标为已核本地版本的 notebook 参数对照，列不可确认字段；若找到不同版本，逐项比较其实际默认值，优先以确证版本独立复跑。

至少对 AT14 已发布后验及有作者 rank 16 载荷可核的对象，另开目录实际调用 CoLocated 路径做 rank 16 的 10 次 restart，并输出 init_1、各次原始 W/H、迭代及误差、状态与点键和输入矩阵 SHA。在同一输入上分列独立 sklearn 重估、CoLocated 默认展示槽与发表载荷的因子匹配，报告对齐前后的方向、缩放、相似度、未匹配项和使用的选择规则。作者载荷只用于拟合后对账。AT14 新后验到齐后用同样规则报告其来源，不与已发布后验混用。先交可核 rank 16 回执，另列扩大至九秩和 12 人的输入可用性、版本限制、成本及可复跑入口。作者原载荷或版本缺失时，仍可交本地条件的独立对照并标出缺项。

参考参数并列：作者 notebook 2.1 单元 4/15 为 400 轮、10,000 参考 draws、q05_per_cluster_mu_fg，空间四片联合 6,000 轮，batch=ceil(n_obs/4)，空间 export_posterior(use_quantiles=True)。冻结 S06 主线用 400 轮模型的官方接口 32-draw q05；同一模型另导出 10,000 draws 签名作为对照，按前单不追加空间拟合。
