# 甲方启动与输入门槛

作者公开仓库 HEAD 经 `git ls-remote https://github.com/BayraktarLab/GBM_space_paper HEAD` 核为 `75049439e7ee24ab4c10e5a807a3cadb5bddade0`，与本项目来源表一致。冻结输入校验命令 `python3 scripts/prepare/freeze_inputs.py --verify` 已退出 0。范围依据协调人交接的 `coverage-targets.tsv`，32 个编号逐一映射到 scope，另保留长模型和原始输入层。

A05 已用本工作区冻结的公开八标记投影及 v1 字典运行。逐一匹配 16,761 个 metacell，其中恶性 9,464 个、12 位患者。按患者和粗状态估计八基因 RNA–ATAC Spearman，856 行中 851 行可估计，少于三对或有一层常数的组为 NA。结果是公开投影层的描述性扩展。全矩阵及峰层归 M01/A06。

从仓库根目录复跑（Python 3.12，pandas 3.1.2，SciPy 1.18.1）：

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 .venv/bin/python full-reproduction/A/A05/run.py --out full-reproduction/A/A05/output
shasum -a 256 -c full-reproduction/A/A05/run.sha256
```

公开输入已通过 `data/cache/public_sources/` 到件。两个完整配对 H5AD、58 GB 发布 snRNA H5AD、Ivy 三文件、GDC 283 个已验证 STAR 文件和 TCGA-CDR 均已有独立实跑；97 张公开 Visium H5AD 的目录计数已核。近期新增 GBO 发布 obs 类别与编码。结果、证据边界和命令见 [公开数据实跑](public-run.md)及[到件后续跑](source-update.md)。待到件或未跑的工作见面板验收表。

甲分配 S01–S02、S10、S12、M01、G01–G03、V01。G03 的 ref-cap 12 短训与全输入模型分列。V01 固定删失 OS、纳排、模块基因覆盖、分组与敏感性后运行 KM 和 log-rank。共享主机上小型核对可并行，大训练按实际内存峰值排队。
