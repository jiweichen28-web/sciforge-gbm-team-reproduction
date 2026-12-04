# 甲方启动与输入门槛

作者公开仓库 HEAD 经 `git ls-remote https://github.com/BayraktarLab/GBM_space_paper HEAD` 核为 `75049439e7ee24ab4c10e5a807a3cadb5bddade0`，与本项目来源表一致。冻结输入校验命令 `python3 scripts/prepare/freeze_inputs.py --verify` 已退出 0。范围依据协调人交接的 `coverage-targets.tsv`，32 个编号逐一映射到 scope，另保留长模型和原始输入层。

A05 已用本工作区冻结的公开八标记投影及 v1 字典运行。逐一匹配 16,761 个 metacell，其中恶性 9,464 个、12 位患者。按患者和粗状态估计八基因 RNA–ATAC Spearman，856 行中 851 行可估计，少于三对或有一层常数的组为 NA。结果是公开投影层的描述性扩展。全矩阵及峰层归 M01/A06。

从仓库根目录复跑（Python 3.12，pandas 3.1.2，SciPy 1.18.1）：

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 .venv/bin/python full-reproduction/A/A05/run.py --out full-reproduction/A/A05/output
shasum -a 256 -c full-reproduction/A/A05/run.sha256
```

本工作区缓存实查只有八标记投影，未见两个完整 metacell H5AD 或 GBM 单核 UMI 包。来源清单的 cached 记录指向此前公开源采集状态，当前 A 工作区未收到相应完整文件。峰文件与 GBO 整合 H5AD 在清单标为 partial。Xenium 已有 S-BIAD2898 项目与文件目录，可定位公开分子文件，当前缓存未见其载荷。Ivy GAP GSE107559 和 TCGA-GBM STAR counts／TCGA-CDR 尚待匹配队列文件、版本和基因集。受控 EGA 与微活检 WGS 单列权限。各项到件前保留待运行状态。

甲分配 S01–S02、S10、S12、M01、G01–G03、V01。G03 的 ref-cap 12 短训与全输入模型分列。V01 固定删失 OS、纳排、模块基因覆盖、分组与敏感性后运行 KM 和 log-rank。共享主机上小型核对可并行，大训练按实际内存峰值排队。
