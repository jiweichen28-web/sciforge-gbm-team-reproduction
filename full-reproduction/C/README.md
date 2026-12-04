# 丙方全量复现阶段交接

只使用 C 工作区和经任务授权的 `data/cache/public_sources/` 发布方输入。未读取旧单实例复现的代码、结果或模型。任务来源见 `incoming.sha256`。发布归档的版本、字节数和 SHA-256 见各阶段 `publisher-inputs.tsv`，巨大 H5AD 读取自已核验归档的解包成员。

## 持久任务及复跑

macOS 的 launchd 任务标签为 `org.sciforge.gbm.C.full`、`org.sciforge.gbm.C.tensor.gliosis`、`org.sciforge.gbm.C.gbo`、`org.sciforge.gbm.C.gbo.integrated` 和 `org.sciforge.gbm.C.spacetree`。每个任务的退出状态和 PID 可用 `launchctl list <label>` 查询。勿在进程运行时重复启动同一流程。当前已核验的运行量以 `python3 full-reproduction/C/status.py` 实时回读为准，`stage-receipt.tsv` 是交付时快照。

- `sh full-reproduction/C/run.sh` 使用 `environment/.venv` 顺序运行两路 LIANA，并从 Other LIANA 的完整回执启动 Other 张量。Gliosis 张量由独立的 `run_tensor.py gliosis --dedicated` 进程接力，可与 Other LIANA 并行。两张量由文件锁互斥，旧 supervisor 即使读到此前调度命令也不能写 Gliosis。同一数据、掩码、轴和拟合参数经重建比对后保留既有配置摘要和种子回执。每次拟合使用一个 BLAS 线程和 nice 12。仅在 `pause-tensor` 存在或可用内存低于保守工作集门限时等待，不使用 CPU 百分比门限。阶段日志由 `/usr/bin/time -l` 记录峰值，张量种子单独记录 RSS、实际进程线程数、耗时、迭代和损失。
- 正式 LIANA 按论文补表 S11/S12 取七患者的类别。公开脚本的分组偏差逐组列在 `group_definition_audit.tsv`。门户字段缺少作者中间分组，按公开类别名合并血管标签和 Resident-TAMs，映射写入 `config.json`。输入为整数 UMI，合并同名基因、每核标准化至 10,000 后自然对数 `log1p`。整数值直接送入 LIANA 的试验出现反变换溢出，试验日志与早期作者代码分组结果单独保留在 `environment/diagnostic-author-script-gliosis/`，正式张量不读取该目录。正式使用 LIANA 1.2.0 `rank_aggregate` 的五个默认方法、consensus 库、0.05 表达比例、1,000 次置换和 seed 0。
- 每路每人有原始 UMI、送入评分的矩阵、标签和配对审计、完整边表和原子回执。张量使用本轮边的 `1−magnitude_rank`，保留至少三分之一患者的轴元素，缺失边按 Tensor-cell2cell 掩码保留未知。先跑快速 rank 5、8 审计，再跑 rank 1–15 每秩 20 个独立种子、Kneedle 选秩后 100 个种子，每拟合最多 500 次迭代、tol 1e−8。从 NPZ 回读并校验输入配置和 SHA 后才跳过已有种子。模型初始化为随机。
- 作者边和载荷只在独立结果完成后用于对照。命令为 `environment/.venv/bin/python compare_communication.py gliosis`，路径前缀均为 `full-reproduction/C/`。把路线改为 `other` 比较第二路，加 `--factors` 比较完成的载荷。Gliosis 的 36,450 个边键全部一致，七个患者的强度秩相关均大于 0.99999997。另输出逐细胞状态的直接 UMI 分子和阳性核数。
- `special/rebuild.py` 使用 Python 与仓库封存的科学依赖独立重做 K01、K02、K03、K05 和 T01/T02 的公开派生层。运行前需将 `spatial_data_visium_selected.tar.gz` 的 `anndata_selected/AT10-BRA-5-FO-1_2.h5ad` 与 `anndata_selected/AT15-BRA-4-FO-C2-S27.h5ad` 解包到 `special/public-selected/`。用同一环境运行 `special/extra.py` 可重做同部位潜时和模块区域相关。公共输入无 spliced/unspliced 层，未重新训练 Cell2fate。AT3 LCM 重做 35 ROI 的公布组成、树向量、Bray–Curtis 聚类及相关。WGS 源为受控 EGAD00001016155，未重新召回变异。
- `special/K06_repredict.py` 新拟合 AT10 的 kNN LabelSpreading，在公开 CNV 主成分和种子上重新预测及留部位测试。它是公开特征层的独立替代，区别于作者的全 CNV 维度 RBF 训练、重新估算等位基因或从原始 ATAC 分段调用。
- `special/L01_myeloid.py` 在门户原始 H5AD 成对提取病理覆盖及髓系丰度。原始模型未训练，结果为公开丰度层。
- `spacetree/run_spacetree.py` 构建 AT10 FO-1 的真值种子和 Visium 原始计数新对象。新训练 scVI 8 和公开 SpaceTree GAT2 30 epoch。将潜变量以 PCA 投影至两个维度，图注意力用 CPU 全图批次及克隆头。它是短训替代，区别于发表的 MDE、邻居采样和联合细胞类型头。公开模型代码固定为 `a9827306411c368a9c17715af2edd200a5102389`。
- `gbo/run_gbo.py` 以 Range 请求读取 S-BIAD2898 的 Xenium Zarr 表成员，每切片落盘后可恢复。HTTPS 重定向失败后使用服务器支持 Range 的公开 HTTP，分块遇到 502 时有退避重试。按论文 0.05 与作者代码默认 0.15 分别建凹壳，从坐标求离边距离与径向秩。E25 同步读取四个基因的直接分子计数，按 GFP 及上尾剪除复查。`gbo/public_integrated_obs.py` 另对门户 40.8 GB 公共整合 H5AD 做 HTTP Range 注释读取。该成品不作为模型权重或初值。Parse 上游序列源受控 EGAD00001016126，三模态 scANVI 新训练和 Day 0 公共注释分部位验证须按已落地的证据另行核验。

环境为 CPython 3.12.14，`observed-lock.txt` 固定实际软件；安装过程记录于各 `install.log`。Tensor-cell2cell 0.7.4 随包的旧 gseapy 1.0.3 在本机无匹配轮子，构建缺 Rust。保留可安装的 gseapy 1.3.2，该依赖用于富集，当前分解路径未调用富集。TensorLy 固定至 0.8.1。旧 LIANA 的其余兼容改动和报错均保留日志。模型、H5AD、检查点保留在 C 工作区，阶段摘要和代码适合本地 Git 交接。

公开整合对象的逐细胞注释已通过 Range 读出，并独立汇总为 2,346,252 条记录的 3,620 个分层。用 `gbo/composition.py` 分别重算已存的 GFP 筛选部分和 Day 0 Parse。Day 0 为 E25 15,963、E30 12,801 个注释细胞，E30 的门户原标签为 `E30 baseine`。整合对象的 GFP 子集分母不能代替同片全部细胞。G03 另由 `gbo/run_scanvi_trial.py` 从相同公共对象的整数 counts 层生成固定选择的试验输入，atlas 每状态最多 12，目标组的公开状态只用于取样和事后核对，训练时遮蔽。用 `spacetree/.venv` 运行。状态以该阶段自身回执为准。
