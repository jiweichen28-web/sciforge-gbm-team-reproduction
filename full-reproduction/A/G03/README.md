# G03｜表达输入审计与训练验收

甲独立核验六份公开 Xenium GBO ZIP 的 SHA-256 和 CSR 计数。检查冻结单核 atlas 的 Ensembl 键，按发布切片读取 Xenium X 并计算每细胞 UMI、共享特征上的 UMI 以及 EGFP 检出。按发布 engrafted 标志及严格 UMI >0、>150、>300 分层。该检查使用公开输入和本轮甲方的 atlas raw/X 汇总。

- 六片共 118,393 个细胞，每片 5,101 个特征。精确 Ensembl 键共有 5,100 个，其中 5,098 个在本地发布单核 atlas 有非零计数。EGFP 在 Xenium 有独立特征，不参与 atlas 共享特征。
- 从 X 直接计算，阈值 >150 保留 118,362 个细胞，>300 保留 110,417 个。发布 engrafted 组相应为 8,043 与 7,496。EGFP 检出与发布 engrafted 标志分别记录，EGFP 检出本身不用于推定植入。
- 多数细胞的 X 行和与发布 obs.total_counts 不同。两者分开记录，阈值敏感性使用 X 直接计数。需要按发布预处理阶段核清 obs.total_counts 的生成口径，再用它重放作者 QC。

作者公开提交 `75049439e7ee24ab4c10e5a807a3cadb5bddade0` 的 `5.GBOExp.3.label_transfer_scANVI.ipynb`，SHA-256 `e51021aa38d9b78bb070ab3d40674a94990804f4689ac058ca7901f1f1d01283`。按零起始单元格 3–5，完整模型读取 Parse `adata_query_QC.h5ad` 和 Xenium `AT410_E25_E30_D7_D14_D28.h5ad` 的 `layers['counts']`，以及指定 `GBM_LEAP_annotations_v2.22_04_25.webatlas.h5ad` reference。单元格 12、13、24 配置 batch_category、phase、study 与标签，SCVI 使用 NB、gene-batch、50 epochs，继以 SCANVI 10 epochs。完整复跑还应验标签转移输出、可回读模型及批次、逐核键覆盖。

当前 Day0 Parse 包提供完整发布注释键，缺 Parse counts 和作者训练批次的表达。六个 Xenium 表仅覆盖部分切片，本地公开 atlas 也须与作者指定版本单列。乙可交 AT14 小参考诊断，作为资源和运行旁证，甲不沿用其模型或权重。当前状态为两模态表达门槛实查，三模态短训与完整训练尚未启动。

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 .venv/bin/python full-reproduction/A/G03/expression_gate.py data/cache/public_sources/xenium full-reproduction/A/G01/output/inputs.tsv full-reproduction/A/S02/output --out full-reproduction/A/G03/output
shasum -a 256 -c full-reproduction/A/G03/run.sha256
```

## 公开 counts 子集到件

已建立独立的 `train_sample.py`，验证每片 H5AD 和相邻 JSON 的 SHA、原始行号、矩阵维度、整数计数及 study/batch；H5AD 的 X 是发布 `layers/counts` 的子集。冻结预检快照含 8 个 Parse、24 个 Xenium、0 个 atlas 批次，共 4,096 个细胞、5,100 个特征。完整 16/8/49 计数批次通过检查后才执行三模态短训。参考标签按完整 cell_id 与本地独立发布 snRNA 对照，query 设 Unknown。发布预测只用于模型拟合后的对照。此批分片未携带 phase，预定短训仅用 study 作额外协变量，显式与论文设置分开。脚本默认 3+3 epochs、CPU 单线程、批大小 256，输出拟合历史、模型和逐核预测。到件预检尚无训练结果。

```sh
uv venv --python .venv/bin/python data/cache/a-g03-env
uv pip sync --python data/cache/a-g03-env/bin/python full-reproduction/A/G03/sample-requirements.txt
r=full-reproduction/A/G03
src=data/cache/public_sources
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 data/cache/a-g03-env/bin/python -B "$r/train_sample.py" "$src/GBO_published_counts_sample" "$src/unpacked/snrna/GBM_space_snRNA.h5ad" --inventory "$r/shard-preflight/inputs.tsv" --out "$r/shard-preflight" --check-only
```

完整清单到齐后移除 `--inventory` 和 `--check-only` 并指定新输出目录。需记录实际 epoch、检查点与运行回执后才验收短训。

## 三模态短训回执

完整 16/8/49 个批次到件后，甲用冻结的 73 份计数分片完成 SCVI 3 epoch 与 SCANVI 3 epoch。9,115 个细胞、5,100 个共同特征、14,148,834 UMI。Atlas 完整键与独立 snRNA 源中的文库和标签一致，query 一律使用 Unknown 训练。事后与发布标签逐键对账，Parse 677/1,024、Xenium 3,483/6,272 一致。Atlas 1,590/1,819 与发布标签一致，参考核参与拟合。这些比例衡量同一输入短训与发布分配的一致程度，不是外部测试准确率。

两份历史均含 3 个有限 epoch。重新加载本地保存的 SCANVI 检查点，9,115 个预测与保存值逐一一致。权重位于本地缓存，路径和 SHA 在 `short-run/checkpoints.sha256`。此次为 73 批次的固定小样本短训，缺 phase 协变量，批大小 256。完整论文输入规模和 50+10 epochs 均另计。

```sh
r=full-reproduction/A/G03
src=data/cache/public_sources
out=$(mktemp -d)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 data/cache/a-g03-env/bin/python -B "$r/train_sample.py" "$src/GBO_published_counts_sample" "$src/unpacked/snrna/GBM_space_snRNA.h5ad" --inventory "$r/short-run/inputs.tsv" --out "$out"
shasum -a 256 -c "$r/short-run.sha256"
shasum -a 256 -c "$r/short-run/checkpoints.sha256"
```

## 全量发布注释对账与独立预测图

核验发布完整 obs 压缩文件 SHA，与四列类目编码逐行对照，2,346,252 行均一致。以 study、batch_category、cell_id 检查键唯一，并按 publisher_row 核对三模态短训的 9,115 条记录和发布标签。三组实际计数输入分别为 atlas 1,819、Parse 1,024、Xenium GFP 6,272。完整发布注释未进入拟合。训练仍为甲方已回读的 3+3 epoch 检查点。

[短训预测组成图](full-key-check/main.pdf)只使用 `independent_prediction`，两条分别为 1,024 条 Parse 和 6,272 条 Xenium GFP 的 query 短训预测。按两组总频数展示六个最常见状态，其余并为 Other。该图描述固定抽样中的模型分配，样本、平台和细胞选择均不同，不能用两条之间的差异估计全量比例或时间效应。逐样本原始计数见 `full-key-check/independent_composition.tsv`。

```sh
r=full-reproduction/A/G03
.venv/bin/python -B "$r/published_keys.py" data/cache/public_sources "$r/short-run/predictions.tsv" --out "$r/full-key-check"
shasum -a 256 -c "$r/full-key-check.sha256"
```

协调人确认 73 分片完整到件后，甲重新核对当前目录与正式短训的 `inputs.tsv` 的文件集合。逐片现算 SHA、相邻 JSON、study/batch 与原行号全部一致，9,115 个发布行跨片不重复，分片均为 5,100 个特征。冻结短训确为这批数据，因此直接引用已回读的 3+3 epoch 结果。按 study 的实际行数分别为 atlas 1,819、Parse 1,024、Xenium GFP 6,272，独立训练标签键与事后发布预测对账仍分开。
