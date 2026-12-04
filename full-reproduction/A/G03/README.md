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
