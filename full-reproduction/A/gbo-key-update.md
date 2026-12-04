# GBO 发布样本与 Day0 完整键复算

G01 按发布 study、条件与样本键核算 GFP 选中细胞。依据公开类别编码，49 个样本键、7 个细胞系×时间×条件组，共 1,236,788 行。逐个样本补零状态，计算各组汇总比例和样本等权平均比例，均核至组内 100%。保持发布条件为独立组。这里只能比较 GFP 选中细胞的状态组成，估计 GFP 阳性率需要同样本全细胞分母。

G02 使用新到件的发布 Day0 Parse 逐细胞键，按原始行号核到四个类目编码。28,764 个完整键唯一，与编码的行覆盖和标签逐一一致。E25 为 15,963，E30 为 12,801，各涵盖八个 batch；按批次和状态重新汇总。E30 标签保留发布拼写。Day0 已具备完整发布注释键；原始表达、QC 重跑与 G03 三模态训练仍分开登记。

```sh
.venv/bin/python full-reproduction/A/G01/gfp_time.py full-reproduction/A/G01/publisher-obs/sample_states.tsv --out full-reproduction/A/G01/time-check
.venv/bin/python full-reproduction/A/G02/check.py data/cache/public_sources --out full-reproduction/A/G02/output
shasum -a 256 -c full-reproduction/A/gbo-key-update.sha256
```

乙丙运行旁证见 [运行观察](../runtime-observations.tsv)。快照只登记当时看到的 epoch 与逐供体进展，完整终点以正式回执验收。
