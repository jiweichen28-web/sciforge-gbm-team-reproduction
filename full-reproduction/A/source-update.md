# 公开输入到件后的增量复算

沿用首批 [原始 UMI、完整配对矩阵、Ivy、TCGA 与六切片实跑](public-run.md)。本次核实共享公开目录有 97 张 Visium H5AD。新增以下四项实际执行：

- S01 逐核对账发布 H5AD 和冻结投影。1,025,329 个完整键一对一，双方独有键均为 0。患者、部位、文库、恶性/TME 与两级状态六列均无冲突。
- M01 将全部 9,464 对恶性 metacell 按患者和文库映射至单核部位，覆盖全部 57 个部位。逐部位粗状态配对组均能找到 RNA 核分母，保留只有 RNA 核而缺 metacell 的组。
- G01/G02 从发布 H5AD 的四个公开类别编码列重算 2,346,252 行。类器官子集包括 Parse 84,135 行和 Xenium GFP 子集 1,236,788 行，无丢失状态或样本标签。按样本、条件和状态保存计数及分母。发布 Parse baseline 的 E25、E30 分别 15,963、12,801 行，保留 E30 的原发布拼写。GFP 结果的分母是已纳入的 GFP 子集；缺全母群和逐核键，无法估计全细胞 GFP 阳性率或连接逐核表达。G03 未训练，待整合表达与完整键。
- V01 在 283 例 TCGA-CDR 有效 OS 队列中，281 例也有可用的 GDC 终点。可配对病例事件和天数均一致。用同一 281 人与同一分组门槛重跑两套端点的 KM/log-rank，结果逐组一致。两例仍保留于 CDR 主队列。此项为 TCGA 四标记敏感性，原 Fig. 22 轨迹模块及 CPTAC 联合复现仍待输入。

从 A 根目录复跑：

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
src=data/cache/public_sources
r=full-reproduction/A
.venv/bin/python "$r/S01/compare.py" "$src/unpacked/snrna/GBM_space_snRNA.h5ad" data/cache/prepared/rna_obs.tsv.gz --out "$r/S01/output"
.venv/bin/python "$r/M01/site_coverage.py" "$r/M01/output/coverage.tsv" data/sample_map.tsv "$r/S02/output/groups.tsv" --out "$r/M01/site-check"
.venv/bin/python "$r/G01/published_obs.py" "$src/GBO_publisher_obs_codes.zip" --out "$r/G01/publisher-obs"
.venv/bin/python "$r/V01/endpoint_audit.py" "$src/tcga/followups.json" "$r/V01/output/cohort.tsv" --out "$r/V01/endpoint-check"
shasum -a 256 -c "$r/source-update.sha256"
```
