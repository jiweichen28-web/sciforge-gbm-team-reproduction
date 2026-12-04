# 甲｜公开数据实跑记录

数据根目录 `data/cache/public_sources/`；公共来源一览及版本在 `publisher-files.tsv`，查阅时 SHA-256 为 `e53ed436bc06586ded8af202cb53cf9776288c592aaf18062ba3b1dcbfeb0a53`。未使用旧单实例复现的衍生结果。使用 Python 3.12、h5py 3.16.0、pandas 3.1.2、SciPy 1.18.1。GBO 额外安装 zarr 3.4.2。新中间对象和表存于各端点 output，命令从 A 根目录运行。

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
src=data/cache/public_sources
r=full-reproduction/A
.venv/bin/python "$r/S02/count.py" "$src/unpacked/snrna/GBM_space_snRNA.h5ad" --out "$r/S02/output"
.venv/bin/python "$r/S12/run.py" "$r/S02/output" --out "$r/S12/output"
.venv/bin/python "$r/M01/run.py" "$src" --out "$r/M01/output"
.venv/bin/python "$r/S10/run.py" "$src" --out "$r/S10/output"
.venv/bin/python "$r/G01/count.py" "$src/xenium" --files "$r/G01/output/inputs.tsv" --out "$r/G01/output"
.venv/bin/python "$r/V01/run.py" "$src" --out "$r/V01/output"
```

- S02 流式读取原发布 H5AD 的 raw/X。1,025,329 核、36,601 基因、998 个患者×部位×状态计数组，6,049,921,316 UMI 全守恒。S12 再从此对象算同部位其他恶性状态作参照的 3,944 条八标记直接 UMI 效应。程序交叠与完整程序复建仍待跑。
- M01 全部读取 16,761 对发布 metacell 矩阵，9,464 对恶性。RNA 3,192 特征、ATAC 24,919 特征，交集 3,160，得到 116 个汇总或患者内状态对照。此层使用发布矩阵，原始峰模型未重训。
- S10 从 Ivy GAP FPKM 按组织注释和肿瘤配对。122 个解剖区样本，10 个肿瘤有同肿瘤对照，输出 25,873 个基因的 log1p FPKM 区域差。作者特定基因程序与形态映射仍待核。
- G01 已从到件的六个 5101-plex 发布切片逐细胞重算，共 118,393 个细胞。保存 150 计数阈值前后层和发布 engrafted／预测标签，保留每切片指纹。此批仅覆盖到件 E25/E30 切片。Parse Day0 逐细胞源及 atlas+Parse+Xenium 组装尚未具备，G02/G03 没有训练回执。
- V01 读取 GDC 原始 STAR counts 并逐文件核对 manifest SHA，与 TCGA-CDR 按病例键连接，283 例有效 OS，227 个死亡事件。固定四个 Hypoxic 标记，取 log1p 每万计数平均，输出 KM、log-rank、中位数和上四分位分组及逐基因省略敏感性。论文方法使用 TCGA＋CPTAC、每轨迹模块 top 200；本地到件只含 TCGA 与 CDR，尚未固定作者轨迹模块列表和 CPTAC 联合队列。当前 p 值只用于 TCGA 标记敏感性。

`panel-acceptance.tsv` 按协调清单编号记实际状态。模型未运行、未结束及描述性子层均保留相应状态。

扩围新增的冻结缓存与后勤准备脚本见 [源清单](../public-input-sources.tsv) 和 [复跑附录](../public-input-replay.md)。
