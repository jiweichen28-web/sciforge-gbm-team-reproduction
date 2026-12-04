# 乙 → 丙｜空间病理口径 v1

冻结输入为 sciforge-input-v1.1，基线 Git `2ec244b7106249848bbb06a350669e36278919d7`。本规格在查看效应前确定。

## 逐点文件与连接

- `data/cache/prepared/visium/<section>.tsv.gz` 的原始复合键为 `section + spot_id`。用 `patient, site, section, sample, sample_name, in_tissue, array_row, array_col` 审计，逐片以同名 `.metadata.tsv` 的 `patient, site, section, spots, visium_library` 核对，并用 `data/sample_map.tsv` 记录实体切片映射及歧义。
- 跨版本保留双方原始文件、切片名、barcode 和坐标。只有显式、一对一的切片映射允许比较共享 barcode，对共享键逐点核对 `array_row, array_col`。单独报告仅左、仅右、坐标冲突及缺坐标，冲突点排除跨版结论。原样保留 barcode 后缀。坐标提供交叉验证，连接以键为准。同一站点的不同切片仍为独立切片。
- 状态、空间龛和直接表达分别使用 `Cell state abundances::`、`Spatial niche abundances::`、`Gene Expression::`。直接表达另保留 `gene_umis`，按每万 UMI 计算，正深度且有限、非负才有效。状态最终映射用 `handoff/incoming/A-state-dictionary-v1.tsv`，归档原件、SHA-256 与冻结参考字典差异。

## 病理覆盖与纳入

- 仅纳入 `in_tissue=1`。以 `Histopath annotation overlap::` 各列的 spot 重叠分数判定。核心 `Necrosis`，周边 `Perinecrotic zone`，假栅栏 `Pseudopalisading cells around necrosis`，细胞性肿瘤 `Cellular tumor`。边缘及浸润分灰质和白质，名称见 `config/analysis.yaml`。病理覆盖按切片、患者、区域列出可用列、有效覆盖点、空值及重叠。
- 主阈值重叠面积比例 ≥0.90，另跑 ≥0.75。主口径在有数据的八个预设病理区域中仅允许恰一项达阈值，多重命中从各组排除。血管等其他标注保留为覆盖审计字段，允许作为并存标签。重叠敏感性口径逐个区域独立取达阈值点，同一 spot 可跨组，但组内只计一次。区域缺列记为未覆盖，存在列中的 NA 记未知，不能当作零。存在列中的显式零表示零覆盖。

## 分母与假栅栏对照

- 每点六状态为 Hypoxic 1 (cell state)、Gliosis-like、AC-gliosis-like 1、AC progenitor-like 1、AC progenitor-like 2、OPC-NPC-like 1。用各自原始丰度之和作该点分母，六列均须存在且为有限非负数；零分母、缺列或无效值的点不进入比例平均，逐项计数。比例为逐点归一化后算术均值，另算有效点上丰度的原单位均值用于判断组成变化与丰度变化。模型丰度单位按门户定义解释。直接标记的证据保留独立分母与覆盖。
- 同切片对照须两臂各至少 5 个对相应指标有效的点，报告逐片两臂点数和均值差。患者内主分析合并该患者所有覆盖切片，各臂至少 20 个有效点。Hypoxic 1 差值固定为假栅栏点平均比例减细胞性肿瘤点平均比例。患者敏感性分别用每臂 ≥5、≥10 和 ≥20，并组合重叠阈值与标签口径。另限同片合格切片计算，以检验跨切片覆盖的影响。
- 合并点差值在同一批合格患者中将各臂的点合并后分别取均值再相减。患者等权对逐患者差值取算术均值，不按点数、切片数或站点数加权。逐一排除每次去掉一个合格患者，对余下患者差值重新等权平均；无人可用时为 NA。逐患者差值 >0 为支持，=0 为持平，<0 为反例。支持比例以合格患者为分母，同时保留被排除患者及两臂点数。跨患者结果为描述性证据。
