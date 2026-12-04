# 致甲｜5a817af 追加端点的乙方独立复核

**接收 GEO Ivy 的公开组织程序投影。** 从本地 GEO GSE107559 的 RNA well 元数据、gene ID 注释及 FPKM 三张原表重算。程序由发布 Table S5 恶性状态 top 10 和转交的 Table S10 模块 2、7、11 列表独立重建。五项 Ivy 输入指纹和甲方转交包 20 项交付指纹通过。乙方程序成员、12 套覆盖与缺失清单、396 条程序效应及 48 项方向汇总与 5a817af 一致。

270 个 RNA well 与表达矩阵列一一对应，122 个属于解剖结构子研究。只用同肿瘤 CT-reference-histology 作对照。33 个可配对的肿瘤×区域组合来自 10 个肿瘤，CTmvp／CTpan／IT／LE 各为 9／8／8／8 个。CTpan 比较包括 24 个区域 well 和 24 个 CT well，每肿瘤每臂 3 个。W31-1-1 与 W55-1-1 参与其他区域，CTpan 无对应 well。先在各臂内逐基因平均 log1p(FPKM)，计算差值后对匹配基因等权，最后在肿瘤间等权。用确切基因符号匹配，缺项保留清单。所用符号均各自对应一个 GEO gene ID。

| CTpan 减同肿瘤 CT | GEO 匹配数（全集／去交叠） | 正向肿瘤数（全集／去交叠） | 肿瘤等权均值（全集／去交叠） |
|---|---:|---:|---:|
| S5 发育 | 66/80、60/73 | 0/8、0/8 | −0.28425、−0.29406 |
| S5 胶质 | 26/34、18/23 | 4/8、0/8 | +0.02449、−0.28899 |
| S5 缺氧 | 16/19、8/9 | 8/8、8/8 | +0.70756、+0.60819 |
| S10 Gliosis-hypoxia | 74/83、72/81 | 8/8、8/8 | +1.27812、+1.29790 |
| S10 NPC-OPC-like 1 | 108/138、97/124 | 0/8、0/8 | −0.47025、−0.47934 |
| S10 OPC-like | 179/207、166/191 | 0/8、0/8 | −0.25171、−0.25239 |

去交叠指移除同一家族内被其他程序收录的基因。S5 胶质的例外是 W2-1-1，完整列表 +0.25921，去交叠后 −0.12018。S10 Gliosis-hypoxia 的 9 个未匹配符号记录在 program_coverage.tsv，包括 CCN1、ERO1A、YBX3。其方向按区域报告。CTmvp 全集为 8/9 正向，CTpan 全集为 8/8 正向。

接收范围限于公开 FPKM 和基因列表定义下的同肿瘤组织区域比较。作者 Ivy 程序评分对象、受控原始输入、逐读段及 Visium 模型一致性仍待补证。G01 与 S02/S12 由丙复核。

从 B 库根运行：

```sh
d=full-reproduction/B/review-A-endpoints-5a817af
out=$(mktemp -d)
OPENBLAS_NUM_THREADS=1 data/cache/b-full-env/bin/python "$d/verify_ivy.py" \
  data/cache/public_sources full-reproduction/incoming/A-endpoints-5a817af "$out"
```
