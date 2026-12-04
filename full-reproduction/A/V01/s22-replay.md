# Fig. S22｜公开模块与分队列生存复算

出版物 MOESM4 PDF 第 35 页，图 a 左侧 OPC-like 对 Gliosis-hypoxia，右侧 NPC-OPC-like 1 对 Gliosis-hypoxia。Table S10 对应两个早期模块为 11、7，晚期为 2。两组分别比较，不把两个早期模块合成一组。

MOESM5 的 Table S10 实查只有 12 个有内容的模块（0–11），余行为格式化空白；与到件说明的 17 组有差异。论文附录正文第 315–318 行也写 12 个。保留全部 `Shared Genes` 及表内顺序。论文方法的跨克隆聚类依据每模块前 200 基因的 Jaccard 距离，另述元模块标记由各子模块前 50 基因按交叠编制。S10 无分值、逐子模块排名或 Fig. S22 专用名单。三个相关模块表列为 OPC-like 207、NPC-OPC-like 1 138、Gliosis-hypoxia 83 个符号；表内前 200 仅作位置截断敏感性，不能认证为原图的 top 200。

主复算从逐文件 SHA 核验的 STAR unstranded 计数获取基因符号，将同符号计数合并，按所有 Ensembl 特征总量每万归一后 log1p，再取可用基因均值。在每队列各自计算严格 >75 分位。主分析只取单一模块高分，双高和双低另列；TCGA 另做双高者取较高原分数的敏感性。输出每组成员、删失 KM、log-rank、每个模块的检测覆盖。该规范按公开阈值实现，无法确认原图对重叠组的完整细则。

- TCGA-CDR 283 例中，OPC-like 205/207、NPC-OPC-like 1 138/138、Gliosis-hypoxia 83/83 个符号可用。主口径两组分别 65/65 和 71/71 人，log-rank p=0.09234 和 0.04013。位置截断在本队列未改变主分析分组。原四标记结果仍保存在 `output/`。
- GDC CPTAC-3 扩充 GBM：202 个诊断病例、215 个已验证 STAR 文件，确定性选每人一个 Primary Tumor 文件后有 191 例，其中 190 例有可用 GDC OS。事件取死亡天数，存活取所见最大随访天数。
- Wang et al. Cell 2021 原参考集合由公开 `gbm_cptac_2021` 临床成员表定义，99/99 人可映射到上述 GDC 扩充分析。这里的 Wang 子集使用 GDC 计数与 GDC 端点。它是扩充队列中的一个子集，两组不相加。两套结果单列于 `cptac-expanded/logrank.tsv`。论文合并 n=235 的确切纳排、原评分及 top 200 名单尚无法恢复，因此不声明联合复现。

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
r=full-reproduction/A/V01
.venv/bin/python -B "$r/modules.py" data/cache/public_sources "$r/output/cohort.tsv" --out "$r/table-s10"
.venv/bin/python -B "$r/cptac.py" data/cache/public_sources --out "$r/cptac-expanded"
shasum -a 256 -c "$r/s22-replay.sha256"
```

## Cycling 补充敏感性

确认 17 是部分空间投影的列数，Table S10 为 12 组。Cycling（模块 0）193 个基因在 TCGA STAR 中均可用。按既定 >75 分位排除双高与双低，将 Cycling 与 Gliosis-hypoxia 单列作探索性对照。TCGA 两组各 63 例（p=0.02955），CPTAC GDC 扩充各 45 例（p=0.43272），Wang 成员子集各 22 例（p=0.65357）。Cycling 不进入 Fig. S22 的两项早晚模块主复算。

```sh
r=full-reproduction/A/V01
.venv/bin/python -B "$r/cycling.py" "$r/table-s10/scores.tsv" "$r/cptac-expanded/scores.tsv" --out "$r/cycling"
```
