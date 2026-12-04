# V01｜生存图病例级补证

TCGA-CDR 与 Wang CPTAC 原临床的队列内比较，使用 Table S10 模块 7（NPC-OPC-like 1）和 2（Gliosis-hypoxia）。每个队列在有有效 OS 的病例中分别定第 75 百分位，以严格大于阈值判高。仅一个模块判高时入对应臂。病例表保留两个阈值相等标志及分组理由。等于某模块阈值时该模块不判高，另一模块仍可独立判高。

重算后 TCGA-CDR 为 71/71 人，log-rank p=0.04013。Wang 为 24/24 人，p=0.49286。两队列均无双高。Wang 原表有两例缺 OS，两个模块各有一例等于各自阈值。两队列的逐时点风险集、死亡、删失与曲线均匹配冻结图输入。作者 Fig. S22 的联合队列和原始 top 200 基因标签口径仍待核实，本图沿用本次队列内 Table S10 复算。

[病例级审计](cases.tsv)使用确定性 SHA-256 病例键，便于复跑对账。[Wang 原终点与 GDC 连接表](../../V01/wang-original/endpoint_join.tsv)按公开键保存，连同冻结分数、图件和附表均入[指纹清单](evidence.sha256)。

从仓库根目录运行：

```sh
d=full-reproduction/A/figures-v2/survival
shasum -a 256 -c "$d/evidence.sha256"
out=$(mktemp -d)
.venv/bin/python -B "$d/audit.py" --out "$out"
cmp "$d/cases.tsv" "$out/cases.tsv"
cmp "$d/summary.tsv" "$out/summary.tsv"
```
