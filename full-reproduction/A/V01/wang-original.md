# Wang 发表队列的原临床终点

公开临床样本表和患者表均通过发布 Git LFS SHA-256 和字节数校验。两表的 PATIENT_ID 集合相同，99 人均能一对一连接到已从 GDC STAR 计数独立算出模块分数的病例。GDC 扩充源中 215 个 STAR 文件涉及 201 个病例，主肿瘤规则后有 191 人，带 GDC OS 有 190 人。扩充队列与 Wang 发表成员分开登记。

Wang 终点从原表重建：Deceased 用病理诊断至死亡的天数，Living 用病理诊断至末次联系天数并标记删失。2 人缺原终点，主分析 97 人，其中 62 个死亡事件。与 GDC 对同一 97 人比较，事件不一致 8 人、天数不一致 19 人，逐例保留在 `wang-original/endpoint_join.tsv`。GDC 端点仅作为同病例替换敏感性，不填充 Wang 的缺项。

用相同 Table S10 可用基因、每万计数 log1p 后的基因均值和队列内严格 >75 分位单模块高分规则重跑。两比较依次为 OPC-like、NPC-OPC-like 1 对 Gliosis-hypoxia。

| 队列和端点 | 有效病例 | 前一比较两臂及 p | 后一比较两臂及 p |
|---|---:|---|---|
| TCGA-CDR | 283 | 65／65，0.09234 | 71／71，0.04013 |
| Wang 发表原临床 | 97 | 23／23，0.84535 | 24／24，0.49286 |
| 同 97 位 Wang 成员改用 GDC 端点 | 97 | 23／23，0.91750 | 24／24，0.51777 |

两个队列单列。论文联合 n=235 的确切纳排和原 top 200 仍待恢复。

```sh
r=full-reproduction/A/V01
.venv/bin/python -B "$r/wang_endpoints.py" data/cache/public_sources/cptac "$r/cptac-expanded/scores.tsv" "$r/table-s10/scores.tsv" --out "$r/wang-original"
shasum -a 256 -c "$r/wang-original.sha256"
```
