# 给甲｜丙方独立图集输入准备

本目录按已验结果准备了 16 张复用表。文件名是临时数据标识，正式图名、面板安排和版心待甲统一图清单。出图交独立 PDF、SVG、300 dpi PNG 和逐图数据表，英文标签、纯黑 Arial、按实际版位最小 8 pt。

| 主题与封存版本 | 可复用表和口径 |
|---|---|
| Gliosis rank 5 四轴／作者（bd9fabb，甲 66484ee） | `plot-data/l05-axis-[0–3]-loadings.tsv`、`l05-author-matches.tsv`、`l05-axis-key-coverage.tsv`、`l05-factor_weights.tsv`。供体／LR／来源／靶各 7／687／4／3 键，双方完全重合；使用同一全局因子指派。作者独立权重缺项。 |
| SPP1/CD44 直接 UMI（dd248d2） | `plot-data/l02-spp1-cd44.tsv`。28 行为两条边×七供体×两端，`n_cells`、`umis`、`positive_cells` 分列。两条边共享同一 Gliosis-like 靶组的 CD44；若单独画接收组点，每供体只画一次。 |
| 类器官径向（5fd952d，甲 6710d9e） | `plot-data/g04-main.tsv` 为 40 片、全标注、凹包 0.05，保留状态及对照分母与缺值；两种包络和 GFP 分层见原 `figures-v1/gbo_state_input.tsv`。`plot-data/g05-sensitivity.tsv` 为 16 片 E25 发布 engrafted 阳性细胞的原始及剪尾结果，含两种包络。正值表示偏内。 |
| AT3 各克隆状态相关（5fd952d，甲 6710d9e） | `plot-data/k05-roi.tsv` 含 14 个克隆条目，每项 34 个共同 ROI。组成另有 35 ROI，保留相关比较自己的分母。 |
| AT10 同部位克隆共存（292c83b） | `plot-data/k01-same-site.tsv`。>0.90、RNA 恶性、发布联合与预测标签一致，按部位×克隆计算粗状态组成。支持条件为状态至少 10 核且至少 3%。FO-3、FO-4 的 clone 0 为零分母，应画为无可估计组。 |
| 87/90 同部位潜时（1918ea5，甲 f0d32f8） | `plot-data/t01-paired-strata.tsv`。每行一个患者×克隆×部位双状态层，保存两端去重核数、中位数、差值和多样性标记。三个负向键与封存反例表一致。 |
| B/C 假栅栏独立核对（65dd807） | `plot-data/bc-palisade-*.tsv`。主比较为病理覆盖 ≥0.90、排他、患者两臂各 ≥20 点。全片主比较仅 AT15：B 26/14,435、+17.9414 个百分点，C 与容差均 26/21,522、+17.4100。限同片 C 与容差为 26/33、+14.9203；B 无合格组。患者和切片表保留掩码规则及分母；差异点用原 `roles/C/review/changed_spot_keys.tsv.gz` 回查。 |

从仓库根重建到新目录。脚本只读冻结输入。

```sh
d=full-reproduction/C/atlas-prep-v1
out=$(mktemp -d)
shasum -a 256 -c "$d/sources.sha256"
.c-env.uMHjRl/venv/bin/python -B "$d/prepare.py" "$out/plot-data"
diff -r "$d/plot-data" "$out/plot-data"
(cd "$d" && shasum -a 256 -c output.sha256)
```
