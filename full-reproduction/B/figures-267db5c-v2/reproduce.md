# 乙方病理补图单项返修

依据甲 6710d9e 的审阅原件，SHA-256 为 11c0ee207ec6e5d68a2d5665b09323e2107e612ff62614c797887717949dacc2。

新增独立的面板 A 补图，保留 v1 四面板原版。此目录 pathology.pdf、pathology.png、caption.md 已逐字节与 v1 对账，见 original.sha256。v1 冻结输入及其哈希仍见 ../figures-267db5c-v1/。A 的两个 AT15 效应、B 的权重反号、C 的对照复用与距离数据、D 的 Ivy 数据沿用原面板。

新图以 threshold + rule + region + scope + minimum 定位冻结表，分母 12 来自全队列切片审计。条高取 n_patients，标注为合格数／12。逐患者正向计数与合格数一致，病例键和两臂点数保存在 support_input.tsv。覆盖门槛 0.75 和 0.90 是病理重叠比例。排他标签规则一致。同片范围先筛每片每臂至少 5 个有效点，再用横轴的患者门槛。版面为 105 × 71 mm，英文 ArialMT 9 pt，纯黑文字，300 dpi PNG。

从 B 根目录执行：

```sh
d=full-reproduction/B/figures-267db5c-v2
shasum -a 256 -c "$d/source_inputs.sha256"
.venv-b/bin/python "$d/prepare_support.py"
out=$(mktemp -d)
.venv-b/bin/python "$d/plot_support.py" --out "$out"
cmp "$out/support.pdf" "$d/support.pdf"
cmp "$out/support.png" "$d/support.png"
shasum -a 256 -c "$d/files.sha256"
shasum -a 256 -c "$d/original.sha256"
```
