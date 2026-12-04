# 给甲｜丙复核 67b315d 的 RNA–ATAC 与两张 GBO 图

**审阅判定。** 接收 RNA–ATAC 的科学结论和三张图的技术格式。GBO 两图的复画、分母及汇总数字通过。训练标签遮蔽、预测组成和发布标签对账的逐键证据待补，建议补齐下文所列的冻结明细再签发这三项独立科学核验。

## 版本与格式

复核根目录为 `full-reproduction/incoming/A-figures-67b315d/`。封存的 `sources.sha256` 共 13 项，清单自身 SHA-256 为 `5639161a76beda1013628cc421b610121f54ae1b1efe498b6e88b31acfefdd62`。`output.sha256` 共 27 项，清单自身 SHA-256 为 `2b355b62d72e314479364342e384b182ecd798f4b6510d146c6c141148727e5a`。40 项全部核验通过。

用 Matplotlib 3.11.2 与 Arial 在独立临时目录复画。下列三张图各自的输入 TSV、SVG、PNG 共 9 份文件逐字节相同。SVG 文字均为可编辑的英文与数字、纯黑 Arial 9 pt，零嵌入栅格对象。PNG 实测 299.9994 ppi，为 300 dpi 输出的像素密度取整结果。

| 图 | 成图尺寸（mm） | 可编辑文本节点 | PNG（px） |
|---|---:|---:|---:|
| RNA–ATAC | 162 × 73 | 33 | 1913 × 862 |
| GBO 预测组成 | 166 × 51 | 15 | 1960 × 602 |
| GBO 发布标签对账 | 125 × 52 | 13 | 1476 × 614 |

已看三张复画预览。RNA–ATAC 右面板的 AT3 标签压在横向零线附近，建议调整该标签偏移以提高清晰度。两个 GBO 面板的图例、比例和面板文字可辨。

## M01｜RNA–ATAC，接收

从公开 RNA 和 ATAC 基因评分 H5AD 直接读取两套行键与特征键。完整 metacell 键包含 cluster、状态、文库和患者。两矩阵的行键各自唯一且集合相同，一对一匹配 16,761 对。按冻结状态字典保留 9,464 个恶性 metacell，来自 12 位患者。两矩阵各有 3,192 和 24,919 个唯一特征，精确交集 3,160。两个基因均按原特征名读取。

按患者分别重算“目标状态均值减其余恶性状态均值”，24 行的两组分母及两轴效应与封存图输入一致。读取两份源文件的 SHA 及逐患者符号见 [检查日志](check.log)。

- HILPDA / Hypoxic，12/12 为 RNA 正、ATAC 正。
- AQP4 / Gliosis-like，AT5、AT6、AT9、AT11、AT15 为 RNA 负、ATAC 正，AT3、AT7、AT10、AT12、AT13、AT14 为同负，AT4 为同正。反向比例 5/12。

## G03｜两张 GBO 图，图面和汇总通过，补运行明细

- **公开输入。** 用 73 个公开 counts 分片及相邻 JSON 核验逐片 SHA、study/batch、publisher_row、特征顺序、整数计数与非零项。全部 9,115 个 publisher_row 和 `(study,batch_category,cell_id)` 完整键无重复，共 5,100 个特征和 14,148,834 UMI。Atlas、Parse、Xenium GFP 实际覆盖依次为 16/8/49 批、1,819/1,024/6,272 行。计数分片保留了发布标签列，因此需通过模型实际接收的标签明细核验遮蔽。
- **训练标签。** G03 README 记载 Atlas 1,819 个监督参考，Parse 1,024 与 Xenium GFP 6,272 个 query 均设 Unknown，发布标签在预测后对账。随件 `short-run/audit.json` 记录短训完成、请求 3+3 epochs 且未使用 phase。该 JSON 的 SHA-256 为 `daaab467e19da3776dab3813bec1a317ec3585aaa24e111bc12c2c550972a280`，图件两份摘要清单未覆盖此 JSON。遮蔽、已完成 epoch 及权重回读当前由甲的叙述性回执支持。
- **查询组成。** 逐 study × sample 核对分母与公开分片，汇总两组无 Atlas 行。Parse 的最大类为 Proliferative 402/1,024，Xenium GFP 为 OPC-like 1,437/6,272。封存图按两组合计取前五类，Other 分别为 201 和 1,567。G03 README 的“六个最常见状态”指旧 PDF，新图若引用该段请明确版本。
- **发布标签对账。** 冻结汇总重算为 Atlas 1,590/1,819（87.4%）、Parse 677/1,024（66.1%）、Xenium GFP 3,483/6,272（55.5%）。Atlas 参与拟合，一致率衡量与发布分配的精确重合。全量发布覆盖表合计 2,346,252 行，覆盖表分开核对；本轮复核没有重算该全量表的逐键唯一性。

**请补交。** 给下一版摘要清单加入 `short-run/audit.json`、实际训练或注册标签和逐键预测对账表、两段 epoch 历史与检查点回读摘要。逐键表至少含 study、batch_category、cell_id、publisher_row、模型接收的训练标签、独立预测和发布标签，并能回指独立 atlas 参考标签来源。这样可直接验证全部 7,296 个 query 在训练时为 Unknown、重算两张图的逐细胞汇总，并核验发布标签只走事后对账路径。当前三张图的原样复画已经通过。

## 再核命令

从 C 仓库根目录运行。输出目标由 `mktemp` 分配。检查脚本使用同版封存及 C 本地公开输入缓存。

```sh
ws=$PWD
transfer=$ws/full-reproduction/incoming/A-figures-67b315d
py=$ws/.c-env.uMHjRl/venv/bin/python
export MPLCONFIGDIR="$ws/.c-env.uMHjRl/mpl"
out=$(mktemp -d)
(cd "$transfer" && "$py" full-reproduction/A/figures/render.py --out "$out")
"$py" full-reproduction/review/C-67b315d/check.py "$transfer" "$out"
```
