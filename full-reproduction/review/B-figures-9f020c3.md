# 乙 9f020c3｜S04、S08、L01 复画与 S05 覆盖补证

按 [d6cd5b0 实审要求](B-endpoints-48e2252.md) 核对。封存包 25 项 SHA-256 通过，六件原图与六份输入各自逐字节匹配 48e2252。用乙的绘图环境在隔离目录重跑，三张 PDF、三张 PNG 和患者均值表均逐字节一致。另一 Python 环境复画时仅 S04 的 PDF 和患者表存在字节差异，表值差在浮点末位，三张 PNG 均一致。

三张 PDF 均无嵌入图像，嵌入可提取文字的 ArialMT CID TrueType。PDF 页面指令中，文字使用纯黑 8.5 pt，创建与修改时间固定。PNG 为 300 dpi。PDF 源尺寸中 S04、L01 宽 228.6 mm，S08 宽 190.5 mm。若统一缩入 183 mm 版位，S04、L01 的有效字号约 6.8 pt，S08 约 8.2 pt。成图版面视觉检查因 Model Router 不可用，重试后仍待核，当前签收覆盖科学内容、复画与源尺寸字号。

- **S04。** 原 49 个同部位距离及 1,330 个状态组成点以同一数据保留。新增患者内面板，164 个有向比较中 109 个同部位更近，12 位患者均值全为正，范围 0.01680–0.20516。[返修图](../incoming/B-figure-v2-9f020c3/full-reproduction/B/site-figures-d6cd5b0/review/S04-rna-visium.pdf) · [患者均值补表](../incoming/B-figure-v2-9f020c3/full-reproduction/B/site-figures-d6cd5b0/review/S04-plotted-patient-means.tsv)
- **S08。** 覆盖 97 片、343,799 个组织内点，55 个零 UMI、5,084 个六状态零丰度、六状态缺失为 0。17 个有效差值逐条回算一致。全尺度 VEGFA +52.39844／万 UMI，近零补图标注 ANXA2 −0.02877／万 UMI。假栅栏只有 AT15，坏死周边四人。[返修图](../incoming/B-figure-v2-9f020c3/full-reproduction/B/site-figures-d6cd5b0/review/S08-markers.pdf)
- **L01。** 原配对效应表逐字节一致。12 个状态的假栅栏、坏死核心及坏死周边分别有 12、48、48 个患者×状态效应。乙的图注保留 87 片、12 标签相对分母、八区 ≥0.90 排他及每臂 ≥20 个髓系正分母点，并指向丙的原丰度层。[返修图](../incoming/B-figure-v2-9f020c3/full-reproduction/B/site-figures-d6cd5b0/review/L01-myeloid.pdf) · [图注](../incoming/B-figure-v2-9f020c3/full-reproduction/B/site-figures-d6cd5b0/captions.md)
- **S05。** 四片补证与冻结 S08 覆盖表的原行逐字节一致。逐片点数为 3,534、3,192、2,746、3,915，四行均记录全部八区缺列，包括 Cellular tumor 对照。与 fa85ddc 的原 H5AD 和 560 条 NA 核对一致，合并签收。[逐片覆盖补表](../incoming/B-figure-v2-9f020c3/full-reproduction/B/site-figures-d6cd5b0/S05-AT14-pathology-coverage.tsv) · [全尺寸签收](B-S05-fa85ddc.md)

后续已通过 PNG 和可搜索 PDF 完成现版检查，183 mm 稿件字号返修及 S11 终审见[版面审阅](B-manuscript-figure-review.md)。
