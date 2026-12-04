# 扩围复跑附录｜新增公开输入

[源清单](public-input-sources.tsv) 以公开缓存目录为根，记载实际读取的文件、字节数和 SHA-256。原下载与投影脚本、Python 依赖版本及 Xenium 发布目录按后勤包原样归档。后勤包负责公共输入的准备；角色分析、模型拟合和互审的复跑命令及回执各自留档。[后勤包](public-prep/README.md) · [原包校验清单](public-prep/SHA256SUMS)

| 使用端点 | 发布版本及使用方式 |
| --- | --- |
| G01 / G02 | GBM-Space 门户 `EDFig9b_atlas_GBO_integrated.h5ad`，远端对象 40,815,560,940 字节。G01 用发布类目编码汇总 GFP 样本；G02 将同源 Day0 投影的 28,764 条记录按原行号与类目编码逐一核对。[角色复跑](A/gbo-key-update.md) |
| G03 | 同一 H5AD 的 `layers/counts` 供应 16 atlas、8 Parse 和 49 Xenium 批次的整数计数子集。独立发布 snRNA 对象提供 atlas 训练标签。整合对象的 2,346,252 条发布注释用于审计和事后预测对账。分片原行号、版本及 SHA 见各分片 JSON、[冻结训练清单](A/G03/short-run/inputs.tsv)及[训练回执](A/G03/README.md)。 |
| V01 | GDC CPTAC-3 公开 STAR 文件按 GDC 文件 ID、字节数和发布 MD5 固定 215 件，病例与文件查询快照一起登记。Wang 临床两表来自 cBioPortal Datahub `d6cc6fc7858b2226f7924958a5201c14c6422c05` 的 `gbm_cptac_2021`，按 Git LFS 内容指纹固定。GDC 查询为动态接口，空缓存重取后的文件集合及 SHA 须与冻结清单核对。[CPTAC 计数复算](A/V01/s22-replay.md) · [Wang 原终点复算](A/V01/wang-original.md) |
| 后续 Xenium | BioStudies S-BIAD2898 的目录和切片成员投影脚本随包保留。当前源表的 G03 Xenium 分片来自整合 H5AD；S-BIAD2898 的独立投影待相应角色回执明确实际读取的成员及 CRC 后登记。ZIP 外壳重打包可能改变时间戳，按成员校验。 |

在仓库根目录运行以下公开输入准备命令。独立缓存用于核验重取结果，角色复跑沿用上表冻结输入。

```sh
prep=full-reproduction/public-prep
(cd "$prep" && shasum -a 256 -c SHA256SUMS)
export GBM_PUBLIC_CACHE="$(mktemp -d)"
python3.12 -m venv "$GBM_PUBLIC_CACHE/.prep-venv"
py="$GBM_PUBLIC_CACHE/.prep-venv/bin/python"
"$py" -m pip install -r "$prep/requirements.txt"
"$py" "$prep/extract-public-gbo-codes.py"
"$py" "$prep/extract-public-gbo-day0.py"
"$py" "$prep/extract-public-gbo-obs.py"
"$py" "$prep/extract-public-gbo-counts.py"
"$py" "$prep/fetch-cptac-gdc.py"
"$py" "$prep/fetch-wang-cptac.py"
```

后勤交接记录确认 Day0 投影已在独立缓存中复跑，输出与冻结输入逐字节一致。Wang 两表已用固定发布提交在空目录重取并验证内容指纹。甲此次复核包内文件、实际缓存和冻结清单，沿用这两项后勤复跑回执。
