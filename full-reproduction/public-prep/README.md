# 扩围复现的公开输入

这些命令从公开发布服务器取得计数与元数据。缓存默认在 Git 忽略的 `data/cache/public_sources/`，用 `GBM_PUBLIC_CACHE` 可指定其他共享路径。用 Python 3.12 和同目录依赖版本运行。

```sh
prep=full-reproduction/public-prep
cache=${GBM_PUBLIC_CACHE:-data/cache/public_sources}
mkdir -p "$cache"
cp "$prep/xenium-publisher-catalog.tsv" "$cache/xenium-publisher-catalog.tsv"
python "$prep/extract-public-gbo-codes.py"
python "$prep/extract-public-gbo-obs.py"
python "$prep/extract-public-gbo-day0.py"
python "$prep/extract-public-gbo-counts.py"
python "$prep/project-xenium-gbo.py" --transport-http
python "$prep/fetch-cptac-gdc.py"
python "$prep/fetch-wang-cptac.py"
```

GBO 整合 H5AD 的来源为 [GBM-Space 数据门户](https://www.gbmspace.org/#supplementary)。标签导出保留发布行顺序。短训用 `layers/counts` 的发布整数计数，按固定种子选原始行，文件附有基因维度、原行号和传输 SHA-256。

Xenium 切片目录来自 [EMBL-EBI BioStudies S-BIAD2898](https://www.ebi.ac.uk/biostudies/studies/S-BIAD2898)。程序将 HTTP 字节区间与发布文件长度逐段核对，取逐细胞表、空间坐标及分析所需的 E25 计数。每份投影的回执含原发布表路径、成员未压缩字节数、CRC32 和传输 SHA-256。重新打包的 ZIP 可能使用新的时间戳，复核内容需比对成员路径、字节数和 CRC32。

CPTAC 原始 STAR 计数由 [NCI GDC CPTAC-3](https://portal.gdc.cancer.gov/projects/CPTAC-3) 提供。逐个文件匹配发布大小和 MD5 并记录 SHA-256。Wang 等（2021）的 99 人来源名单取自 [cBioPortal 的公开研究](https://www.cbioportal.org/study/summary?id=gbm_cptac_2021)，计数及 GDC 端点按患者键重新对账。
