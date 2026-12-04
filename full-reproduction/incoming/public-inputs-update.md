## 共享公开数据补充

以各角色工作区的 `data/cache/public_sources` 为起点。该目录的源数据只读用于输入，分析结果写入各角色工作区。

- `tcga/verified-counts.tsv` 含 283 个通过 GDC 原始 MD5 的开放 STAR 计数文件，`tcga/cases.json`、`tcga/files.json`、`tcga/followups.json` 为公共查询响应。根级 `tcga-cdr.xlsx` 为发布工作簿。
- `xenium/` 内已到件的 ZIP 为公开 BioStudies Zarr 表成员的传输子集。每份的源 URL、发布归档大小、成员数与本地 SHA-256 随同名 JSON。逐成员路径、展开大小和 CRC32 已对官方 ZIP 中央目录。只使用已验证成员，列出缺失切片。
- `GBO_publisher_obs_codes.zip` 由发布的 40,815,560,940 字节 H5AD 通过 HTTPS Range 直接读取。四列 study / batch_category / sample_name / predictions 以原始类别和编码保留所有 2,346,252 行原顺序。读取 NumPy codes 并用 categories 映射即可；文件含发布原址。SHA-256 74e28f13e8ea395ccc27a9a375796836cba133465b769417218833f9c6ad2c99。Xenium GFP 部分及 Parse 原发布注释可以按 study 和 sample_name 开始独立重算。暂无 cell_id 的完整逐行解码输出，所以需要逐核配对的任务须等键字段。完整贴标 obs 扩展另在提取中。
