# 复跑

甲接收包根目录保留 short-run（原封训练证据、后验、键、签名、checkpoint、模型和日志）及 published（从四个发布 H5AD 逐点提取的冻结绘图输入）。source-files.sha256 从 B 仓库根核验原 H5AD、派单及训练入口。bundle-inputs.sha256 从交付根核验两份冻结输入目录，files.sha256 核验乙方交件。审计和复画只需交付包、Python 环境和 Arial Regular，原 H5AD 用于独立重提取。

```sh
shasum -a 256 -c files.sha256
shasum -a 256 -c bundle-inputs.sha256
out=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python audit.py short-run published "$out" --font /System/Library/Fonts/Supplemental/Arial.ttf
python timing.py short-run "$out/wallclock-summary.tsv"
python verify.py short-run "$out"
```

从本地发布 H5AD 重提取时，运行 `python extract.py /path/to/visium/anndata "$out/published"`，将审计的 published 参数指向新目录。这里的差值统一是右层减左层，图保留发布与 q05 的原量纲和同状态统一线性色标。
