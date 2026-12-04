# L05 搜秩图｜便携环境与复跑回执

补证响应甲 `6e794dd`。[审阅原件](review-6e794dd-L05-rank.md)及原图提交 `56ea118` 保留。固定入口调用原封存审计和绘图脚本，读取冻结的 300 个搜秩种子及公开作者材料，另建输出目录及其专用的 `mpl/` 缓存。

## 从仓库根复跑

使用 Python 3.12.14。分析解释器沿用独立科学环境，两个解释器均以显式参数传给入口。绘图版本锁列出完整的 17 个安装包。需要系统可用的 Arial 和 Poppler `pdftotext`。字体由本机授权安装，实际加载路径及 SHA 写入回执。

```sh
d=full-reproduction/C/L05-search-portable-v1
work=$(mktemp -d)
uv venv --python 3.12.14 "$work/plot"
uv pip sync --python "$work/plot/bin/python" "$d/plot-requirements.lock"
sh "$d/replay.sh" full-reproduction/C/environment/.venv/bin/python \
  "$work/plot/bin/python" "$work/replay"
(cd "$d" && shasum -a 256 -c output.sha256)
```

分析环境的实测版本、绘图环境的完整安装锁核对、Arial SHA 和 PDF 提取工具版本见 [environment.txt](environment.txt)。[comparison.tsv](comparison.tsv) 逐件保留冻结与复跑 SHA，覆盖五件表及回执和三种图。[audit.log](audit.log) 记录停止分类和从已封存因子重算损失的误差。

本补证只涵盖已接收的搜秩与图件。正式拟合的只读进度另见 [progress.tsv](progress.tsv)，待 100 次完成后再核验载荷、稳定性及作者对账。
