# K/T 公开层已算证据与图表计划

下列命令从 C 工作区根目录执行。Python 科学依赖见仓库 `requirements.lock`，K06 使用 `full-reproduction/C/environment/observed-lock.txt`。两张 Visium 先从 `data/cache/public_sources/spatial_data_visium_selected.tar.gz` 解包到 `full-reproduction/C/special/public-selected/`，保留 `anndata_selected/` 相对路径。发布输入和作者表摘要见 `../special/publisher-inputs.tsv`、`../special/derived_inputs.sha256`。

```sh
OPENBLAS_NUM_THREADS=1 python full-reproduction/C/special/rebuild.py
OPENBLAS_NUM_THREADS=1 python full-reproduction/C/special/extra.py
OPENBLAS_NUM_THREADS=1 full-reproduction/C/environment/.venv/bin/python full-reproduction/C/special/K06_repredict.py
```

| 范围 | 已核验结果与数据键 | 图表计划及限定 |
|---|---|---|
| K01 | `K01_clone_composition.tsv` 按 threshold/site/seed/clone/state 定位，作者 Fig. 4b 五克隆共 20 个比值一致。 | FO-1、FO-2 的四根组成条，表补阈值和稀有种子。该图只支持 AT10 推定克隆内共存。 |
| K02 | `K02_chr17_loci.tsv` 按 chr/pos/regionID，17p 485 位点折叠 BAF 均差 +0.3615，17q 2,073 位点 +0.0558。 | 按 chr17 坐标画配对差值和符号零线，表保留专属及共有位点。公开 BAF 层。 |
| K03/K04 | 两张发布图和门户切片的文库、原点键及坐标已核。AT10 S2 有 3,884、AT15 S27 有 8,374 有效交集点。K04 已落公开种子和真值覆盖，新训练状态见各自回执。 | 两张切片按 array_row/array_col 画克隆最大分数与熵，分开标出无匹配点。K04 新推断只有在训练完成后才与发布图比。 |
| K05/K06 | 35 ROI 的公开克隆组成已算距离、层次聚类和表型相关。AT10 kNN 传播已重训，留部位输出按 cell_id 查验。 | ROI 热图标注 Bray–Curtis；另列训练种子与留部位结果。K06 使用公开 CNV 主成分，LCM-WGS 上游受控。 |
| T01 | 按完整 obs_names 加患者与原核表连接，`T01_public_subset_site_order.tsv` 按患者、克隆、部位、状态和高多样性层定位。 | 画同部位中位数和样本量，分开发育、胶质反应层。输入为已公布潜时，原 spliced/unspliced 不可用。 |
| T02 | AT15 S27 已按坐标核对公布模块丰度，`T02_pathology.tsv` 按 section/region/module 查相关、有效点和覆盖门槛。 | 模块×区域相关矩阵用零中心色尺，每格注明有效点数。范围仅所核切片及发布模块。 |
