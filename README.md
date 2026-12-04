# GBM-Space 三方计算复现

[英文正式报告](publication/report.md) · [独立图件及绘图数据](publication/figure-index.md) · [三方分工、交接与互审记录](publication/collaboration/README.md) · [科学家反馈如何进入三方任务](publication/collaboration/scientist-feedback.md)

甲负责单核和主持，乙负责空间病理，丙负责克隆与 RNA–ATAC。首轮围绕论文 Fig. 1–4，回答同病例部位异质性、分病理区缺氧状态及同一推定克隆内的状态组成。最终报告依据三个研究实体的独立产出和交叉复核。

使用主持人发放的 `sciforge-input-v1.1.tar.gz` 中的冻结数据。记录输入摘要、Git 提交、依赖和命令。用 `python3 scripts/prepare/freeze_inputs.py --verify` 核验 210 项输入。参数见 [analysis.yaml](config/analysis.yaml)。Hypoxic 1/2 的门户丰度列使用 ` (cell state)` 后缀，以状态字典为准。核用完整 `cell_id`，空间用 `section + spot_id`。RNA/ATAC 标记表覆盖八个预设基因。

甲先发版本化字典，乙给丙预先约定的病理规则。各研究实体在自己的工作区封存初稿后，再交换主分析及效应表。乙核查字典，丙独立复算假栅栏效应，甲抽查核与克隆连接。共同报告列明论文面板、分母、效应、反例、证据层级、文件和表键、复核人及修订记录。

[论文](https://doi.org/10.1038/s41586-026-11234-8) · [门户](https://www.gbmspace.org/) · [作者代码](https://github.com/BayraktarLab/GBM_space_paper)

## 从公开处理输入复跑

本仓库对应冻结清单的本地便携输入包为 `data/cache/gbm-team-input-v1.1.tar.gz`。包含 210 个公开处理输入及作者对照文件。文件角色和上游来源见 `data/frozen_inputs.tsv`、`data/sources.tsv`。冻结清单和归档指纹见 `verification/input-package.sha256`。

```sh
shasum -a 256 -c verification/input-package.sha256
tar -xzf data/cache/gbm-team-input-v1.1.tar.gz
python3 scripts/prepare/freeze_inputs.py --verify
python3 scripts/prepare/stage_review_inputs.py
uv venv --python 3.12 .venv
uv pip sync --python .venv/bin/python --require-hashes requirements.lock
```

逐角色运行说明和首稿在 `roles/A/`、`roles/B/`、`roles/C/`。互审文件在各角色的 `review/` 或 `peer_review/`。对账脚本经上面的命令恢复交接文件后可运行，指定角色的 Python 解释器可用共同的 `.venv/bin/python`。合并交接文件复跑乙的空间分析时，使用 `roles/B/inputs/A-state-dictionary-v1.tsv` 的原始文件。

```sh
.venv/bin/python roles/A/analyze.py
.venv/bin/python roles/B/analyze.py
.venv/bin/python roles/C/analyze.py
.venv/bin/python roles/C/spatial.py
.venv/bin/python roles/A/review/review_clone.py
.venv/bin/python roles/B/analyze.py --pathology-tolerance 2e-15 --out roles/B/peer_review/revised
.venv/bin/python roles/B/peer_review/reconcile.py
.venv/bin/python roles/B/peer_review/rerun_c.py
.venv/bin/python roles/C/review/reconcile.py
```

[Fig. 1–4 首轮归档](REPORT.md) · [三方会签](verification/signatures/) · [SciForge 项目验收](verification/sciforge-cloud.md)

[第二轮编辑归档](editorial/round-02/report.md) · [写作与图稿协作记录](editorial/round-02/revision-record.md)
