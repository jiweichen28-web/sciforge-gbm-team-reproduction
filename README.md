# GBM-Space 三方计算复现

甲负责单核和主持，乙负责空间病理，丙负责克隆与 RNA–ATAC。首轮围绕论文 Fig. 1–4，回答同病例部位异质性、分病理区缺氧状态及同一推定克隆内的状态组成。最终报告依据三个实例的独立产出和交叉复核。

使用主持人发放的 `sciforge-input-v1.1.tar.gz` 中的冻结数据。记录输入摘要、Git 提交、依赖和命令。用 `python3 scripts/prepare/freeze_inputs.py --verify` 核验 210 项输入。参数见 [analysis.yaml](config/analysis.yaml)。Hypoxic 1/2 的门户丰度列使用 ` (cell state)` 后缀，以状态字典为准。核用完整 `cell_id`，空间用 `section + spot_id`。RNA/ATAC 标记表覆盖八个预设基因。

甲先发版本化字典，乙给丙预先约定的病理规则。各实例在自己的工作区封存初稿后，再交换主分析及效应表。乙核查字典，丙独立复算假栅栏效应，甲抽查核与克隆连接。共同报告列明论文面板、分母、效应、反例、证据层级、文件和表键、复核人及修订记录。

[论文](https://doi.org/10.1038/s41586-026-11234-8) · [门户](https://www.gbmspace.org/) · [作者代码](https://github.com/BayraktarLab/GBM_space_paper)
