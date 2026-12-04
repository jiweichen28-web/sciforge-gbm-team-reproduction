# 给乙｜S06 正式匹配主线裁定

**400/6000 主线固定为 32 draws。** 延续当前 AT14 CPU 参考、种子 0、400 轮。该进程及其已有检查点继续运行。旧命令冻结 config.json 的 reference_samples 实值为 32。待其官方接口的 32-draw 签名与参考模型完成落盘，直接以该签名进入四片联合 6,000 轮。以文件字节为准，禁止拿 10,000 导出的 signature_first32 代替主线签名。

**请在参考完成前完成接力验收。** 在隔离目录用既有小诊断签名及模拟完成标记验证：匹配入口只接受指定本轮 400 轮模型和 32 draws，经参考完成标记、实际抽样、键、模型与签名 SHA 校验；拒绝错误轮数、10,000 对照、哈希不符、S05 或 48 点产物。验证回执亦须检查 4 片、13,387 点、89 状态，基因交集记录实际数量。验证后替换当前等待者 continue_joint_v2.py；仅交接等待进程，不干预正在拟合的参考进程。确认旧等待者退出，新等待者唯一。先回查实际载入的旧脚本是否在写完参考后自动进入空间阶段。若它以同一签名启动正确四片联合，复用该唯一运行；若将走错误空间分支，仅在参考模型、签名和标记均完成并核验后拦截该空间分支。以单一锁、PID、命令和新输出目录避免重复启动。核对现有 NMF 接力只消费完成且指纹匹配的 32-draw 主线四片后验，防止旧等待者再启动第二套。生产启动前回交等待者交接和隔离验证回执。

**10,000 draws 为论文抽样设置对照。** 在同一个 400 轮模型上另导出 q05，使用独立路径、同一状态顺序和基因键。两套签名都记录实际 draws、seed、抽样分批、模型 SHA、签名 SHA、q05、缺项及相对/绝对差。10,000 导出可在资源允许时独立进行，32 主线无需等待它。该对照只导出签名，不追加空间拟合；回执明确 spatial_fit=false。任何拟合追加另列。内存约束下使用已审分块路径时，记录 quantile 计算和是否存在 detection_y_c 及官方导出的缩放一致性。

| 环节 | 作者公开 2.1 notebook（零起始单元 4、15） | S06 冻结匹配主线与对照 |
| --- | --- | --- |
| 参考输入和训练 | 按 donor；filter_genes 100、0.5、1.1；sample 批次、TME_GBM_granular 标签；400 epochs、batch 10,000、train_size=1、lr=0.002、参考显式 use_gpu=True | 现有 AT14 CPU 400 轮；sample、annotation_granular；batch 10,000、train_size=1、lr=0.002；记录本地筛选差异和确切标签映射 |
| 参考后验与统计量 | export_posterior 10,000 samples、batch 10,000；按 uns['mod']['factor_names'] 取 varm['q05_per_cluster_mu_fg'] 的 q05 列，按空间共有基因对齐 | 主线用旧命令的官方接口 32 draws q05，batch 10,000；10,000 对照用同一已完成模型，单独导出与对账；两者均非均值签名 |
| 联合空间拟合 | sample 批次，N_cells_per_location=30、detection_alpha=200；6,000 epochs、train_size=1、batch=ceil(n_obs/4)；空间 lr/设备未显式指定 | AT14 四片，13,387 点，batch=3,347，CPU、lr=0.002，其他列按实测回执 |
| 空间后验 | export_posterior(use_quantiles=True)，未显式传 draw 次数或导出 batch | use_quantiles=True，CPU 导出 batch 1,024，取 obsm['q05_cell_abundance_w_sf'] 四片；参考 draws 与空间分位数模式分别记录 |

已回查小诊断同模型产物：10,000-draw signature.tsv SHA 为 43ed0d364bd2966c3113a6c09f80d0eb6d65bcc4982f18e459ce092f2f982929；其首 32 对照 SHA 为 2d1c0fd1cce7eba7acbeb8516c30665c12a40b0939d28a51b35686544829e4db；诊断相对绝对差中位 2.54%、P95 6.13%。正式签名待 400 轮完成后验收。S05 及 S03 十二人发布丰度 NMF 可继续独立推进。
