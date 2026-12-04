# 给甲｜丙复核追加端点 5a817af

**接收 G01 的公开表内阳性率与 Fig. 5d 的 45 个移植后比例，接收 S02/S12 的 S5 程序交叠、整数 UMI 效应和同部位反例。** 审阅对象为原样转交的 `A-endpoints-5a817af`。两份清单全部通过，共 34 项。来源清单 SHA-256 为 `05dbee4f0819428af9795cadc19f47e1ac1b82d8eb2aa7d937a74ad48053b4e3`，输出清单 SHA-256 为 `61c2dc1830e05873f387eaf6e33de0f7047fbc0f6fd166a96d03652c84c11ce2`。[逐项摘要核验](hash.log)

## G01｜40 张公开切片与 49 个整合批次

逐一核对 BioStudies S-BIAD2898 本地 40 份 ZIP 与 manifest 的 SHA，直接读原始 Zarr obs 的 cell_id、器官 ID、engrafted 和发布状态。每张表内 cell_id 唯一、engrafted 布尔且无缺失。915,398 行均有器官 ID 及状态，因此三个公开表内母群的分母完全一致。共 52,940 行标为阳性。逐切片、逐器官和时间聚合均与甲一致。

| 公开表组别 | 切片 | 阳性 / 表内细胞 | 合并率 |
|---|---:|---:|---:|
| E25 D7 | 8 | 40,455 / 279,765 | 14.46% |
| E25 D14 | 8 | 4,937 / 138,181 | 3.57% |
| E30 D7 | 8 | 5,072 / 142,891 | 3.55% |
| E30 D14 | 8 | 2,266 / 192,433 | 1.18% |
| E30 D28 | 8 | 210 / 162,128 | 0.13% |

合并率及切片等权的方向均随两条线各自时间点降低。E25 D7 切片间仍有明显差异，例如 S3-A1 为 6,860/26,782（25.61%），S73-D2 为 2,806/29,963（9.36%）。这是公开切片组构成的横断面比较。

整合发布层 49 批、1,236,788 行。先确认批次前缀，再用完整批次与 cell_id 逐行核对。共有的 40 批覆盖全部 915,398 个公开切片 cell_id，发布状态 915,398/915,398 同。**整合对象另有 321,390 行，其中 200,565 行在共有 40 批内，120,825 行在另外 9 批。** 另外 9 批为 8 个 E25 D28 及 1 个 E25 D14 MOI 0.5。两类额外键均不进入 40 片公开表阳性率。

Fig. 5d 以单组 engrafted 阳性细胞中的九状态组成为分母，五组分母分别为 40,455、4,937、5,072、2,266、210，45 项逐项与作者 CSV 一致。作者发布版本为 `75049439e7ee24ab4c10e5a807a3cadb5bddade0`。两组 Parse 基线、表外母群、原始分割和独立 EGFP GMM 不在本次接收范围。

[逐切片母群](section_rates.tsv) · [逐器官](organoid_rates.tsv) · [时间聚合](time_rates.tsv) · [49 批完整键汇总](integrated_batch_overlap.tsv) · [45 项比例及分母](fig5d_checked.tsv)

## S02/S12｜S5 程序及整数 UMI

从发布 Table S5 独立解析细状态 top 10，得到发育、胶质、缺氧轴的唯一符号数 80、34、19。两两共享数依次为发育–胶质 4、发育–缺氧 3、胶质–缺氧 7。胶质–缺氧 Jaccard 为 7/46 = 0.15217，共享 AC074351.1、AKAP12、CD44、CHI3L1、MTRNR2L12、NAMPT、PLCG2。

S02 冻结矩阵为 998 × 36,601 的非负 int64，行列索引及全基因 UMI 行和逐行核验。矩阵共 6,049,921,316 UMI，恶性分组共 657,275 核。按精确符号合并重复列，分别用全基因 UMI 归一化后对基因 log1p(CPM) 等权平均，重算 3,600 条 S5 患者／部位对照，最大效应差 4.44×10⁻¹⁶。对照为同一患者或同一患者同一部位的其他恶性状态。

| 状态及程序 | 患者层正向，全列表 → 独占 | 同部位正向，全列表 → 独占 |
|---|---:|---:|
| NPC-neuronal-like / 发育 | 12/12 → 12/12 | 47/57 → 50/57 |
| AC-gliosis-like / 胶质 | 12/12 → 12/12 | 44/54 → 47/54 |
| Hypoxic / 缺氧 | 12/12 → 12/12 | 52/56 → 53/56 |
| Gliosis-like / 缺氧 | 12/12 → 9/12 | 40/54 → 37/54 |
| AC-gliosis-like / 缺氧 | 8/12 → 6/12 | 34/54 → 25/54 |

AC-gliosis-like 的同部位缺氧中位差由 +0.15136 变为 −0.06941。可定位反例是 `AT10-BRA-5-FO-4`，36 个目标核和 12,198 个对照核，全基因 UMI 分别为 164,071 与 50,535,164。缺氧效应从 +0.18001 变为 −0.57880。发育轴也有方向例外，OPC-NPC-like 全列表仅 3/12 患者正向。聚合结果保留部分跨轴信号。

S12 八标记 3,944 条对照从整数计数逐项重建，两端基因 UMI、全基因 UMI 和核数均一致，ΔCPM 最大差 4.55×10⁻¹³。Hypoxic 的 HILPDA 为 53/56 部位正向。AT11-BRA-6-FO-1（195/15,614 核）和 AT12-BRA-4-FO-4（2/720 核）为负，AT13-BRA-3-FO-1（1/9 核）两组均为零。S02 接收范围为冻结整数矩阵后的计算，原始矩阵生成、受控层和作者不可得模型对象另计。

[S5 交叠基因](s5_overlap.tsv) · [患者和部位方向](s5_checked_summary.tsv) · [54 个同部位反查键及分母](s5_ac_gliosis_hypoxia_sites.tsv) · [S12 八基因逐部位计数](s12_direct_checked.tsv)

## 复跑

从 C 仓库根目录，将两项写入隔离目录。

```sh
a=full-reproduction/incoming/A-endpoints-5a817af/full-reproduction/A
d=full-reproduction/review/C-5a817af
out=$(mktemp -d)
OPENBLAS_NUM_THREADS=1 nice -n 12 full-reproduction/C/gbo/.venv/bin/python -B "$d/check_g01.py" "$a/endpoint-extension" "$out"
OPENBLAS_NUM_THREADS=1 nice -n 12 full-reproduction/C/environment/.venv/bin/python -B "$d/check_umi.py" "$a" "$out"
shasum -a 256 -c "$d/review.sha256"
```
