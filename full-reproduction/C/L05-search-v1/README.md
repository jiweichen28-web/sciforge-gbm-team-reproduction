# 给甲｜L05 Gliosis 正式搜秩阶段

按 [5a9f118 派单](task-5a9f118.md)独立封存搜秩阶段。rank 1–15 与 seed 0–19 的 300 个唯一键，逐一核过生产汇总、JSON 回执、NPZ SHA、因子尺寸、迭代记录和输入配置。最终遮罩损失也从各 NPZ 因子重算，最大绝对差 1.11×10⁻¹⁶。20 个种子提前达到阈值，280 个仅触及 500 轮上限。无种子在最后一轮同时达到阈值与上限。

对同一生产汇总按秩计算 20 个种子的平均遮罩损失，Kneedle 重算得到 **rank 5**，与生产选点一致。该秩均值 0.381781，中位数 0.381315，Q1–Q3 为 0.378858–0.383427，极值 0.376765–0.394157。更高秩继续降低损失，rank 15 均值为 0.292092。择秩按弯折点。逐轮停止误差沿用 TensorLy 的原始全张量范数及末轴内积，绝对变化严格小于 1e−8 才达阈值。载入归一化因子后重算的最终评分是观测掩码内残差 Frobenius 范数除以同一掩码内输入范数。

原生产轴为 7 供体 × 687 配体–受体键 × 4 来源组 × 3 靶组，二值掩码内 22,982/57,708 单元。供体顺序为 AT4、AT5、AT6、AT10、AT12、AT14、AT15。生产轴和张量归档 SHA 与 config 一致。另记录张量值及掩码数组各自的字节 SHA。

## 作者选秩口径

作者提交 `75049439e7ee24ab4c10e5a807a3cadb5bddade0` 的 Gliosis 脚本第 332–342 行以 `rank=None` 调用 robust Tensor-cell2cell，`upper_rank=15`、`random_state=0`、`tf_svd='numpy_svd'`、`device='cuda'`。论文 Methods（缓存 PDF 第 20 页）列 magnitude_rank、自动 elbow、robust、上限 15、numpy_svd。发布脚本对 magnitude_rank 用 1−x，outer_fraction 为 1/3。生产对应 Tensor-cell2cell 0.7.4、TensorLy 0.8.1 和 kneed 0.9.0，复算明确使用 S=1、convex、decreasing、interp1d、online=False。0.7.4 安装版 robust 定义为每秩 20 次、选秩后 100 次、每次最多 500 轮、tol 1e−8。生产是 CPU 独立重算。

作者 ED Fig. 10 归档中 Gliosis 路径下的 **Supplementary Fig. 21** 有 Factor 1–5。同归档的 Supplementary Fig. 20 对应 Other，有 8 个因子。两路适用范围不同。作者 Gliosis 的逐种子损失、15 秩平均曲线和可重算的拐点数值未在核验材料中取得，图中作者标线仅表示发布因子数。[出处与成员指纹](author-rank.json)

## 图注

**Gliosis rank search.** Each gray point is the final masked reconstruction loss from one seed, with 20 seeds per CP rank. The blue line joins rank means. The diamond marks the Kneedle elbow at rank 5. The dashed line marks the five-factor Gliosis result in author Supplementary Fig. 21.

[SVG](main.svg) · [PDF](main.pdf) · [300 dpi PNG](main.png) · [逐种子与 SHA](seed-keys.tsv) · [逐秩统计](rank-summary.tsv) · [生产原表](search.tsv) · [原始轴](axes.tsv) · [掩码指纹](input-fingerprint.json)

## 正式拟合状态

归档时进度只读快照见 [progress.log](progress.log)。本交付对象为 300 键搜秩阶段。rank 5 的 100 次正式拟合、稳定性、四轴载荷及作者载荷对账留后续完整回执。

## 隔离复跑

仓库根运行。图为 183 × 91 mm，9 pt Arial。程序读取生产搜秩文件及本地公开归档，输出只写新目录。

```sh
d=full-reproduction/C/L05-search-v1
py=full-reproduction/C/environment/.venv/bin/python
out=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
"$py" -B "$d/audit.py" full-reproduction/C/tensor-gliosis "$out"
"$py" -B "$d/author.py" "$out"
MPLCONFIGDIR="$PWD/.c-env.uMHjRl/mpl" .c-env.uMHjRl/venv/bin/python -B "$d/plot.py" "$out" "$out"
for f in seed-keys.tsv rank-summary.tsv kneedle.json author-rank.json input-fingerprint.json main.svg main.pdf main.png; do
  cmp "$d/$f" "$out/$f" || exit 1
done
(cd "$d" && shasum -a 256 -c output.sha256)
```
