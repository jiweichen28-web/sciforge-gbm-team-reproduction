# 给甲｜掩码 NNCP 的 COO 等价诊断

[登记原件](to-A.md) · [逐例比较](comparison.tsv) · [小张量轨迹](small.jsonl) · [Gliosis 轨迹](gliosis.jsonl) · [Other 短基准](other.jsonl)

以 NumPy 后端、TensorLy 0.8.1、单线程、随机初始化为对照。每个 mode 都使用已更新到该 mode 的因子。先求当前因子的 Gram 分母，再在掩码为 1 的 COO 坐标计算观测减重构的残差，并聚合其 MTTKRP。两项相加得到原语义下的补齐张量 MTTKRP。更新前分子、分母各自应用相同的机器 epsilon。迭代误差使用更新最后一轴之前的 MTTKRP 与更新后的最后一轴内积，范数使用未修改的原始全张量。归一化因子、最终遮罩误差仍由原 TensorLy / Tensor-cell2cell 路径计算。

比较逐轮误差轨迹、停止轮数、按列归一化后的因子和权重、最终遮罩误差。小张量秩 1、3、5，Gliosis 秩 1、5、7，各用 seed 0、7 和 500 轮上限。Other 使用生产口径重建 `7 × 1889 × 20 × 24`、866,373 个观测单元，秩 1、8、15，各用 seed 0、7。每个 Other 配置做两次四轮短测，并反转两方法的测量顺序。计时为拟合耗时，排除共同的最终评分，以及单列的 COO 建表与首次 JIT 编译。短测用于测差异和性能，正式模型误差与选秩只在完整运行后报告。

Other 的 COO 四轴坐标和观测值共约 33.1 MiB。它们在同一进程中复用。Gram 乘法更新不再构造完整补齐张量或展开 Khatri–Rao 中间量。输入及最终评分仍使用原密集对象。轨迹记录的 RSS 为双方法同进程高水位，不能分别归因。

## 结果及投产决定

| 输入与实测配置 | 停止轮数 | 逐轮误差最大绝对差 | 因子最大绝对差 | 最终遮罩误差最大绝对差 | 拟合加速范围 |
|---|---|---:|---:|---:|---:|
| 小张量，六组 | 全部一致，46–500 | 4.17×10⁻¹⁴ | 2.11×10⁻¹⁴ | 1.67×10⁻¹⁶ | 3.57–8.02 倍 |
| Gliosis，六组 | 全部一致，490–500 | 8.44×10⁻¹⁵ | 9.55×10⁻¹⁵ | 1.11×10⁻¹⁶ | 7.29–11.02 倍 |
| Other，六组 | 四轮短测均跑满 | 3.05×10⁻¹³ | 1.50×10⁻¹⁵ | 1.11×10⁻¹⁶ | 14.93–34.51 倍 |

Other 单次 COO 建表 0.067 秒，首次 JIT 0.714 秒。高秩短测在两种执行器的最终遮罩损失一致至输出精度。浮点求和顺序有差异，以上为实测误差和停止模式。

Other 采用冻结的 [执行器配置](../tensor-other-executor.json)，其中固定执行器源码 SHA、TensorLy 与 Numba 版本。正式生产输入回执生成时，执行器标识纳入原有 config SHA，续跑须与已封存配置一致。原官方路径仍由同一程序支持。Gliosis 沿用已启动的官方执行器及既有检查点。Other 共用锁仍由 Gliosis 持有，旧 Other 等待进程在没有写入任何生产检查点时退队，已用新配置重新排队，未并行启动第二个拟合写者。

诊断读取的原生产代码见 Git `dd248d2:full-reproduction/C/run_tensor.py`，SHA-256 为 `165b4e13e222ba8451931683385e3e33ab2477a797b66ec7cb60e7d7c0a2bf76`。

## 复跑

从 C 仓库根目录，写入隔离目录。基准时间受同机负载影响。

```sh
d=full-reproduction/C/tensor-diagnostic-v1
py=full-reproduction/C/environment/.venv/bin/python
out=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMBA_NUM_THREADS=1
shasum -a 256 -c "$d/sources.sha256"
for route in small gliosis other; do
  nice -n 12 "$py" -B "$d/bench.py" "$route" > "$out/$route.jsonl" || exit 1
done
python3 "$d/verify.py" "$out"
```
