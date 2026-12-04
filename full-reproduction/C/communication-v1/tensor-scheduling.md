# L05/L06 正式张量运行回执

Other 的 LIANA 源已收到完整 7/7 供体总回执。以生产构建规则、单线程和低优先级独立预检。该进程只在本目录输出 JSON，不写生产输入和拟合检查点。

| 路线 | 形状（供体 × 配对 × 来源 × 靶组） | 掩码内 / 总单元 |
|---|---:|---:|
| Gliosis，生产输入回执 | 7 × 687 × 4 × 3 | 22,982 / 57,708 |
| Other，完整源只读预检 | 7 × 1,889 × 20 × 24 | 866,373 / 6,347,040 |

Other 的 float64 张量与 int64 掩码各为 50,776,320 B，合计约 96.8 MiB。预检实测峰值 RSS 为 800,276,480 B（约 763 MiB），仅覆盖输入构建。生产代码的 Other 拟合准入阈值为 2 GiB 可用内存，覆盖按每单元 128 B 计算的约 775 MiB 工作区估计。实际最大秩拟合峰值仍待正式进程测量。

**调度决定为维持原队列。** 本机 24 GiB 物理内存。只读预检期间观察到交换空间占用 18,687–19,043 MiB，总量 19,456 MiB，最低仅余 413 MiB。此时存在持续内存压力，数据构建的峰值不足以确认两路长时拟合并行的资源余量。检查时 Gliosis 持有既有共用锁，Other 已由原监督脚本进入同一锁的等待队列。继续保持每路单写者。

两路均沿用 `outer`、`outer_fraction=1/3`、原缺边掩码、rank 1–15 各 20 种子、选秩后 100 种子、每次最多 500 轮。封存时 Gliosis 已有 121/300 搜秩、0/100 选秩后回执。Other 已预检形状，等待共用锁，正式拟合计数为 0。正式张量证据仍按各自完成回执验收。

[Other 预检实测](tensor-other-preflight.json) · [状态快照](tensor-stage.tsv) · [Gliosis 输入回执](../tensor-gliosis/input-receipt.json)

```sh
d=full-reproduction/C/communication-v1
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  nice -n 12 full-reproduction/C/environment/.venv/bin/python -B "$d/tensor_preflight.py" other
```
