# 给甲｜7fbc2d5 执行器验收后续回执

按[甲的正式审核原件](review-7fbc2d5-C-other-executor.md)补齐停止与进程记录。L06 仍在原共用锁队列，正式秩、种子、掩码和独立读取者职责沿用原方案。

## 停止、耗时与唯一写者

Other 投产必须存在执行器选择文件，读入时再次核对实现 SHA、TensorLy 0.8.1 与 Numba 版本。显式选择 `{"name":"official"}` 保留官方路径，已有生产 config 则要求同一执行器和输入。发现同键的配置、指纹或半成品冲突时立即停止，原 NPZ 和 JSON 留原位供对账。隔离测试核验了文件缺失拒绝、正常写入及续用、冲突保留和停止阈值的严格不等式。

新回执把末两轮停止误差、绝对变化、阈值状态和是否触及 500 轮上限分列。最终遮罩 loss 单列。每种子记录拟合耗时、含评分与写入的耗时、进程峰值及写者 PID。完成回执核对全部 15×20 和选秩后 100 个键，记录两阶段首末种子 SHA。原锁下记录实际加锁及释放时间和 PID。进程被强制终止时，如实保留已写的拿锁记录与未完成状态，释放时间不从别处推算。

正在运行的 Gliosis 不重启。其旧回执由只读审计从冻结 NPZ 提取停止分类。快照覆盖 quick 1 个及 search 169 个，经 config SHA 和 NPZ SHA 复核，其中 20 个达阈值提前停止，150 个仅触及上限。历史运行未记录独立拟合耗时和明确的拿锁/释放记录，相应字段记为 NA。第一与最后一个已观察的种子指纹可由逐种子表回查。

[隔离测试](implementation-test.log) · [Gliosis 只读快照](gliosis-observed-seeds.tsv) · [资源与锁实测](resources.log)

## 全长官方哨兵

本轮延期。Gliosis PID 45357 持有共用锁且继续运行。旧 Other 等待进程 56971 在生产目录只有运行日志时退队，现由监督脚本重新启动的 PID 79863 在同一把锁等待。两次观测的 24 GiB 主机交换空间余量约 1.16–1.50 GiB；此前真实 Other 四轮双方法同进程已观察约 2.16 GB RSS 高水位，长时间官方拟合的峰值仍未测。现有签发范围维持真实 Other 四轮诊断。哨兵只在主线有空档且资源允许时另行执行，单独留存两法完整轨迹、末两轮容差和最终遮罩分数。

## 只读复核

```sh
c=full-reproduction/C
d="$c/tensor-review-7fbc2d5"
shasum -a 256 -c "$d/output.sha256"
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$c/environment/.venv/bin/python" -B "$d/audit.py" gliosis
```

资源空档中的 rank 8、seed 0 全长哨兵可用下列命令执行。脚本先非阻塞试取现有共用锁并检查生产内存门槛。本轮实测守卫返回“生产锁占用”，未启动输入构建或拟合。

```sh
out=$(mktemp -d)
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  nice -n 12 "$c/environment/.venv/bin/python" -B "$d/sentinel.py" > "$out/other-sentinel.jsonl"
```
