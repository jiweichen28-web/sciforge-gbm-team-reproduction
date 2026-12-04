# AT14 Pyro 诊断复核｜预热批量 12

基线为 3a8e182。仅在隔离的 48 点、128 基因、四片诊断上重试。guide 预注册现在用与训练相同的完整 12 点 minibatch，仍在预热前保存并恢复 Torch、NumPy 和 Python RNG。复用已封存的第 5 轮诊断检查点和连续 10 轮对照，在新进程成功执行第 6–10 轮并导出同键 q05。

前五轮 ELBO 与连续对照逐值相同，两者最终框架步数均为 40。续训后五轮的 ELBO 最大绝对差为 273.865234375，48×3 q05 最大绝对差为 0.148563。34 个 Adam 参数名全部对齐，逐参数状态完全一致为 0/34，Pyro 参数与 Torch RNG 也不同，NumPy 和 Python RNG 一致。结果允许完成续训流程，但没有验证精确等价。最终 RNG 差异为观测结果，尚未定位偏差来源。

维持正式训练配置和分层记录，原型仍仅用于诊断。正式参考 PID 24837 核验时为 108/400 轮，S05 与发布丰度 NMF 均继续运行。未替换任何正式训练输入、输出或进程。

比较回执见 [batch12-comparison.json](resume-evidence/batch12-comparison.json)，续训 ELBO 和检查点哈希同目录。复跑时使用新输出目录：

```sh
r=$(cat data/cache/b-full-runs/resume-probe.path)
ref="$(cat data/cache/b-full-runs/stage-probe.path)/ref-export/signature.tsv"
out=$(mktemp -d)
py=data/cache/b-full-env/bin/python
env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 nice -n 15 \
  "$py" full-reproduction/B/AT14/probe_resume.py "$ref" "$out/resumed" --epochs 10 --resume "$r/first/checkpoints/last.ckpt"
"$py" full-reproduction/B/AT14/compare_resume.py "$r" "$out/resumed"
```
