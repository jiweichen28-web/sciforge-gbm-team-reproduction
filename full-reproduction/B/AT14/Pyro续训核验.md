# AT14 Pyro 优化器及续训核验

正式参考第 90 轮的检查点（序列化 `epoch=89`，`global_step=360`）已固定副本。该文件的 `optimizer_states` 在本次反序列化中外层有一项，其中实际 `state` 为空，只有一组占位参数。该项来自 scVI 1.3.3 的 Lightning 步数计数占位优化器。更正此前“有一组优化器状态”的说法：文件内没有本次拟合的 Pyro Adam 状态，亦未验证从它精确续训。字段和哈希见 [序列化审计](resume-evidence/serialized_states.json) 与 [检查点摘要](resume-evidence/checkpoints.sha256)。

独立用 48 点 × 128 基因的四片诊断比较 5 轮保存、跨进程续至 10 轮和连续 10 轮。使用相同模型、数据、学习率 0.002 和种子。当前版本实际 SVI 优化器位于 `PyroTrainingPlan.optim`，与 `plan.svi.optim` 为同一对象。原型在 CPU epoch 边界将真实优化器、Pyro 参数表及 Torch、NumPy、Python RNG 写入本地临时文件，再原子替换滚动检查点。5 轮与连续 10 轮均完成，反序列化证实 34 个参数具有 Adam 的一阶、二阶矩和步数。

跨进程恢复初次在 Lightning 严格加载时遇到尚未注册的 AutoNormal guide 键。一次诊断重试将预注册移至载入前，但单行预热在 cell2location 的 Pyro plate 调用处出现零维索引错误。没有恢复后的 ELBO 序列或后验可供等价比较，因此 **恢复尚未验证**。原型及失败证据保留在 [pyro_resume.py](pyro_resume.py)、[probe_resume.py](probe_resume.py) 和 [诊断错误](resume-evidence/resume-errors.log)，正式训练入口未采用原型。

核验时正式参考仍到 96/400 轮，S05 在自己的参考阶段已写出两轮墙钟。两者均继续运行，S05 后验仅属于 S05。正式 6,000 轮空间仍按原定入口、原定模型与学习率运行并保存标准滚动检查点和逐轮日志。当前日志不应被解释为精确可续训证据。
