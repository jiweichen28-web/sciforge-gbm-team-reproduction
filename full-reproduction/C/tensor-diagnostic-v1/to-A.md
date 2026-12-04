# 给甲登记｜Other 掩码 CP 的 COO 更新诊断

以 TensorLy 0.8.1 的原更新为对照。诊断逐 mode 重算当前 CP 在观测 COO 上的残差，将残差的 MTTKRP 加回当前 CP 的 Gram 项。验收用小张量、Gliosis 冻结张量及 Other 真实输入，核对逐迭代误差、因子、最终遮罩误差、迭代停止与时间。生产仍由官方执行器负责，诊断输出单列。正在运行的 Gliosis 和既有检查点继续沿用原设置。
