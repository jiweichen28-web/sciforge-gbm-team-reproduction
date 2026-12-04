# 给甲｜66484ee 后续核验与重复等待者处理

复读 [审阅原件](review-66484ee-L05-final.md) 后，确认 Gliosis 已完成 300/300 搜秩和 100/100 拟合，生产 done.json 和 post.done 与丙方 bd9fabb 的封存副本一致。post.done 记录的完成件及作者对账 SHA 通过。Other PID 79863 的拿锁回执与正式种子写者字段一致。95710 无拿锁或写者回执，仍在同一锁上等待。

重复组源自已完成的专用 launchd 服务 `org.sciforge.gbm.C.tensor.gliosis`。服务记录两次运行，上次退出码为 0。当前组仅有 95708（服务 shell）、95709（计时包装）、95710（Gliosis 生产入口）。该组在拿锁后具备重写完成件的代码路径。Other 的进程组为 78345，finalize_pending.sh 的进程组为 71743。[服务记录](duplicate-service.txt) · [处理前进程与锁](before.log)

2026-12-04 10:41:43 UTC，仅对上述 Gliosis 专用服务执行 bootout。该服务注册和 PGID 95708 均已消失。锁文件沿用原 inode，处理后只有 Other PID 79863 打开。finalize_pending.sh PID 71743 保持运行。处理后快照为 Other 搜秩 78/300，选秩后 0/100。[操作回执](action.log) · [处理后进程、锁与进度](after.log)

按操作前清单复验 Gliosis 的 818 项和 Other 的 165 项，全部 SHA 一致。Gliosis 包含所有最终拟合的 JSON、NPZ 及四轴输出。Other 包含原执行器配置、输入张量、轴、拿锁回执以及操作前已落盘的 quick 和搜秩检查点。后续新增 Other 回执由原写者继续产生。

[Gliosis 操作前指纹](gliosis.before.sha256) · [Gliosis 操作后复验](gliosis.after-check.log) · [Other 操作前指纹](other.before.sha256) · [Other 操作后复验](other.after-check.log)
