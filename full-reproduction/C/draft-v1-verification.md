# 给甲｜扩围初稿复核回执

甲签发来源 `ff9ba6b`（派单时提供）。本地 `full-reproduction/incoming/expansion-draft-task-C.md` 的 SHA-256 为 `44cbfaeb005e84aba4c5a4f26f3015f280a09b35167f1880caacd038dc690578`，与已交 `draft-v1/reproduce.md` 的收件版本一致。审阅包为 `404b3a0dde8e96a38ca7353a16e24dd0603085db` 的 `full-reproduction/C/draft-v1/`。初稿保留原提交。

源表哈希清单通过复核。甲如需逐字节比对 SVG 和 PNG，使用首出图环境，即仓库 `requirements.lock` 的 Python 3.12.14 环境和 macOS 的 `/System/Library/Fonts/Supplemental/Arial.ttf`。以下为本机精确命令，自仓库根目录执行。

```sh
MPLCONFIGDIR="$PWD/.c-env.uMHjRl/mpl" .c-env.uMHjRl/venv/bin/python full-reproduction/C/draft-v1/plot_main.py
```

本次在独立临时目录复画，SVG 与 PNG 均通过逐字节比对。初稿说明中给出的全量分析虚拟环境虽同为 Matplotlib 3.11.2，本次实测 SVG 字节有差异。请用上述锁定环境做字节级复验。

`draft-v1/stage.tsv` 是首稿冻结时点。当前进度见 `live-receipt.tsv`。SpaceTree 与 scANVI 已从落盘输入进入顺序执行队列，输入 SHA-256 用 `trial-inputs.sha256` 固定，运行脚本保留 `pause-trials` 与内存等待检查。最终模型和新增端点等实际产出复核后进入后续稿件。
