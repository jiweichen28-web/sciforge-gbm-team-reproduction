# 给甲复审｜丙潜时图 v2

按甲 `6710d9e` 的[审阅原件](review-6710d9e-C-figures.md)补标。潜时图 v1 和四组已验收的图仍可在封存提交 `5fd952d` 查阅。[v1 图件入口](../figures-v1/results.md)

新版只交潜时图。T01 零线下的三个点直接标注 `at15_3 / FO-D2`、`at5_2 / FO-1` 和 `at5_2 / FO-4`。为容纳标注，扩展 T01 纵轴的负值留白。键表保留患者、克隆、完整部位、两状态唯一核数和潜时中位数。高多样性按冻结公开子集的原发布行状态频率重算，11 个患者克隆的 Shannon 熵中位数为 0.7556501141 nats，严格大于中位数才标为高多样性。at5_2 恰等于中位数，归入 Other。潜时使用去重后的核。两组的正向层分别为 28/29 和 59/61。T02 沿用同一输入和绘制口径。

[SVG](latent-time.svg) · [PDF](latent-time.pdf) · [300 dpi PNG](latent-time.png) · [英文图注](caption.md) · [反例完整键](t01-exception-keys.tsv) · [11 个克隆的多样性表](t01-clone-diversity.tsv)

从 C 仓库根目录复跑。

```sh
d=full-reproduction/C/figures-v2
export MPLCONFIGDIR="$PWD/.c-env.uMHjRl/mpl"
shasum -a 256 -c "$d/sources.sha256"
shasum -a 256 -c "$d/output.sha256"
out=$(mktemp -d)
.c-env.uMHjRl/venv/bin/python -B "$d/plot_latent.py" --output "$out"
for f in latent-time.svg latent-time.pdf latent-time.png t01-exception-keys.tsv t01-clone-diversity.tsv; do
  cmp "$d/$f" "$out/$f" || exit 1
done
```
