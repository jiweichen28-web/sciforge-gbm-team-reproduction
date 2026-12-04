# 独立复画

从交付根核对 SHA 并复画。Python 需安装 NumPy、pandas、Matplotlib。本批按 macOS 的 Arial Regular 绘图。

    shasum -a 256 -c files.sha256
    out=$(mktemp -d)
    python plot.py inputs "$out" --font /System/Library/Fonts/Supplemental/Arial.ttf
    diff -qr review "$out"
