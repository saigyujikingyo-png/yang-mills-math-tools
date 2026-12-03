# Wilson 普通双圆的双向棋盘界、四分支与路径运输

[复算入口](math_tools/handoffs/2026-12-03/arm-transport/README.md) · [双向棋盘界](math_tools/handoffs/2026-12-03/arm-transport/SEAM.md) · [条件路径费用](math_tools/handoffs/2026-12-03/arm-transport/WORK.md) · [体积必要阶](math_tools/handoffs/2026-12-03/arm-transport/OBSTRUCTION.md) · [394 条真实路径](math_tools/handoffs/2026-12-03/arm-transport/MEASURE.md)

双向检验与有序积分可合用。即使消去奇点的噪声，本文指定的局域全扫路径在固定耦合、切换层数相对空间体积趋零时仍失去重叠。24 根和全部路径已重建。没有由换标频率推断真实纯度或质量隙。

~~~sh
sha256sum --quiet -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/arm-transport/check.py --lean
~~~
