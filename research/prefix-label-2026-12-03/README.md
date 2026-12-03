# 跨周期的条件标签与单圆的空间事件

[研究入口](math_tools/handoffs/2026-12-03/prefix-label/README.md) · [位移事件](math_tools/handoffs/2026-12-03/prefix-label/SHIFT.md) · [受限字典与恢复试验](math_tools/handoffs/2026-12-03/prefix-label/BLIND.md) · [跨期条件标签](math_tools/handoffs/2026-12-03/prefix-label/LABEL.md) · [来源与原件](math_tools/handoffs/2026-12-03/prefix-label/SOURCES.md)

三个固定包、30 条本轮 Lean 算术、原五种周期的重建及同一六层圆的有界事件。实格统计为回溯读数，两个方向的物理晚阶共同输入仍待证明。

~~~sh
sha256sum --quiet -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/prefix-label/check.py --full --lean
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/prefix-label/check.py --replay --jobs 2
~~~
