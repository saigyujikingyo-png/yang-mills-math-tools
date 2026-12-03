# Wilson 带源慢跃迁与空间体积代价

[核验及两张工具卡](math_tools/handoffs/2026-12-03/slow-source/README.md) · [各向异性压力](math_tools/handoffs/2026-12-03/slow-source/PRESSURE.md) · [空弧与复幂](math_tools/handoffs/2026-12-03/slow-source/WINDOW.md) · [原场慢窗](math_tools/handoffs/2026-12-03/slow-source/SOURCE.md) · [空间求和](math_tools/handoffs/2026-12-03/slow-source/VOLUME.md)

比较同一源在原转移和保留矩阵中的慢跃迁，保留反向与阈值附近窄带。原作用上改进压力误差，给垂直空间差分与时间差分的平方和预算。两盒的普通零动量响应来自 64 条既有独立外链。没有新增生产链或四维质量间隙结论。

~~~sh
sha256sum --quiet -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/slow-source/check.py --lean
~~~
