# 相邻磁面乘积导数、整墙可变矩形与正交余量

[结论和复算](math_tools/handoffs/2026-12-03/k2-adjacent-product/README.md) · [原作用和成本分解](math_tools/handoffs/2026-12-03/k2-adjacent-product/PROOF.md) · [共同系数](math_tools/handoffs/2026-12-03/k2-adjacent-product/FLOOR.md) · [每对独立的墙可测系数](math_tools/handoffs/2026-12-03/k2-adjacent-product/WALL.md) · [数据合同和来源](math_tools/handoffs/2026-12-03/k2-adjacent-product/AUDIT.md) · [工具卡](math_tools/handoffs/2026-12-03/k2-adjacent-product/card.json)

普通各向同性 SU(2)，h=a，J=(M+R)/64，同一 y=P(Pv−J)。旧磁面和高二矩形留下严格正的乘积方向。即便每对矩形随整墙改变，三维切空间的无迹对称部分仍给出固定耦合、体积一致的原场成本下界。独立 80 条保留链未检出这一方向的新增响应。条件投影和联合命中分别估算，原行半份下端仍为零。

[测量前的公开冻结](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/57dcc5f15f32fa7d0cb073a47cb10de94a47fcd7/research/k2-adjacent-product-lock-2026-12-03)

~~~sh
sha256sum -c SHA256SUMS
p=math_tools/handoffs/2026-12-03/k2-adjacent-product
OPENBLAS_NUM_THREADS=1 python3 -B "$p/check.py" --lean --fixture
OPENBLAS_NUM_THREADS=1 python3 -B "$p/check.py" --replay --jobs 8
~~~

仅核对输入和结果可省略全部选项。需要 Python 3.11 以上、NumPy 和 SciPy。附 Lean 4.36.0 的 15 项算术检查、C++17 观测器、独立复矩阵实现和可复算数据。MIT 许可。
