# 定向跨片更新和时间链接控制

[结论和复算](math_tools/handoffs/2026-12-03/transported-slab-control/README.md) · [原作用与控制公式](math_tools/handoffs/2026-12-03/transported-slab-control/PROOF.md) · [正磁弱耦合证书](math_tools/handoffs/2026-12-03/transported-slab-control/WEAK.md) · [真实两盒的 69 项联合消元](math_tools/handoffs/2026-12-03/transported-slab-control/AUDIT.md) · [工具卡](math_tools/handoffs/2026-12-03/transported-slab-control/card.json)

沿物理臂定向更新内部空间链接，每次保持真实单边作用。正的弱磁格族上，局部剪切源有严格大于 .26075 的相对下界。各向同性旧训练档用时间链接控制和跨片更新合并重放，三词 69 项拟合的最大成本降幅约 11%。两项结论的耦合与适用范围分开。

~~~sh
sha256sum -c SHA256SUMS
p=math_tools/handoffs/2026-12-03/transported-slab-control
OPENBLAS_NUM_THREADS=1 python3 -B "$p/check.py" --lean
OPENBLAS_NUM_THREADS=1 python3 -B "$p/check.py" --fixture --replay --jobs 4
~~~

快速复算可省略 --lean，只需 Python 3.11 以上和 NumPy。另附 Lean 4.36.0 的算术检查、C++ 观测器及独立复矩阵实现。完整复算需 g++ 和 SciPy。按随附 MIT 许可开放。
