# Wilson 同源空间块上端和热圆角度求积

[本轮工具卡与复算](math_tools/handoffs/2026-12-03/midpoint-block-upper/README.md) · [四片与局部块](math_tools/handoffs/2026-12-03/midpoint-block-upper/CELLS.md) · [真空差值上端](math_tools/handoffs/2026-12-03/midpoint-block-upper/SOURCE.md) · [角度求积](math_tools/handoffs/2026-12-03/midpoint-block-upper/QUADRATURE.md) · [原链回测](math_tools/handoffs/2026-12-03/midpoint-block-upper/MEASURE.md)

本包复核 ab9e6672 式 (9)，给出直接上控式 (8) 的同源局部差值。原两盒早期回测有正扣除，晚阶 Pz₂ 六词仍跨零。12³×6 树规范直方图门槛未实测。角度误差只涉及离散化。没有扩盒或连续极限结论。

在解包根目录运行以下命令，Lean 项可去掉。

~~~sh
sha256sum --quiet -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/midpoint-block-upper/check.py --lean
~~~
