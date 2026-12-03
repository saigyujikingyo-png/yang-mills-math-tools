# 普通 Wilson 压力余项与短圆零频证书

[复算入口](math_tools/handoffs/2026-12-03/pressure-tail/README.md) · [余项判据](math_tools/handoffs/2026-12-03/pressure-tail/TAIL.md) · [原作用低耦合段](math_tools/handoffs/2026-12-03/pressure-tail/STRONG.md) · [三时距滤子](math_tools/handoffs/2026-12-03/pressure-tail/FILTER.md) · [反例](math_tools/handoffs/2026-12-03/pressure-tail/OBSTRUCTION.md) · [16 条新链](math_tools/handoffs/2026-12-03/pressure-tail/BOX.md)

同一裸终点上，未通过的尺寸满足加权能量上端的倒数和小于 50000/841。对 n≥512 的原倍距尺寸，v≤.60 可以确定性剔除。其余耦合尚缺统一预算。10×12³ 的 1536 帧只用于估计单点读数和整链噪声。

~~~sh
sha256sum --quiet -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/pressure-tail/check.py --full --lean
~~~
