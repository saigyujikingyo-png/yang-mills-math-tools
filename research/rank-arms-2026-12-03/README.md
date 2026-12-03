# 一个普通热圆的独立重抽与局域源输出

[研究入口](math_tools/handoffs/2026-12-03/rank-arms/README.md) · [条件重抽](math_tools/handoffs/2026-12-03/rank-arms/POSTERIOR.md) · [局域源积分](math_tools/handoffs/2026-12-03/rank-arms/OUTPUT.md) · [端片移时](math_tools/handoffs/2026-12-03/rank-arms/ENDPOINT.md) · [表误差](math_tools/handoffs/2026-12-03/rank-arms/CELLS.md) · [同一 6⁴ 热圆复算](math_tools/handoffs/2026-12-03/rank-arms/WILSON.md)

两种互补的单周期读法。对条件亲和度，按真实标签独立重抽，保留正交乘作为分层残差的扣除。对局域源，用连续阈值积分消去完全独立的旁观态。单片自伴词可将试算移到端点，四词上界保留原分离位置。旧 16 条链只作方向诊断，未给各向同性连续族的共同谱隙。

~~~sh
sha256sum --quiet -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/rank-arms/check.py --full --lean
~~~
