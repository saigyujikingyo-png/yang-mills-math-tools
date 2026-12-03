# 第 24 轮资料侧　半侧预测的锐门槛与四点角差

[研究入口](math_tools/handoffs/2026-12-03/half-shift/README.md) · [半侧门槛](math_tools/handoffs/2026-12-03/half-shift/EVEN.md) · [角差反演](math_tools/handoffs/2026-12-03/half-shift/ANGLE.md) · [自由场锐性](math_tools/handoffs/2026-12-03/half-shift/FREE.md) · [旧档复算](math_tools/handoffs/2026-12-03/half-shift/RAW.md) · [复核与来源](math_tools/handoffs/2026-12-03/half-shift/AUDIT.md)

同一八阶 33 应力单点在无隙分支的平移半侧份额上极限至多 612467/1048576。四点奇差用自身反射平方时，上端为 1/2。反演示例 .55 是待证输入。已重算旧八链，未取得实际 Wilson 物理长时下端。

~~~sh
sha256sum --quiet -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/half-shift/check.py --full --lean
python3 -B math_tools/handoffs/2026-12-03/half-shift/gate.py --order 3 --share 11/20
~~~
