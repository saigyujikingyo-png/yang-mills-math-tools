# 同一传播态的四阶矩与三向交叉项

[结论与复算](math_tools/handoffs/2026-12-03/reflected-fourth/README.md) · [端片热迹分摊](math_tools/handoffs/2026-12-03/reflected-fourth/DUAL.md) · [同态四阶矩的反射读法](math_tools/handoffs/2026-12-03/reflected-fourth/MEASURE.md) · [原档、误差和复查](math_tools/handoffs/2026-12-03/reflected-fourth/AUDIT.md) · [工具卡](math_tools/handoffs/2026-12-03/reflected-fourth/card.json)

固定原波 r₁=P⁸v−P⁴J，J=(M+R)/64。给定原纯度事件，6³ 的三向平均平方词延时矩≤11.13 或等时矩≤108.71，已足以推出双端桥方差占比大于四分之一。4³ 若另有交替份额≤1/4，门槛为 4.96 和 15.63。数表为有理条件证明。原格回溯的统计精度尚不足以验证这些条件。

保留原一格 192×96 及四格两盒各 48×64 的验收区间，补齐三向全交叉，公开首次偏差与重新内扫后的同外场对照。单个负读数不能充作总体上界。

~~~sh
sha256sum -c SHA256SUMS
p=math_tools/handoffs/2026-12-03/reflected-fourth
OPENBLAS_NUM_THREADS=1 python3 -B "$p/check.py" --lean --fixture
OPENBLAS_NUM_THREADS=1 python3 -B "$p/check.py" --replay --jobs 8
~~~

快速检查可省略全部选项。Python 3.11 以上、NumPy。附 Lean 4.36.0 的 16 项算术检查，完整复算需要 g++ 和 C++17。MIT 许可。
