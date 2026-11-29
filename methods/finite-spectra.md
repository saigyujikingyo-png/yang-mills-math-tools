# 有限谱的精确有理纯度与长圆证书

Lean 形式化

## 假设

xs 是以真空权 1 归一的有限非负有理激发权列表。三热迹插值只需各时长使用同一谱。长圆收缩另要求各项 ≤1，d<1，1−d≤purity(xs)，(1−d)q≥d，整数倍数 k≥1。

## 结论

记 Z(mr)=1+Σxᵐ。三热迹满足 Z(2r)³≤Z(r)²Z(4r)，故 u(2r)≥u(r)。例如激发权 1/2、1/4 给出 u(r)=3/7、u(2r)=13/21。长圆另有 Σxᵏ≤qᵏ 且 1−purity({xᵏ})≤2qᵏ。取 d<1/2、q=d/(1−d) 即有 q<1。命令 bound 可产生带此假设的 Lean 实例。

## 适用范围和待证输入

用于算术检查、有限谱模型和有界截断。真实紧群有限格的转移也可有无穷谱；真实谱、尾余量、连续相提取均需单独建立。

## Lean

`YMTools.sum_nonneg` · `YMTools.purity_nonneg` · `YMTools.short_circle_weight` · `YMTools.long_circle_weight` · `YMTools.purity_to_long_circle` · `YMTools.purity_deficit_le` · `YMTools.long_circle_deficit` · `YMTools.dyadic_trace_interpolation`

[Source](../math_tools/lean/YMTools.lean)

## 可复算代码

- [math_tools/lean/YMTools.lean](../math_tools/lean/YMTools.lean)
- [math_tools/lean/Audit.lean](../math_tools/lean/Audit.lean)

## 外部参照

- 正转移的物理时间、规范投影和内积。 [Lüscher 1977，Wilson 时间正转移矩阵](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf)
- 取两端指数 1 与 4、权重 2/3 与 1/3 得到二阶矩插值。可对照本包在有限有理谱上的纯多项式证明。 [mathlib，有限非负实谱矩的 Lyapunov 对数凸性](https://leanprover-community.github.io/mathlib4_docs/Mathlib/Analysis/MeanInequalities.html#Real.lyapunov_inequality_of_nonneg)
