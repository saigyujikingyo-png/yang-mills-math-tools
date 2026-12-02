# 指定纯相的质量壳、移位热动量和真空时间矩判据

研究工作稿中的谱判据与双向检验

## 假设

两体质量壳判据使用同一纯相中稠密局域时间差词的谱、两簇的同相因子化及能动量谱条件。移位判据在原等边 Wilson 圆上固定两个轴向物理移距，先在每个物理盒细化，再按原提取增加盒长 P。

## 结论

两体壳量 Jᵢ(M)=0 当且仅当该相的谱阈值 Δᵢ≥M/2。移位路线取轴移和面对角移配分对普通配分的比 R₁₀、R₁₁。若混合亏量 1−2R₁₀+R₁₁ 在原提取上有物理指数 m>0，工作稿的局域场谱判据给出各支撑相 Δᵢ≥m。 相邻片字符投影通过整圆倾斜平均给另一项条件谱判据。

## 适用范围和待证输入

两体壳量的精确零、混合亏量的物理指数及倾斜均值下界均待证明。真空时间矩路线需要稠密去零能源在固定物理时距的全阶枢轴和窗口控制。反面需要在同一原极限得到归一能量趋零的试词序列。

## Lean

`YMTools.tilt_chord_budget` · `YMTools.casimir_relative_margin` · `YMTools.hardy_window_telescope` · `YMTools.jacobi_pivot_square` · `YMTools.schur_ratio_bound`

[Source](../math_tools/lean/YMTools.lean)

## 可复算代码

- [scalar/physical_phase_pressure.py](../scalar/physical_phase_pressure.py)
- [math_tools/tool.py](../math_tools/tool.py)
- [math_tools/lean/YMTools.lean](../math_tools/lean/YMTools.lean)

## 外部参照

- 先对固定周期细化，再沿提取的物理体积序列取极限。 [十月提交，固定源码的连续极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L23-L36)
- 两体壳卷积的运动学归一，可独立检查固定质量核。 [Particle Data Group，两体相空间](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-kinematics.pdf)
- 移位配分与普通配分的比值给热动量生成函数。其 SU(3) 数值可对照配分约定。 [Giusti 与 Meyer，移位边界上的热动量分布](https://arxiv.org/abs/1011.2727)
- 比较沿一列中间分布估计配分的方法。此项目的逐层单侧证书要求各自倾斜律上的总体均值下界。 [Neal，退火重要性抽样的中间分布](https://glizen.com/radfordneal/ais-pub.abstract.html)
- 取 x=hY≥0，把实指数估计接到这里的有序环弦界。 [mathlib，实指数的二次下界](https://leanprover-community.github.io/mathlib4_docs/Mathlib/Analysis/Complex/Exponential.html#Real.quadratic_le_exp_of_nonneg)
- 带权路径最优常数与累积质量乘尾电阻之比在 1 至 4 之间。真空转移的路径系数需由原场矩求出。 [Miclo，带权离散 Hardy 不等式，命题 1](https://perso.math.univ-toulouse.fr/miclo/files/2012/04/Hardy.pdf)
- 用谱测度与 Jacobi 矩阵的对应构造有隙、无隙及共享任意长前缀的对照。 [Webb 与 Olver，Jacobi 算子的谱测度和计算](https://link.springer.com/article/10.1007/s00220-021-03939-w)
- 可用于常系数尾部的独立模型对照。Wilson 真场的尾部需要单独控制。 [SpectralMeasures.jl，结构化自伴算子的谱测度](https://github.com/JuliaApproximation/SpectralMeasures.jl)
- 提供有限时间平移子空间的矩判据。项目另做有理联合区间核验及反向试词提取。 [Lasserre，用矩阵矩的广义特征值逼近谱支撑](https://arxiv.org/abs/1011.0138)
- SU(2) 单迹环方程为线性闭合方程，可为选定的有限反射配对寻求上下界。时距、词长和原极限的统一性仍需证明。 [Kazakov 与 Zheng，有限 N 的原格环方程和正性](https://arxiv.org/abs/2404.16925)
