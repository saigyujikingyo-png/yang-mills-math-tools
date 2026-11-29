# 指定纯相的两体质量壳和移位热动量判据

研究工作稿中的两项谱判据

## 假设

两体质量壳判据使用同一纯相中稠密局域时间差词的谱、两簇的同相因子化及能动量谱条件。移位判据在原等边 Wilson 圆上固定两个轴向物理移距，先在每个物理盒细化，再按原提取增加盒长 P。

## 结论

两体壳量 Jᵢ(M)=0 当且仅当该相的谱阈值 Δᵢ≥M/2。移位路线取轴移和面对角移配分对普通配分的比 R₁₀、R₁₁。若混合亏量 1−2R₁₀+R₁₁ 在原提取上有物理指数 m>0，工作稿的局域场谱判据给出各支撑相 Δᵢ≥m。 相邻片字符投影通过整圆倾斜平均给另一项条件谱判据。

## 适用范围和待证输入

两体壳量在固定 M>0 的精确零，或混合亏量统一的正指数，均待证明。后者要求随物理周期增长的一串估计，并保留换圆代价。 分层倾斜证书需要真实整圆的均值下界。

## Lean

`YMTools.tilt_chord_budget`

[Source](../math_tools/lean/YMTools.lean)

## 可复算代码

- [scalar/physical_phase_pressure.py](../scalar/physical_phase_pressure.py)
- [math_tools/tool.py](../math_tools/tool.py)

## 外部参照

- 先对固定周期细化，再沿提取的物理体积序列取极限。 [十月提交，固定源码的连续极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L23-L36)
- 两体壳卷积的运动学归一，可独立检查固定质量核。 [Particle Data Group，两体相空间](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-kinematics.pdf)
- 移位配分与普通配分的比值给热动量生成函数。其 SU(3) 数值可对照配分约定。 [Giusti 与 Meyer，移位边界上的热动量分布](https://arxiv.org/abs/1011.2727)
- 比较沿一列中间分布估计配分的方法。此项目的逐层单侧证书要求各自倾斜律上的总体均值下界。 [Neal，退火重要性抽样的中间分布](https://glizen.com/radfordneal/ais-pub.abstract.html)
- 取 x=hY≥0，把实指数估计接到这里的有序环弦界。 [mathlib，实指数的二次下界](https://leanprover-community.github.io/mathlib4_docs/Mathlib/Analysis/Complex/Exponential.html#Real.quadratic_le_exp_of_nonneg)
