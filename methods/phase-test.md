# 指定纯相的质量壳、移位热动量和真空时间矩判据

研究工作稿中的谱判据与双向检验

## 假设

两体质量壳判据使用同一纯相中稠密局域时间差词的谱、两簇的同相因子化及能动量谱条件。移位判据在原等边 Wilson 圆上固定两个轴向物理移距，先在每个物理盒细化，再按原提取增加盒长 P。时间矩使用同一物理 h 和同一真空去零能源；全谱上界取稠密族的固定正权聚合。

## 结论

两体壳量 Jᵢ(M)=0 当且仅当该相的谱阈值 Δᵢ≥M/2。若两个移位配分比的混合亏量 1−2R₁₀+R₁₁ 在原提取上有物理指数 m>0，则各支撑相 Δᵢ≥m。相邻片字符投影另有整圆倾斜判据。Jacobi 枢轴和离散 Hardy 窗口给真空转移缺陷的双向检验。固定 0<a<1，若反射平方 Yₙ=∫Tₙ(2x/a−1)²dμ/∫dμ 沿无界子列至多亚指数增长，则 Δ≥−log(a)/h。有限阶的正下界也可证明候选边之上的谱权严格为正。依赖局域剪切阈和 Ward 归一的点 T00，指定相全部谱可由单源门槛检验，十二次固定时间差的连续符号已核验到四十二阶。对一次时间差的能量密度，预算 C=533/500 下的方程 (1−2X)u=v 等价于所有阶的显式时间矩阵半正定，159 阶真实试解相对残差小于 0.750%，明确无隙壳权对照中任何试解均大于 0.730%。同相点迹组合 K=CΘ(32h)−CΘ(16h)/2048 为正时，所有试解的残差下端为 min(1,K/‖v‖²)/(32√C)，且 Δ<11log(2)/(16h)。物理倍距路线将整个时距区间的质量壳方差控制化成三个时距的两条原场线性不等式，可联合选择质量平方中心和有理尺规。逐相真实迹的短距展开保证能量密度和时间无迹源在某个固定缓冲、任意小起始时距有运动学修正比大于任意预定的 c<4。固定静止探针的 Ward 逆矩把无界尺度的单侧重叠比较转为正源阈值，也允许跳过中间尺度。纯电轴上磁作用的二阶连通系数逐格距可核算，混合源的四阶长时间项在纯剪切中消失。非负反射行与环等式的有理对偶在八个单点案例中排除了原候选向量。

## 适用范围和待证输入

两体壳量的精确零、混合亏量的物理指数及倾斜均值下界均待证明。时间矩路线需对固定物理 h 的真实稠密源控制一个无界阶数子列的正平方，或给出全阶窗口预算。用点 T00 的 n=4k、时间差 k 方案，另须沿无界子列控制真实平方的 2n 次根不超过 4/3。新单源方程需在某个固定的较长物理 h 上由原 Wilson 动力学上控全阶对偶代价，或在同一相无界的一列 h 上排除候选质量门槛。短距原场已排除有界解，热圆裸剪切与真空点场还要分别匹配。物理倍距线仍需在同一真空、同一缓冲的无界时距上取得与锚点相容的方差总预算。还需同一真空中真实 Wilson 应力源在一条无界物理尺度链上的估计。有限热圆、纯电端的有限阶导数和固定强耦合盒都需要独立的原场匹配及一致性。

## Lean

`YMTools.tilt_chord_budget` · `YMTools.casimir_relative_margin` · `YMTools.hardy_window_telescope` · `YMTools.jacobi_pivot_square` · `YMTools.schur_ratio_bound` · `YMTools.square_tail_weight` · `YMTools.range_two_squares` · `YMTools.range_five_moments` · `YMTools.source_curvature_step` · `YMTools.source_surplus_doubling` · `YMTools.wilson_equal_time_peak` · `YMTools.mass_variance_from_moments` · `YMTools.mass_square_trial` · `YMTools.midpoint_defect_bound` · `YMTools.diagonal_offset_variance` · `YMTools.anchor_block_exists` · `YMTools.ward_weight_slack` · `YMTools.overlap_tangent_square` · `YMTools.electric_dressing_numerator` · `YMTools.mixed_plaquette_splitting` · `YMTools.fourth_power_tangent` · `YMTools.fourth_power_tangent_le` · `YMTools.positive_row_dual_upper`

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
- 在单源循环空间上，由所有多项式的有界线性泛函得到预算内解。有限负二次型排除一个候选能量。 [Douglas，算子值域、分解与有界二次型](https://doi.org/10.1090/S0002-9939-1966-0203464-1)
- 给定正质量壳上的运动学涨落上界，和质量壳间通过原场配对估计的涨落合并。 [Prékopa，对数凹测度及函数的边际](https://acta.bibl.u-szeged.hu/14411/)
- SU(2) 单迹环方程为线性闭合方程，可为选定的有限反射配对寻求上下界。时距、词长和原极限的统一性仍需证明。 [Kazakov 与 Zheng，有限 N 的原格环方程和正性](https://arxiv.org/abs/2404.16925)
- 固定格距混合与连续物理下界之间需要对完整粗化律的一致比较。四维 Wilson 场的比较与误差另证。 [OpenAI 第 215 家族，二维 O(4) 质量界](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Sharp-mass-bounds-for-the-two-dimensional-O4-model-September-23-2026/paper.pdf)
- 可解除恰好依赖相应 L 函数零点的算术条件。长距谱问题可借鉴单侧窗口，Wilson 动力学仍需自身估计。 [Sutherland，RH 和 Dirichlet GRH 五个目标的独立核验](https://math.mit.edu/~drew/grh/)
- 对照零动量单方环带的立方群分裂。各向异性纯电轴导数及混合重叠由本工具独立计算。 [Münster，胶球质量谱、晶格对称性及强耦合展开](https://www-library.desy.de/preparch/desy/postpr/1985/desy85-007.pdf)
- 把候选饱和向量代回真实约束，生成新的原格反射正行，并精确优化非负对偶乘数。 [Anthropic，模自举上界和饱和条件研究](https://www.anthropic.com/research/claude-black-hole-physics)
