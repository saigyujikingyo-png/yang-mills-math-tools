# 指定纯相的两体质量壳和移位热动量判据

研究工作稿中的两项谱判据

## 假设

两体质量壳判据使用同一纯相中稠密局域时间差词的谱、两簇的同相因子化及能动量谱条件。移位判据在原等边 Wilson 圆上固定两个轴向物理移距，先在每个物理盒细化，再按原提取增加盒长 P。

## 结论

两体壳量 Jᵢ(M)=0 当且仅当该相的谱阈值 Δᵢ≥M/2。移位路线取轴移和面对角移配分对普通配分的比 R₁₀、R₁₁。若混合亏量 1−2R₁₀+R₁₁ 在原提取上有物理指数 m>0，工作稿的局域场谱判据给出各支撑相 Δᵢ≥m。

## 适用范围和待证输入

两体壳量在固定 M>0 的精确零，或混合亏量统一的正指数，均待证明。后者要求随物理周期增长的一串估计，并保留换圆代价。

## 可复算代码

- [scalar/physical_phase_pressure.py](../scalar/physical_phase_pressure.py)

## 外部参照

- 先对固定周期细化，再沿提取的物理体积序列取极限。 [十月提交，固定源码的连续极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L23-L36)
- 两体壳卷积的运动学归一，可独立检查固定质量核。 [Particle Data Group，两体相空间](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-kinematics.pdf)
- 移位配分与普通配分的比值给热动量生成函数。其 SU(3) 数值可对照配分约定。 [Giusti 与 Meyer，移位边界上的热动量分布](https://arxiv.org/abs/1011.2727)
