# 在指定纯相用一个固定正质量检验谱底

工作稿中的等价判据

## 假设

十月构造的纯相、稠密局域时间差词的总谱测度、两个渐远簇的同相因子化和能动量谱条件。

## 结论

用两体质量壳核形成非负 Jᵢ(M)。Jᵢ(M)=0 当且仅当该相的完整质量阈值 Δᵢ≥M/2。

## 适用范围和待证输入

仍须在某个固定 M>0 严格证明零。单探针、有限误差内的小正数或高质量非零都不足以接入这个结论。

## 可复算代码

- [scalar/physical_phase_pressure.py](../scalar/physical_phase_pressure.py)

## 外部参照

- 先对固定周期细化，再沿提取的物理体积序列取极限。 [十月提交，固定源码的连续极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L23-L36)
- 两体壳卷积的运动学归一，可独立检查固定质量核。 [Particle Data Group，两体相空间](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-kinematics.pdf)
