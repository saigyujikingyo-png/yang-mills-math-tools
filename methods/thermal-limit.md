# 用同一周期的分离四词传递有限体积真空隙

工作稿中的条件定理

## 假设

原格距后体积的提取上，热真空概率趋 1（例如 u_N→1）且有限空间物理真空隙下极限 ≥ m>0，重整化的分离四词满足原有界。

## 结论

对每组固定时距先传过两次极限，再用时间差和稠密性把 (0,m) 中的空谱窗传到指定相。反向测试 spectral-window 用三个时距的热关联和同扇区纯度给出真空开能窗权重下界。thermal-geometry 给出前向读数能取正的尖锐周期条件。中点模式直接对称化正反跃迁，可在六格热圆的双能级对照中检出轻态。

## 适用范围和待证输入

若只有有限空间真空隙，需补热权或另一足够的场控制。空间格距固定的已控例需保持该标度。热谱窗使用单重地态、自伴收缩探针和有限 Gibbs 迹。spectral-band-upper 利用二阶差分上控闭区间的真空谱权乘以热真空概率。要排除整个开低能窗，需把同一物理指数上的上界传给稠密词族。反向检出则需将有符号组合的严格正余量传到指定相。

## Lean

`YMTools.purity_le_vacuum_weight` · `YMTools.window_kernel_cap` · `YMTools.window_kernel_outside` · `YMTools.thermal_window_budget` · `YMTools.six_step_pair_factor` · `YMTools.six_step_pair_nonpos` · `YMTools.midpoint_pair_factor` · `YMTools.midpoint_kernel_cap` · `YMTools.midpoint_thermal_budget` · `YMTools.curvature_paired_floor`

[Source](../math_tools/lean/YMTools.lean)

## 可复算代码

- [math_tools/tool.py](../math_tools/tool.py)

## 外部参照

- 先对固定周期细化，再沿提取的物理体积序列取极限。 [十月提交，固定源码的连续极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L23-L36)
- 接入四词估计前逐项核对场的支架和分离量词。 [十月提交，分离插入的统一界](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L48-L52)
