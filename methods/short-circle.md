# 短时间圆的纯度误差推出物理质量阈值

工作稿中的条件定理

## 假设

同一空间、同一裸耦合、同一转移。固定 ℓ,C>0，L=1+P/ℓ，短圆物理时长趋近 Cℓ log L。固定 P 先细化，再沿原体积提取。

## 结论

若短圆 1−u≤L^(−s+o(1))，且 s>0，经时间延长和分离四词可得 m≥s/(Cℓ)。块数为 O(L³) 时，每块对整张对面片的指数 v 要支付 3，每块对逐块的指数要支付 6。另可用热熵 S₂(r)=2 log Z(r)−log Z(2r) 追踪各尺度。J 次倍增各损失至多 K 时，Lean 给出 S₂(n)≤S₂(2ᴶn)+JK。

## 适用范围和待证输入

逐尺度的 K 和最长圆余项都需要沿原轨迹控制。第 112 阶段工作稿提出在对数时间圆上中性热迹至多按 L 的固定幂增长即可推出逐相阈值 3/(Cℓ)。弱耦合下的增长界与多簇传递的完整形式化均待建立。原短圆路线的速率 s>0 也待证。

## Lean

`YMTools.long_circle_deficit` · `YMTools.dyadic_entropy_telescope` · `YMTools.dyadic_entropy_budget`

[Source](../math_tools/lean/YMTools.lean)

## 可复算代码

- [scalar/opposite_slice_purity.py](../scalar/opposite_slice_purity.py)

## 外部参照

- 先对固定周期细化，再沿提取的物理体积序列取极限。 [十月提交，固定源码的连续极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L23-L36)
- 接入四词估计前逐项核对场的支架和分离量词。 [十月提交，分离插入的统一界](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L48-L52)
