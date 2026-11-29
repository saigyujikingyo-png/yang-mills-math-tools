# 短时间圆的纯度误差推出物理质量阈值

工作稿中的条件定理

## 假设

同一空间、同一裸耦合、同一转移。固定 ℓ,C>0，L=1+P/ℓ，短圆物理时长趋近 Cℓ log L。固定 P 先细化，再沿原体积提取。

## 结论

若短圆 1−u≤L^(−s+o(1))，且 s>0，经时间延长和分离四词可得 m≥s/(Cℓ)。J=O(L³) 时，每块对整张对面片的指数 v 要支付 3，每块对逐块的指数要支付 6。

## 适用范围和待证输入

原各向同性弱裸耦合上未知 s>0。q=δ/(1−δ) 是较保守的有理预算。有限有理谱的 Lean 版本只覆盖整数倍时长。

## Lean

`YMTools.long_circle_deficit`

[Source](../math_tools/lean/YMTools.lean)

## 可复算代码

- [scalar/opposite_slice_purity.py](../scalar/opposite_slice_purity.py)

## 外部参照

- 先对固定周期细化，再沿提取的物理体积序列取极限。 [十月提交，固定源码的连续极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L23-L36)
- 接入四词估计前逐项核对场的支架和分离量词。 [十月提交，分离插入的统一界](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L48-L52)
