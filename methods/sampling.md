# Wilson 格的双端点探针与带内条件均方

有限格统计证据和经 Lean 核验的条件不等式

## 假设

固定同一 Wilson 圆的参考片和两端。端点字典的系数由训练样本冻结，在独立样本上计算 B(c)=cᵀm−cᵀMc/2。带内均方 Dₘ 使用条件平稳的起点、自伴热浴和 2m 步相关。早期 6³×24 复测另使用两组独立系综及单一标量方环。

## 结论

端点读数给绝对损失 Δ 的下界。若 0≤d≤1、L≤Δ、u≤U 且 d(U+L)≤L，则 d(u+Δ)≤Δ。带内热浴给完全条件平均分母 D*≤Dₘ；与中心残余协方差界合用可提高绝对损失的下界。6⁴ 上八次内扫使同批试场分母下降 3.999%±0.060%（一倍工作标准误）。匹配细盒的留出样本中，四项端点字典比原方环多检出 0.0001580±0.0000448 的绝对损失。早期 32 链、6144 个外构型的两组主对比也均通过。

## 适用范围和待证输入

内扫次数属于数值条件积分。把总体下界用作物理输入需要相同几何、同时成立的误差界及沿细化和扩盒的控制。六格所得探针增益向扩大五格盒的迁移仍待检验。

## Lean

`YMTools.band_witness_gain` · `YMTools.endpoint_relative_budget` · `YMTools.circle_change_budget` · `YMTools.circle_loss_product` · `YMTools.replica_error_budget`

[Source](../math_tools/lean/YMTools.lean)

## 可复算代码

- [math_tools/lean/YMTools.lean](../math_tools/lean/YMTools.lean)
- [math_tools/lean/Audit.lean](../math_tools/lean/Audit.lean)

## 外部参照

- 与固定外层、内部重复更新的取样方法对照。 [Lüscher、Weisz，局域分层估计](https://arxiv.org/abs/hep-lat/0108014)
- 独立实现的核和归一约定可供复核，接入测量前须对齐 beta、面迹与几何。 [Gaugefields.jl，SU(2) 热浴回归用例，固定提交](https://github.com/akio-tomiya/Gaugefields.jl/blob/556d63fde9e7cdd75d015dcb3a5f92117a6a5d6a/test/heatbath_su2_regressions.jl)
- 用条件期望作粗变量上的正交投影，可对照 Wilson 带中将作用力对内部链接积分的步骤。 [Kalligiannaki 等，条件平均力的变分刻画](https://arxiv.org/abs/1504.02152)
- 移位配分与普通配分的比值给热动量生成函数。其 SU(3) 数值可对照配分约定。 [Giusti 与 Meyer，移位边界上的热动量分布](https://arxiv.org/abs/1011.2727)
