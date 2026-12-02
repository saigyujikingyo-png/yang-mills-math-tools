# Wilson 格的端点探针、条件均方与双臂留存

有限格统计证据和经 Lean 核验的条件不等式

## 假设

固定同一 Wilson 圆的参考片和两端。端点字典的系数由训练样本冻结，在独立样本上计算 B(c)=cᵀm−cᵀMc/2。带内均方 Dₘ 使用条件平稳的起点、自伴热浴和 2m 步相关。早期 6³×24 复测另使用两组独立系综及单一标量方环。 双短臂阶段以同一元组固定两侧端点、参考片和分支，各臂独立抽取完整的精确前驱标记。

## 结论

端点读数给绝对损失 Δ 的下界。若 0≤d≤1、L≤Δ、u≤U 且 d(U+L)≤L，则 d(u+Δ)≤Δ。带内热浴给完全条件平均分母 D*≤Dₘ，与中心残余协方差界合用可提高绝对损失的下界。6⁴ 上八次内扫使同批试场分母下降 3.999%±0.060%（一倍工作标准误）。匹配细盒的留出样本中，四项端点字典比原方环多检出 0.0001580±0.0000448 的绝对损失。早期 32 链、6144 个外构型的两组主对比也均通过。固定每臂提议数即可夹住下一段的留存比。有限有理端点律的区间和低活率造成的宽度经 Lean 核验。orbit-merge 计算普通平移轨道桥上可连续应用的单臂留存上端。在同盒短圆工作事件上，三个等厚块中第三块的条件损失在粗、细格至少为 74.769565%、74.768462%。主控独立用中段正性将下端提高到 74.9335678003%、74.9310403739%。三盒共同工作事件上，所有容许 J≥1 的偶圆另有真实留存 h_J≤min(1,38·0.656^(2⌊(J−1)/2⌋))。

## 适用范围和待证输入

内扫次数属于数值条件积分。把总体下界用作物理输入需要相同几何、同时成立的误差界及沿细化和扩盒的控制。六格所得探针增益向扩大五格盒的迁移仍待检验。深层留存可由普通两段轨道桥中的条件切换量控制，跨格距和物理体积的统一界仍待证明。对带内裸基本面，积分四条链接给 H₀/2 ≤ Var(两端预测) ≤ Var(四边外部预测)。wilson-face-moments 对一个实际外场的条件一、二阶矩作有理包围。12³×6 旧档上四边外部预测方差的样本值为 0.00456987。在 β=2.299188、2.510363 及周期至少四的原格上，扩入一条相邻时间边使该外部预测方差严格减少超过 10⁻¹⁸³⁵，一致于体积。重整化插入和各物理层的相对方差损失仍需估计。exchange-parity 核验双副本活动方程对有符号插入的约束。

## Lean

`YMTools.band_witness_gain` · `YMTools.endpoint_relative_budget` · `YMTools.circle_change_budget` · `YMTools.circle_loss_product` · `YMTools.replica_error_budget` · `YMTools.capped_retry_identity` · `YMTools.capped_arm_bounds` · `YMTools.paired_law_bounds` · `YMTools.paired_tail_width` · `YMTools.offcenter_mismatch_budget` · `YMTools.orbit_weighted_square` · `YMTools.third_survival_budget` · `YMTools.exchange_flip_cancellation` · `YMTools.exterior_variance_split` · `YMTools.independent_redraw_square`

[Source](../math_tools/lean/YMTools.lean)

## 可复算代码

- [math_tools/lean/YMTools.lean](../math_tools/lean/YMTools.lean)
- [math_tools/lean/Audit.lean](../math_tools/lean/Audit.lean)
- [math_tools/tool.py](../math_tools/tool.py)

## 外部参照

- 与固定外层、内部重复更新的取样方法对照。 [Lüscher、Weisz，局域分层估计](https://arxiv.org/abs/hep-lat/0108014)
- 独立实现的核和归一约定可供复核，接入测量前须对齐 beta、面迹与几何。 [Gaugefields.jl，SU(2) 热浴回归用例，固定提交](https://github.com/akio-tomiya/Gaugefields.jl/blob/556d63fde9e7cdd75d015dcb3a5f92117a6a5d6a/test/heatbath_su2_regressions.jl)
- 用条件期望作粗变量上的正交投影，可对照 Wilson 带中将作用力对内部链接积分的步骤。 [Kalligiannaki 等，条件平均力的变分刻画](https://arxiv.org/abs/1504.02152)
- 移位配分与普通配分的比值给热动量生成函数。其 SU(3) 数值可对照配分约定。 [Giusti 与 Meyer，移位边界上的热动量分布](https://arxiv.org/abs/1011.2727)
- 对同一端点对的分子与共同活率作差。以独立外层端点对为单位，对真留存比使用两个单侧界。 [Hoeffding，独立有界变量的有限样本指数界](https://doi.org/10.1080/01621459.1963.10500830)
- 对照在 k 个活签中无放回取一对时异号的概率。独立重抽本身的律由项目的 Wilson 正桥给出。 [SciPy 1.11.4，超几何分布的固定实现](https://github.com/scipy/scipy/blob/5e4a5e3785f79dd4e8930eed883da89958860db2/scipy/stats/_discrete_distns.py#L451-L481)
- 分扇区计算转移谱的外部做法。 [Della Morte、Giusti，对称群投影的格点计算](https://arxiv.org/abs/1012.2562)
- 在阶三等概率提议另一个移位时，平衡接受概率给出轨道平均单臂损失系数。 [Barker，有限标签切换的接受规则](https://doi.org/10.1071/PH650119)
- 以副本交换条件平均去除可翻转的得分。连续规范格上的面权分解由本项目逐面验证。 [Hasenbusch，交换团簇的连通两点函数估计](https://arxiv.org/abs/1512.02491)
- 参照离散规范群中 Wilson 关联与拓扑事件的联系。此处二元约束来自两份 SU(2) 原场的交换标记。 [Duncan 与 Schweinhart，Potts 格点规范关联的拓扑公式](https://arxiv.org/abs/2607.02434v2)
