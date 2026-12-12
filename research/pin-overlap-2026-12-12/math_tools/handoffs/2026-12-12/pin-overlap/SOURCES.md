# 来源与可迁移的部分

本轮于 2026 年 12 月 12 日核对项目公开源清单。覆盖 Yang–Mills 核验仓、Gaugefields.jl、SDPB、arXiv 数学物理和格点、INSPIRE，以及三家研究团队的数学资料。逐步复核的上游版本、包散列及输入限制见 [UPSTREAM](UPSTREAM.md)。下面只列与本卡方法有关的条目。没有假定任何新近公布的其他难题已经解决。

| 公开资料 | 实际使用 | 缺少的前提和本卡检查 |
|---|---|---|
| [十月 PublicWilson.lean 的固定版本](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L30-L81) | 原群、Haar、周期、分离点词及先细化再扩大物理周期的定义 | 没有把单电链当作这些分离词。UPSTREAM 核对整数平移的两张反射片 |
| [Dytso、Poor、Shamai，高斯条件均值的导数](https://arxiv.org/abs/2104.01883) | 高斯观测的条件均值导数写成交叉协方差 | 真实联合散度还随外端变化。COMBINE 对条件似然分部积分，bridge.py 用三矩独立核对 |
| [Le Peutrec，Witten 拉普拉斯与 Brascamp–Lieb 不等式](https://arxiv.org/abs/1607.08714) | 从标量到一形式的加权分部积分和 Hessian 记账 | 本文使用闭球面乘积，未引入边界条件或全作用凸性。wilson_chain.py 直接查 Bochner 对角 |
| [Shen、Zhu、Zhu，强耦合格点 Yang–Mills 的随机分析](https://arxiv.org/abs/2204.12737) | 对照加权梯度与局部曲率条件 | 没有迁移强耦合谱隙。AUDIT 直接检验非驻点的原始力和两个交换子方向 |
| [OpenAI 数学手稿说明](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/README.md) | 手稿、可复算附件与形式化范围分别记录 | 按有限代数、数值积分、条件推论分列，未把研究草稿当公理 |
| [Anthropic 形式化目录及 Hilbert 空间项目](https://github.com/anthropics/formal-math/tree/6bb031d7ecd6f25331359cd20e5d4333f389da9b/isp-hilbert-spaces) | 将算子问题的有限见证和极限步骤分开 | 这里只用真实正交投影和有限 Gram。没有从某个辅助算子的性质转入 Wilson 时间谱 |
| [DeepMind AlphaProof Nexus 结果范围](https://github.com/google-deepmind/alphaproof-nexus-results/blob/0647711a71183c1ea492ad60860776617ce1ea88/README.md) | 分开报告通过的部分与原问题集 | 除正例外保留罕见事件、平坦电链、删交换子和漏条件方差的反例 |

角模论证对照 [MIXED (25)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/af18cdde175647541ebc8c4ebacf5e808d2e5ec9/research/entropy-innovation-2026-12-12/math_tools/handoffs/2026-12-12/entropy-innovation/MIXED.md)。连续同源漂移和按阶数分配以 [INTERPOLATION](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/6baf3b86fb8d66e3e6d36563f5da24a3cf0a0833/research/coherent-tube-2026-12-12/math_tools/handoffs/2026-12-12/coherent-tube/INTERPOLATION.md) 与 [SIDES](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/6baf3b86fb8d66e3e6d36563f5da24a3cf0a0833/research/coherent-tube-2026-12-12/math_tools/handoffs/2026-12-12/coherent-tube/SIDES.md) 为基线。联合散度的原始平方见[同版 EXACT](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/6baf3b86fb8d66e3e6d36563f5da24a3cf0a0833/research/coherent-tube-2026-12-12/math_tools/handoffs/2026-12-12/slice-force56/EXACT.md)。本卡独立补入交替平方、同缝后验压缩、逐边掩码合并及其反例。
