# 输入核验、复算范围与来源

2026 年 12 月 12 日。固定外部输入的文件名、Git 提交及各文件的 Git blob ID 见 [upstream.json](upstream.json)。本目录各证明和脚本在不下载这些文件时也能阅读和运行。独立源码对照另用 [compare_notes.py](compare_notes.py)。

## 1　同项目固定输入

| 固定版本 | 本卡使用的内容 | 仍需独立的事实 |
| --- | --- | --- |
| [arc-pressure62 6576f230](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/6576f23080367b3cecdab90da945de5d6f28359a/research/arc-pressure62-2026-12-12) | LAYER 的真实删片、BAND 的两端判据、ARC 的切线抵消、FISHER 和 DOUBLE 的两带共用分母 | 物理宽度下的真实上端，指定相及源传递 |
| [three-ring-drift 89678934](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/8967893435dcc6d33f8c2ef8308bee9376305269/research/three-ring-drift-2026-12-12) | DRIFT、LABEL、PREFIX、RED、AUDIT 和说明。核对三片延长的归一及额外标签的两条非负链 | 真实前缀测度及整片信息的低温上端 |
| [layer-score 84789753](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/84789753a0978fc522e1a8b06570307b96e4d38a/research/layer-score-2026-12-12) | BOUNDED、MOTION、SHARP、ANGLES、AUDIT 和说明。逐边归一、真实两空距、球面端值 | 低温有符号总协方差，有限体积压力上端 |
| [strip-continuation 96657f01](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/96657f01d69b27e65110445c3e5c5822c7a2d363/research/strip-continuation-2026-12-12) | 上一轮同中心步长比较、同根试词与两次分支 | 改变中心时不能继续沿用同一常数 |

前三个版本合计 17 份文件逐份校验。第四行为本系列上一版的引用。第 63 轮的有限盒报告承诺按本卡 [REPORT (39)](REPORT.md) 作为输入，方差预算和可见前瞻范围分列。同向起端与单带方向由双方共同核验，[SHARP §1](SHARP.md) 中两端等高的倾斜来自主控。没有将尚未固定的局部编码推导当作已验证的四维定理。

## 2　独立方法对照

* Lüscher 与 Weisz 的 [Locality and exponential error reduction in numerical lattice gauge theory](https://arxiv.org/abs/hep-lat/0108014) 启发条件切分。这里保留真圆根和两臂端点，在 [RETURN](RETURN.md) 用独立的给根后分支。最小检验是给定真端片后把转移积分与双分支二矩比较。论文内特定观测的降噪不保证这里的计数混合速度。
* Bennett 的 [Efficient Estimation of Free Energy Differences from Monte Carlo Data](https://doi.org/10.1016/0021-9991(76)90078-4) 用来对照两律重叠费用。本卡 [BRANCH (22)](BRANCH.md) 保留真实方向先验，按正反联合测度直接推出。两步小格检验保留未知归一，不从接受率低推出热迹低。
* Hasenbusch 的 [The interface tension in the improved Blume-Capel model](https://arxiv.org/abs/1707.05665) 用来对照双副本交换和自由能差。其边界和自旋模型与本卡不同。[BRANCH (21)](BRANCH.md) 专门检验了 Wilson 交换后再计算自适应系数的必要性。
* Mendo 的 [幂级数投币方法](https://arxiv.org/abs/1612.08923) 给 [PAIRED](PAIRED.md) 的平方根抽样思路。此处内层使用同根的两份条件分支，外层使用同一公开层号的不同真根。对照项是条件依赖和截断偏差。这一步没有解决真根抽样问题。

## 3　短轮扫描范围

本轮读取项目公开源表。12 月 12 日缓存含 [YM 核验仓](https://github.com/yang-mills-group/YM/commit/319ecd5274241200b27bb5b143a59133fd670ea6)、Gaugefields.jl、数学物理和格点预印本。12 月 10 日缓存含 SDPB、INSPIRE 及下列模型成果仓的记录。以缓存中首条提交标明版本，不据此认定证明已通过审阅。

[OpenAI math](https://github.com/openai/math/commit/231fff3d84657fd4e36282e32c099d048bbe6b68)、
[Anthropic formal-math](https://github.com/anthropics/formal-math/commit/6bb031d7ecd6f25331359cd20e5d4333f389da9b)、
[Anthropic Fermat](https://github.com/anthropics/fermats-last-theorem/commit/6e837e75355538c7f80bab5b956861e86c4eacc2)、
[DeepMind Superhuman](https://github.com/google-deepmind/superhuman/commit/cec5818b73529a492d37c2cdc09e45d21dd368a0)、
[AlphaProof Nexus](https://github.com/google-deepmind/alphaproof-nexus-results/commit/0647711a71183c1ea492ad60860776617ce1ea88)。

这些索引没有作为本轮压力或质量间隙的证明输入。这里的 Lean 部分限于随包的有理标量等式和不等式。
