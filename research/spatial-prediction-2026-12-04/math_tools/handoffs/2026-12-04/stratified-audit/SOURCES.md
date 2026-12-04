# 本轮原文及其验收范围

2026 年 12 月 4 日按项目命令读取 11 个公开来源。Wilson 核验仓、Gaugefields.jl 和 arXiv 两专题最近检查为当日 04:02–04:04 UTC，其余缓存的 INSPIRE、SDPB、OpenAI、Anthropic、DeepMind 项为 12 月 2 日 16:28–16:46 UTC。本轮额外核读以下固定原文。原第 39 轮使用的普通 SU(2) 场档由固定提交定位；全套测量仍沿用原统计与真空识别范围。[项目扫描规范](../../../RESEARCH_CYCLE.md) · [第 39 轮固定版本](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/932fac6c66ad933bee68e28ccb6ee610b502e19d/research/oblique-shear-2026-12-04)

| 已读原文 | 接入本轮的前提、边界及最小复核 |
|---|---|
| Dolan、Sun，arXiv:1411.2563v2，JHEP 06 (2015) 134 | 第 3 节与第 4 节区分通量零模和非零动量光子。式 4.18–4.26 提供实际周期振子、两个横偏振及能量动量。取零通量、立方空间与时间真空，再独立收缩 \(T_{11}-T_{22}\) 的 \(12^2\) 个最低有序光子对。原文没有本轮双端时间差比；有限布局高壳界由本文 (2) 计算。[原文](https://arxiv.org/pdf/1411.2563v2#page=12) |
| Osborn、Petkou，Annals of Physics 231 (1994) 311–362 | 式 2.23 给平直空间应力二点，式 5.14–5.16 给四维自由阿贝尔向量场的应力、场强二点与非零系数。沿 \(t,z\) 平面收缩横向差，得 \(w(r)=c r^{-8}\)。本轮在同一 \(z,t\) 做精确有理二差并单独检查周期盒。[原文](https://arxiv.org/pdf/hep-th/9307010#page=20) |
| Fuchs、Caves，arXiv:quant-ph/9604001v1 | 第 2 节用测量概率的 Bhattacharyya 重叠与 Cauchy 比较态夹角。原文优化一般有限维测量；本轮指定二结果效应 \((I-\operatorname{Re}U)/2\)，用纯向量和真实条件投影直接推导。四个等边际符号构型检验临界值能否达到。[原文](https://arxiv.org/pdf/quant-ph/9604001#page=2) |
| Yang–Mills 公开核验与提交代码 | AcceptanceSpec 的 LatticeAndScale 固定原 Wilson 律、同一标定和先 UV 后体积的提取，PhaseAndOS 给满支撑的相平均。EveryPhase 的局部荷实现针对各自重构的应力。本文用这些条款界定何时可把已证的混合精确谱窗传给指定相；有限数据的正号仍需匹配物理位置、截面、时间与分母。[核验原件](https://github.com/yang-mills-group/YM/blob/319ecd5274241200b27bb5b143a59133fd670ea6/submissions/openai-20261028/checks/AcceptanceSpec.lean#L27) · [逐相应力原件](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Implement.lean) |

模型方法核读 OpenAI math 的 3344da5（手稿、Lean 及独立 Comparator 挑战）、Anthropic formal-math 的 487d559（四篇格论工作、独立挑战和固定版本的比较器流程）、DeepMind 的 0647711（Stacks Project 形式化输出）。本轮可移植的步骤是将求解与判定分拆：先由浮点线性规划给出联合响应表，另用精确分数验证每个旧区间及所有同名观测，并以独立整数枚举产生周期盒中的反向见证。所读版本均没有原 Wilson 无界时距的动力学估计；本轮 Python 证书的范围限于所列等式、不等式和重放，未声称这些新分析已由 Lean 形式化。[OpenAI 固定提交](https://github.com/openai/math/commit/3344da59991ed94f9ba711217b29c1d760badfa6) · [Anthropic 固定提交](https://github.com/anthropics/formal-math/commit/487d55985d80f85f6b749248c513ec43eae38336) · [DeepMind 固定提交](https://github.com/google-deepmind/alphaproof-nexus-results/commit/0647711a71183c1ea492ad60860776617ce1ea88)
