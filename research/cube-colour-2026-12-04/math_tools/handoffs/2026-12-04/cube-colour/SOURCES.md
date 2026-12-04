# 第 43 轮资料筛选

2026 年 12 月 4 日按项目的低频规则读取 11 条来源流。GitHub 项目、INSPIRE、arXiv 的 math-ph 与 hep-lat，以及三家模型团队的公共更新保留在随包快照，各流有独立的上次联网时间。下列两项直接影响本轮的取样合同。[来源快照](source-scan.json)

- Bousquet 与 Houdré 的独立输入方差分解解释了为何能用不同边集的二阶成分求和。原文的输入独立。本项目只在给定完整未标记 Wilson 场后应用，随后才对该场积分。4096 个 SU(2) 符号双差核对了每对边认领哪只立方体。[论文](https://arxiv.org/pdf/1912.12776)
- Barca 等的 SU(3) 工作与 Falzetti 等的 SU(6) 工作均按固定边界组织两级采样。我们采用固定外部后独立产生两份内场、对传播源保留全交叉的做法。两文的数值谱属于各自的规范群、源和格族。要移用给本轮的剪切，验收量是同一分母下的条件响应交乘。[SU(3) 原文第 II 节](https://arxiv.org/html/2406.12656v1) · [SU(6) 原文第 3 节](https://arxiv.org/html/2603.13138v1)

OpenAI 的单位距离反例展示了怎样用随规模增长的一族明确构造检验外推。这里对应的测试是让旁观状态的数目随圆长增长，同时保持普通圆快项、正转移和真空接触预算。Anthropic 的费马形式化说明及公开证明可用于逐条检查依赖；本卡将精确有理恒等式、非交换链接计算和依赖上游解析定理的部分分别列出。两处均使用公开论文或作者说明，所得步骤可由独立程序重放。这些来源没有直接提供本轮真空剪切弱组合的估计。[OpenAI 成果与伴随评述](https://openai.com/index/model-disproves-discrete-geometry-conjecture/) · [Anthropic 成果与证明入口](https://www.anthropic.com/research/formalizing-fermats-last-theorem)

项目原稿分别固定于第 43 轮 aa8eab7a 与含六格点成本的第 42 轮 e4a2da21。完整交乘仍需专门的同条件数据。[第 43 轮公开稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/aa8eab7acaa2d9b85268c60f5b92c165edb5b62a/research/shear-susceptibility-2026-12-04) · [第 42 轮原档](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/e4a2da2135494bc82785c3c13855247bdd137a62/research/cone-shear-2026-12-04)
