# 与本轮原始来源的对照

按研究约定复用两日内 11 个公开跟踪源，包括两类 arXiv、INSPIRE、项目核验仓、Gaugefields.jl、SDPB 及各公司公开数学仓。抓取的元数据由 feeds.json 固定。结果直接用于以下两个模型检验及两个来源排除。

| 来源 | 原前提与本轮采用的部分 | 检验或缺少的原场条件 |
| --- | --- | --- |
| [NIST DLMF 18.11(ii)](https://dlmf.nist.gov/18.11#E6) | Laguerre 的 Mehler–Heine 极限，阶增大而参数固定 | 本轮先独立推出最弱值等于最小零点，再用该极限求 \(1/k\)；不从此读取 Wilson 谱 |
| [Dütsch–Rehren，§5.2](https://arxiv.org/html/math-ph/0209035) | 广义自由场的质量混合，等时可读代数可能遗漏质量自由度 | 重新计算均匀 \([1,2]\) 的 \(4/\log2\)，作为受限观测的有隙反例。真 Wilson 的完整时间片需另行匹配 |
| [弱耦合 \(\mathbb R^2\times T^2\) 胶球研究](https://arxiv.org/abs/2612.00849) | 两紧方向各有固定站点数，一单位磁通排除紧方向零模；该工作在这些条件下构造两 torelon 束缚态 | 可检查阈值和内部相对动量；这些假设未给普通四周期、同一指定真空下的四环原行 |
| [存在性与质量问题的近期手稿](https://arxiv.org/abs/2612.00046) | Dybalski、Tanimoto、Stottmeister 对问题表述和 Wilson 重整化策略的非技术性讨论 | 本轮证明及两盒工作区间均独立于该稿；未获得能放进实际母 Gram 的逐尺度控制 |
| [OpenAI 数学仓更新](https://github.com/openai/math/commit/3344da59991ed94f9ba711217b29c1d760badfa6)、[Anthropic formal-math 的 lattices 提交](https://github.com/anthropics/formal-math/commit/487d55985d80f85f6b749248c513ec43eae38336) | 核对固定挑战、论文、导入对象和形式化代码的对应。后者格论题材与 Wilson 规范格不同 | 本轮把冻结端点与精确整数矩阵核验分离，独立附原采样重建；没有从公司公开材料中抽出本题所缺的统一 Wilson 动力学估计 |

第36轮原固定档的 74 项 ZIP SHA256 为 8e64a9ef066d6bc1acb5029f4df87f0fa354fc2f45b071331bd99bf87e70b228，匿名下载、本地包一致。独立运行其入口复出 .0015386815 的比较下端及两盒 1.91451987e−6、1.00012039e−5 的原统计口径。物理支架障碍及指定相转换见原附件；本包只含复算所需的公开上游材料。[主控固定卡](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/7d8331a47519a1b1a66baf529820451ce2782338/research/reflection-innovation-2026-12-04)
