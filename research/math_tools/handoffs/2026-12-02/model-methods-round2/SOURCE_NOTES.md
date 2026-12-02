# 两家公司公开数学成果能教给工具侧什么

检索截至 2026 年 12 月 2 日。依本项目的收录口径，OpenAI、Anthropic 官方及公司数学家公布的重大数学成果直接进入主库。保留原文已有的发现、写作、形式化及外部审阅署名。下文用可观察的选择描述研究注意力，包括选择了哪个子目标，用什么例子排除路线，在哪个阻点改变表示。方法摘要和研究者回顾记录这些动作；论文、数据或正式声明承载相应数学主张。

## OpenAI 的十份公开方法材料

当前官方目录含 730 篇手稿、375 个家族。项目有逐稿固定链接。研究方法目录共十份 PDF，本轮逐件核对 Git blob、SHA-256、页数与任务范围，共 202 页。前轮细读过普通两点函数和 Heisenberg 两份，本轮补上其余八份。方法摘要是被选中披露的案例，十份与 730 篇是两个不同的分母。每行的项目用途是本项目的迁移判断。[完整逐稿目录](../../../frontier_2026/openai-2026-12-02.tsv) · [官方发布及选取口径](https://openai.com/index/sharing-ai-progress-in-mathematics/) · [逐文件原件和校验值](core-sources.json)

| 方法材料 | 可从公开叙述或数学结构辨认的选择 | 杨–米尔斯工具侧可做的实验 |
|---|---|---|
| 普通两点相关 | 分开逐尺度和平均结论，保留加权图中需要稍后抵消的符号 | 给同一组路径分别输入有符号矩阵和只保留对角的矩阵，代回负方向。[原件](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/reasoning_traces/ordinary-two-point-correlations.pdf) |
| 量子 Heisenberg 自发磁化 | 把路径或循环直觉拆成同时钉扎、条件几何与泄漏估计 | 对一条新壳收缩写出条件事件及保留概率，检查固定物理厚度下全表面是否还能使用。[原件](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/reasoning_traces/spontaneous-magnetization-quantum-heisenberg-ferromagnet.pdf) |
| BasicSDP 阈值 | 在参数有序冻结后，选择让两种相反尺度要求同时可行的稀疏投影 | 每条全阶猜想列出需要趋零和保持正值的两列量，核对同一参数选择是否兼容。[原件](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/reasoning_traces/basic-semidefinite-threshold-np-hardness.pdf) |
| 自由群因子 | 局部矩恒等未能给出矛盾，极限生成与迹保持仍是独立桥梁 | 让有限矩完全相等的两份谱先过同一个判别器，再单列延伸到全代数的条件。[原件](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/reasoning_traces/free-group-factor-isomorphism.pdf) |
| π 的无理性指数 | 第二部分借第一部分的插值行列式构想，另记其所用假设和有效阈值 | 蒙住原常数独立重导一次，分别写回定性结论、可计算常数和有效起始尺度。[原件](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/reasoning_traces/irrationality-exponent-of-pi.pdf) |
| 特征二的直接有限性 | 从一个单侧逆见证构造另一个问题的具体失败例，保留单向依赖 | 在每次反向合龙时标出哪一端的失败推翻哪一条蕴涵，保留原见证而便于复查。[原件](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/reasoning_traces/kaplansky-direct-finiteness-characteristic-two.pdf) |
| 稀释自旋玻璃 | 让多个副本使用同一固定背景，再作条件去相关；去除截断另付误差 | 在每项 Wilson 双副本或三副本目标上登记同相、共用边界及副本的条件独立关系。[原件](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/reasoning_traces/mezard-parisi-formula.pdf) |
| 等差级数的准多项式界 | 为连续密度增益重新分配网格精度和分母增长的成本 | 记录从第 \(j\) 到 \(j+1\) 层的格距、余量和累计代价。只保留可沿同一读者迭代的行。[原件](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/reasoning_traces/quasipolynomial-arithmetic-progressions.pdf) |
| 相对论 Vlasov–Maxwell | 反复检查截断、角求和与自举常数是否破坏抵消，并调整稳定窗口 | 在截断前后各重算同一个带符号配对，为窗口缩短写出代价和一致性范围。[原件](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/reasoning_traces/relativistic-vlasov-maxwell.pdf) |
| 对称和一般 Mahler 问题 | 对称界、引入该界作前提的取等分类、一般凸体论证保持三份独立账目 | 把“原 Wilson 全长距有物理裕量”和“该裕量蕴含正隙”放在两个可分别改状态的节点。[原件](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/reasoning_traces/symmetric-and-general-mahler-conjectures.pdf) |

五月单位距离工作给出可随规模扩大的反例族，并有外部数学家的重述，适合学习如何主动向相反方向寻找构造。八月十项来自内部 Astra，官方说明写稿与后续形式化有人的参与。九月 Navier–Stokes 工作展示了同时研究不同方程版本再尝试回接的办法；独立作者逐条指出自然语言论证和形式化对读时的问题。项目对这类方法按每次从变形对象回到原对象的义务来评分。[单位距离](https://openai.com/index/model-disproves-discrete-geometry-conjecture/) · [八月十项](https://openai.com/index/ten-advances-in-mathematics/) · [Navier–Stokes 工作说明](https://openai.com/index/navier-stokes-solution/) · [独立逐项分析](https://arxiv.org/abs/2610.08144)

## Anthropic 的发现、证明组织与检查

| 原作 | 可提取的动作和证据范围 | 已接入的用途 |
|---|---|---|
| ζ 零点比例 | 官方记录第一轮尝试 650 个方向均告失败。后来将已有解析数论结果与不定二次型相接，用完整型的一、二阶迹信息控制秩。Alpöge、Furman 给了说明，另有 Lean 工件。这项比例命题与十一月的 RH 陈述分别登记。 | `gram` 输出精确负方向，可发现对角和二阶子式均漏掉的违例。[作者论文](https://arxiv.org/abs/2608.13637) · [方法与人工分工](https://www.anthropic.com/research/riemann-zeta) |
| 费马大定理形式化 | 以 Darmon–Diamond–Taylor 的 Wiles 证明说明为路线。早期工作丢失依赖关系，后用 Prove2Me 管声明图、分离声明与证明并检索前例；comparator 对照 Mathlib 目标。人类给过优先级指示。 | `frontier` 只列出已到达且能继续工作的未证前提。直接拿掉一条共享假设，可见全部下游回到条件状态。[项目报告](https://www.anthropic.com/research/formalizing-fermats-last-theorem) |
| PSI 与非公开 Claude 的 Aaronson–Ambainis 研究 | 局部证书给出成本，再经阈值和积分得到影响力下界。Blanc 等四人按已有文献重新组织论证，明说其指数较弱，且复述阶段使用了公开 Claude。 | `local-cost` 卡要求写清分布与合成代价，两位近锁定输入能使无修正的条件方差比例趋零。[原作者](https://arxiv.org/abs/2611.09773) · [独立重述](https://arxiv.org/abs/2611.11626) |
| 复杂性库中的 ETH 与 VP/VNP | ETH 作者页附了短提示重导，明确仅重得每个 \(\delta>0\) 的定性判定界。VP/VNP 目录分开列出正文与形式化差异，发布时注明无人类数学家核查其证明。 | `stronger-or-weaker` 与 `statement-audit` 将所得定性界、常数、计算模型、条件及外部核查各归其位。[ETH 固定版](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/eth/README.md) · [VP/VNP 固定版](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/vp-vnp/README.md) |
| formal-math 全目录 | 五个项目的原说明与散列已登记。3SUM/APSP 明列原论文作者和形式化时补出的条件。格论项目将主要结论、细节声明与比较器检查分别列出，并说明部分形式化比原稿弱。 | 可复用逐项陈述差异和修订传播。项目级 CI 触发条件须跟随发布者的目录。[五项固定总表](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/README.md) |
| 十一月 RH 与 Dirichlet GRH | Alpöge 发表了作者说明。Sutherland 对原版与短版分别记录目标比对、构建、内核复查和所用版本。可在压缩证明时保留相同的正式目标。[作者说明](https://alpo.ge/remark.pdf) · [原版核查](https://math.mit.edu/~drew/grh/) · [短版核查](https://math.mit.edu/~drew/shortgrh/) | 重写证明前冻结声明和依赖。比较器通过和数学读者对物理对象的匹配分别记录。 |
| 二维模自举与黑洞工作 | 官方记有 61 次早期并行失败。数值模式与球堆积问题相遇，先重现 OpenAI 的结果，再分别做上限和饱和。发表的结果限定于原文指定的自举问题。 | `analogy-calibration` 同时索取对偶界及可行构造。有限盒松弛中可用旧极点做测试。[分工及原稿入口](https://www.anthropic.com/research/claude-black-hole-physics) |
| BootLoops 数学物理工具集 | Matthew D. Schwartz 记述从已知积分校准、扩展函数族、将工具再用于相同数学形式的研究。作者报告 30 个端到端积分中 15 个重现既知答案，15 个为其所报新算例。人的判断包括推动从对数类进入椭圆类。 | `calibrate` 冻结函数基和拟合行再揭开留出行。三节点例前三阶全对、第四阶现出精确残差。[作者的项目回顾](https://www.anthropic.com/research/claude-shaped-science) · [可查工具及论文](https://bootloops.ai/) |
| 九圈振幅 | Anthropic 发布的物理学家回顾记载两条独立计算路径，并给出与人类结果的对照；对象为 \(\mathcal N=4\) 超杨–米尔斯的指定振幅。 | 保留独立实现和可比的输出。纯 Wilson 模型的真空正隙需另一个物理对象和无界尺度输入。[原文](https://www.anthropic.com/research/yes-claude-can-do-nine-loops) |

## 只用于校准研究流程的其他团队

Google 的 Cogentic 九月技术论文给五个经领域专家事后核查的案例；十至十一月的另一份官方目录列十份手稿。两批按各自的核查记录读。腾讯 12 月 1 日的发布目录中有 52 个 Hy4 题目和另外 13 项解答或研究资产。对 52 题的 `index.csv` 核过 ZIP 成员 CRC 并逐行统计，每题八次，发行方标 296 次解决、120 次未解决，含 85 次主动报告未完及两次题意不符。这个分母只包含入选的 52 题。本次取索引，整包 SHA-256 沿用发布者公布值。其他可复用的交叉检验包括中科院与 Numina 在掛谷项目公开的条件端点和无条件接桥，以及 Axiom 对一个已有群论证明中的失效断言的处理。[计数与目录](external-comparison.json) · [Google 方法论文](https://arxiv.org/html/2609.40324v1) · [腾讯原件](https://github.com/Tencent-Hunyuan/Hyra-results/releases/tag/hym140-hy4-trajectories) · [掛谷接桥](https://github.com/project-numina/kakeya-3d/blob/a26427e3c2fcaf9f98694fbd0d4dd49e41dcf5e3/PROOF-PATH.md) · [Axiom 原作者目录](https://axiommath.ai/research/publications/)

这轮覆盖了有总目录可核对的 OpenAI 逐稿库、十份公开方法材料及 Anthropic 的五个 formal-math 项目。公司的专题报告、数学家个人发布和合作论文以已定位原件持续补录；其全部公开工作目前缺少可核对的统一分母。
