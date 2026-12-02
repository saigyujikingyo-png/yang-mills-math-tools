# 公司内部模型的公开数学成果与可迁移方法

基线日期为 2026 年 12 月 2 日。收录官网、作者论文、公开证明仓、方法附录和公开过程记录。手稿的目录覆盖与方法的精读深度分别记录。模型自述用于定位思路，证明的效力依赖确切命题、形式化假设、专家审查和后续更正。本文描述能从公开产物复核的研究动作；迁移到 Wilson 的实验为本轮提出的候选。

## 一、公开成果目录和证据状态

| 公司与成果组 | 可直接读的原始材料 | 本轮获得的证据与适用范围 |
|---|---|---|
| OpenAI 数学手稿总库，10 月大批量公开、11 月 24 日新增 | [手稿全索引](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/CONTENTS.md) · [正式版本记录](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/history.md) · [Lean 目录](https://github.com/openai/math/tree/3344da59991ed94f9ba711217b29c1d760badfa6/lean) · [公开推理摘要和片段目录](https://github.com/openai/math/tree/3344da59991ed94f9ba711217b29c1d760badfa6/reasoning_traces) · [发布方法](https://openai.com/index/sharing-ai-progress-in-mathematics/) | 固定总索引标示 730 篇、375 个成果家族。11 月更新包含张量几何、复杂性和线性规划等新稿，以及部分结果的 Lean 工件。各家族的声明与核验范围逐份判断。版本记录有一个符号错误触发三份相互依赖稿件撤回，还有一批命题、依赖或证明更正。 |
| OpenAI 十项研究报告及回顾附录 | [十项公开结果](https://openai.com/index/ten-advances-in-mathematics/) · [公开方法附录](https://cdn.openai.com/pdf/reasoning-walkthroughs.pdf) | 公司将发现归于内部 Astra 版本，写稿与后续整理有人参与。总入口覆盖球堆积、码、群和算子代数、组合及复杂性等十项，方法附录逐项记述思路。适合筛查跨域联想和从构造到上界的变换。 |
| OpenAI 单位距离反例、Navier–Stokes、Kakeya/局部光滑 | [单位距离原始报告与专家说明](https://openai.com/index/model-disproves-discrete-geometry-conjecture/) · [Navier–Stokes 声明、原稿和 Lean](https://openai.com/index/navier-stokes-solution/) · [10 月三个工作组的发布方式](https://openai.com/index/building-scientific-understanding-with-academic-communities/) | 单位距离公开稿由离散几何向代数构造迁移，有独立研究者说明。Navier–Stokes 官方稿的例子带光滑外力，需保存题目版本与相应核验范围；工作方法公开。Kakeya 公开稿走辅助 PDE 与已有估计，独立评阅随固定源码追踪。 |
| OpenAI 杨–米尔斯存在性和相关量子场论 | [独立核验组固定索引及评估](https://github.com/yang-mills-group/YM/blob/319ecd5274241200b27bb5b143a59133fd670ea6/README.md) · [十月构造固定 Lean 源](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464) | 区分十月具体构造、十一月多份文稿和相应评估。项目对原场截面、限序和质量间隙的使用以相应版本的声明和依赖为准。第 328 阶段的生产耦合长距约束仍需独立证明。 |
| Anthropic ζ 临界线下界 | [论文、简版和 Lean 入口](https://www.anthropic.com/research/riemann-zeta) · [公开方法附录](https://assets.claude.com/d7f3ecf1d01392d887f8bc974ca187e2a121b1ed.pdf) · [公开过程记录](https://assets.claude.com/8a0d1add3c637b858a9a181e98c40e9548c3f44f.pdf) | 未发布研究版 Claude 在若干轮探路后给出临界线上零点比例的新下界。公开记录包括大量失败尝试、数值检验、查先例、相互审稿和独立重证。专家对照与 Lean 工件对应下界命题。 |
| Anthropic 费马大定理形式化 | [方法报告](https://www.anthropic.com/research/formalizing-fermats-last-theorem) · [公开形式化仓](https://github.com/anthropics/fermats-last-theorem) · [Prove2Me](https://prove2me.vercel.app/) | Anthropic 报告内部研究版 Claude 约 11 天形式化已有数学证明。可直接观察命题依赖图、独立的陈述/证明文件和检索描述在工作中的作用。维护者、专家与内核分别承担不同核查。 |
| Anthropic 黑洞和二维模自举 | [2026-11-17 技术导读及所附论文](https://www.anthropic.com/research/claude-black-hole-physics) | 报告指定维度/模型中的相变计算和模自举渐近极限两个任务。模自举案例从数值上界模式与另一项数论任务相联，形成显式候选，再尝试上界和饱和两向证明。Wilson 迁移优先学习这一流程。 |
| Google DeepMind Aletheia 与 FirstProof | [研究工作流 arXiv v3，§2](https://arxiv.org/html/2602.10177v3#S2) · [FirstProof 评测](https://arxiv.org/html/2602.21201v1) · [公开提示与输出](https://github.com/google-deepmind/superhuman/tree/main/aletheia) · [OpenAI 同轮投稿与公开自评](https://openai.com/index/first-proof-submissions/) | Gemini Deep Think 上的自然语言生成、核查、修订和承认未解。FirstProof 作者报告十题中六题通过多数专家评估，公开了提示、原始答复和评价分歧，适合做有歧义与错误的审核材料。公司的自评和外部评分分别保留。 |
| Google DeepMind AlphaProof、AlphaGeometry、AlphaEvolve | [IMO 正式解答与系统分工](https://deepmind.google/blog/ai-solves-imo-problems-at-silver-medal-level/) · [AlphaEvolve 系统](https://deepmind.google/blog/alphaevolve-a-gemini-powered-coding-agent-for-designing-advanced-algorithms/) · [数学问题与结果目录](https://arxiv.org/html/2511.02864v2) | 正式证明搜索与进化式程序搜索分别使用内核和可执行评分器。数学目录保留求解器能改善的构造、没有改善的任务和评估设置。可借来设计有限候选生成，证明责任由我们的验证器承担。 |
| ByteDance、DeepSeek 与 Meta 的邻近公开方法 | [Seed-Prover](https://arxiv.org/abs/2507.23726) · [DeepSeek-Prover-V2](https://github.com/deepseek-ai/DeepSeek-Prover-V2) · [Meta 超树证明搜索](https://ai.meta.com/research/publications/hypertree-proof-search-for-neural-theorem-proving/) | 以子目标分解、分支管理和内核反馈为可对照方法。这里包含开放权重或公开求证系统，保留其各自的评测任务和仓库身份。 |

OpenAI 首发 722 稿、372 个家族，当前 730 稿、375 个家族。逐篇入口保存原 PDF 和家族 Lean 指南，覆盖两版官方目录。公开摘要目录逐份纳入了普通两点相关、量子 Heisenberg 自发磁化、自由群因子、Mahler 型问题、相对论 Vlasov–Maxwell、半正定阈值、圆周率无理性指数、算子环直接有限性、算术级数与自旋玻璃等案例。本轮详细复读了普通两点相关和 Heisenberg 两份公开摘要，并对照本项目现有量词和反例。后续按固定官方索引的新增、修订和撤回继续追踪。分散在个人渠道、只有新闻提及或尚未公开评估的结果仍需发现和回查。 [首发逐稿目录](../../frontier_2026/openai-2026-10-06.tsv) · [当前逐稿目录](../../frontier_2026/openai-2026-12-02.tsv) · [索引复算](../../frontier_2026/index.py)

Anthropic 的 formal-math 固定目录另收零点比例、3SUM/APSP、ETH、VP/VNP 和格论共五个项目。Alpöge 的十一月 RH/Dirichlet GRH 工程作为独立成果登记，按独立审核方的五个形式化声明及函数类引用。九圈振幅和量子线路项目另可观察长推导的分步校验与可评分的搜索。量子场论的例子各保留自己的作用、维度和近似。 [formal-math 全目录](https://github.com/anthropics/formal-math/tree/487d55985d80f85f6b749248c513ec43eae38336) · [Alpöge 作者说明](https://alpo.ge/remark.pdf) · [Sutherland 声明核验](https://math.mit.edu/~drew/grh/) · [九圈振幅](https://www.anthropic.com/research/yes-claude-can-do-nine-loops) · [量子线路](https://www.anthropic.com/research/designing-efficient-quantum-circuits)

另有两项直接对照可加入飞轮。Ying Xie 逐组抽取 OpenAI 首发中 38 个家族的引理和构造，保存先例、假设及形式化状态。该研究定位工具，原创性和内核通过要逐项复核。Google DeepMind 的 AlphaProof Nexus 以 Lean 固定目标并比对简单反馈环与进化式搜索。基础版事后能复现复杂系统找到的 9 个 Erdős 成功例，难题成本更高。该研究还记载误形式化，可用于设计「同一陈述、同一反例、同一证书」的项目内盲测。 [Xie 工具提取原文](https://arxiv.org/html/2610.17090v1) · [AlphaProof Nexus](https://arxiv.org/html/2605.22763v1) · [公开证明代码](https://github.com/google-deepmind/alphaproof-nexus-results)

## 二、提取到可以复算的研究动作

### 1. 先把尺度和相的量词写出来，再借用邻域的定理

OpenAI 普通两点相关摘要先区分逐尺度结论、允许例外尺度的定理和对数平均结果。同一数学对象经权重图转写后，尝试了多种独立性和筛法；记录还指出，提前把一个回边因子取绝对值会破坏之后的有符号抵消。迁移时先针对第 328 阶段分别保留有符号配对和逐字热浴外包，在同一固定尺规下逐一比较。检验是能否给出新反射正行严格排斥先前的正可行点，并让改变尺度或换圆的负对照维持正确结论。 [两点相关摘要，固定版本](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/reasoning_traces/ordinary-two-point-correlations.pdf)

### 2. 把直觉翻成可以否证的几何事件

Heisenberg 公开摘要从路径、循环和相选择的直觉切换到同时钉住多点、条件循环以及短时泄漏。下阶段仍需核查条件化、符号和均匀几何代价。对 Wilson 的迁移以第 323–328 阶段未满足的尾部量词为准，比较固定物理厚度下正自由、无隙及扭曲三种对照在相同边界汇总中的信号。每个候选写清几何改动后所测的概率、谱量和误报条件。 [Heisenberg 摘要，固定版本](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/reasoning_traces/spontaneous-magnetization-quantum-heisenberg-ferromagnet.pdf)

### 3. 数值极值先提形状，再让相反方向变成验收条件

Anthropic 模自举记录显示了数值模式、从邻近专题引入解析方法、显式上界和饱和见证这几个阶段。对 Wilson，先把第 328 阶段的正松弛点看成「当前约束能容纳什么」的具体见证。本项目本轮先用单点的 W(k)≥0 排除了八个旧见证，四个生产实例的有理上端均下降且保持正值。进一步测试应面向全空间的残余正可行点，分别重算原可行点、对偶残差和固定圆热反例。优先保留确实削弱松弛且有严格有理见证的候选。 [Anthropic 公开导读与论文](https://www.anthropic.com/research/claude-black-hole-physics) · [Wilson 单点复算](../../../scalar/ir_reflection_cut.py) · [有理返回](../../frontier_2026/reflection-certificates.json)

### 4. 把注意力放到最小未证命题和最好的反例上

OpenAI 的 Navier–Stokes 公开方法采用不同问题版本、不同探索分支和汇合时的定向交换。Anthropic 的 ζ 记录保留从大量失败搜索转向有依据的少数路线，再独立复核与查先例的过程。可以把每轮简报缩为「当前最小未证输入、已经保留的假设、最便宜的失败对照、改变路线所需的见证」。第 327 阶段优先选固定原静止源的一条三倍距行，证明侧追踪足以增加约束的真 Wilson 恒等式，审查侧用相同尺规尝试热折叠及极小无隙尾。共同候选在一次看见严格余量后再扩为更长尾。 [Navier–Stokes 工作方法](https://openai.com/index/navier-stokes-solution/#how-we-found-the-proof) · [ζ 公开过程](https://www.anthropic.com/research/riemann-zeta)

### 5. 证明依赖图和原始失败件一起发布

费马形式化先用陈述依赖图管理子目标，Aletheia 用生成、怀疑式核查、修订和弃权记录管理答案。OpenAI 手稿版本记录显示了一个错误向依赖稿传播后如何撤回。对应本工具的做法是为每张卡写输入、产出、剩余量词和反例，保存能一键拒绝的旧版本。解析的 Wilson 输入、有限有理代数、统计区间各用适合的审核手段。 [费马形式化工作流](https://www.anthropic.com/research/formalizing-fermats-last-theorem) · [Aletheia](https://arxiv.org/html/2602.10177v3#S2) · [OpenAI 修订记录](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/history.md)

## 三、交分析侧的三项核验

1. **把排除旧见证变成更强的上界。** 单点八例的 W(k)≥0 排除已立。以全空间的真实热圆、同一尺规和当前可行点为新基线，用 2×2 或 3×3 反射主块改进。须给有理新上端和剩余见证。只排除原来的某个赋值时，记录全可行域仍容许的方向。
2. **把无界传播单独立项。** 同时把同一正真空谱的固定盒强耦合全深度、满足 Ward 逆矩的无隙前缀、有限温折叠作为公开测试。只有跨尺度复用了同一个读者且能说清统一常数来源的估计，才接第 327 阶段的递推。
3. **记录发散成本及重用结果。** 每轮记录检查过的分支、命中一条新恒等式或一个可复算反例的分支、最高阶未决依赖。后续分别比较简单盲查与有明确测试的定向查找。有效指标是新见证是否排除实际可行点、修正量词或验证额外的独立约束。

已有的只读基线为 `OPENBLAS_NUM_THREADS=1 python3 -B -m math_tools.check_stage_cards`。公开方法的核对随每轮[交接标准](../../RESEARCH_CYCLE.md)更新。数学文献和独立代码的本轮筛选见[外部成果复查](STAGES_323_328_SCAN.md)。
