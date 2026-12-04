# 2026-12-04 · Frontier research update 2

冻结上游：anthropics/formal-math 6bb031d7ecd6f25331359cd20e5d4333f389da9b（2026-12-02 18:16:55Z），openai/math 3344da59991ed94f9ba711217b29c1d760badfa6（2026-11-25 00:18:47Z），lsernau/grh-lean 72fead102f663d5c7a407964a13dc0cf9d977207（2026-11-25 20:38:07Z）。
本轮延续既有 375 家族/730 稿件索引，不重复收录；新增 Anthropic 全部 6 个公开 formal-math 项目的目录级索引、RH 独立验证和最新导读、两家 11 月末新增成果的核验边界。目录全覆盖不等于全文分析，更不等于证明认证。未下载 17M 行原始包，未在本轮运行任何 Lean 工程。

## GRH — 首要新语料
- 原发现者 [20 Nov 四页说明](https://alpo.ge/remark.pdf)（读了完整提取正文和第3、4页图）。原包链接在其脚注；公开粗时间线 10/6–11/16，不等于原始内部日志。
- [原 Lean 独立核验](https://math.mit.edu/~drew/grh/)，[压缩版独立核验](https://math.mit.edu/~drew/shortgrh/)，均更新于 11/27。原证明 175187 模块、17374215 总行、15531759 非空非注释代码行；compact 794 文件、112827 总行、76149 代码行；readable 803 文件、477124 总行、299902 代码行。相同单位的压缩比约154x（总行）、204x（代码），不能混用。
- [Lean FRO / Mathlib 联合声明](https://lean-lang.org/blog/2026-11-21-lean-verification-of-the-riemann-hypothesis/)（该固定网址若不可用，以 MIT 核验页的链接为准）；Mathlib RH 的 statement matching、标准三公理、独立 kernel、隔离检查证据。
- [Rubinstein 导读入口](https://math.uwaterloo.ca/~mrubinst/alpoge_claude_grh/)，[最新 PDF](https://math.uwaterloo.ca/~mrubinst/alpoge_claude_grh/rh-outline.pdf) 实际 PDF 版本 1.5.7、2026-11-29、49页；入口说明的 45页 11/27 版本已经滞后。选择性核对 §§0, 8–10, 11–14 的核心提纲和公式；导读 A/B/C 来自 Lean，并非导读自行完整证明。
- [GRH Polymath](https://terrytao.wordpress.com/2026/11/24/g-r-h-polymath/) 理解、简化、拓展；[Clay 官方状态](https://www.claymath.org/millennium/riemann-hypothesis/) Active（本轮直接查看）。机器证据极强，正式学术理解、发表、Clay 认可另列。
- 证明范围 RH 及 Dirichlet GRH，不声称 Dedekind/Hecke/一般自守 L 函数全部成立。

## Anthropic 新增/补收
正式目录见 ANTHROPIC-CATALOG-1204.tsv。6 个项目中 3sum-apsp 是人类论文的 AI 形式化，不能把原发现全部归给模型。zeta23 的 >2/3 且简单零点是独立成果（RH 并不蕴涵所有零点简单）。
- ISP：12/2 发布，作者记述 11/14 发现，5 页正文及 Lean，Anthropic 人工审阅；正式陈述、论文、DEVIATIONS 已读取，外部学术接受未核实。论文用扩张算子范数极限，Lean 用零扩张强极限；相同 headline 不代表相同中间证明。见 METHOD-CARDS-1204.md。
- ETH：作者提供给其他模型的可解释精简提示及较弱复推报告。这是可操作的跨模型科研能力迁移实例，不等于重构隐藏推理。
- VP/VNP（11/23）：对所有域 Hamiltonian cycle 的超多项式算术电路下界，permanent 限特征非2，含近似电路主张。仓库报告作者端形式化，无人类数学家完整检查；不等于 P≠NP。
- 11/30 四篇 lattice 论文：纳入纯数学成果索引与机器模型、形式化边界；不建立实际密码攻击流程。外部核验记录 https://mathematics.distributed.systems/results/ 。算法渐近结论与实际可行性严格分开。

## OpenAI 最新官方版本
本轮确认 main 仍为 3344da59，11/24 的 379、380 两家族、9 篇已在原索引；无需重新计数。核对 tensor geometry 正文 introduction、Lean scope 379/380、矩阵乘法及 LP README：
- [family 379 scope](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/lean/docs/379.md)：欧几里得张量谱价格、路径/树/网格的算术复杂性分离、永久式/Hamiltonian cycle、Fourier 变换、整数乘法、矩阵乘法指数 9/4、sunflowers。严格分清 exact hierarchy 已列 Lean 证明和更强定量 border bounds 仍未形式化，以及无限维 Hilbert 空间推广未形式化。
- [family 380 scope](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/lean/docs/380.md)：强多项式 LP，论文称任意实系数，Lean 范围为有理数据、固定有理 RAM；稀疏 Farkas 证书/原对偶最优/改进射线。多面体图直径超多项式（Hirsch 多项式猜想反例），说明高效全局算法不必沿局部图行走。
- 两家 VP≠VNP 的公开日期 11/23，OpenAI history 报告其结果获得日期 11/6；不据发布时间独断优先权，不声称一般布尔复杂性分离。
- [OpenAI Navier–Stokes 公告](https://openai.com/index/navier-stokes-solution/)：约万级 concurrent agents、分组覆盖 A/B vs C/D、工具与隔离、9月内部系统。是科研组织证据，不等于可直接复制模型规模。
- 既有项目已有 Frontier Math release 和方法卡；此次新文件是 1204 增量，不修改原记录或 YM 主证明。

## 进一步阅读状态
已读：GRH 原发现说明、最新导读的整体及关键部分；ISP paper.tex 正文、Statement/DEVIATIONS 重点；Anthropic 6 项目 README、ETH condensed idea；OpenAI 379 intro/379/380 scope 和相关 README。
仍未完成：所有 730 篇正文逐篇方法抽取，GRH 794 模块完整依赖分析，VP/ETH 两家完整技术证明并排，所有其他 Anthropic 科学输出的穷尽检索，独立 Lean 回放。新增方法卡与数学诊断不是新 Wilson gap。
