# 2026 年 12 月 14 日定向核对

本轮追查的量是互异正整数集合 \(A\) 的余弦和深度
\(D(A)=-\min_\theta\sum_{a\in A}\cos(a\theta)\)，\(N=|A|\)。[CUBE](CUBE.md) 用 \(n=2N,K=2D(A)\)。截至此轮查到并核原件的一般下界中，最强者为 Shankar 的 \((N/\log(2N))^{1/4}\) 量级。此次三次界为项目内推导，尚待独立审阅。本轮没有作全球优先权或同行评议判断，也没有向外部发布。

## 同一问题的原件

|原件及核查版本|前提、实际结论和最小对照|
|---|---|
|[Shankar，2026-09-04，arXiv:2609.05338v1](https://arxiv.org/pdf/2609.05338v1)，定理 1.1 与第 2–3 节|对所有 \(N\) 个互异正整数，给 \(D(A)\gg N^{1/5}\)。用加法交集的不对称边界求平均，结合 Bedert 的两个输入。此处只对照量词，不把整数边界移植为 Wilson 谱的卷积恒等式。|
|[Shankar，2026-11-08，arXiv:2611.11144v1](https://arxiv.org/pdf/2611.11144v1)，定理 1.1–1.3、引理 2.1–2.2、3.2|一般结论如上。定理 1.2 的 \(n\ll K^3+K^4 E\log(2K)\) 多一个条件抽样的全变差 \(E\)。取 \(E\le1\) 仅回到四次代价。正向借鉴是检查一步和两步的核误差，本文直接保留带符号误差，未使用分块或假设 \(E\) 小。定理 1.3 的去对数条件涉及三元组计数。|
|[Bu、Khan、Yi、Barreto、Jha、Chandupatla、Nagpal，2026-12-02，arXiv:2610.17160v4](https://arxiv.org/pdf/2610.17160v4)，摘要及下界部分|一般 \(D(A)^3\|f_A\|_1^2\gg N\)，另对 \(A\subset[1,CN]\) 有 \(D(A)\gg_C N^{1/4}\)。只能得到 \(\|f_A\|_1\le2D(A)\) 时，第一条给五次代价。第二条的直径条件可被稀疏频集破坏。作者按 v4 原件。|
|[Zhang，2026-11-26，登记页](https://palomar-registry.org/entry.html?id=PALOMAR-2026-11-26-000032&version=1)，[固定稿定理 1](https://github.com/shengtongz/chowla-cosine-counterexample/blob/23b05e1a1668ee82b595de99a9e870db95adb927/manuscript/chowla_prime_square.pdf)，[Lean 总装](https://github.com/shengtongz/chowla-cosine-counterexample/blob/23b05e1a1668ee82b595de99a9e870db95adb927/ChowlaOpus/Main.lean)，[问题量词](https://github.com/shengtongz/chowla-cosine-counterexample/blob/23b05e1a1668ee82b595de99a9e870db95adb927/Solution.lean)|任给 \(\varepsilon>0\) 有任意大的集合使 \(D(A)<\varepsilon\sqrt N\)。原稿式 (1) 先固定参数 \(T\)，再取充分大的素数平方，不能自由将 \(T\) 当作 \(N\) 的幂。故与三次界兼容。按[仓库说明](https://github.com/shengtongz/chowla-cosine-counterexample/tree/23b05e1a1668ee82b595de99a9e870db95adb927)，Astra 6.2 在 Shengtong Zhang 提示下产生稿件与证明，Claude Opus 5.5 智能体在 Cursor 中完成 Lean 形式化。本轮读了上述文件，没有重编整个 Lean 工程。|
|[Yi Yu，2026-12-02，Zenodo 24763935](https://zenodo.org/records/24763935/files/ext_erdosproblems_510_erdos_510_sc_ext2.pdf)，摘要及第 1–2 节|平方根界以大剩余类片段与无重元素 \(h\) 重和的平方误差足够小为前提。本轮只采用该条件陈述，文中关于原猜想状态的叙述须与 Zhang 的原件分开。|
|[Su MingKai，2026-12-11，aiXiv:2612.03227](https://aixiv.online/pdf/2612.03227)，式 (1)、推论 1.1|Roth 的三元组不等式给无和集、Sidon 集的特例和反例族的必要条件。若三元组多则不能读作统一平方根界。该文说明其 Lean 工作覆盖代数推导。该编号属于 aiXiv。|

[原问题记录](https://www.erdosproblems.com/510) 在 2026-11-27 的修订中区分了幂次下界与平方根反例。该网页写 \(A\subset\mathbb Z\)，本卷三次界的直接正整数版不允许任意符号及重复绝对频率混用。例如同时出现 \(a,-a\) 时同一余弦系数变成二。只对经过对称化后恰为指标的情形用 (1)。全部非零绝对频率都成对出现可先整体除以二。

## OpenAI 与近期方法

在 [openai/math 固定版的总目录](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/overview.tex) 和仓内文本中检索 Chowla。第 007 项的[论文引言和首定理](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Ordinary-two-point-correlations-of-multiplicative-functions-September-24-2026/build/introduction.tex) 研究两个不成比例的仿射形式上的 Liouville 相关，量是随自然数截止增长的算术平均。未在该项目找到本题的统一余弦深度界。不能用其对数节省估计此处的 \(E\)、\(K\) 或 Wilson 尺度误差。

本轮用 [arXiv 题录接口](https://export.arxiv.org/api/query?search_query=all:%22Chowla%27s%20cosine%22&sortBy=submittedDate&sortOrder=descending&max_results=10) 和 [aiXiv 问题页](https://aixiv.online/problems/erdos-510) 定位近稿，再回到上述版本。题录检索有关键字和收录范围限制。项目例行 \(\mathtt{python3\ -B\ math\_tools/tool.py\ feeds}\) 所读公开源缓存覆盖 12 月 13–14 日，含 OpenAI 数学手稿、Anthropic 形式化、DeepMind 证明代码、arXiv 数学物理与格点、INSPIRE 和公开核验仓。此次未核到改变本题输入的另一项公司定理。

**可迁移的复核方式。** 把作者仓的终式与内部定理分开读，重点看阈值先后、外层量词和有没有额外误差项。对应到本卷，复算分别检查 \(A_0R=A_0\)、截断后的投影费用、辅助圆上非零频率的平方质量和分离大根后两种上端。未引入外文整段、账户内容或外部数值数据。
