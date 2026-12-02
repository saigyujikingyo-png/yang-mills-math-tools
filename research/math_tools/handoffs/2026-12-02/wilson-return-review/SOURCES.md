# 公开的模型研究方法与本轮 Wilson 对照

截至 2026 年 12 月 2 日。对 OpenAI 官方库 375 个项目家族的 730 份论文逐份扫描全文，在当日固定提交中有 240 份命中六组检索式。更新/首返 24 份，Schur 补或 Feshbach 68 份，有限尺度判据 4 份，Gram 矩阵 139 份，指数矩 89 份，条件混合两组专用术语 2 份。同一论文可以多次命中。另逐份读入该提交的 10 份公开研究过程 PDF，并检查 Anthropic 正式数学库的 6 个项目目录。以下归纳的是作者公开的论证、过程摘要和形式化说明。本项目的推论在工具卡中另行证明。这个清单描述了公开材料的覆盖范围。[扫描数据与固定原文地址](scan-results.json) · [逐稿目录](../../../frontier_2026/openai-2026-12-02.tsv) · [OpenAI 过程摘要原目录](https://github.com/openai/math/tree/3344da59991ed94f9ba711217b29c1d760badfa6/reasoning_traces) · [Anthropic 固定目录](https://github.com/anthropics/formal-math/tree/6bb031d7ecd6f25331359cd20e5d4333f389da9b)

| 原文做法及成立对象 | 本项目的迁移、验收及限制 |
|---|---|
| OpenAI 的临界蜂窝自避行走将路径拆为不可约桥，在不同条件化律之间逐一估计。对自由行走有结论只覆盖自然密度一的长度。[原论文](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Renewal-and-changes-of-law-for-critical-honeycomb-walks-September-26-2026/main.pdf) | 取物理时间转移的正首返 \(u_j\)，推导前缀卷积误差和开窗截断测试。行走的桥概率与指数不能代入 Wilson 时间转移。“蜂窝自避行走”和四维蜂巢规范场是不同的问题。 |
| OpenAI 的周期自旋一 Haldane 文稿把配分函数写成空间矩，由两种纯度和有限初始化推出均匀界；另一篇在有边界场的奇长度链上选态。[周期论文](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-periodic-spin-one-Haldane-gap-September-24-2026/paper.pdf) · [边界场论文](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/A-boundary-field-gap-for-the-spin-one-Heisenberg-chain-September-24-2026/paper.pdf) | 本轮实测用同一 Wilson 空间盒的两个热圆及同一独立预算内的短圆纯度。要移植周期传播，需要对 Wilson 证明保留正性与几何的递推。在一个边界选相的证书上改变周期时，须重新识别真空。 |
| OpenAI 的高温 SK 文稿得到固定 \(0<\beta<1\) 时无外场高斯自旋玻璃的单站热浴生成元隙。Laughlin 文稿利用全 Fock 空间的 \(H^2\ge\gamma H\)，覆盖允许的粒子数。[SK 论文](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/A-spectral-gap-throughout-the-high-temperature-Sherrington-Kirkpatrick-phase-September-24-2026/main.pdf) · [Laughlin 论文](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/A-Fock-space-inequality-and-the-Laughlin-spectral-gap-September-24-2026/A-Fock-space-inequality-and-the-Laughlin-spectral-gap-September-24-2026.pdf) | 前者适合对照带条件边界的局部稳定估计，蒙特卡洛热浴时间与物理欧氏时间须区分。后者提示在一个共同空间验证不等式。我们的 19 阶反射块确实检出分别验证三个块时遗漏的负平方。 |
| OpenAI 十一月强多项式 LP 稿明确区分实算术步数与有理中间值的位数。[原论文](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Strongly-polynomial-linear-programming-November-24-2026/paper.pdf) | 本轮沿用 SciPy 的 HiGHS 候选与项目原有有理消元，加入对违反的外部原环逐次施加幅界的步骤，最后逐条复核。没有使用该论文算法或其复杂度界。 |
| OpenAI 的稀释自旋玻璃过程摘要记录了归一化所需的小分母以及配对重叠不能决定多重重叠。普通两点相关过程摘要记录了对返回因子过早取绝对值会破坏消去。Vlasov–Maxwell 摘要记录了在极短区间重新检验加权估计。[自旋玻璃摘要](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/reasoning_traces/mezard-parisi-formula.pdf) · [两点相关摘要](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/reasoning_traces/ordinary-two-point-correlations.pdf) · [Vlasov–Maxwell 摘要](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/reasoning_traces/relativistic-vlasov-maxwell.pdf) | 在同一环字的两个交叉配对完全消去后才对平方和取界。用 \(1/(1+P_N)\) 组织带权误差，直接列出每个测时距的误差代价。用超薄有隙阈值检验倍时重叠判据的必要性。 |
| Anthropic 12 月 2 日发布的 Hilbert 不变子空间论文把有限维算子置入共同空间，逐层控制扰动，再核算有限次多项式留给极限的误差。论文和 Lean 的具体极限表述在作者清单中分列。[论文与署名](https://github.com/anthropics/formal-math/tree/6bb031d7ecd6f25331359cd20e5d4333f389da9b/isp-hilbert-spaces) · [形式化差异](https://github.com/anthropics/formal-math/blob/6bb031d7ecd6f25331359cd20e5d4333f389da9b/isp-hilbert-spaces/DEVIATIONS.md) | 若同一比较空间中的转移为收缩，算子误差 \(\delta_T\)、归一源误差 \(\delta_v\) 给第 \(j\) 个矩误差 \(j\delta_T+2\delta_v\)，由幂的望远镜求和即得。结合本轮工具，上述误差可直接传给首返和开窗。原论文构造非正规算子。Wilson 正自伴转移的共同嵌入、量词和误差仍要独立证明。 |
| Anthropic 的无自旋模自举在二维 CFT 的模不变性下研究整类允许的有符号泛函，并将数值现象和证明的界分列。其相关形式化成果还分别给出陈述与证明。[模自举原论文及来源](https://hexagonmath.org/2611.00174v1) · [ζ 研究说明](https://www.anthropic.com/research/riemann-zeta) | 以候选负方向形成可手验的合法泛函，拿旧坐标反驳，再把谱保留、坐标放开重新求解。固定几何下找到四个新可行点是本轮验收结果。未移用模不变性或 CFT 数值。 |

**外部物理学对照。** 有限 \(SU(2)\) 单迹 Wilson 环上的线性化和正性自举，与经高长度中间环消元得到的间接等式，分别有 Kazakov–Zheng 和 Liu–Yang 的直接参考。我们的区别是针对同一已校准反号目标精确逐字重放。蜂巢应力的九维不可约表示是独立于两家公司、更加贴近实际匹配的新线索。[有限 \(N\) 自举](https://arxiv.org/abs/2404.16925) · [直接与间接环方程](https://arxiv.org/abs/2601.04316) · [蜂巢的应力匹配与反例](HONEYCOMB.md)

本次使用的原文版本、六个全文检索式及所选 PDF 的 Git blob 散列均可重放。用原有缓存可离线重扫，若需从作者库取原文可在下列命令中加 *--download*，下载约六百 MB 并使用 *pdftotext*。离线研究包内保留逐稿索引、命中记录和所有本项目的复核数据。

~~~bash
D=math_tools/handoffs/2026-12-02/wilson-return-review
python3 -B "$D/scan_sources.py" /tmp/ym-openai-math-wilson-scan
~~~
