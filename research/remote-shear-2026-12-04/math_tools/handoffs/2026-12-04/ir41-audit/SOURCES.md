# 核读原文及迁移范围

2026 年 12 月 4 日运行项目的公开来源命令，复用最近一次涵盖 11 个源的缓存。项目公开核验仓、Gaugefields.jl 及两项 arXiv 最近检查为 12 月 4 日 04:02–04:04 UTC。其余最近检查为 12 月 2 日 16:28–16:46 UTC，均在两日窗口内。本轮另核读下列原文。第 39 轮格帧与第 40 轮周期偏振计数提供已发表的项目内对照。[扫描规范](../../../RESEARCH_CYCLE.md) · [第39轮固定版本](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/932fac6c66ad933bee68e28ccb6ee610b502e19d/research/oblique-shear-2026-12-04)

| 原文 | 对本轮实际提供的输入与复核 |
|---|---|
| Denis Karateev，arXiv:2012.08538v3 | 式 3.49–3.50 区分类时壳的两种正应力谱，附录 E.3 给欧氏标量传播子。本次光锥及点积分的单调性沿用项目已算的截面，并在真实时间二差内重作动量矩导数。原文没有本轮两近邻晚时公式。[原文](https://arxiv.org/pdf/2012.08538v3#page=22) |
| H. Osborn、A. Petkou，Ann. Phys. 231 (1994) | 式 2.23 以及 5.14–5.16 给出四维共形应力的张量二点和自由向量的非零系数。两次横向投影得到 \(w(r)\propto r^{-8}\)。本轮对同一双差在 \(t=40000\) 作三个严格有理数运算，并由矩得到 \(7505/81\)。[原文](https://arxiv.org/pdf/hep-th/9307010#page=20) |
| L. Dolan、Y. Sun，arXiv:1411.2563v2 | 第 3 节和式 4.18–4.26 将拓扑通量与两横偏振的非零振子分开。取零通量时间真空，独立枚举最低双光子壳。原文没有剪切预测读数，主壳以上的所有模式亦须估界。[原文](https://arxiv.org/pdf/1411.2563v2#page=13) |
| F. Bonnet 等，arXiv:hep-lat/0411028v1 | 式 17–19 对比连续粒子色散与自由格玻色子色散。本文只用自由色散这个可精确推导的输入，实际被积场为最近邻四维高斯场及中心差剪切，数值没有使用该论文的介子数据。[原文](https://arxiv.org/pdf/hep-lat/0411028#page=6) |
| M. Dütsch、K.-H. Rehren，arXiv:math-ph/0209035v1 | 第 1–2 节的局部广义自由场允许正的多项式有界质量测度。本文的薄权例采用有限总量的紧支撑离散测度和局部守恒改进场。原文说明一般 GFF 的平移应力可以有奇异涨落，故真 Ward 应力的无统一时间反例另外由有限个独立自由场构成。[原文](https://arxiv.org/pdf/math-ph/0209035#page=2) |
| X.-L. Meng、W. H. Wong，Statistica Sinica 6 (1996), 831–860 | 第 2 节给共同支撑上的桥抽样恒等式。本文对两种 Wilson 周期邻接构造共同标签 Haar 空间，将有界桥的期望相等式应用到 \(k-q_0d\)。原文不包含本项目所需的缝漂移大小或随盒可求和性。最小复核是对 16 根 \(\mathbb Z_2\) 边及三种桥参数的精确枚举。[原文](https://www2.stat.duke.edu/~scs/Courses/Stat376/Papers/NormConstants/MengWongStatSin1996.pdf) |
| Yang–Mills 项目原核验，固定提交 319ecd5 | AcceptanceSpec 的 LatticeAndScale 写出裸耦合、有限矩和有序提取。相分解及正分离原矩的连续性使真正的混合空窗可传给指定相。新四阶读数和扩盒缝费用仍须各自验证。[固定原文件](https://raw.githubusercontent.com/yang-mills-group/YM/319ecd5274241200b27bb5b143a59133fd670ea6/submissions/openai-20261028/checks/AcceptanceSpec.lean) · [相矩使用范围](../../../../scalar/phase_support.md) |

公司公开数学方法沿用上轮已核读的三个固定版本。此次采用的是把发现、数值例证和反例的严格判定拆开。高斯格与真实自由场乘积由独立动量积分重放，Maxwell 符号由有理尾界决定，扩盒作用在另一套原格中逐配置计数。相应三种复核代码已在本轮实际运行。项目中新推导写在手稿与标准库检验中，尚无相应新 Lean 形式化。[OpenAI 数学仓](https://github.com/openai/math/commit/3344da59991ed94f9ba711217b29c1d760badfa6) · [Anthropic 数学仓](https://github.com/anthropics/formal-math/commit/487d55985d80f85f6b749248c513ec43eae38336) · [DeepMind 形式化仓](https://github.com/google-deepmind/alphaproof-nexus-results/commit/0647711a71183c1ea492ad60860776617ce1ea88)
