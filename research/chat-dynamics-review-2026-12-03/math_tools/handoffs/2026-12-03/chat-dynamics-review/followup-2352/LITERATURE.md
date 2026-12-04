# 这一轮的文献接口：构造得分、覆盖谱底、核查循环前提

使用常规检索与 SciSpace 发现候选，再查作者、期刊或 arXiv 原文。下述为定向筛选，不能称为全量全文献搜索。未读全文的条目明确标出。大量检索命中的“质量间隙证明”预印本没有因为标题或摘要声称成功而被当作已证输入。

## 1. Nambu：同时保持多个旧观测的构造语言

Yoichiro Nambu, *Generalized Hamiltonian Dynamics*, Physical Review D **7** (1973), 2405–2412，DOI [10.1103/PhysRevD.7.2405](https://doi.org/10.1103/PhysRevD.7.2405)。本轮核期刊摘要、元数据和可检索引言；未取得全文的成功打开结果。

可移用的是多守恒量与保体积切向场的组织方式。对 $d$ 维有向流形及 $d-1$ 个光滑旧观测 $F_i$，可定义 $\iota_V\omega=dF_1\wedge\cdots\wedge dF_{d-1}$。外微分直接给散度为零，且 $VF_i=0$。这是本报告用于解释 STAR 的一般微分形式推导，STAR 自身已经写有该构造；不主张新发明。

最有意义的推广问题是：旧观测的微分有大量代数依赖时，怎样生成一个覆盖其共同切空间的局部场族，并同时控制多项式次数与实际成本。Nambu 论文不提供 Wilson 晚态响应或质量下界。

## 2. Stein：由原密度直接生成合法新观测

Guillaume Mijoule, Martin Raič, Gesine Reinert, Yvik Swan, *Stein's density method for multivariate continuous distributions*, Electronic Journal of Probability **28** (2023), article 59，DOI [10.1214/22-EJP883](https://doi.org/10.1214/22-EJP883)，[作者预印本](https://arxiv.org/pdf/2101.05079)。本轮读取引言、密度散度算子及相关 Poincaré 条件段落，非逐页全文审计。

对密度 $\rho$ 和向量场 $a$，$\rho^{-1}\operatorname{div}(\rho a)$ 给积分分部恒等式；归一化常数消去。我们的负号约定 $S=-\rho^{-1}\operatorname{div}(\rho a)$ 给 $\langle S,f\rangle=E[a\cdot\nabla f]$。与切向场合用，它自动消除旧观测并保留指定新响应。

这解释为什么下一步应搜索“场 $a$ 加目标响应”，而非只在一组固定面函数上调线性系数。论文提供一般算子组织，不提供四维 Wilson 的统一响应、跨尺度逆成本或完整场论结论。

一个需排除的循环输入是 Courtade–Fathi–Pananjady 的 *Existence of Stein kernels under a spectral gap, and discrepancy bounds*，[arXiv:1703.07707](https://arxiv.org/abs/1703.07707)。它以 Poincaré/谱隙假设取得某类 Stein 核。可以借其变分方法，不能把待证物理隙先当成构造成本已付。此次只核摘要及谱隙构造的相关段落。

## 3. 条件期望粗粒化：纤维控制与慢变量控制必须分开

Frédéric Legoll and Tony Lelièvre, *Effective dynamics using conditional expectations*, Nonlinearity **23** (2010)，DOI [10.1088/0951-7715/23/9/006](https://doi.org/10.1088/0951-7715/23/9/006)，[原稿](https://arxiv.org/pdf/0906.4865)。本轮读取建模、Proposition 3.1、Corollary 3.1 及其假设位置。

论文把条件期望用于粗变量动力学，并用纤维上的一致对数 Sobolev 常数、耦合强度等控制误差。其长期结论还要求粗边缘的控制。对于本项目，它提醒我们：保持所有面迹不变的内部切场即使丰富，也不能自动压制面迹本身形成的慢模；尚需共同覆盖与物理时间成本。该工作研究的是相应随机动力学，不能将辅助更新的混合率当成 Yang–Mills 物理转移的质量。

可做的具体探索：把“旧面信息”当粗变量，以切向得分处理纤维内剩余态，再用独立的跨纤维响应估计；每一步都写原波范数下的交叉成本。是否能形成一致两尺度不等式尚开放。

## 4. Müntz / Hardy：时间采样集合如何真正覆盖低能

Emmanuel Fricain and Pascal Lefèvre, *L²-Müntz spaces as model spaces*，[作者 PDF](https://pro.univ-lille.fr/fileadmin/user_upload/pages_pros/emmanuel_fricain/Muntz-model.pdf)。本轮核前部关于 Mellin、Hardy 再生核与 Blaschke 条件的论述；非全篇认证。

这篇已被上游 height-table 引用。它为指数族和谱底覆盖提供函数论语言。本项目 HEIGHT 的圆盘零点乘积证明自足，允许任意正谱重数；不能直接把特殊 Hardy 空间完备性当作 Wilson 完备性。最值得继续查的是稳定插值与系数范数：覆盖子空间只是第一步，net-step 还要求实际展开的归一成本可负担。

## 5. 直接/间接环方程：给填核搜索组织候选基

Xizhe Liu and Gang Yang, *Direct and Indirect Loop Equations in Lattice Yang-Mills Theory*，[arXiv:2601.04316v2](https://arxiv.org/html/2601.04316v2)。本轮核作者、摘要、直接/间接方程的设置；未逐式复核全文。

论文以几何面切与子环切组织局部方程及独立算符基。适合当前任务的是：在正确立方表示与零动量投影后，系统筛选六环响应核之外的八边、十边及复合环，避免枚举大量受迹关系约束的重复方向。环方程及有限基秩不能自动给正响应或无限阶一致常数，候选仍须通过 STAR→时间预算的同源检验。

## 6. 可执行的组合与停止条件

1. 先对固定 Ward 源和旧联合信息定义响应核，保持真实规范约束与表示。
2. 用切向场/加权散度产生合法新观测，以环方程约简重复候选。
3. 对同一目标保留 $A,E,K,G_0,G_1$ 全部交叉，冻结系数并独立验收 $\eta,\alpha$。
4. 通过实际高度覆盖进入低能；若子空间覆盖好但系数成本爆炸，转攻稳定逼近，不再单纯加列。

这四步是建议的研究组织方式。可借鉴公开模型工作中的构造、反例和独立检查分工；本轮未发现或声称能访问任何模型的私有内部推理记录。
