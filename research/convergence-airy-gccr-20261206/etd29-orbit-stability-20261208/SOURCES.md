# ETD29 来源与实际阅读范围

记录日期：2026-12-08（Europe/London）。本记录对应 ETD27 后续的多薄带轨道稳定性、剩余变量的拓扑检测及有符号响应研究。

## 1. 记录规则与核查状态

- 本文件只登记本轮实际进行的 SciSpace 检索、原始论文阅读及方法资料阅读；下面的检索主题是内容摘要，不冒充逐字查询日志。
- SciSpace 用于论文发现与书目交叉检查。具体公式及定理的依据是下面注明的作者全文、机构全文或原始论文版本。SciSpace 的摘要、自动 TL;DR 和引用次数均不作为证明。
- `paper_id` 是本轮 SciSpace 实际返回的标识，可用于统一展示。未取得某条来源的 SciSpace 标识时明确记为“无”，不补造标识。本文未调用 `show_table`，由主任务统一处理展示。
- “实际阅读范围”不等于通读全文。本文仅对实际查看的章节、公式、证明段落或摘要范围作出说明。
- 本轮没有调用外部模型服务完成独立模型复核，没有运行 Lean。协作 agent 的阅读和推导复核不等于独立外部模型验证或形式化验证。
- 本文件是来源审计记录，不增加数学 ETD 循环数；方法搜索也不计为数学循环。

## 2. SciSpace 实际检索主题

本轮检索覆盖以下具体问题，并据检索结果打开有关原始全文：

1. SU(2)/SO(3) 的中心扭曲、涡旋自由能、电通量的有限 Fourier 变换，以及局部中心提升与全局 twist 条件。
2. 副本交换簇对连通相关函数的表达，及其适用条件是否足以推广到未经规范对齐的 Wilson 链接交换。
3. 有限格距下的 twist 检测、SO(3) 单极子障碍、真实联合扭曲系综的数值抽样方法。
4. 二元 parity、sum-product/check-node 的 box-plus 运算、Lipschitz 稳定性，以及 BSC 的 information combining。

本轮并未从这些检索中获得四维连续 Yang–Mills 质量间隙的现成证明，也未获得实际 Wilson 测度下多薄带占有率或有符号抵消的现成定理。

## 3. 直接支持本轮公式的主来源

### S01. Loeliger 等：二元偏差相乘与 box-plus

**书目。** Hans-Andrea Loeliger, Felix Lustenberger, Markus Helfenstein, Felix Tarköy, “Probability Propagation and Decoding in Analog VLSI,” *IEEE Transactions on Information Theory* **47**(2), 837–843 (2001)。DOI：`10.1109/18.910594`。

- [作者保存的正式全文](https://people.ee.ethz.ch/~loeliger/localpapers/AnDecIT2001.pdf)
- [作者书目页面](https://people.ee.ethz.ch/~loeliger/)
- [SciSpace 记录](https://scispace.com/papers/probability-propagation-and-decoding-in-analog-vlsi-4ih1bb5z1q)
- `paper_id`: `probability-propagation-and-decoding-in-analog-vlsi-4ih1bb5z1q`
- **实际阅读范围：** 正式全文 §II “The Soft Exclusive–OR Gate”，印刷页 838，公式 (2)–(3)，以及书目信息。

**支持内容。** 对独立二元变量的 XOR，公式 (2) 给出二元偏差相乘；公式 (3) 给出全 log-likelihood ratio 的合成

\[
L_Z=2\operatorname{atanh}\!\left[\tanh(L_X/2)\tanh(L_Y/2)\right].
\]

以半 log-odds 为变量，它就是本轮使用的二元 box-plus 运算。

**不支持内容。** 该文没有证明本轮的 Wilson 薄带占有率或严格物理收缩。不能把 coding 中独立二元变量的概率解释直接替换为实际 Wilson 薄带独立性；本轮误差界应作为逐外部构型的代数不等式证明。

**元数据修正。** SciSpace 此记录显示 1998 年会议版本的信息，与 2001 年期刊版合并。公式引用采用上述 2001 年正式全文，不能把两者视作两个独立验证来源。DOI 与正式书目信息另经书目记录核对。

### S02. Méasson 等：check-node 映射的 Lipschitz 先例

**书目。** Cyril Méasson, Andrea Montanari, Tom Richardson, Rüdiger Urbanke, “The Generalized Area Theorem and Some of its Consequences.” arXiv:`cs/0511039`（2005）；期刊版 DOI：`10.1109/TIT.2009.2030457`（2009）。

- [作者保存的全文](https://web.stanford.edu/~montanar/RESEARCH/FILEPAP/gatpap.pdf)
- [arXiv 记录](https://arxiv.org/abs/cs/0511039)
- [SciSpace 期刊记录](https://scispace.com/papers/the-generalized-area-theorem-and-some-of-its-consequences-5fbed04tvk)
- `paper_id`（期刊）：`the-generalized-area-theorem-and-some-of-its-consequences-5fbed04tvk`
- `paper_id`（预印本）：`the-generalized-area-theorem-and-some-of-its-consequences-3kd6ibdqsv`
- **实际阅读范围：** 作者 PDF 第 15 页，Theorem 6 的证明中关于连续性和不动点的段落。

**支持内容。** 该证明明确使用 check-node 映射

\[
(x_i)_i\longmapsto 2\operatorname{atanh}\prod_i\tanh(x_i/2)
\]

的 Lipschitz 连续性。这为将本轮工作放在经典 box-plus 稳定性背景下提供直接依据。

**不支持内容。** 已查看的段落没有给出本轮所需的 sharp \(\ell^\infty\) 常数 \(1\)，也没有给出本轮参考替换误差的闭式常数。该精确不等式须在本仓库自包含证明，不能标为该文原有定理。SciSpace 的短作者信息遗漏 Urbanke，书目采用原始 PDF 的四位作者。

### S03. DLMF：Bessel 递推、微分及积分表示

**来源。** NIST Digital Library of Mathematical Functions，在线第 10 章，本轮访问的 §10.29 与 §10.32。

- [§10.29 Recurrence Relations and Derivatives](https://dlmf.nist.gov/10.29)
- [§10.32 Integral Representations](https://dlmf.nist.gov/10.32)
- `paper_id`: 无；这是直接查阅的官方数学参考资料，不是 SciSpace 论文记录。
- **实际阅读范围：** 上述两节中修改 Bessel 函数的递推、导数及积分表示；未据此声称通读 DLMF 第 10 章。

**支持内容。** 这些恒等式支持核对归一化的单链接 Haar 积分 \(F_0(h)=2I_1(h)/h\) 与相应 Bessel 导数变换。球面 Haar 测度的归一化、\(h=0\) 的连续延拓及其如何嵌入本轮积分仍须在证明中说明。

**不支持内容。** 这些条目本身不证明交错私有链接的几何覆盖、所有链接的条件独立性、\(R_e\geq0\)、一致 Gram 响应界或实际 Wilson 测度的概率估计。

### S04. de Forcrand–Jahn：局部提升、全局 twist 与平坦 holonomy

**书目。** Philippe de Forcrand, Oliver Jahn, “Comparison of SO(3) and SU(2) lattice gauge theory,” *Nuclear Physics B* **651**, 125–142 (2003)。DOI：`10.1016/S0550-3213(02)01123-9`。arXiv:`hep-lat/0211004`。

- [原始全文](https://arxiv.org/pdf/hep-lat/0211004)
- [SciSpace 记录](https://scispace.com/papers/comparison-of-so-3-and-su-2-lattice-gauge-theory-ptvcz9bfd7ty)
- `paper_id`: `comparison-of-so-3-and-su-2-lattice-gauge-theory-ptvcz9bfd7ty`
- **实际阅读范围：** §3 公式 (8)–(12)；§4 公式 (16)、(18)–(19) 及相邻的 twist 诊断说明；附录 “Twist and Polyakov loops”，公式 (26)–(31)。

**支持内容。** §3 区分局部 cube 条件与环面上的全局 twist 条件；§4 讨论通过面元符号构造的诊断及有限格距的缺陷。公式 (18)–(19) 的 twist-eater 使用

\[
\Gamma_\mu\Gamma_\nu\Gamma_\mu^\dagger\Gamma_\nu^\dagger
=z_{\mu\nu}^{*}\,1.
\]

附录给出 SU(2) 的反对易中心相位及 generalized Polyakov loops 对 twist 的检测关系。

**不支持内容。** 平坦 twist-eater 存在性有文中的 orthogonal-twist 限制；不是任意扭曲的无条件构造。论文不能判定本仓库具体积分带之后哪些完整非收缩 loops 仍被保留，也不能把有限格距面元符号自动变成无缺陷 cocycle。闭面检测器消失，不自动等于全部全局或统计检测器消失。

**元数据修正。** SciSpace 所列仓储年份与正式发表年份不一致；这里采用 2003 年期刊版及上述原始预印本。

### S05. de Forcrand–von Smekal：电通量与扭曲系综的 Fourier 关系

**书目。** Philippe de Forcrand, Lorenz von Smekal, “'t Hooft loops, electric flux sectors, and confinement in SU(2) Yang-Mills theory,” *Physical Review D* **66**, 011504(R) (2002)。DOI：`10.1103/PhysRevD.66.011504`。arXiv:`hep-lat/0107018`。

- [原始全文](https://arxiv.org/pdf/hep-lat/0107018)
- [SciSpace 记录](https://scispace.com/papers/t-hooft-loops-electric-flux-sectors-and-confinement-in-su-2-4zb5ayhszt)
- `paper_id`: `t-hooft-loops-electric-flux-sectors-and-confinement-in-su-2-4zb5ayhszt`
- **实际阅读范围：** 公式 (10)、(16) 及其邻近关于系综和归一化的说明。

**支持内容。** 公式 (10) 给出扭曲分区函数到电通量分区函数的有限 Fourier 变换；公式 (16) 给出对应扩展系综中的 Polyakov 相关解释。

**不支持内容。** 该扩展系综不能在有限体积下不经论证就等同于单一周期边界系综。论文的数值禁闭证据不是四维连续极限的质量间隙定理，也不直接给出本轮多薄带的有符号抵消界。

### S06. Hasenbusch：交换簇的连通相关函数估计

**书目。** Martin Hasenbusch, “Variance-reduced estimator of the connected two-point function in the presence of a broken Z2-symmetry,” *Physical Review E* **93**, 032140 (2016)。DOI：`10.1103/PhysRevE.93.032140`。arXiv:`1512.02491`。

- [原始全文](https://arxiv.org/pdf/1512.02491)
- [SciSpace 记录](https://scispace.com/papers/variance-reduced-estimator-of-the-connected-two-point-3jkuajw4hg)
- `paper_id`: `variance-reduced-estimator-of-the-connected-two-point-3jkuajw4hg`
- **实际阅读范围：** §II 的双副本差分相关函数、交换簇构造及对簇符号求和的估计器。

**支持内容。** 双副本差分表达与逐连通分量的交换对称性可以消去属于不同交换簇的贡献，提供精确消去机制的模型参照。

**不支持内容。** 文中的自旋模型和铁磁嵌入条件不自动适用于原始 SU(2) 链接交换。图连通性与物理相关长度的对应必须另证；该文不排除本轮发现的规范坐标伪锁定，也不证明三副本 Gram 交换图的物理衰减。

### S07. Kanazawa：Tomboulis–Yaffe 型不等式的适用范围

**书目。** T. Kanazawa, “Generalizing the Tomboulis–Yaffe inequality to SU(N) lattice gauge theories and general classical spin systems,” *Annals of Physics* **324**, 1634–1665 (2009)。DOI：`10.1016/j.aop.2009.04.002`。arXiv:`0808.3442`。

- [原始全文](https://arxiv.org/pdf/0808.3442)
- [SciSpace 记录](https://scispace.com/papers/generalizing-the-tomboulis-yaffe-inequality-to-su-n-lattice-3r6sndglie)
- `paper_id`: `generalizing-the-tomboulis-yaffe-inequality-to-su-n-lattice-3r6sndglie`
- **实际阅读范围：** 规范理论部分的 Theorem 2 及相邻的条件、定义和解释；核对规范 Wilson-loop 结论与后文自旋模型结论的区别。

**支持内容。** 在规定的几何及反射正性等条件下，把非零 N-ality 表示的 Wilson-loop 界联系到 twist/Fourier 量。

**不支持内容。** 这个接口不替代涡旋或电通量输入本身的估计。不能把论文中的自旋模型质量间隙结论直接标为四维 Wilson Yang–Mills 的完整物理谱或连续质量间隙定理。

## 4. 另外实际检索和阅读的相关论文

### S08. Land–Hoeher–Huber：parity 的 information combining

**书目。** Ingmar Land, Peter A. Hoeher, Johannes Huber, “Bounds on Information Combining for Parity-Check Equations” (2004)，会议论文，68–71。DOI：`10.1109/IZS.2004.1287390`。

- [机构保存的全文](https://vbn.aau.dk/ws/portalfiles/portal/133783/2004_Bounds_on_Information_Combining_for_Parity_Check_Equations.pdf)
- [SciSpace 记录](https://scispace.com/papers/bounds-on-information-combining-for-parity-check-equations-le4sp9h5j8)
- `paper_id`: `bounds-on-information-combining-for-parity-check-equations-le4sp9h5j8`
- **实际阅读范围：** BSC 串联合成的定义、Theorem 1–2 及 BSC/BEC 极值情形。
- **支持与限制：** 给出 parity-check 的互信息合成界和 BSC 的特殊情形；这些是互信息结论，不是本轮逐构型半 log-odds 的 sharp 稳定性常数，也不提供 Wilson 薄带独立性。

### S09. Kschischang–Frey–Loeliger：sum-product 的标准背景

**书目。** Frank R. Kschischang, Brendan J. Frey, Hans-Andrea Loeliger, “Factor Graphs and the Sum-Product Algorithm,” *IEEE Transactions on Information Theory* **47**(2), 498–519 (2001)。DOI：`10.1109/18.910572`。

- [课程保存的原始论文](https://web.stanford.edu/~montanar/TEACHING/Stat375/papers/sumprod.pdf)
- [SciSpace 记录](https://scispace.com/papers/factor-graphs-and-the-sum-product-algorithm-4ow9910cb0)
- `paper_id`: `factor-graphs-and-the-sum-product-algorithm-4ow9910cb0`
- **实际阅读范围：** 原始 PDF 的因子图和 sum-product 背景说明；本轮未据此完成全文逐定理审计。
- **支持与限制：** 提供经典算法和术语背景。不能把树上的精确性推广成有环 Wilson 相互作用系统的独立性或自动收敛。本轮所需的精确二元公式采用 S01 的 §II。

### S10. Burgio–Reinhardt：有限格距的 twist 诊断障碍

**书目。** Giuseppe Burgio, Hugo Reinhardt, “Topological order and the vacuum of Yang-Mills theories,” *Physical Review D* **91**, 025021 (2015)。DOI：`10.1103/PhysRevD.91.025021`。arXiv:`1412.1762`。

- [原始全文](https://arxiv.org/pdf/1412.1762)
- [SciSpace 记录](https://scispace.com/papers/topological-order-and-the-vacuum-of-yang-mills-theories-2yh1mlw6s9)
- `paper_id`: `topological-order-and-the-vacuum-of-yang-mills-theories-2yh1mlw6s9`
- **实际阅读范围：** 关于中心 flux、单极子/开放涡旋与有限格距扇区诊断的论述。
- **支持与限制：** 有助于识别“符号面元在有限格距自动构成精确拓扑标签”的漏洞。文中的四维数值与物理分析不能替代本轮要求的对格距一致的概率定理。

### S11. Morikawa–Suzuki：直接抽样 't Hooft 分区函数

**书目。** Okuto Morikawa, Hiroshi Suzuki, “Direct numerical simulation of the 't Hooft partition function and (de)confining phases,” *PoS LATTICE2025* **182** (2026)。DOI：`10.22323/1.518.0182`。arXiv:`2601.20159`。

- [原始全文](https://arxiv.org/pdf/2601.20159)
- [SciSpace 记录](https://scispace.com/papers/direct-numerical-simulation-of-the-t-hooft-partition-f7oz5mda1me1)
- `paper_id`: `direct-numerical-simulation-of-the-t-hooft-partition-f7oz5mda1me1`
- **实际阅读范围：** 动态扭曲变量的联合系综、HMC/扇区计数方法及热化问题的说明。
- **支持与限制：** 为未来真实联合测度数值检验提供可核对的方法参照；不提供统一混合时间或连续极限定理。文献进行了数值抽样，不表示本仓库本轮已完成相同抽样。停留时间、重热化及估计器的无偏性须针对实际实现审计。
- **元数据修正：** SciSpace 短作者字段遗漏 Morikawa；此处作者名单采用原始全文。

### S12. Assaraf–Chevreau：广义交换簇

**书目。** Roland Assaraf, Hilaire Chevreau, “Generalized exchange cluster algorithm to compute efficiently covariances and susceptibilities in Monte Carlo,” arXiv:`2502.06578` (2025)。本轮采用预印本，不补填未经核对的期刊或 DOI。

- [预印本全文](https://arxiv.org/pdf/2502.06578)
- [SciSpace 记录](https://scispace.com/papers/generalized-exchange-cluster-algorithm-to-compute-e9z6bdcx1oat)
- `paper_id`: `generalized-exchange-cluster-algorithm-to-compute-e9z6bdcx1oat`
- **实际阅读范围：** 正因子和交换簇的引入、后续二体相互作用构造及方差降低条件的说明。
- **支持与限制：** 提供广义交换估计器的参照。效率增益依赖可分裂成足够多的交换域；它不证明完整连续积分后的 SU(2) 作用满足所需条件，也不排除强耦合或规范坐标造成大交换簇。

## 5. 公开研究方法来源：不作为数学结论的证据

以下来源由主任务本轮实际打开阅读。它们满足研究方法覆盖，不提供本项目任何 Wilson 测度或质量间隙定理，也不构成外部模型复核。

| 来源 | 实际查看与本轮用途 | 不能据此声称 |
| --- | --- | --- |
| [OpenAI: First Proof submissions](https://openai.com/index/first-proof-submissions/) | 官方证明提交与后续评估说明；用于要求给出可检查的完整论证、保留失败反馈与修正记录。 | AI 生成的证明自动正确，或本项目已经得到该机构验证。 |
| [Anthropic: Formalizing Fermat's Last Theorem](https://www.anthropic.com/research/formalizing-fermats-last-theorem) | 官方形式化工作流说明，包括分解声明与证明、组织依赖和检查陈述/公理。 | 本仓库已经运行 Lean，或普通自然语言推导等同于内核验证。 |
| [Google DeepMind: Co-scientist](https://deepmind.google/blog/co-scientist-a-multi-agent-ai-partner-to-accelerate-research/) | 官方多 agent 生成、反思、排序与修订流程；用于组织反例搜索和相互审计。 | 假设排名或多 agent 一致意见可以替代数学证明。 |
| [Patrick Massot: leanblueprint](https://github.com/PatrickMassot/leanblueprint) | 社区仓库 README 中依赖标注、未就绪声明与 `checkdecls` 的用途。 | `checkdecls` 的声明存在性检查本身验证了声明类型、证明内容或所有项目假设。 |

这些网页和仓库不是本轮 SciSpace 论文检索结果，均无本轮 `paper_id`。

## 6. 本轮结论与文献归属的边界

1. **经典代数必须归属经典来源。** 二元偏差的乘法和 box-plus 公式采用 S01；S02 是 check-node Lipschitz 连续性的明确文献先例。不得把这些结构写成新发现。
2. **精确常数在本仓库证明。** 对
   \(F_r(u)=\operatorname{atanh}\prod_i\tanh u_i\) 的 \(\|\nabla F_r\|_1\leq1\)，以及参考替换误差
   \[
   \frac{2\eta_{\max}}{1+\sqrt{1-\eta_{\max}^2}}
   \]
   的应用，应附自包含推导。这里记录的是对已知结构的应用与精确估计，不声称已完成该不等式的全面新颖性检索。
3. **稳定性与物理收缩分开。** 与薄带数无关的参考误差并不控制 \(\mathbb E_{\mu_{\rm ev}}[s\prod_i d_i]\) 本身；实际占有率或有符号抵消仍需要非微扰输入。
4. **几何检测与统计检测分开。** S04 支持闭面条件和全局 holonomy 的区别，但具体积分几何保留了什么必须由本仓库证明；精确平坦场的检测式也不是实际有限 \(\beta\) 下的高概率恢复定理。
5. **来源核查不等于验证升级。** 本文件及上述方法阅读不把数值检验升级为解析证明，不把自然语言证明升级为 Lean 证明，不把同一模型的协作审阅升级为独立外部模型复核，也不增加 ETD 循环计数。


## 7. 发布前新增来源 S13：bounded-source weak Poincare

Christophe Andrieu, Anthony Lee, Sam Power, Andi Q. Wang, **Weak Poincaré Inequalities for Markov chains: theory and applications**. arXiv:2312.11689v1 (2023); *Annals of Applied Probability* 36(1) (2026), DOI `10.1214/25-AAP2185`。

- [arXiv 官方全文](https://arxiv.org/html/2312.11689v1)：root 与来源审计任务实际阅读 §2.1 Definition 3 的振幅/oscillation 形式和 §2.4 Theorem 19 的 sticky-set 下界及证明。
- [Warwick 接受稿](https://wrap.warwick.ac.uk/id/eprint/192029/3/WRAP-Weak-Poincar%C3%A9-inequalities-Markov-chains-theory-applications-25%20-%20Copy.pdf)：来源审计任务核对文稿页3 Def3、页5 Thm8、页8 Thm19。接受稿的 sticky-set 式号为(5)，arXiv v1 为(6)。Warwick 书目页码与官方期刊有一页差异，本文不依赖该字段。
- 本次通过官方全文检索取得，未新增 SciSpace paper_id，不补造标识。

标准形式是 Var(f) <= alpha(r) E(T,f) + r osc(f)^2。小概率 sticky set 仍对余项施加正的下界；给指标函数做单位方差归一化会扩大 oscillation。因此有界源估计不等于全 L2 谱隙。迭代框架另有 P*P 与 sieve 不增要求。

本包只使用直接陈述的 bounded-function 输入，并自行证明有符号单步及多步不等式。若输入仅覆盖指定传播源，称为 source-restricted weak coercivity，不能宣称完整标准 WPI。实际 Wilson 的系数和连续细化控制仍须另证。该发布前整合扩展已有 T05，不增加循环数。
