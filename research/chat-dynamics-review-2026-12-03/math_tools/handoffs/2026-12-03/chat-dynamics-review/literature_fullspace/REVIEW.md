# 全空间估计之后：文献接口与仍需支付的动力学输入

日期：2026-12-03。独立资料审阅；没有运行 Wilson 生产链，没有改动远端。

## 1. 这轮应当寻找什么

本报告接受主审正在核查的输入范围：固定裸耦合、指定平移不变态中的无限格估计，固定宽度交换奇词对整旧半空间的预测平方上端，以及有限早阶传播态的有限空间逼近。这里不替代对仓库各原始证明的独立核查。

最值得寻找的文献不是另一种把单个相关函数压小的方法，而是**每次扩块、条件积分或传播之后，仍能控制新产生的整个观测空间**的方法。关键区别是：固定词的半空间预测变小，与所有集体组合的预测算子收缩，是两个不同命题。无质量对照能够通过前者并不意外。

本轮检索使用网页与 SciSpace；筛选原始论文的模型、量词和主要定理。没有声称穷尽全部文献。搜索中出现的自称已经解决四维杨–米尔斯问题的稿件，未因摘要宣称而纳入可用定理。

## 2. 三项优先吸收的方法

### A. 把“很多词分别可以”升级为“一个闭合子空间可以”

**Kastoryano–Lucia，2018，*Divide and conquer method for proving gaps of frustration free Hamiltonians*.**

- 原文：https://arxiv.org/pdf/1705.09491 （本次读取 v2）；DOI：https://doi.org/10.1088/1742-5468/aaa793。
- 核对位置：Definition 2、Conditions (a)–(c)、Theorem 3、Lemma 14、Section 4。
- 定义区域基态投影角

  \[
  \delta(A,B)=\|(P_A-P_{A\cup B})(P_B-P_{A\cup B})\|.
  \]

  论文将合适的重叠区域投影角衰减与体积一致谱隙联系起来；递归中每层损失必须满足其可求和条件。Lemma 14 给出

  \[
  (1-2\delta(A,B))\langle f,(I-P_{A\cup B})f\rangle
  \le\langle f,(I-P_A)f\rangle+\langle f,(I-P_B)f\rangle.
  \]

  更具体地，Section 4.2 的单切口估计会每层额外损失 \(1/2\)。作者对 \(s_k\) 个重叠区互不相交的分割平均，将递归改善为

  \[
  \lambda_k\ge\frac{1-2\delta_k}{1+1/s_k}\lambda_{k-1}.
  \]

  这解释了为何必须同时组织投影角与重复覆盖成本，而不是只优化某个局部常数。

**项目接口（研究建议）：**用新得到的全空间 Gram 控制，将局域词族按真实范数白化，直接研究两个条件投影之间的交叉算子。固定词的预测界提供矩阵元素；真正要供给拼接的是算子范数及扩块后空间的闭合。

**限制：**原定理针对有限程、无挫折局域自伴 Hamiltonian。Wilson 物理 Hamiltonian 不能未经证明写成它所需的投影和。热浴条件投影可产生辅助无挫折算子，但其间隙不能直接冒充物理转移间隙，仍需同一源上的 Dirichlet 型比较或已有合法桥接定理。固定早阶、固定宽度的奇词界也不是原定理的全子空间量词。

### B. 把“块内部很强”与“块间足够弱”分开付款

**Caputo–Chen–Parisi，2026 年 11 月期刊版，*Factorizations of relative entropy using stochastic localization*.**

- 原文固定预印本：https://arxiv.org/pdf/2503.19419v1 （2025-03-25）；期刊：https://doi.org/10.1016/j.spa.2026.105049，*Stochastic Processes and their Applications* 201, 105049。
- 核对位置：Section 2.5、Theorems 2.8–2.9、Lemma 3.2、Section 4。
- 允许各分量内部是任意有限自旋测度，在分量间加入指定成对势。令

  \[
  R=2\max_i\sup_\psi\lambda_{\max}(\operatorname{Cov}_{\mu_i^\psi}),
  \]

  \(\Gamma\) 为该编码下的相互作用矩阵。若 \(\Gamma\succeq0\)、\(R\lambda_{\max}(\Gamma)<1\)，可得分量块的熵分解；若内部各有常数 \(C_i\)，整体常数可取

  \[
  C\le\frac{\max_i C_i}{1-R\lambda_{\max}(\Gamma)}.
  \]

**项目接口（研究建议）：**把物理厚度的时间块或空间盒内部的非微扰困难封装进条件测度，再研究经过积分后的跨块耦合矩阵，而不是要求每个裸链接处于弱耦合。这里真正可能利用“全空间”结果的地方，是控制跨块集体协方差的谱范数。

**限制：**\(R\) 对所有外场倾斜取上确界，绝非未扰动真空中的一次 Gram 估计。论文的有限自旋、成对相互作用也未直接覆盖连续群 Wilson 四边面及粗化后多环势。离散化群、截断表示或添加辅助变量都必须另证误差与常数；它们不能免费改变原测度。定理中的弱分量耦合条件是待证输入，不能由固定词预测衰减直接宣布成立。

### C. 用尺度流累计误差，允许某些尺度曲率不正

**Bauerschmidt–Bodineau，2021，*Log-Sobolev Inequality for the Continuum Sine-Gordon Model*.**

- 原文：https://api.repository.cam.ac.uk/server/api/core/bitstreams/66ae8cd9-a9c6-44d9-ab04-2c8260f58ffd/content
- DOI：https://doi.org/10.1002/cpa.21926。
- 核对位置：Theorem 1.2、Theorem 2.5、Proposition 3.1。
- 多尺度 Bakry–Émery 判据控制有效势 \(V_t\) 的 Hessian，允许逐尺度下界为负。其一个版本以 \(Q_t=e^{-tA/2}\)、\(Q_t\operatorname{Hess}V_tQ_t\succeq\dot\mu_t I\) 给出

  \[
  \gamma^{-1}=\int_0^\infty e^{-\lambda t-2\mu_t}\,dt,
  \qquad \mu_t=\int_0^t\dot\mu_s\,ds,
  \]

  积分有限时得到相应 LSI。其具体应用是带质量的二维 sine-Gordon。

**项目接口（研究建议）：**不要要求每次粗化都立即正收缩；记录每层对目标源响应的增益、损失及相互作用预算，争取累计成本可积。如此新工具会形成一条同尺度链，而非相互独立的漂亮不等式。

**限制：**原应用的参照自由场已有正质量；不是从无质量纯 Yang–Mills 自动生成质量的定理。群流形、规范零模、粗化后有效势的 Hessian 与物理桥接均需额外工作。

## 3. 五项辅助文献：可用部分与不能省略的输入

| 原始文献 | 已核查的可用结构 | 对本项目仍需支付的部分 |
|---|---|---|
| Caputo–Parisi, 2021, *Block factorization of the relative entropy via spatial mixing*, https://arxiv.org/pdf/2004.10574 ，DOI 10.1007/s00220-021-04237-1 | Definition 2.1 与 Theorem 2.3：从边界一致的强空间混合导出任意加权块熵分解；最低覆盖数控制总更新率 | SSM 控制任意边界改单点后的边缘密度比的 \(L^\infty\) 范数，远强于指定奇词的 \(L^2\) 界。原设定为最近邻成对势，文中明确指出一般有限程扩展并不自动 |
| Owhadi, 2017, *Multigrid with rough coefficients and Multiresolution operator decomposition from Hierarchical Information Games*, https://arxiv.org/pdf/1503.03467v5 ，DOI 10.1137/15M1013894 | Theorems 4.6、4.16、4.17：嵌套测量与能量极小恢复生成算子适配基；层间能量正交，每个尺度频带条件数可控；局域化尾另作估计 | 原论证依赖有界域和一致椭圆性，不能直接设 Wilson 缺陷算子全局逆有界。可从已知受限逆矩界的有限词族出发构造恢复矩阵，仍需证明晚态覆盖与统一系数成本 |
| Shenfeld, *Exact Renormalization Groups and Transportation of Measures*, Ann. Henri Poincaré 25 (2024), 1897–1910；本次读取更新的 https://arxiv.org/pdf/2205.01642v4 （2026-07-02） | RG/多尺度曲率条件构造 Lipschitz 输运，统一搬运多类泛函不等式。基本式 \(C_P(\nu)\le\operatorname{Lip}(T)^2 C_P(\mu)\) | 需要控制输运常数随去紫外、扩盒的行为；一个可构造但 Lipschitz 常数发散的映射不够。原参照是带质量标量高斯场 |
| Fröhlich–Simon–Spencer, 1976, *Infrared Bounds, Phase Transitions and Continuous Symmetry Breaking*, https://math.caltech.edu/SimonPapers/65.pdf ，DOI 10.1007/BF01608557 | 反射正定/高斯支配导出对无限体积低动量涨落的 \(k^{-2}\) 型上界，可与长程有序共存 | 解释为什么“全空间有界”或幂次预测尾尚不排除无质量。必须再取得尺度上可迭代的严格余量；不能从红外上界倒推谱隙 |
| Lüscher–Weisz, 2001, *Locality and exponential error reduction in numerical lattice gauge theory*, https://arxiv.org/pdf/hep-lat/0108014 ，DOI 10.1088/1126-6708/2001/09/010 | 原 Wilson 局域性给条件子格积分的分层组织，长环/相关函数的统计误差可显著减小 | 可帮助测晚态相对误差，但算法性能不是全量词动力学证明；冻结边界保留的慢信息、有限内部扫偏差和同源分母须单列 |

未列为已读全文的候选：D'Angelo，*Renormalization group bounds on Araki relative entropy*，arXiv:2609.07277。检索到 2026-09-07 摘要与近期更新说明，但本次 PDF/HTML 读取失败。因此只将它记为后续核查线索，不引用其具体定理作本轮推理输入。

## 4. 可立即进入工具库的代数接口

设 \(\mathcal E\) 是真实测度下对旧域的条件期望，\(f_1,\dots,f_N\) 为同一时间/归一约定下的中心化候选词。定义

\[
G_{ij}=\langle f_i,f_j\rangle,\qquad
K_{ij}=\langle\mathcal E f_i,\mathcal E f_j\rangle.
\]

若 \(G\succ0\)，所有线性组合的最坏旧信息占比恰为

\[
q_* = \sup_{c\ne0}\frac{c^*Kc}{c^*Gc}
=\|G^{-1/2}KG^{-1/2}\|.
\]

奇词单项估计只控制 \(K_{ii}\)。要形成不会漏掉集体慢模的估计，应证明 \(K\preceq qG\)，并保留所有交叉项。若采用无限词族，须先给有限子族一致界，再取闭包；逆矩/Gram 常数仅是这个步骤的条件数输入。

**精确反向检验。** 取独立标准高斯 \(X_i\)，旧域只记录 \(S=N^{-1/2}\sum_i X_i\)。则 \(G=I\)、\(K=J/N\)。每个单词的预测平方仅为 \(1/N\)，但整个子空间的最坏占比始终为 1，因为集体组合 \(S\) 被完全预测。`gram_angle_check.py` 用有理数验证矩阵投影及各项比例；它验证代数反例，不验证 Wilson 估计。

## 5. 从目前全空间成果接到动力学的最小研究包

1. **空间矩阵。** 固定一个物理布局和同一传播源，把新无限格 Gram 界接到 \(G\) 与 \(K\)，给出最坏组合 \(q_*\) 的证书。每项分别小不够。
2. **闭合。** 在扩块后显式列出新生成方向：原时间传播、条件积分、反射、跨块乘积。证明新空间仍受同一估计，或给出相对源范数的遗漏预算。
3. **尺度损失。** 记录每层 \(\varepsilon_j\)，争取 \(\sum_j\varepsilon_j<\infty\) 或等价稳定乘积。若只知 \(99(W/n)^4\)，当 \(W\) 与 \(n\) 同比增长时右侧是常数，并不会自动变成可求和误差。
4. **算子比较。** 如借热浴或投影产品产生辅助算子，单独证明它对物理桥方差/转移缺陷的比较，不能混用生成元。
5. **物理量词。** 将固定格时间 1、2 改为 \(n(a)a\to h>0\)，再要求无界晚阶中的同一共同余量。允许有限盒宽极大，但必须写清其依赖，尤其对 \(a,\beta,t\) 的依赖。

本轮文献最实用的新启发是：可以容许块内部强耦合，但必须证明**块间集体信息经过一次合法重组后仍然可控**。这比继续压低某个固定奇词的常数更接近所需动力学。

## 6. 与主审新增框架接口的对接

主审正在核查的新 ODD 输入形如

\[
A_g^*D^{-1}A_g\preceq C_gI,\qquad D=I-P,
\]

这里的逆按相应谱二次型解释，\(A_g\) 将空间系数映射为同一词的平移组合；不要求整个 \(D^{-1}\) 有界。此输入等价地给出 \(A_gA_g^*\preceq C_gD\)。如果同一个非零晚态 \(m_n\) 能由 \(A_gb_n\) 近似，取 \(0\le\varepsilon<1\)、\(K>0\)，且

\[
\|m_n-A_gb_n\|\le\varepsilon\|m_n\|,
\qquad \|b_n\|\le K\|m_n\|,
\]

那么 Cauchy–Schwarz 与上述二次型界给出

\[
\frac{\langle m_n,Dm_n\rangle}{\|m_n\|^2}
\ge\frac{(1-\varepsilon)^2}{C_gK^2}.
\]

这说明 Owhadi 式的嵌套恢复最值得移用的目标是**控制 \(K\)，并使新的层间正交不会破坏已有的 \(C_g\)**。只给出 \(\varepsilon\to0\) 而系数成本 \(K\to\infty\)，仍可完全兼容无质量慢模。扩字典后必须保留不同词族的交叉成本；不能把各个 \(C_g\) 当成自动可相加的独立预算。

另一个较弱的长期目标，是主审正在研究的倍增比较。若对某个归一正谱相关 \(C(T)\) 及所有 \(T=2^jT_0\) 有

\[
C(2T)\le K T^p C(T)^2,\qquad K>0,\ p\ge0,
\]

则令 \(a_j=-\log C(2^jT_0)\)，逐层除以 \(2^{j+1}\) 得

\[
\liminf_{j\to\infty}\frac{a_j}{2^jT_0}
\ge\frac{-\log C(T_0)-\log K-p\log(2T_0)}{T_0}.
\]

因此，即使每层的拼接损失不是固定小常数，\(\log\) 成本只要能在倍增权重下求和，并且初始余量超过总成本，仍有机会取得指数率。这里 \(T\) 须用固定单位无量纲化，\(K\) 的单位随之固定；全部倍增时距上的原 Wilson 比较仍待证明。绝对加性误差不能擅自写成此处的乘法成本。
