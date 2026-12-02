# 从 OpenAI 数学手稿到 Wilson 静止应力的正谱窗

## 原始版本与搜索覆盖

2026-10-06 首发提交的官方逐稿目录有 **722 篇、372 家族**。截至 2026-12-02，最新提交为 11 月 25 日 UTC 的 `3344da59991ed94f9ba711217b29c1d760badfa6`，目录有 **730 篇、375 家族**。按题名及出现次数比对，719 条继承，首发中的三稿已撤，现有目录增加 11 条。其中 10 月 26 日加入两条，11 月 24 日加入九条。11 月 23 日的 VP/VNP 单稿仍有独立归档，其结果由次日目录两稿涵盖。[首发逐稿表](https://github.com/openai/math/blob/adc7f1241b42e322a6451854ab7e4b4c146bf78a/CONTENTS.md) · [当前逐稿表](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/CONTENTS.md) · [更改与撤稿记录](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/history.md) · [VP/VNP 归档](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/VP-and-VNP-are-different-November-23-2026/README.md)

复用项目的两份逐篇表，从各提交的完整 `preprints` 子树核对 PDF 的 Git blob SHA-1。共取回 760 份不同 PDF，合计 463,865,134 字节，两版公用 692 份相同字节的原文。当前 730/730、首发 722/722 均成功转成非空 UTF-8 正文，空文本和失败数均为 0。每份转录另存 SHA-256。下表统计在 PDF 全文含参考文献中至少命中一次的稿数。一篇可占多列。词表按词界及连接符匹配，范围比语义检索窄。唯一命中所列 Wilson 短语的稿是二维 \(O(4)\) 格点转子。引用和词语重合只用于筛选。[共享的两版索引](../math_tools/frontier_2026) · [固定词表、校验及重跑程序](openai_math_wilson_scan.py)

| 版本 | Yang–Mills | Wilson + loop/action/plaquette/gauge/measure | 应力或能动张量 | Ward 恒等式 | 反射正性 | 转移矩阵或算子 | 质量或谱隙 | Bernstein 多项式 | 有限尺寸判据等 | doubling 或 dyadic |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 首发 722 | 14 | 1 | 7 | 8 | 14 | 30 | 78 | 3 | 12 | 287 |
| 当前 730 | 14 | 1 | 8 | 8 | 14 | 31 | 77 | 3 | 12 | 296 |

按逐篇标题、摘要及全文命中另取出 35 份候选，覆盖家族 093、215、218、229、261、262、265、268、269、270、271、282、290。逐式核读集中在 215 孤立极点稿的命题 2.1 和 §6.2，以及 268 周期 Haldane 稿的 §4。269 的 Fock 空间稿核对 §1.3 的相对正性比较，215 的 \(O(4)\)、\(O(n)\) 两稿核对 §1 的作用、维数和定理范围。对余项及其他文稿，报告只主张上述机器筛查和有针对性的核对。手稿与对应数学模型的形式化覆盖程度由官方逐项说明。[发布者的验证说明](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/README.md)

## 同一能窗的两个 Wilson 读数

固定原研究中的物理参数 \(h,b,n,t_0>0\)，其中 \(n\) 为整数时间差次数。在指定真空相内，令 \(C(t_0)>0\)，\(\nu\) 为这个读者在 \(t_0\) 的归一静止质量谱，\(c(t)=C(t_0+t)/C(t_0)\)。静止时空对角差可取 \(\beta=\rho_\Theta/9+4\sigma/3\) 的读者。纯空间对角差 \(T_{11}-T_{22}\) 直接给静止剪切权 \(4d\sigma\) 和相应 Ward 逆矩。混合迹和剪切的读者还可选用额外固定缓冲控制紫外。以下推导只用 \(X=e^{-hm}\) 在 \([0,1]\) 内的正谱。写 \(k=2^j,\ s=kh,\ d\nu_2=X^{2k}d\nu/c(2s)\)，则
\[
  R_j=\frac{c(2s)}{c(s)^2},\qquad
  \int \sqrt{d\nu\,d\nu_2}=\frac{1}{\sqrt{R_j}}.
\]
这里的积分是相对于两测度共同支配测度的 Hellinger 亲和度。[读者和正谱](uv_rest_anchor.md) · [剪切缓冲](rest_buffered_shear.md) · [原 Ward 逆矩和已有判据](ward_overlap_tail.md)

给定不交的有限能窗 \(B_i=[l_i,u_i]\subset(0,1]\)，相接端点如有原子则只分给一个窗。记 \(r_i=(u_i/l_i)^k\)。本次推导给出
\[
 \boxed{\quad
 \frac{1}{\sqrt{R_j}}\ \ge\
 \sum_i \frac{2\sqrt{r_i}}{1+r_i}
       \sqrt{\nu(B_i)\nu_2(B_i)} .\quad} \tag{1}
\]
在一个窗内按 \(\nu\) 条件化，令 \(y=X^k,\ L=l_i^k,\ U=u_i^k\)。由 \((U-y)(y-L)\ge0\)，得到 \(\mathbb E y^2\le(L+U)\mathbb E y-LU\)。再用平方 \(((L+U)\mathbb E y-2LU)^2\ge0\)，得 \((\mathbb E y)^2/\mathbb E y^2\ge4LU/(L+U)^2\)。将条件下界乘以 \(\sqrt{\nu(B_i)\nu_2(B_i)}\) 并求和即可。若一窗质量为零，该项为零。端点 \(L,U\) 分别取概率 \(U/(L+U),L/(L+U)\) 时带内常数精确取到。Cauchy–Schwarz 同时给出全分割下的反向界 \(1/\sqrt{R_j}\le\sum_i\sqrt{\nu(B_i)\nu_2(B_i)}\)。有限截断保留 (1) 的下界方向。

## 用正多项式核验带内份额

选有理 \(0<l<b_-/N\le b_+/N<u<1\)，定义
\[
 G(x)=\sum_{b=b_-}^{b_+}{N\choose b}x^b(1-x)^{N-b},\qquad
 \delta=\max\{\Pr_{\mathrm{Bin}(N,l)}(K\ge b_-),
               \Pr_{\mathrm{Bin}(N,u)}(K\le b_+)\}.
\]
在全区间上 \(0\le G\le1\)，在 \(B=[l,u]\) 外 \(G\le\delta\)。后一式由二项分布参数的随机单调性得到，两个端点的有限和均为有理数。对正概率 \(\mu\)，有 \(\mu(G)\le\delta+(1-\delta)\mu(B)\)。因此只须分别给出以下两行下端
\[
 \int G\,d\nu\ge\delta+(1-\delta)a,\quad
 \int X^{2k}G\,d\nu\ge[\delta+(1-\delta)d]c(2s). \tag{2}
\]
它们给出 \(\nu(B)\ge a,\ \nu_2(B)\ge d\)。若 \(G(x)=\sum_t g_t x^t\)，第一行各项乘以 \(C(t_0)\) 便是 \(\sum_t g_t C(t_0+th)\)，第二行按 \(2s\) 平移，右边亦按同一因子还原。每行的最高额外时距为 \((N+2k)h\)。在截断、有限盒上编译只用同一截面的时移。若逐矩留绝对误差，必须扣除 \(\sum_t |g_t|\varepsilon_t\)，实测时可用联合区间。有限热圆有双向热跃迁，需先按原构造对固定物理支架细化、扩盒、取空间投影和指定真空，再增加 \(j,N\)。这些符号也可直接在已证明选定极限的线性证书中传递。[原 Wilson 单迹模板](casimir_wilson_stencil.py) · [有限热圆的反号](ward_overlap_tail.md)

二项上尾选谱来自家族 215 二维 \(O(3)\) 孤立粒子稿 §6.2、引理 6.2。该稿在能量阈两侧控制误差，并保留高能 \(e^{-t_0E}\) 因子以便对无穷能级求迹。本处使用两个尾相减形成正窗，针对总质量一的两种源谱推导 (1)–(2)。原稿命题 2.1(i) 已输入连续正隙，(ii) 还输入方形配分函数倍增亏损的指数上界。其极点定理本身适用于二维 \(O(3)\) 自旋场。[§6.2 和计数递推的固定原文](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/An-Isolated-Particle-Pole-for-the-Two-Dimensional-O3-Spin-Field-October-4-2026/build/sections/06-counting.tex) · [命题 2.1 的固定原文](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/An-Isolated-Particle-Pole-for-the-Two-Dimensional-O3-Spin-Field-October-4-2026/build/sections/02-inputs.tex)

一次差的 \(p=5\)，一般 \(p=2n+3\)。置 \(w_j=(j+1)H_{j+1}\)。在每个充分大的 \(j\)，若 (2) 在一批窗上使 (1) 右端至少为 \(A\,2^{-pj/2}/\sqrt{w_j}\)，其中 \(A>0\) 固定，则 \(R_j\le A^{-2}2^{pj}w_j\)。一窗时只需 \(r\) 有界且 \(ad\ge c_0\,2^{-pj}/w_j\)。源阈值无需预先给定。为看清递推的独立输入，写 \(Y_j=2^{pj}c(2^jh)\)。源的 Ward 逆矩给 \(\sum_jY_j<\infty\)。由精确恒等式 \(Y_{j+1}=2^{p-pj}R_jY_j^2\)，设 \(Z_j=2^p A^{-2} w_{j+1}Y_j\) 得 \(Z_{j+1}\le Z_j^2\)，其中用到 \(w_jw_{j+2}\le w_{j+1}^2\)。因 \(\sum 1/w_{j+1}=\infty\)，至少一项 \(Z_J<1\)，继而 \(m_*\ge-\log Z_J/(2^J h)>0\)。指定相有 \(\Delta\ge m_*/2\) 时即可转给全谱。待证的动力学输入正是 (2) 在同一原模型、无界尺度上的份额下端。[Ward 临界递推](ward_overlap_tail.md) · [与全谱的比较](shear_gap_transfer.md)

## 有理检验与无隙反例

取 \(h=1,\ k=4,\ B=[5/8,7/8],\ N=256,\ b_-=176,\ b_+=208,\ a=1/5,\ d=9/10\)，令 \(X=1/4,3/4\) 的质量分别为 \(3/4,1/4\)。计算二项概率及单项式展开的两条行，所得泄漏介于 0.02169895 与 0.02169896。按 \(C(t_0)\) 归一，两行的严格裕量分别大于 0.02838272、0.00201189。式 (1) 认证 \(R_j\le4578338/540225<8.474873\)，其精确值为 \(547/147\)。这是有理谱的判据校准。[有理数复算](openai_math_wilson_a.py)

向该例混入总权 \(10^{-4}\) 的任意谱，所列两行依旧通过，因为每条被积的有符号预算都至少为 \(-1\)。特别地，取 \(X_i=1-2^{-i}\ (i\ge1)\)，质量正比于 \(2^{-(p+1)i}\)。有 \(m_i=-\log X_i\asymp2^{-i}\)，故 \(\int m^{-p}d\nu<\infty\) 而质量下端为零。这个有隙与无隙对照明确了单个尺度的结论。另取 \(m=m_0+\Gamma(p+1,1)\)，对所有 \(m_0\ge0\) 都有 \(R(s)=[(1+s)^2/(1+2s)]^{p+1}\)，尽管 \(m_0=0\) 和 \(m_0>0\) 的阈值不同。这一对说明未达充分预算的可能原因。两组对照用于二点正谱检验。[有理例的线性余量与整体移质检验](openai_math_wilson_a.py)

## 另外两种谱证书的依赖

- **家族 268 的双初值。** 周期 Haldane 稿命题 4.3 对同一配分函数要求空间偶次幂矩表示与物理 Gibbs 迹。定义 \(S(n,b)=Z_{2n}(b)/Z_n(b)^2,\ T(n,b)=Z_n(2b)/Z_n(b)^2\)。由正概率平方归一化，引理 4.1 给亏损变换 \(u\mapsto u^2/[2(1-u)^2]\)。同一配分函数的比值恒等式再耦合两方向。启动时 \(S(n_0,b_0)\)、\(T(2n_0,b_0)\) 必须同时接近一且满足命题的常数条件；论文单独用小链热迹与变分向量验出这两项。Wilson 应力的二点 \(c\) 有插入，直接换入这些配分函数比值没有已证的空间纯度恒等式。式 (1)–(2) 给的是独立可检验的源谱占据条件。[原稿 §4，固定 PDF](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-periodic-spin-one-Haldane-gap-September-24-2026/paper.pdf) · [项目已有的无插入多方向拼接](mixed_paired_spatial_gluing.md)
- **家族 269 的相对平方。** Laughlin 稿在全最低 Landau 能级 Fock 空间，用有限个旋转平均的正平方及相对能量误差构造 \(H_Q^2\ge K_Q+(\gamma_*-o(1))H_Q,\ K_Q\ge0\)。对于本项目的 \(X=e^{-hH}\)，可单独检验 \(A=1-X\)。给定 \(0<\gamma<1\)，若所有整数 \(D\) 上的 Hankel 矩阵 \(\big[(1-\gamma)c((a+b)h)-(2-\gamma)c((a+b+1)h)+c((a+b+2)h)\big]_{a,b=0}^D\succeq0\)，由 \([0,1]\) 上多项式一致逼近，\((1-X)(1-\gamma-X)\,d\nu\) 为正测度，从而 \(\nu((1-\gamma,1))=0\)。时间差消去 \(X=1\)，即得 \(m_*\ge-\log(1-\gamma)/h\)。这是同源全部阶数的条件，检验有限个正矩阵时可用 \([1/4,1/2]\) 上连续正密度再混少量上述无隙尾作反例（例如 \(\gamma=1/4\)，混入前每个有限矩阵严格正定）。原文的反对称 Fock 分解、成对投影和相对余项属于其具体作用。[原稿 §5，有限支持比较的转移](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/A-Fock-space-inequality-and-the-Laughlin-spectral-gap-September-24-2026/build/sections/05-transfer.tex) · [§6，余项与能隙](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/A-Fock-space-inequality-and-the-Laughlin-spectral-gap-September-24-2026/build/sections/06-gap.tex)

同属 215 家族的二维 \(O(4)\) 稿用平方格点上的 \(S^3\) **站点**自旋，作用为最近邻点积；另篇 \(O(n)\) 稿给有限 \(\beta\) 下对自由边界子图一致的衰减率 \(m(n,\beta)\)。四维 Wilson 的基本变量在链接，作用绕面相乘。两篇论文的尺度和探针若要进入 (2)，仍须有这个四维对象的估计。[二维 \(O(4)\) 原文 §1.1](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Exact-mass-asymptotics-for-the-two-dimensional-O4-lattice-model-October-5-2026/exact-mass-o4.pdf) · [二维 \(O(n)\) 原文定理 1.1](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Exponential-decay-in-two-dimensional-classical-On-models-September-23-2026/paper.pdf)
