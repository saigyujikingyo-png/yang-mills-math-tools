# 第二十二轮独立稿　偏自协方差的正矩、逐行余项和物理时间抽样

沿用 [PREDICT](../propagated-cut/PREDICT.md) 的平稳表。记
\(c_j=\int_{[0,1]}x^j\,d\mu(x)\)，\(c_0>0\)，\(\mu([0,1))>0\)，
\(B=\sup\operatorname{supp}\mu\)。由中间 \(1,\ldots,n-1\) 的同源列预测两端后，剩余方差为 \(V_n\)，交叉项为 \(\gamma_n\)，偏自相关为 \(\alpha_n=\gamma_n/V_n\)。下标 \(n=1\) 对应空预测。这里只用线性投影，原 Wilson 律无需高斯性。

**本稿给出的物理接口。** 第 3 节把两行预测量换成低能谱重的上端。第 4 节把真实 Wilson 的固定格步下端用于任意大的抽样步长。第 5 节允许额外放入一份有明确尺度的真实 Wilson 源，去掉目标零时距匹配要求。它让预测后的正时距逼近原正时距，仍须证明后者或相应预测行的动力学估计。本文没有得到杨–米尔斯质量隙。

## 1　用两条半轴直接展开

本节先假设
\[
 0<m=\int\frac{1-x}{1+x}d\mu\le M=\int\frac{1+x}{1-x}d\mu<\infty .
\]
令 \(A=(c_{|i-j|})_{i,j\in\mathbb Z}\)，\(K=A^{-1}\)。由 [PREDICT §2](../propagated-cut/PREDICT.md) 的分式交错论证，
\[
 K_{ij}=-a_{|i-j|}\quad(i\ne j),\qquad
 a_n=\int_{[0,1]}t^{n-1}d\sigma(t),\quad \sigma\ge0,\quad
 \sum_{n\ge1}a_n<\infty .
\]
记 \(b=\sup\operatorname{supp}\sigma\)，零测度取 0。对任意指标集 \(S\)，
\[
   (K_{SS})^{-1}=m\sum_{k\ge0}[(I-mK)_{SS}]^k .
\]
因 \(1/M\le K\le1/m\)，右边收敛。\(I-mK\) 逐项非负，压缩只删除经过外部的路径，故
\(0\le[(K_{SS})^{-1}]_{ij}\le A_{ij}\)，每行和至多 \(M\)。
这里是逐元比较。若继续删点，剩余指标之间的条件交叉项只会减小。特别地，每 \(r\) 格抽样的行满足 \(\gamma^{(r)}_n\ge\gamma_{rn}\)。

取 \(S=(-\infty,0]\cup[n,\infty)\)，两半轴分别由 \(0,-1,\ldots\) 与 \(n,n+1,\ldots\) 编号。分块逆公式给
\[
 K_{SS}=\begin{pmatrix}L&-H_n\\-H_n&L\end{pmatrix},\quad
 (H_n)_{ij}=a_{n+i+j}\ (i,j\ge0),\qquad
 (K_{SS})^{-1}=\begin{pmatrix}D_n&X_n\\X_n&D_n\end{pmatrix}.
\]
最后一表恰为扣掉中间列后的 Gram，故 \((D_n)_{00}=V_n\)，\((X_n)_{00}=\gamma_n\)。设 \(G=L^{-1}\)，
\(W_n=G^{1/2}H_nG^{1/2}\)。正矩给 \(H_n\ge0\)，
\(L-H_n\ge I/M\) 给 \(0\le W_n\le(1-m/M)I\)。相似变换后 Neumann 展开得
\[
 D_n=\sum_{j\ge0}(GH_n)^{2j}G,\qquad
 X_n=\sum_{j\ge0}(GH_n)^{2j+1}G=GH_nD_n .                    \tag{1}
\]
每个条目都是非负和。若只比较 \(\gamma_n\)，首项保留 \(i=j=0\)，上端在最后乘积中用 \(H_n(i,j)\le a_n\) 及两边行和，得到
\[
                   m^2a_n\le\gamma_n\le M^2a_n .            \tag{2}
\]
另外 \(\gamma_n\le c_n\) 来自压缩比较。

**完全单调性。** 以 \(n-1\) 为矩阶，\(\gamma_n,V_n\) 各为 \([0,1]\) 上的正矩。有限乘积用节点相乘，非负和用测度相加，\(n=1\) 的有限值控制总质量。\(V_n\) 的常数项为 \(G_{00}\)，余项支撑不超过 \(b^2\)。对 \(\alpha_n\) 不可直接取两个正矩的商。删除 0 后将两半轴改为 \(n,n+1,\ldots\) 与 \(-1,-2,\ldots\)，以 \(u_j=(a_{j+i})_{i\ge0}\) 记列。由 \(K_{SS}(K_{SS})^{-1}e_0=e_0\) 的非零点行，
\[
           \alpha_n=(D_{n+1}u_n+X_{n+1}u_1)_0 .              \tag{3}
\]
所以 \(\alpha_n\) 同样完全单调。这里三个序列的全部有限差分都取交错符号。若 \(M=\infty\)，把 \(x\) 改为 \(\lambda x\) 再令 \(\lambda\uparrow1\)。每个有限表因 \(\mu([0,1))>0\) 严格正定，投影连续，三序列的正矩性、压缩比较和有限回归非负性保留。涉及 \(K,m,M,a_n\) 的定量式只在本节的有界假设下使用。

## 2　直接跳过中间区的项和余项

令 \(f(t)=\sum_{i\ge0}G_{0i}t^i\)。此级数在 \([0,1]\) 一致收敛且 \(m\le f\le M\)。按 (1) 将只跨一次的项取出，
\[
 s_n=(GH_nG)_{00}=\int t^{n-1} f(t)^2d\sigma(t),\qquad
 0\le\gamma_n-s_n\le
 \min\!\left\{(1-m/M)^2,\ M^2\Big(\sum_{k\ge n}a_k\Big)^2\right\}\gamma_n . \tag{4}
\]
余项本身是支撑不超过 \(b^3\) 的正矩。为证相对上端，用 \(h=G^{1/2}e_0\)，
\(\gamma_n=\langle h,W_n(I-W_n^2)^{-1}h\rangle\)，
\(s_n=\langle h,W_n h\rangle\)。余项至多 \(\|W_n\|^2\gamma_n\)，再对 \(H_n\) 用行列和。由 (2) 还可把 \(\sum_{k\ge n} a_k\) 上控为 \(m^{-2}\sum_{k\ge n} c_k\)。\(b>0\) 时正矩向顶端集中，因而
\[
    \frac{\gamma_n}{a_n}\longrightarrow f(b)^2,\qquad
    \frac{\gamma_{n+1}}{\gamma_n}\uparrow b,\qquad
    \frac{\alpha_{n+1}}{\alpha_n}\uparrow b .
\]
最后两式用正矩的对数凸性、(2) 和 \(m\le V_n\le M\)。若 \(b=0\)，则 \(n\ge2\) 时 \(\gamma_n=\alpha_n=0\)。当 \(b=1\)，(4) 仍给相对误差趋零，支撑 \(b^3\) 自身没有提供更快的指数。

由此也有 [PREFIX](../propagated-cut/PREFIX.md) 的相邻行版本。对其中的非孤立总谱与任意 \(J(n)\to\infty\)，在**同一前缀**上作比，
\[
   \frac{\gamma^{[J(n)]}_{n+1}}{\gamma^{[J(n)]}_n}\to B .
\]
上端因每一行的正矩支撑不超过 \(B\)。下端把比值的下标换成固定 \(\ell<n\)，再用前缀有限表收敛，最后令 \(\ell\to\infty\)。\(B>0\) 时固定的极限分母为正。若先后两行更换源表，这个证明不适用。

## 3　两行预测量上控哪一段低能谱

本节把任意步长的正矩记作 \(d_i=\int x^i d\nu(x)\)，设 \(d_1>0\)，\(\rho_i=d_{i+1}/d_i\)。以下的预测均按同一份 \(d\) 做。用 \(1,\ldots,n-1\) 预测 0 的系数记作 \(p_j\)。它们逐项非负，由有限表逆的非对角号及回归公式即得。故
\[
 0\le d_n-\gamma_n=\sum_{j=1}^{n-1}p_jd_{n-j}
      \le d_0^{-1}\sum_{j=1}^{n-1}d_jd_{n-j}.                    \tag{5}
\]
右端用正规方程 \(d_j\ge d_0p_j\)。

置
\[
 \kappa_n=\frac{d_1-\sum_{j=1}^{n-1}p_jd_{j+1}}{V_n},
 \qquad V_n=d_0-\sum_{j=1}^{n-1}p_jd_j .
\]
该商等于用 \(1,\ldots,n\) 预测 0 时的首系数。确实，先扣掉 \(2,\ldots,n\) 后，1 的剩余方差是 \(V_n\)，它与 0 的交叉即上式分子。故 \(\kappa_n\ge0\)，而 \(d_{j+1}/d_j\ge d_1/d_0\) 给 \(\kappa_n\le \rho_0\)。

对 \(j<n\)，增加第 n 列以后，旧系数更新为 \(p_j-\alpha_np_{n-j}\)，新增系数为 \(\alpha_n\)。这由旧残差再减 \(\alpha_n\) 倍的另一端残差得到。把新系数与第 \(n+1\) 列配对，得
\[
 \boxed{\quad
 \gamma_{n+1}=(\rho_n-\kappa_n)\gamma_n+
       \sum_{j=1}^{n-1}p_jd_{n-j}(\rho_n-\rho_{n-j}) .\quad}       \tag{6}
\]
求和中每项非负，且 \(\kappa_{n+1}=\kappa_n-\alpha_n\alpha_{n+1}\)。特别地，在分母非零时，
\[
        \rho_n\le \gamma_{n+1}/\gamma_n+\kappa_n
                \le \gamma_{n+1}/\gamma_n+\rho_0 .                \tag{7}
\]
若 \(d_j=c_{rj}\) 且原表 \(M<\infty\)，令 \(b_r\) 为抽样表的逆谱顶。(2)、(7) 与正矩比值极限给
\[
                 0\le B^r-b_r\le c_r/c_0 .                       \tag{8}
\]
若抽样谱只有一点，\(b_r=0\)，右端取等。若支撑至少两点，则 \(\gamma_2=d_2-d_1^2/d_0>0\)，正矩表示保证往后全正。

**直接验收。** 若 \(0<q<s<1\) 且 \(\gamma_n>0\)，只需验
\(\gamma_{n+1}\le(q-\kappa_n)\gamma_n\)，也可把 \(\kappa_n\) 换成较大的 \(\rho_0\)。用 \(\omega(dx)=x\,d\nu(x)/d_1\) 去掉零时距，
\[
 \boxed{\quad
 \omega([s,1])\le
    \frac{q^n(n-1)^{n-1}}{n^n(s-q)s^{n-1}} .\quad}               \tag{9}
\]
因为 \(\rho_n\le q\)，所以 \(\int x^{n-1}(x-q)d\omega\le0\)。负部最大值为 \(q^n(n-1)^{n-1}/n^n\)，\(n=1\) 约定 \(0^0=1\)。若只验得
\((d_{n+1}-q d_n)/d_1\le\epsilon\)，只需在这个最大值上加 \(\epsilon_+\)。特别地，(5) 给不除 \(\gamma_n\) 的版本，
\[
 \epsilon=\frac{\gamma_{n+1}-q\gamma_n}{d_1}
            +\frac{\sum_{j=1}^n d_j d_{n+1-j}}{d_0d_1}.
\]
当 \(x=e^{-hE}\)，(9) 中的集合就是 \(E\le-h^{-1}\log s\)。这是归一**首个正时距**的谱重，并未宣称对裸零时距有同一下端。

**反向核查。** (7) 不能改成 \(\gamma_{n+1}/\gamma_n\le\rho_n\)。取
\(\nu=.99\delta_{1/2}+.01\delta_{3/4}\)，
\(\gamma_3/\gamma_2=89450/119599>91/180=d_3/d_2\)。
另一方面，单点 \(\delta_x\) 给 \(\gamma_2=0\)，省掉 (8) 的修正会直接漏掉整个孤立顶。

## 4　原 Wilson 裸符号，抽样步长任意增大

在 [ARRAY](../propagated-cut/ARRAY.md)、[UNIFORM](../propagated-cut/UNIFORM.md) 和 [ODD](../mirror-state/ODD.md) 的共同假设下，取整个无限格、平移不变 Gibbs 律、\(\beta\ge2\)，以及
\(v=\mathrm{sgn}(P_{xz}-P_{yz})\) 的任意有限空间模板，系数平方和为 1。模板可随抽样步长、耦合而变。\(N=0\) 给 \(c_0\ge\Lambda_0\)，ODD (3) 给 \(\sum_{j\ge0} c_j\le C\)，其中 \(C=C_2W^4\)。用 \(c_j\) 单调，得
\[
 \sum_{j\ge1}c_{rj}\le C/r,\qquad
 0\le B^r-b_r\le C/(r\Lambda_0),\qquad
 0\le\frac{c_{rn}-\gamma_n^{(r)}}{c_r}
         \le\frac{C}{r\Lambda_0}\quad(n\ge1).                     \tag{10}
\]
最后一式只在 \(c_r>0\) 使用，按 (5) 将卷积中一因子上控为 \(c_r\)。同样可在几乎处处空间纤维使用。对固定单点裸词，ODD (4) 给
\(c_{rj}\le (3/2) C [\lfloor rj/2\rfloor]^{-4}\) 于 \(r\ge2\)，所以 (10) 右端均可改为 \(O(r^{-4})\)。这项改进没有推广到任意大空间模板。

特别地，若 \(r a\to h>0\) 且存在同源、同相的正时距配对匹配
\(c_{rj}/c_r\to\int x^{j-1}d\omega_*(x)\) 对每个固定 \(j\ge1\) 成立，则相同匹配自动适用于 \(\gamma^{(r)}_j/c_r\)。\(\omega_*\) 必须另行识别，可能退化在 0。若沿任一 \(n(r)\to\infty\) 有同表比值
\(\limsup\gamma^{(r)}_{n(r)+1}/\gamma^{(r)}_{n(r)}\le q<1\)，则 \(\sup\operatorname{supp}\omega_*\le q\)。证明可用 (9) 先把阈值放宽为任意 \(q'>q\)，再对开区间 \((s,1]\) 用弱收敛。也可将正矩比下标先降到固定 \(\ell\)，取极限后令 \(\ell\) 增大。此方向不要求格距与晚行的联合收敛速度。

**逆方向需要次序。** 例取 \(d_j\) 来自 \(2^r\delta_0+\delta_{1/4}+(3/4)^r\delta_{3/4}\)。固定正时距的极限支撑顶为 \(1/4\)，而 \(n=r\) 时 \(\rho_n\to3/4,\ \rho_0\to0\)，故 (7) 和上端给 \(\gamma_{r+1}/\gamma_r\to3/4\)。这是三角表的反例，未把它认作 Wilson 谱。若要等价检验，应固定行先取匹配极限，再增大行号。

## 5　只用一次格步损失，给任意目标另加一个 Wilson 标签

本节只要求真实时间真空中的 \(0\le P\le I\) 及一份单位向量 v 满足
\(\langle v,(I-P)v\rangle\ge D>0\)。可取上节单点 v，由 \(I-P\ge(I-P^2)/2\) 取 \(D=\Lambda_0/2\)。[PERIOD](../propagated-cut/PERIOD.md) 的时间真空柱版本在其空间周期条件下用 \(N=0\)、单点给同类常数。若是普通热圆，则该稿的两截面结论不能直接提供这里要求的单真空矩。

设 \(r\) 为一个物理步含有的格数。任选整数 \(k\ge1\) 满足 \(4k/r\le D\)，取真正的格转移多项式
\[
 z_r=2^{k/2}\left(\frac r{4k}\right)^k (I-P)^k v,\qquad
 Z_j=\langle z_r,P^{rj}z_r\rangle .
\]
由 Jensen 与逐点最大值，
\[
 Z_0\ge2^k,\qquad
 0\le Z_j\le 2^{-k}j^{-2k}\quad(j\ge1).                           \tag{11}
\]
具体地，零时距用 \(\int(1-x)^{2k}d\mu_v\ge D^{2k}\)，正时距用
\(\max_{0\le x\le1}x^{rj}(1-x)^{2k}\le(2k/(rj))^{2k}\)。\(D\) 未数值化时 \(k=\lfloor\sqrt r\rfloor\) 最终满足条件且 \(ka\to0\)。已知 \(D\) 时也可取 \(k=\lfloor rD/4\rfloor\) 取得对 r 的指数估计。实现 \(Z_j\) 只需原 v 的 \(rj,\ldots,rj+2k\) 格配对及二项式系数。交错相减放大观测误差，式 (11) 在精确期望下成立。

令目标正矩为 \(C_j\)，可随格距变化。将目标与 \(z_r\) 做**正交直和并共用预测系数**，即 \(d_j=C_j+Z_j\)。这允许目标和标签在同一 Wilson 真空中取配对，不把两个词在同一分量内相加。若 \(C_1\le L\)，代入 (5) 得
\[
 \left|\gamma_n(d)-C_n\right|
 \le 2^{-k}\big[1+(n-1)(L+1)^2\big].                              \tag{12}
\]
若 \(\sum_{j\ge1}C_j\le L\)，则由 \(\sum_{j\ge1}Z_j\le2^{1-k}\) 可将方括号换成 \(1+(L+2)^2\)，对全部 n 同时成立。只求定性逼近时还可用 \(z_r=\sqrt r(I-P)v\)，此时 \(Z_0\ge rD^2,\ Z_j\le 4/(rj^2)\)，不需要逐渐提高差分次数。

若在同一指定真空上，每个固定 \(C_j,\ j\ge1\) 已匹配到一份物理正矩 \(C_j^*\)，(12) 给 \(\lim_r\gamma_n(d)=C_n^*\)。无须 \(C_0\) 有极限。若 \(C_j^*\) 来自正权稠密源的总谱、首个正时距有限非零且已去真空，则
\[
   \lim_{n\to\infty}\lim_r \frac{\gamma_{n+1}(d)}{\gamma_n(d)}
       = e^{-h\Delta}.
\]
不需再排除孤立顶。若只匹配某一个词，就只能得到它可见的谱顶。加标签的作用是使零时距占优，预测扣除因而变小。这项构造没有增加目标的低能响应，没有消除稠密源匹配和无界行衰减这两个问题，也没有把热圆校正并入 (12)。

## 6　来源、边界和复算

* [Inoue 2000，定理 7.1–7.3](https://home.hiroshima-u.ac.jp/inoue100/apacf.pdf#page=39)在反射正的平稳过程上给出 MA 系数和从第二项开始的 AR 系数的矩表示。[Inoue 2008，定理 2.1 及式 (2.5)–(2.8)](https://home.hiroshima-u.ac.jp/inoue100/rep-pacf.pdf#page=5)在其求和条件下给出两端残差交叉和方差的奇、偶级数。[Bingham、Inoue 与 Kasahara，定理 2.1，arXiv:1109.4513v1](https://arxiv.org/pdf/1109.4513v1#page=3)直接展开归一的偏自相关，正文定理从第二项开始。这里 \(M<\infty\) 时，协方差绝对可和、谱密度有正下端。把上述矩表示与正项级数相接，已经能够解释第二项起的完全单调机制。本文的 (1)–(3) 改用双向精度矩阵，直接包括第一项。文献中 AR 系数的记号与本文双向 \(a_n\) 不同。
* [Takemura，定理 2.1，arXiv:1511.07091v2](https://arxiv.org/pdf/1511.07091v2#page=2)在因果可逆、可和 AR 和 MA 表示下比较偏自相关和无限 AR 的根上极限。单点 \(\delta_x\) 即可查明这和原协方差的谱顶不同。[Fallat 等，命题 3.4 与 §4，arXiv:1510.01290v2](https://arxiv.org/pdf/1510.01290v2#page=6)讨论多元全正性的条件化、边缘化及高斯精度符号。本文的压缩比较直接由非负路径得到，没有给非高斯 Wilson 联合律加全正性假设。
* 公开代码核查了 [TauCeti 的 Stieltjes 倒数命题](https://github.com/TauCetiProject/TauCeti/blob/7b3ce440d4b5527d402e3419c7119c83820ceca3/TauCeti/Analysis/CompletelyMonotone/Stieltjes/Reciprocal.lean#L99-L130)和 [statsmodels 的 Levinson 递推](https://github.com/statsmodels/statsmodels/blob/64d1362e2ddc1519d11aad0eb9f17fb6fd00d677/statsmodels/tsa/stattools/_stattools.py#L2549-L2572)。前者对正实轴取倒数，接到零点要连续性，尚须自己从 \(s=2-2\cos p\) 转成 Fourier 系数。后者的偏自相关乘更新前的误差方差才能还原本稿的 \(\gamma_n\)，第一行另用 \(d_0\)。下面的程序以有理消元交叉核算。
* 另核读 [OpenAI 二维 O(3) 预印稿的谱投影步骤](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-canonical-massive-continuum-limit-of-the-two-dimensional-O3-model-October-4-2026/build/sections/trace.tex#L415-L459)。它在对所有有界局部词已有物理尺度衰减后，才用正谱及稠密性排除高转移值。本文仅迁移该最后一步的量词检查，未验证或借用其二维动力学证明。[Anthropic 积分 Cauchy 代码](https://github.com/anthropics/formal-math/blob/6bb031d7ecd6f25331359cd20e5d4333f389da9b/lattices/proof/QL/Analysis/Measure/Inequalities.lean#L39-L54)对应本稿正矩比的单调性，两个幂必须在同一份谱下。上述 Lean 文件只读源，未在此编译。[DeepMind AlphaProof Nexus 固定版本](https://github.com/google-deepmind/alphaproof-nexus-results/tree/0647711a71183c1ea492ad60860776617ce1ea88)定向检索未取得可补无界行估计的条目。
* 2026 年 12 月 3 日复读项目 GitHub、INSPIRE、arXiv 数学物理与格点缓存，输出 SHA-256 为 `2ae20b349b1bd4c8c0f7f8e4a836d9c0d113ab916c050684265a2a155b05ebbd`，与[上一轮](seed21-sources.md)相同。式 (2)、(4)、(6)–(12) 是本稿在上游基础上的独立推导，没有据此认定文献首创。

从项目根运行[独立复算](seed22-sources.py)，只用 Python 标准库，不写文件。

    python3 -B math_tools/handoffs/2026-12-03/corner-team/seed22-sources.py

核验 180 条 Toeplitz 行、3510 个有限差分符号、48 条两点谱逆系数比较和 18 条辅助标签行。两点谱取 \(a\delta_0+b'\delta_x\)，指定 \(0<t<x\) 并令 \(b'/a=(x-t)(1-xt)/(t(1-x^2))\)。直接展开倒数得 \(a_n=b'(1-x^2)t^{n+1}/(a^2x(1-t^2))\)，此时 \(H_n\) 秩一，(4) 的相对余项为 \(\eta t^{2(n-1)}\)，用头两行求 \(\eta\) 后检验其余行。程序不评估真实 Wilson 积分，也不形式化无限维极限。
