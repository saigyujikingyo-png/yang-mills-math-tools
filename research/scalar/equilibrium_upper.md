# 周期 Wilson 平衡场的坏面尾、两壳方差上界与正时间差

取四维各向同性 Wilson 律，空间和时间都周期，四边至少为 4。紧连通 Lie 群 \(G\) 的维数记为 \(g\)，取固定忠实酉表示，以 \(s(U)=1-\operatorname{ReTr}\rho(U)/\dim\rho\) 表示缺额，\(Y_p=\beta s(U_p)\)。设 \(\Lambda\) 有 \(V\) 个顶点，记 \(b_\Lambda=1+\log(2+\beta)/V\)。本文的常数可依赖群与表示。固定中心空间 \(12\) 面，令 \(X=\Delta_h^kY_p\)，\(M_w=\mathbb E[X\mid\mathcal E_w]\)，\(V_w=\operatorname{Var}M_w\)。盒、外链接与[平衡壳下界](shell_equilibrium.md)相同。

对于包含 \(B_{R+2}\) 及其所需邻面的周期盒、\(3w+5\le R\)、\(kh\le w/4\)、整数 \(h\ge1\)，有如下体积一致的上界。令 \(\ell=\log(2+\beta)\)，取 \(R\le\beta^\gamma,\ 0<\gamma<1/(86+4k)\)。在足够大的 \(\beta\) 下，

\[
\begin{aligned}
0\le V_w-V_R
 &\le C_k h^{2k}\big[w^{-8-2k}+ b_\Lambda w^{-4-2k}\big]
                 + C_k(R+1)^{39}\ell^7/\sqrt\beta ,                 \tag{1}\\
V_R
 &\le C_k b_\Lambda^2(h/R)^{2k}
                 + C_k(R+1)^{58}\ell^{10}/\beta .                   \tag{2}
\end{aligned}
\]

第零阶取 \(h=1\)。若 \(V\gtrsim\ell\)，(1) 给出 \(C_kh^{2k}w^{-4-2k}\) 的两壳差上界。若 \(k\ge1\) 且 \(R\gtrsim w^{1+2/k}\)，相同的上界也适用于完整的 \(V_w\)。对于 \(N_{\min}=\min_iN_i\ge\beta^{1/20}\)，能量饱和还能控制 (2) 中第零阶的远壳常量项。式 (9) 在较慢增长的 \(w\) 上恢复**完整平衡场壳方差的 Maxwell 首项**，包括 \(k=0\) 的 \(w^{-8}\) 和 \(k=1\) 的 \(h^2w^{-10}\)。其条件也覆盖长度随 \(w\) 增长的非零时间 Fourier 窗。[离散 Maxwell 下界与投影](shell_differences.md) · [真实单位格点能量](equilibrium_energy.md)

## 周期格上一个面的完整尾

以 \(Z(\beta)=\int e^{-\beta\sum s_p}\prod_e dU_e\) 归一化，\(z(u)=\int_Ge^{-u s(q)}\,dq\)。忠实性、单位元附近的非退化二次型及紧性给 \(z(u)\le C u^{-g/2}\)（\(u\ge1\)）。在格图选角点为根、按固定顺序逐坐标走路的开格生成树。树边置为恒等后，所有其余 \(3V+1\) 条弦的 Haar 测度为积。把它们全部限制在半径 \(\beta^{-1/2}\) 的球内，每面 \(\beta s_p=O(1)\)，故

\[
 Z(\beta)\ge e^{-CV}\beta^{-g(3V+1)/2}.
\]

反向估计只留一组可顺次积分的面。令四个周期为 \(N_i\)，先看角点至 \((N_1-1,\ldots,N_4-1)\) 的开格子。开格的非树 \(i\) 边 \(x\) 一定有某个 \(j>i\) 满足 \(x_j>0\)，取其中最大者。选择 \(x-\hat j\) 处的 \(ij\) 面，其两条 \(j\) 边都是树边，两个 \(i\) 边分别是 \(x\) 及其父边 \(x-\hat j\)。由叶到根逐边积分，每面精确贡献 \(z(u)\)。这覆盖 \(3V+1-\sum_i V/N_i\) 个开格非树边。

每个 \(i\) 还留下 \(V/N_i\) 条穿越周期接缝的 \(i\) 向链接。其横截面取一棵只走横向开格边的生成树。对每一横向树边加入一张只跨 \(i\) 缝的面，它连接两个 \(i\) 缝变量，另两条横向链接都属开格。给定开格链接，先对这四组缝变量由叶至根积分，各额外产生 \(z(u)^{V/N_i-1}\)，每方向剩一个自由根。再积分开格非树边。所有选择的面互不相同，删去的面作用均非负。因此

\[
 Z(u)\le z(u)^{3V-3},\qquad
 \frac1V\log\frac{Z(\beta/2)}{Z(\beta)}
       \le C+\frac{2g}{V}\log\beta\qquad(\beta\ge2).                 \tag{3}
\]

在全偶周期盒的每个四胞元 \(c\) 放置反射对称函数 \(\exp[\beta\max_{f\subset c}s_f/8]\)。每张基本面恰邻接四个四胞元，撒满整个棋盘后的乘积至多 \(\exp(\beta\sum_f s_f/2)\)。单胞元棋盘不等式及 (3) 给任意面下述 (4)。允许奇周期时，对同一取向的面耦合逐轴应用 Schatten Hölder，得 \(\mathbb E e^{Y_p/2}\le[Z(\beta/2)/Z(\beta)]^{1/V}\)，故同样有 (4)；后文只需这一指数矩。[逐轴正转移证明](plaquette_spreading.md)

\[
 \mathbb E e^{Y_p/8}\le e^{Cb_\Lambda},\qquad
 \Pr(Y_p>t)\le \min(1,e^{Cb_\Lambda-t/8}),\qquad
 \|Y_p\|_{L^q}\le C_q b_\Lambda \quad(1\le q<\infty).             \tag{4}
\]

最后一式从 \(t\asymp b_\Lambda\) 起积分尾界。无须假定不同基本面独立。棋盘证明也适用于这个正有界胞元函数，在归一极大化论证中把两种标签改为 \(1\) 和该函数。[任意偶周期的反射论证](column_pair.md) · [Biskup–Kotecký 的棋盘估计](https://www.math.ucla.edu/~biskup/PDFs/private/2006-2007/Biskup-Kotecky-CMP06.pdf) · [Chatterjee 原始弱耦合自由能研究](https://arxiv.org/abs/1602.01222)

## 从完整场构造只读外部的边界条件

任给 \(M>0\)，在 \(B_{R+2}\) 内取 \(t=A_M\ell\)。由 (4) 及 \(O((R+1)^4)\) 面的并界，所有这些面均有 \(Y_f\le t\) 的事件 \(\mathcal D\) 满足 \(\Pr(\mathcal D^c)\le C_M\beta^{-M}\)。在角点逐坐标树中，给新轴边构造闭路只须把一个额外轴步移过后续的至多 \(C(R+1)\) 个坐标步。每个交换引入一个共轭基本面。双不变群距因此使整盒树规后的每条链接有

\[
 |\sqrt\beta\log U_e|\le L=C(R+1)\sqrt t\qquad\text{在 }\mathcal D.
\]

在此规范取所有内外原链接的缩放对数 \(\widehat A\)。每个参与条件盒的面上，四个指数的乘积满足
\[
 |(d\widehat A)_f|
    \le C\sqrt{Y_f}+ C L^2/\sqrt\beta.
\]
这里的误差只用了局部 BCH 二阶界与 \(L/\sqrt\beta=o(1)\)。对该规范的壳源 \(b\)，有源 Maxwell 极小曲率 \(F=(1-P_R)b\) 的平方范数至多为这个实际延拓的能量

\[
  \|F\|_2^2\le C\sum_{f\subset B_{R+2}}Y_f
                      + C(R+1)^8 t^2/\beta.                         \tag{5}
\]

好外界和选规必须只使用 \(\mathcal E_R\)。在所有使缩放外壳链接最大模长 \(\le L\) 的壳顶点规范中，选择使 Maxwell 极小能量最小的一个。紧群可行集在这个小主坐标球内闭，最小值存在且可取 Borel 最小化子。能量只依赖有限个外链接。若可行集非空且最小能量 \(\le C(R+1)^4t\)，称外壳良好，记作 \(\mathcal G\)。选择常数后 \(\mathcal D\subset\mathcal G\)，而 (5) 对 \(\mathcal D\) 上这个选定源仍成立。仅选任一小链接规范会丢失这一能量比较。将 \(\mathcal G\cap\mathcal D^c\) 单独估计，并用 Minkowski、(4) 及 \(R^4t^2/\beta=o(1)\)，得到

\[
 \left(\mathbb E[{\bf1}_{\mathcal G}\|F\|_2^{2q}]\right)^{1/q}
    \le C_q(R+1)^4 b_\Lambda,\quad q=1,2,\qquad
 \Pr(\mathcal G^c)\le C_M\beta^{-M}.                               \tag{6}
\]

此处 \(\mathcal D\) 仅用于证明某种延拓存在及估计平均能量。实际条件期望从未冻结内场。给定良好外壳后只在大盒严格内点用与两盒兼容的相对森林固定规范。[条件坐标与可测选规](shell_equilibrium.md)

## 调和源的平滑性与条件均值

\(F=(F^1,\ldots,F^g)\) 在大盒内部既闭合又余闭合。闭合来自它是完整一上链的旋度，余闭合来自对每条内边的 Maxwell 极小方程。离边界两格外，格点 Hodge Laplace 在每个有向面分量上是通常标量差分 Laplace。每个中心时间面分量由此满足

\[
 |\Delta_h^l F_p|\le C_l h^l R^{-2-l}\|F\|_2,\qquad
 0\le l\le k,\quad\text{所用各点在 }B_{R/4}.                       \tag{7}
\]

一种直接证明是取整格标量 Green 函数 \(G\)，将 \(\Delta_h^lG(x-\cdot)\) 乘以在探针周围恒为 1、距探针 \(O(R)\) 处消失的截断，再与调和方程分部求和。除目标点差分核外，误差支撑在 \(O(R^4)\) 个点的环带。截断的一、二阶差分为 \(O(R^{-1}),O(R^{-2})\)。由 \(|\nabla^jG(z)|\le C_j(1+|z|)^{-2-j}\) 与沿 \(h\) 的望远镜求和，环带上误差系数逐点至多 \(C_lh^lR^{-4-l}\)。Cauchy–Schwarz 即得 (7)。对固定小 \(R\) 可增加常数。故离散乘积律给

\[
 \big|\Delta_h^k |F_p|^2\big|\le C_k(h/R)^k R^{-4}\|F\|_2^2.
\]

该 Green 差分界也可由 Fourier 乘子 \(\sum_i|e^{i\xi_i}-1|^2\) 的逆在二进环带分部积分得到。[既有 Fourier 截断估计](shell_variance.md) · [Uchiyama 的整格 Green 函数研究](https://doi.org/10.1112/S0024611598000458)

在好壳上沿用归一化的有源高斯比较。取共同主坐标截断半径 \(H=C(R+1)^4(L+\ell)\le C_M(R+1)^5\ell\)。相对树片全律的总变差为 \(O(R^4H^3/\sqrt\beta)+O_M(\beta^{-M})\)，条件可预测方差的误差为 \(O_k(R^4H^7/\sqrt\beta)\)。为比较单个条件均值，截断后的面二次函数只需一个 \(O_k(H^2)\) 因子，再加逐面 Taylor 的 \(O_k(H^3/\sqrt\beta)\) 及任意逆幂尾。因此在良好给定外壳上一致有

\[
 M_R=c_{R,k}+\tfrac12\Delta_h^k |F_p|^2 + E,\quad
 c_{R,k}=\tfrac g2\Delta_h^k(P_R)_{p,p},\quad
 |E|\le C_{k,M}(R+1)^{29}\ell^5/\sqrt\beta+O_M(\beta^{-M}).
\]

\(c_{R,k}\) 完全确定。给坏壳使用 \(|M_R|\le C_k\beta\)，其对 \(\mathbb E(M_R-c_{R,k})^2\) 的贡献 \(\le C_k\beta^2\Pr(\mathcal G^c)\)。给好壳用 (6) 的二阶能量矩与 (7)，即得 (2)。[共同主坐标截断和归一化比较](shell_weak_growth.md) · [非平边界的误差与森林](shell_equilibrium.md)

## 两壳差与完整方差

写 \(Q=P_R-P_w\)、\(D_k=\sum_{j=0}^k(-1)^{k-j}\binom kj e_{jh}\otimes e_{jh}\)。有源高斯在指定大壳下的可预测方差恰为

\[
  \tfrac g2\|QD_kQ\|_{\rm HS}^2+\sum_{c=1}^g\|QD_kF^c\|_2^2.
\]

第一项至多 \(C_kh^{2k}w^{-8-2k}\)。第二项用 \(QD_k F^c=\Delta_h^k[F^c_{p_t}(Qe_t)]_{t=0}\)。已有 \(\|\Delta_h^j Qe_t\|\le C_jh^jw^{-2-j}\)，并且 \(w\le R\)。由乘积律及 (7)，

\[
  \sum_c\|QD_k F^c\|_2^2
       \le C_k h^{2k}w^{-4-2k}R^{-4}\|F\|_2^2 . 
\]

好外壳平均代入 (6) 的一次能量矩与 \(C_kR^4H^7/\sqrt\beta\) 方差比较误差。坏外壳上的条件方差至多 \(C_k\beta^2\)，因 (6) 仍只贡献任意逆幂。由塔式精确恒等 \(V_w-V_R=\mathbb E\operatorname{Var}(M_w\mid\mathcal E_R)\)，得到 (1)。比较第一项误差与 \(h^{2k}w^{-4-2k}\)，最差因子为 \(\beta^{-1/2+(43+2k)\gamma}\ell^7\)。(2) 的误差相除亦趋零。最后加回 \(V_R\)，当 \(k\ge1,\ R\gtrsim w^{1+2/k}\) 时，\(R^{-2k}\lesssim w^{-4-2k}\)，得首页的绝对壳上界。[高斯投影乘积律和衰减](shell_differences.md)

当 \(\beta\asymp\log(1/a)\) 时，以上可增长的 \(R\) 仍有 \(aR\to0\)。在固定物理厚度、普遍重整化场词或固定物理时间差上还需新的上界。只使用 (1)–(4) 时，不取时间差的基本面仍有近似常通量所产生的远壳均值。

## 从平均能量饱和恢复完整 Maxwell 首项

这一节把需要的额外输入显式写成
\[
 \delta_\Lambda=\left|\frac{\beta}{V}\mathbb E S-\frac{3g}{2}\right|,
 \qquad A_R=(R+1)^{-4}+\delta_\Lambda
                   +(R+1)^{29}\ell^5/\sqrt\beta + O_M(\beta^{-M}).
\]
因此下面的估计也可直接用于有其他误差率的能量测量或定理。平均能量精度的证明及其周期尺寸条件由[平衡能量研究](equilibrium_energy.md)给出。

取 \(x\in B_{R/2}\)，同时对起点 \(x\) 的六个面取向使用给定好外壳下的单面均值公式。在每个取向，\((P_\infty)_{p,p}=1/2\) 且 \(0\le (P_\infty-P_R)_{p,p}\le C(R+1)^{-4}\)，后式来自在 \(p\) 周围半径 \(R/4\) 内截断整格 Green 势。只需平移对称性即可得 \(\sum_{i<j}\mathbb E Y_{ij}(x)=\beta\mathbb E S/V\)，允许四个周期长各不相同。坏壳上面缺额非负，好壳上六个源平方也各自非负。相减给每一中央面
\[
 \mathbb E[{\bf1}_{\mathcal G}|F_{ij}(x)|^2]\le C A_R,\qquad
 Z_R=(R+1)^{-4}\|F\|^2_{B_{R/2}},\qquad
 \mathbb E[{\bf1}_{\mathcal G} Z_R]\le C A_R.
\]
好壳定义还给 \(Z_R\le Ct\le C_M\ell\)，故 \(\mathbb E[{\bf1}_{\mathcal G} Z_R^2]\le C_M\ell A_R\)。在 \(B_{R/2}\) 内使用调和估计 (7)，沿用非零源的一次、二次高斯分解，得到
\[
\begin{aligned}
 \left|V_w-V_R-\tfrac g2\|QD_kQ\|_{\rm HS}^2\right|
 &\le C_k h^{2k}w^{-4-2k} A_R+C_k(R+1)^{39}\ell^7/\sqrt\beta,\\
 V_R &\le C_k(h/R)^{2k}\ell A_R+C_k(R+1)^{58}\ell^{10}/\beta .
\end{aligned}                                                       \tag{8}
\]
这里减去纯二次项时，坏壳所占的该确定项亦为任意逆幂小量。第零阶现在也获得趋零的远壳界。

令 \(Q_\infty=P_\infty-P_w\)。把 \(Q_\infty e_t\) 分成 \(Qe_t\) 与 \((P_\infty-P_R)e_t\) 两个正交分量。含一个远分量的张量块，在取 \(k\) 阶时间差后的 Hilbert–Schmidt 范数至多 \(C_kh^kw^{-2-k}R^{-2}\)，含两个远分量的块更小。各块在张量空间中彼此正交，于是
\[
 0\le \|Q_\infty D_k Q_\infty\|_{\rm HS}^2-\|QD_kQ\|_{\rm HS}^2
       \le C_k h^{2k} w^{-4-2k} R^{-4}.
\]
若四个周期都满足 \(N_i\ge\beta^{1/20}\)，[周期能量定理](equilibrium_energy.md)给出 \(\delta_\Lambda\le C\beta^{-1/80}\sqrt{\ell}\)。对任意固定 \(K>0\) 取 \(w\le\ell^K,\ R=\lceil(1+w)^2\ell\rceil\)，便有
\[
 \boxed{\quad V_w(\Delta_h^kY_p)=
       \tfrac g2\|Q_\infty D_kQ_\infty\|_{\rm HS}^2+
               o_k(h^{2k}w^{-8-2k}) .\quad}                         \tag{9}
\]
尺度仍需能嵌入周期盒。也可取 \(w\asymp\beta^\alpha,\ R\asymp w^3,\ 0<\alpha<\min\{1/640,1/(300+12k)\}\)。这里 \(R^{-4-2k}\ell w^{8+2k}\to0\) 控制调和远壳项，\(\ell\delta_\Lambda R^{-2k}w^{8+2k}\to0\) 控制能量余额，\(R^{39}\ell^7w^{8+2k}/\sqrt\beta\to0\) 控制非线性比较。极限次序、允许的 \(w\) 与能量输入均有明确依赖。[整格系数的通量下界与离散差分](shell_differences.md)

## 非零时间频率的两个观测

先取全部位于中心盒内的 \(J\) 个连续时刻，\(2\le J\le w/4\)，令 \(z=\exp(2\pi i m/J)\)、\(1\le m<J\)、\(u=|1-z|^{-1}\)。以复测试 \(X_z=J^{-1}\sum_{t=0}^{J-1} z^tY_{p+t\hat4}\) 读出有限时间窗的非零 Fourier 分量，方差用模平方。权重之和为零，绝对值之和为 1。对于任何 Hilbert 空间值序列 \(f_t\)，离散分部求和给
\[
 \left\|J^{-1}\sum_t z^t f_t\right\|\le 2u\max_{t<J-1}\|f_{t+1}-f_t\|.
\]
因此 (1)、(2)、(8) 中取 \(k=1\)，并把 \(h\) 换成 \(u\)，同一上界成立且常数对 \(J,m\) 一致。纯 Maxwell 的匹配下界来自两种离散调和通量 \(F_0,F_1\)，分别在探针直线上取 \(1,t\)，范数至多 \(Cw^2,Cw^3\)。它们与 \(D_z=J^{-1}\sum_tz^t e_t\otimes e_t\) 的配对恰为 \(-1/(1-z)\)。相应 Maxwell 方差为 \(\asymp u^2 w^{-10}\)。在 (9) 的 \(k=1\) 时间窗及能量精度下，也得到 \(V_w(X_z)=(g/2)\|Q_\infty D_zQ_\infty\|_{\rm HS}^2+o(u^2 w^{-10})\)。上述投影代数按复共轭内积进行，等价于实部、虚部两个方差之和。

完整时间周期 \(N\) 的 Matsubara 结构因子是另一个量。取单切片实乘法观测 \(Y_p\)，
\[
 S_N(\omega)=\sum_{t=0}^{N-1} e^{i\omega t}
    \operatorname{Cov}(Y_p(t),Y_p(0)),\qquad \omega=2\pi m/N,\quad 0<m<N .
\]
正 Wilson 转移的有限温度谱和中，把两个本征值按 \(\lambda_b/\lambda_a=x<1\) 配对，给其等时方差权重乘
\[
 \frac{1-x^N}{1+x^N}\,\frac{1-x^2}{1-2x\cos\omega+x^2}.
\]
相等本征值对的常量项在非零频率精确消去。对 \(x\in[0,1]\) 极大化剩余 Poisson 核，\(\cos\omega>0\) 时上界为 \(1/|\sin\omega|\)，\(\cos\omega\le0\) 时为 1。由 (4) 遂得
\[
 0\le S_N(\omega)\le C b_\Lambda^2
 \begin{cases}
 |\sin\omega|^{-1},&\cos\omega>0,\\
 1,&\cos\omega\le0 .
 \end{cases}
\]
全周期时间差的结构因子再乘 \(|e^{i\omega h}-1|^{2k}\)。这个谱估计适用于整个时间圆，短窗的条件方差估计要求全部插入落在同一小盒内。二者都允许频率向零移动，各自给出的 \(\omega\) 因子应保留。[Wilson 转移的正性](https://doi.org/10.1007/BF01614090)

## 确定性核验

在 \(4^4\) 和 \(4\times6\times8\times10\) 周期格，程序逐面验证积分顺序、每面唯一及每步只引入一个新弦，给出 765 和 5,757 张面。另对二维 \(U(1)\) 周期 \(4\times4\) 格用角色级数独立交叉核对棋盘矩方向。取 \(\beta=4,16,64,256\)，\(\mathbb E e^{Y_p/8}\) 依次为 1.071828237、1.065399662、1.064564729、1.064368553，均低于二维相应的 \( [Z(7\beta/8)/Z(\beta)]^{1/V}\)。二维数字来自 Fourier 级数截断，仅用于复核方向，四维界由上文得到。程序亦直接求和复算短窗一次矩及完整周期的谱乘子。[核验代码](equilibrium_upper.py) · [公开 Wilson 格模拟实现](https://github.com/claudio-bonati/yang-mills)

~~~bash
OPENBLAS_NUM_THREADS=1 python3 -B scalar/equilibrium_upper.py
~~~
