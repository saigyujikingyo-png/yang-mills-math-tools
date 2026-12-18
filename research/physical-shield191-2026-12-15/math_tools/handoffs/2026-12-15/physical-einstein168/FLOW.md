# 原边上的有限 Wilson 流与切映射

沿用 [TA1、TA6、TA8](../physical-tail167/README.md) 和 [RD3–17](../physical-rings166/DISTANCE.md) 的右架、距离、空间差分和读数。本页的流时间 \(\tau\) 只用于在同一原场上制作局部读数。为确保给外壁时的严格读取范围，选择空间上有固定缓冲带的流，内盒速度等于完整 Wilson 梯度流，外圈速度平滑降到零。没有把有限流后的场当成服从 \(\rho\) 的样本，也没有假定该流保持概率。

## 1　平方泛函

固定格点 \(z\) 和 \(16\le l\ll L\)。令 \(q_e=\zeta_e^2\)，取边中点距 \(z\) 至多 \(5l\) 时 \(\zeta=1\)，超过 \(8l\) 为零，中间光滑下降到零，格差 \(\le C/l\)。可用四轴偶函数乘积。令
\[
 \dot U_e U_e^{-1}=-q_e F_e(U),\quad F=\nabla S,\quad
 B=\nabla^2 S,\quad G=d_0,\quad C_U=B+GG^*,\qquad
 I(\tau)=E_{12l}(z;U_\tau),\quad Q(\tau)=|\sqrt q F(U_\tau)|^2 .
 \tag{EX12}
\]
\(G\) 是顶点到边的点规速度，\(E_R\) 只收基点在 \(Q_R\) 的面价，未乘 \(\beta\)。内、外边均保留在切空间。光滑向量场在有限紧流形有完整流，它逐点规等变。全部变化的面都在 \(I\) 内，精确有
\[
       I'=-Q,\qquad Q'=-2\langle qF,B qF\rangle,\qquad G^* F=0 .
 \tag{EX13}
\]
最后一式对完整 \(F\) 成立。

有绝对小数 \(\alpha>0\)。当 \(I(0)\le\alpha\)，对支撑于 \(Q_{9l}\) 的任意边表 \(h\)，沿整条流有
\[
 \langle h,C_U h\rangle\ge \tfrac12 |D h|^2,\qquad
 |G^*h|^2\le 4|D h|^2 . \tag{EX14}
\]
空间差 \(D_i=T_i-1\) 作用在每个出边方向。第二式用 \(D_i\) 正规。第一式中 \(C_U=A_U+\mathcal R\)，由 TA8 前后的逐面比较，\(|\langle h,\mathcal R h\rangle|\le C\sum_e m_e |h_e|^2\)，\(m_e\) 是距边固定几步内的最大面弦。所需带宽也可直接看，平坦场上 \(B\) 为 curl 的平方，\(GG^*\) 补散度平方。每行只用共面或共点的一层边，将其固定邻域树规平坦化后，所有剩余小环由固定张数的面控制。因此 Hölder 及 [PF54](../physical-force163/README.md) 在零延拓的模长上给误差 \(\le C\sqrt{I(\tau)} |D h|^2\)。用 EX13、缩小 \(\alpha\) 即得。

每顶点取 \(q_x=\min_{e\ni x}q_e\)，则 \(|q_e-q_x|\le C\sqrt{q_e}/l\)。从 \(G^* F=0\) 得 \(|G^*(qF)|^2\le C l^{-2} Q\)。把 EX14 用在 \(qF\) 得 \(Q'\le A Q/l^2\)，其中 \(A>0\) 是绝对常数。于是
\[
 \boxed{\quad
  \sigma(\tau)={l^2\over A}(1-e^{-A\tau/l^2}),\qquad
  (I+\sigma Q)'\le0,\qquad
  Q(\tau)\le I(0)/\sigma(\tau)\quad(\tau>0).
 \quad} \tag{EX15}
\]
只用了 \(\sigma'+A\sigma/l^2=1\)。两项都是平方和，因 \(k_p=|1-P_p|^2/2\)。若仅要求所有 \(I(0)\) 上的单调性，可将 \(A/l^2\) 换成 \(48\)，由 \(\|B\|_{\rm op}\le24\) 即得，但此时 \(\sigma\) 的量级只到常数。这说明需分清小作用和任意外壁两种常数。

**模板复核。** 只用 \(Q'\le A Q/l^2\) 时，非负系数从零起步、满足 \(\sigma'+A\sigma/l^2\le1\)，其逐时最大值就是 EX15，乘积分因子即可。令 \(u=A\tau/l^2\)，试 \(\sigma=l^2(1-e^{-au})/(Ab)\)。比较条件恰为 \(1+(a-1)e^{-au}\le b\)，即 \(b\ge\max(1,a)\)。令 \(a,b\) 各取 \(1/4,2/4,\ldots,12/4\)，144 对中恰有 72 对通过。其余只被这条比较拒绝，没有据此否决它们沿真实 Wilson 流的其他证明。

## 2　保留真实切映射

记 \(J(\tau)v\) 为 EX12 流对原场方向 \(v\) 的微分。沿流的联络导数满足
\[
 \nabla_\tau (Jv)=-q B(Jv),\qquad
 \nabla_\tau h=-q B h-G q_x G^* h,\qquad h(0)=v . \tag{EX16}
\]
第二式只是估计用的线性方程。点规等变给 \(J(\tau)G(0)=G(\tau)\)，故
\(J(\tau)v-h(\tau)=G(\tau)\int_0^\tau q_x G(s)^*h(s)\,ds\)，由对第一式作常数变易即可。对任何点规不变标量 \(Y\)，精确有
\[
                  d(Y\circ U_\tau)[v]=dY(U_\tau)[h(\tau)] .
\]
这里的 \(U_\tau\) 表示初值到终值的流映射。只删去了终端标量配对中的垂直方向。任意切向量本身未宣称收缩。

当 \(I(0)\le\alpha\)，共面异边块有界且对称，故
\[
 \left|\langle h,qBh\rangle-\langle\zeta h,B\zeta h\rangle\right|
       \le C l^{-2}|h|^2,\qquad
 |G^*(\zeta h)-\sqrt{q_x}\,G^*h|\le C l^{-1}|h| .
\]
第一式是按每个无序对取 \((\zeta_e-\zeta_g)^2\)。第二式由每个星内的格差和八边数得。由 EX14，
\[
 \langle h,qBh\rangle+|\sqrt{q_x}G^*h|^2
 \ge \tfrac12 |D(\zeta h)|^2-C l^{-1}|G^*(\zeta h)|\,|h|-C l^{-2}|h|^2
 \ge \tfrac14 |D(\zeta h)|^2-C' l^{-2}|h|^2 .
\]
因此 \(|h(\tau)|\le e^{C'\tau/l^2}|v|\)。对 \(\lambda_p\in[0,1]\) 取基点在 \(2l\) 内为一、\(3l\) 外为零、格差 \(\le C/l\) 的面权，定义
\[
 \mathcal E_{z,l,\tau}(U)=\sum_p\lambda_p k_p(U_\tau).
\]
在终端，逐条边从所有相邻面权中减去最小值，留下一个 \(\le1\) 倍的 \(F_e\) 和 \(C/l\) 倍的面弦和，比较 [SU10](../physical-screen165/README.md)。所需边都在 \(q_e=1\) 区。EX15–16 给
\[
 \boxed{\quad
 |d_U\mathcal E_{z,l,\tau}|
  \le C e^{C'\tau/l^2}\sqrt{I(0)}
             \big(\sigma(\tau)^{-1/2}+l^{-1}\big).
 \quad} \tag{EX17}
\]
尤其 \(\tau=\theta l^2\)，\(\theta>0\) 固定时，右端为 \(C_\theta\sqrt{I(0)}/l\)。名义平滑半径为 \(\sqrt{8\tau}\)，实际严格读取范围由 EX12 的缓冲带确定。EX17 不要求把流的高频 Lie 导数当作无穷体积标量热核。

## 3　高价不会被流抹去的范围

沿 RD10–17 先定绝对小 \(\alpha\)，再定 \(a>0\) 极小，使任一 \(E_{32l}(z)>\alpha/2\) 均有距 \(z\) 至多 \(32l\) 的半径 \(l/2\) 子盒达到 \(a\)，只需固定数目的盒覆盖。再定好读数阈值和 \(0<\eta<a\)、\(c_d>0\)。若
\[
 E_l(z)\ge a,\quad E_{32l}(z)\le\alpha/2,\quad
                       \tau_{z,l}^{\rm RD}<s_l ,
\]
则 RD13 给到 \(\{E_{2l}\le\eta\}\) 的配置距离至少 \(c_d l\)。EX12–13 给
\[
 {\rm dist}(U,U_\tau)^2\le \tau\!\int_0^\tau |qF|^2 ds
                        \le\tau I(0).
\]
取 \(0<\theta<c_d^2/(4\alpha)\)，\(\tau=\theta l^2\)，则
\[
                 \mathcal E_{z,l,\theta l^2}(U)>\eta .
 \tag{EX18}
\]
这条是单向见证。特别，初场为纯高频的大价块时，如果没有 RD 读数条件，不能据此断言演化后它仍大。对最小尺度 \(l=16\)，RD13 的最后一句只用 \(E_l\ge a\)，而 \(I(0)\le 12(24l+1)^4\) 为绝对常数，进一步缩小 \(\theta\) 即可去掉所有条件。此尺度的流切映射也有 \(e^{24\tau}\) 粗界。

取光滑函数 \(\phi\) 在 \((-\infty,\eta/2]\) 为零，在 \([\eta,\infty)\) 为一，\(\psi\) 在 \((-\infty,\alpha/2]\) 为一，在 \([\alpha,\infty)\) 为零。取值均在 \([0,1]\)。令
\[
 U_{z,l}^{\rm test}=\phi(\mathcal E_{z,l,\theta l^2})
                         \psi(E_{32l}(z)),\qquad
 l=16,32,\ldots,q/8 ,
 \tag{EX19}
\]
最小尺度去掉 \(\psi\)。由 EX17 及 \(|dE_{32l}|\le C\sqrt{E_{32l}}\)，所有场上导数至多常数。非零必有初场 \(E_{12l}>\eta/2\)，因为 \(I\) 单降。以下两个规则仅对所需 RD 读数均好时使用。

* 若 \(E_l\ge a\)，按覆盖递降直到 \(E_{32l'}\le\alpha/2\) 或 \(l'=16\)，由 EX18 得到距原中心至多 \(64l\) 的满分项。
* 若 \(U_{z,l}^{\rm test}>0\)，且 \(M l\le q/8\)，取足够大固定二次幂 \(M\)。若 \(E_{Ml}(z)\le\alpha/2\)，RD10 用于 \(Ml/32\) 使 \(E_{12l}\le C(\alpha+\epsilon^2)/M^2<\eta/2\)，矛盾。故有距 \(z\) 至多 \(C_1l\) 的满分项。若 \(\psi\) 处于过渡带，无须 \(Ml\le q/8\)，直接向小尺度递降即可。这些规则只涉及原场读数。

把 [RD25–28](../physical-rings166/DISTANCE.md) 的距离分数换成
\[
   b_z^{\rm cap}\, u_l(U_{z,l}^{\rm test})-\pi_x(z)
\]
的正部，仍取最大值。沿用 [IR65](../physical-inner167/README.md) 的 \(R_0,\pi_x,b_z^{\rm cap}\) 及 \(K,H\)。\(u_l\) 线性连接 \((0,0),(1/2,1-\theta_l),(1,1)\)，\(\theta_l=2C_1 l/R_0\)。所有场上的空间差为 \(O(1/R_0)\)，配置导数为 \(O(1)\)。在 IR65 的例外外部，帽恒为一。对一个正的最大项，若 \(Ml\le q/8\) 或 \(\psi\) 在过渡带，与上述满分项比较得 \(1-u_l\le\theta_l/2\)，故只取末段导数，至多 \(C l/R_0=O(1/q)\)。余下情形 \(l>q/(8M)\) 且帽和 \(\psi\) 无导数，直接用 EX17 得 \(O(1/q)\)。有限最大值按弱导数理解，并列处无需付网点数。

这个新乘子有 IR65 全部四项性质，内半径可取 \(r\le q/32\)。最后一项用 \(12l\le2q\)，将 IR54、IR56 中的小阈值预先改到 \(\eta/2\) 或更小。因此 [IR66–71](../physical-inner167/README.md) 的原标量重抽、给外壁的稀有性、乘子微分、指定热时和后处理可逐步沿用。这里换掉的是定位梯度的距离函数。IR56 的条件重抽仍用原价，故 IR62–64 的小盒方差证明没有改动。EX19 本身不包含读数例外测试，最后一档只用到 \(q\) 以内的好读数。

**尺度结论。** 单个定位流可取到 \(\tau=\theta l^2=O(\sqrt\beta)\) 格步平方，名义半径到 \(O(\beta^{1/4})\)。\(I(0)\le\alpha\) 的流上 EX15 对所有时间成立，EX17 和 EX18 的同时保证只到这个固定倍。IR 的扩散时间 \(T\) 单独计算。该替换保住 \(T=c\beta^{3/2}/\log\beta\) 的任意预定幂次，没有单凭 EX15 将原热核推进到 \(c\beta^{3/2}\)。

