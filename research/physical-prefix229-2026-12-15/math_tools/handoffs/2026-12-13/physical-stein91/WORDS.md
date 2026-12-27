# 一次只检验长度至多 18 的一对闭路

使用 [GAUGE](GAUGE.md) 的基本 \(SU(2)\) 真报告带。下文全部闭路在**同一停止层**上，取该层原输出值做乘积。没有把裸格细链接的直线乘积当成粗层。对直接原片版本，所有字就在原片。

## 1　试词库与结论

令 \(t(W)=\operatorname{ReTr}(W)/2\)。在每个顶点 \(v\) 取八个起于 \(v\) 的空间单位面，顺序为
\((x,y),(x,z)\) 两平面，各取四个有向符号选择。均先沿有号的 \(x\) 走。把八个面按此顺序两两分为四对 \(P_i,Q_i\)。令
\(W_{i,1}=P_i,\ W_{i,2}=Q_i,\ W_{i,3}=P_i Q_i\)。

* 每条正边 \(e=(v,w)\) 取 168 个字。两端各 12 个 \(W\)，再取全部 \(W_{v,i,l}\,U_e\,W_{w,j,r}\,U_e^{-1}\)。
* 每个正向基本面 \(p\) 取 25 个字。指定起点的 12 个 \(W\)，再取 \(U_p\) 和 12 个 \(W U_p\)。

允许重数。独立地从上述整个表均匀取一个字 \(W\)，两场取同一个字，记
\[
                 \mathcal L=E|t(W(Y))-t(W(Z))|^2\le 4.
\]
设 \(b\ge1\) 是 \(Y\) 上一根边给定所有其余边后相对 Haar 的密度上端，只需无条件边缘 \(Y\)，并且只对所用的空间私边需要。则
\[
 \boxed{\displaystyle I(X:Y)\le B+3\log 2+
                    2^{18}(1+L)b^2\,M\sqrt{\mathcal L}.}          \tag{13}
\]
对 (7)，\(b=e^\gamma/a(\gamma)\le7(1+\gamma)^{3/2}\)。对原片，\(b\le 7(1+6\beta)^{3/2}\)。后者按六钉力的真实条件分布混合。密度上端由球坐标 \(u=1-\mathrm{Re}U\) 的概率密度 \(2\sqrt{u(2-u)}/\pi\) 在 \([0,1/(1+\gamma)]\) 上积分即得。

这个显式常数用于存在指数，有限数值可改用 (11)。在 [THERMAL (4)–(5)](THERMAL.md) 上令 \(B=0\)，
\(s_R\sim C\log R\)，并沿同一原见证依次取极限。若某 \(\delta>0\) 使
\(\liminf_N\mathcal L_{R,N}\le R^{-\delta+o(1)}\) 沿一条无界盒列成立，则
\[
        \boxed{\displaystyle
               \Delta_\xi\ \ge\ C^{-1}\min(3,\delta/2)
                 \quad\text{对每个指定支撑相}.}                 \tag{14}
\]
若支付 \(B\le R^{3-\eta+o(1)}\)，括号中再与 \(\eta\) 取小。先固定 \(s\) 后依次取两层下极限时，\(B=0\) 的右端可用
\(\tfrac12\limsup_{s\in4\mathbb N,\ s\to\infty}-\log(\liminf_R\liminf_N\mathcal L_{R,N})/s\)，
因为三个中心位除以 \(R^3\) 后消失。这里真正需要的是指定联合律上的**平方差**。仅给两边独立的环均值相同不具备这项含义。

## 2　真单边噪声支付所有退化框架

写第 \(i\) 对面虚部为 \(a_i,b_i\)，令
\[
                  J_v=\max_i |a_i\times b_i|
\]
只从第一场 \(Y\) 选最大者。每个面各有一根与本顶点不关联的对面 \(x\) 边，只出现在自己这一个面中。八根边互异。固定其余场后，它们的联合密度至多 \(b^8\)，逐个按条件上端使用即可，无需独立的假设。在八根独立 Haar 对照下，面本身独立 Haar，给定其中一面虚部 \(a\)，另一面四元数在垂直于 \(a\) 的虚二维平面上的投影为均匀圆盘。又 \(E_{\rm Haar}|a|^{-2}=2\)。于是
\[
 \Pr(J_v\le z)\le\min(1,(2b^2 z^2)^4),\qquad E J_v^{-6}\le32 b^6 .
                                                                    \tag{15}
\]
第二式对尾积分，从 \(z=(2b^2)^{-1/2}\) 分开即得。对一条边令
\(t_e=\min(J_v,J_w)\)，有 \(E t_e^{-6}\le64 b^6\)。
选第二场 \(Z\) 的同一候选序号，用它自己的值构成框架。估计器不需要知道这份选择。

## 3　从标量差到转框后的链接和面

在各边、面上记对应 168、25 个标量差绝对值的最大值为 \(\epsilon_e,\epsilon_p\)。用 [GAUGE §2](GAUGE.md) 的 \(F,R\)，对所选 \(P,Q\) 记 \(p=t(P),q=t(Q),r=t(PQ)\)。有
\[
 G=F^\top F=
 \begin{pmatrix}1-p^2&pq-r&0\\pq-r&1-q^2&0\\0&0&(1-p^2)(1-q^2)-(pq-r)^2\end{pmatrix},
 \quad F=[\operatorname{Im} W_1,\operatorname{Im} W_2,\operatorname{Im}W_3]D,
 \quad D=\begin{pmatrix}1&0&-q\\0&1&-p\\0&0&1\end{pmatrix}.
\]
这是按四元数 \(ij=k\) 的右手方向。令 \(\partial\) 表两份场之差，\(\epsilon\) 取所在边或面的最大值。则
\(\|\partial G\|_F\le12\epsilon\)，因为两个对角项、非对角项和末项的界分别为 \(2,3,10\) 倍 \(\epsilon\)。
\(\|D\|_F\le\sqrt5,\ \|\partial D\|_F\le\sqrt2\epsilon\)。

记 \(M_e'=F_v^\top\operatorname{Ad}_{U_e}F_w\)。它为 \(D_v^\top L_e D_w\)，其中
\((L_e)_{ij}=t(W_{v,i})t(W_{w,j})-t(W_{v,i}U_eW_{w,j}U_e^{-1})\)，此处省略候选对的编号。故
\(\|L_e\|_F\le3,\ \|\partial L_e\|_F\le9\epsilon_e,\ 
\|\partial M'_e\|_F\le(6\sqrt{10}+45)\epsilon_e\le64\epsilon_e\)。
同理 \(m_p=F_v^\top\operatorname{Im}U_p\) 有
\(\|\partial m_p\|\le(\sqrt6+3\sqrt{15})\epsilon_p\le15\epsilon_p\)。

在顶点写 \(H=G(Y)^{1/2},\ H'=G(Z)^{1/2}\)。
首二列形成的两条奇异值乘积为 \(J_v\)，最大不超过 \(\sqrt2\)，故
\(H\succeq (J_v/\sqrt2)I\)。由
\(H(H-H')+(H-H')H'=G(Y)-G(Z)\)，分别用左、右本征基，
\[
          \|H^{-1}H'-I\|_F\le24\epsilon/J_v^2 .
\]
在边上，左乘 \(H_v^{-1}\)、右乘 \(H_w^{-1}\) 比较两个 \(M'_e\)。若 \(24\epsilon_e\le t_e^2\)，两处 \(H^{-1}H'\) 的算子模都至多 2，于是
\(\|A_e(Y)-A_e(Z)\|_F\le(128+24+48)\epsilon_e/t_e^2\)。
否则用旋转差的 \(\sqrt8\) 上端仍成立。面上左乘一次 \(H_v^{-1}\)，得到
\[
    d_e\le100\epsilon_e/t_e^2,\qquad
       |B_p(Y)-B_p(Z)|\le47\epsilon_p/J_v^2 .                     \tag{16}
\]
这里 \(d_e\) 是选最近中心号后的差。本节只用了第一场的逆条件数，避免了对两场独立性的要求。

## 4　结算

令
\[
 D_0=M^{-1}E\Big(\sum_e\epsilon_e^2+\sum_p\epsilon_p^2\Big)
                  \le(168+25P/M)\mathcal L\le206\mathcal L .
\]
用 (15)、(16) 和 Cauchy，
\(E\sum_e d_e\le400 b^2 M\sqrt{D_0}\)。
记所有面中 \(\delta\sigma=-1\) 的期望比例为 \(r\)。由 (12) 取 \(6/5\) 次幂，对五项用 Hölder，再用
\(E(\epsilon/t^2)^{6/5}\le(E\epsilon^2)^{3/5}(E t^{-6})^{2/5}\)，有
\[
 r\le\frac{5^{1/5}}{2^{6/5}}(47^{6/5}+6\cdot100^{6/5})
                         (64 b^6)^{2/5} D_0^{3/5}.
\]
其中对边、面各自先用其计数归一，最后用 \(M\le P\)。
故 \(r^{5/6}\le2600 b^2\sqrt{D_0}\)。
对 \(0\le r\le1\)，\(h_2(r)\le4r^{5/6}\) 由对数初等极值得到。链式法则给全部坏号的熵至多 \(P h_2(r)\)，不需要 \(r\) 本身小于二分之一。代入 (9)，余项至多
\((15600+400L)b^2 M\sqrt{D_0}\)，这给 (13)。

本节可看作一个可证伪的充分条件。若某支撑相在 \((0,g)\) 有谱，取 \(s_R\sim C\log R,\ Cg<3\)，则对所有充分大的 \(R\) 再所有充分细的格，每一种 \(B=0\) 的合法配对都须满足
\(\mathcal L_{R,N}\ge R^{-2Cg-o(1)}\)。这是从真实热下端反推，不能倒用成好的配对已经存在。

