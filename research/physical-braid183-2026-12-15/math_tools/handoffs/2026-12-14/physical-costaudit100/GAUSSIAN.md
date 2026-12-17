# 共同标号上限下的高斯变分

每个独立实二维参考块 \(G_r\) 是标准边缘、相关 \(0\le r<1\) 的正态。
用自然底，设
\[
 x=\operatorname{atanh}r,\quad i(u)=-\tfrac12\log(1-u^2),\quad
 0\le \eta\le 1,\quad v=\operatorname{atanh}\eta,\quad
 z=\min(x/2,v),\quad w=x-2z,\quad u=\tanh z.
\]
\(\eta=1\) 时 \(v=\infty\)。定义
\[
 e_\eta(r)=\log\cosh z=i(u),\qquad
 w_\eta(r)=w,\qquad g_\eta(r)=2e_\eta(r)+\eta w_\eta(r).
\]
以下结论先在有限维证明。各块参数可不同。

## 1　精确的支撑直线

对任一联合概率 \(L_{JAB}\)，令 \(G=\bigotimes_i G_{r_i}\)。有
\[
 D(L_{AB}\Vert G)+I_L(A:B\mid J)+\eta I_L(J:A,B)
                 \ge \sum_i g_\eta(r_i).                         \tag{C1}
\]
存在联合高斯使三项未乘系数的量依次等于
\(\sum_i e_\eta(r_i),\ \sum_i e_\eta(r_i),\ \sum_i w_\eta(r_i)\)。
特别，两项误差的最优值在每个模态上就能配平。

单块在和差方向 \((A\pm B)/\sqrt2\) 上构造高斯 \(H,M\)。
记 \(H\) 的两个特征值和 \(M\) 的两个特征值为
\[
 h_+=(1-u)(1+r),\quad h_-=(1+u)(1-r),\qquad
 m_-=h_-,\quad m_+=h_- e^{2z},\quad q=(m_++m_-)/2.
\]
因此 \(h_+/m_+=e^{2w}\)，\(M\) 两边缘方差为 \(q\)，相关为 \(u\)。
从 \(M\) 的样本起步，独立取标准正态 \(C\)，
在和方向加 \(\sqrt{h_+-m_+}\,C\)，得 \(H\)。
取 \(J=C\)。高斯熵式直接给
\[
 D(H\Vert G_r)=i(u),\qquad I_H(A:B\mid C)=i(u),\qquad I_H(C:A,B)=w .
\]
第一式用了两个相对方差 \(1-u,1+u\) 之和等于二。
无共同位的模态上也允许补一根系数为零的标准种子。

为证明任意律下端，验算
\[
 (1-\eta)H^{-1}+(1+\eta)M^{-1}-q^{-1}I=G_r^{-1},                \tag{C2}
\]
其中逆表示精度。若 \(w=0\)，则 \(H=M\)，且 \(r=2u/(1+u^2)\)。
若 \(w>0\)，则 \(u=\eta\)，和方向后两项相消，差方向总系数为
\((1+\eta)/h_-\)。故两种情形均成立。
对多块用 \(H,M\) 表相应乘积。由 (C2)，
\[
 (1-\eta)\log H+(1+\eta)\log M-\log M_A-\log M_B-\log G
                  = \sum_i (2i(u_i)+\eta w_i)
\]
是常数。可用行列式直接代入，或在上述联合高斯下求期望。
因此 (C1) 左减右正好是
\[
 \begin{aligned}
 &(1-\eta)D(L_{AB}\Vert H)\\
 &+\mathbb E_J\big[(1+\eta)D(L_{AB|J}\Vert M)
        -D(L_{A|J}\Vert M_A)-D(L_{B|J}\Vert M_B)\big]\ \ge 0 .
 \end{aligned} \tag{C3}
\]
最后用[第 98 轮 TRADE §1](../../2026-12-13/physical-source98/TRADE.md)
的投影不等式。白化后两个边缘投影之和的范数为
\(1+\max_i u_i\le1+\eta\)，或用熵链逐对应用。
在构造的等号律上，各条件分量只在 \(u_i=\eta\) 时作和方向平移，
此方向给出投影不等式等号。若 \(\eta>0\) 只需检查左侧有限的情形，
相对高斯熵有限给二阶矩有限，条件相对熵按链式法则可积。
\(\eta=0\) 的下界为零，直接成立。

## 2　独立乘积和正混合

给任意两栏概率 \(P\)，写 \(\mathcal Q_k\) 为至多 \(k\) 项概率乘积的非负混合。
定义
\[
 \Lambda_k(P)=\sup_{Q\in\mathcal Q_k}\int\sqrt{dP\,dQ},\qquad
 O_k(P)=\sup_{Q\in\mathcal Q_k}\int \min(dP,dQ).
\]
显然 \(O_k\le\Lambda_k\)。精确 Gibbs 公式为
\[
 -2\log\Lambda_k(P)
   =\inf_{L_{JXY},\ |J|\le k}\big[D(L_{XY}\Vert P)+I_L(X:Y\mid J)\big].  \tag{C4}
\]
确实，固定 \(Q\) 时归一几何平均最小化两份 KL 之和。
把 \(Q\) 补上混合标号，并在 \(L_{XY}\) 后接 \(Q\) 的标号后验，
不会增加第二份 KL。反过来，给 \(L_{JXY}\) 直接用 \(L_J\)
及两条件边缘乘积，投影后第二份 KL 至多为条件互信息。
这同时处理任意奇异试律。无标号、单高斯块时
\[
 \Lambda_1(G_r)=\exp[-e_1(r)]
   =\left(\frac{2\sqrt{1-r^2}}{1+\sqrt{1-r^2}}\right)^{1/2}.
\]
等号试律是两边方差均为 \(\sqrt{1-r^2}\) 的独立正态。
此处不把 \(O_1(G_r)\) 与 \(\Lambda_1(G_r)\) 当作有限维相同的量。

## 3　积分和最优参数

按 [MODES (16)](../physical-seam100/MODES.md) 的实自由度记
\[
 \langle f\rangle=2D\int_{\mathbb R^3} f(e^{-|k|})\,\frac{d^3k}{(2\pi)^3},
 \quad E_\eta=\langle e_\eta\rangle,\quad W_\eta=\langle w_\eta\rangle .
\]
三个标量函数非负非减，在 \(r\downarrow0\) 为 \(O(r)\)，
在 \(r\uparrow1\) 至多对数增长，分段一阶导数为 \(O(1/(1-r))\)。
故 MODES 的秩比较、奇异值逼近、求和可原样用在这三个函数上。
\(W_\eta\) 从 \(c_D=D\pi^2/48\) 连续严格降至零。
定义
\[
 \mathcal E_D(\rho)=\tfrac12\sup_{0\le\eta\le1}
            \{2 E_\eta+\eta(W_\eta-\rho)\},\qquad \rho\ge0.       \tag{C5}
\]
因为逐模有
\(g_\eta(r)=\min_{0\le t\le x/2}\{2\log\cosh t+\eta(x-2t)\}\)，
对 \(0<\rho<c_D\)，取唯一满足 \(W_\eta=\rho\) 的 \(\eta\)，
得 \(\mathcal E_D(\rho)=E_\eta\)。\(\rho\ge c_D\) 时为零，
\(\rho=0\) 时等于
\[
 E_1=\frac D{\pi^2}\int_0^\infty k^2\log\cosh\!\left(
                    \tfrac12\operatorname{atanh}(e^{-k})\right)\,dk.  \tag{C6}
\]
固定格步的版本只把 \(\langle f\rangle\) 换为
[SHORT (47)](../physical-seam100/SHORT.md) 的格点积分。
