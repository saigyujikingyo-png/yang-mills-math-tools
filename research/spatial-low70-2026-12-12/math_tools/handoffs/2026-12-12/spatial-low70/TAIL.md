# 条件换元的面值、梯度和截断

沿用 [LOW](LOW.md)，固定 \(M\) 充分大，再取 \(B\) 充分大。要求 \(|x|\le m^{11/20}\)。记
\[
  \Omega=\{\eta':\|\tau R\eta'\|_8<M\tau N^{1/8}\},\qquad
  F(x+\eta')=-\tau^{-2}
     \left[\mathscr S(e^y e^b)-\mathscr S(e^b)
                       -\tfrac12\langle y,D_b y\rangle\right]+j_b(y),
       \quad y=\tau R(x+\eta').
\]
下面 \(j_b\) 取简化低模列。计算图的原积分时用[实际低模列](../bulk-ten70/ASPECT.md)的逐点相对误差，域内 \(\|y\|_4=O(1)\) 且归一逆有界。对 \(\eta\) 用 [低频扣除 (1)](LOW.md) 的 \(u,T_x\)，定义
\[
 \begin{split}
    \mathcal F_x(\eta)&=F(x+T_x\eta)
          -\tau\eta\cdot u-\tfrac12\tau^2|u|^2+\log\det(D_H T_x),\\
      b_*&=\tau^2 E Q ,
 \end{split}
\]
\(E Q\) 为全 Gaussian 的未条件化均值。所有概率范数中先求高方向导数，再乘指示函数。

## 1　条件真律的强凸域

全域有
\[
 \|\nabla_H^2 F(x+\eta')\|\le1/2,\qquad \eta'\in\Omega .            \tag{5}
\]
确实，\(\|y\|_8\le C_M m^{-1/2}\)，因 \(\|\tau R x\|_\infty\le C_B \tau |x|/m=o(m^{-1})\)。在高频方向令 \(d=R h,\ |h|=1,Hh=h\)，则
\[
 \|\nabla_{\rm lat} d\|_2+\|d\|_4\le C,\quad
 \|d\|_2\le Cm/B,\qquad\|d\|_{8/3}\le C\sqrt{m/B}.
\]
由[面作用 (32)](../variance62/STEIN.md)的分部求和，三次作用的二阶微分由
\[
 C\|y\|_8\|d\|_{8/3}
             (\|\nabla_{\rm lat} d\|_2+|b|\|d\|_2)
\]
控制。更高次的 Hessian 由 \(C\|y\|_8^2\|d\|_{8/3}^2\) 控制。体积给 \(C\tau^2\|d\|_2^2\)，见 [FP](../pressure-ghost70/FP.md)。前三个界分别为 \(C_M/\sqrt B,\ C_M/B,\ C(m\tau)^2/B^2\)，常数可以包括固定形状。故 (5) 成立。没有要求原场的全四次范数充分小。

由 [INPUT](../pressure-ghost70/INPUT.md) 可用 \(0\le\psi\le1\) 使 \(E_H(1-\psi^2)=O(e^{-cm})\)，在其支撑上
\[
 \|\tau R T_x\eta\|_8\le M\tau N^{1/8}/2,\quad
                    \tau\|D_H u\|\le 1/4.                         \tag{6}
\]
可将两个条件分别以 Lipschitz 截断实施。过渡带的 Gaussian 概率指数小，截断梯度至多多项式。这里使用高频变量 \(\eta'\) 的线性八次球作真积分域，\(\eta\) 取其试变换原像。两者不交换。

## 2　极限涨落与误差

对任意固定 \(p\ge2\) 在 (6) 支撑上有
\[
 \begin{split}
 \mathcal F_x-b_* &=
     \tau^2(Q(\eta)-E Q)+N\tau^4(c_J+c_B)+o_{L^p}(1+|x|^2),\\
  \|1_{\psi>0}\nabla_H\mathcal F_x\|_{p,H}
          &\le C_p+o(1+|x|).                                     \tag{7}
 \end{split}
\]
(7) 的 \(c_J,c_B\) 见 [THIRD](../spatial-third69/THIRD.md)。各 \(o\) 在固定的 \(A,B,M\) 下对所有允许的 \(x\) 一致。证明如下。

由[真实体积 (F12)](../pressure-ghost70/CONDITIONAL.md)，\(j_b\) 扣去 \(\tau^2 J_{b,2}(R\xi)\) 的贡献满足 (7) 中对应的两条估计。按 [ORDER](../spatial-third69/ORDER.md) 的三角性，全部对角块只在 \(\kappa_p\ge\sqrt3\) 出现，由 \(2p\ne0\) 的输入产生。以 \(A_0\) 表这些对角块，[ORDER (7)](../spatial-third69/ORDER.md) 的 Hilbert–Schmidt 估计给
\(\|\,\|A_0\|_{\rm HS}\,\|_{p,H}\le C_p(1+D)\)，\(D=|x|\)，因为线性函数在固定个低频坐标取值至多损此因子。又有 \(\|DA_0[k]\|_{\rm HS}\le C|k|\)，可在全部标准基上平方求和核对。因此速度对数行列式及 \(\tau^2\operatorname{Tr}A_0^2\) 各为 \(O_p(\tau^2(1+D)^2)\)，高方向梯度为 \(O_p(\tau^2(1+D))\)。扣去 (2) 可见所余的一次幂项为 \(\tau[P(x)+\eta\cdot v(x)]\)，其值和梯度分别至多 \(C_p\tau(D^3+D^2),C_p\tau D^2\)。二次幂完整项由 [LOW (4)](LOW.md)处理。

## 3　给定低频后五次项中的两种小量

令 \(Z=R(x+\eta),\ Y=R u\)。每个位置 \(e\) 有
\[
 \begin{split}
    |(Rx)_e|&\le C_B D/m,\\
    \|(R\eta)_e\|_{p,H}+\|(R v(\eta))_e\|_{p,H}&\le C_p,\\
    \|(R Dv(\eta)x)_e\|_{p,H}
              &\le C_{B,p}\sqrt{\log(2m)}\,D/m .                  \tag{8}
 \end{split}
\]
前两式由高模协方差和 [OUTPUT (3)](../spatial-pressure68/OUTPUT.md) 得出，低频输入的个数有界。第三式固定一条低输入 \(q\)，对可变输入 \(s\) 及输出 \(r=q+s\) 的平方和至多
\[
 \frac{C m^2}{N^2}\sum_{r=q+s,\ \kappa_r\ge\kappa_s,\kappa_q}
      \kappa_r^{-2}\kappa_s^{-2}
       \le C m^{-2}\log(2m).
\]
用最大频率输出和 Cauchy 即得。这里只有一个 \(x\) 输入。相比保留 \(Rv(x)\) 的方案，每次替换 \(Z,Y\) 中的一条局部因子，均得到 \(C_p D\sqrt{\log(2m)}/m\) 或更小。

在 [FIFTH (11)](../spatial-third69/FIFTH.md) 的形式中用这里的 \(Z,Y\)。当 \(x=0\)，密度项 \(B_6/N\) 在任意固定 \(L^p\) 中仍趋于 \(c_B\)，\(B_5\) 上端仍为 \(C_p\sqrt N\log(2m)\)。这是把完整 Gaussian 多项式的低频变量置零，有限次多项式的固定维评价有界。高梯度同样有此上端，因阶数有界。\(x\) 的线性项也可对原多项式取低频一阶导再置零，速度修改恰为二次，在该步骤无影响。因此 \(\tau^3 B_5\) 的线性项与其高梯度均为 \(O_p(D\log(2m)/m)\)。二次及以上的部分直接用 (8) 后逐面相加，得到
\[
 C_p N\tau^3\left(D\sqrt{\log(2m)}/m\right)^2
                                  \le C'_p D^2\log(2m)/m.
\]
这对于 \(D\le m^{11/20}\) 亦为 \(o(1+D)\)。同样 \(\tau^4 B_6\) 的变化量为 \(O_p(D\sqrt{\log(2m)}/m)\)，其高梯度有界。用到了固定次数 Gaussian 多项式从 \(L^2\) 到梯度 \(L^p\) 的一致界，可按各 Wick 次计算平方，再用配对上端。

最后，作用到六次以后局部 Taylor 的余项在支撑上为 \(O_p(N\tau^5)\)。对 \(\eta\) 的微分先在输入 \(Z+\tau Y\) 处作局部微分再合成 \(R D_H T_x\)，后者算子范数至多 \(C m\)，故梯度上端 \(C_p\sqrt N m\tau^5\)。从三至六次项代入后出现的 \(\tau^5\) 起的有限多项式亦按 (8) 和次数界处理。以上证明了 (7)。
