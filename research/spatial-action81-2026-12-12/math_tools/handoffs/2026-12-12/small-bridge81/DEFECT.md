# 时变旋度的行列式误差和各正则度的精确幂次

取 [MARKOV](MARKOV.md) 的 \(Q_j=C_j^*C_j\)、\(H_j\)、\(k=n-1\)。在所有内部时刻上置
\[
 J=\operatorname{tridiag}(-I,2I+Q_j,-I),\qquad
 \mathcal E_h=\frac h2\left(\log\det J
                            -\sum_{j=1}^k\operatorname{Tr}\omega(Q_j)\right).
\]
两端为 Dirichlet 条件。对任意半正定 \(Q_j\)，有 \(\mathcal E_h\ge0\)。对实际平坦路，任意 \(0<\delta\le1\)，
\[
 0\le\mathcal E_h
 \le C\left(hN\log(2n)+\tau N\delta+
             h^2\min\{K/\delta^3,\ \sqrt N\,B/\delta^2\}\right).
                                                                    \tag{W14}
\]
这里 \(B\) 是 [MARKOV](MARKOV.md) 的速度变差量。另设 \(0\le s\le1\)，且 \(\dot H\) 有一份延长 \(v\) 至实线，满足
\[
 \|v\|_{L^2}\le M,\qquad
 \|v(\cdot+\epsilon)-v\|_{L^2}\le M\epsilon^s\quad(0<\epsilon\le1),
 \qquad M=O_*(1).
\]
矩阵用 Hilbert–Schmidt 范数。记 \(p_s=(1+s)/(2+s)\)。则
\[
 \begin{split}
         \mathcal E_h&=O_*(h^{p_s}),\\
 -h\log\mathscr Y_n(\Gamma,b_{h^{p_s}})
      &\le\mathcal A(\Gamma)+O_*(h^{p_s})\qquad(K=O_*(1)).
 \end{split}                                                       \tag{W15}
\]
第一行的幂次对每个 \(s\) 都在固定空间的实际 \(SU(2)\) 平坦表 Hessian 上达到。下例只判定 Gaussian 行列式近似的精度，不给非线性 Wilson 迹误差的反向断言。

## 1　Dirichlet 积分的两侧

写 \(K_1\) 为 \(\mathbb R^N\) 上单位时间的标准概率热核，\(M_j\) 为乘子 \(\exp(-x^*Q_jx/4)\)。Dirichlet 积分是
\[
 (2\pi)^{-N/2}(\det J)^{-1/2}
      =(K_1 M_1^2 K_1 M_2^2\cdots K_1 M_k^2 K_1)(0,0).
\]
按 \(K_1=K_{1/2}K_{1/2}\) 分开，首末两个向量的范数乘积为 \((2\pi)^{-N/2}\)。每个内部因子的范数
\[
 \|K_{1/2} M_j^2 K_{1/2}\|
    =\|M_j K_1 M_j\|
    =\exp\big(-\tfrac12\operatorname{Tr}\omega(Q_j)\big)
\]
由 [TRANSFER (1008)](../small-flat71/TRANSFER.md) 的 Gaussian 振子给出，零频取热卷积的范数一。乘起来即得非负性。没有对相邻两个 \(Q_j\) 的换序。

另一侧在同一个 Dirichlet 积分中代入 (W6) 的线性变换，不作截断。由 Jensen、(W7)–(W9) 得
\[
 \tfrac h2\log\det J
   \le \tfrac h2\sum_{j<k}\operatorname{Tr}D_j-h\log\det A_k
                 +C(hN+\mathcal V).
\]
补齐最后一份频率，按 \(\omega(u+\rho^2)-\omega(u)\le\rho\) 估计正则化，代入 (W10) 得 (W14)。纯二次积分无需 \(\delta\ge h^{2/3}\)。

## 2　两级差商的插值

取 \(v_\epsilon(t)=\epsilon^{-1}\int_0^\epsilon v(t+u)du\)。则
\[
 \|v-v_\epsilon\|_{L^2}\le M\epsilon^s,\qquad
 \|v_\epsilon'\|_{L^2}\le M\epsilon^{s-1}.
\]
在 \([0,\tau]\) 上 \(\sup|v_\epsilon|+\operatorname{Var}_2 v_\epsilon\le O_*(\epsilon^{s-1})\)，可由区间均值和导数积分看出。置 \(\Theta_j=\arctan(H_j/\delta)\)，
\[
   Z=\sum_{j<k}\operatorname{Tr}\big((H_{j+1}-H_j)(\Theta_{j+1}-\Theta_j)\big).
\]
用 (W11) 同样的两组本征基展开，单调性与 Lipschitz 性给
\(\sum_{j<k}\|\Theta_{j+1}-\Theta_j\|_2^2\le Z/\delta\)。
将 \(H_{j+1}-H_j\) 分为对应区间内 \(v_\epsilon\) 的积分与剩余积分。第一部分按 (W10) 分部求和，第二部分用 Cauchy，得
\[
 Z\le O_*(h\epsilon^{s-1})+
          \sqrt h\,M\epsilon^s\sqrt{Z/\delta}
       \le O_*(h\epsilon^{s-1}+h\epsilon^{2s}/\delta)+Z/2 .
\]
取 \(\epsilon=\delta^{1/(1+s)}\)，于是
\[
   \mathcal V\le C hN\log(2n)+Ch\delta^{-2}Z
        \le O_*\big(h+h^2\delta^{-(3+s)/(1+s)}\big).
\]
令 \(\delta=h^{p_s}\)，右侧为 \(O_*(\delta)\)。代回 §1 及 [MARKOV §4–5](MARKOV.md) 即得 (W15)。

例如实际矩阵路 \(\Gamma\) 有一致 \(O_*(1)\) 的 \(C^{1,s}\) 界即可。因面微分为固定次数矩阵乘积，\(\dot H\) 同样有此界，把它在两个端点各延长一个单位长度并线性减至零即可。\(s=0\) 只需 \(K=O_*(1)\)，此时对 \(\dot H\) 作零延长。\(s=1\) 还可放宽至速度有界变差，直接用 (W14)、(W4)。

## 3　来自真实格点的达到例

取固定三维周期格和 \(SU(2)\) 基本表示，\(\tau=1\)，整数 \(r\ge3\)，
\(m=\lceil r^{1+s}\rceil\)，\(n=mr\)，\(h=1/n\)。令
\[
 f(t)=\tfrac12(1-\cos(2\pi t)),\qquad
 2\sin\theta(t)=m^{-1} f(rt),\qquad
 \Gamma_{v,1}(t)=\operatorname{diag}(e^{i\theta(t)},e^{-i\theta(t)}),
       \quad \Gamma_{v,2}(t)=\Gamma_{v,3}(t)=I
\]
并用小角分支。这是逐时刻平坦且两端均为单位的原表路。它的一、二阶导数分别为 \(O(r/m),O(r^2/m)\)，故
\(\|\dot\Gamma(t+\epsilon)-\dot\Gamma(t)\|\le C\min(r^{-s},r^{1-s}\epsilon)\le C\epsilon^s\)。
选常空间动量、第二方向的边场及一个固定的离对角色方向。只在 \(12\) 面看到 \((\operatorname{Ad}_{\Gamma_{v,1}}-I)\) 的作用，平方在整个该色平面恰为 \(4\sin^2\theta\) 乘恒等，其他方向的交叉项因第二、三方向的差分为零而消失。因此所有 \(Q_j\) 有一个共同实一维约化块
\[
              q_j=m^{-2} f(j/m)^2 .
\]
正交补贡献非负，由 §1 证明。下面只估这个一维块。

取 \(u_0=0,u_1=1\)，则该块行列式为 \(u_n\)，其中
\[
 \binom{u_{j+1}}{u_{j+1}-u_j}
    =P_j\binom{u_j}{u_j-u_{j-1}},\qquad
 P_j=\begin{pmatrix}1+q_j&1\\ q_j&1\end{pmatrix}.
\]
从 \(j=0\) 的列向量 \((0,1)^t\) 开始，记 \(P=P_{m-1}\cdots P_0\)，故 \(u_n=(P^r)_{12}\)。各矩阵逐项非负。令 \(U=\bigl(\begin{smallmatrix}1&1\\0&1\end{smallmatrix}\bigr)\)，则 \(P_j=U+q_j\bigl(\begin{smallmatrix}1&0\\1&0\end{smallmatrix}\bigr)\)。乘积展开中只保留常数与一次项，得
\[
 P_{12}\ge m,\qquad
 \operatorname{Tr}P\ge 2+m\sum_{j=0}^{m-1} q_j = 2+3/8=19/8.
\]
用了 \(m\ge3\) 时 \(f,f^2\) 的离散平均分别为 \(1/2,3/8\)。
写 \(\operatorname{Tr}P=2\cosh\alpha\)。由
\(\cosh(11/20)\le(1-(11/20)^2/2)^{-1}<19/16\) 得 \(\alpha>11/20\)。
又 \(\det P=1\)，故
\[
 u_n=P_{12}\frac{\sinh(r\alpha)}{\sinh\alpha}
             \ge m e^{(r-1)\alpha},\qquad
        \sum_{j=1}^{n-1}\omega(q_j)\le\sum_{j=1}^{n-1}\sqrt{q_j}=r/2 .
\]
因此
\[
       \mathcal E_h\ge\frac h2\big(\log m+(r-1)11/20-r/2\big)
                         \ge\frac1{40m}\ \ge\ c h^{p_s}.            \tag{W16}
\]
路随 \(h\) 改变但正则度常数统一。此例针对整个有界正则度类，不要求路径极小。
