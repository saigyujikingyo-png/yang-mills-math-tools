# 任意时间周期、任意两片及固定格时间真空

取与[圆柱比较](CYLINDER.md)相同的三维空间和四维作用，\(L\ge r\)。允许 \(N\ge4\) 为任意整数，包括奇数。令 \(1\le w\le N/2\)，
\[
 \begin{split}
 I_N(w)&=I_P(X_0;X_w),\qquad
 B_\beta=\lfloor\epsilon_\beta^{-1/4}\rfloor,\qquad
 E_N=\epsilon_\beta\min(N,B_\beta),\\
 {\cal I}(N,w)
   &=2d\int\log\frac{1+e^{-N\omega}}
           {\sqrt{(1-e^{-2w\omega})(1-e^{-2(N-w)\omega})}}\,
                            \frac{d^3p}{(2\pi)^3}.
 \end{split}
\]
积分域与 [INFORMATION](INFORMATION.md) 相同。\(N=\infty\) 时指数中的无穷长项置零。以下 \(C\) 与 \(L,N,w,\beta\) 都无关。
\[
 \boxed{\quad
  |I_N(w)/V-{\cal I}(N,w)|
       \le C\big(E_N+\sqrt{E_N/w^3}\big).
       \quad}                                                        \tag{28}
\]
特别地，有限空间格的真实时间真空满足
\[
      w\to\infty,\quad w^4\epsilon_\beta\to0
           \quad\Longrightarrow\quad
      \frac{w^3}{V}I_\infty(w)\longrightarrow \frac{d\pi^2}{720}.      \tag{29}
\]
(29) 的常数与对径常数不同。这里 \(w\) 指两片间隔，(27) 用的是整圆长度。

## 1　两种时间距离

有限 \(N\le2B_\beta\) 时直接用 (19)–(26)。两臂长度换为 \(w,N-w\)，在每个实横向角的复化坐标中
\[
 s=\frac{|\sinh((N-w)\omega)+e^{i\phi}\sinh(w\omega)|}
                      {\sinh(N\omega)},\qquad
 1-s^2=
 \frac{2\sinh(w\omega)\sinh((N-w)\omega)(\cosh(N\omega)-\cos\phi)}
                    {\sinh^2(N\omega)} .
\]
所以 (25) 的扭转损失逐模依旧恰是 \(\Delta_B\)，未扭转主项的积分给 \({\cal I}(N,w)\)。这个主项非负且至多 \(C w^{-3}\)。Riemann 误差的导数和对数界同前。于是 (28) 成立。

长圆将用一个只需正转移的比较。把真实对称一步按首值归一，写 \(K_j\) 为 \(j\) 步核、\(\mathcal Z(j)=\operatorname{Tr}K_j\)。对任意整数 \(b\ge1,\ 2b\le N\) 有
\[
        I(X_0;X_{-b},X_b)\le 2\log\mathcal Z(b)-\log\mathcal Z(N).
                                                                         \tag{30}
\]
事实上三片密度是
\(K_b(x,y)K_b(x,z)K_{N-2b}(y,z)/\mathcal Z(N)\)，其中 \(x=X_0\)。
由正半定性 \(K_b(x,y)\le\sqrt{K_b(x,x)K_b(y,y)}\)。
故三片密度被一个乘积测度支配，未归一的两因子为
\[
   K_b(x,x),\qquad
   \sqrt{K_b(y,y)}K_{N-2b}(y,z)\sqrt{K_b(z,z)} .
\]
第一因子积分为 \(\mathcal Z(b)\)，第二因子由算子范数至多为 \(\mathcal Z(b)\)。对归一乘积取相对熵上界得 (30)。\(2b=N\) 时第二因子用对角测度，同一证明成立。由 (22) 第一行的**配分证明**，任意整数 \(4\le b\le r\) 都有
\[
   \log\mathcal Z(b)\le S_2(b)\le CV(b^{-3}+b\epsilon_\beta).
\]
配分证明不要求 \(b\) 偶，(25) 中的配分恒等式只用 (18)。较短的固定步长也可在此论证内取充分大的 \(\beta\) 后不用。

置 \(b=B_\beta\)，以下假设 \(N>2b\)。当 \(w\ge b/2\)，以 \(\lfloor b/2\rfloor\) 代替 (30) 的 \(b\)，中间片给定两边界后独立于外面整弧。数据处理即得 \(I_N(w)\le CV b^{-3}\)，符合 (28)。若 \(w<b/2\)，令 \(E=(X_{-b},X_b)\)。由链式法则
\[
 |I_N(w)- I(X_0;X_w\mid E)|
       \le I(X_0;E)+I(X_0;E\mid X_w).
\]
第二项可用 \(I((X_0,X_w);E)\) 上控。更直接，由精确差
\(I(X_0;E)-I(X_0;E\mid X_w)\) 和
\(I((X_0,X_w);E)\) 对两项的支配可只用一次联合上界。给整个内带换用两段间隙 \(b,b-w\)。内带与 \(E\) 的联合密度为
\[
       K_w(x,x') K_b(x,y) K_{N-2b}(y,z) K_{b-w}(z,x')/\mathcal Z(N).
\]
沿两间隙分别用对角支配，剩余 \(K_w,K_{N-2b}\) 的算子范数均为 1。内外两个因子各自积分至多
\(\sqrt{\mathcal Z(b)\mathcal Z(b-w)}\)。故
\[
          |I_N(w)- I(X_0;X_w\mid E)|\le CV b^{-3}.                    \tag{31}
\]
同一证明也允许把 \(X_0,X_w\) 之间的整个内带、\(X_b,X_{-b}\) 间的完整外带都读出。只要不读两个间隙的内部，各带补出的条件律相同。

## 2　只收一个时间窗口的相对熵

为作时间平移，把三维开盒的空间树在各片分别定规，保持每片根框架固定。每盒根处的 \(N\) 个时间键现在全为 \(H_{B,t}\)，记其全表为 \(U\)。其余时间键仍写成 \(\exp(B_{t,x}/\sqrt\beta)H_{B,t}\)。这些 \(B_{t,x}\) 与空间对数的矩界 (14) 都保持。比较律 \(Q\) 先取全表 \(U\) 为乘积 Haar，给定 \(U\) 后用 (16) 的时变正交连接抽全部 Gaussian，跨缝边保持独立 Haar。沿时间逐片旋转李坐标，把扭转都推到末步，行列式只读各盒绕圈。于是 (19) 逐字适用，且 \(Q\) 现在时间平移不变。

对任意 \(N>2r\) 也有
\[
                       D(P\Vert Q)\le C NV\epsilon_\beta .          \tag{32}
\]
确实 \(F_N^0=N f_*+W_N\)，由 (18) 得
\(W_j=-d\sum_{B,k}m_k\log(1-e^{-j\omega(k)})\ge0\)，递减。
\(W_r\le CV/r^3\)，因为每盒 \(\omega(k)\ge c|k|/r\)，\(m_0=0\)。由未归一首值 \(\lambda_0\) 及 (19)–(20)，
\[
 F_N\ge N\log\lambda_0\ge \frac Nr(F_{2r}-F_r)
   \ge N f_* - C NV(\epsilon_\beta+r^{-4}).
\]
最后与 \(F_N^0\) 比较即可。\(N\le2r\) 已有 (20)。这个论证无需让一个 Gaussian 小球事件在任意多时间层上同时发生。

用同一 \(b=B_\beta\) 在 \(N\) 圆上放 \(\lfloor N/(2b)\rfloor\) 个不交开时间段，每段长 \(2b\)，端点可相同。给定所有段外变量、端片和表 \(U\)，每段内的条件律在 \(P,Q\) 下分别跨段独立，且各自只依赖该段两端和段内的 \(2b\) 层时间根键。包括紧贴端片的时间键在内，除根以外的内部时间边算入该段。原因是两者在保留根键后都只有相邻层作用，\(Q\) 的归一行列式因子只读 \(U\)。故对 (32) 用相对熵链式法则，再用时间平移不变性，每一个这样的开段内条件相对熵的真实平均至多
\[
               C NV\epsilon_\beta/\lfloor N/(2b)\rfloor
                              \le C bV\epsilon_\beta .                \tag{33}
\]
这一步保留有限格的共同真实根。对 \(Q\) 用李坐标端片，而非把全 Gaussian 从指数映到群再反解。

原场的空间片由每盒树外对数、定规后的跨盒边和各片独立的树框架组成。去掉独立框架不改变给真实边界后的互信息。在 \(E\) 之外再给本段的 \(U\)，相应条件互信息的变化至多
\(I((X_0,X_w);U_{\rm 段}\mid E)\le C bV h/r^3\)。
证明同 (24)。在保持各片树规观测和两个端点不变时，一个时间根坐标改变至多 \(C r^3\) 项，每项对数 Lipschitz 常数为 \(C\beta\)。把其余未读量依完整 Haar 积分后上界保留。这里没有把整张四维外场按李变量重构。

## 3　真端值下的 Dirichlet 协方差

给定两端和本段全部根键，把内部的正交输运逐层去掉。比较 Gaussian 的均值可依赖原端点，每模的协方差只看 \(b,\omega\)。跨缝变量在比较律下始终独立，先用 (23) 的条件版去掉，代价由 (33) 支付。横向标量链在 \(-b,b\) 的 Dirichlet 逆矩阵正比于
\(\sinh((b+i)\omega)\sinh((b-j)\omega)\)（\(i\le j\)），这是二阶差分的解。故 \(0,w\) 的相关系数平方为
\[
                 s^2=\frac{\sinh((b-w)\omega)}{\sinh((b+w)\omega)} .
\]
高斯互信息每模恰为
\[
 -\tfrac12\log(1-e^{-2w\omega})
       +\tfrac12\log\frac{1-e^{-2(b+w)\omega}}{1+e^{-2b\omega}} .
\]
后项非正。分子来自 \(1-s^2=(1-e^{-2w\omega})(1+e^{-2b\omega})/(1-e^{-2(b+w)\omega})\)。后项绝对值至多 \(-\log(1-e^{-2b\omega})\)，按盒求和至多 \(C V b^{-3}\)。这是因为离散频率满足 \(\omega(k)\ge c|k|/r\)，按整数壳求和或用单调积分。首项给 \(\mathcal I(\infty,w)\) 加 \(O(\log r/r)\) 的密度误差。\(\mathcal I(N,w)-\mathcal I(\infty,w)=O(b^{-3})\)，因为另一臂与总周期均至少为 \(b\)。对这些有任意均值的 Gaussian 使用 (26)，再按 (33) 和 Jensen 计费，合并 (31)，得到 (28)。

最后先在有限 \(L,\beta\) 令 \(N\to\infty\)。原格连续核严格为正，首本征值简单。除去首项后，两端各留一步，用核行的有界二范数把内部算子范数收敛变成核的一致收敛。故两片密度一致收敛到时间真空的密度，互信息收敛。由 (28) 及 \(\mathcal I(\infty,w)=-d\int\log(1-e^{-2w\omega})\,d^3p/(2\pi)^3\)，缩放积分给 (29)。该段不要求把有限空间首值的次谱隙当作一致参数。
