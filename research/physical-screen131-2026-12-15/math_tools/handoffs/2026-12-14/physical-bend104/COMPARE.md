# 对整个二次读数作高斯替代

采用 [FRAME](FRAME.md) 及 [FILTER](FILTER.md) 的记号。以下的高斯比较只针对已经截到距离 \(R\) 的一个线性表，保留全部原路和方向。

## 1　原格分部积分

给一根确定的正边及一色，二者合记为 \(i\)。写 \(\eta_i=g_R*\delta_i\)，\(z_i=d\eta_i\)。则 \(A_i=\langle z_i,B\rangle\) **恰为旋度配对**。记
\[
                   C_{ij}=\langle z_i,z_j\rangle .
\]
令 \(G\) 是与原场及 \(\zeta\) 独立的中心高斯，协方差为这个全矩阵，可以奇异。
有 \(\|\eta_i\|_1\le CR^2,\|\eta_i\|_\infty\le C,\|z_i\|_1\le CR\)。在 [FILTER (7)](FILTER.md) 的证明中现在 \(M=O(R)\)，故
\[
 \begin{split}
   D_{\eta_i}(\beta S)&=A_i+E_i,\qquad \sup_i\|E_i\|_p\le C_p\epsilon R^3,\\
   D_{\eta_i} A_j&=C_{ij}+E_{ij},
                         \qquad\sup_{i,j}\|E_{ij}\|_p\le C_p\epsilon R^2.
 \end{split}                                                       \tag{18}
\]
每次导数都取在全原场。\(A\) 直接使用面投影与树搬运，不使用边对数或不光滑选支。故可对任意下述光滑复测试作积分分部。

取 \(a(t)=\sqrt t A+\sqrt{1-t}G,\ 0<t<1\)。令 \(F(a)\) 还可读独立的 \(\zeta\)。微分后分别对原场及 \(G\) 分部得
\[
 \frac{d}{dt} E F(a(t))
   =-\frac1{2\sqrt t}\sum_i E[E_i\partial_i F(a(t))]
         +\frac12\sum_{ij} E[E_{ij}\partial^2_{ij}F(a(t))].        \tag{19}
\]
有限维，各项由固定阶矩控制。核 \(C\) 精确消去。右边有 \(t^{-1/2}\) 的系数，与 \(R\) 无关，可直接积分到端点。

## 2　整表

令 \(W(a)\) 是 [FRAME (17)](FRAME.md) 右侧用 \(a\) 替代 \(A\) 以后，任取固定有限个项的固定线性组合，纵向参数可不同。由 (15)、(18) 及高斯项的矩，\(a_i(t)\) 和 \(B'_i\) 的固定阶矩一致有界。每个二次项的两个位置相距至多常数。于是
\[
    \|W(a(t))\|_p\le C_p R^2,\qquad
    \sum_i\|\partial_i W\|_p+\sum_{ij}|\partial_{ij}^2 W|\le C_p R^2 .
\]
对 \(F=W,W^2,\exp(i b W)\)，其中 \(|b|\le b_0\) 固定，乘积法则和 Hölder 给
\(\sum_i\|\partial_i F\|_2+\sum_{ij}\|\partial^2_{ij}F\|_2\le C_{b_0}R^4\)。
特别是导数乘积按两列之积算，不能只计邻近边。由 (19)
\[
         |E F(A)-E F(G)|\le C_{b_0}\epsilon R^7=O(R^{-1}).         \tag{20}
\]
这足够作二阶矩及特征函数极限，无需 \(O(R^4)\) 维 Wasserstein 距离也很小。
给定增长宽度的原场在本段始终是同一份。累积乘积的先后次序和三胞恒等式已经在 (6)、(17) 支付。
