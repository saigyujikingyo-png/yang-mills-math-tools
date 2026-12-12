# 固定原格支撑的第三条读数

仍用 [DIRECT](DIRECT.md) 的基本 \(SU(2)\) 与三等边空间。取同一顶点出发的三个基本方环半迹之和，再对立方点群平均，所得局域词记作 \(O_{\rm A}\)。这包括同一平面的四种相邻面布局。该词可测、规范不变、中心中性且立方标量，故去均值后与真空及第 73 轮的 \(\mathrm E,\mathrm T_2\) 两种表示都严格正交。由 [三种慢波的隔离](../small-numeric72/INDEX.md) 和同一簇的等变真谱投影，再下一条有资格的态恰为单重 \(\mathrm A'_1\)。现验证它确实被读到。

令 \(\kappa=(\beta V)^{-1/3}\)，\(P_{\mathrm A'}\) 为该真投影，\(f_{\rm A}=(O_{\rm A}-\mathbb E_\Omega O_{\rm A})\Omega/\sqrt{\operatorname{Var}_\Omega O_{\rm A}}\)。有
\[
 \boxed{\displaystyle
       \|P_{\mathrm A'} f_{\rm A}\|^2>0.38\,\kappa^2/V^2 .}           \tag{14}
\]
证明使用 [第 72 轮 (22)–(24)](../spatial-shape72/PLAQUETTE.md)，在分子分母同时去掉公共常数，取 \(W=I_3\)。未平均的三枚面之和的首阶快方差不大于
\(2d\,\operatorname{tr} A^2\le 27/2\)，这里 \(A\) 为该处的单色快协方差，\(d=3\)。立方平均只会降低该方差，标量真投影保持不变。用 \(q=2Q_c\)，首项分子为
\[
   |\langle w_{0'},2^{2/3}q\,w_0\rangle|^2
     =2^{4/3}\left|\tfrac16(e_{0'}-e_0)^2
                              \langle w_{0'},s\,w_0\rangle\right|^2.
\]
第一步因 \(\sum_i |[x_j,x_k]|^2=2^{2/3}q(Y)\)，第二步因
\([h,[h,s]]=-4h+12Q_c\)，常数项只对角出现。由 [本轮整数波核验](../small-numeric74/SOURCE.md) 有
\(|\langle w_{0'},q w_0\rangle|>1.4419337477309\)。取 \(2^{2/3}>1.58\)，余项沿 \(L=\beta^{o(1)}\) 一致消失，得到 (14)。下端也保证真正方差非零。

## 任意固定阶的读法

\(1.58(6.4-e_{0'})>.02\)，所以所有更高的真实能量与该条至少相隔 \(.02\kappa\)，充分大的 \(\beta\) 同时适用。记
\[
 C_\gamma(n)=\langle f_\gamma,(T_\beta/\lambda_{0,1})^n f_\gamma\rangle,\quad
 R_\gamma=\log\frac{C_\gamma(n_\beta)}{C_\gamma(n_\beta+1)},\quad
 n_\beta=\lceil(1+\log\beta)^2/\kappa\rceil .
\]
连同 [LOCAL (17)–(18)](../spatial-anisotropy73/LOCAL.md) 的两个张量通道，对三个 \(\gamma\) 都有
\[
      0\le R_\gamma-\delta_\gamma
        \le\frac{V^2}{.127\kappa^2}e^{-.02\kappa n_\beta}
                           =o_M(\beta^{-M})                         \tag{15}
\]
对每个固定 \(M\) 成立。分母是原真空态的同源方差，取对数比时自动相消。

例如，全部四阶常数可以避免事先输入二、三阶原格系数。在同一尺寸 \(L\) 置 \(Y_i=L R_\gamma(L,i^3\beta)\)，\(i=1,2,3,4\)，每次依本身的裸参数选取 \(n_{i^3\beta}\)。于是
\[
 \boxed{\quad
 \frac{4Y_1-96Y_2+324Y_3-256Y_4}{\alpha^4}-
       \frac{11\log L}{36\pi^2}\frac{Y_1}{\alpha}
                         \longrightarrow C_\gamma .\quad}           \tag{16}
\]
沿 \(L\to\infty,\ L=\beta^{o(1)}\)。前四权对 \(i^{-j}, j=1,2,3,4\) 的矩依次为 \(0,0,0,1\)，尺寸余项 \(O(L^{-2})\) 趋零，末项用 \(Y_1/\alpha\) 取代 \(\Delta e\) 的误差在乘 \(\log L\) 后仍趋零。该读法使用四个各自独立定义的原真空。它没有把不同裸耦合的态当作同一条链，亦未承诺有限样本的统计误差足以分辨这些差值。
