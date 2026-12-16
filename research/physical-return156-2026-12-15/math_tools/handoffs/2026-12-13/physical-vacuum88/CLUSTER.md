# 复平移双曲线与低能局域二次词

本页给下一页 [多尺度估计](MULTISCALE.md) 所用的三个引理。\(R\) 是总尺度，\(R\ge2\)。各级都使用同一相。所有局域积都在固定光滑原词的共同域上，允许依赖 \(R\) 的实平移平均。在固定 \(R\) 上可以先用有限和。平移生成元的谱在闭前锥，零能只有真空。

## 一　由类空读数压低二次词的低能范数

设 \(D\ge1\)，\(X\) 为局域词，\(U\ge R^{-1}\)，
\(\|X\Omega\|+\|X^\dagger\Omega\|\le C R^A\)，\(A\ge1\) 固定。假设
\[
  |\langle X\Omega,\mathcal U(y)X\Omega\rangle|
       \le C U^2\qquad(|\mathbf y|-|y^0|\ge c_0D),                \tag{H1}
\]
对 \(X^\dagger\) 也有同样界。这里 \(\mathcal U\) 表示平移。任意预先给定的小 \(\eta>0\) 都存在固定 \(\delta>0\)，使
\[
   \|\mathbf1_{[0,\delta\log R/D]}(\mathsf H)X\Omega\|
   +\|\mathbf1_{[0,\delta\log R/D]}(\mathsf H)X^\dagger\Omega\|
                     \le C_\eta R^\eta U .                     \tag{H2}
\]
常数只用 (H1) 的固定几何、固定幂和 \(\eta\)。

证明。取 \(T\) 充分大但固定，\(d>c_0 e^T\)。在 \(0\le\Im z\le\pi\) 考虑
\[
 f(z)=\big\langle X\Omega,\mathcal U\big(
             dD(\sinh z,\cosh z,0,0)\big) X\Omega\big\rangle .
\]
复平移的虚部为
\(dD\sin(\Im z)(\cosh(\Re z),\sinh(\Re z),0,0)\)，
朝未来。因而内域全纯，闭带连续，模至多 \(C R^{2A}\)。在 \(|\Re z|\le T\) 的两条水平边，(H1) 给 \(C U^2\)。对
\(\exp[-\lambda(z-i\pi/2)^2]f(z)\)
在该矩形使用最大模。取
\(\lambda=2(A+1)\log R/T^2\)，
竖边额外的 \(e^{-\lambda T^2}\) 把 \(C R^{2A}\) 降至 \(C R^{-2}\le C U^2\)。于是
\[
       \|e^{-dD\mathsf H/2}X\Omega\|^2
               = f(i\pi/2)\le C U^2 R^{(A+1)\pi^2/(2T^2)} .
\]
先令 \(T\) 足够大，使幂小于 \(\eta\)，再取 \(d\delta<\eta\)。这就给 (H2)，伴随同算。只有平移谱的解析延拓，没有对 \(X\) 作虚 boost。

最常用的情形为 \(X=C_1 C_2\)，其中两个对称词的中心距至多 \(O(D)\)。若来自两个相隔 \(c_0 D\) 的区域的任意一个词和另一区域的一个词满足
\(\|C_i\,\alpha_y(C_j)\Omega\|\le C U\)，
则 (H1) 成立。展开四点配对，跨区域词可交换，将其排成每侧各含一个原词和一个平移词的内积，再用 Cauchy–Schwarz。它们自己域内的相对次序不必交换。即使 \(C_1,C_2\) 不类空，这一步也有效。

## 二　带能量上端的横向估计

仍设 \(X\) 或 \(X^\dagger\) 的完整范数至多 \(C R^A\)，其局域支撑半径至多 \(C D,\ 1\le D\le R\)。若对某个 \(u>0\)
\[
    1\le uD\le R^{2\eta},\qquad
    \|\mathbf1_{[0,2u]}(\mathsf H)X\Omega\|
      +\|\mathbf1_{[0,2u]}(\mathsf H)X^\dagger\Omega\|
                    \le C R^\eta U,                             \tag{H3}
\]
则对 \(R^{-2}\le h\le u\)，
\[
   \|\mathbf1_{\{0<E\le u,\ |p_\perp|\le h\}}X\Omega\|
                   \le C R^{5\eta} U\,D h.                     \tag{H4}
\]
可把横向二面选为任意固定方向。对能带 \(0<E\le h\) 也有同式。

证明。令 \(D'=DR^\eta\)，取实偶非负 Schwartz 函数 \(\phi\)，积分一，逆变换光滑紧支撑，零附近严格正。可取紧光滑函数的 Fourier 模平方再归一化。作共同时间平移平均，使得在真空向量上乘
\[
          m(E)=\int_{-3u/2}^{3u/2}D'\phi(D'(E-v))\,dv .
\]
它在 \(|E|\le u\) 有固定正下界，实轴上至多一，在 \(|E|\ge2u\) 至多 \(C_j (D'u)^{-j}\) 对所有固定 \(j\) 成立。时间测试实偶、支撑半径 \(O(D')\)。所得新词 \(Y\) 和伴随词的真空范数至多 \(C R^\eta U\)，因为 \(D'u\ge R^\eta\) 并可取 \(j\) 足够大。此步只在真空向量上用时间乘子，无需给原词额外算子界。

现在对 \(Y\) 在 \(0<E\le u\) 分二倍带，用 [TRANSVERSE (T5)](TRANSVERSE.md)。低于 \(h\) 的带求几何和，介于 \(h\) 和 \(u\) 间的带用
\(\sum(1+D'u_j)\lesssim1+\log(u/h)+D'u\)，
得到
\[
   \nu_Y\{0<E\le u,\ |p_\perp|\le h\}
          \le C R^{2\eta} U^2 (D'h)^2
                              \bigl(1+\log(u/h)+D'u\bigr).
\]
\(D'u\le R^{3\eta}\)，且 \(h\ge R^{-2}\)。用 \(m\) 的低端正下界即可得 (H4)，幂数留了裕量。

## 三　实时间缝隙的谱截断

令 \(X,Y\) 为两个局域词，在共同时间相对平移 \(|t|\le r,\ 1\le r\le C R\) 内两者一直类空。设各词及其伴随的真空范数至多 \(C R^A\)。令 \(P_h=\mathbf1_{(0,h]}(\mathsf H)\)。对任意固定 \(J>0\)，可选只依赖于 \(A,J\) 的 \(c_1\)，使 \(h=c_1\log R/r\) 时
\[
 \begin{split}
 |\omega(XY)-\omega(X)\omega(Y)|
 \ \le C\big(&\|P_h X^\dagger\Omega\|\,\|P_h Y\Omega\|\\
             &+\|P_h Y^\dagger\Omega\|\,\|P_h X\Omega\|\big)
                   + C_J R^{-J}.
 \end{split}                                                     \tag{H5}
\]
此式对随 \(R\) 变化的词只需固定的范数多项式上界。

为证，分别在 \(f(t)=\omega(X\alpha_{te_0}Y)\) 与 \(g(t)=\omega(\alpha_{te_0}Y X)\) 中减去真空乘积。两者的频率符号相反，均无零原子，且在 \([-r,r]\) 上相同。对 \(f-g\) 作用截在此区间的奇核
\[
      \frac{1}{i\pi}\frac{e^{-L(t/r)^2}}t,\qquad
                    L=(J+2A+4)\log R .
\]
按主值取，符号选使 \(e^{iEt}\) 的乘子趋向 \(+1\) 于正高频。未截断的乘子是
\(\operatorname{erf}(rE/(2\sqrt L))\)，对 \(E\) 微分作一次高斯积分并用零点即可验证。截断误差至多 \(C e^{-L}\)。选 \(c_1\) 充分大，使正负高频 \(|E|\ge h\) 对各自符号的偏差至多 \(C R^{-J-2A-2}\)。低端偏差一致有界。由奇核配对为零及 \(f(0)=g(0)\)，得到 (H5)。主值极限可先去掉零附近的小对称区间，正弦积分乘子一致有界，再用谱测度总变差。也可先在固定 \(R\) 的光滑向量上直接分部处理。

**一个常用推论。** 若 \(X\) 和 \(Y\) 分别位于半径 \(C D\) 的两处，空间中心距 \(\rho\)，两中心等时，\(\rho\ge c_2D\) 且 \(c_2\) 足够大，各自都满足 (H1)。若同时对这些位置有粗界 \(|\omega(XY)|\le C U^2\)，则
\[
   |\omega(XY)-\omega(X)\omega(Y)|
          \le C R^{12\eta} U^2(D/\rho)^2 + C_J R^{-J}.
 \tag{H6}
\]
当 \(\rho\le D R^{2\eta}\) 时，由粗界和 (H2) 控制真空均值即够。当 \(\rho>D R^{2\eta}\) 时，取 \(r\) 为 \(\rho\) 的固定小倍数，取 \(u=1/D\)，由 (H2) 得充分大的 \(R\) 上 (H3)。此时 \(h=c_1\log R/r\le u\)。应用 (H4)、(H5)，把 \(\log^2 R\) 用 \(R^{2\eta}\) 吸收即得。实际使用中 \(\rho=O(R)\)。
