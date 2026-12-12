# 在同一插值律中消去奇次主项

沿用 [MOMENTS](MOMENTS.md)、[TAYLOR](TAYLOR.md)。在 [MULTISCALE (63)](MULTISCALE.md) 下本页将 [STEIN (31)](STEIN.md) 加强为
\[
 \boxed{\quad
    \log\int_\Omega e^F d\gamma
        =\tau^2 E_\gamma(U+\tfrac12 P^2)
                          + O_a(N\ell^3\tau^4+\beta^{-2}).
 \quad}                                                            \tag{82}
\]
\(P\) 为三次式，\(U\) 由二、四次项组成。特别 \(N/\beta\) 允许增长到接近 \(\beta\)。本页的所有梯度、Laplacian 均在 \(\xi\) 欧氏坐标上取。

## 1　固定次数的积分分部

对平移不变的齐次 \(j\) 次多项式 \(D\)，由 Euler 恒等式及 (70) 的截断，有
\[
         j E_s D= E_s\Delta D+
               s\tau E_s\langle\nabla D,Y\rangle+O(\beta^{-10}).
                                                                    \tag{83}
\]
下文使用的多项式均由固定次有界局部系数及 (10)、(15) 的矩阵构成，有限次缩并后在球及其固定倍扩大上仍只有多项式大小。故该误差统一适用。若 \(D\) 为不变线性式则为零。若为三次，\(\Delta D=0\)。若为五次，\(\Delta D\) 是这样的三次式。于是奇次 \(D\) 在三次和五次时，有
\[
   |E_s D|\le C\tau\left(E_s|\langle\nabla D,Y\rangle|
                +E_s|\langle\nabla\Delta D,Y\rangle|\right)
                     +O(\beta^{-10}).
\]
特别由 (78)，\(|E_s B|\le C\tau N\ell^2+O(\beta^{-10})\)。这里不能因 \(D\) 为奇次就断言其在 \(\mu_s\) 下均值为零。

## 2　需要比较的偶次项

记 \(\mathcal D\) 为下列有限种不变多项式，允许固定系数线性组合。

* \(U\) 的四次局部项 \(U_4=-V_{b,4}(Z)\)。
* \(U_2=J_{b,2}(Z)\)、\(\Delta U_4\)、\(\operatorname{Tr}H^2\) 这三种二次式。
* \(A=|g_1|^2\)。

二次式写作 \(\langle Z,L_0 Z\rangle\)，其中 \(\|L_0\|\le C\ell\)。第一种二次式由 (28)，第二种由局部协方差，第三种由 (71) 对 \(H_Z\) 的 Hilbert–Schmidt 范数界。对所有 \(D\in\mathcal D\)，有
\[
                          E_s|\nabla D|^2\le C N\ell^3 .            \tag{84}
\]
因为梯度的均值为零，按 (35) 控制 Hessian 平方和即可。对二次式用 (72)，对 \(U_4\) 用 (71) 且局部权为 \(C|Z|^2\)。对 \(A\) 直接用 (75)、(76)。

关键的奇次式为 \(C_D=\langle\nabla D,g_1\rangle\)。下面证明
\[
      E_s|\langle\nabla C_D,Y\rangle|
         + E_s|\langle\nabla\Delta C_D,Y\rangle|\le C N\ell^3
         \qquad (D\in\mathcal D).                                  \tag{85}
\]
先按各自齐次项处理。一次微分给
\[
          \langle\nabla C_D,Y\rangle
            =\langle D''g_1,Y\rangle+\langle\nabla D,H Y\rangle .
\]
第二项由 (84)、(75) 直接得到。第一项分三类。

1. 二次式的贡献至多 \(C\ell\,\|W\|_2\|V\|_2\)。由 (75) 合格。
2. \(U_4\) 的 Hessian 是 \(R^*L_0 R\)，其中 \(L_0\) 的局部系数至多相邻 \(C|Z|^2\) 之和。故待估的是 \(\langle L_0 W,V\rangle\)。由 Cauchy、单点八次矩及 (75) 的 \(W\) 四次矩，
\(E_s\|L_0 W\|_2^2\le C N\ell\)。再用 \(V\) 二次矩即可。
3. \(A''=2H^2+2H_W\)，第一部分是 \(2\langle H g_1,H Y\rangle\)，第二部分由 \(C\|W\|_4^2\|V\|_2\) 控制，均用 (75)。

再看 \(\Delta C_D\)。由 \(\Delta P=0\)，有
\[
            \Delta C_D=\langle\nabla\Delta D,g_1\rangle+
                                    2\operatorname{Tr}(D''H).
\]
第一项已由前一段处理，因为 \(\Delta D\) 为常值或第 2 节中的二次式。二次 \(D\) 的第二项是不变线性式，自动为零。对 \(U_4\)，迹中为两个局部 Hessian 系数通过两份 \(K\) 收缩。第一个系数对 \(Z\) 二次，另一个一次。沿 \(Y\) 微分时任一 \(Z\) 换为 \(V\)。每对边位置 \(x,z\) 的系数乘积由 \(C(1+r(x,z))^{-4}\) 乘相邻的两份 \(|Z|\) 和一份 \(|V|\) 控制，这里的 \(r\) 为四维周期距离。对剩下的两份 \(|Z|\) 先按四次矩，在含 \(|V|\) 的位置按二次矩用 Cauchy，按位移求和只付 \(C\ell\)。再对该位置求和用
\(\sum_x(E_s|V_x|^2)^{1/2}\le C\sqrt{N E_s\|V\|_2^2}\)，故总计至多 \(C N\ell^{3/2}\)。

对 \(A\)，在当前点将 \(Y\) 看作给定方向，不对 \(Y\) 本身求导。精确地
\[
 \partial_Y\operatorname{Tr}(A''H)
    =6\operatorname{Tr}(H^2 H_V)+
       2\operatorname{Tr}(H_{R H Y}H)+2\operatorname{Tr}(H_W H_V).
\]
第一和最后两份乘积由 (71)、(73)、(75) 及迹 Cauchy 控制。具体地，
\(E_s\|H^2\|_{\rm HS}^2\le C N\ell\)，
\(E_s\|H_V\|_{\rm HS}^2+E_s\|H_W\|_{\rm HS}^2\le C N\ell^2\)。
中间一份连同系数二恰为
\(\langle\nabla\operatorname{Tr}H^2,H Y\rangle\)，用 (84)、(75)。此处没有把 \(R H Y\) 的最坏二范数代进去。由此得 (85)。

## 3　回到高斯主项

对每个齐次的 \(D\in\mathcal D\)，\(C_D\) 为不变三次或五次式。由 (83)、(85)，
\[
   |E_s C_D|\le C\tau N\ell^3+O(\beta^{-10}).
\]
代回 (83) 的偶次式时，先用 (84)、(75)，
\[
     |E_s\langle\nabla D,Y-g_1\rangle|
                       \le C\tau N\ell^2 .
\]
因此
\[
      j E_s D=E_s\Delta D+O(\tau^2 N\ell^3+\beta^{-10}).
\]
二次式的 \(\Delta D\) 为常量，四次式的 \(\Delta D\) 为已列出的二次式。对这两档分别与完整高斯的 \(j E_\gamma D=E_\gamma\Delta D\) 比较，得到
\[
    |E_s U-E_\gamma U|+|E_s A-E_\gamma A|
                         \le C(\tau^2 N\ell^3+\beta^{-10}).        \tag{86}
\]

最后用 (83) 于 \(P\)，由 (78) 的方向微分项及 \(\Delta P=0\)，
\[
 \begin{split}
  3 E_s P
     &=s E_s\langle\nabla P,\nabla F\rangle+O(\beta^{-10})\\
     &=s\tau E_s A+s\tau^2 E_s C_U+
                            O(\tau^3 N\ell^2+\beta^{-10})\\
     &=s\tau E_\gamma A+O(\tau^3 N\ell^3+\beta^{-10}).
 \end{split}                                                       \tag{87}
\]
\(E_\gamma A=3 E_\gamma P^2\) 由 Gaussian 分部积分。结合 (78) 的函数余项、(86)、(87) 及 \(B\) 的奇次上端可得
\[
        E_s F=\tau^2(E_\gamma U+s E_\gamma P^2)
                            +O(\tau^4 N\ell^3+\beta^{-10}) .
\]
将对数积分的 \(s\) 导数从零积到一，用 (70) 给出的
\(\log\gamma(\Omega)=O(\beta^{-10})\)，即证 (82)。这个估计在 \(\tau m\) 很小而 \(\tau m^2\) 很大时仍适用。

