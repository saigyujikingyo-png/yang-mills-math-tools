# 实际曲率的体积商和高斯积分

沿用 [FIBRE](FIBRE.md)。令 \(X=X_Y,\ G=G_U,\ D=D_U,\ A=A_U,\ L=(G^*G)^{-1}\)，\(Y=Y_0+y,\ U=e^Y B\)。为避免混用，下文 \(\|\cdot\|_{\mathfrak S_1}\) 表示矩阵奇异值之和，其余下标 1、2、4 用于数组计数范数。令 \(K=(q'(y))^{-1}\)，\(\eta=y-y_*,\ \chi=T\eta\)，\(u=\|\eta\|_2^2+\|\chi\|_2^2\)，\(\nu=m^{-4}\)。在第 (20) 式使用的球内证明
\[
 \boxed{\qquad
   |\det M(Y)|\,|\det K|
    \le (2m)^C(\det{}'\Delta)^{-g}\exp(Cu).
       \qquad}                                                     \tag{23}
\]
关键是先把顶点方向与场方向的体积放在同一实际连接 \(U\) 上比较。所有微分仍用原始链接的左乘坐标。

## 1　投影的修正只按距离极小点的变化付费

令 \(P=I-GG^\dagger\) 为高模顶点像的正交补投影。由 (3)、(16)，
\[
   \|DG L^{1/2}\|_{\rm HS}\le C\|F\|_2,\qquad
   \|DG L\|_{\rm HS}\le C\sqrt\ell\,\|F\|_2\le C .                  \tag{24}
\]
每个面块仅取一个基点上的顶点数组与 \(F_p\) 的交换子。固定块维数，故相应的 \(2\to\infty\) 算子界可逐行平方求和。

以 (19) 的旋转记
\[
       Z=\mathcal R_\chi D P X K-H_Y K
            =\mathcal R_\chi D A(B_\chi T-G^\dagger X)K .
\]
其中 \(G^\dagger X\) 嵌入完整顶点空间。则
\[
                    \|Z\|_{\mathfrak S_1}
                         \le C(\|\eta\|_2+\|\chi\|_2).             \tag{25}
\]
先看 \((B_\chi-I)T\)。按 (3)，每个面块经 \(DA\) 后的行二范数至多 \(C|F_p||\chi_{x(p)}|\)，由 (18) 中 \(TK\) 的行界。把每一行作为秩一矩阵相加，其核范数至多 \(C\|F\|_2\|\chi\|_2\)。

其余部分用 \(T=G_*^\dagger X_*\)。有精确分解
\[
 G^\dagger X-T=
        G^\dagger\big[X-X_*-(G-G_*)T\big]
        + L(G-G_*)^*(X_*-G_*T).
\]
因 \(G_*^*(X_*-G_*T)=0\)，展开即可。第一项方括号乘 \(K\) 的 Hilbert–Schmidt 范数至多 \(C\|\eta\|_2\)。这是由于各局部系数变化只付 \(C|\eta_e|\)，而 \(K,TK\) 有 (18) 的行上端。类似地，\((G-G_*)^*(X_*-G_*T)K\) 的 Hilbert–Schmidt 范数至多 \(C\|\eta\|_2\)，先用完整顶点坐标计算再投至 \(W\)。由
\(G^\dagger=L^{1/2}(G L^{1/2})^*\)，括号中为等距映射，把前后两部分分别用 (24) 的第一、二项和 Schatten Cauchy，即得 (25)。若面坐标不作 (19) 的旋转，通常会另留 \(DG T K\)，上述论证没有把它单独估小。

## 2　分块行列式

置
\[
          \mathcal L=D^*D+G G^*+\nu I .
\]
由 (7)，\(\det\mathcal L\ge(2m)^{-C}\det(\Delta_U+\nu I)^4\)。在 \(M(Y)\) 中将末块列 \(X\) 换成 \(P X K\)，所得方阵 \(\widehat M\) 的绝对行列式恰是 \(|\det M(Y)|\,|\det K|\)，因为 \(I-P\) 的像在第一组列中。对正定 Gram 矩阵 \(\widehat M^*\mathcal L\widehat M\) 分三块用 Schur 补上端。

第一块有
\[
 \begin{split}
   G^*\mathcal L G&=(G^*G)^2+\nu G^*G+(DG)^*DG,\\
   \det(G^*\mathcal L G)
      &\le\det(G^*G)^2
                    \exp\big(\nu\operatorname{Tr}L+\|DG L\|_{\rm HS}^2\big)\\
      &\le (2m)^C \det(\Delta_U+\nu I)^2 .
 \end{split}
\]
这里 \(\operatorname{Tr}L\le C N\) 由 (16)，并用 \(\nu N\le C\) 和 (24)。\(G^*G\) 是 \(\Delta_U\) 的固定余维压缩，补上 \(\nu I\) 再按本征值交错，最多额外付 \(\nu^{-\operatorname{codim} W}\) 的因子。第二组 \(J_Y|_{E_0}\) 的列数有界，算子范数和 \(\|\mathcal L\|\) 均有共同上端，故只付常数。

第三组满足 \(G^*P X K=0\)，用 (22)、(25) 有
\[
             \mathcal R_\chi D P X K=Q+R_Y+Z,\qquad Q^*R_Y=0 .
\]
所以
\[
 \begin{split}
 \log\det((P X K)^* \mathcal L(P X K))
    &\le 2\|Z\|_{\mathfrak S_1}+\|R_Y+Z\|_{\rm HS}^2
                       +\nu\|P X K\|_{\rm HS}^2\\
    &\le C(1+u).
 \end{split}
\]
第一式是 \(\log\det A\le\operatorname{Tr}(A-I)\)，交叉项对 \(R_Y\) 精确为零，对 \(Z\) 用 \(\|Q\|=1\)。由 (18) 最后一项至多 \(C\nu N\)。三块相乘再除以 \(\det\mathcal L\)，开平方得
\[
       |\det \widehat M|\le
                   (2m)^C\det(\Delta_U+\nu I)^{-1} e^{Cu}.
\]
由 (6) 的闭路比较，\(\det(\Delta_U+\nu I)\ge(\nu\det{}'\Delta)^g\)。这即是 (23)。

## 3　在球内吸收角度平方

在 (20) 后选取的球中，\(\eta,\chi\) 是欧氏坐标 \(q\) 的光滑函数，零点二者都为零。对任何事先固定的 \(C_5>0\)，在 (10) 的小常数足够小时，
\[
  \int_{|q|\le C_4\varepsilon}
       \exp\big(C_5 u(q)-\beta |q|^2/2\big)\,dq
                         \le e^{C N/\beta}(2\pi/\beta)^{r/2}.       \tag{26}
\]
这项积分的正维数 \(r=3gN+O(1)\)，没有把高维球当成固定维球。写 \(w=(\eta,\chi)\)，由 (18)、(21) 有
\[
   \|\nabla_q w\|_{\rm op}\le C m^2,\quad
    \|\nabla_q w\|_{\rm HS}\le C\sqrt N,\quad
                 \|\Delta_q w\|_2\le C m^2\sqrt N .
\]
故
\[
   |\nabla_q u|^2\le C m^4 u,\qquad
   |\nabla_q u|\le C m^4 |q|,\qquad
                \Delta_q u\le C(N+m^4 u).
\]
设 \(\alpha(s)=2C_5 e^{-C_6 m^4 s}\)，
\(f_s(q)=e^{\alpha(s)u(q)}\)，\(0\le s\le1/\beta\)。取 \(C_6\) 足够大，吸收上述两项中 \(m^4 u\) 的系数，可得
\[
             (\partial_s+\tfrac12\Delta_q) f_s\le C N f_s .
\]
且可取 \(m^4/\beta\) 足够小使 \(\alpha(1/\beta)\ge C_5\)。

记 \(p_s\) 为协方差 \(sI_r\) 的中心高斯密度，在固定球内对 \(\int p_s f_s\) 微分。由热方程和 Green 公式，除上述内部项外的边界项为
\[
      \frac12\int_{\partial{\rm 球}}
             p_s f_s\left[-|q|/s-\alpha(s)\partial_{\rm 外法}u\right].
\]
由 \(|\nabla_q u|\le C m^4|q|\)，在全部 \(s\le1/\beta\) 该项非正。初值是 \(f_0(0)=1\)，对每个固定有限格先送 \(s\downarrow0\) 即得。积分微分不等式给 (26)，不要求逆函数在球外延拓。

## 4　原配分函数的上端

由 (14) 在好场上积分 \(e^{-\beta\sum s(P)}\)。好场概率至少一半，故将该积分乘二即可上控全配分。若在 (14) 的右侧放开好场条件，在 (13) 的域上仍有 \(\|F\|_2\le C\varepsilon\)，但这并不直接保证 \( \beta\sum |F|^4=O(1)\)。因此在 (14) 的被积函数中保留好场指标。其规范不变，左边未变。此时按 \(|F_p|\le C d\) 及 \(\|F\|_2\le C m^2d\) 有
\[
 \beta \sum_p s(P_p)
       \ge\tfrac\beta2\|F\|_2^2-C\beta m^4 d^4
       \ge\tfrac\beta2 |q(y)|^2-C\log(2+\beta).
\]
最后一步用 \(d^2=A^2\log(2+\beta)/\beta\) 及 (10)，并使用 (20) 的正交投影收缩。到这一步才可放心放开好场指标。

对各个固定低模，按 (20) 将 \(y\) 积分换成 \(q\) 积分。由 (23)、(26) 的上端，(14) 右边的高模积分至多
\[
    (2+\beta)^C(\det{}'\Delta)^{-g}(2\pi/\beta)^{r/2}.
\]
低模只有固定维数，积分域半径至多 \(C m\varepsilon\)，其体积、代表数和余纤维费用均只付 \((2+\beta)^C\)。由 \(r=3g N+O(1)\) 和 (6)，记 \(a_G=\log j_G+\tfrac g2\log(2\pi)\)，最终得到
\[
 \boxed{\quad
    \log Z^{\rm raw}_\beta(l_1,l_2,l_3,l_4)
          \le N[3a_G-\tfrac{3g}{2}\log\beta-g I_\infty]
                                           + C\log(2+\beta).
       \quad}                                                       \tag{27}
\]
所有固定倍数的域都在选定 \(C_5,C_6\) 和 (10) 的小常数之前安排。特别地，扩大球只依赖原几何常数，不受 \(\beta\) 变化。
