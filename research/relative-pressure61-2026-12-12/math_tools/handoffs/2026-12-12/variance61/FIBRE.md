# 固定低模后在最小点转动面坐标

沿用 [HODGE](HODGE.md) 和 [CHART](CHART.md)。对一个实际代表 \(B\) 及 \(m^{-1}\|Y_0\|_2\le C_1\varepsilon\) 的固定低模，写
\(Y=Y_0+y,\ y\in E_1,\ U=e^Y B,\ X_Y=J_Y|_{E_1}\)。
在高模使用 \(\|y\|_{\rm h}=\|C_B y\|_2\)。下文可在 \(\|y\|_{\rm h}\le C_2\varepsilon\) 的扩大球内工作，\(C_2\) 为后面选定的固定倍数。(10) 中的小常数在所有固定倍数选定后缩小。此时
\[
       \|Y\|_4+\|F(U)\|_2\le C\varepsilon,\quad
     \|(D_U X_Y-C_B)v\|_2\le C\varepsilon\|v\|_{\rm h}
                                  \qquad(v\in E_1).                \tag{15}
\]
第一式见 CHART 第 3 节。第二式用 \((D_B-C_B)v=O(\|F(B)\|_\infty)\) 逐边、\(\|v\|_2\le m\|v\|_{\rm h}\) 及 \(D_U-D_B,\ J_Y-I\) 的局部系数上端，后两项至多付 \(C\|Y\|_4\|v\|_4\)。

## 1　压缩顶点逆的两阶界

令 \(L_U=(G_U^*G_U)^{-1}\) 为 \(W\) 上的正定矩阵，\(G_U^\dagger=L_U G_U^*\)，\(\mathsf P_U=I-G_U G_U^\dagger\)。保留 \(W\) 是在代表 \(B\) 上固定的谱空间。对顶点数组，\(\|\cdot\|_\infty\) 仍按原顶点块读，必要时先把 \(W\) 中的向量嵌入所有顶点。有
\[
 \|L_U^{1/2}\|_{2\to4}+\|G_U^\dagger\|_{2\to4}\le C,\quad
       \|L_U\|_{2\to\infty}\le C\sqrt\ell,\qquad
       \|G_U^\dagger\|_{\rm op}\le C m .                           \tag{16}
\]
确实 \(\|G_U\phi-G_B\phi\|_2\le C\varepsilon\|G_B\phi\|_2\) 由 (12) 给出，故第一和最后上端直接成立，且 \(\|L_U\|_{\rm op}\le C m^2\)。若 \(\phi\in W^\perp\)，则 \(\|A_B\phi\|_2\le m^{-1}\|\phi\|_2\)，由 (9) 得 \(\|\phi\|_4\le C m^{-1}\|\phi\|_2\)。所以 \(\|A_U|_{W^\perp}\|\le C/m\)。对 \(v=L_U f\) 有
\[
  \|P_W\Delta_U v\|_2=\|f\|_2,\qquad
  \|P_{W^\perp}\Delta_U v\|_2\le(C/m)\|G_U v\|_2\le C\|f\|_2 .
\]
这给 \(\|(\Delta_U+m^{-2})v\|_2\le C\|f\|_2\)。用 (5) 的第二阶行界得到 (16)，全程不要求 \(W\) 对 \(\Delta_U\) 不变。

## 2　最小点与旋转

在该固定低模上，取 \(y_*\) 为 \(\|F(e^{Y_0+y}B)\|_2^2\) 在半径 \(C_3\varepsilon\) 的高模球内的极小点。可取固定 \(C_3>C_1\) 保证它在内部。事实上 (15) 在 \(y=0\) 给 \(\|F\|_2\le C'\varepsilon\)，其中 \(C'\) 只依 \(C_1\)。沿直段积分 (15) 后，对边界值有
\(\|F\|_2\ge (1-C\varepsilon)C_3\varepsilon-C'\varepsilon\)。
先取 \(C_3>4C'+C_1\) 再缩小 (10) 的小常数即可。各低模分别用任一极小点，最终只取统一积分上端，故不需要极小点的联合选择。

在该点以星号表示相应物件。置
\[
      T=G_*^\dagger X_*,\qquad
      H_*=D_*(X_*-G_*T),\qquad
                 \chi=T(y-y_*),\quad \eta=y-y_* .
\]
这里 \(T\) 是到顶点数组的线性映射。由 \(G_B^*v=0\) 对 \(v\in E_1\)，
\[
        T v=G_*^\dagger (J_{Y_*}-I)v
                              +L_*(G_*-G_B)^*v .
\]
局部乘积上端和 (16) 给
\[
              \|Tv\|_\infty\le C\sqrt\ell\,\varepsilon\|v\|_4,
                          \qquad \|T\|_{\rm op}\le C m .           \tag{17}
\]
若 \(K\) 是任意到 \(E_1\) 的矩阵且 \(\|C_B K\|\le C\)，则
\[
 \|K\|_{2\to4}+\|TK\|_{2\to\infty}\le C',\quad
    \|K\|_{\rm op}\le C' m,\quad
    \|K\|_{\rm HS}+\|TK\|_{\rm HS}\le C'\sqrt N .                  \tag{18}
\]
第一项用 (12)、(17)、(10)，最后一项按每个点的固定块行二范数求和。在全扩大球 \(\|\chi\|_\infty\le C\sqrt\ell\,\varepsilon^2\le C'\varepsilon\)。

定义 \(\mathcal R_\chi\) 在每张正面上作基点处 \(\operatorname{Ad}(\exp(-\chi))\) 旋转。令
\(B_\chi=\int_0^1 e^{s\operatorname{ad}\chi}\,ds\)
逐顶点作用，有 \(\|B_\chi-I\|\le C\|\chi\|_\infty\)。由 (3) 及指数微分，
\[
 \frac{d}{dy}[\mathcal R_\chi F(U)]
             =\mathcal R_\chi D_U(X_Y-A_U B_\chi T)=:H_Y .         \tag{19}
\]
这里 \(B_\chi T\) 可离开 \(W\)，故用完整 \(A_U\)。在 \(y_*\) 恰得 \(H_*\)。由 (3)，
\(\|D_U A_U B_\chi T v\|_2\le C\|F(U)\|_2\|Tv\|_\infty\le C'\varepsilon\|v\|_{\rm h}\)。
所以 \(\|(H_Y-C_B)v\|_2\le C\varepsilon\|v\|_{\rm h}\)。在 \(y_*\) 对 \(\|F\|^2\) 微分给 \(F_*^*D_*X_*=0\)，而 \(F_*^*D_*G_*=0\) 由共轭不变性。特别 \(H_*\) 单射，且 \(F_*\) 与其像正交。

取 \(Q:\mathbb R^r\to\mathcal F\) 为到 \(\operatorname{im}H_*\) 的等距满射，其中 \(r=\dim E_1\)。定义
\[
                 q(y)=Q^*\mathcal R_\chi F(U),\qquad q(y_*)=0,
                 \quad q'(y)=Q^* H_Y .                             \tag{20}
\]
此处 \(q(y)\) 是坐标，与表示维数无关。它在扩大球单射，微分始终可逆，且逆微分 \(K=(q'(y))^{-1}\) 满足 (18)。因 \(Q^*H_*\) 是高模范数到欧氏范数误差 \(O(\varepsilon)\) 的等距同构，\(q'(y)-Q^*H_*\) 在同一对范数中仅为 \(O(\varepsilon)\)。沿直线积分即可得单射。像包含以零为中心、半径 \((C_2-C_3)\varepsilon/2\) 的球，确实用 \((Q^*H_*)^{-1}\) 的压缩迭代可在以 \(y_*\) 为中心的高模球内解出所有这些坐标。反过来，(13) 的积分域中 \(|q|\le C_4\varepsilon\)，其中 \(C_4\) 只依 \(C_1,C_3\)。所以 \(C_2\) 可以大到使逆映射在 \(2 C_4\varepsilon\) 球上都有定义。

## 3　逆映射的导数与角度

令 \(y=\Psi(q)\)，\(K=\Psi'(q)\)，\(\eta=\Psi(q)-y_*\)，\(\chi=T\eta\)。则
\[
        \|\Delta_q\Psi\|_2\le C m\sqrt N,\qquad
             \|\Delta_q(T\Psi)\|_2\le C m^2\sqrt N .              \tag{21}
\]
事实上 \(q''(y)\) 在投影 \(Q^*\) 前是以局部变量 \(Y_e,\chi_{x(p)}\) 写出的光滑函数的二阶导，每面只涉及固定数目坐标，导数有共同上端。对正交基 \(e_i\) 把 \(q''[K e_i,K e_i]\) 求和，每个投影前面块以相应 \(K,TK\) 的局部行二范数平方控制，故投影后的总范数至多 \(C\sqrt N\)。再由逆函数二阶导公式左乘 \(-K\) 或 \(-TK\) 即得。

后续还需 \(H_Y K\) 在投影外的行列式代价。置
\(R_Y=H_Y K-Q\)，则 \(Q^*R_Y=0\)，并且
\[
          \|R_Y\|_{\rm HS}^2
                    \le C(1+\|\eta\|_2^2+\|\chi\|_2^2).            \tag{22}
\]
因为 \((I-QQ^*)H_* K=0\)，只需估计 \((H_Y-H_*)K\)。由 (19)，投影前每张面的系数变化由 \(C(\sum_{e\in p}|\eta_e|+|\chi_{x(p)}|)\) 控制。乘 \(K,TK\) 的各个局部行后，用 (18) 即得。最后的常数一可省。选择旋转的理由是 (19) 在极小点还消去了 \(X_*\) 的高模顶点速度，下一页会在具体行列式商中使用这一点。
