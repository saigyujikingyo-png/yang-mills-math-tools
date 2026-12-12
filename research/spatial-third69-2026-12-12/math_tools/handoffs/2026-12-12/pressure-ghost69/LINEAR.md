# 一阶规范算子的左右 Gaussian 方差

固定四维周期格与 [FOURIER (8)–(16)](../variance62/FOURIER.md) 的一张扭转图 \(a\)。长度 \(l_i\in[c m,Cm]\)，\(N=\prod_i l_i\)，\(c,C\) 固定，\(m\to\infty\)。低模 \(b_i\) 在共同中心化子 Lie 代数内，\(m\max_i|b_i|\le d_a\) 足够小。也可取 [ASPECT (A2)–(A4)](../spatial-pressure68/ASPECT.md) 中固定长宽比和固定小曲率的低模，所用逐频常数允许依赖形状范围和固定图。记 \(\ell=\log(2m)\)，计数范数不按体积归一。以下均在标准 Gaussian \(\xi\in E\) 下求积。矩阵范数无下标时为算子范数，\(\|X\|_{L^p_\gamma}\) 对向量或矩阵先取其注明的范数再取概率 \(p\) 次矩开根。

令 \(R=\iota_E D_b^{-1/2}\)，\(Z=R\xi\)，\(K=RR^*\)，\(G_0=(I-T_i)_i\)，\(B_i=e^{\operatorname{ad} b_i}\)，\(G_b=(I-B_iT_i)_i\)，\(H=(G_0^*G_b)^{-1}G_0^*\)，\(\Lambda=(G_0^*G_0)^{1/2}\) 作用于去常值的顶点空间 \(W\)。\(E\) 为无常值且无散度的边空间。将
\[
 U(X)=J_X^{-1}\mathcal A_{e^X e^b}|_W-G_b,\qquad
 L(X)=\Lambda H U(X)\Lambda^{-1}
\]
按 \(X\) 的齐次次数记 \(U_j,L_j\)。\(J_X\) 是逐边将指数微分右平移回单位元的算子。写 \(A_X\) 为逐边 \(\operatorname{ad}X_e\)，\(D_+=(I+B_i T_i)_i\)。由
\(J_X=(e^{A_X}-I)/A_X\) 的幂级数，有
\[
 U_1(X)=-\tfrac12 A_X D_+,\quad
 U_2(X)=\tfrac1{12} A_X^2G_b,\quad U_3=0,\quad
 U_4(X)=-\tfrac1{720}A_X^4G_b .                                    \tag{G1}
\]
确实 \(A/(e^A-I)=1-A/2+A^2/12-A^4/720+O(A^6)\)，乘 \(e^A\) 后只把线性项变号。\(A_X\) 为实斜对称，故边 Haar 对数的二次和四次项分别是 \(\operatorname{Tr} A_X^2/24\) 和 \(-\operatorname{Tr} A_X^4/2880\)，奇次均为零。这里先作解析延拓至零，公式没有要求 \(\operatorname{ad}X_e\) 可逆。

## 1　无散度让两端都只付一个对数

写 \(M=L_1(Z)\)。有
\[
        E MM^*\preceq C_a\ell I,\qquad
        E M^*M\preceq C_a\ell I,\qquad
        \big\|\,\|M\|\,\big\|_{L^p_\gamma}\le C_{a,p}\ell             \tag{G2}
\]
对每个固定 \(p\ge2\)。首两个上界在顶点 \(W\) 上给出。

以 \(\kappa_p^2=\sum_i|1-e^{\mathrm i p_i}|^2\)，\(d_i(p)=1-e^{\mathrm i p_i}\)。暂用 \(p,q,r\) 指动量。固定输出 \(p\) 输入 \(q\)，乘法项用 \(r=p-q\pmod{2\pi}\)。仅考虑三者都存在且非零的情形。每个频率块已包含该联合扭转颜色的全部重数，维数由群控制。三个块的字符不相容时该项为零。对输入向量 \(\phi_q\)，(G1) 给
\[
 (G_0^* U_1(Z))_{p q}\phi_q
  =-\frac1{2\sqrt N}
       \sum_i\overline{d_i(p)}
         [Z_i(r),(I+e^{\mathrm i q_i}B_i)\phi_q].
\]
直接估计给 \(C N^{-1/2}\kappa_p |Z(r)|\,|\phi_q|\)。另可减去恒为零的
\(\sum_i 2\overline{d_i(r)}[Z_i(r),\phi_q]\)，因为 \(G_0^* Z=0\)。利用
\[
 |d_i(p)-d_i(r)|=|d_i(q)|,\qquad
 \|e^{\mathrm i q_i}B_i-I\|\le C_a(\kappa_q+m^{-1})\le C'_a\kappa_q
\]
得到同一上端中把 \(\kappa_p\) 换成 \(\kappa_q\)。左乘 \(\Lambda(G_0^*G_b)^{-1}\) 付 \(C_a/\kappa_p\)，右乘 \(\Lambda^{-1}\) 付 \(1/\kappa_q\)。由 \(E|Z(r)|^2\le C_a/\kappa_r^2\)，
\[
              E\|M_{p q}\|_{\rm HS}^2
            \le\frac{C_a}{N\kappa_{p-q}^2\max(\kappa_p,\kappa_q)^2}.
                                                                    \tag{G3}
\]
左右方差与扭转平移对易，故按动量分块。固定 \(p\) 时在右端取 \(\kappa_q\) 作下端，求和按 Cauchy 用两份 \(\sum\kappa^{-4}\le C_a N\ell\)。固定 \(q\) 时取 \(\kappa_p\)，相同。这里 \(r\) 在相应颜色的移位网格内取值，每一额外颜色选择只增加固定倍数。这样得到 (G2) 前两式。若把 \(Z\) 换成一般无约束边 Gaussian，第二种减零的做法未必成立。

实正交基上写
\(\mathcal M=\begin{pmatrix}0&M\\M^*&0\end{pmatrix}=\sum_i \xi_i C_i\)。
\(\sum_i C_i^2=E\mathcal M^2\preceq C_a\ell I\)。对整数 \(h\ge1\)，Gaussian 分部积分给
\[
 E\operatorname{Tr}\mathcal M^{2h}
   =\sum_{j=0}^{2h-2}\sum_i E\operatorname{Tr}
                (C_i\mathcal M^j C_i\mathcal M^{2h-2-j})
   \le (2h-1)C_a\ell E\operatorname{Tr}\mathcal M^{2h-2}.
\]
\(h>1\) 时在 \(\mathcal M\) 的本征基取绝对值，对两个幂按 \(j/(2h-2)\) 与其补权作算术几何均值，再用 \(C_i\) 对称。\(h=1\) 直接由方差。迭代取 \(h=\lceil p+\log(2N)\rceil\)，矩阵维数 \(O(N)\) 的 \(1/(2h)\) 次幂有界，得 (G2) 最后一式。这里无须 \(M\) 正规。

## 2　试分布下的实际算子

取 [ORDER](../spatial-third69/ORDER.md) 的速度 \(v(\xi)\)，允许 [OUTPUT](../spatial-pressure68/OUTPUT.md) 原来的并列平分。令
\[
    Y=Rv,\qquad y=\tau Z+\tau^2 Y,\qquad
    \tau=\beta^{-1/2},\quad m\tau\le c_0.
\]
将所有含实际解析函数 \(L(y)\) 的估计限制在
\[
         \mathcal U=\{\|y\|_4<\delta_a,\ \tau\|Dv(\xi)\|<1/2\}
\]
上，\(\delta_a\) 固定足够小，使 \(\|L(y)\|\le1/2\)。在该域上
\[
 \begin{split}
  \big\|1_{\mathcal U}\|L(y)\|\big\|_{L^p_\gamma}
                +\big\|\,\|\tau M\|\,\big\|_{L^p_\gamma}
        &\le C_{a,p}\tau\ell,\\
  \big\|1_{\mathcal U}\|L(y)-\tau M\|_{\rm HS}\big\|_{L^p_\gamma}
        &\le C_{a,p}\sqrt N\,\tau^2,\\
  \big\|1_{\mathcal U}\|L(y)^2\|_{\rm HS}\big\|_{L^p_\gamma}
       +\big\|\,\|\tau^2 M^2\|_{\rm HS}\,\big\|_{L^p_\gamma}
        &\le C_{a,p}\sqrt N\,\tau^2 .
 \end{split}                                                        \tag{G4}
\]
后两行由 [SQUARE (1)–(5)](../pressure-ghost68/SQUARE.md)，其中保留矩阵平方的次序。第一行另需
\[
 \|L(y)-\tau M\|\le
        C_a m\big(\|y\|_\infty^2+\tau^2\|Y\|_\infty\big).
\]
这是逐边余项的最大系数乘 \(\|\Lambda H\|\|\Lambda^{-1}\|\)，因每行列仅固定个邻接位置。由 [OUTPUT (3)](../spatial-pressure68/OUTPUT.md)，\(Z_e\) 和 \(Y_e\) 分别为方差有界的中心一次与二次 Gaussian 式。故最大分量的固定 \(p\) 次矩开根分别至多 \(C_{a,p}\sqrt\ell,C_{a,p}\ell\)。具体地第二项可对每个实分量写为 \(\sum_j \lambda_j(g_j^2-1)\)，\(\sum_j\lambda_j^2\le C_a\)，在足够小的固定正负参数上由乘积公式其指数矩一致有界，再取并集并积分。第一项用普通 Gaussian 尾。于是右端 \(L^p\) 至多 \(C_{a,p}m\tau^2\ell\le C'_{a,p}\tau\ell\)，与 (G2) 合并即得。以上 \(p\) 均可预取任意固定值。

另有逐方向微分上端
\[
       \sup_{|h|=1}\|\partial_{\xi,h} L(y)\|_{\rm HS}
                      \le C_a m\tau\quad (\xi\in\mathcal U).         \tag{G5}
\]
由 [VOLUME (29)](../variance62/VOLUME.md) 后的局部行界，\(\|L'(y)[d]\|_{\rm HS}\le C_a\|d\|_2\)。再用
\(\partial_\xi y=\tau R(I+\tau Dv)\) 即可。微分从不作用于指示函数。
