# 常值低模的体积商和高模的体积变化

沿用 [FOURIER](FOURIER.md) 和 [GAUGE](GAUGE.md)。\(\Delta\) 为同形状的普通周期实标量 Laplace 正算子，\(\det{}'\) 略去常模。下文在每张固定平坦图分别使用。

## 1　低模本身的代价

将高模作用二阶精度 \(D_b\) 与 \(M_b(0)\) 放在同一实际背景 \(U^b\) 上比较。有
\[
 \log|\det M_b(0)|-\frac12\log\det D_b
     \le -g\log\det{}'\Delta+C_a\ell+C_a N f_b/m .                 \tag{23}
\]
在平凡图且 \(b=0\) 时左端恰为 \(-g\log\det{}'\Delta\)。结合
\(\mathscr S(U^b)=N f_b^2/2\)，右端额外的最后一项可以由
\[
      C_a N f_b/m-\beta N f_b^2/2\le C'_a N/(\beta m^2)           \tag{24}
\]
支付，在 (1) 下为 \(O(1)\)。这里需要增益 \(1/m\)，不能只把 \(R_b\) 的逐边范数加总。

令 \(\Delta_b=G_b^*G_b\) 作用于 \(W\)。在高模边空间 \(\mathcal E_+\) 取
\[
        \mathcal L=C_b^*C_b+G_bG_b^* .
\]
这些算子均按扭曲动量分块，所以低模舍弃与所有常值背景微分相容。按[第 61 轮 (1)–(2)](../variance61/HODGE.md) 取右端点坐标，各高动量块为
\(\Delta_b^{\oplus4}+E_b\)，四个方向对角块上的 \(E_b\) 全为零，且
\(\|E_b(p)\|\le C f_b\)。由 (11)，用 \((\Delta_b^{\oplus4})^{-1/2}\) 在两侧归一后，扰动仍无方向对角，范数至多 \(C_a f_b/\kappa^2\le C'_a d_a^2\)。取小后由 (16)，
\[
              \log\det\mathcal L
                     \ge4\log\det\Delta_b-C_a N f_b^2\ell .       \tag{25}
\]
所有固定图中 \(N f_b^2\le C\)。另有
\[
             \log\det\Delta_b\ge g\log\det{}'\Delta-C_a\ell .     \tag{26}
\]
在完整周期联络上补质量 \(\nu=m^{-4}\)，按[第 61 轮闭路比较 (6)](../variance61/HODGE.md)，完整行列式下端为 \(\det(\Delta+\nu I)^g\)。至多 \(k\) 个低模的含质量因子均至多固定常数。高模上撤去质量仅付
\(\nu\operatorname{Tr}\Delta_b^{-1}\le C_a\nu N\)，由 (11)、(16) 得到。普通标量的唯一零模贡献 \(\log\nu\)，给 (26)。

## 2　高模横截面投影

令 \(G=G_b,\ C=C_b\)，\(\Pi=I-G\Delta_b^{-1}G^*\) 在 \(\mathcal E_+\) 上为正交投影。\(M_b(0)\) 的低模列为低模单位阵，其高模方阵为 \([G,\iota_E]\)。将后组列换成 \(\Pi\iota_E\) 不改变行列式。对 \(\mathcal L\) 的 Gram 矩阵用两组 Schur 补上端得
\[
   |\det M_b(0)|^2\det\mathcal L
       \le\det(G^*\mathcal L G)\det(\iota_E^*\Pi C^* C\Pi\iota_E).
\]
第一项中 \(G^*\mathcal L G=\Delta_b^2+(CG)^*CG\)，而 \(\|CG(p)\|\le C f_b\)，因为顶点变化只共轭各面。由 \(\log\det(I+Q)\le\operatorname{Tr}Q\) 及 (16)，第一项至多
\((\det\Delta_b)^2 e^{C_a N f_b^2\ell}\)。

对第二项用 \(\log\det B-\log\det D\le\operatorname{Tr}D^{-1}(B-D)\) 比较 \(D_b\)。先看两侧的投影。因 \(G_0^*\iota_E=0\)，有
\[
 \|C(I-\Pi)\iota_E(p)\|
     \le C_a f_b/(m\kappa^2),\qquad
          \|C\iota_E(p)\|\le C_a\kappa .
\]
故归一化 Gram 差的迹的绝对值至多
\[
 C_a\sum_{p\ne0}\left(\frac{f_b}{m\kappa^3}
                            +\frac{f_b^2}{m^2\kappa^6}\right)
                   \le C'_a N(f_b/m+f_b^2) .
\]
再按 (12) 比较未投影项与 \(D_b\)，只剩 \(-\operatorname{Tr}(R_b K_b)\)。它满足
\[
                   |\operatorname{Tr}(R_b K_b)|
                            \le C_a N(f_b/m+f_b^2).                \tag{27}
\]
确实，\(R_b\) 为每面只含有限对边的局部矩阵。用 (13) 将每对边之间的协方差换成 \(K_\infty\)，逐面代价至多 \(C_a f_b/m\)。在 \(R_b\) 中保留 \(P_p-I\)，只把 \(\partial_y^2 P_p\) 换成 \(b=0\) 的值，逐面代价至多 \(C f_b |b|\)。余下的收缩中，每个边对的 \(K_\infty\) 均为颜色恒等的标量倍数。若 \((e_\alpha)\) 为实正交 Lie 代数基，则在单位背景对两个边变量的面乘积作二阶导后按颜色收缩，得到实数倍的 \(\sum_\alpha e_\alpha^2\)，这是 Hermitian 矩阵。它与 \(P_p-I\) 的反 Hermitian 部分实内积为零，剩余 Hermitian 部分为 \(-\tfrac12(P_p-I)^*(P_p-I)\)。这就是逐面 \(O(f_b^2)\) 的原因。对跨缝面将各边取至同一提升即可。合并 (25)–(27) 及两组 Gram 上端，得到 (23)。当 \(a_i=I,\ b=0\)，顶点 Gram 给 \((\det{}'\Delta)^g\)，\(D_b\) 给 \((\det{}'\Delta)^{3g}\)，故等号如前。

## 3　变量体积的两次导数

在固定 \(b\) 的高模球上令
\[
       j_b(y)=\log|\det M_b(y)|-\log|\det M_b(0)|.
\]
有
\[
   j_b(0)=0,\quad j_b'(0)|_E=0,\qquad
    |j_b''(y)[v,w]|\le C_a\|v\|_2\|w\|_2\quad(v,w\in E).
                                                                    \tag{28}
\]
特别梯度对 \(y\) 的二范数上端为 \(C_a\|y\|_2\)。为保留二次项，记
\[
 U_b(y)=J_y^{-1}\mathcal A_{e^y e^b}|_W-G_b,\qquad
        L(y)=\Lambda H_b U_b(y)\Lambda^{-1} .
\]
把方阵的全部行乘 \(J_y^{-1}\)，再对后两组单位列消元，得到
\[
        j_b(y)=\sum_e\log|\det J_{y_e}|+\log\det(I+L(y)).
                                                                    \tag{29}
\]
因为 \(H_b\) 是沿 \(E\oplus E_0\) 的左逆，而 \(\Lambda\) 只作相似变换。矩阵 \(I+L\) 在零点为恒等，且在球内
\[
 \|L(y)\|\le C_a\|y\|_4,\quad
 \|L(y)\|_{\rm HS}\le C_a\|y\|_2,\quad
 \|L'(y)[v]\|_{\rm HS}\le C_a\|v\|_2,\quad
 \|L''(y)[v,w]\|_{\mathfrak S_1}\le C_a\|v\|_2\|w\|_2 .
\]
\(U_b\) 的第 \(e\) 边行只作用于两个端点，零阶变化及一、二阶导系数分别受 \(C|y_e|,C|v_e|,C|v_e||w_e|\) 控制。应用 (15)，第一式由四次 Hölder，第二、三式由每行二范数，最后一式把每个输出行作为秩一矩阵相加，\(\mathfrak S_1\) 表奇异值之和。取 \(\delta_a\) 使 \(\|L(y)\|<1/2\)。对数行列式两次微分，即得 (28) 的二次上端。线性项因整个 \(j_b\) 在扭曲平移下不变而消失，\(E\) 无不动向量。这里的绝对行列式不依赖各正交基的取向。

记 \(U_{b,1},U_{b,2}\) 为 \(U_b\) 在零点的一、二次齐次项，令
\[
 \begin{split}
   J_{b,2}(y)={}&
       \sum_e[\log|\det J_{y_e}|]_2
        +\operatorname{Tr} H_b U_{b,2}(y)
        -\tfrac12\operatorname{Tr} (H_b U_{b,1}(y))^2 .
 \end{split}
\]
方括号表示二次齐次项。则
\[
           |j_b(y)-J_{b,2}(y)|
                          \le C_a\|y\|_4\|y\|_2^2 .                \tag{30}
\]
对 (29) 用对数级数，三次以上的总和至多 \(C\|L\|\|L\|_{\rm HS}^2\)。一次迹中 \(U_b\) 的三阶余项按秩一行估计总计 \(C_a\sum|y_e|^3\)。二次迹中替换 \(L\) 为线性项的误差由两次 Hilbert–Schmidt 上端估得，因变化的行带 \(C|y_e|^2\)。局部指数密度亦按 Taylor 处理，得到 (30)。这里不把 \(J_{b,2}\) 紧缩成一个符号不明的常数，后面将比较它在各时间长度上的期望。

