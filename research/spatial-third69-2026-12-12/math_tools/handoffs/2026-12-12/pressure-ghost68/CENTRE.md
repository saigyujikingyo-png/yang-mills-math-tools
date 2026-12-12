# 把整个群中心一次计入原 Haar 积分

沿用 [CONSTANT](CONSTANT.md) 的 \(d,z,n,\mathfrak z,\mathfrak s\)。\(G\) 为正维紧连通矩阵群，给定忠实酉表示，群度量为归一实 Hilbert–Schmidt 内积所定的双不变度量。令 \(j_G=1/\mathrm{vol}(G)\)，\(Z_c=Z(G)\)。\(\mathrm{vol}(Z_c)\) 使用诱导度量并对所有连通分支求和，零维取计数。各几何面仅收一次 \(s(P)=|I-P|^2/2\)，原概率 Haar 相乘。

四条周期 \(l_i\) 在固定 \([c m,C m]\) 内，\(0<c<C<\infty\)，\(N=\prod_i l_i\)。取普通无扭转的 \(E,W,E_0\)，见 [FOURIER (8)](../variance62/FOURIER.md)。\(E_0\) 是所有常值边，\(W\) 为零均值顶点，\(E\) 为零均值且无散度的正边。固定根 \(o=0\)。取充分小的固定常数 \(a_*,\delta>0\)，可以依赖长宽比。

## 1　全中心参数化

令 \(\chi_i(x)=1_{\{x_i=l_i-1\}}\)，各坐标从零起。取
\[
 \begin{split}
  &h\in G^N,\quad h_o=I,\qquad a=(a_i)_{i=1}^4\in Z_c^4,\qquad
        b\in\mathfrak s^4,\quad m|b|_*<a_*,\\
  &y\in E,\qquad \|y\|_4<\delta,\qquad
  U_i(x)=h_x^{-1}\,e^{y_i(x)}e^{b_i} a_i^{\chi_i(x)}h_{x+\hat i}.
 \end{split}                                                       \tag{C4}
\]
四次范数按全格求和，不作归一。这个实维数 \(4dN\) 的映射是单射，处处微分可逆。其像记为 \(\mathcal C\)。这里没有对中心挑选局部切片或选择它在某个环面中的提升。

先说明缝与均匀中心增量的关系。任意 \(\eta_i\in\mathfrak z\)，把 \(a_i\) 乘 \(e^{\eta_i}\) 等价于把 \(b_i\) 加 \(\eta_i/l_i\) 并作一次根处为恒等的中心规变。确实 \(r_x=\exp(\sum_i x_i\eta_i/l_i)\) 满足
\[
       r_x^{-1}r_{x+\hat i}
             =\exp(\eta_i/l_i-\chi_i(x)\eta_i).
\]
中心因子在各边都可交换，故结论彼此可逆。特别地，任意一张以中心四元组为基点、保留所有常值方向的局部图，若其半径不大于上述两常数，则整个像都包含在 \(\mathcal C\)。把 \(b_i\) 的中心分量乘 \(l_i\) 后移入缝即可。无根限制的顶点规变可先用常值共轭去掉根值，保持 \(b,y\) 所属子空间和范数。

若两个 (C4) 给同一原场，任一方向的整圈积在全部起点上到 \(a_i\) 的平均距离至多
\[
            C l_i\big(N^{-1/4}\|y\|_4+|b_i|\big)
                         \le C'(\delta+a_*).
\]
这是沿整圈逐边比较，再对所有起点换序求和。根规变仅共轭整圈，\(a_i\) 为中心，故不改变距离。对两份表示分别应用并取三角不等式，得到
\(\operatorname{dist}(a_i,a_i')\le 2C'(\delta+a_*)\)。
取半径小，中心两点同属一个连通分支且
\(a_i'a_i^{-1}=e^{\eta_i}\)，其中
\(\eta_i\in\mathfrak z,\ |\eta_i|\le C''(\delta+a_*)\)。
这是因为 \(Z_c\) 为紧 Lie 子群，近单位的群对数唯一且在所有共轭下不变。

现把差异移入第二份常值 \(b_i'+\eta_i/l_i\)，两份相同中心缝同时消去。[LOW §2](../current-audit67/LOW.md) 的乘积坐标单射性适用于允许全 \(\mathfrak g^4\) 的常值。其小量是两份高模与常值的四次范数之和，这里至多 \(C(\delta+a_*)\)。该证明只用
\(\|k-\bar k\|_4\le C\|d_0 k\|_2\)，在固定长宽比下由 [HODGE (9)](../variance61/HODGE.md) 和周期零均值下端成立。于是仅可能相差常值规变，根约束迫使该常值为单位元。由
\(b_i=b_i'+\eta_i/l_i\) 及 \(\mathfrak s\perp\mathfrak z\) 得 \(\eta_i=0\)。两份 \(a,b,y,h\) 全部相同。此论证同时处理有限中心和正维不连通中心。

## 2　实际微分与固定根的体积

定义
\[
 \widetilde M_b(y)=
 [\,\mathcal A_{e^y e^b}|_W,\ J_y|_E,\
                     \operatorname{Ad}(e^y)J_b|_{E_0}\,],
 \qquad
 R_b(y)=\frac{|\det \widetilde M_b(y)|}{|\det M_b(y)|},
\]
其中 \(M_b(y)\) 取 [GAUGE (17)](../variance62/GAUGE.md) 的简化末列。受到 \(a\) 的缝在微分的伴随作用中恒等。用根处为零的顶点微分 \(W_o\) 时，常值方向的列是关于 \(y,b\) 的同时共轭微分，可由 \(E\) 和常值半单列吸收。故如 [GAUGE (21)](../variance62/GAUGE.md) 那样将 \(W_o\) 正交投影到 \(W\)，行列式绝对值产生 \(N^{-d/2}\)。具体地每个颜色的 Gram 为 \(I_{N-1}-{\bf1}{\bf1}^*/N\)，其行列式为 \(1/N\)。

对 \(a_i\) 的切向微分用第 1 节的中心规变作列消元，得到常值 \(\eta_i/l_i\)。在中心方向 \(\operatorname{Ad}(e^y)J_b\) 恰为恒等。每个中心参数在常值正交坐标中的长度因子为 \(\sqrt N/l_i\)，所有方向相乘为 \(N^z\)。以下用 \(X_i=m b_i\) 的 Lie 代数正交体积 \(dX\)，常值半单列相应给 \((\sqrt N/m)^{4n}\)。群中各方向的平移和共轭均为等距，未产生额外密度。

[GAUGE §2](../variance62/GAUGE.md) 先在两方阵的首列组右乘 \((G_0^*G_0)^{-1/2}\)，归一后两者距正交阵至多 \(C(\delta+a_*)\)。其逆一致有界。两阵差仅在 \(4d\) 列，范数至多 \(C(\|y\|_\infty+|b|_*)\)。对相对矩阵的有限秩扰动用行列式展开，得到处处可逆及
\[
              |R_b(y)-1|\le C(\|y\|_4+|b|_*).                     \tag{C5}
\]
全中心域的映射已证单射，故可直接换元。\(4N\) 个正边上的 Haar 密度和 \(N-1\) 个自由顶点的体积留下 \(j_G^{3N+1}\)。令 \(Z_{\mathcal C}\) 为原配分限制到 \(\mathcal C\)，取 [LOW (F3)](../current-audit67/LOW.md) 的 \(\mathscr I_I(b)\)，其高模积分归一后记为 \(\mu_b\)。中心缝不改变面作用，得精确公式
\[
 \begin{split}
 Z_{\mathcal C}={}&
 j_G^{3N+1}\mathrm{vol}(Z_c)^4\,
   N^{-d/2+z}(\sqrt N/m)^{4n}\\
 &\qquad\cdot\int_{\mathfrak s^4,\ |X|_*<a_*}
             \mathscr I_I(X/m)\,E_{\mu_{X/m}}R_{X/m}(y)\,dX .
 \end{split}                                                       \tag{C6}
\]
当 \(z=0\)，中心因子是 \(|Z_c|^4\)。当 \(G\) 是环面时，\(n=0\)，积分按零维一点取值。有限中心商改变 \(G\) 与 \(Z_c\) 的实际体积，(C6) 不把两者替换成某个覆盖群的体积。

当 \(\tau=\beta^{-1/2},\, m\tau\to0\) 时，在固定长宽比下 (C5) 可在 (C6) 中相对误差 \(o(1)\) 地去掉。确实，令 \(y=\tau R\xi\)，在高模球上 \(\mu_b\) 的标准坐标势 Hessian 下端为 \(I/2\)，见 [STEIN (32)–(35)](../variance62/STEIN.md)。起作用的小量为 \(\delta,\delta^2,m^2\tau^2\)。平移不变性和无常值高模给 \(E_{\mu_b}R\xi=0\)。由 \(R\) 各行二范数有界，方差界先用于每坐标，再用于其平方，给各坐标四次矩有界。故
\[
        \sup_{|X|_*<a_*} E_{\mu_{X/m}}|R_{X/m}(y)-1|
               \le C(m\tau+m^{-1})=o(1).
\]
这里 \(R_b(y)\) 是实际末列的行列式比，\(R=\iota_E D_b^{-1/2}\) 为固定 \(b\) 的高模映射。没有用误差仅有常数倍的商体积上端替换首项。
