# 在四次范数球中选规范并保留体积

沿用 [RECT](RECT.md)、[FOURIER](FOURIER.md)。本页的 \(b\in E_0\) 是常值四元组，用数组二范数 \(\sqrt N |b|\) 计量。\(y\in E\) 为高模。群指数的左乘速度矩阵记为 \(J_y\)。顶点作用的微分写作
\(\mathcal A_U\phi=(\phi_x-\operatorname{Ad}U_i(x)\phi_{x+\hat i})\)。
对 \(U=e^y e^b\) 定义方阵
\[
         M_b(y)=[\,\mathcal A_U|_W,\ J_y|_E,\ J_y|_{E_0}\,] .      \tag{17}
\]
所有列空间使用正交坐标，特别包括 \(E_0\)。取 \(0<\delta_a\ll1\) 固定，允许以后按图变小。写
\[
    \mathcal D_a=\{\max_i |b_i|<d_a/m,\quad \|y\|_4<\delta_a\}.
\]
\(d_a\) 可以先按 (11) 和本页要求取小，再取有限多个 \(a\)。如需加入平凡图 \(a_i=I\)，将它直接补入有限名单。

## 1　从小四次范数求高模正交

对所有 [RECT (4)](RECT.md) 内的原场，可以在一张图和实际顶点旋转下写成 \(e^y e^b\)，且
\[
        \max_i |b_i|\le d_a/(2m),\qquad
                         \|y\|_4\le C_a\ell^2\rho<\delta_a/2 .     \tag{18}
\]
由 (7) 出发，沿连接 \(e^{t z}e^{b(0)},\ 0\le t\le1\) 选择顶点左乘速度 \(\phi\in W\)。要求转动后为 \(e^{y(t)}e^{b(t)}\)，初值 \(y(0)=0\)，且 \(y(t)\in E,\ b(t)\in E_0\)。原路径在当前旋转下的速度为 \(z_t\)，有 \(\|z_t\|_4=\|z\|_4\)。速度方程为
\[
    J_y\dot y+\operatorname{Ad}(e^y)J_b\dot b
                    =z_t+\mathcal A_U\phi,\qquad U=e^y e^b .
\]
\(J_b\) 在常值低模内可逆。置 \(w=J_b\dot b\)，乘 \(J_y^{-1}\) 后写成
\[
   \dot y+w-G_b\phi=r,\quad
   r=J_y^{-1}z_t+
       (J_y^{-1}\mathcal A_U-G_b)\phi+
       (I-J_y^{-1}\operatorname{Ad}(e^y))w .
\]
对给定 \(r\)，左式精确解为 \(w=P_{E_0}r,\ \phi=-H_b r,\ \dot y=(I-P_{E_0}-P_b)r\)。这里 \(P_b=G_b H_b\)，常值投影 \(P_{E_0}\) 的 \(4\to4\) 范数至多一。由 (14)，
\[
        \|w\|_\infty\le C m^{-1}\|r\|_4,\qquad
        \|\phi\|_\infty\le C_a\ell^{3/4}\|r\|_4,\qquad
                   \|\dot y\|_4\le C_a\ell\|r\|_4 .
\]
右式后两项代回后对 \(r\) 的四次算子范数至多
\(C_a\|y\|_4(\ell^{3/4}+m^{-1})\)，因为每个局部系数的变化至多 \(C|y_e|\)。当这个数小于 \(1/2\) 时，速度方程可逆，且
\(\|r\|_4\le C\ell\rho\)。积分到任一 \(t\le1\)，
\(\|y(t)\|_4\le C_a\ell^2\rho\)，\(\max_i|b_i(t)-b_i(0)|\le C_a\ell\rho/m\)。
由 (1) 及 (6) 从初值连续延拓，始终留在上述开范围内，得到 (18)。此处只对求解路径需要 \(\ell^{3/4}\|y\|_4\) 小，后面积分时只要求 \(\|y\|_4<\delta_a\)。

## 2　上端的余面积公式

记 \(j_G\) 为每个群上概率 Haar 相对于给定双不变 Riemann 体积的密度。原配分有
\[
 Z^{\rm raw}_\beta
    \le C m^C j_G^{3N}\sum_a\int_{\mathcal D_a}
             e^{-\beta\mathscr S(e^y e^b)}|\det M_b(y)|\,dy\,db .   \tag{19}
\]
先在 (4) 的事件上积分并乘二。对满秩性，将第一组列右乘 \(\Lambda^{-1}\)，其中 \(\Lambda\) 如 (15)。在 \(b=y=0\) 方阵正交，在整个域内其算子范数扰动至多
\[
  C_a(d_a+\delta_a).
\]
因为 \(\|b\|_4\le C d_a\)，\(\|y\|_4\le\delta_a\)，用 (15) 的顶点四次范数界和 Hölder 即得。把最后一组列换成 \(\operatorname{Ad}(e^y)J_b|_{E_0}\)，这个上端仍成立。取 \(d_a,\delta_a\) 小，则这两份归一方阵及其逆都有固定上端，未归一逆范数至多 \(C_a m\)。两方阵只差 \(4k\) 列，故其绝对行列式之比在两正常数之间。

现在用映射 \((h,y,b)\mapsto h^{-1}\cdot(e^y e^b)\)，\(h\) 走全部 \(N\) 个顶点群。在正交标架中移去等距因子，微分是上述更换末列的方阵，另加 \(k\) 个常值顶点方向的列，顶点列的共同负号不影响结论。正规 Jacobian 至多 \(C_a m^{C_a}|\det M_b(y)|\)，由矩阵行列式引理得到。对 (18) 的每份解，纤维在域内的诱导体积至少 \(c_a m^{-2k}\)。具体地，在解附近以顶点左乘指数参数化，写参数为高模与常值之和。各边仅用固定数目的局部坐标，故映射及目标局部左乘对数的一二阶导数按数组总二范数有固定上端。给定常值顶点参数大小至多 \(c'/m^2\)，对余下的方阵未知量用逆范数 \(C_a m\) 做压缩迭代。半径 \(c''/m\) 的球内余项经逆后的 Lipschitz 常数至多 \(C_a c''<1/2\)，常量项因 \(c'\) 足够小落在半径的一半以内。仍在 \(\mathcal D_a\)，且纤维向常值参数的投影 Lipschitz 常数有共同上端。由余面积公式，目标 Haar 的 \(j_G^{4N}\) 和全顶点体积 \(j_G^{-N}\) 留下 (19) 的因子。可对照[第 61 轮 (14)](../variance61/CHART.md)，本页的球不再限制总曲率小。

## 3　下端在四次范数球内仍为单射

现在只用平凡图 \(a_i=I\)，置 \(E_{\rm all}=E\oplus E_0=(\operatorname{im}\mathcal A_I)^\perp\)，固定根 \(o\)。有单射
\[
  (h,Y)\longmapsto h^{-1}\cdot e^Y,\qquad
       h_o=I,\quad Y\in E_{\rm all},\quad\|Y\|_4<2\delta_a .        \tag{20}
\]
这里允许 \(\|Y\|_2\) 增长。设 \(e^{Y'}=k\cdot e^Y,\ k_o=I\)。每边 \(e=(x,z)\) 有
\[
  e^{Y'_e} k_z-k_z e^{Y_e}=(k_x-k_z)e^{Y_e},\qquad
           D_e=Y'_e k_z-k_z Y_e.
\]
左式第一项的差精确等于
\(\int_0^1 e^{sY'_e}D_e e^{(1-s)Y_e}\,ds\)。在小邻域内，这个线性算子离恒等至多 \(C(|Y'_e|+|Y_e|)\)，故
\[
 k_x-k_z=D_e+R_e,\qquad
                |R_e|\le C(|Y'_e|+|Y_e|)|k_x-k_z|.
\]
取实矩阵平均 \(\bar k=N^{-1}\sum_x k_x\)。线性约束
\(\mathcal A_I^*Y=\mathcal A_I^*Y'=0\)
在实矩阵分量上也是逐点等式。因此 \(Y'_e\bar k-\bar k Y_e\) 与 \(d_0 k=(k_x-k_z)_e\) 正交。将上式与 \(d_0 k\) 配对，由标量 Sobolev 及零均值 Poincaré 得
\[
 \begin{split}
 \|d_0 k\|_2^2
   &\le C(\|Y'\|_4+\|Y\|_4)\|k-\bar k\|_4\|d_0 k\|_2
                         +C\delta_a\|d_0 k\|_2^2\\
   &\le C'\delta_a\|d_0 k\|_2^2 .
 \end{split}
\]
所以 \(k\) 是常值，根约束给 \(k=I\)。再由局部对数的单射性得 \(Y'=Y\)。这个证明不需要假设 \(k\) 在取根后全局接近单位元。

## 4　固定根行列式与下端

令 \(W_o\) 为根处为零的顶点数组，仍在平凡图。对 (20) 的微分，有精确恒等式
\[
     |\det[\,\mathcal A_{e^Y}|_{W_o}, J_Y|_{E_{\rm all}}\,]|
                             = N^{-g/2}\,|\det M_0(Y)| .            \tag{21}
\]
(17) 的 \(y\) 在此允许取 \(Y\in E_{\rm all}\)。任意常值顶点参数 \(\phi\) 的微分为 \(J_Y[\phi,Y]\)，而 \([\phi,Y]\in E_{\rm all}\)。所以顶点列可先减去其常值部分，不影响绝对行列式。正交投影 \(W_o\to W\) 的单色 Gram 为 \(I_{N-1}-{\bf1}{\bf1}^*/N\)，其行列式为 \(1/N\)。乘 \(g\) 份开方即得 (21)。这同时保证微分可逆。

在 (20) 内只积分 \(Y=y+Y_0\)，其中 \(y\in E,\ \|y\|_4<\delta_a\)，\(Y_0\in E_0,\ \|Y_0\|_2\le\beta^{-4}\)。与 \(Y_0=0\) 相比，作用指数变化至多 \(C\beta\sqrt N\,\beta^{-4}\)。对数行列式变化至多 \(C N m\beta^{-4}\)，由 (17) 的逆上端和逐边系数导数可得。两者均为 \(O(1)\)。低模只占固定 \(4g\) 个实维数，体积下端为 \(c_G\beta^{-16g}\)。故
\[
 Z^{\rm raw}_\beta\ge
     c_G\beta^{-16g}j_G^{3N+1}N^{-g/2}
       \int_{\substack{y\in E\\\|y\|_4<\delta_a}}
                 e^{-\beta\mathscr S(e^y)}
                               |\det M_0(y)|\,dy .                 \tag{22}
\]
下端只用单位图，且无须在固定根截面引进高维球的体积下界。上下端接下来使用同一个高模积分公式。

