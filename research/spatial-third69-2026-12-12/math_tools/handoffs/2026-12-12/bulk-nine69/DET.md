# 常值背景的真实 Hessian 行列式

采用 [variance62/FOURIER (8)–(12)](../variance62/FOURIER.md) 与 [current-audit67/DET](../current-audit67/DET.md) 的固定平坦图。四个偶周期 \(l_j\in[m,2m]\)，\(N=\prod l_j\)，\(\ell=\log(2m)\)。图由交换的四元组 \(a_j\) 指定，\(\mathfrak h\) 为同时中心化子，\(k=\dim\mathfrak h\)。\(b_j\in\mathfrak h\)，\(\max |b_j|\le d_a/m\)，\(d_a\) 固定充分小。令 \(B_j=e^{b_j}\)，\(\mathcal T_j=\operatorname{Ad}(B_j)T_j\)，其中 \(T_j\) 为含真实扭转的正移位。记
\[
    G=(I-\mathcal T_j)_j\big|_W,\quad \Delta_b=G^*G,\quad
    P_{ij}=B_iB_jB_i^{-1}B_j^{-1},\quad
                  f=f_b=\Big(\sum_{i<j}|I-P_{ij}|^2\Big)^{1/2}.
\]
\(\Delta_b\) 只在扣除常值 \(\mathfrak h\) 的顶点空间 \(W\) 上计算。每一方向保留相同的高模空间 \(W\)，四份直和为 \(\mathcal E_+\)。令 \(H\) 是 \(\mathscr S(e^y e^b)\) 在 \(y=0\) 处的真实全高模 Hessian，\(D_b=\iota_E^*H\iota_E\)，固定横截面 \(E=\ker G_0^*\cap\mathcal E_+\)。此处 \(H\) 和原文的顶点左逆 \(H_b\) 不同。全篇矩阵度量是归一实 Hilbert–Schmidt 度量。

本页给出以下加强，不需要取 Gaussian 平均 \(b\)，也不要求 \(b_i\) 对易。
\[
 \boxed{\quad
 \left|\log|\det M_b(0)|-\tfrac12\log\det D_b+\log\det\Delta_b\right|
                      \le C_a N\ell\,\big(f/m^2+f^2\big) .
          \quad}                                                   \tag{929}
\]
这里 \(M_b(0)\) 是 [GAUGE (17)](../variance62/GAUGE.md) 的完整方阵，常值低模列照计。结合 [原 DET (E2)–(E3)](../current-audit67/DET.md)，上式左端首两项等于
\[
    -d N I_\infty-2k\log m+O_a(1+N\ell(f/m^2+f^2)),\qquad
                                             d=\dim G.              \tag{930}
\]
在 \(m\asymp c\sqrt\beta\)，\(N\asymp m^4\) 时特别有
\[
       \sup_{f\ge0}\left[C_a N\ell(f/m^2+f^2)-\beta N f^2/4\right]
                   \le C'_a N\ell^2/(\beta m^4)=o(1).
                                                                     \tag{931}
\]
故把行列式在真实低模积分内与原作用比较时，误差中的线性项已小于任意固定常数。下端可按同样配方保留稍大的二次惩罚。公式 (930) 自身的 \(O_a(1)\) 未被 (931) 消去。

## 1　两个标量导数

若 \(\eta=(\eta_i)\in\mathfrak h^4\)，\(\partial_\eta\) 表在 \(B_i\) 左乘 \(e^{t\eta_i}\) 后求导，保持 \(W\) 不变。则
\[
   |\partial_\eta\log\det\Delta_b|\le C_a|\eta|\,m\ell,\qquad
   |\partial_\eta\operatorname{Tr}\Delta_b^{-1}|
                                  \le C_a|\eta|\,m^3\ell .           \tag{932}
\]
由小球内的指数逆，改为 \(b\) 坐标求方向导数只乘 \(C_G|\eta|\)。在每个联合颜色和各非零频率 \(p\) 上记 \(\kappa^2=\lambda(p)\)，则
\(\Delta_b(p)=\sum_i (2-2\cos(p_i I-\mathrm i\,{\rm ad}\, b_i))\)。
由 \(\kappa\ge c_a/m\) 及 \(\partial_b\Delta_b=O_a(\kappa)\)，以 \(\kappa\) 作解析半径，用逆矩阵和对数级数得
\[
   \|\partial_b^r \operatorname{Tr}\log\Delta_b(p)\|
            \le C_{r,a}\kappa^{-r}\quad(r\ge1),\qquad
   \|\partial_b^r\operatorname{Tr}\Delta_b(p)^{-1}\|
            \le C_{r,a}\kappa^{-2-r}\quad(r\ge0).
\]
这是固定大小的颜色块，分支在正实谱附近取。对第一个导数在零点展开到二次，余项至多 \(C_a|b|^3\sum\kappa^{-4}\le C_a m\ell\)。此前各阶就是 \(\operatorname{Tr}\log\Delta\) 的一至三阶系数，标量导数分别乘颜色矩阵的对称乘积迹。确实一次和二次直接，三次只有单个三次块、一次块乘二次块、三个一次块的和的立方，取迹正好对称。由原 (E2) 分别以 \(C_a m^r |b|^{r-1}\) 上控。

第二个导数只展开常值项，余项至多 \(C_a|b|\sum\kappa^{-4}=O_a(m^3\ell)\)。在零点只需求各移位网格
\(\sum_{p\ne0}\partial_i(\lambda^{-1})(p)=O_a(m^3)\)。
证明同 (E2)，在不含非零样点的半径 \(c_a/(2m)\) 小球内将倒数平滑切为零，任意固定 \(j>5\) 阶导数的一范数至多 \(C_a m^{j-2}\)。一阶导数的积分为零，用有限 Fourier 和只留 \(n=(l_i z_i)\ne0\) 的项，上端为 \(C_aN m^{j-2}\sum_{z\ne0}|n|^{1-j}\le C'_a m^3\)。该估计包含扭转网格，未在单个颜色上假定有 \(p\leftrightarrow-p\) 对称。

对任一实高模顶点表 \(\phi\)，直接微分还有
\[
       \langle\phi,\partial_\eta\Delta_b\,\phi\rangle
          =-2\sum_{x,i}\langle\phi_x,
                         [\eta_i,(\mathcal T_i\phi)_x]\rangle .
                                                                     \tag{933}
\]

## 2　方向对角只剩一个标量导数

令 \(L=H+GG^*\)。由 [FOURIER (12)](../variance62/FOURIER.md) 和 [VOLUME (25)](../variance62/VOLUME.md) 之前的 Hodge 分解，
\[
            L=\Delta_b^{\oplus4}+R,\qquad \|R(p)\|\le C_G f .
\]
在其中需要保留方向对角的**总迹**。对方向 \(i\) 的一根边场 \(Y\)，将每个相交面均从基点以 \(i\) 后 \(j\) 顺序写出，\(i>j\) 时这相当于面取逆，实迹不变。在 \(j\ne i\) 的该面，置 \(Z=(\mathcal T_j Y)_x\)。沿 \(tY\) 真实面为
\(e^{tY_x}P_{ij}e^{-tZ}\)。
令 \(\tau\) 为归一复迹，\(F_{ij}=\Pi_{\mathfrak g}(P_{ij}-P_{ij}^*)/2\)，投影按实内积。它属于 \(\mathfrak h\)，因 \(P_{ij}\) 与所有 \(a_l\) 对易。面价二阶导为
\[
 \begin{split}
 -\operatorname{Re}\tau(Y_x^2P_{ij}+P_{ij}Z^2-2Y_xP_{ij}Z)
   &=\|Y_x-Z\|^2-\langle Y_x,[F_{ij},Z]\rangle\\
   &\hspace{8mm}+O\big(f^2(\|Y_x\|^2+\|Z\|^2)\big).
 \end{split}                                                       \tag{934}
\]
因为 \(P-I\) 的 Hermitian 部分等于 \(-\tfrac12(P-I)^*(P-I)\)，其余只剩与反 Hermitian 部分的交叉实迹。对反 Hermitian \(A\)，\(2\operatorname{Re}\tau(Y_x A Z)=\operatorname{Re}\tau(Y_x[A,Z])\)，且循环迹允许把 \(A\) 投到李代数。加上 \(GG^*\) 的方向对角即补足 \(j=i\) 的一个普通协变差平方。

令 \(\eta_j=\sum_{i\ne j}F_{ij}\)。由 (933)–(934) 和 (932)，
\[
  \operatorname{Tr}((\Delta_b^{-1})^{\oplus4}R)
       =\tfrac12\partial_\eta\log\det\Delta_b+O_a(N f^2)
       =O_a(m\ell f+N f^2).
\]
各块归一扰动 \(C_a f/\kappa^2\) 一致小，二次以后项的总绝对值至多
\(C_a f^2\sum\kappa^{-4}\le C'_a N f^2\ell\)。故
\[
             \log\det L=4\log\det\Delta_b+
                             O_a(m\ell f+N f^2\ell).                \tag{935}
\]
这里 \(\Delta_b\) 与 (934) 都用原边的起点框。Hodge 范数估计若在右端点框陈述，换回时各方向作一个常值酉变换 \(\mathcal T_i\) 或其常色部分，方向对角的变化由 \([\mathcal T_i,\mathcal T_j]=O(f)\) 控制。也可直接用左框，面一阶是 \(Y_i+\mathcal T_i Y_j-\mathcal T_jY_i-Y_j\) 加 \(O(f)\) 的局部项，精度的非对角加 \(GG^*\) 后只剩协变移位的对易子及 \(O(f)\)。

## 3　纵向的 Ward 项

全一阶力 \(J=\nabla_y\mathscr S(e^y e^b)|_{y=0}\) 为逐方向常值，\(J_i\in\mathfrak h\)。有
\[
                   |J|\le C_G |b|f,\qquad
                           \|(H G)(p)\|\le C_G |J| .               \tag{936}
\]
第一个界按 (934) 之前的原面式取一阶导。每个 \(i,j\) 的总和使 \(Y_x\) 与 \(Z\) 的系数之差只剩 \((I-\operatorname{Ad}B_j^{-1})\) 乘 \(F_{ij}\)，得该上端。对第二个界，在全指数坐标 \(U=e^y e^b\) 使用逐点规变。其微分为
\[
       Z_\phi(y)_i=J_{y_i}^{-1}
            \big(\phi_x-\operatorname{Ad}(e^{y_i})(\mathcal T_i\phi)_x\big),
\]
其中 \(J_{y_i}\) 是指数的左速度，区别于原作用力 \(J\)。微分精确等式
\(d\mathscr S_y Z_\phi(y)=0\)，有
\(\langle v,H G\phi\rangle=-\langle J,(d Z_\phi)_0 v\rangle\)。
逐项只读两端，故二范数算子界为 \(C|J|\)。各算子与扭转平移对易，逐频率仍成立。

还有一条必须在求迹前保留的精确式。沿规变
\(e^{t\phi_x}B_i e^{-t\phi_{x+\hat i}}\)，左指数坐标为
\(t(G\phi)_i-\tfrac{t^2}2[\phi_x,(\mathcal T_i\phi)_x]+O(t^3)\)。
两次求导得到
\[
          G^* H G=\tfrac12\partial_J\Delta_b,\qquad
       \operatorname{Tr}(\Delta_b^{-2}G^*H G)
                         =-\tfrac12\partial_J\operatorname{Tr}\Delta_b^{-1}.
                                                                     \tag{937}
\]
第一式由 (933) 及不变内积
\(\langle J_i,[\phi_x,(\mathcal T_i\phi)_x]\rangle
      =-\langle\phi_x,[J_i,(\mathcal T_i\phi)_x]\rangle\)。
所以纵向一次迹至多 \(C_a m^3\ell|b|f\)。若只用 (936) 逐频率取绝对值会损失 \(m\) 的一个幂次。

## 4　回到原来的高模横截面

记 \(U=G\Delta_b^{-1/2}\)，\(\Pi=I-UU^*\)，\(T=\iota_E^*\Pi\iota_E\)，\(V=\Pi\iota_E T^{-1/2}\)。\(T\) 及其逆一致有界，这是因 \(G_0^*\iota_E=0,\ \kappa\ge c_a/m,\ |b|\le C d_a/m\)。于是 \([U,V]\) 正交。令 \(D'=V^*H V\)，每块与 \(\kappa^2 I\) 可比，由 (935) 前的 \(L\) 范数比较即可。

在此框下 \(L\) 相对于 \(\operatorname{diag}(\Delta_b,D')\) 的差只含纵向对角 \(U^*HU\) 以及交叉块。由 (936)，归一后扰动范数至多 \(C_a |J|/\kappa^3\)，一致小。一次迹即 (937)，其余绝对值至多
\(C_a |J|^2\sum\kappa^{-6}\le C'_a N f^2\)。
所以
\[
 \log\det L=\log\det\Delta_b+\log\det D'
                          +O_a(N\ell f/m^2+N f^2).
\]
回到 \(E\) 时，
\(\|\iota_E-\Pi\iota_E\|\le C_a|b|/\kappa\)，并由
\(\|HU\|\le C_a |J|/\kappa\) 得
\(\|D_b-T^{1/2}D'T^{1/2}\|\le C_a |b| |J|/\kappa^2\)。
沿两份正定矩阵间线段积分逆矩阵迹，得 logdet 差至多
\(C_a |b||J|\sum\kappa^{-4}\le C'_a N\ell f/m^2\)。最后
\(|\det M_b(0)|^2=\det\Delta_b\,\det T\)
由固定列的正交消元。合并 (935) 和上述两式得 (929)。这一步保留的是实际 \(e^y e^b\) Hessian 和原来的 \(E\)，没有改为背景依赖的新的积分截面。
