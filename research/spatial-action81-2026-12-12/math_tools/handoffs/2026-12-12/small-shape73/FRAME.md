# 第三、四阶所用的原场坐标和系数意义

三维空间 \(L_i\ge4,\ L=\max L_i,\ V=\prod_i L_i\)，紧连通群的李代数非阿贝尔简单，固定忠实酉表示。实内积按表示维数归一。每根正空间边除电 Haar 积分 \(z_\beta\)，保留所有 Gauss 投影。采用 [第 71 轮真实转移 (1002)](../small-flat71/TRANSFER.md)、[第 72 轮 SERIES (1)–(7)](../spatial-shape72/SERIES.md) 和 [REDUCE (8)–(12)](../spatial-shape72/REDUCE.md)。本文对任意固定格步空间作逐阶等式。用于真实谱的统一余项时要求 \(L=\beta^{o(1)}\)。取对数主系数的 \(O_A(V)\) 界时再要求 \(\max L_i/\min L_i\le A<\infty\)。

## 1　快慢表

用 \(D\phi=(\phi_s-\phi_t)_{e=(s,t)}\)，\(U=\{\phi:\sum\phi=0\},\ E=\ker D^*\)。写 \(\widehat x\) 为三方向常边，\(I_0x=\widehat x/\sqrt V,\ E'=E\ominus I_0\mathfrak g^3\)。在任一个中心井将缝平移到单位元，用 [ZERO (C1)–(C4)](../small-coulomb72/ZERO.md) 的零均值规变核代表和根切片酉坐标。记
\[
 \begin{gathered}
  h=\kappa=(\beta V)^{-1/3},\qquad u=\sqrt h,\qquad
       \tau=\beta^{-1/2}=\sqrt V\,h^{3/2},\\
  x'=x+\sqrt h\,\xi,\qquad
  q=h x,\qquad q'=h x',\qquad q_m=(q+q')/2,\qquad
  \delta q=q'-q=h^{3/2}\xi,\\
  y=\widehat q+\tau z,\qquad
  y'=\widehat q'+\tau z',\qquad z,z'\in E',\\
  Z=(z+z')/2,\qquad d_z=z'-z,\qquad
  v=I_0\xi+d_z,\qquad (y+y')/2=\widehat q_m+\tau Z .
 \end{gathered}                                                     \tag{1086}
\]
其中 \(\xi\) 在参考积分是 \(3d\) 维标准实 Gaussian，\(d=\dim G\)。慢 Hilbert 空间为 \(L^2(\mathfrak g^3,dx)^{\operatorname{Ad}G}\)。令
\[
 K=-\tfrac12\Delta_x,\qquad Q(x)=\tfrac12\sum_{i<j}|[x_i,x_j]|^2,
      \qquad H=K+Q,\qquad
      C_{\rm Ad}|X|^2=-\operatorname{tr}(\operatorname{ad}X)^2 .
                                                                    \tag{1087}
\]
动量 \(p_i=2\pi m_i/L_i\)，
\(\ell_i=4\sin^2(p_i/2),\ \ell=\sum_i\ell_i,\ \omega=\omega(\ell)=2\operatorname{arsinh}(\sqrt\ell/2)\)。
一律去掉整个普通 \(p=0\) 颜色块。复化后按全部动量求迹与实迹相同，不额外乘二。

未乘 \(\beta\) 的磁作用写 \(S(y)=\sum_p s(P_p(e^y))\)，几何面各一次。设
\[
 \begin{split}
    D_h(q)&=\nabla^2_{E'} S(\widehat q),\qquad D_h(0)=D_f,\\
    J_y&=\textstyle\int_0^1 e^{t\,\operatorname{ad} y}\,dt,\qquad
    (A_y\phi)_{st}=\phi_s-\operatorname{Ad}(e^{y_{st}})\phi_t
                       \quad(\phi\in U),\\
    g_y&=(J_y|_E)^*P_{(\operatorname{im} A_y)^\perp}J_y|_E,\qquad
         g_{\widehat q}=g_0(q)\oplus g_h(q).
 \end{split}                                                        \tag{1088}
\]
下标 \(h\) 在 \(g_h,D_h\) 中只标快块，矩阵不含额外的 \(h\) 幂。\(g_0\) 用等距 \(I_0\) 读常边块。常值背景的分块来自格平移。固定 \(q\) 的磁梯度在 \(E'\) 上为零，理由相同。\(D_f(p)=\ell I_{E_p}\)，\(E_p=\{w:\sum_i(1-e^{-{\rm i}p_i})w_i=0\}\)，复维 \(2d\)。

## 2　冻结的振子

\(G_\Sigma\) 表协方差 \(\Sigma\) 的归一卷积。写 \(M_q(z)=\exp(-z^*D_h(q)z/4),\ \Sigma(q)=g_h(q)^{-1}\)。对 \(q\) 在零附近定义
\[
 \begin{split}
   B(q)&=M_q G_{\Sigma(q)} M_q,\qquad
   Y(q)=g_h(q)^{-1/2}D_h(q)g_h(q)^{-1/2},\\
   \lambda(q)&=\|B(q)\|=e^{-\mathfrak F(q)},\qquad
      \mathfrak F(q)=\tfrac12\operatorname{Tr}_{E'}\omega(Y(q)),\\
   \Lambda&=\lambda(0),\qquad B=B(0)/\Lambda,\qquad
       B(q)\psi_q=\lambda(q)\psi_q,\quad\psi_q>0,\quad \|\psi_q\|=1,
                            \qquad \psi=\psi_0 .
 \end{split}                                                        \tag{1089}
\]
正定区内按 \(g_h^{1/2}\) 酉变元和一维 Mehler 公式即可。取 \(P=|\psi\rangle\langle\psi|\)，\(\mathcal R=(1-P)(1-B)^{-1}(1-P)\)，在补空间上取逆，\(\|\mathcal R\|\le CL\)。[COVARIANT (C19)–(C25)](../small-coulomb72/COVARIANT.md) 及 [SECOND (15)–(16)](../spatial-shape72/SECOND.md) 给
\[
 \begin{split}
   \mathfrak F(hx)-\mathfrak F(0)
      &=h^2 V_2(x)+h^4 V_4(x)+O_L(h^6|x|^6),\\
   V_2(x)&=-C_{\rm Ad}\sum_i D_i(\mathbf L)|x_i|^2,\qquad
                  V_4(x)=[t^4]\mathfrak F(t x).
 \end{split}                                                        \tag{1090}
\]
反射各轴保证奇次项为零。\(D_i\) 见 [AXIS (1050)](../small-shape72/AXIS.md)。本轮会在**原磁 Hessian 和商度量**上计算 \(V_4\) 的对数，不把非交换 \(Y(q)\) 当成普通标量频率。

## 3　逐阶算子的意义

在快变量用平 Lebesgue 表示，慢 Schwartz 函数乘 \(\psi(z)\) 及任意固定次数的快 Hermite 多项式作为测试。所有映射只作用在同时共轭不变的总空间。本文只进行以下有限操作。

1. 在 \(u=0\) 读特定阶系数。使用中点时，可先把 \(q_m,\tau\) 当作独立形参，令 \(q=q_m-\tau\xi/(2\sqrt V),\ q'=q_m+\tau\xi/(2\sqrt V)\)。去掉纯常边磁半权后，所有剩余磁项对快变量从二次开始，不会出现负幂。最后代回 (1086) 并对输入 \(x'=x+u\xi\) 作 Taylor。若写移动快基态，只使用它在零点的有限 Taylor 系数。
2. 这些系数在每个固定格上可直接从原积分读出。规变由固定根改为零均值的等同只在物理函数上使用。两种核代表在小图外差异由 [ZERO §2](../small-coulomb72/ZERO.md) 给指数小的矩阵元。对固定格，图内先取所有变量小于 \(u^{-1/100}\)，余下按 [SERIES §3](../spatial-shape72/SERIES.md) 及均值规变的正定 Gram 用任意高阶截尾。保留区域内，规变 \(\phi=\tau b\) 后除以 \(\tau\) 的电差可延拓，积分下每阶导数仅付固定阶多项式乘稍放宽的正定 Gaussian 界，故逐个系数积分。固定格的真实系数于是由唯一性辨认。
3. 识别出的每一阶费用至多为 \(\operatorname{poly}(L)\)。所用固定阶矩阵逆、平方根及投影的导数只付多项式，因为 \(D_f,\Delta_U\) 的正下端为 \(c/L^2\)。归一化高斯求导后是高斯乘多项式，协方差及维数都至多多项式。快基态转移和一阶回返只在固定次数的 Hermite 表上作用。每个慢函数基仅作有限次微分、乘多项式或取约化预解，见 [REDUCE §2](../spatial-shape72/REDUCE.md)。因此随格极限可直接用原场 SERIES 的统一余项，不用把固定格上的 \(\Lambda^{-1}\) 算成多项式。

下文的形式酉变换和对数均指这种有限阶恒等式。把原转移除 \(\Lambda\) 后先作快慢分离，再取慢块的负对数。最终和真实原转移的谱比较见 [BLOCK](BLOCK.md)。
