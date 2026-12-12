# 原电核与自由卷积的加权算子估计

采用 [FRAME (S1)–(S9)](FRAME.md) 的规范和归一。在中心井 \(D_\rho\) 的酉坐标中，令 \(\mathcal K_\beta\) 表示压缩后的电算子。自由比较算子 \(H_\tau\) 是 \(E\) 上的标准 Gaussian 卷积，核为
\[
     h_\tau(\delta)=(2\pi\tau^2)^{-r/2}
                      e^{-\|\delta\|_2^2/(2\tau^2)},\qquad r=(2V+1)d .
\]
压缩自由算子 \(1_{D_\rho}H_\tau1_{D_\rho}\) 按零延拓计算。在 \(dq\,dz\) 坐标中，自由核是对 \(q\) 以协方差 \((\tau^2/V)I_{3d}\) 的卷积与对 \(z\) 以协方差 \(\tau^2I_{E'}\) 的卷积之积。两者都限制到全局共轭不变函数。

令
\[
                 w(y)=\mathcal R\left(\|y\|_2^2+V\tau^2\right).
\]
则对任意 \(f,g\in L^2(D_\rho,dy)^{\operatorname{Ad}G}\)，
\[
 \boxed{\quad
   |\langle f,(\mathcal K_\beta-H_\tau)g\rangle|
    \le C_G
      \left(\int_{D_\rho}w |f|^2\right)^{1/2}
      \left(\int_{D_\rho}w |g|^2\right)^{1/2}.
 \quad}                                                            \tag{S10}
\]
常数只依群与表示。固定 \(L_i\) 时权重为 \(O_L(\|y\|_2^2+\beta^{-1})\)。没有 \(O(\|y\|)\) 或 \(O(\beta^{-1/2})\) 的线性代价。证明实际给出一个对任意 \(L^2\) 输入成立的对称核行界。乘磁半权时，只需将两侧的 \(f,g\) 同时换成 \(W f,W g\)，其中 \(W(y)=e^{-\beta\mathscr S_{\rm sp}(e^y)/2}\)。

## 1　先在真 Haar 坐标中留出外圈

在 \(D_{2\rho}\) 两端，定义未乘密度平方根的转移核
\[
 \begin{split}
    p_\beta(y,y')&=a_o(y')z_\beta^{-M}
        \int_{g_o=I}\!\exp\!\left(-\frac{\|(e^y)-g\cdot(e^{y'})\|_2^2}
                                               {2\tau^2}\right)
                                         \prod_{x\ne o} dg_x,\\
    k_\beta(y,y')&=\sqrt{a_o(y)/a_o(y')}\ p_\beta(y,y').
 \end{split}                                                       \tag{S11}
\]
同一中心因子已在双方消去。由 (S1)、(S9)，
\[
       \int_{D_{2\rho}}p_\beta(y,y')\,dy'\le1 ,
     \qquad k_\beta(y,y')=k_\beta(y',y)\ge0 .
                                                                  \tag{S12}
\]
对称性也可由 \(g\mapsto g^{-1}\) 得到。这里的上端严格依赖原电核逐边除 \(z_\beta\)，且根图不多计。压缩的 \(\mathcal K_\beta\) 正是将 \(k_\beta\) 限制到 \(D_\rho\) 两端后作用于不变函数。证明将用 (S12) 将绝对差行积分化为只证缺额上端。

单边有
\[
        z_\beta=j_G (2\pi\tau^2)^{d/2}(1+O_G(\tau^2)).              \tag{S13}
\]
在单位元附近用指数坐标，\(s(e^X)=|X|^2/2+O_G(|X|^4)\) 由取逆对称，Haar 密度为 \(j_G|\det J_X|=j_G(1+O_G(|X|^2))\)。两种指数之差由 \(C_G\tau^{-2}|X|^4 e^{-c|X|^2/\tau^2}\) 支付。补集紧且忠实表示使价格在其上有严格正下端，故积分给 (S13)。以下先取 \(V\mathcal R\tau^2\le c\) 足够小，因而
\[
       \left(\frac{j_G(2\pi\tau^2)^{d/2}}{z_\beta}\right)^M
               =1+O_G(V\tau^2).
\]
其余范围最后用 (S12) 直接处理。

## 2　中点对称性使余项始于四阶

写 \(u=(y+y')/2,\ \delta=y'-y\)。在顶点指数球取 \(g=e^\phi,\ \phi\in W_o\)，每个 \(|\phi_x|\) 小于一个只依群的常数。逐边 \(e=(x,z)\) 取
\[
    F_e(t)=e^{u_e-t\delta_e/2}
                 -e^{t\phi_x}e^{u_e+t\delta_e/2}e^{-t\phi_z}.
\]
则 \(F_e(0)=0\)，\(|F_e(t)|=|F_e(-t)|\) 精确成立，因为两端同乘酉矩阵并交换两场不改变弦长。将 \(F_e'(0)\) 右移回单位元得到
\(-(J_{u_e}\delta_e+(\mathcal A_{u,o}\phi)_e)\)。令
\[
    a_e'=|\delta_e|+|\phi_x|+|\phi_z|,\qquad
    b_e'=|\delta_e|+|\phi_x-\phi_z|
                             +|u_e|(|\phi_x|+|\phi_z|).
\]
有
\[
 \left|\tfrac12\sum_e |F_e(1)|^2
      -\tfrac12\|J_u\delta+\mathcal A_{u,o}\phi\|_2^2\right|
               \le C_G\sum_e (a_e')^2(b_e')^2.                   \tag{S14}
\]

为核对系数，写 \(A_\pm=e^{u_e\pm t\delta_e/2}\)，分成
\[
 (A_- -A_+)+(A_+-e^{t\phi_x}A_+ e^{-t\phi_x})
                   + e^{t\phi_x}A_+(e^{-t\phi_x}-e^{-t\phi_z}).
\]
对 \(1\le j\le4,\ |t|\le1\)，各项 \(j\) 阶导数至多 \(C_G b_e'(a_e')^{j-1}\)。第一项用指数微分和 \(|\delta_e|^j\)。第二项在共轭差中以 \(A_+-I\) 代替 \(A_+\)。若导数全落在外侧，使用 \(C(|u_e|+|\delta_e|)|\phi_x|^j\)，否则至少得一份 \(|\delta_e|\)。末项的指数差第 \(k\ge1\) 阶导数由
\(C|\phi_x-\phi_z|(|\phi_x|+|\phi_z|)^{k-1}\)
控制，可在两个幂次作望远镜并用指数的一阶差。零阶上端为 \(C|\phi_x-\phi_z|\)。又 \(|F_e(t)|\le C b_e'\)，由四阶 Taylor 和奇阶消失即得 (S14)。保留 \(|\phi_x-\phi_z|\) 这一因子给下文的 \(\mathcal R\) 一次幂。

## 3　只做下端，奇交叉用成对规变

置 \(A=\mathcal A_{u,o}\)。在 \(W_o\) 上定义中心 Gaussian
\[
       \phi\sim\nu_u=N(0,\tau^2(A^*A)^{-1}),\qquad
       B(\delta,\phi)=C_G\!\left(\sum_{x\ne o}|\phi_x|^2+
                              \tau^{-2}\sum_e(a_e')^2(b_e')^2\right).
\]
由 (S14)，真指数至少是二次指数乘
\((1-C_G\tau^{-2}\sum_e(a_e')^2(b_e')^2)_+\)。顶点 Haar 密度除去 \(j_G^{V-1}\) 后下端为 \((1-C_G\sum_{x\ne o}|\phi_x|^2)_+\)，由逐点密度界和乘积初等不等式。增大 \(C_G\) 使 \((1-B)_+\) 在任一坐标超过指数球时为零。限制顶点积分到指数球内再延零，使下端含 \((1-B)_+\)。该函数对 \(\phi\mapsto-\phi\) 偶对称，故二次指数中的交叉项可以配对，得到
\(\cosh(\langle J_u\delta,A\phi\rangle/\tau^2)\ge1\)。
再用 \(\|J_u\delta\|_2\le\|\delta\|_2\)。因此 (S11) 中仅规变积分就至少为
\[
   j_G^{V-1}
     \frac{(2\pi\tau^2)^{s_0/2}}{b_o(u)}
            e^{-\|\delta\|_2^2/(2\tau^2)} E_{\nu_u}(1-B)_+ .
\]
这是在根规变上取一份真实下端，未假定所有大规变都可由同一指数参数覆盖。由 \(M d=s_0+r\) 和 \(a_o(y')=j_G^{M-V+1}J_o(y')\)，得
\[
  p_\beta(y,y')\ge h_\tau(\delta)
       \left(\frac{j_G(2\pi\tau^2)^{d/2}}{z_\beta}\right)^M
         \frac{J_o(y')}{b_o(u)} E_{\nu_u}(1-B)_+ .                 \tag{S15}
\]
由 (S6)–(S7)，中间的几何比值等于
\(1+O_G(\mathcal R (\|y'\|_2^2+\|u\|_2^2))\)。
没有首阶坐标项，也没有 \(V^{\pm d/2}\) 或 \(j_G\) 的剩余乘子。

由 (S7)，每个 \(\phi_x\) 的任意标量单位分量标准差至多 \(2\tau\sqrt{\mathcal R}\)，每个 \((D\phi)_e\) 的至多 \(2\tau\)。后者用 \(\|D_o\phi\|_2\le2\|A\phi\|_2\) 的对偶界。因 \(\sqrt{\mathcal R}\|u\|_\infty\le 2c_0\)，Gaussian 四阶矩与 Cauchy 给
\[
   E_{\nu_u}(a_e')^2(b_e')^2
         \le C_G\big(|\delta_e|^2+\mathcal R\tau^2\big)
                       \big(|\delta_e|^2+\tau^2\big).
\]
故整个 \(D_{2\rho}\) 两端上，
\[
 [h_\tau(\delta)-p_\beta(y,y')]_+
 \le C_G h_\tau(\delta)
   \left[
       \mathcal R(\|y\|_2^2+\|y'\|_2^2+V\tau^2)
                  +\tau^{-2}\sum_e|\delta_e|^4
   \right].                                                       \tag{S16}
\]
这里只对下端误差作加法，使用 \(1-E(1-B)_+\le E B\) 和 (S15) 中两个一致有界的比值。

## 4　由缺额恢复双侧加权界

固定 \(y\in D_\rho\)。按 \(h_\tau\) 积分时
\(E\|\delta\|_2^2=r\tau^2,\ E|\delta_e|^4\le C_G\tau^4\)，因为 \(\delta\) 是标准独立边 Gaussian 正交投影后乘 \(\tau\)。故 (S16) 的积分至多 \(C_G w(y)\)。把 \(p_\beta(y,\cdot)\) 在 \(D_{2\rho}\) 外延零。自由核超出该球时，\(\|\delta\|_2\ge\rho\)，其概率至多 \(r\tau^2/\rho^2\le C_G V\mathcal R\tau^2\)。由 (S12) 和 \(\int h_\tau=1\)，
\[
   \int_E |h_\tau(y'-y)-p_\beta(y,y')|\,dy'
       \le 2\int_E [h_\tau(y'-y)-p_\beta(y,y')]_+\,dy'
       \le C_G w(y).
\]
为换到酉核，用
\[
 \left|\sqrt{a_o(y)/a_o(y')}-1\right|
                    \le C_G\mathcal R(\|y\|_2^2+\|y'\|_2^2)
\]
和比值本身有界。先把 \(p_\beta-h_\tau\) 乘有界比值，剩下只用自由核积分，得
\[
   \boxed{\qquad
    \int_{D_\rho}|k_\beta(y,y')-h_\tau(y'-y)|\,dy'
                            \le C_G w(y)\qquad(y\in D_\rho).
   \qquad}                                                       \tag{S17}
\]
\(V\mathcal R\tau^2\) 大于固定小常数时，(S12) 及酉比值有界直接给 (S17)。最后对非负对称核 \(|k_\beta-h_\tau|\) 的双积分用 Cauchy，各取一次 (S17)，得 (S10)。若不用外圈而直接把 \(D_\rho\) 外的自由核尾视作小量，在内球边界附近会失效。

因而对 \(\lambda\le\rho\)，把两端再压缩到 \(D_\lambda\) 后，算子范数误差至多
\[
                      C_G\mathcal R(\lambda^2+V/\beta).
\]
在有界长宽比三维盒，只要 \(\lambda=o(1),\,V=o(\beta)\)，这个绝对误差趋零。若比较的首值本身随盒增大而趋零，仍要另核绝对误差与该首值的比。此处不由绝对界自动推出相对谱误差。
