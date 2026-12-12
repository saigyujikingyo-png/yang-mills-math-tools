# 完整常系数动能的方向判据

本页合并 [MOMENT (E28)](MOMENT.md)、[MOTION (1100)](../small-shape73/MOTION.md)、[PROJECT (1109)](../small-shape73/PROJECT.md) 和 [KINETIC (1115)–(1116)](../small-shape73/KINETIC.md)。其中 \(c_{\rm ad}=C_{\rm Ad}\)。在这份慢算子的形式酉坐标下，记四阶的**常系数动能**为
\[
 K_{N_f}-\frac{c_{\rm ad}}{48}K
       =-\tfrac12\sum_{i=1}^3 A_i\Delta_{x_i}.
\]
这是一步负对数中 \(\kappa^4\) 的一部分。没有在这一结论里压缩其他慢能级。对任意 \(L_i\ge4\)，
\[
 \boxed{\quad L_i\le L_j,\ i\ne j\quad\Longrightarrow\quad
                  A_i\ge c_{\rm ad}V/560 .\quad}                    \tag{E34}
\]
因此至多一条轴能给非正系数，而且它必须是唯一最长轴。存在最长轴上为负的盒子，详见 [SHAPE](SHAPE.md)。

## 1　精确读数与两轴之和

置 \(\ell_i=4\sin^2(p_i/2)\)，\(\ell=\sum_i\ell_i\)，
\(g(\ell)=\coth\omega=(\ell+2)/\sqrt{\ell(\ell+4)}\)，
\[
 m_i(p)=\left(1-\frac{\ell_i}{\ell}\right)
                \left(\frac1{12}+\frac{1-\ell_i/4}{\ell}\right),
 \qquad
 \gamma_i(p)=\frac{4\ell_i(1-\ell_i/4)}{\ell^2(\ell+4)^2} .
\]
反射消去混合项。对单位颜色向量沿轴 \(i\)，有 \(\mathcal M_p=c_{\rm ad}m_i,\ \Gamma_p=c_{\rm ad}\gamma_i\)。
(E28) 的常值块 \(c_{\rm ad}/48\) 恰与 (1115) 相消，逐频的 \(\mathcal M_p/4\) 也和 (1109) 中的 \(-\mathcal M_p/4\) 相消。故有精确恒等式
\[
 \boxed{\begin{split}
    A_i&=V b_i+c_{\rm ad}\sum_{p\ne0}
                  g(\ell)\big(m_i/2-\gamma_i\big),\\
    D_i&:=\sum_{p\ne0} g(\ell)\big(m_i/4-\gamma_i\big),\\
    A_i-c_{\rm ad}D_i
       &\ge R_{\rm el}(\zeta^{i,a})-c_{\rm ad}/48
        \ge c_{\rm ad}V/560 .
 \end{split}}                                                       \tag{E35}
\]
最后一行用 \(g\ge1\) 和 (E32)。本页 \(D_i\) 为辅助和，与二阶势系数无关。

给定不同两轴 \(i,j\)，写 \(s=\ell_i,t=\ell_j\)，则
\[
 \begin{split}
 \ell(m_i+m_j)
    &=2+\ell/6-(s+t)(1/\ell+1/3)+(s^2+t^2)/(4\ell)
       \ \ge\ 1-\ell/24,\\
 4\ell(\gamma_i+\gamma_j)&\le16/(\ell+4)^2\le 1-\ell/24 .
 \end{split}
\]
第一处用 \(s^2+t^2\ge (s+t)^2/2\)，所得右侧随 \(s+t\) 在 \([0,\ell]\) 递减。末处由 \(16/(\ell+4)^2\) 在 \([0,12]\) 的端点值和凸性得到。于是 \(D_i+D_j\ge0\)。要从和的结论回到单个短轴，需要确定差的次序。

## 2　有限环热核的对数导数

定义
\[
  h_n(a)=\frac1n\sum_{b=0}^{n-1}e^{-4a\sin^2(\pi b/n)} .
\]
对整数 \(4\le n<m\) 和 \(a>0\)，有
\[
       h_n'(a)/h_n(a)>h_m'(a)/h_m(a).                              \tag{E36}
\]
这里给出有限维证明。用 \(u_j^{(n)}(a)\) 表从 0 出发的 \(n\) 周期核，满足
\(\dot u_j=u_{j+1}+u_{j-1}-2u_j\)，\(u_j(0)=\mathbf1_{j=0\bmod n}\)。
由有限 Fourier 变换，\(u_0^{(n)}=h_n\)。正时间所有项正，且关于 0 对称。

记 \(q=\lfloor n/2\rfloor\)。对 \(0\le j<q\)，有 \(u_j^{(n)}>u_{j+1}^{(n)}\)。事实上 \(d_j=u_j-u_{j+1}\) 满足同一热方程，边界 \(d_{-1}=-d_0\)，偶数环有 \(d_q=-d_{q-1}\)，奇数环有 \(d_q=0\)。闭合的有限矩阵在非对角上非负且连通，初值为第一坐标向量。给对角加足够大的正数后用指数级数，得到全部分量严格为正。

在三角域 \(0\le i<j\le q\) 置
\[
 W_{ij}=u_j^{(n)}u_i^{(m)}-u_i^{(n)}u_j^{(m)}.
\]
该表初值全零，导数为两坐标热算子之和。对角边界 \(W_{ii}=0\)，左边界 \(W_{-1,j}=W_{1,j}\)，右边界满足
\[
 W_{i,q+1}-W_{i,q}
   =(u_{q+1}^{(n)}-u_q^{(n)})u_i^{(m)}
      +u_i^{(n)}(u_q^{(m)}-u_{q+1}^{(m)})>0 .
\]
\(n\) 偶时第一项正，\(n\) 奇时 \(m\ge 2q+2\) 故第二项正。两项均非负。把右边界改为 \(W_{i,q}\) 并将差当作边界源项，所得矩阵仍在非对角上非负且连通。由变常数公式，正时间 \(W_{01}>0\)。于是
\(h_n'/h_n-h_m'/h_m=2W_{01}/(h_n h_m)>0\)，即 (E36)。

## 3　由两轴次序推出 (E34)

固定第三轴的 \(y=\ell-s-t\)。直接整理得
\[
 \begin{split}
 g(\ell)\big[(m_i-m_j)/4-(\gamma_i-\gamma_j)\big]&=(t-s)F_y(\ell),\\
 F_y(\ell)=g(\ell)\left[
  \frac1{48\ell}+\frac1{4\ell(\ell+4)}
   +\frac8{\ell^2(\ell+4)^2}
   +\frac{y}{16\ell^2}+\frac{y}{\ell^2(\ell+4)^2}
                    \right].
 \end{split}                                                        \tag{E37}
\]
对 \(\ell>0\)，括号内各项都是正测度的 Laplace 变换。对 \((\ell+b)^{-r}\) 用
\(\int_0^\infty a^{r-1}e^{-a(\ell+b)}\,da/(r-1)!\)，乘积对应测度卷积。
而 \(g=(1-4/(\ell+2)^2)^{-1/2}\) 展开为非负幂级数，同样有正测度表示，含常值 1。故 \(F_y\) 也有这种表示，在正时间上有非零质量。

若 \(L_i=n<L_j=m\)，对正时间 \(a\) 尽取这两轴动量，有
\[
 \frac1{nm}\sum_{p_i,p_j}(t-s)e^{-a(s+t+y)}
    =e^{-ay} h_n h_m (h_n'/h_n-h_m'/h_m)>0 .
\]
若三轴全零，积分前该项恒为零，直接删去。其余项只有有限多个且对上述测度均绝对可积。故 \(D_i>D_j\)，等长时由交换对称 \(D_i=D_j\)。结合 \(D_i+D_j\ge0\) 即 \(D_i\ge0\)，再用 (E35) 得 (E34)。这里排序的对象是 \(D_i\)。未假定表示依赖的 \(b_i\) 也满足同一排序。
