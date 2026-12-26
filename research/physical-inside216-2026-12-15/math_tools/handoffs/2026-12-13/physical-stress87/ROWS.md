# 每个尺度只需一条预先指定的四点行

沿用 [EUCLIDEAN (113)–(118)](EUCLIDEAN.md) 的 \(D_R,r,j,k,n,N=n^3\)、时间节点 \(t_i\) 和矩阵 \(G_4\)。下面用**一条空间涂抹后的四点行**代替每个尺度对所有方向的矩阵上界。系数与相及动力学无关，有理节点时全为有理数。不需要对观测矩阵求逆。实际通过与否仍未知。

## 1　原行和端点判据

取 \(x_i=t_i/r\in[1,2]\) 两两不同，定义实有理函数
\[
  P(z)=\prod_{i=1}^N\frac{z-x_i}{z+x_i-1},\qquad
  \ell_i(z)=\frac{P(z)}{P'(x_i)(z-x_i)},\qquad
  d_i=\left(\frac{n^2}{n^2+x_i}\right)^n .
\]
令
\[
 \begin{split}
 a_{ih}&=\frac{\prod_{q\ne i}(1-x_h-x_q)}
             {P'(x_i)\prod_{q\ne h}(x_q-x_h)},\\
 M_{il}&=d_i d_l\sum_{h,b}a_{ih}a_{lb}
          \frac{(1+x_h)^{-1}+(1+x_b)^{-1}}{x_h+x_b},\\
 Y_{k,j}&=\frac{r^8}{C_* C(2r)}\sum_{i,l} M_{il}\,(G_4)_{il}.
 \end{split}                                                        \tag{119}
\]
\(Y_{k,j}\) 为实数且非负。分子和分母的总插入次数相同。时间比和 \(n\) 给定后 \(M\) 完全固定。取任意固定 \(L\ge0\)，令
\[
             Y_k=\max_{0\le j\le\lfloor2\log_2 n\rfloor}
                                      2^{-2Lj} Y_{k,j}.
\]
则有
\[
 \boxed{\begin{array}{ll}
       m_D>0 &\Longrightarrow\quad Y_k\longrightarrow0,\\
       m_D=0\ \text{且 (114) 成立}
             &\Longrightarrow\quad \liminf_k Y_k>0 .
 \end{array}}                                                       \tag{120}
\]
因此，在实际混合表若已知 \(C(R)^2 C(4R)/C(2R)^3\) 于二倍列有某个有限上界，或 \(\limsup\mathcal V<\infty\)，只要有任一无界阶列 \(Y_k\to0\)，就有共同正隙。第一行不要求倍比上界。每阶用 \(O(\log k)\) 个尺度，每个尺度用 \(N=O((k\log k)^3)\) 个时间节点。空间测试仍须作真实分离配对的积分。这里 \(R=2^k t_*\)。

## 2　为什么是正的有理行

在 \(\Re z=1\) 上有
\[
            \ell_i(1+i\tau)=\sum_h\frac{a_{ih}}{x_h+i\tau}.
\]
这正是有限简单极点展开，留数为 (119)。直接分部分式得
\[
 \int_{\mathbb R}\frac1{(x_h-i\tau)(x_b+i\tau)}
                   \frac{d\tau}{\pi(1+\tau^2)}
       =\frac{(1+x_h)^{-1}+(1+x_b)^{-1}}{x_h+x_b}.
\]
例如 \((x+i\tau)^{-1}\) 的同权积分是 \(1/(1+x)\)，先取实部再积即可。因此 \(M\) 是函数 \(d_i\ell_i(1+i\tau)\) 的正 Gram，且这些函数在已给节点上有非零的对角评价，故线性无关。特别有
\[
    \frac{C_* C(2r)}{r^8}Y_{k,j}
        =\int_{\mathbb R}
            \left\|\sum_i d_i\ell_i(1+i\tau) w_i\right\|^2
                            \frac{d\tau}{\pi(1+\tau^2)} .           \tag{121}
\]
这一步没有对任何系数分别取绝对值。对实际原行若逐元素有绝对误差 \(\delta_{il}\)，简单上界仍为 \(\sum |M_{il}|\delta_{il}\)，可能很大。

## 3　用半平面插值控制原来的复时间

取 [EUCLIDEAN §3](EUCLIDEAN.md) 的向量函数，定义
\[
    F(z)=B_R(r,r+rz),\qquad
    H(z)=\left(\frac{n^2}{n^2+z}\right)^n F(z),\qquad
    I(z)=\sum_i \ell_i(z)H(x_i) .
\]
在 \(\Re z\ge1/2\) 上有固定 \(a\) 使 \(\|F(z)\|\lesssim R^a(1+|z|)^a\)。因 \(|n^2+z|\ge\max(n^2,|z|)\)，当 \(n\ge a+2\) 时，某个固定 \(A\) 给
\[
              \|H(z)\|\lesssim R^A(1+|z|)^{-2}.
\]
在半平面边界 \(|P|=1\)，内部 \(|P|\le1\)。对 \(H(w)/[P(w)(w-z)]\) 在大半圆上用留数公式，大弧令半径趋无穷时先固定本阶全部节点。半平面边界积分由上式绝对可积。得到
\[
      \|H(z)-I(z)\|\lesssim R^A |P(z)|,\qquad \Re z=1 .          \tag{122}
\]
每个节点的留数都在 \(I\) 中，故界不含插值逆矩阵范数。节点若恰在 \(\Re z=1\) 上，以连续延拓理解。向量等式可逐个单位对偶向量验证。

当 \(|\tau|\le C_0 n\)，如 (117) 所示 \(|P(1+i\tau)|\le e^{-c n}\)。且
\[
          |1+(1+i\tau)/n^2|^n\le C_{C_0}.
\]
于是由 (121)、(122)，对任意固定 \(D>0\) 有
\[
 \left(\int_{|\tau|\le C_0 n}
       \|B_R(r,2r+i\tau r)\|^2\,\frac{d\tau}{\pi(1+\tau^2)}\right)^{1/2}
      \lesssim \sqrt{Y_{k,j} C_* C(2r)}\,r^{-4}+O_D(R^{-D}).       \tag{123}
\]
原向量的 Gram 使 \(F(x_i)\) 与 \(w_i\) 的这一整组比较合法。

回到 [EUCLIDEAN §5](EUCLIDEAN.md) 的 Fourier 反演。用 (123) 替换逐点 (117) 即可。具体地 \(B_R\) 第一变量虚移无代价。对
\(a_j(\tau)=\int|\widehat P_j(\lambda,\tau)|d\lambda\)，有
\[
     \int_{\mathbb R}(1+\tau^2)a_j(\tau)^2d\tau
                              \lesssim_M 2^{-2Mj}.
\]
这由 (118) 的同一紧支撑微分估计，将固定阶数加大到同时给 \((1+|\lambda|+|\tau|)^{-5}\) 即得。故在 \(|\tau|\le C_0 n\) 先用 Cauchy–Schwarz，再用 (123)。其余仍按 (118) 的指数尾处理。最终有
\[
      \|A_R^2\Omega\|\lesssim_M
        \sqrt{Y_k C_*}\sum_{j=0}^J2^{-(M-L)j}
                    r_j^{-4}\sqrt{C(2r_j)}+O_D(R^{-D}).
\]
若 \(m_D=0\) 且 (114) 成立，由 (116) 和该节同一求和即得 (120) 第二行。

## 4　有隙时同一行会通过

若 \(m=m_D>0\)，则 \(\mathcal B_R\) 在第二个变量有 \(E_2\ge m\) 的支撑。因该变量紧邻真空，插入前的一场谱就是原剪切谱乘空间测试 Fourier 模方。对任一时间测试，若频率支撑在 \(E_2<m\)，它给零真空向量。也可先在两时间槽取独立光滑测试，再由连续性扩至联合测试。混合时各相的该剪切阈均至少为 \(m\)。

在第 3 节对 \(F(z)\) 的估计中，固定 \(2m/3<m'<m\)，可把第二个能量的平滑截断放在 \(E_2\ge m'\)。于 \(\Re z\ge1/2\) 得
\[
             \|H(z)\|\lesssim R^A(1+|z|)^{-2}
                                             e^{-3m' r/2}.
\]
每个固定阶导数的多项式代价可如前吸收。于是边界积分 (122) 带有相同的额外因子。对所有实 \(\tau\) 直接用 \(|P(1+i\tau)|\le1\)，得到 \(\|I(1+i\tau)\|\lesssim R^A e^{-3m'r/2}\)。代入 (121) 即得
\[
            Y_{k,j}\lesssim R^{2A+8}
                  \exp[-(3m'-2m-o(1))r] .
\]
这里 \(C(2r)=\exp[-2mr+o(r)]\)，且 \(r\ge R/n^2\)，所以所有 \(j\) 上一致趋零。这证明 (120) 第一行。

(113) 与 (119) 各有用途。前一式适合直接证明矩阵序，后一式将验证面缩为预先冻结的四点线性行。两种方法都保留了真实远距输入的困难。仅从原二点正性和正定的四点 Gram 不能推出所需上界。

