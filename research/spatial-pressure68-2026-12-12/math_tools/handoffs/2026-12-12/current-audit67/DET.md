# 扭转低模扣除后的高频行列式

用 [第 62 轮 FOURIER](../variance62/FOURIER.md) 的符号。四条偶周期在 \([m,2m]\)，\(N\) 是四维点数，\(\ell=\log(2m)\)。原群维数 \(d\)。固定交换四元组 \(a_i\)，其共同中心化子 Lie 代数 \(\mathfrak h\) 维数为 \(k\)。常值 \(b_i\in\mathfrak h,\ m\max |b_i|\le d_a\) 足够小。取
\[
 G=G_b,\quad C=C_b,\quad \Delta_b=G^*G\text{ 在 }W\text{ 上},\quad
 \Pi=I-G\Delta_b^{-1}G^* .
\]
沿用该文的真实 Hessian \(D_b\)、背景面距 \(f_b\)、[GAUGE (17)](../variance62/GAUGE.md) 的微分方阵 \(M_b(0)\)。则
\[
 \boxed{\quad \log|\det M_b(0)|-\tfrac12\log\det D_b
    = -d N I_\infty-2k\log m+
                   O_a(1+N f_b/m+N f_b^2\ell).\quad}               \tag{E1}
\]
\(I_\infty\) 是标量普通四维 \(\log\lambda\) 的 Brillouin 区积分。特别地 \(2k\log m\) 只看该图被舍去的常值顶点维数。

## 1　由横向 Hessian 到顶点行列式

先证左边为
\(-\log\det\Delta_b+O_a(N f_b/m+N f_b^2\ell)\)。
在每个非零扭转频率 \(p\) 上写 \(\kappa^2=\lambda(p)=\sum_i(2-2\cos p_i)\)。以下使用 [VOLUME (25)–(27)](../variance62/VOLUME.md) 的逐块恒等式和绝对误差，写明两侧估计。\(C G\) 的范数为 \(O(f_b)\)，因为规变只共轭真实面。Hodge 矩阵
\(\mathcal L=C^*C+GG^*\)
按右端点标号为四份 \(\Delta_b\) 加没有方向对角的 \(O(f_b)\) 扰动。逐块相对扰动 \(O_a(f_b/\kappa^2)\) 一致小于 \(1/2\)，故
\[
                 \log\det\mathcal L=4\log\det\Delta_b+
                                             O_a(N f_b^2\ell).
\]
将 \(G\Delta_b^{-1/2}\) 和 \(\Pi\iota_E T^{-1/2}\) 并为正交基，\(T=\iota_E^*\Pi\iota_E\)。\(T\) 一致可逆，因为 \(\|(G-G_0)(p)\|\le C d_a/m\) 且 \(\kappa\ge c_a/m\)。第一对角块为 \(\Delta_b+O_a(f_b^2/\kappa^2)\)，非对角块为 \(O_a(f_b)\)，其余对角块为 \(T^{-1/2}B T^{-1/2}\)，其中 \(B=\iota_E^*\Pi C^* C\Pi\iota_E\)。两个对角块都与 \(\kappa^2 I\) 可比。对数行列式中去掉非对角块和第一块的余项至多付 \(C_a\sum_{p\ne0} f_b^2/\kappa^4\le C'_a N f_b^2\ell\)，由归一后对数级数或 Schur 补。于是
\[
               \log\det B=3\log\det\Delta_b+
                        \log\det T+O_a(N f_b^2\ell).
\]
由列消元 \(|\det M_b(0)|^2=\det\Delta_b\det T\)。

为换回 \(D_b\)，由 \(\|C(I-\Pi)\iota_E\|\le C_a f_b/(m\kappa^2)\) 与 \(\|C\iota_E\|\le C_a\kappa\)，投影给 \(\operatorname{Tr} D_b^{-1}(B-\iota_E^*C^*C\iota_E)\) 的绝对代价至多
\[
       C_a\sum_{p\ne0}\left(\frac{f_b}{m\kappa^3}
                       +\frac{f_b^2}{m^2\kappa^6}\right)
                    \le C'_a N(f_b/m+f_b^2).
\]
真实 Hessian 的额外迹 \(\operatorname{Tr}(R_b K_b)\) 由原 (27) 同样上控。具体地，面乘积二阶导乘 \(P-I\) 后，局部协方差用普通无限格零背景值代替，导数也取零背景，每面误差 \(O_a(f_b/m)\)。此时颜色收缩为实数倍的 \(\sum e_\alpha^2\)，它是 Hermitian，与 \(P-I\) 的反 Hermitian 部分实正交，所余是 \(O(f_b^2)\)。逐块 \(D_b^{-1/2}(B-D_b)D_b^{-1/2}\) 范数至多 \(C_a f_b/\kappa^2\)，所以一阶迹后的误差仍至多 \(C_aN f_b^2\ell\)。合并得到本节结论。以上没有要求 \(b_i\) 两两对易。

## 2　平移网格中的标量抵消

令 \(p_i=(2\pi j_i+\theta_i)/l_i\) 取一份联合颜色上的移位网格，零频若存在就舍去。对任意 \(1\le|\nu|\le4\)，
\[
 \begin{split}
 \sum_{p\ne0}\log\lambda(p)
    &= N I_\infty+2\,1_{\theta=0}\log m+O_a(1),\\
 \left|\sum_{p\ne0}\partial^\nu\log\lambda(p)\right|
    &\le C_a m^{|\nu|}.                                             \tag{E2}
 \end{split}
\]
选半径 \(c_a/(2m)\) 的小球，内部没有非零网格点。在更小的同心球把 \(\log\lambda\) 改为常值 \(-2\log m\)，中间以固定光滑缩放函数连接。积分变化 \(O_a(m^{-4})\)，因为 \(\log(m^2\lambda)\) 在缩放小球上的对数可积。改过的函数记 \(\psi\)，任意固定 \(j>4\) 有 \(\|\nabla^j\psi\|_1\le C_{a,j}m^{j-4}\)，由近零导数界 \(C_j |p|^{-j}\) 和过渡带直接积分。用 Fourier 级数求移位网格和。除均值外只剩频率 \(n=(l_i z_i)_i\)，\(z\ne0\)，相位模长一。取 \(j>|\nu|+4\)，误差至多
\(C_{a,j}N m^{j-4}\sum_{z\ne0}|n|^{|\nu|-j}\le C'_a m^{|\nu|}\)。
导数积分为零，原函数略去的零点值为 \(-2\log m\)，故得 (E2)。取 \(\nu=0\) 的误差估计给第一行。

## 3　非交换平移到四阶

固定一个联合颜色空间，因 \(b_i\in\mathfrak h\)，\(B_i=-\mathrm i\operatorname{ad}b_i\) 保持该空间且为 Hermitian。写 \(g(u)=2-2\cos u\)。则
\[
             \Delta_b(p)=\sum_i g(p_i I+B_i).
\]
在 \(\max |B_i|\le C d_a/m\) 处展开
\(\operatorname{Tr}\log\Delta_b(p)\)。由于 \(\kappa\ge c_a/m\) 且 \(|g'|\le C\kappa\)，到四阶之后总余项每频率至多 \(C_a(m\kappa)^{-5}\)，求和 \(O_a(1)\)。例如在 \(B_i\) 前乘一个复参数，在半径 \(c\kappa/\max |B_i|\) 内对 \(\log\big(\Delta_b(p)/\kappa^2\big)\) 使用收敛级数，即给此界。

对次数一至四，先把所有 \(B_i\) 视作交换，标量 Taylor 的每个多重指标 \(\nu\) 给出
\[
      \frac{\partial^\nu\log\lambda(p)}{\nu!}
                   \operatorname{Tr}\operatorname{Sym}(B^\nu),
\]
其中 \(\operatorname{Sym}\) 取所有次序的平均。按 (E2) 求和均为 \(O_a(1)\)。真实展开与此式的差可逐阶控制。记 \(A_j=\sum_i g^{(j)}(p_i) B_i^j/j!\)。一次、二次，以及三次中的 \(A_1^3,A_1A_2\) 在迹下与对称化相同。四次的 \(A_1^4,A_1 A_3,A_4\) 亦然。剩余仅有 \(A_2^2/\kappa^4\) 和 \(A_2 A_1^2/\kappa^6\) 的迹。后者对两个一次因子的指标 \(j,l\) 可先对称。用
\[
 \operatorname{Tr}\!\left(B_i^2\frac{B_jB_l+B_lB_j}2
                           -B_iB_jB_iB_l\right)
               =-\tfrac12\operatorname{Tr}([B_i,B_j][B_i,B_l])
\]
即可控制与完全对称化的差，前者取 \(j=l\) 即可。故总差每频率至多 \(C f_b^2/\kappa^4\)。这里用
\(\|[B_i,B_j]\|\le C|[b_i,b_j]|\)
和
\[
                 f_b^2\asymp\sum_{i<j}|[b_i,b_j]|^2.               \tag{E3}
\]
为证 (E3)，先把 \(e^{b_i}e^{b_j}e^{-b_i}\) 写成 \(e^{e^{\operatorname{ad}b_i}b_j}\)。指数小球内弦距与李差可比，且 \((e^{\operatorname{ad}b_i}-I)b_j\) 等于 \([b_i,b_j]\) 乘一个接近恒等的可逆算子。背景的扭转因子与这些常值都对易。

对全部联合颜色求和，包括共轭颜色，得到
\[
             \log\det\Delta_b
              =d N I_\infty+2 k\log m+O_a(1+N f_b^2\ell).
\]
移位为零的复重数总和恰为 \(k\)。结合第 1 节即证 (E1)。
