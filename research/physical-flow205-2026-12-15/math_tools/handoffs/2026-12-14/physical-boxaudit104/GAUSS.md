# 有限 \(\beta\) 的解析余项

采用 [主文](README.md) 及 [小作用图](SMALL.md) 的符号。以下证明有常数 \(C_0,C\) 使 \(\beta\ge C_0R^4\) 时
\[
 \left|F''(0)-\beta(S(B))''(0)
         -\left.\big(\tfrac12\log\det W_z-\log\det D_z\big)''\right|_0\right|
                  \le C R^4/\beta .                                \tag{1}
\]
难点是一次收缩的低频放大。若仅把三次作用量按绝对值逐面求和，会损失体积幂。

## 1　固定截面上的高斯坐标

记 \(E=\ker d_0^*\)，\(K_z=H_z|_E\) 为压缩二次型，\(K=K_0\)，\(n=\dim E\)。矩阵一律在实正交基中复化，解析公式中的转置不作共轭，范数使用 Hermitian 内积。面函数实解析延拓为
\(1-(\operatorname{Tr}P+\operatorname{Tr}P^{-1})/(2\dim\rho)\)。
下文在复盘 \(|z|\le z_0\) 上工作，\(z_0>0\) 充分小，与 \(R\) 无关。

由 [主文 §3](README.md)，\(W_z=\mathcal L_z+bV_z+b^2R_z\)，其中 \(V_z,R_z\) 一致有界。每个协变差相对于自由差只改动 \(O(|z|/R)\) 倍的相邻值。又 \(d_z^*a=(d_z^*-d_0^*)a\) 对 \(a\in E\) 成立。故由 Poincaré
\[
 \left\|K^{-1/2}(K_z-K)K^{-1/2}\right\|\le C|z|.
\]
令 \(\iota:E\to\) 内边空间为嵌入，置
\[
 T_z=(K^{-1/2}K_zK^{-1/2})^{-1/2},\quad
 A_z=\iota K^{-1/2}T_z,\quad
 C_z=A_z A_z^{\mathsf t}=\iota K_z^{-1}\iota^{\mathsf t}.
\]
逆平方根取单位元处的级数分支。\(T_z,T_z^{-1}\) 一致有界，\(A_z\) 从欧氏范数到能量范数的算子范数有一致上下界，从欧氏到二范数至多 \(CR\)，每行二范数至多常数，最后一项用 [SMALL (1)](SMALL.md)。

实小 \(z\) 时把截面坐标写成 \(a=\beta^{-1/2}A_zy\)，\(y\) 服从标准 \(n\) 维实高斯。定义
\[
 \begin{split}
 j_z(a)&=\log(J_z(a)/J_z(0)),\\
 N_z(a)&=S(\exp(a)B(z))-S(B(z))-\tfrac12 a^{\mathsf t}K_za,\\
 f_z(y)&=j_z(a)-\beta N_z(a).
 \end{split}                                                       \tag{2}
\]
上式的 \(K_z\) 作用于截面坐标。\(j_z\) 由 [SMALL §3](SMALL.md) 的相对矩阵 \(M_z(0)^{-1}M_z(a)\) 的迹对数定义。选小固定能量半径 \(r\) 后，(2) 在 \(\|a\|_K\le r\) 上解析。真实截断积分除以
\[
     e^{-\beta S(B(z))} J_z(0)(2\pi/\beta)^{n/2}(\det K_z)^{-1/2}
\]
就得到 \(E_y[\chi(\|a\|_K^2/r^2)\exp f_z(y)]\)。此式仅在实轴用于换元。以下构造固定积分域的解析近似，避免把非解析截断带入复盘。

## 2　Jacobian 的二次界及一次系数

对能量小球内的 \(a\) 有
\[
 \left|j_z''(a)[h,k]\right|\le C\|h\|_2\|k\|_2,\qquad
 j_z'(0)[a]=\sum_e\ell_e(z)a_e,\qquad
                       |\ell_e(z)|\le C/R .                         \tag{3}
\]
本节导数作用于 \(a\)。对第一式，\(M_z(a)^{-1}\) 一致有界。\(M'_z(a)[h]\) 的边行范数至多 \(C|h_e|\)，因 \(D_0^{-1/2}\) 逐行二范数由 (1) 型 Sobolev 控制。二次导数的行范数至多 \(C|h_e|\,|k_e|\)。迹对数二次导数的双插入用 Hilbert–Schmidt 不等式，单插入按行配对即可。

对一次系数，记 \(L_z=d_0^*d_z\)，\(S_z^+\phi(e)=\operatorname{Ad}_{B_e}\phi(e^+)\)，\(S^-\phi(e)=\phi(e^-)\)。从 \(M_z(a)\) 提出 \(\operatorname{dexp}_a\)，其迹对数导数在零点为零。再将截面列消去，剩余行列式正比于
\(\det(d_0^*\operatorname{dexp}_a^{-1}d_{\exp(a)B})\)。利用
\(\operatorname{dexp}_a^{-1}=I-\operatorname{ad}_a/2+O(a^2)\)，
\[
 j_z'(0)[a]
     =\tfrac12\operatorname{Tr}
        [(S_z^++S^-)L_z^{-1}d_0^*\operatorname{ad}_a] .             \tag{4}
\]
零场下括号前部为标量色矩阵，\(\operatorname{tr}\operatorname{ad}_{a_e}=0\)。复盘上 \(D_0^{-1/2}L_zD_0^{-1/2}\) 与单位阵相差 \(O(|z|)\)。对单位点向量 \(e_x\)、单位边向量 \(e_u\) 有
\[
 \|d_0L_z^{-\mathsf t}e_x\|_2\le C,\qquad
 \|D_0^{-1}d_0^*e_u\|_2\le C .
\]
第一界由归一化和 Sobolev。第二界将正弦特征函数逐边作差，每项绝对值至多 \(C R^{-2}\sqrt{\lambda}\)，故平方和至多 \(C R^{-4}\sum_{\lambda}\lambda^{-1}\le C\)。因此
\[
 \left|e_x^{\mathsf t}(L_z^{-1}-D_0^{-1})d_0^*e_u\right|
  =\left|(d_0L_z^{-\mathsf t}e_x)^{\mathsf t}
              (d_z-d_0)D_0^{-1}d_0^*e_u\right|\le C/R.
\]
代入 (4)，并用 \(S_z^+-S_0^+=O(1/R)\) 的逐边界，得 (3)。特别地 \(\|\ell\|_2\le CR\)。

## 3　协方差的局部稳定性

下文需用
\[
  |(C_z-C_0)_{uv}|\le C/R,\qquad
              \sup_u\sum_v |(W_0^{-1})_{uv}|^3\le C .               \tag{5}
\]
第一式甚至可取任意位置、颜色。为避免把细格的对数算入余项，给出谱壳细节。

按 \(W_0\) 的特征值 \(\lambda\asymp L^{-2}\) 分成不交二进频段，\(1\le L\lesssim R\)，投影记 \(P_L\)。正弦余弦基每个分量至多 \(CR^{-2}\)，一个频段至多 \(CR^4L^{-4}\) 项，故 \(\|P_L e_u\|_2\le C L^{-2}\)。\(E\) 对 \(W_0\) 不变。令
\(h_L=P_L C_0e_u\)，也可把 \(C_0\) 换成 \(W_0^{-1}\)。则
\[
 \|h_L\|_2\le C,\quad\|h_L\|_\infty\le C L^{-2},\quad
 \|\nabla h_L\|_2\le C/L,\quad
 \|h_L|_{\partial_1}\|_2\le C L^{-1/2}.                              \tag{6}
\]
差范数为各块相应的相邻差，\(\partial_1\) 指每条轴 1 直线的两个端点。末式用一维端点界
\(\|h|_{\partial_1}\|_2^2\le C(R^{-1}\|h\|_2^2+\|h\|_2\|\nabla_1h\|_2)\)，由端点平方与各位置平方比较后平均得到。由前两式插值，\(\|h_L\|_3\le C L^{-2/3}\)，二进求和给 (5) 第二式。

记 \(\Delta K=K_z-K\)。由 [主文 (D)](README.md)，除了算子范数 \(O(R^{-2})\) 的项，\(\Delta K\) 只含轴 1 的一阶联络扰动。确切地，对截面输入 \(h,k\)，这一双线性项在各块是
\[
 \sum_{x,x+\hat1\ \mathrm{均存在}}
     \{h_x^{\mathsf t}\alpha_x k_{x+\hat1}
              -h_{x+\hat1}^{\mathsf t}\alpha_x k_x\},\qquad
             \alpha_x=-b x_0 J .
\]
\(\alpha_x\) 沿轴 1 恒定，\(\|\alpha_x\|\le C/R\)。在每条线望远镜求和，将差都放在 \(k\) 上，绝对值至多
\[
    \frac C R\big(\|h\|_2\|\nabla_1 k\|_2+
                  \|h|_{\partial_1}\|_2\|k|_{\partial_1}\|_2\big).   \tag{7}
\]
也可对调 \(h,k\)。对两个壳 \(L,L'\)，取较小的导数上界，代 (6) 后至多 \(C/(R\sqrt{LL'})\)。二进求和即 \(C/R\)，余下算子范数 \(O(R^{-2})\) 的项花费 \(O(R^{-2}\log R)\)，因为 \(\|C_0e_u\|_2\le C\sqrt{\log(2R)}\)。

为估剩余的两次扰动，取 \(h=C_0e_u\)，\(\|k\|_K\le1\)。这时 \(\|\nabla k\|_2\le1\)，\(\|k\|_2\le CR\)，端点二范数至多 \(C\sqrt R\)。由 (6)、(7) 得
\[
              \|K^{-1/2}\Delta K\,C_0e_u\|_2\le C/\sqrt R .
\]
此处及下式省去嵌入与压缩符号。恒等式
\[
 C_z-C_0=-C_0\Delta K C_0+C_0\Delta K C_z\Delta K C_0
\]
结合 \(\|K^{1/2}C_z K^{1/2}\|\le C\)，给出 (5) 第一式。该证明保留了 Neumann 端点，绝对值粗估单边差可能多出对数。

## 4　三次作用量及其收缩

写 \(N_z(a)=P_{3,z}(a)+Q_{4,z}(a)\)，第一项是齐次三次多项式，第二项从四次开始。令 \(u_p(a)\) 为面 \(p\) 上各边模长之和。局部 Taylor 展开给
\[
 |Q_{4,z}(a)|\le C\sum_p u_p(a)^4,\qquad
 \|\partial_a Q_{4,z}(a)\|_2^2\le C\sum_p u_p(a)^6 .                \tag{8}
\]
此外，在能量小球上
\[
   |N_z(a)|\le C\|a\|_K^3,\qquad
        |\partial_a^2 N_z(a)[h,k]|
                 \le C\|a\|_K\|h\|_K\|k\|_K .                     \tag{9}
\]
为核对三次界，可把面价写成面矩阵减一的实弦距平方的一半，作实双线性解析延拓。背景面偏差 \(O(R^{-2})\)，面矩阵的一次变化由自由旋度及 \(O(R^{-1})u_p(a)\) 控制，二次变化 \(O(u_p(a)^2)\)。故三次项的绝对值和至多
\[
 C\{(\|d a\|_2+R^{-1}\|a\|_2)\|a\|_4^2
                          +R^{-2}\|a\|_2\|a\|_4^2\}\le C\|a\|_K^3.
\]
由极化给三次项的导数界。四次以上的二次变分由 \(\sum_p u_p(a)^2 u_p(h)u_p(k)\) 控制，用四因子 Hölder 即得 (9)。

现估计**不截断的三次多项式**。设 \(Y\) 为标准实高斯，定义 \(P(Y)=P_{3,z}(A_zY)\)。有
\[
                E P(Y)=0,\qquad E\|\nabla P(Y)\|_2^2\le C R^4 .    \tag{10}
\]
令 \(\Gamma_z\) 是内边坐标中三次项的对称张量，非零三元组都在一张面内，系数一致有界。设 \(U=\Gamma_z[A_z,A_z,A_z]\)，\(v_i=\sum_j U_{ijj}\)。高斯四矩直接给
\(E\|\nabla P\|_2^2=18\|U\|_{\rm HS}^2+9\|v\|_2^2\)。
先看第一项。由 \(A_z A_z^\dagger\le C W_0^{-1}\)（此处 \(\dagger\) 是 Hermitian 共轭），在三个张量因子上依次应用正算子序，可把范数平方上界换成以 \(W_0^{-1}\) 作三次收缩的常数倍。每一固定起始三元组，与其他三元组的三份核乘积按位置求绝对值和，至多是 (5) 中三份逐行三范数的乘积。每个位置只有常数个取向、颜色和错位，故总和 \(O(R^4)\)。

再看一次收缩，先在边坐标中令
\[
             t_i=\sum_{jk}(\Gamma_z)_{ijk}(C_z)_{jk},\qquad
             v=A_z^{\mathsf t} t .
\]
零场下 \(C_0\) 的颜色部分为恒等，三次张量每个色因子由反 Hermitian 生成元的三重实迹给出。该迹是全反对称的，任意两色相同即为零，故 \(t_i(0)=0\)。局部系数 \(\Gamma_z-\Gamma_0=O(R^{-1})\)，因每条背景边离一至多 \(C/R\)。结合 (5) 得 \(\sup_i|t_i|\le C/R\)，从而 \(\|t\|_2\le CR\)，\(\|v\|_2\le CR^2\)。这证明 (10)。只控制最高阶高斯混沌会漏掉这一项。

## 5　固定积分域和指数期望

选小常数 \(\eta>0\)，取光滑径向截断 \(\rho(y)\)，在 \(|y|\le\eta\sqrt\beta\) 时为一，在 \(|y|\ge2\eta\sqrt\beta\) 时为零，一、二阶导数分别至多 \(C/(\eta\sqrt\beta),C/(\eta^2\beta)\)。使支撑上对整个复盘有 \(\|\beta^{-1/2}A_zy\|_K<r/3\)。令
\(f(y)=\rho(y)f_z(y)\)，支撑外定义为零。下列估计对整个复盘一致，令 \(s=R^4/\beta\)。
\[
 |\mathbb E f|\le Cs,\qquad
 \mathbb E\|\nabla_y f\|_2^2\le Cs,\qquad
        \sup_y\|\nabla_y^2 f\|\le 1/8 .                             \tag{11}
\]
其中最后的范数可按实、虚部各自估计。一次和三次项被偶截断后期望为零。由 (3)、(8) 及每边 \(E|a_e|^p\le C_p\beta^{-p/2}\)，其余期望绝对值至多 \(C R^4/\beta\)。一次项的梯度平方至多
\(C\beta^{-1}\|A_z\|^2\|\ell\|_2^2\le Cs\)，三次项用 (10) 乘 \(\beta^{-1}\)。其余梯度平方期望至多
\[
   C R^2\beta^{-1}E\|a\|_2^2+
   C R^2\beta E\sum_p u_p(a)^6
                        \le C R^6/\beta^2 .
\]
截断导数只在 \(|Y|\ge\eta\sqrt\beta\) 上出现。用 \(E e^{|Y|^2/4}=2^{n/2}\) 及 \(n\le CR^4\)，增大 \(C_0\) 后，任意固定多项式因子都可吸收到 \(O(e^{-c\beta})\)。对 Hessian，由 (3)、(9) 和能量范数白化，
\[
 \|\nabla_y^2 f_z\|\le C(R^2/\beta+|y|/\sqrt\beta),\qquad
 \|\nabla_y f_z(0)\|\le C R^2/\sqrt\beta .
\]
乘截断后上界为 \(C(\eta+R^2/\beta+R^2/(\eta\beta))\)，先选小 \(\eta\) 再增大 \(C_0\) 得 (11)。

下面给出所用的指数界，以免从低阶矩直接跳到指数可积性。对标准高斯和实光滑紧支 \(h\)，若 \(\nabla^2h\le I/2\)，则
\[
                     \log E e^h\le E h+E|\nabla h|^2 .             \tag{12}
\]
证明如下。令 \(\gamma\) 为标准高斯，\(\nu=e^h\gamma/E e^h\)。逐坐标将独立高斯的分位点送到 \(\nu\) 在已给前面坐标后的条件分位点，得到下三角递增映射 \(T\)。每个条件密度与一维高斯密度之比有正上下界，故映射增长至多线性，坐标分部积分合法。换元并对角逐项用 \(t-1-\log t\ge0\)，
\[
 \begin{split}
 D(\nu\|\gamma)
 &= E\{(|T(Y)|^2-|Y|^2)/2-\log\det T'(Y)\}\\
 &=\tfrac12E|T(Y)-Y|^2+
    E\sum_i(\partial_iT_i-1-\log\partial_iT_i)
 \ \ge\ \tfrac12 E|T(Y)-Y|^2 .
 \end{split}
\]
结合 \(\log Ee^h=E h(T(Y))-D(\nu\|\gamma)\)，在 \(Y\) 处 Taylor 展开并配方即得 (12)。

将 (12) 用于 \(\pm2\operatorname{Re} f,\pm2\operatorname{Im} f\)，由 (11) 得两者的双曲余弦减一期望均为 \(O(s)\)。对复数 \(w\)，
\[
 |e^w-1-w|\le C\{\cosh(2\operatorname{Re}w)-1+
                              \cosh(2\operatorname{Im}w)-1\}.
\]
例如先用 \(|w|^2e^{|\operatorname{Re}w|}/2\)，再取实虚部绝对值的较大者。于是
\[
                      H(z)=E e^{f(Y)}=1+O(s)                       \tag{13}
\]
在整个复盘成立。截断支撑与 \(z\) 无关，故 \(H\) 解析。Cauchy 估计给 \(|H'(0)|+|H''(0)|\le Cs\)。

## 6　还原真实积分

还须证明 (13) 的补集在实积分中及其两次导数均可略。对实小 \(z\)，两表达式在 \(|y|\le\eta\sqrt\beta\) 上相同。在原截断内，由 (3)、(9) 得
\[
 |f_z(y)|\le C(r+R^2/\beta)|y|^2 + C R^2 |y|/\sqrt\beta
                  \le |y|^2/8+C R^4/\beta
\]
（先减小 \(r\)，再增大 \(C_0\)）。新截断的指数也满足同一上界。对 \(z\) 微分至二次只再付固定多项式，因 \(A_z,T_z\) 的导数由较小复盘上的 Cauchy 控制，截断本身在实轴作链式求导。原截断外为零，新截断外只有常数一。故两者的积分差及前两导数至多
\({\rm poly}(R,\beta)\exp(-c\eta^2\beta+C R^4)\)，增大 \(C_0\) 后指数小。

最后加回 [SMALL §5](SMALL.md) 的图外部分。除去高斯主项后，零点积分为 \(1+O(s)\)，一、二次导数均为 \(O(s)\)。增大 \(C_0\) 使其大于 \(1/2\)，取负对数及两次导数后误差仍为 \(O(s)\)。用 [主文 (B)](README.md) 即得 (1)。全部导数先在每个有限盒上求取，没有对极限配分函数作微分。
