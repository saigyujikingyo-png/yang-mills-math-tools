# 协变 Green 估计在大盒上的一致性

2026-12-17。RT131–137。沿 [RT113–125](FORCE.md)。这一页为把格点相位加进 RT122 做准备。保留
\(J=1+\log\beta,\ d_\beta=J/\beta,\ \lambda=\beta^{-1/2},\ f=D Y,\ R=(\Delta+\lambda)^{-1}\)。
用 \(|\cdot|\) 表示**给定原场**的欧氏范数。将全格各轴分成长度在 \(r\) 和 \(3r\) 之间的段，\(r=\lfloor L/\beta^4\rfloor\)，以起点给边分盒。每盒 \(\Lambda\) 的点数 \(v_\Lambda\asymp v=r^4\)。所有常数容许固定倍邻域的放宽。存在光滑 \(0\le\chi\le1\) 满足
\[
 \Pr(\chi\ne1)\le e^{-cV/\beta^{22}},\qquad
 |D\chi|\le {\rm poly}(V,\beta) ,
 \tag{RT131}
\]
在其支撑里每盒都有
\[
 \begin{aligned}
 \sum_{i\in\Lambda}|(R f)_i|^2&\le C v ,\\
 \sum_{i\in\Lambda}
 \big[|(E R f)_i|^2+ |(R E)_{i,\bullet}|^2+
                  |((D R) f)_{i,\bullet}|^2\big]&\le C v\,d_\beta.
 \end{aligned}                                                     \tag{RT132}
\]
最后一项指矩阵第 \(i\) 行，列为配置导数方向 \(l\)，元素 \(((D_l R) f)_i\)。盒可取逐轴对齐的 \(4\) 的倍数。总点数与右架坐标数仅差十二倍。

## 1　对局部二次型的高矩分部

记 \(P_\Lambda\) 为到盒内所有边分量的对角投影，\(A_\Lambda=R P_\Lambda R,\ q_\Lambda=\langle f,A_\Lambda f\rangle_{\rm point}\)。本节少写下标。由 RT117 的标量支配，若距离超过 \(r\)，任一行在这些列上的绝对和上端为
\[
 C\lambda^{-1}\left(\frac8{8+\lambda}\right)^r .
\]
因为几何级数前 \(r\) 项不能到达。该量乘任意固定次 \(V,\beta\) 的幂仍趋零。特别 \(A\) 作用后在离盒 \(r\) 外的坐标，可在下述逐场**求和**中留出 \(o(1)\)，高矩在逐场求和之后取。逐场
\[
 |f_i|\le C\sqrt\beta,\quad |(R f)_i|\le C\beta,\quad
 |A f|\le \lambda^{-1}\sqrt q,\quad
 |Dq|\le C\sqrt\beta\,|A f|.                                     \tag{RT133}
\]
末式因 \(D_i q=2\langle A f,M e_i-K_i R f\rangle_{\rm point}\)，\(M\) 有固定算子上端，\(K_i\) 局部且范数 \(\le C/\sqrt\beta\)。

给整数 \(p=\lfloor v/\beta^3\rfloor\)，取全体盒的 \(Q=\max_\Lambda\|q_\Lambda\|_{L^p(\rho)}\)。在 RT120 的分部中用 \(q^{p-1}A f\)，有
\[
 E q^p= E q^{p-1}\left[
 {\rm Tr}(A M)-\sum_i (R K_i A f+A K_i R f)_i\right]
      +(p-1)E q^{p-2}\langle Dq,A f\rangle_{\rm point}.
 \tag{RT134}
\]
本式 \(E\) 无下标时按期望，曲率矩阵 \(E\) 只作矩阵乘法。最后一项按 RT133 绝对值至多 \(Cp\beta^{3/2} E q^{p-1}\)。

给每个 \(\Lambda\) 写 \(w_\Lambda=\sum_{p'\ {\rm 在盒及固定邻层}}|1-U_{p'}|^2\)，面指标写 \(p'\)。SH34 给 \(\|w_\Lambda\|_{L^p}\le C v/\beta\)。确实 \(\Pr(\beta w_\Lambda>Av+t)\le e^{-ct}\) 对固定充分大的 \(A\) 成立，积分尾得到 \(C(v+p)\)。这也适用于离盒 \(r\) 内的邻层，或相交的固定多个盒的并。由 RT115，
\[
 \|[{\rm Tr}(A M)]_+\|_{L^p}
    \le C v +CJ\left\|\sum_{j:\,{\rm dist}(j,\Lambda)\le r+C}
                       \sum_{p'\ {\rm 邻}\ j}|1-U_{p'}|\right\|_{L^p}
                          +o(1)\le C' v .
\]
先按循环迹对 \(\Delta\) 用 \(R\Delta R\le R\)，对 \(-GG^*\) 略去非正数；余项 \(A_{ij}\) 在近处至多 \(CJ\)，远处用前述几何尾。上端的 \(J/\sqrt\beta\) 有界。两项导数的绝对求和分别满足
\[
 \begin{aligned}
 \sum_i|(R K_i A f)_i|
       &\le C\sqrt{v/\beta}\,|A f|+o(1),\\
 \sum_i|(A K_i R f)_i|
       &\le CJ\sqrt{v/\beta}\left(\sum_{\Lambda'\ {\rm 邻}\ \Lambda}
                                      q_{\Lambda'}\right)^{1/2}+o(1).
 \end{aligned}
\]
前式在 \(A f\) 上限到 \(r+C\) 邻域，后式在 \(A\) 上限到同一邻域，\(\Lambda'\) 至多固定多个。指定局部的 \(R_{ij},A_{ij}\) 分别只用 \(C,CJ\)。给 \(Q\) 达到最大的一盒，在 RT134 用 Hölder，再除以 \(Q^{p-1}\)（若为零即完），得
\[
 Q\le C(v+\sqrt{vQ}+p\beta^{3/2})\le C'v+\tfrac12 Q .
 \tag{RT135}
\]
因此固定充分大的 \(C_0\) 使 \(\Pr(q_\Lambda>C_0v)\le e^{-cp}\)。所需只是**多项式多个**盒的并集，不是对数目为 \(e^{cV}\) 的事件逐一取并。

## 2　大面数目及光滑截断

取 \(A\) 固定大，若盒内某个位置有 \(\beta|1-U_{p'}|^2>A J\)，把该面算作例外。对任意 \(l\) 个固定不同的面，SH34 使它们全例外的概率 \(\le (C e^{-c A J})^l\)。取 \(l=\lceil v/\beta^4\rceil\) 和 \(\binom{Cv}l\le(Cev/l)^l\)，得任一盒及固定邻层的例外数超过 \(l\) 的概率至多 \(e^{-cl}\)。在 \(A J\) 与 \(2 A J\) 间用固定光滑非降截断代替指标，再把截断和、\(w_\Lambda\) 及 \(q_\Lambda\) 分别按阈值 \(l,\ C_0v/\beta,\ C_0v\) 截到零一之间，超两倍为零。对全部盒取乘积。各导数逐场有多项式上端，因 \(R\) 有 \(\lambda^{-1}\) 上端，RT133 逐场成立，盒数至多多项式。合并 \(v\asymp V/\beta^{16}\) 后得 RT131，指数保留了余量。

在支撑上，\(E R f\) 对非例外行用 \(|E_{ij}|\le C\sqrt{d_\beta}\) 加第一行。每个大面只影响固定行，例外行用 \(|(Rf)_i|\le C\beta\) 加例外数，费用 \(C\beta^2l\le Cv/\beta^2\)。对 \(R E\)，先把 \(E\) 的非零列限在离盒至多 \(r+C\) 处，其余用几何尾。每列平方按 RT117 付 \(C J\) 乘该列 \(E\) 的平方，列平方总和用邻近各盒的 \(w_{\Lambda'}\)。最后对 \((D_iR)f=-R K_i R f\)，限 \(i\) 在同一邻域内，用 RT118 第二项及该邻域的 \(q_{\Lambda'}\)。由此证 RT132。各非负项本身在单个格点上的平方还分别有 \(C\beta^2\) 的逐场粗上端，最后一个可用
\[
 \sum_l |(R K_l R f)_i|^2\le C\beta
              \sum_j|R_{ij}|^2\le C\beta J .
\]

## 3　空间 Green 算子的乘子估计

按 RT19 的粗格，给每个粗点非负数 \(c_x\)。假设每个上述盒内 \(\sum c_x^2\le C v a\)，逐点 \(c_x\le C\beta\)，其中 \(a=1\) 或 \(a=d_\beta\)。对任意实列 \(b_x\) 满足 \(|b_x|\le c_x |v_x|\)，则有逐场
\[
 \sum_{\theta\ne0}\frac{|\widehat b(\theta)|^2}{\omega_\theta}
                \le C a L^2\sum_x|v_x|^2 .                      \tag{RT136}
\]
证明如下。先用质量 \(L^{-2}\) 的逆，非零频只改绝对常数。其卷积核 \(K\) 非负，
\[
                   K(x,y)\le C/(1+{\rm dist}(x,y))^2.            \tag{RT137}
\]
给出核对。连续时间最近邻热核 \(p_t\) 按 SH39 的 Fourier 和至多 \(C[(1+t)^{-2}+1/V]\)。在离起点距离 \(s\ge1\) 处，按两半卷积，至少一半位移 \(\ge s/2\)。开提升上各坐标为两个独立 Poisson 计数之差，其矩母函数 \(e^{2t(\cosh z-1)}\) 给尾 \(C e^{-c\min(s,s^2/t)}\)，取 \(|z|=c\min(1,s/t)\) 即可。故上述热核上端可再乘这个尾因子和常数。将 \((1+t)^{-2}\) 项分 \(0\) 到 \(s\)、\(s\) 到无穷积分，后者换元 \(s^2/t\)，得到 \(C/s^2\)。常数项乘 \(e^{-t/L^2}\) 积分至多 \(C/L^2\)，证 RT137。

于是 \(\sup_x\sum_y K(x,y)c_y^2\le C(\beta^2 r^2+a L^2)\le C'a L^2\)。近距 \(O(r)\) 按逐点上端，远距按双倍半径分带，每个半径 \(s\ge r\) 带遇至多 \(C(s/r)^4\) 盒。最后在核二次型中用
\(2 c_x |v_x|c_y |v_y|\le c_y^2|v_x|^2+c_x^2|v_y|^2\)。
即得 RT136。允许 \(c_x\) 为固定邻域内任意这些合格行范数的平方和再开根，\(v_x\) 同样可带有限列或全部导数槽。
