# 应力张量光锥谱与指定纯相点迹的独立审查

在四维正能相对论真空中，对称守恒应力张量的迹在非零光锥上没有谱权。守恒同时给出一个可直接检验点迹相关的长距离条件。用每个纯相 \(\xi\) 自身的一点函数扣除真空项，令 \(W_\xi(r)\) 为时间间距 \(r>0\)、空间位移为零的连通迹相关，则

\[
\sup_\xi\int_{r_0}^\infty r^5 W_\xi(r)\,dr<\infty
\quad(r_0>0),\qquad
W_\xi(r)=o(r^{-6})\quad(\text{每个固定 }\xi).
\]

这里的谱论与积分推导是从已公布定理得到的纸面结果，没有新增 Lean 定理。所用原始输入包括各相的张量协变、厄米性、分布守恒、场词范数，以及所选相中心化迹的算符识别。固定标签在其他相中可能有不同的一点函数。[各相应力张量](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Implement.lean#L82) · [场词范数](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Light.lean#L179) · [所选相的迹](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/HeadlineSpec.lean#L84)

## 光锥上的能量密度与迹

取 \(\eta=(+---)\)，\(s=p^2\)，\(k=|\mathbf k|\)，\(\omega=\sqrt{k^2+s}\)。质量壳测度用 \(d\lambda_s=d^3\mathbf k/[(2\pi)^3 2\omega]\)。厄米分量的 Wightman 谱组成局部有限正半定矩阵测度。先取正时间隔，全部公式均远离时序接触项。每个相的零能空间由真空张成，保证按相扣除一点函数后 \(p=0\) 处没有剩余。[各相零能投影](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Vacuum.lean#L158)

在非零光锥这条齐性轨道上，协变矩阵测度相对 \(d\lambda_0\) 有光滑协变密度。一个避免在零测集上选代表的证明是对该张量分布作 Lorentz 群平滑平均。群的作用在轨道上传递，所以用光滑紧支撑群核卷积给出光滑密度，这可由轨道映射是淹没映射在局部坐标下得到。取积分为一的群核，含张量作用的平均由协变性恰好等于原分布。现在可在标准零向量 \(p\) 处讨论密度矩阵 \(K\)。

对 \(p\) 的小群元素 \(h\)，有 \(D(h)KD(h)^*=K\)。因 \(K\ge0\)，其像空间带有一个使 \(D(h)\) 幺正的内积。例如，将通常内积通过 \(K^{1/2}\) 从 \((\ker K)^\perp\) 传到像空间。每个零旋转在有限维张量表示中都是幺幂的，幺正幺幂算子只能是恒等。守恒与张量对称性又将像空间限制在 \(\mathrm{Sym}^2(p^\perp)\)。取零标架 \(p,e_1,e_2\) 张成 \(p^\perp\)，零旋转保持 \(p\)，把 \(e_i\) 变成 \(e_i+a_i p\)。对独立的 \(a_1,a_2\) 分别比较系数，同时不变的对称二阶张量只有 \(p\otimes p\) 的倍数。因此全壳上有

\[
dW_{\mu\nu,\rho\sigma}\big|_{s=0,p\ne0}
=c_\xi\,p_\mu p_\nu p_\rho p_\sigma\,d\lambda_0,\qquad c_\xi\ge0 .
\]

一次取迹已经给零。能量自关联允许这个光锥项，横向剪切和混合迹关联均将其消去。在自由无质量标量场上取 \((\partial_\mu\partial_\nu-\eta_{\mu\nu}\Box)\phi\)，便可实现这种纵向项。此式也给出了 [既有的小群迹论证](ward.md) 的独立验证。

## 任意固定非零动量与一个剪切检验

在类时壳的静止系，守恒将张量限制在空间对称二阶张量中。按旋转群的标量和无迹对称部分分解，正矩阵核写为

\[
 \frac{\delta_{ij}\delta_{lm}}9\,d\rho_\Theta
 +\left(\delta_{il}\delta_{jm}+\delta_{im}\delta_{jl}
                 -\tfrac23\delta_{ij}\delta_{lm}\right)d\sigma,
\qquad d\sigma\ge0 .
\]

这里 \(d\sigma\) 是静止系 \(T_{12}\) 自谱，\(d\rho_\Theta\) 是连通迹自谱。它们可对 \(s\) 含离散或奇异连续部分。可以先按 \(s\) 对矩阵测度作测度分解，再将不变壳测度的归一化吸收入这两个正测度。令空间动量沿第 3 轴，纵向 boost 给出 \(T_{00}^{\rm lab}=(k^2/s)T_{33}^{\rm rest}\) 且保持 \(T_{12}\)。相应地令 \(d\beta=d\rho_\Theta/9+4d\sigma/3\)，\(h_t(k,s)=e^{-t\omega}/(2\omega)\)，则

\[
\begin{aligned}
C_{00,00}(t,k)&=k^4\int_{(0,\infty)} h_t(k,s)\,\frac{d\beta(s)}{s^2}
                +c_\xi k^4 h_t(k,0),\\
C_{00,\Theta}(t,k)&=-\frac{k^2}{3}\int_{(0,\infty)}
                        h_t(k,s)\,\frac{d\rho_\Theta(s)}s,\qquad
C_{12,12}(t,k)=\int_{(0,\infty)}h_t(k,s)\,d\sigma(s).
\end{aligned}
\]

固定 \(0<a<b\) 及 \(S>0\)。\(a\le k\le b,\ 0\le s\le S\) 对应紧四动量集。在该环带积分能量自谱，\(k^4/(2\omega)\) 有正下界，由矩阵测度局部有限性得 \(\int_{(0,S]}s^{-2}d\beta<\infty\)。这也证明 \(\int_{(0,S]}s^{-2}d\rho_\Theta<\infty\)。在高质量端可用同一环带上时间 \(t/2\) 的谱积分支配，因谱温和且有正时间阻尼。于是上式给出 \(t>0,\ k>0\) 上的连续代表。先取动量波包再让宽度趋零给出同一代表，避开了对一般分布直接定点取值的问题。类时投影与原始论文一致，光锥项由前节独立处理。[Karateev，式 3.49–3.52](https://arxiv.org/pdf/2012.08538#page=22)

由 \((\partial_t^2-k^2)h_t(k,s)=s h_t(k,s)\)，有一个适用于所有正时间间隔的检验

\[
(\partial_t^2-k^2)^2 C_{00,00}(t,k)
 = k^4\bigl[C_{\Theta\Theta}(t,k)/9+4C_{12,12}(t,k)/3\bigr].
\]

可取正时间紧支撑光滑测试，将导数移到测试函数上，以同一物理动量检验能量、迹、剪切三个重整化插入。能量密度纵向光壳系数还满足

\[
c_\xi=\lim_{t\to\infty}\frac{2e^{kt}}{k^3} C_{00,00}(t,k).
\]

极限来自对类时部分的支配收敛。任意 \(k>0\) 应给同一系数。\(c_\xi=0\) 依然容许一串正质量趋向零。

对既有层残差，令 \(L_\lambda g_n=g_{n-1}-2\cosh(\lambda)g_n+g_{n+1}\)。固定端点后 \(-L_\lambda\) 的 Dirichlet 逆具有非负元素，所以 \(L_\lambda g_n\ge-\varepsilon_n\) 给的是对 \(g_n\) 的上界，原比较方向正确。对全体固定 \(n,N\) 先完成格距、体积与测试的极限，随后在连续谱的一致有界端点 \(g_N\) 上令 \(N\to\infty\)，可得原文的指数上界。尚缺的输入是同一个 \(\delta>0\) 下各有限层的重整化负残差消失。有限盒的单个模式或有限个 \(n\) 的正号不能作这个替代。[层残差与 Green 核](layer_residual.md)

## 与相空间观测量匹配的径向矩

以下 Fourier 归一化与 \(h_t\) 对应。零空间位移意味着对 \(d^3\mathbf k/(2\pi)^3\) 积分。设 \(\Delta(r;s)=\sqrt{s}K_1(r\sqrt{s})/(4\pi^2r)\)，则 \(W_\xi(r)=\int\Delta(r;s)\,d\rho_{\Theta,\xi}(s)\)。这量与三维空间傅里叶零动量值 \(C(r,0)\) 有不同长距离幂次。[Karateev，附录 D、E](https://arxiv.org/pdf/2012.08538#page=50) · [工作组的物理点观测与相平均](https://github.com/yang-mills-group/YM/blob/main/submissions/openai-20261028/checks/TwoPointPhysicalObservable.lean#L36)

定义 \(F(y)=\int_y^\infty u^4K_1(u)\,du\)。正性、Tonelli 定理及 \(u=r\sqrt s\) 给出精确恒等式

\[
\int_{r_0}^\infty r^5W_\xi(r)\,dr
=\frac1{4\pi^2}\int_{(0,\infty)}
               F(r_0\sqrt{s})\frac{d\rho_{\Theta,\xi}(s)}{s^2},
\qquad F(0)=16 .
\]

\(K_1\) 在正轴为正，\(F\) 在任意有界闭区间有正下界，所以加正时间截断后的径向矩有限与低质量逆平方矩有限等价。高质量部分总有限，因为 \(s\ge S\) 时 \(\Delta(r;s)\le e^{-(r-r_0/2)\sqrt S}\Delta(r_0/2;s)\) 对 \(r\ge r_0\) 成立。这由核的正能量 Laplace 表示直接得到。[NIST DLMF，式 10.43.19](https://dlmf.nist.gov/10.43.E19)

这个界还可在各相间取上确界。在上述固定紧环带上，取一个四维 Schwartz 测试 \(f\)，令 \(\widehat f=1\) 于整个紧四动量集，并在稍大集外为零。各相使用同一 \(T_{00}(f)\) 场词。源码的 \(\mathrm{word\_bound}\) 给 \(\sup_\xi\|T_{00}(f)\Omega_\xi\|^2<\infty\)，因而前面的环带估计给 \(\sup_\xi\int_{(0,S]}s^{-2}d\rho_{\Theta,\xi}<\infty\)。在高质量端，固定间距 \(r_0/2\) 的未扣除两点函数随相连续，在紧相空间有界，且上界也控制扣除非负真空项后的值。[固定场词的相间一致界](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Light.lean#L197) · [固定迹标签的定义](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/TraceExtension/Centered.lean#L17)

在低质量端写 \(d\nu=s^{-2}d\rho_{\Theta,\xi}\)。乘以 \(r^6\) 后的核为 \(u^5K_1(u)/(4\pi^2)\)，对 \(r\) 求一次负导数再乘 \(r^7\) 的核为 \(u^6K_2(u)/(4\pi^2)\)。两核在整个正轴有界，固定 \(s>0\) 时随 \(r\to\infty\) 趋零。高质量部分及其导数用正时间阻尼控制。每个固定相遂满足

\[
W_\xi(r)=o(r^{-6}),\qquad
-W_\xi'(r)=o(r^{-7}),\qquad
W_\xi(r)-W_\xi(r+\ell)=o(r^{-7})\quad(\ell>0).
\]

令 \(W_n=W_\xi(t_0+n\ell)\)，\(D_n=W_n-W_{n+1}\)，\(t_0,\ell>0\)。\(W_\xi\) 单调，故 \(\sum_{n\ge1}n^5 W_n\) 由径向矩和有限个初始项控制。有限段分部求和再用 \(N^6W_{N+1}\to0\) 给出

\[
\sum_{n\ge1} n^6 D_n
=\sum_{n\ge1}\bigl[n^6-(n-1)^6\bigr]W_n <\infty .
\]

左侧差分自动消去各相不同的真空常数。两边的和有与相无关的上界，故相平均的差分也满足同一有限性。这里未把逐相的 little-\(o\) 改写成对所有相一致的 little-\(o\)。例如对质量平方 \(\alpha\downarrow0\) 的自由标量取守恒改进项 \((\partial_\mu\partial_\nu-\eta_{\mu\nu}\Box)\phi_\alpha\)，其迹谱为 \(9\alpha^2\delta_\alpha\)。在 \(r=1/\sqrt{\alpha}\) 处有 \(r^6W(r)=9K_1(1)/(4\pi^2)\)。这组连续的两点谱说明从上述紧性与一致有界性得到更强余项还需输入。

## 锐性及下一步可检验的指数矩

取广义自由标量 \(\chi\)，在选定质量单位下令 \(d\nu_\chi(s)=\mathbf1_{0<s<1}\,ds/[s\log^2(e/s)]\)。该正测度总质量为一。局部对称守恒张量 \(I_{\mu\nu}=(\partial_\mu\partial_\nu-\eta_{\mu\nu}\Box)\chi\) 的迹为 \(-3\Box\chi\)，故 \(d\rho_{\mathrm{tr} I}=9s^2d\nu_\chi\)。它测试上述二点协变、正性及守恒这组假设。将 \(I\) 识别为平移生成密度或纯杨–米尔斯应力张量需要额外条件。变元替换给

\[
W(r)=\frac9{2\pi^2 r^6}\int_0^r
       \frac{u^4K_1(u)}{\log^2(e r^2/u^2)}\,du .
\]

对 \(r\ge2\) 只取 \(1\le u\le2\) 就有 \(W(r)\ge c/[r^6\log^2(e r^2)]\)，\(c>0\)。因此该组二点假设允许无隙谱，也排除了普适的 \(O(r^{-6-\varepsilon})\) 改进。文献中 Weyl 反常的四阶位置矩对应 \(\int r^7W(r)dr\)，其流公式另有关于紫外、红外端点的条件。[Dütsch 与 Rehren，广义自由标量构造](https://arxiv.org/abs/math-ph/0209035) · [Prochazka 与 Zwicky，四阶矩及端点条件](https://doi.org/10.1103/PhysRevD.96.045011)

这个反例还可同时重现工作组所选迹场的正紫外首项。给迹谱增添 \(d\rho_{\rm UV}=A\mathbf1_{s\ge e^2}s^2\,ds/\log^2 s\)，\(A>0\)，对应的标量场谱增量为 \(d\rho_{\rm UV}/(9s^2)\)，仍然温和且非负。低质量谱和长距离下界保留。令 \(L=\log(1/r)\)，则

\[
r^8 L^2 W_{\rm UV}(r)
=\frac{A}{2\pi^2}\int_{er}^\infty
 u^6 K_1(u)\frac{L^2}{[2L+2\log u]^2}\,du
\ \longrightarrow\ \frac{48A}{\pi^2}\quad(r\downarrow0).
\]

在 \(er\le u\le\sqrt r\) 上的积分为 \(O(L^2r^3)\)。在 \(u\ge\sqrt r\) 上，有理因子至多为一且逐点趋向 \(1/4\)，而 \(\int_0^\infty u^6K_1(u)\,du=384\)。原低质量部分在短距离为 \(O(r^{-2})\)。取 \(A=\pi^2 c_\Theta/48\) 便可匹配任意给定的首项系数 \(c_\Theta>0\)。这排除了单凭该短程首项和本次二点运动学输入推出迹隙的路线。[工作组所选迹的精确短程条款](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/HeadlineSpec.lean#L92)

对指定迹探针，若能在实际混合差分上对某个 \(m>0\) 证明 \(\sum_{n\ge1}n^6e^{mn\ell}D_n<\infty\)，则任一 \(0<E<m\) 的正谱权都会使和发散。由满支撑及相连续性，得到每个纯相、包括指定相的迹谱空窗。反向上，只要混合迹时间谱有阈值 \(m_*>m\)，这个加权和便有限。标量 Lorentz 质量壳在任意略高于 \(\sqrt{s}\) 的能量区间有正权，所以该空窗也对应不变质量阈值。这里取时域点迹，已有的相连续定理直接适用。已证明的值为 \(m=0\)。要取得严格正的 \(m\)，仍需非微扰动力学估计。[相传递证明](phase_support.md) · [固定物理层的残差判据](layer_residual.md)

独立脚本从静止系六个正交张量模式进行 Lorentz boost，再对一个在端点四阶消失的时间测试核作分部积分。它还用位置端与质量端两种积分核对径向矩和紫外首项的常数。可在仓库根目录运行 `python3 -B -m scalar.ward_audit`。[复核脚本](ward_audit.py)
