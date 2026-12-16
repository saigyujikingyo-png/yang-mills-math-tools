# 第 144 轮 P2　用均值场筛选小规范和消去同一份二阶压强

2026-12-16。接 [G1–44](../physical-gauge143/README.md)。以下为原四维各向同性基本表示 \(SU(2)\) Wilson 圆的有限格推导，待独立核查。本页编号用 H。第 12 节列出直接反测、精度和适用范围。

## 1　结论

格距作一步，空间周期 \(N_1,N_2,N_3\)，\(V=N_1N_2N_3\)，时间周期 \(R\)。单位四元数的半迹为实部。正边用积概率 Haar，同一张无向基本面计一次。记
\[
 S=\sum_p(1-\operatorname{Re}P_p),\quad
 \phi_x=\arccos\operatorname{Re}\prod_{t=0}^{R-1}U_0(t,x),\qquad
 Z_R[f]=\int \exp\{-\beta S+R^{-3}\sum_x f(\phi_x)\}\,dU .
\]
全 Gauss 空间的普通一步转移首根记为 \(\lambda_{\max}\)，保留所有扇区、重数和一份首根。普通圆记为 \(\rho_R\)，\(\mathsf K(R)=Z_R[0]/\lambda_{\max}^R\)。以下 \(\int_\xi\) 是 \([-\pi,\pi]^3\) 上的归一积分，
\[
 \begin{split}
 \cosh\omega&=1+2\sum_{j=1}^3\sin^2(\xi_j/2),\\
 p_0&=3\log[(2\pi/\beta)^{3/2}/(2\pi^2)]-3\int_\xi\omega,\\
 H_R(\theta)&=-2\int_\xi\log(1-e^{-R\omega})
                  -4\int_\xi\log|1-e^{-R\omega+2i\theta}|,\qquad
 \mathcal W_R(\theta)=R^3[H_R(0)-H_R(\theta)].
 \end{split}                                                     \tag{H1}
\]

**热圆定理。** 取 \(L=\lceil\beta^3\rceil\)，各 \(N_i\ge2L\)。给定 \(B<\infty\)，对 \(\|f\|_\infty+\operatorname{Lip} f\le B\)，任取固定 \(0<\gamma<0.261\)，在
\[
                       2\le R\le \beta^{\gamma}
\]
有一致的 \(c>0\) 使
\[
 \begin{split}
 V^{-1}\log\mathsf K(R)&=H_R(0)+O(R^{-3}\beta^{-c}),\\
 {R^3\over V}\log E_{\rho_R}\exp\{R^{-3}\sum_x f(\phi_x)\}
    &=\max_\theta(f(\theta)-\mathcal W_R(\theta))+O_B(\beta^{-c}),\\
 \rho_R\{\max_x|\phi_x-\theta|\le C R\beta^{-1/2}\log\beta\}
    &\ge \exp[-(\mathcal W_R(\theta)+C\beta^{-c})V/R^3].
 \end{split}                                                     \tag{H2}
\]
H2 的第二、三行不需要首根归一，适用至 \(R\le\beta^{0.261}\)，含端点。第一行例如可取 \(\gamma=0.260\)，其误差幂可依赖 \(\gamma\)。当 \(R\to\infty\) 时 \(R^3H_R(0)\to\pi^2/15\)，
\(\mathcal W_R(\theta)\to 4\theta^2(\pi-\theta)^2/(3\pi^2)\) 一致于角。第 11 节给出同一范围上端附近的空间长程有序及反向中心奇能量上界。

**压强形式。** 设 \(b=\beta^{1/1000}\)。存在一个有限实常数 \(c_{\rm vac}\)，在
\[
                \beta^{0.249}\le R\le\beta^{0.261}
\]
及上述任意空间上一致有
\[
 \boxed{\ 
 {1\over RV}\log Z_R[f]=p_0+{c_{\rm vac}\over\beta}
   +R^{-4}\max_\theta\{R^3H_R(\theta)+f(\theta)\}
   +O_B(R^{-4}b^{-2}).\ }                                        \tag{H3}
\]
第 7 节给出 \(c_{\rm vac}\) 的收敛定义。H2 只用到它与 \(R,\theta\)、空间及带源函数无关。H3 的相合下端可限在 H2 的任意指定角窗，右侧极大值换成该角的值。第 9 节也直接给出 H2 低于此窗的推导。H3 两端保留的幂次余量没有优化。

**证明思路。** 先在较小长度 \(s\) 的规范截面上，保留条件均值场的实际作用量。对一个空间块，若提升到开时间盒后找不到小规范，就要求均值场曲率平方和大，或某根边明显偏离均值。只反射同时满足逐面上限的此类事件。整铺以后每一张面都满足上限，第一轮的条件尾和作用量可用于整铺。由此在更大的 \(r\) 上得到小规范，尽管 \(r^2\max_p|1-P_p|\) 已不受控。第二轮以线性横截面上的高斯积分为起点，用一个二次多项式换元处理三次作用，保留 \(1/\beta\) 的全部体积项。平均曲率、体积和局部近似分别在第 4、5、7 节估计。

## 2　两种长度和小图

以下只证 H3 的范围。记 \(\epsilon=\beta^{-1/2}\)，
\[
 s=\lfloor\beta^{0.240}\rfloor,\qquad r=\lceil R b\rceil,\qquad
 e=\epsilon b^2,\quad h=\epsilon b^{50},\quad D=32r .
                                                                    \tag{H4}
\]
先取各周期是 \(2D\) 的倍数。把各空间轴分段使段内顶点数为 \(D\) 的倍数，在 \([L,3L]\) 内。大盒为三段乘时间圆，空间自由边，盒内顶点数 \(M\le C\beta^{10}\)，正边数 \(E=4M-O(M/L)\)。斩去大盒间的面和边，源全在盒内。上端可删面，下端用跨盒边全部 Haar，按每张面 \(2\beta\) 支付，每顶点至多 \(C\beta/L\)。

小图的长度统一记为 \(u\in\{s,r\}\)，
\[
 \tau=1/u,\quad v(t)=t^3\min(t,R),\quad
 q=M/v(u)+M/L,\qquad J=1+\log\beta+u/R=O(b).
\]
取 \(q\) 上整无影响。下面所有常数都不随盒或中心改变。

* 第一轮 \(u=s\)。要求盒内每张面弦距至多 \(e\)。每个边长 \(O(s)\) 的开盒可沿坐标路选标架，边距一至多 \(Cse\)。取小图半径 \(d=\epsilon s b^6\)。有 \(sd=O(b^{-14})\)，\(d^2=o(e)\)。
* 第二轮 \(u=r\)。要求在每个需要的空间子盒提升到开时间后有标架使各边距一至多 \(h\)。具体要求为每只空间闭方块边长 \(D\)，时间用整数区间 \([-D,D]\)，包含所有提升的边。有了这些标架，所有边长不超过 \(10r\) 的局部盒都能取到，时间平移可先模 \(R\)。空间只需取能截到原大盒内的盒。取小图半径 \(d=\epsilon b^{60}\)。有 \(rd=O(\beta^{-0.178})\)。此轮只要求边对数在图内。

每轮都有至多 \(\exp(Cq\log\beta)\) 个符合该轮要求的真实中心 \(U^0\)。每个合格场规变到某个中心后写为 \(U(a)_j=\exp(a_j)U^0_j\)，且能使 \(a\) 落在以下截面严格内区。中心不要求平坦。概述构造及截面测度，细节与 [G9、G15–19](../physical-gauge143/README.md) 相同，说明这里变更的假设。

在空间用边长 \(\asymp u\) 的有界重叠盒，在时间用长 \(\asymp\min(R,u)\) 的开弧。帽权的相邻差至多 \(C/\min(u,R)\)。两相交标架的过渡群元沿一根边变化至多 \(Ck\)，其中第一轮 \(k=Cs e\)，第二轮 \(k=h\)。每个交叠片在一点给到 \(k\) 精度，整片误差至多 \(Cuk=o(1)\)。相同记录的两场间各局部点变换按帽权平均，四元数单位化，边的误差至多 \(Ck(1+u/R)=:d_0\)。权差项利用权差总和为零。取每份非空记录的一个原场为中心。交叠片共 \(O(q)\)，故得所列个数。

对实三色点函数定义
\[
 (D_U z)_i(x)=z(x)-\operatorname{Ad}U_i(x)z(x+\hat i),\qquad
 \Delta_U=D_U^*D_U .
\]
下标 0 表在 \(U^0\) 处。\(P\) 为 \(\Delta_0\ge4\tau^2\) 的正交列基，
\(H=D_0P(P^*\Delta_0P)^{-1/2}\)，
\(\mathcal S=(\operatorname{im}H)^\perp\)。设 \(W(a)\) 为逐边指数的左平凡化导数，即 \(\operatorname{Ad}\exp(t a_j)\) 在 \(0\le t\le1\) 的平均。面 \(p=(x,i,j)\) 的两条正向对角路积为 \(Q_1,Q_2\)，记
\[
 F_p=Q_1-Q_2\in{\mathbb R}^4,\quad
 S_Q=\tfrac12\|F\|_2^2,\quad B_U=\partial_{\rm left}F,\quad
 N_a=H^*W(a)^{-1}D_{U(a)}P,\qquad w(a)=\det W(a)\,|\det N_a| .
                                                                    \tag{H5}
\]
积分域 \(\Omega\) 是 \(\mathcal S\) 中 \(\|a\|_\infty<d\)，第一轮再加 \(\|F_0+B_0 a\|_\infty<3e\)。这是凸域。全域第一轮 \(\|F\|_\infty\le4e\)，第二轮 \(\|F\|_\infty\le Cd\)。

选光滑 \(\chi\)，在 \([0,1]\) 为零、在 \([4,\infty)\) 为一。算子
\(\mathcal L=\chi(\Delta_0/\tau^2)\Delta_0^+D_0^*\) 满足
\[
           u^{-1}\|\mathcal L\|_{\infty\to\infty}
               +\|D_0\mathcal L\|_{\infty\to\infty}\le C b^3 .
                                                                    \tag{H6}
\]
这里与 G15 的关键差别是仅需局部标架边距 \(k=o(1/u)\)。在任一长度 \(1\le t\le u\) 的提升盒，写协变差分为普通差分加范数 \(O(k)\) 的局部算子。空间端点按偶反射加倍，折返边置一。对频率 \(\Delta_0\le C/t^2\) 的函数 \(z\)，懒游走对角界给
\(\|z\|_\infty+t^2\|\Delta_0 z\|_\infty\le C v(t)^{-1/2}\|z\|_2\)。
在中心一、半径 \(2t+4\) 外零的帽上，乘帽后普通 Laplace 的右端是 \(g+\operatorname{div}j\)，
\[
 \|g\|_\infty\le C[\|\Delta_0z\|_\infty+(t^{-2}+k/t)\|z\|_\infty
                         +k\|D_0z\|_\infty],\quad
 \|j\|_\infty\le C(t^{-1}+k)\|z\|_\infty .
\]
这是展开差分平方并将乘帽的交换子写成散度加二次帽差。标量懒游走 \(n\) 步核的一、二差绝对和至多 \(C(1+n)^{-1/2},C/(1+n)\)，前者由一维二项单峰性再平均各轴步数，后者把卷积分两半。迭代到 \(t^2\) 后差一次，得中心梯度至多
\(C[t^{-1}\|z\|_\infty+t\|g\|_\infty+\log(2+t)\|j\|_\infty]\)。
取最大值吸收 \(Ctk=o(1)\)，故协变梯度行二范界为 \(C\log(2+t)/(t\sqrt{v(t)})\)。将 \(\chi(\lambda/\tau^2)/\lambda\) 分解为二进长 \(t\) 上 \(t^2g_0(t^2\lambda)\) 的和，\(g_0\) 光滑支于 \([1,16]\)。用 \(\lambda=8(1-\cos z)\) 的余弦级数到次数 \(\lceil bt\rceil\) 即得有限传播，任意固定负幂误差由分部积分保证。每行二范转一范至多乘 \(Cb^2\sqrt{v(t)}\)。右端 \(D_0^*\) 贡献 \(C/t\)，左端若再差一次用上述梯度行界。最短一项若余 \(\chi(t^2\lambda/4)/\lambda\)，此处 \(1\le t<2\)，为一致光滑的有界乘子，在零点邻域恒为零，可直接作同一余弦展开。求和得 H6。

从初始对数 \(a^0\) 解 \(z=-\mathcal L(a^0+\mathcal N(z))\)，其中新对数为 \(a^0+D_0 z+\mathcal N(z)\)。
逐边展开 \(\log(\exp z_x\exp a^0_j\exp(-\operatorname{Ad}U^0_j z_y))\)，余项至多
\(C(\|z\|_\infty+d_0)(\|D_0z\|_\infty+d_0)\)，差亦满足乘积差界。用 \(u^{-1}\|z\|_\infty+\|D_0z\|_\infty\) 范数，在半径 \(Cb^3d_0\) 球收缩，因 \(b^6u d_0=o(1)\)。新对数满足 \(H^*a=0\)，且 \(\|a\|_\infty<d/4\)。第一轮线性面约束由 \(d^2=o(e)\) 得到。

对任意非负规不变权，上端对每个覆盖类用
\[
  \exp(Cq\log\beta)(2\pi^2)^{M-E}
      \int_\Omega \Phi(U(a))w(a)\,da .                              \tag{H7}
\]
平坦中心、空间边一、时间同一缝元的下端用 \(\exp(-Cq\log\beta)\) 和 \(\|a\|_\infty<\alpha=\epsilon\log\beta\) 替换上述前因子与域。下端可只取该小图的轨道。给出 G18 的有限维换元细节，以明确在两种长度上不另付高维重数。这里 \(N_a=N_0+O(d)\)、\(N_0=(P^*\Delta_0P)^{1/2}\)、\(du=o(1)\)、点规低维数 \(3M-\dim P=O(q)\)（H10），\(M\le C\beta^{10}\)。

记 \(m=\dim P\)，取定义域中除 \(H^*a=0\) 以外的开条件，写为 \(a\in O\)。对给定场 \(U\) 积点规变 \(g\) 的积概率 Haar，令 \(a\) 是 \((g\cdot U)(U^0)^{-1}\) 各边的主对数，考虑
\[
 I_\lambda(U)=\int 1_{\{a\in O\}}\,
 \frac{1_{\{\|H^*a\|<\lambda\}}}{\operatorname{vol}_m(B_\lambda)}
                   |\det N_a|\,dg .
\]
先按 \(U\) 以规不变连续权 \(\Phi\) 积分，利用 Haar 不变性，在全边对数空间按 \(H\) 与 \(\mathcal S\) 正交分解。固定格令 \(\lambda\downarrow0\)，得到
\((2\pi^2)^{-E}\int_{\mathcal S\cap O}\Phi(U(a))w(a)\,da\)。
边界在截面零测，因为每行条件是二次不等式，恒定行严格在内。上端只需估计被覆场的 \(\liminf I_\lambda\)。设一个内区代表由 \(g_*\) 给出，在其左侧以
\(g=\exp(P y+P^\perp z)g_*\)
取群坐标，其中 \(P^\perp\) 表补基。在原点 \(y\mapsto H^*a\) 的导数为 \(N_{a_*}\)，最小奇异值至少 \(\tau\)。二范半径 \(\beta^{-40}\) 内导数变化 \(O(\beta^{-40})\)，由各行局部光滑性和正交列基即得。固定 \(\|z\|\le\beta^{-45}\)，沿原导数做压缩迭代，可覆盖 \(\|H^*a\|\le\beta^{-46}\)，且单射。内区代表由前述构造取得，所有开约束的余量大于这些位移。实际导数行列式同 \(|\det N_a|\) 之比和点指数雅可比非常数部分均在 \([1/2,2]\)，因为维数 \(O(\beta^{10})\)。\(z\) 球体积至少 \(e^{-Cq\log\beta}\)，故 \(I_\lambda\ge(2\pi^2)^{-M}e^{-Cq\log\beta}\) 对充分小 \(\lambda\) 成立，即给 H7。亦可把左端取为所有有相同内区余量的场，故可直接在规轨道空间上对可测限制使用此测度控制。具体用连续非负权先得两个有限 Borel 测度的序，再由紧空间正则性推广到可测权。

下端只用 \(u\ge R\)。对同一给定 \(U\)，把使 \(\|a\|_\infty<\alpha\) 的点规变按一片时间、间距 \(u\) 的空间网点群值分组，精度 \(\alpha\)，组数 \(\le e^{Cq\log\beta}\)。同组任取 \(g_0\)，相对群值沿每边按 \(U^0\) 搬回后相差 \(O(\alpha)\)。从网点走 \(O(u)\) 步得 \(g=\exp\psi\,g_0\)，
\(\|\psi\|_\infty\le C u\alpha,\ \|D_0\psi\|_\infty\le C\alpha\)。在这两个凸约束的整个交中，\(a(\psi)=O(\alpha)\) 逐边成立。写 \(\psi=Py+P^\perp z\)，固定 \(z\)，则 \(y\mapsto H^*a\) 导数为 \(D' W_{\rm pt}(\psi)P\)，\(D'=H^*W(a)^{-1}D_{U(a)}\)，\(W_{\rm pt}\) 为逐点指数导数。右乘 \(N_0^{-1}\) 后距一 \(O(u\alpha)\)，因为逐边有
\(D_0 W_{\rm pt}(\psi)=W_{{\rm pt},x}(\psi)D_0+O(\alpha)\)，由共轭等变及协变差分上界。故在凸约束上单射。为免按高维数乘误差，将 \(W_{\rm pt}\) 在基 \([P,P^\perp]\) 中左乘对角为一、上右块为 \(N_a^{-1}D'P^\perp\) 的三角块阵。上右块为 \(O(u\alpha)\)，因 \(H^*D_0P^\perp=0\)。所得矩阵距一 \(O(u\alpha)\)，其左上块为 \(N_a^{-1}D'W_{\rm pt}P\)。所以点 Haar 雅可比非常数部分乘 \(|\det N_a|\) 再除以实际导数行列式的绝对值，等于低维 Schur 补行列式的绝对值，至多 \(C^{3M-m}\)。按 \(y\) 换元，剩余 \(z\) 体积至多 \((C\sqrt M)^{3M-m}\)。合计 \(I_\lambda\le(2\pi^2)^{-M}e^{Cq\log\beta}\)，得到下端。若只取小图轨道，在 \(I_\lambda\) 内先用 \(\alpha'<\alpha\)。由同一局部逆，对充分小的 \(\lambda\)，可再施位移二范 \(O(u\lambda)\) 的点规使 \(H^*a=0\) 且仍在 \(\alpha\) 内。先令 \(\lambda\downarrow0\) 再令 \(\alpha'\uparrow\alpha\) 即可。

## 3　高频线性代数

以下 \(X\preceq Y\) 指实二次型次序。定义
\(G_U=B_U^*B_U+D_U D_U^*\)。按每个边方向分块的 \(\mathcal A_U\) 是两种协变 Laplace 的平均。边 \(i\) 沿 \(j\) 的搬运分别取
\(X_j(x)\) 和 \(X_i(x)X_j(x+\hat i)X_i(x+\hat j)^*\)，其中 \(X=\operatorname{Ad}U\)。本向开端用边格 Dirichlet，异向开端用自由，时间周期。采用 G11–12 的逐面恒等式
\[
 G_U=\mathcal A_U+\mathcal C_U+\mathcal R_U,\qquad
 B_U D_U z|_p=z_x F_p-F_p z_{x+\hat i+\hat j}.                     \tag{H8}
\]
\(\mathcal C\) 只有异向块，每个系数至多本面 \(C|F_p|\)，\(\mathcal R\) 只有同向块，每个系数至多 \(C|F_p|^2\)。可逐面看出，若 \(Q_1Q_2^{-1}=t+w\)，交叉系数 \(tI+[w]_\times=\tfrac12(I+\operatorname{Ad}(t+w))+O(|F_p|^2)\)，不同方向在平坦时恰抵消。

两轮均有
\[
        G_U+\tau^2 I\asymp \mathcal A_U+\tau^2 I .                 \tag{H9}
\]
这里 \(U\) 可取中心或图内任一点。把边向量按起点乘标量帽 \(\zeta\)，帽平方和一、相邻差 \(O(1/u)\)。取提升格边长 \(\asymp u\) 的盒，时间可重复，具体可在 \(mR\) 周期上做，\(m=\lceil 20u/R\rceil+1\)，将原向量重复 \(m\) 次，最后二次型除以 \(m\)。空间端点照原边界。对任一有界局部对称阵 \(A\)，
\(\sum_\zeta\langle\zeta v,A\zeta v\rangle-\langle v,Av\rangle\)
绝对值至多 \(C u^{-2}\|v\|^2\)，由两起点帽差平方和展开。每张帽在局部标架中边距一至多 \(C(k+d)=o(1/u)\)，故 \(B,D^*\) 和 \(\mathcal A\) 的一阶差分因子距平坦因子均为 \(o(1/u)\)。平坦时 \(\|Bv\|^2+\|D^*v\|^2\) 正好是各边阵列普通差分的平方和，包含本向开端的零延拓项。逐帽比较再加回 \(C\tau^2\|v\|^2\) 即 H9。此处未假设 \(u^2\|F\|_\infty\) 小。

若 \(A=\Delta_U,\mathcal A_U\)，记 \(R_A=(A+\tau^2)^{-1}\)，则
\[
 \#\{\lambda(A)\le C_0\tau^2\}=O_{C_0}(M/v(u)),\quad
     (R_A)_{jj}\le C,\qquad (R_A^2)_{jj}\le C J .                  \tag{H10}
\]
懒游走 \(I-A/16\) 的块元受标量自由端点懒游走支配。按周期或余弦 Fourier 基，对角至多 \(C/v(\sqrt n)\) 至 \(n=u^2\)，以后取 \(C/v(u)\)。在 \(n\asymp u^2\) 求迹得计数，按几何级数求和，平方逆再乘 \(n+1\) 得余二式。H9 给 \(G_U\) 的同阶低根计数及逆对角上端。平方逆的逐点界以下只对 H10 的两种矩阵使用。

在 \(\mathcal S\) 中取 \(B_0|_{\mathcal S}\) 的右奇异值 \(\ge 2\tau\) 的正交列基 \(T\)，其余列 \(T'\)。记 \(l=\dim T\)。有
\[
 \dim T'=O(q),\qquad l=3(E-M)+O(q).
\]
因为 \(\|D_0^*v\|\le2\tau\|v\|\) 在截面上成立，低奇异子空间上的 \(G_0\) 至多 \(8\tau^2\)，用 H9–10。固定 \(T'\) 坐标后任选截面中心 \(a_*\) 在域内，星号表 \(U(a_*)\)。令
\[
 A=B_* W_* T,\quad K=(A^*A)^{1/2},\quad L_1=T K^{-1},\quad
 C_1=L_1L_1^*,\qquad R_0=(\mathcal A_0+\tau^2)^{-1}.
\]
则
\[
 K\succeq\tau I,\qquad C_1\preceq C R_0,\quad
 \operatorname{Tr} C_1^2\le CMJ,\quad (C_1)_{jj}\le C .           \tag{H11}
\]
确实 \(A=B_0T+O(d)\)，\(G_0+\tau^2\) 在 \(T\) 上至多 \(C K^2\)，逆二次型的变分表示和 H9 即给。另有一个后面用的对角平方和界，对任意 \(0\preceq C_2\preceq C R_0\) 成立，
\[
       \left(\sum_j[(C_2^2)_{jj}]^2\right)^{1/2}\le C\sqrt M J .    \tag{H12}
\]
写 \(C_2=R_0^{1/2}E_0R_0^{1/2}\)，\(\|E_0\|\le C\)。对角阵 \(m\) 有
\(\|R_0^{1/2}mR_0^{1/2}\|_{\rm HS}^2\le\operatorname{Tr}m^2R_0^2\le CJ\|m\|_{\rm HS}^2\)，首步在 \(R_0\) 本征基上用平方平均。与 \(E_0R_0E_0\) 作迹配对即得。一般的有界局部矩阵 \(m\)，若其行列仅在有界近邻且各系数至多相邻 \(|v_i|\) 之和，同法给
\[
            \|L_1^* m L_1\|_{\rm HS}^2\le CJ\|v\|^2              \tag{H13}
\]
（对称化或分别用 \(mm^*,m^*m\)，它们受相邻 \(v_i^2\) 和的对角阵控制）。

## 4　保留条件均值场的作用量

设 \(\ell(A)=\operatorname{Tr}\log\max(A,\tau^2 I)\)，\(a_*\) 暂为任意图内点。写 \(f_*=\|F_*\|_2\)，与势 \(f\) 区分。两轮均有
\[
 \begin{split}
 \ell(G_*)&\ge4\ell(\Delta_*)-C(q+J f_*^2)\log\beta,\\
 \log{\det K\over w(a_*)}
       &\ge\ell(\Delta_*)-Cq\log\beta
             -\tfrac1{32}\beta f_*^2-CM\epsilon^2 b^{-48}.
 \end{split}                                                      \tag{H14}
\]
第二行可对任何固定正小常数替换 \(1/32\)。这是把 G14 和 G29 改为曲率平方费用的地方。

第一行。在 \(\mathcal A_*\) 各块将低根抬到 \(\tau^2\)，得 \(\widehat A\)，只改 \(O(q)\) 秩。记 \(Z=\widehat A^{-1/2}(\mathcal C_*+\mathcal R_*)\widehat A^{-1/2}\)。
由 H8、H10 及 H13 同一证明，
\[
             |\operatorname{Tr} Z|\le C f_*^2,\qquad
                          \|Z\|_{\rm HS}^2\le C J f_*^2 .
\]
异向一次迹为零。去掉 \(|\lambda(Z)|>1/2\) 的本征部分，秩与去掉的迹绝对值都至多 \(C J f_*^2\)。余下用 \(\log(1+x)\ge x-Cx^2\)，再以秩交错恢复截断对数，按每根 \(O(\log\beta)\) 计。比较阵范数有界，最小根 \(\ge\tfrac12\tau^2\)。空间补边到周期只改 \(O(M/L)\) 秩。每方向块此时是周期点 Laplace 和其酉共轭的平均，后者按边终点平移再搬运。抬低根、用 \(\log\det\) 凹性再按秩付回，得 \(\ell(\mathcal A_*)\ge4\ell(\Delta_*)-Cq\log\beta\)。平坦时两搬运相同，此处误差双向成立。

第二行。省去星号，记 \(C_P=P^*\Delta P\)，\(\mathcal K=[B;P^*D^*]\) 表上下堆叠，\(\mathcal J=[WT,DP]\) 表左右并列。给 \(\mathcal J\) 添上 \(WT'\) 即成方阵，其绝对行列式是 \(w(a_*)\)，各添列范数至多一，所以 \(\operatorname{vol}\mathcal J\ge w(a_*)\)，其中体积取 Gram 行列式的平方根。归一后
\[
 \mathcal K\mathcal J
       \begin{pmatrix}K^{-1}&0\\0&C_P^{-1}\end{pmatrix}
     =\begin{pmatrix}A K^{-1}& X\\Y&I\end{pmatrix},\qquad
 X=BDP C_P^{-1},\qquad Y=P^*D^*W T K^{-1}.                         \tag{H15}
\]
左上块是等距阵。\(P^*D_0^*T=0\)，故
\[
 \|Y\|\le Cdu,\quad \|Y\|_{\rm HS}\le Cd\sqrt M,\quad
 \|X\|\le C u^2\|F_*\|_\infty,\quad
 \|X\|_{\rm HS}\le C(\sqrt J+d u^2) f_* .                          \tag{H16}
\]
最后一式核算如下。设 \(J_P=P C_P^{-1}P^*\)，中心版 \(J_{P,0}\)。有 \(\|J_P\|\le u^2\)，\(\|D J_P\|\le u\)，中心每行 \(J_{P,0}\)、\(J_{P,0}D_0^*\) 二范分别至多 \(C\sqrt J,C\)。用
\[
 J_P=J_{P,0}-J_{P,0}\{D_0^*(D-D_0)+(D-D_0)^*D\}J_P
\]
知每行二范至多 \(C(\sqrt J+\sqrt J d u+d u^2)\)。用 H8 中的首尾两点表达即得。

两轮 \(\|X\|\|Y\|=o(1)\)，第一轮用 \(C e d s^3=O(b^{-32})\)，第二轮用 \(C d^2r^3=O(\beta^{-0.094})\)。以第二组列消去 \(Y\)，第一组上块变成 \(AK^{-1}-XY\)，最小奇异值至少 \(1/2\)。所以 H15 最小奇异值至少为 \(\beta^{-C}\)。具体地，消元后的列作用于 \((v,w)\) 得 \((p,q')\) 时，\(w=q'\)、\(\|v\|\le2(\|p\|+\|X\|\|q'\|)\)，逆剪切另付 \(1+\|Y\|\)。\(\mathcal K\) 限于 \(\operatorname{im}\mathcal J\) 也有此下端，因为右侧归一前的 \(\mathcal J\operatorname{diag}(K^{-1},C_P^{-1})\) 范数为多项式。其平方压缩和 \(G\) 相差 \(O(q)\) 个删维及秩改变，故
\[
 \log\operatorname{vol}(\mathcal K\mathcal J)
    \ge \log w(a_*)+\tfrac12\ell(G)-Cq\log\beta .
\]
另一面按两组列作体积次乘估计，\(\log\operatorname{vol}(AK^{-1}-XY)\le C\|X\|_{\rm HS}\|Y\|_{\rm HS}\)，例如沿 \(tXY\) 积分行列式导数。第二组多付 \(\tfrac12\|X\|_{\rm HS}^2\)，且 \(\log\det C_P\le\ell(\Delta)+Cq\log\beta\)。由 H16，额外误差至多
\[
 C(J+d^2u^4) f_*^2+C\sqrt M(d\sqrt J+d^2u^2)f_* .
\]
第一项系数连同 \(CJ\log\beta\) 为 \(o(\beta)\)，第二项括号内第一轮 \(O(b^{-28})\)、第二轮 \(O(\beta^{-0.35})\)。配平方即得 H14。这里直接保留了非平坦的 \(BD\) 项。

**绕时角的平均误差。** 记 \(D_R(\theta)=3\int_\xi\omega-H_R(\theta)/R\)。第一轮只需
\[
 \ell(\Delta_*)/M\ge 3\int_\xi\omega
       -C\left(R^{-4}+s^{-4}+{s^2+\log\beta\over L}\right).
                                                                    \tag{H17}
\]
第二轮有
\[
 \begin{split}
 \ell(\Delta_*)\ \ge\ R\sum_{x\ {\rm 空间}}D_R(\phi_x(U_*))
   -C M\left({r^2+\log\beta\over L}+{1\over Rr^3}\right)
   -C{\sqrt M\log\beta\over R^2}\, f_* .
 \end{split}                                                      \tag{H18}
\]
平坦且空间边一、时间同一缝元时 H18 误差双向。证明在 G31 的懒游走展开中截至 \(u^2\)，按 H10 总余项 \(O(M/v(u))\)。空间补边秩及距外壁 \(u^2+2\) 内的起点分别付 \(CM\log\beta/L,CMu^2/L\)。平坦无限空间的每点全和为 \(D_R\)，时间根乘积为 \(2(\cosh R\omega-\cos\theta')\)，伴随三角为 \(0,2\theta,-2\theta\)。只用每路迹至多三即给 H17。H18 中零绕数仍取这个方向。净位移 \(w=jR\hat0\ne0\) 时递归将两个半程的定序坐标路合一，面交换张数均值 \(\le C(n\log(2+n)+|w|^2)\)。给定终点后增量可交换，每个长 \(k\) 段位移二矩至多 \(Ck+(k/n)^2|w|^2\)，逐层求和即得。对固定路和填充中的**每一个**相对面位置，将内区起点求和，弦距之和至多 \(\sqrt M f_*\)，因为该平移是单射，时间按周期计。覆盖格终点概率 \(\le C n^{-2}e^{-c|w|^2/n}\)，由半程最大点质量和另一半程偏移尾得到。再求和
\(\sum_{j\ne0,n}n^{-2}e^{-c j^2 R^2/n}\le C/R^2\)，即得。H18 最后一项可吸收到 \(\beta f_*^2/32+CMR^{-4}\beta^{-1}\log^2\beta\)。

## 5　高频积分与三次项

本节固定低坐标，不加源。对截面域或其凸子域，令 \(a_*\) 是该域高频积分在真密度 \(w(a)e^{-\beta S_Q(U(a))}\) 下的均值。写
\[
          a=a_*+\epsilon L_1 y,\qquad x=L_1 y,\qquad
          \gamma_l=N(0,I_l),\qquad g\sim\gamma_l .
\]
\(y\) 的真密度记为 \(p\)，于是 \(E_p y=0\)。以下要求在域内
\[
                    \|x\|_\infty\le H_0,\qquad
 H_0=b\ \text{（第一轮）},\qquad H_0=b^{62}\ \text{（第二轮）}.
\]
第二轮自动满足。第一轮第 8 节会先截至条件均值附近。所有导数对边对数 \(a\) 求，在星号处取值。设
\[
 \begin{split}
 Q_F(y)&=\tfrac12\langle F_*,F''[x,x]\rangle,\qquad
 P_3(y)=S_Q^{(3)}[x,x,x]/6,\\
 J_4(y)&=\tfrac12(\log w)''[x,x]-S_Q^{(4)}[x,x,x,x]/24,\\
 B_2(y)&=(\nabla P_3(y)-E_\gamma\nabla P_3(g))/3,\qquad
 J_3(y)=\|B_2(y)\|^2+\|B_2'(y)\|_{\rm HS}^2,\\
 c_Q&=M^{-1} E_\gamma[J_4(g)+J_3(g)/2] .
 \end{split}                                                      \tag{H19}
\]
\(B_2\) 的导数在 \(y\) 空间取。以下证明，若 \(I\) 是所列域的高坐标积分（坐标基 \(T\)），则
\[
 \begin{split}
 \log I\le\;&\tfrac l2\log(2\pi/\beta)
       -\log[\det K/w(a_*)]-\tfrac12\beta f_*^2
       -E_\gamma Q_F(g)+ M\epsilon^2 c_Q\\
       &\hspace{10mm}+\tfrac1{32}\beta f_*^2+O(M\epsilon^2 b^{-48})
                  \qquad\text{（第二轮）}.                       \tag{H20}
 \end{split}
\]
第一轮将最后一个大 \(O\) 换为 \(O(M\epsilon^2 b^4)\) 即可。

### 5.1　导数界

在整图中，\(P N_a^{-1}\) 每行二范至多 \(C\)，由
\(N_a=(I+O(du))N_0\) 和 H10。逐边局部性给
\[
 \left|(\log w)''[v,v]\right|\le C\|v\|^2,\qquad
 \left|(\log w)^{(3)}[v,v,v]\right|
                         \le C u\|v\|_\infty\|v\|^2 .              \tag{H21}
\]
具体地，把 \(V(a)=W(a)^{-1}D_{U(a)}\) 的 \(j\) 阶方向导数写成每行至多 \(C|v_i|^j\) 的局部阵。\(H^*V'[v]PN_a^{-1}\) 的 HS 范数 \(\le C\|v\|\)，算子范数 \(\le Cu\|v\|_\infty\)。二阶导数的 HS 界再乘 \(C\|v\|_\infty\)，二、三阶导数乘逆的迹按局部行直接求和。代入对数行列式求导，\(\log\det W\) 本身逐边，即得。

三次项需要两个不同范数，
\[
 \|B_2'(y)\|_{\rm HS}\le C\sqrt J\|x\|,\qquad
 \|B_2'(y)\|\le C u\|x\|_\infty .                                 \tag{H22}
\]
第一式用 H13。第二式不能将 \(\|L_1\|\) 直接平方。给出分部求和证明。令 \(v=L_1 z\)，则 \(\|v\|\le u\|z\|\)，\(\langle v,(\mathcal A_0+\tau^2)v\rangle\le C\|z\|^2\)。按 H9 的提升盒和标架，在每个面起点插入一份帽平方和。局部三次张量与平坦原点的差至多 \(C(k+d)\)，总费用 \(\le C(k+d)\|x\|_\infty\|v\|^2\)。平坦张量在每张面上是
\[
       (d_{\rm fl} x)_p\cdot L_p(v,v)
                +2(d_{\rm fl}v)_p\cdot L_p(x,v),
\]
其中 \(d_{\rm fl}\) 为普通旋度，\(L_p\) 是 \(F_p''\) 的常系数双线性式，同方向的面互为平移。这直接来自平坦 \(F=0\)。第二项以 Cauchy 控制。第一项将差分移到帽平方和 \(L_p(v,v)\) 的乘积上，内区只出现普通一阶边差分乘另一边值或 \(C u^{-1}|v|^2\)，外加真实开端面层的 \(|v|^2\)。帽可用略大一圈且相邻差仍为 \(C/u\) 的帽估计，重叠有界。开端面层用一维望远镜
\[
 |w_0|^2\le C u^{-1}\sum_{j=0}^{u-1}|w_j|^2
       + C\big(\sum|w_j|^2\big)^{1/2}\big(\sum|w_{j+1}-w_j|^2\big)^{1/2}
\]
（对每个终点求差再平均），其它固定宽度边层同理。可直接在每根内法线对 \(|v|\) 用此式，绝对值差由正交运输后的边差控制，故无需把局部标架续过开壁。各帽加总，局部普通差分的平方和由 H9 的证明至多 \(C\|z\|^2\)，帽变化也只多 \(C u^{-2}\|v\|^2\)。所以三次张量绝对值至多
\(C\|x\|_\infty(\|v\|\|z\|+u^{-1}\|v\|^2)\)，得 H22。提升格中总和始终除以重复次数。两轮统一使用 H22。

由标准高斯二次式配对（对称矩阵 \(A\) 的中心化二次式方差 \(2\operatorname{Tr} A^2\)），
\[
      E_\gamma\|B_2'(g)\|_{\rm HS}^2=2E_\gamma\|B_2(g)\|^2,\quad
      E_\gamma J_3(g)\le CM J,\quad
      E_\gamma|J_4(g)|\le CM .                                     \tag{H23}
\]
最后一式用 H21、局部四阶导数有界和 H11。特别 \(|c_Q|\le CJ\)。

### 5.2　上端换元

记 \(\mathcal D=D(p\Vert\gamma_l)\)。把熵精确写出并在 \(a_*\) 展开，线性项因中心化消失，有
\[
 \begin{split}
 \log I-\tfrac l2\log(2\pi/\beta)+\log[\det K/w(a_*)]
                 +\tfrac12\beta f_*^2
 =-\mathcal D-E_p Q_F-\epsilon E_pP_3+\epsilon^2 E_p J_4
             +O(M\epsilon^3[uH_0^3+H_0^5]).
 \end{split}                                                      \tag{H24}
\]
作用二阶的 Gram 部分恰为 \(|y|^2/2\)，额外项是 \(Q_F\)。余项由 H21 和局部五阶界给出。

取 \(\delta=b^{-50}\)，\(t=(1+\delta)\epsilon\)。由 H22，映射 \(y\mapsto y+tB_2(y)\) 在该凸域上导数距一至多 \(C t u H_0=o(1)\)，故单射。推前密度对高斯的相对熵非负，得到
\[
 \mathcal D\ge E_p[\log\det(I+tB_2')-t y\cdot B_2
                                   -t^2\|B_2\|^2/2]
   \ge -t E_p P_3-\tfrac12 t^2 E_p J_3
                -C t^3uH_0 E_p\|B_2'\|_{\rm HS}^2.                \tag{H25}
\]
导数对称，一次迹及 \(y\cdot B_2-P_3\) 均为线性。代回 H24，保留
\(-\delta\mathcal D/(1+\delta)\)，另得
\(\tfrac12\epsilon^2(1+\delta+O(\epsilon uH_0))E_p J_3\)。

可将 \(p,\gamma_l\) 耦合使 \(E\|y-g\|^2\le2\mathcal D\)。为避免依赖任意维常数，逐坐标按已生成的前缀用单调分位变换 \(T_0\) 将独立一维高斯送到相应条件律。其一维熵等于
\[
 \tfrac12 E|T_0(g)-g|^2+E[T_0'(g)-1-\log T_0'(g)]
\]
由换元和高斯分部积分。条件密度在一个有界开区间内连续正，分位映射局部绝对连续，端点按内区取限。这里截面密度为光滑权乘有界凸域指标，边缘连续性由在投影内区逐纤维有界收敛可得。链式相加即证。

在此耦合中，除了 \(\|L_1 g\|_\infty>H_0\) 的事件，\(x\) 和 \(L_1g\) 及其连线均满足同一上端。该例外概率至多 \(CM e^{-cH_0^2}\)，因 H11 在任何以下多项式矩中可忽略。确实 \(p\) 中 \(x\) 有界，\(L_1\) 最小奇异值有常数下端，维数、系数至多多项式，例外项用 Cauchy。以下写 \(\mathrm{negl}\) 表任意负幂小量。由局部性、H21–22，
\[
 \begin{split}
 |E_p Q_F-E_\gamma Q_F|&\le C H_0 u f_*\sqrt{\mathcal D}+\mathrm{negl},\\
 |E_p J_4-E_\gamma J_4|&\le C H_0^3 u\sqrt{M\mathcal D}+\mathrm{negl},\\
 (E_p J_3)^{1/2}&\le(E_\gamma J_3)^{1/2}
            +C u(H_0+\sqrt J)\sqrt{\mathcal D}+\mathrm{negl}.
 \end{split}                                                      \tag{H26}
\]
最后一式对 \(B_2\) 用导数算子范数，对 \(B_2'\) 用 HS 差。由平方平均，第三行平方可用 \((1+\delta)E_\gamma J_3+C\delta^{-1}u^2(H_0^2+J)\mathcal D\) 控制。第一行付 \(\beta f_*^2/32+C\epsilon^2 H_0^2u^2\mathcal D\)，第二行乘 \(\epsilon^2\) 后付 \(\delta\mathcal D/8+CM\epsilon^4\delta^{-1}H_0^6u^2\)。两轮
\[
 \epsilon^2 u^2(H_0^2+J)=o(\delta^2),\qquad
 \epsilon(uH_0^3+H_0^5)+\epsilon^2\delta^{-1}H_0^6u^2
                    +(\delta+\epsilon uH_0)J=O(b^{-48}).
\]
例如 \(u\le C b^{262}\)，\(\epsilon=b^{-500}\)，\(H_0\le b^{62}\)，首个三次余项至多 \(C b^{-52}\)。故可吸收所有熵误差，得 H20。第一轮后面只需较粗的版本。

## 6　平坦中心的匹配下端

第二轮取平坦 \(U^0\) 为给定角 \(\theta\) 的同一时间缝元，\(a_*=0\)。暂置低坐标为零。此时 \(F_*=0\)、\(S'_Q=0\)，上节定义均按零点。取
\[
                  y=g-\epsilon B_2(g).
\]
在 \(\|L_1g\|_\infty<(\log\beta)/4\) 上此变换单射，H22 给导数界。再限
\(\|L_1B_2(g)\|_\infty<u b^2\)，所得域 \(\Gamma\) 的高斯质量 \(1-\mathrm{negl}\)。证明如下。对每一行 \(a\) 的 \(L_1\)，\(\|a\|\le C\)。高斯二次式 \(a B_2\) 的方差是平均梯度平方的一半，由 H22 至多 \(C u^2 E\|L_1g\|_\infty^2\le C u^2\log\beta\)。对任意中心化二次式，标准差 \(\sigma\) 时上尾至多 \(C e^{-c v/\sigma}\)（两侧同用）。对角化后独立项为 \(\lambda_i(g_i^2-1)\)，在 \(|t|\le c/\sigma\) 取对数矩，\(\sum_i[-t\lambda_i-\tfrac12\log(1-2t\lambda_i)]\le C t^2\sigma^2\)。故逐行求并即得。\(\Gamma\) 像满足 \(\|\epsilon L_1 y\|_\infty<\alpha/2\)。

作此换元，以 \(\gamma_l\) 在 \(\Gamma\) 上的归一限制为试律用 Jensen。除 \(\tfrac l2\log(2\pi/\beta)-\log[\det K/w(0)]\) 外，对数积分下端为
\[
 \begin{split}
 \log\gamma_l(\Gamma)+E_\Gamma\{&
   \tfrac12(\|g\|^2-\|y\|^2)+\log\det(I-\epsilon B_2'(g))
   +\epsilon(\log w)'[L_1 y]-\epsilon P_3(y)+\epsilon^2 J_4(y)\}
                -O(M\epsilon^2 b^{-48}).
 \end{split}                                                      \tag{H27}
\]
将括号内作二阶展开。三次项的余项至多
\(C\epsilon^3 u \log\beta\,\|B_2(g)\|^2\)，由 H22 沿连线。四次及体积二次项换回 \(g\) 的平均误差至多
\(C\epsilon^3(\log\beta)^3 u\sqrt M(E_\gamma\|B_2\|^2)^{1/2}\)。行列式余项按 H25，所有误差由 H23 为 \(O(M\epsilon^2b^{-48})\)。余下多项式可换回全高斯期望。一次项都为零，含 \((\log w)'[L_1B_2(g)]\) 的二次贡献亦为零。除 \(J_4\) 外，二次系数为
\[
 E_\gamma\{\nabla P_3\cdot B_2-\tfrac12\|B_2\|^2
                        -\tfrac12\|B_2'\|_{\rm HS}^2\}
 =\tfrac12 E_\gamma J_3 .
\]
这里用 \(\nabla P_3=3B_2+E_\gamma\nabla P_3\) 和 H23，恰与 H20 相合。由 \(B_0D_0=0\)，平坦 H14 取双向，
\[
             \log[\det K/w(0)]=\ell(\Delta_0)+O(q\log\beta)
                                                                    \tag{H28}
\]
（\(G_0\) 正谱是 \(B_0^*B_0\) 和 \(\Delta_0\) 的正谱并，低根按秩计）。低坐标再取二范 \(\le\beta^{-40}\)，体积至少 \(e^{-Cq\log\beta}\)。在该球作用、体积的对数变化可忽略，由逐边光滑、\(\|N_a^{-1}\|\le u\)、\(M\le C\beta^{10}\) 即得。应用 H7，所有时间角距指定角至多 \(C R\alpha\)，由群测地距离的双边等距性。

## 7　为什么二阶系数与角无关

本节只用于第二轮，中心满足第 2 节的局部小标架或平坦，\(a_*\) 可为任意图内点。证明
\[
 |c_Q-c_{\rm vac}|\le C b^{-48},\qquad
          |E_\gamma Q_F|\le C b^{-25}\sqrt M\, f_* .               \tag{H29}
\]
高斯协方差和截面雅可比中的点逆扮演不同角色，分别估计。下文 \(\|\cdot\|_1\) 对矩阵表示迹范数。设
\[
      \mu=b^{-27},\qquad \nu=b^{-54},\qquad n=\lceil b^{111}\rceil .
\]
考虑中心矩阵
\[
 \begin{split}
 \Pi_\nu&=I-D_0(\Delta_0+\nu^2)^{-1}D_0^*,\\
 C_{\rm app}&=\Pi_\nu(G_0+\mu^2)^{-1}\Pi_\nu,\quad
 Z_{\rm app}=(\Delta_0+\nu^2)^{-1}D_0^*,\\
 Z_*&=P N_{a_*}^{-1}H^* .
 \end{split}                                                      \tag{H30}
\]
则
\[
     \|C_1-C_{\rm app}\|_1\le CM b^{-52},\qquad
      \|Z_*-Z_{\rm app}\|_{\rm HS}\le C\sqrt M b^{-52}.             \tag{H31}
\]
证明先将 \(C_1\) 换回 \(a_*=0\) 的协方差，误差至多 \(C Mdr\)，因 \(A=B_0T+O(d)\) 且 H11 的迹界。改用带质量 \(\mu\) 的全截面逆
\[
     \iota_{\mathcal S}(\iota_{\mathcal S}^*B_0^*B_0\iota_{\mathcal S}
                   +\mu^2)^{-1}\iota_{\mathcal S}^*
\]
（\(\iota_{\mathcal S}\) 为等距嵌入），高频误差至多 \(C M\mu^2 J\)，低频至多 \(Cq\mu^{-2}\)。换到 \(G_0\) 的截面压缩，多出 \(\le4\tau^2\) 的二次型，迹范数误差 \(CM\tau^2\mu^{-4}\)。令 \(\Pi_{\mathcal S}=I-HH^*\)。在 \(\mathcal S\oplus\operatorname{im}H\) 分块下 \(D_0D_0^*\) 已分块，\(B_0 H\) 范数至多 \(Chr\)（H8 和局部标架）。故去掉压缩而用
\(\Pi_{\mathcal S}(G_0+\mu^2)^{-1}\Pi_{\mathcal S}\) 的误差至多 \(CM h r\mu^{-4}\)，直接用两逆之差。又
\(\|\Pi_{\mathcal S}-\Pi_\nu\|_1\le C(q+M\nu^2)\)，由 H10 在高频求 \(\nu^2/(\lambda+\nu^2)\)。两侧替换至多付 \(C(q+M\nu^2)\mu^{-2}\)。合计得第一式。\(Z_*\) 换回零点误差 \(\le C\sqrt M dr\)，零点等于 \(P(P^*\Delta_0P)^{-1}P^*D_0^*\)。改用 \(Z_{\rm app}\) 的误差平方至多 \(C(q\nu^{-2}+M\nu^2 J)\)，高根逐个用
\(\nu^4/[\lambda(\lambda+\nu^2)^2]\le\nu^2/\lambda^2\)。这给第二式。

将 H30 中所有带质量逆换成
\[
            p_{m,n}(A)=c_0^{-1}\sum_{j=0}^{n}
                           (I-(A+m^2)/c_0)^j,                      \tag{H32}
\]
\(c_0\) 为大于各矩阵范数加二的固定常数，\(m=\mu,\nu\)。误差 \(\le m^{-2}\exp(-nm^2/c_0)=\mathrm{negl}\)。仍记这两局部阵为 \(\widetilde C,\widetilde Z\)，传播距离 \(\le 10n\)。需有
\[
 \widetilde C\preceq C R_0,\quad
        \sup_j\|\operatorname{row}_j\widetilde Z\|_2\le C,\quad
        \sup_j\|\operatorname{row}_j Z_*\|_2\le C .                \tag{H33}
\]
后两式由 H10、H21。第一式不能只用 \(\|\Pi_\nu\|\le1\)。取 \(z=(\Delta_0+\nu^2)^{-1}D_0^*v\)，则
\(\|B_0 D_0 z\|\le C h\nu^{-1}\|v\|\)，
\(\|D_0^*D_0 z\|\le\|D_0^*v\|\)，且 \(\|\Pi_\nu v\|\le\|v\|\)。
由于 \(h/\nu\le C/r\)，\(\Pi_\nu\) 在 \(G_0+\tau^2\) 的能量范数中有界。转置后即在其逆范数中亦有界，故 \(C_{\rm app}\preceq C R_0\)，用 H9。多项式误差不改变此式，\(\widetilde C\) 半正定。

在距真实开壁 \(30n\) 以外的任一点，取一个含其 \(25n\) 邻域的局部标架。标架在外部任意延伸，按传播距离只在所用邻域比较系数。\(n\ll R\)。将 H32 的 \(D_0,B_0,G_0\) 等换为平坦阵，局部所有条目误差 \(O(b^{-140})\)。具体地，幂差写成逐个替换，局部一阶阵及其平方的差为 \(O(h)\)，因为传播有限，每个项中只需作用在该邻域内的向量，两边的幂范数至多一。因此逆多项式差 \(O(n^2h)\)，含 \(D_0\) 的两投影因子各差 \(O((n^2+\nu^{-2})h)\)，各因子自身范数至多一加任意负幂。中间带质量逆范数至多 \(\mu^{-2}\)。合计 \(O(n^2 h\mu^{-2})=O(b^{-174})\) 即够。对 \(\widetilde Z\) 的行二范也有同界，按算子作用在单位向量上即可。这里局部色标架统一按边起点作用，\(F\) 按首尾四元数作用，在任何闭合收缩中相消。

### 7.1　替换协方差的误差

置 \(a_i^{\rm err}=(|C_1-\widetilde C|_{ii})^{1/2}\)，绝对值取矩阵绝对值，则 \(\sum_i (a_i^{\rm err})^2\le CM b^{-52}\)。由极分解和 H11、H33，
\[
 |(C_1-\widetilde C)_{ij}|
       \le \min(C,a_i^{\rm err}a_j^{\rm err})
       \le C(a_i^{\rm err}+a_j^{\rm err}).                         \tag{H34}
\]
固定邻域取这些误差的和，二范仍至多 \(C\sqrt M b^{-26}\)。

先看 \(Q_F\)。在局部平坦零对数处，由全部颜色同时共轭不变，\(E F_p''[x,x]\) 用平坦协方差收缩后是实四元数。这里采用的平坦协方差是 H32 的平坦 \(\widetilde C\)，在无限格中同样由有限路定义。真实 \(F_*=Q_1-Q_2\) 的实部在局部标架中至多 \(C(h+d)|F_*|\)，因为它正交于 \(Q_1+Q_2\)，后者距二 \(O(h+d)\)。局部导数的误差也是 \(O(h+d)\)。H34 加 Cauchy 及外壁 \(O(Mn/L)\) 个位置以常数粗付，得 H29 第二式。第一轮不需这一步，直接有 \(C\sqrt M f_*\) 的上端。

\(J_4\) 的作用四次项是每面有限个近邻协方差乘积。将每次替换的一根 \(\Delta C=C_1-\widetilde C\) 与其余局部系数作迹配对，后者每行列只有有界个非零元且各条目有界，所以总误差 \(\le C\|\Delta C\|_1\)。\(J_3\) 用三次对称张量
\(T_{ijk}=\partial_{ijk} S_Q/6\) 表示（本小节不以 \(T\) 表列基）。置 \(T^{(y)}=T[L_1,L_1,L_1]\)，则
\[
 \tfrac12 E J_3=3\sum_{ijk}|T^{(y)}_{ijk}|^2
   =3\sum_{ijk,i'j'k'}T_{ijk}T_{i'j'k'}
                   C_{1,ii'}C_{1,jj'}C_{1,kk'} .                  \tag{H35}
\]
中心化 \(B_2\) 的各分量为 \(T^{(y)}_{ijk}(g_jg_k-\delta_{jk})\) 对 \(j,k\) 求和，故系数如式。为避免在每根协方差上损失平方根，令 \(U_{(j,k),i}=T_{ijk}\)，只保留可以位于同一面上的边色对 \((j,k)\)，其投影记为 \(P_{\rm pair}\)。每行列有界项，故 \(\|U\|\le C\)。任取 \(C',C''\in\{C_1,\widetilde C\}\)，有
\[
 0\preceq P_{\rm pair}(C'\otimes C'')P_{\rm pair}
   \preceq C P_{\rm pair}(R_0\otimes R_0)P_{\rm pair},\qquad
 \|P_{\rm pair}(R_0\otimes R_0)P_{\rm pair}\|\le C J .
\]
第一步由 H11、H33 和正阵张量积。第二步对固定 \((i,j)\) 估一行绝对和，
\[
   \sum_{(k,l)\ {\rm 同面}} |R_{0,ik}R_{0,jl}|
       \le C\sqrt{(R_0^2)_{ii}(R_0^2)_{jj}}\le C J ,
\]
因为每个 \(k\) 只与有界个 \(l\) 配对，反之亦然。替换 H35 的任一根，余项因指标对称可写成
\(3\operatorname{Tr}(\Delta C\,U^*(C'\otimes C'')U)\)。
由迹范数对偶，总误差至多 \(C J\|\Delta C\|_1\le C M b^{-51}\)。此处不对 \(C_1\preceq C R_0\) 直接平方。

### 7.2　截面导数与常数的定义

\(\log\det W\) 仍为逐边项。写 \(V(a)=W(a)^{-1}D_{U(a)}\)，则 \(\log|\det N|\) 二阶导数为
\[
        \operatorname{Tr} V''[x,x] Z_*
       -\operatorname{Tr} V'[x] Z_* V'[x] Z_* .                   \tag{H36}
\]
由局部性和 H11，替换 \(Z_*\) 为 \(\widetilde Z\) 在期望中误差至多 \(C\sqrt M\|Z_*-\widetilde Z\|_{\rm HS}\)。第二项例如对各 \(V'[x]Z\) 的 HS 平方求期望，至多 \(C\|Z\|_{\rm HS}^2\)。替换协方差时，H36 第一项和逐边 \(\log\det W\) 仍是局部二次型，算子范数有界。第二项的二次型满足
\[
 |\operatorname{Tr}[(V'[v]\widetilde Z)^2]|
 \le\|V'[v]\widetilde Z\|_{\rm HS}^2\le C\|v\|^2 ,
\]
最后一步用 H33 行界和 \(V'[v]\) 的局部性。这里先平方矩阵再取迹。所以协方差替换的总误差至多 \(C\|\Delta C\|_1\)。

至此 H19 中所有收缩都只跨 \(O(n)\) 距离。定义 \(c^{\rm loc}(\beta)\) 为在无限平坦格、零对数、每顶点计的 H19 收缩，协方差和点逆按 H30、H32 的多项式取。具体用 H35、H36、逐边 \((\log\det W)''\) 及面四次高斯配对，每个和的第一面或第一根正向边起点固定为原点，所有方向都计。每个内区第一位置只需 \(O(n^4)\) 个可能的第二位置。替换为平坦阵后条目误差若逐项付 \(O(b^{-140})\) 会不够。以下说明求和精度。

* H35 的三根协方差中一根用最大条目误差 \(C b^{-140}\)，余下两根用行二范。由 H33 和 H10，真实端 \((\widetilde C^2)_{ii}\le\|\widetilde C\|\widetilde C_{ii}\le C\mu^{-2}\)。平坦端亦然，可取足够大的平坦周期盒，H33 的证明照用，或由平坦 Fourier 积分 \(\int_{[-\pi,\pi]^4}|\xi|^{-2}d\xi<\infty\) 及投影与平坦 \(G_0\) 对易。局部张量的误差 \(O(h+d)\) 也乘同一上端。总误差每顶点至多 \(C\mu^{-2}(b^{-140}+h+d)\)。
* H36 若改一根 \(\widetilde Z\)，沿行和列分别以二范控制。局部多项式差的行、列二范均至多 \(Cb^{-140}\)，\(\|\widetilde Z\|\le C\nu^{-1}\)。若改协方差或局部导数，固定第一端，按第二端求和。一根用第一端出发的行二范 \(C\)（H33，平坦端同样由四维 Fourier 积分），另一根用到达第一端的列二范 \(C\nu^{-1}\)。所以每顶点误差 \(\le C\nu^{-1}(b^{-140}+h+d)=O(b^{-86})\)。第一项和面四次项仅有有界个局部收缩。
* 距壁 \(30n\) 内的第一位置直接按每点 \(C(1+\mu^{-2}+\nu^{-2})\) 支付，占比 \(O(n/L)\)。平坦端可取周期大于 \(100n\) 的有限盒核算 H32，全部局部条目完全相同。

综合得 \(|c_Q-c^{\rm loc}(\beta)|\le C b^{-49}\)。在同一只平坦参考盒、同一 \(r,\tau,T\) 上，也可改用任意 \(\beta'\in[\beta,2\beta]\) 定出的 \(\mu',\nu',n'\) 做多项式近似，所有估计只改绝对常数，左侧真实 \(c_Q\) 未改。因此
\(|c^{\rm loc}(\beta')-c^{\rm loc}(\beta)|\le C b^{-49}\)。按翻倍区间求和，极限
\[
                        c_{\rm vac}=\lim_{\beta\to\infty}c^{\rm loc}(\beta)
                                                                    \tag{H37}
\]
存在，且误差 \(O(b^{-49})\)。这便证得 H29。没有假定二阶系数事先已知或为零。

## 8　第一轮筛选真实小规范

先给一个确定性事实。在四根开轴都长 \(\asymp D\) 的矩形中，若
\[
              \|F\|_2\le C\epsilon b^{46},
\]
则存在点规使全部边距一至多 \(C'\|F\|_2\)。这里常数只需对 H4 的范围有效。沿坐标路规到角点，逐边的路序交换只扫 \(O(D)\) 张不同面（或有界重数），所以初始最大边对数 \(\le C\sqrt D\|F\|_2\)。在平坦中心用第 2 节 H6 和其后的收缩，取 \(\tau=c/D\) 使所有非零点根均 \(\ge4\tau^2\)。四轴自由端点的反射、余弦谱与 H6 同证，\(v(t)\asymp t^4\) 至 \(t\asymp D\)。因 \(b^6 D^{3/2}\epsilon b^{46}=O(b^{-55})\)，可取普通散度为零的对数 \(a\) 且 \(D\|a\|_\infty=o(1)\)。点常数的差分为零，故没有遗漏散度。平坦开盒每个边分量本向 Dirichlet，第一根 \(\ge c'/D^2\)，无调和边。故
\[
 \|a\|_2\le C D\|d_{\rm fl}a\|_2,\quad
 \|a\|_\infty\le C\|d_{\rm fl}a\|_2,\quad
 \|d_{\rm fl}a\|_2\le \|F\|_2+C\|a\|_\infty\|a\|_2 .
\]
第二式用开盒标量逆对角一致上端（H10 加第一根，或四维余弦谱）及 Hodge 恒等式，最后一式逐面二阶展开。吸收即证。这个事实只对下面均值场使用。

对空间边长 \(D\) 的闭方块 \(B\)，时间提升到 \([-D,D]\)。定义两件事
\[
 \mathcal B(B)=\{\text{提升后没有标架使全部边距一}\le h\},\qquad
 \mathcal E(B)=\{\text{块内全部实际面距一}\le e\}.
\]
标架在提升的不同副本可独立取，存在性是紧群上的最小值条件。事件在空间轴反射下不变。记 \(Q_{\rm tile}=V/D^3\)，为一份全铺的块数。将证明
\[
 \begin{split}
 \rho_{R,f}\{\text{整铺均发生 }\mathcal B\cap\mathcal E\}
       &\le \exp[-c b^{90} Q_{\rm tile}],\\
 \rho_{R,f}(\mathcal B(B))&\le C\exp[-c b^4] .
 \end{split}                                                      \tag{H38}
\]
\(\rho_{R,f}\) 是归一带源圆。整铺时每一张面均小，**包括**跨铺块端点的面，因为空间块用闭区间。大盒切开后保留完全在盒内的块，丢掉接右端的最后一排，仍有 \(\asymp M/(R D^3)\) 个。另取每轴相间的子列，使不同块距至少 \(D\)，记实际保留的数目为 \(m\asymp M/(R D^3)\)。

### 8.1　条件均值与同时偏离

第一轮在 H7 取任一小图，固定低坐标。把源先按 \(B M/R^4\) 粗付，取无源原高频密度 \(p_0^{\rm cond}\) 在整个凸截面上。其均值记为 \(\bar a\)。对任一边线性读数 \(\xi\)，
\[
 E\exp\langle \xi,a-\bar a\rangle
       \le \exp(C\epsilon^2\langle\xi,R_0\xi\rangle).                \tag{H39}
\]
证明负对数 Hessian 在高坐标上至少为 \(c\beta T^*B_0^*B_0T\)。Gram 阵由 \(ds=o(1)\) 比较，\(F F''\) 项由 \(e s^2=o(1)\) 控制，体积用 H21。给凸域指标乘上扣除此二次下端后的对数凹密度，平移高斯中心后积分仍对数凹。可按 G23 逐坐标证明，对两截面的归一密度作一维单调分位匹配，中间位置线性插值，换元导数 \((1-t)+tT'\ge(T')^t\)，即得积分的对数凹性。对指数倾斜配方，再用在零处的切线和 H11 即 H39。

H39、H10 给 \(\|a-\bar a\|_\infty<\epsilon b/4\) 的概率 \(1-\mathrm{negl}\)。限在此凸域重新归一，令均值为 \(a_*\)。最大均值位移 \(\mathrm{negl}\)，因为原图有界。于是截后可用 H20 第一轮上端，原整个高频积分只多 \(1+\mathrm{negl}\) 倍。用 H14、H17、\(|c_Q|\le CJ\) 及 \(|E_\gamma Q_F|\le C\sqrt M f_*\)，配平方，得到整个积分上端
\[
 \tfrac l2\log(2\pi/\beta)-3M\int_\xi\omega
          -c\beta\|F_*\|^2+C M b^{-960}\log\beta                  \tag{H40}
\]
（这里和下文对数计）。注意该式保留的负项在重新取均值后，事件概率仍用未截的 H39。

若在某保留块的原时间圆上
\[
                 \sum_{p\subset B\times{\mathbb Z}_R}|F_{*,p}|^2
                                  \le\epsilon^2 b^{90},             \tag{H41}
\]
则提升后每张面至多重复 \(Cb\) 次，曲率二范至多 \(C\epsilon b^{45.5}\)。开盒事实给均值场小标架。若实际积分点还满足块内各边 \(|a_j-a_{*,j}|\le\epsilon b^{45}\)，同一标架使各边距一 \(\le C\epsilon b^{46}<h\)，故 \(\mathcal B\) 不能发生。这个推理从不要求实际场在整个大盒内接近均值。

若至少 \(m/2\) 个保留块违反 H41，由不交性 H40 直接多付 \(c m b^{90}\)。否则整铺事件要求至少 \(m/2\) 个指定分离块各有一根边的一个有符号色坐标偏离 \(\bar a\) 至少 \(c\epsilon b^{45}\)。H39 中 \(R_0\) 在这些坐标上的压缩范数至多常数。其对角由 H10，异点有
\[
                    |R_0(i,j)|\le C s^2 e^{-c\,{\rm dist}(i,j)/s}.
\]
将 \(\mathcal A_0+s^{-2}\) 按权 \(e^{\zeta\,{\rm dist}(\cdot,j)/s}\) 共轭，实部变化范数至多 \(C\zeta^2/s^2\)，因为对称部的相邻系数只乘 \(\cosh\) 的邻差因子。取 \(\zeta>0\) 充分小即可求逆。这里 \(D/s\ge c b^{10}\)，\(M\) 至多多项式。对有符号坐标和用 H39 得概率 \(\le e^{-c m b^{90}}\)，每块边和符号选择只多 \(e^{C m\log\beta}\)。故两种情形均有上述指数费用。

### 8.2　整铺、分母与单块

低坐标体积、图数和 H7 重数均至多 \(e^{Cq\log\beta}\)，\(q\le CM b^{-960}\)。结合 H40 和 Haar 常数，分子每只大盒对数至多
\(Mp_0+C_B M b^{-960}\log\beta-c m b^{90}\)。
分母可直接用第 6 节任一平坦中心下端、H18、H23 和 \(|f|\le B\)，总对数至少
\(RV(p_0-C_B b^{-960}\log\beta)\)，不依赖筛选。因
\[
                   R D^3 b^{-960}=O(b^{87}),
\]
两端粗误差均可吸收。大盒个数的边界误差同样可吸收，得 H38 第一式。

对任一空间方向，按带宽 \(D\) 切整圆，带权含内部源，两端磁权及源各半。若插入本带各标记块的 \(\mathcal B\cap\mathcal E\)，核仍自伴，因为事件在法向镜像下不变。恒等插入同理。带数为偶数 \(n_i=N_i/D\)，Schatten Hölder 给
\[
        |\operatorname{Tr}\prod_{j=1}^{n_i} A_j|
               \le \prod_j(\operatorname{Tr} A_j^{n_i})^{1/n_i}.
\]
对其余两轴重复，除以无事件迹，得到任意铺中指定 \(m'\) 块全发生的概率至多 \(e^{-c m'b^{90}}\)。公共边界重复的指标照乘。这里分隔片是法向的切向边，事件只用本闭带的边，含提升标架的存在性仍是本带可测函数。

最后用 G8 的单面尾 \(\rho_{R,f}(|1-P_p|>e)\le C e^{-c b^4}\)，对块内面求并，得 H38。回顾该尾估计，沿面内一空间轴转移，带源始终是同一正片乘子。将此面对应电卷积的耦合从 \(\beta\) 改为 \(\beta/2\)，归一卷积的每个 \(SU(2)\) 根 \(I_j(\beta)/I_1(\beta)\) 随耦合递增。逐个相邻比等于密度 \(e^{\beta t}(1-t^2)^{j-1/2}\) 在 \([-1,1]\) 的 \(t\) 均值，导数为方差。核的质量比有常数上端，算子序经点规投影、两端正片乘子保留，与原正转移的幂取迹即证。对任意指定不同面集 \(\mathcal P\)，同时还可用
\[
 E_{\rho_{R,f}}\exp\{\tfrac16\textstyle\sum_{p\in\mathcal P}
                \beta(1-\operatorname{Re}P_p)\}\le e^{C|\mathcal P|}.
                                                                    \tag{H42}
\]
给各面指定其包含的一个空间轴。单组按各步电卷积张量的同一比较，整圆用每个 Schatten 指数均为该轴总步数的 Hölder，再把三组用普通 Hölder 合起来即得。整铺费用没有把一个单块概率提升到块数次幂。

## 9　压强合并和首根

每个大盒要求其中每只空间边长 \(D\) 的闭方块都有 H38 的小标架，起点可遍历整个大盒。失败概率 \(\le e^{-c b^4}\)，由平移和 H38，因盒量仅为多项式。按体积加权 Markov，至少一半的带源总积分来自坏盒体积比至多 \(e^{-c' b^4}\) 的场。删跨大盒面，按所有名单求和（至多 \(2^{V/L^3}\)），坏盒用全 Haar 和源上确界。其每顶点总损失 \(O_B(e^{-c'b^4}\log\beta+L^{-3})\)。

余下各盒用第二轮 H7 和 H20，继以 H14、H18、H29。H20 的 \(-E_\gamma Q_F\) 由 H29 至多付
\(\beta f_*^2/32+CM\beta^{-1} b^{-50}\)，所有曲率误差可由 \(-\beta f_*^2/2\) 吸收。每个固定低坐标截面均以无源权取 \(a_*\)，源在截面内每列只需付 \(C_B R d\) 的变化。H18 中的角恰为同一份 \(\phi_x(U_*)\)，故
\(R^3 H_R(\phi_x(U_*))+f(\phi_x(U_*))\)
逐列按最大值控制。截形可能随低坐标变化，低坐标总体积仍只付 \(e^{Cq\log\beta}\)。加上 H7 的重数和所有中心个数，得到每盒上端
\[
 \begin{split}
 M\{p_0+c_{\rm vac}/\beta+R^{-4}\max_\theta[R^3H_R(\theta)+f(\theta)]\}\\
 +O_B\!\left(q\log\beta+M\left[
     {\beta^{-1}} b^{-48}+{r^2+\beta+\log\beta\over L}
        +R^{-4}(R d+\beta^{-1}\log^2\beta)\right]\right).
 \end{split}                                                      \tag{H43}
\]
由 \(M/v(r)=M/(Rr^3)\)、\(R^4\le b^{1044}\)，此误差为 \(O_B(MR^{-4}b^{-2})\)。下端用第 6 节 H27–28 和第 7 节 H29，所有盒取同一指定角，保留所列角窗。跨大盒边全 Haar 仍不影响时间列。由 H18 平坦双向误差和 \(R\alpha\le R d\) 得 H43 的对应下端。

任意周期向上舍入为 \(2D\) 的倍数。新旧空间在共同开内区的积分可直接比较，删去两边不同面的代价至多 \(C\beta\) 乘其张数，所添边 Haar 总质量一，源差至多新增列数乘 \(B R^{-3}\)。连同按体积归一的变化，每顶点误差为 \(O_B((1+\beta)D/L)\)，已在余量内（可用 \(|\log Z|/(RV)\le C\beta+B\)）。角窗下端则直接在原任意空间分段作平坦中心下端，不需整除。得 H3。

**较短时间圆的直接版本。** 下面在 \(2\le R\le\beta^{0.249}\) 补上不使用整铺筛选的证明。令 \(b_0=b^{1/20}\)，
\[
      u=\lceil R b_0\rceil,\quad
      e_0=\epsilon b_0^2,\quad d=\epsilon u b_0^{10}.
\]
直接在任意周期分大盒，要求盒内每面距一至多 \(e_0\)。由第 8 节单面尾与第 9 节的体积 Markov 及名单求和，余项 \(O_B(e^{-c b_0^4}\log\beta+L^{-3}+\beta/L)\)。用第一轮截面条件，空间标架长 \(O(u)\)，时间在提升格上按坐标路展开，局部边距 \(k=Cue_0\)，粘合误差 \(d_0=O(k b_0)\)。H6 的多项式截长改为 \(\lceil b_0 t\rceil\)，故行和界用 \(Cb_0^3\)。\(R\ge32\) 时取四条开弧，每条向两侧留 \(\lfloor R/8\rfloor\) 格。\(R<32\) 时每个时间片单独取包含两份邻片的提升，时间权只在中片取一。对一根时间边分别使用包含该边的两份提升记录过渡群元，权差仍为 \(O(1/R)\)，即使 \(R=2\) 也区分两根时间边。记录总数均为 \(O(M/(Ru^3))\)。有
\[
 u^2\epsilon\le C b^{-1.9},\quad
 b_0^6 u d_0=o(1),\quad ud=O(b^{-1.4}),\quad
 d^2/e_0=O(b^{-1}),\quad e_0du^3=O(b^{-3.2}).
\]
H7–18 因而适用，H14 第二行的最后一项改用 \(CM\epsilon^2\) 即足够，由 H16 配平方。H18 中用 \(u\) 替代 \(r\)。H39、其后的截面截断及 H20 证明中的 H24–26 原样成立，\(H_0=b,\ J=O(b)\)。这里保留 H26 后的 \(O(M\epsilon^2 b^{-48})\) 余项。用 H23 和 \(|E_\gamma Q_F|\le C\sqrt M f_*\) 直接得到 \(O(M\epsilon^2 b)\) 的额外误差，无需第 7 节的系数比较。下端采用第 6 节相同的平坦小图。于是 H43 中删去 \(M c_{\rm vac}/\beta\)，把 \(M\beta^{-1} b^{-48}\) 改为 \(M\beta^{-1}b\)，其余保持并把 \(r\) 换为 \(u\)。按 \(R^4/M\) 放大，主要余项
\[
 O_B\big(b_0^{-3}\log\beta+\beta^{-1}bR^4+R d
                    +R^4(u^2+\beta+\log\beta)/L\big)=O_B(b^{-1/10}).
\]
因 \(R^4/\beta\le b^{-4}\)，恢复 \(c_{\rm vac}/\beta\) 也在此误差内。由此较短圆的结论与 G3–6 相合。

取 \(R'\) 为 \(\beta^{0.261}\) 以下最大偶数。对同一空间、同一耦合的正一步普通转移，
\[
 { \log Z_{R'}[0]-\log Z_{R'/2}[0]\over R'/2}
       \le\log\lambda_{\max}\le {\log Z_{R'}[0]\over R'} .
\]
两端均可用 H3，\(H_j(0)=O(j^{-3})\)，故
\(\log\lambda_{\max}/V=p_0+c_{\rm vac}/\beta+O((R')^{-4})\)。\(R\le\beta^{0.260}\) 时按 \(R^4\) 放大余项仍为 \(O(b^{-4})\)。一般 \(R\le\beta^\gamma\) 给 \(O(\beta^{-4(0.261-\gamma)})\)。合并上面的两段压强即得 H2 第一行。第二、三行直接相减压强，公共项完全相消，故可取到 \(R=\lfloor\beta^{0.261}\rfloor\)。对 \(R\to\infty\)，由
\(R^3\int_\xi e^{-jR\omega}\to1/(\pi^2 j^3)\) 及 \(Cj^{-3}\) 的支配上端展开对数，得到 H2 后的极限（余弦级数为 \(4\pi^{-2}\sum_{j\ge1}(1-\cos(2j\theta))/j^4\)）。 \(\mathcal W_R\) 的一致有界 Lipschitz 性和 \(\mathcal W_R\ge c\sin^2\theta\) 由同一展开、后者只取第一项，故取 \(f=\mathcal W_R\) 给
\[
 E_{\rho_R}\sin^2\phi_0=O(\beta^{-c}),\qquad
 \rho_R\{V^{-1}\sum_x \mathcal W_R(\phi_x)\ge v\}
               \le \exp[-(v-C\beta^{-c}) V/R^3].                   \tag{H44}
\]

## 10　传给热迹、两片和有符号作用差的量

对任意固定 \(0<\gamma<0.261\)，G34–40 的应用中可把 \(1/4\) 换为 \(0.261\)。以下写出所需限序。

* \(R\to\infty,\ R\le\beta^\gamma\) 时，\(2\log\mathsf K(R)-\log\mathsf K(2R)=(\pi^2/8+o(1))V/R^3\)。原绕时半迹 \(T_x=\cos\phi_x\) 满足
\[
 \lim {R^3\over V}\log E_{\rho_R}
           \exp\{u R^{-3}\textstyle\sum_x(1-T_x^2)\}
                   =(u-\pi^2/12)_+
\]
对固定实 \(u\) 成立。因为 \(\theta(\pi-\theta)\ge(\pi^2/4)\sin\theta\)，中心角和端点均取等。该标量不等式可令 \(y=|2\theta/\pi-1|\)，考察 \(1-y^2-\cos(\pi y/2)\) 的二阶导只换号一次及两端值。
* 对 G36 的整带 \(A\)、两侧各 \(s_0\) 步后的外部 \(B_0'\)，余宽 \(m\ge2s_0\)，三旁观周期至少 \(2L\)，有
\(I(A:B_0')\le2\log\mathsf K(2s_0)+2\log\mathsf K(m)\le C V/s_0^3\)，
其中 \(1\le s_0\le\beta^\gamma\)。G36 是同一正核上的有限格迹不等式，用两端片平方核的对角作试律，未改变原带条件。若 \(s_0\to\infty,\ m/s_0\to\infty\)，由迹单调把 \(m\) 下取到 \(\min(m,\lfloor\beta^{\gamma'}\rfloor)\)，\(\gamma<\gamma'<0.261\)，则上端改为 \((\pi^2/60+o(1))V/s_0^3\)。由此在 [G38–39 的真实中心化源及几何](../physical-gauge143/README.md) 上，原物理前缀先加细、墙宽为 \(h_{\rm w} k\)，\(0<h_{\rm w}<1/4\)，同一平移打包的空档可取 \(\lfloor\beta^{\gamma'}\rfloor\)。其附加误差为 \(O_{h_{\rm w}}((s_0/\beta^{\gamma'})^3+s_0^4\log(2+\beta)/k)=o(1)\)。故 \(E_\rho D_0\le C s_0^{-3}\)。当 \(s_0\to\infty\) 时，再按 G39 后的交叠区间引理取 \(M=\lfloor\log\beta\rfloor\)，多出的 \(M(s_0/\beta^{\gamma'})^3+M\beta^{\gamma'}s_0^3\log(2+\beta)/k\to0\)，得 \(\limsup s_0^3 E_\rho D_0\le\pi^2/60\)。此处 WL28 的应用取 \(s_0\ge3\)。这里的 \(D_0\) 指 [WL28](../physical-walls141/README.md) 的源，和第 2 节的协变差分无关。
* 固定格点数，\(N_i\ge 2\lceil(2\beta)^3\rceil\)，\(2\le R\le\beta^\gamma\)，积分变量为裸耦合 \(B'\in[\beta,2\beta]\)。\(\bar L\) 为一个顶点六面价的平移平均，\(E_{R,B'}\bar L=E_{R,B'}S/(RV)\)。则
\[
 \sup_{\beta\le b_1\le b_2\le 2\beta}
 \left|R^4\!\int_{b_1}^{b_2}
        (E_{2R,B'}\bar L-E_{R,B'}\bar L)\,dB'\right|
                         =O(\beta^{-c}).
\]
对 \(X_R=Z_R[0]^2/Z_{2R}[0]=\mathsf K(R)^2/\mathsf K(2R)\)，\(\partial_{B'}\log X_R=2RV(E_{2R,B'}\bar L-E_{R,B'}\bar L)\)。先积分再用 H2，主项与耦合无关。没有对余项求导，也没有得出绝对值积分上端。

## 11　新窗的中心号和反向奇根

本节只取 \(\beta^{0.249}\le R\le\beta^{0.261}\)，热时间仍为 \(R\)。旧窗可用 G41–42。令 \(B_*=16r\)，\(D=2B_*\)，\(N_i=B_*n_i\)，\(n_i\in4\mathbb N\)，各 \(N_i\ge2L\)，\(A_{\min}=\min_{i<j}n_i n_j\)。则任意空间两点
\[
        \rho_R\{T_xT_y<1/2\}
          \le C e^{-c b^3}+C n_1n_2n_3 e^{-c b^3 A_{\min}} .       \tag{H45}
\]
沿第一空间轴作转移，保留旁观周期 \(R,N_2,N_3\)。把时间缝上的时间边共同乘 \(-1\)，首根归一后此中心奇扇区最大根记 \(\lambda_-\)。则
\[
          0<-\log\lambda_-
             \le \exp[-c b^3n_2 n_3]
             \le \exp[-c' b\,N_2N_3/R^2].                          \tag{H46}
\]
这里 \(b^3\) 是 \(V/R^3\) 速度下单块的量级。G41 的旧网距 \(\lfloor c_0\sqrt\beta/R\rfloor\) 在新窗上端小于 \(R\)，故另证。

**标架控制基本角。** 若 \(\mathcal B(B)\) 不发生，记提升后的标架为 \(g(t,x)\)。则 \(g(0,x)P_{\rm time}(x)g(R,x)^{-1}\) 距一至多 \(Rh\)。原 \(\phi_x\) 与 \(g(0,x)g(R,x)^{-1}\) 的特征角相差至多 \(C Rh\)，因为群元 \(g(0,x)^{-1}g(R,x)\) 与其逆及共轭有相同角。对相邻点，比较 \(t=0,R\) 两根**相同原空间边**的提升，变换后两者距一至多 \(h\)，可消去原边，得到
\[
 |g(0,x)g(R,x)^{-1}-g(0,y)g(R,y)^{-1}|\le 2h .
\]
故全块基本角振幅至多 \(C(R+D)h=o(1)\)。这里标架不必沿时间周期。

在间距 \(B_*\) 的粗点取中心闭块。若所有角在 \([0,\pi/4]\) 内标好正，在 \([3\pi/4,\pi]\) 内标好负，其余为坏。相邻好块同号。坏块必属至少一类

1. \(\mathcal B\cap\mathcal E\)。
2. 某张面弦距大于 \(e\)。
3. 块内所有点角均在 \([\pi/6,5\pi/6]\)。

第三类因为不属前两类时振幅小于 \(\pi/12\)，同时不在任一好端。对 \(m\) 个指定粗点取最大的奇偶类，至少 \(m/8\) 个，同属一份闭块全铺。第一类的任意指定子集按 H38 后的棋盘上端。第二类在每块选一面，重叠至多八，由 H42 和面数多项式，\(j\) 个指定块代价至多 \(e^{-c j b^4}\)。第三类整铺由 H44 代价 \(\le e^{-c V/R^3}\)，按第 8 节反射，指定 \(j\) 块代价至多 \(e^{-c j b^3}\)。按三个类别的赋值求并，取至少三分之一的那个类，得
\[
          \rho_R\{\text{所给 }m\text{ 块全坏}\}\le e^{-c m b^3}.   \tag{H47}
\]

**周期分离。** 说明由 H47 到 H45 的计数，亦见 G43 后的论证。坏块任填正号，标出两端异号边，共基本面为邻接。每个连通分量与任一基本面交边数为偶。给定一个大小 \(m\) 的分量，每边至少一坏端点，选法 \(\le2^m\)，至少 \(m/6\) 个不同坏点。含一根指定边的连通集数 \(\le C^m\)（按生成树往返）。大小 \(\ge A_{\min}\) 的按所有根边求并给 H45 第二项。较小分量在每个轴至少避开一条同轴整圈，逐面平移得其与所有闭路交数为偶。若两粗点异号，某分量与它们间的路交数为奇。其在每个轴的顶点投影须含两粗点坐标中的至少一个，否则可在两个不碰该分量的横截面上分别走到避开的同轴圈，再沿该圈相接。投影径至多 \(2m+2\)，故根边候选至多 \(C(m+1)^3\)。求和得第一项。两实点各取预定含它的闭块，若好且同号则半迹乘积至少 \(1/2\)，加两次坏概率即 H45。

**奇根。** 固定 \(R,N_2,N_3\)，选最大四的倍数 \(n_1\le\exp(c_1 b^3 n_2n_3)\)，\(c_1\) 充分小，\(d_1=N_1/2\)。H45 得 \(E T_0 T_{d_1}\ge1/3\)。第一轴的归一正转移 \(S_1\) 与中心翻转对易，乘子 \(O=T_x\) 只连接相反特征，\(\|O\|\le1\)。因此
\[
 {1\over3}\le {\operatorname{Tr}(O S_1^{d_1} O S_1^{d_1})
                        \over\operatorname{Tr}S_1^{2d_1}}
          \le 2\lambda_-^{d_1}\operatorname{Tr}S_1^{d_1}.
\]
严格正核的首根单重且中心偶，首根未归一前用常数试律下端 \(e^{-C\beta R N_2N_3}\)，核至多一，其二次 HS 范数上端给
\(\log\operatorname{Tr}S_1^{d_1}\le C\beta R N_2N_3\)。代回吸收多项式即 H46。由 H44–45 在整除且长宽比有界的空间上 \(E T_x T_y\to1\) 一致于距离，单点中心奇均值严格为零。这里的奇根是沿另一空间轴转移，带一根趋零物理长度的旁观热轴。

## 12　独立平坦复算、反测和适用边界

### 12.1　可直接复算的二阶常数

H37 的同一常数还可取平坦 \(N^4\) 周期格的 H19，每个方向的常边和常点规均删除，按顶点归一后取 \(N\to\infty\)。给出等价理由。在该有限格令 \(\tau=1/N\)，则最小非零平坦根 \(4\sin^2(\pi/N)>4\tau^2\)，物理协方差为旋度平方的 Moore–Penrose 逆。H10 成立且 \(J=O(1+\log N)\)。以 \(\beta=N\) 只作 H30–32 的截断参数，低根数有界，\(h=d=0\)。H31 的误差估计逐项仍成立（空间无壁），H33–36 的收缩误差同样趋零。有限传播距离 \(O(N^{0.111})\) 内与无限平坦格逐项相同。因此下述周期计算的极限为 H37。这里没有对 \(N^4\) 的 Wilson 积分使用 H3。

为说明归一，令 \(D\) 为普通点差分，\(C=(d_{\rm fl}^*d_{\rm fl})^+\) 和 \(Z=D^+\) 均只取**单色**。各色独立，边点和阵记 \(A\)，\((Az)_{xy}=z_x+z_y\)。设 \(v=AZ\)。高斯边为 \(x_i\in{\mathbb R}^3\)，\(E x_i^\alpha x_j^\delta=C_{ij}\delta_{\alpha\delta}\)。每张面按环路次序取带符号四边 \(w_{p,a}\)，依次为 \(+i,+j,-i,-j\) 对应的实际边对数。令 \(Q_p(x)\) 为 \(1-\operatorname{Re}\prod_{a=1}^4\exp(t w_{p,a})\) 的 \(t^4\) 系数，\(C_{pI,qJ}\) 是两张面有序三边子集的带符号单色交叉协方差阵。则
\[
 \begin{split}
 c_{\rm vac}=\lim_{N\to\infty}N^{-4}\bigg[
        &-\sum_i C_{ii}-2\sum_i C_{ii}(DZ)_{ii}
             +3\sum_{i,j} C_{ij}v_{ij}v_{ji}\\
        &-\sum_p E Q_p(x)
             +3\sum_{p,q}\sum_{\substack{|I|=3\\|J|=3}}
                                      \det C_{pI,qJ}\bigg].         \tag{H48}
 \end{split}
\]
三边子集按原环路次序，不再对它内部的排列计重。逐边
\[
 \log\det W(tx)=-t^2|x|^2/3+O(t^4),\qquad
 V(tx)=D-t[x]_\times A+t^2[x]_\times^2 D/3+O(t^3),
\]
由指数导数或其逆的乘积展开。代 H36 且
\(\operatorname{Tr}([x]_\times[y]_\times)=-2x\cdot y\)，得前三项。作用三次项是每张面上四个有序三边标量三重积之和，色反对称使同一三次项的内部配对为零。两个三重积的高斯配对为六倍行列式，结合半因子即得末项。四次项中的次数分拆分别是 \(4,3+1,2+2,2+1+1,1+1+1+1\)。尤其 \(3+1\) 给 \(-\sum_{a\ne b}|w_a|^2(w_a\cdot w_b)/6\)。

程序用两种方法交叉核算 H48 的五项。在 \(2^4\) 直接构造点边差分和旋度，逐色用反对称生成元、四次齐次式极化和三色张量收缩。另一种方法用 Fourier 乘子，在非零动量 \(d_i=1-e^{i\xi_i}\)、\(\lambda=\sum_i |d_i|^2\) 处取 \(C=(I-dd^*/\lambda)/\lambda,\ Z=d^*/\lambda\)。三次收缩用所有三阶子式均为一的矩阵
\[
        W_3=\begin{pmatrix}1&0&0&1\\0&1&0&-1\\0&0&1&1\end{pmatrix}
\]
和 Cauchy–Binet 一次合并十六个行列式。二者最大差约 \(1.6\cdot10^{-15}\)。部分周期格的每顶点合计如下，数字仅用于反测，没有把有限 \(N\) 的近似值用作极限常数。

| \(N\) | 4 | 6 | 8 | 12 | 16 |
|---|---:|---:|---:|---:|---:|
| H48 有限和 | 0.8936403 | 0.9052899 | 0.9073074 | 0.9080876 | 0.9082268 |

### 12.2　哪些推广会失败

* 在 \(R=\beta^{0.260}\) 附近，H4 的 \(eR^2\) 量级为 \(b^{22}\)。若直接把 G14 的整阵小扰动、G30 的逐面最大误差拿来，已失去相对小量。H14 是删少数大相对本征值后按秩付费，H18 是对每个填充位置先平移求和。若某个高频体积比较又需要 \(u^2\|F_*\|_\infty=o(1)\)，该比较不能用于本轮第二截面。
* 半正定次序不能直接平方。取 \(R_0=\operatorname{diag}(1,100)\)，\(C_2=\left(\begin{smallmatrix}1/2&5\\5&50\end{smallmatrix}\right)\)，则 \(0\preceq C_2\preceq R_0\)，首对角 \((C_2^2)_{11}=25.25\)，而 \((R_0^2)_{11}=1\)。H12 用平均二范。
* 任意偏置的截面上，三次项的线性高斯投影一般非零。用程序中的一个实际四边面和四根三色边上的四个实高斯方向，中心化后 H35 贡献约 \(0.00988375\)，省掉中心化则约 \(0.01345751\)。H19 的 \(B_2\) 扣掉常向量使下端试律均值不动，并使上端的线性项可消去。H48 中自动消失依赖平坦全色对称。
* 非平坦点规方向 \(BD\) 通常非零。H15 使用两组列消去 \(Y\)，误差包含 \(\|X\|_{\rm HS}\|Y\|_{\rm HS}\)。将 \(BD\) 当零会漏项。H38 反射的是 \(\mathcal B\cap\mathcal E\)，若只给 \(\mathcal B\) 单块概率再直接相乘，既缺独立性也缺整铺作用量估计。

### 12.3　物理域和三个对照

同一裸历史上，每个已固定物理前缀先取相容细格、再扩盒，\(k\) 步为一个物理单位、\(\beta\asymp\log k\)。本轮 \(R/k\to0\)，\(\beta^{0.261}/k\to0\)。H46 是有热短轴的中心奇扇区首能量**上界**，不属于固定物理正时长的真空下界。保留相同四体积减法以及原热表时，冷端 \(X_nJ_n=O(1)\)、\(b_n\to0\)、S1、WL34 的物理慢谱和单尺度 32 仍未由本轮推出。没有证明质量隙或无隙。

* 紧 \(U(1)\) 纯 Wilson 可在一道时间缝上共同乘任意相位，面权和 Haar 均不变。单点时间环均匀，\(E\sin^2\phi=1/2\)。伴随色相位恒零，H44 对它不成立。三份自由 Maxwell 非零动量振子可以给同一 \(\pi^2/15\) 系数，动量 \((2\pi/x,0,0)\) 的横极化光子 \(E=2\pi/x\) 在 \(x=Y\) 给 \(YE=2\pi\)，固定 \(Y\) 再伸 \(x\) 给零。紧圆还须保留平坦角与通量。H2 的幂与系数不能单独给出冷端正下界。
* Banks–Zaks 窗口和热边界的 \(\mathcal N=4\) 共形对照有不同的物质积分、热边界条件和可能不同的中心实现。H5、H19、H38 的单核序及 H48 的色收缩均依赖纯 Wilson 权。若某共形模型在四边同比放大时保持非平凡有界热表，H2 没有迫使该表衰减。
* 三维 Ising 型解禁闭临界对照要固定物理热宽 \(Z_c=1/T_c>0\)。此时 \(R\asymp k\)，H4 的网距、H38 每块费用及 H43 的压强精度都没有给出所需结论。H45 所在的热宽趋零，不能用以确定临界指数或解析穿越临界点。

### 12.4　复算入口

在项目根运行

~~~sh
python3 -I -B math_tools/handoffs/2026-12-15/physical-heat144/check.py
~~~

仅需 Python 3 与 NumPy，无外部数据、无文件写入，固定种子和单线程。程序核算尺度余量、非平坦四维截面的 H15、H36、时间提升与中心角、H23–27 的高斯配对及四元数作用三四次导数、H12 的反向例、H35 同面边对上的张量积压缩以及 H48 的两种独立计算。当前通过 860 项断言。高斯求积在一个四边面的四个实方向进行，检验三次投影和二阶系数。有限格计算不验证任意大 \(\beta\) 的不等式，关于该范围的论证在第 2–9 节。建议独立复查 H14 的归一列消元、H22 在开壁的分部求和、H31–36 的非局部收缩和 H38 的整铺限定。

