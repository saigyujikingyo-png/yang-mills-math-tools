# 跨周期对径片在有限热时间内的均力平方

**结论。** 在原来的普通圆或一致中性圆上，任意 d 条空间边可以作为一整块。将三套条件律同时在单位三球上作热流，积分至 \(T=\log(64d/\epsilon^2)/6\)，其中 \(0<\epsilon\le1\)。以两条不等长弧形成的真实中圆作外层，仅积到 T 的两组均力差平方和 \(\Xi\) 满足
\[
 \boxed{\quad \Xi\ \le\ -2\log A(L,R)\
              \le \frac{\Xi}{1-\epsilon/3}.\quad}                    \tag{1}
\]
分块可各取自己的 T。常数与裸耦合、格距、前缀、块形无关，不用单边弱耦合收缩。不必知道各圆配分函数。**这个结论消掉了由 Haar 密度上确界引入的显式因子。** 余下的真实后验差、空间总和与条件抽样成本仍须控制。

## 1　怎样在原圆上取得 \(\Xi\)

沿用[两个对径片条件律](../neutral-tilt/FACES.md)。固定同一空间、同一格距和裸参数，\(K_u\) 表示长 u 的同一个正转移核。记
\[
 p=K_{L/2}^2/Z(L),\quad q=K_{R/2}^2/Z(R),\qquad
 r=K_{L/2}K_{R/2}/Z((L+R)/2)=\sqrt{pq}/A(L,R).
\]
平方和相乘均逐点。r 在长度 \((L+R)/2\) 的真实中圆读 0 与 \(L/2\) 两片，另一弧长 \(R/2\)。中性版本中每条臂各自作八个中心像的核平均，选标签时按实际条件权积分，不能把两臂绑成同一扭转。体积归一与共同真空能平移均已相消。

按任意预定顺序分块，前缀记 h。可以只分一块读完两片，也可以每片先读一棵树，树上的共同 Haar 不收费。由相对熵链式法则，
\[
 -2\log A=\sum_B E_{h\sim r_{<B}}
   [\,\mathrm{KL}(r_B\Vert p_B)+\mathrm{KL}(r_B\Vert q_B)\,].        \tag{2}
\]
下标 B 表示给定同一 h 后的块条件密度。一般 \(r_B\ne\sqrt{p_Bq_B}/\int\sqrt{p_Bq_B}\)，未读部分必须按各自整圆保留。此处延用[中圆链式分解](../circle-pins/PINS.md)，改变的是如何在有限范围算出每块费用。

在固定 h 的 d 边块上令 \(\mathcal H_s=e^{s\sum_e\Delta_e}\)，每个 \(\Delta_e\) 是半径一的 \(S^3\) 的 Laplace–Beltrami 算子，第一非零本征值为 \(-3\)。此处 s 是附加热时间，和物理圆长独立。对 \(f=p_B,q_B,r_B\) 置 \(f_s=\mathcal H_sf,\ S_{f,s}=\nabla\log f_s\)，三个梯度取同一左乘正交标架。定义
\[
 \begin{split}
 \Xi_B(h)=\int_0^{T_B}E_{y\sim r_{B,s}}\left[
   \|S_{r_B,s}(y)-S_{p_B,s}(y)\|^2+
   \|S_{r_B,s}(y)-S_{q_B,s}(y)\|^2\right]ds,\quad
 \Xi=\sum_B E_{h\sim r_{<B}}\Xi_B(h).
 \end{split}                                                        \tag{3}
\]

**一行读法。** 取中圆，保留真前缀 h 和本块 x。均匀取 \(s\in[0,T_B]\)，在每条 x 边上独立乘同一个热时间的 \(SU(2)\) 热噪声得到 y。对任一所需的圆 f，在本块原链接 \(z_e\) 上仅加正钉 \(\prod_{e\in B}k_s(y_ez_e^{-1})\)。其余未读边、竖链、内路径及所需中心标签全部按该圆积分。若 \(L_e^a\) 表示令 \(z_e\mapsto e^{tI_a}z_e\) 的单位切向导数，则
\[
 (S_{f,s})_{e,a}
   =E_{f}\!\left[L_e^a\Big(\beta\sum_{\square\ni e}
                   \operatorname{ReTr}(U_\square)/2\Big)\ \bigm|\ h,y\right].    \tag{4}
\]
热核为中心函数，同时左乘 \(y_e,z_e\) 不变。先对 y 求导，再对 z 在 Haar 下分部积分，导数转移到原密度。对中性标签，将扭曲放到远离插入端的时间层。若某个端点扭曲原先写在当前片上，先作中心换元再对该片求导。每个面按实际取向和重数求导。用树坐标时固定树后只发生对应的正交标架变换。式 (4) 对块内相邻链接也成立，热噪声独立并不意味着受钉的场独立。

对每个差用两套给定 \(h,s,y\) 后独立的真条件读数交乘，乘以 \(T_B\)，即为 (3) 的无偏行。r 的第一份场可沿用给出 h、y 的真实中圆。若随机选块，另除选中概率。每条原边的六面向量长度至多 \(6\beta\)，故不含选块因子的单行绝对值至多 \(288\beta^2 dT_B\)，仍会带符号。单次原场直接平方会加上条件方差，有限步热浴也不自动成为独立重抽。

## 2　为什么到有限热时就够

两个严格正的光滑密度 f、g 同时热化。紧流形分部积分直接给
\[
 -\partial_s\mathrm{KL}(f_s\Vert g_s)
   =\int f_s\|\nabla\log f_s-\nabla\log g_s\|^2 .
 \tag{5}
\]
所以 (3) 正好是 (2) 每块的初值减去 T 时刻的余项。下证余项相对初值至多 \(\epsilon/3\)。

概率 Haar 下单球热核在单位元的值为
\(k_s(1)=\sum_{j\ge0}(j+1)^2e^{-j(j+2)s}\)，由球面调和的谱及重数即得。乘积核每一行对 Haar 的平方误差积分为 \(k_{2T}(1)^d-1\)。故两行总变差的上确界 \(\theta_T\) 满足
\[
 \theta_T\le\sqrt{k_{2T}(1)^d-1}
 \le\sqrt{\exp(5\epsilon^2/64)-1}<\epsilon/3 .                       \tag{6}
\]
确实令 \(z=e^{-6T}=\epsilon^2/(64d)\)，有
\(k_{2T}(1)-1\le(1+z)/(1-z)^3-1\le5z\)。末步用凸性把 \(\epsilon^2\) 提到指数外的增量前。

为核对该常数对相对熵的方向，取任意质量 1 的 p、q，\(\gamma\ge1\)，令 \(U_\gamma=\int(p-\gamma q)_+\)。有符号差的正负部质量分别是 \(U_\gamma,U_\gamma+\gamma-1\)。归一正负部送过同一信道后为两行混合，总变差至多 \(\theta_T\)。多出的负质量只会减少正部，故 \(U_\gamma\) 至少按因子 \(\theta_T\) 收缩，即新值至多 \(\theta_T U_\gamma\)。交换 p、q 也成立。对凸函数 \(\phi\) 在 1 处展开并积分，\(\phi\) 散度由这两种正部以 \(\phi''(\gamma)\) 和 \(\gamma^{-3}\phi''(1/\gamma)\) 作非负加权。取 \(\phi(x)=x\log x\) 或 \(\phi(x)=(1+x)/2-\sqrt x\)，便得 KL 和 \(1-A\) 的同一收缩。由 (5) 得 (1)。这里收缩的是外加的乘积热信道，未用 Wilson 单边条件分布之间的最坏影响系数。

要在[原判据 (11)](../neutral-tilt/FACES.md)中不损失 b，取 \(\epsilon=1/\log P\) 供大 P 使用。相对 \(T_B=\log(64d)/6\) 只需多 \((\log\log P)/3\)。若前一对 \(\Xi_0\le(b+o(1))\log P\)，后一对 \(\Xi_1=o(1)\)，即得相应阈值。若 \(\Xi_0=O(P^{-g+o(1)})\) 且趋零，则 \(1-A_0^2\le-2\log A_0\) 给[直接带判据](../neutral-tilt/BAND.md)。这是充分条件，没有从少数局部块推及所有块。

## 3　原作用的可解跨周期复算

二维 \(SU(2)\) Wilson，空间周长 8，\(\beta=30\)，两圆为 6、18，中圆 12 在 0、3 读片。在每片只剩一个 holonomy 的树规范中，d 为 2。按[二维角色展开的原推导 (2.20)–(2.29)](https://arxiv.org/pdf/2110.05800#page=6)，去掉共同常数后
\[
 K_j(x,y)=\sum_{m\ge1}
     [I_m(\beta)/I_1(\beta)]^{8j}\chi_m(x)\chi_m(y).
\]
中性版本每条臂只留奇数 m。对两片密度的角色系数 \((m,n)\) 乘 \(e^{-s(m^2+n^2-2)}\) 正好是所需热流。\(x=\operatorname{ReTr}U/2\) 时沿单群元的梯度平方为 \((1-x^2)(\partial_x f)^2\)。取 \(T=\log(128)/6\)，[同名程序](seed10-sources.py)给出下表。

|选择|真 \(-2\log A\)|\(\Xi_T\)|终点两项 KL 合计|
|---|---:|---:|---:|
|全迹|.07045597490817|.07045195412530|.000004020782875|
|两臂各自中性|.001491568149388|.001491568144026|\(5.3624\cdot10^{-12}\)|

两片各 36 个径向节点、48 个时间节点改为 52 和 80 后，表中数值最大变化小于 \(2.2\cdot10^{-15}\)。程序分别积分导数、核对端点相减及热迹比。以上是浮点交叉检查，没有区间包围，也没有使用第 265 阶段的同长圆档案。

## 4　另一种读法，从独立 Haar 起步

这里把两片作为一整块，只需两个圆的条件均力。以下推导也可对某个固定前缀下的一对块律使用，所得为该块自己的亲和度。多个这样的块不能直接按中圆累加，须用 (2) 或[逐块亲和度路径 (14)](../neutral-tilt/FACES.md)。

置 \(F_s=\sqrt{p_s q_s},\ A_s=\int F_s,\ V_s=\|S_{p,s}-S_{q,s}\|^2/4\)，有
\[
 (\partial_s-\Delta)F_s=V_sF_s,\qquad
 J_T=\int_0^T E_{F_s/A_s}V_s\,ds=\log(A_T/A).
\]
由 (6) 后的收缩和对数凹性，\(A_T\ge1-\theta_T+\theta_T A\ge A^{\theta_T}\)，从而
\(J_T\le-\log A\le J_T/(1-\theta_T)\)。要免去中间未知的几何均值律，令 \(\phi_s=\mathcal H_sF_0/F_s\)。对乘积 \(F_s\phi_s\) 求导得到
\[
 \partial_s\phi_s=\Delta\phi_s+
 (S_{p,s}+S_{q,s})\cdot\nabla\phi_s-V_s\phi_s,\qquad\phi_0=1 .
\]
从 d 个独立 Haar 群元 \(Y_0\) 出发，取时变生成元
\(\Delta+(S_{p,T-t}+S_{q,T-t})\cdot\nabla\)。定义
\[
 W=\exp\{-\int_0^T V_{T-t}(Y_t)\,dt\},\qquad U=E W .
\]
将 Itô 公式用于 \(\phi_{T-t}(Y_t)\) 乘截至 t 的折扣，漂移为零。有限格上所有系数光滑有界，故
\[
 E[W\mid Y_0]=\phi_T(Y_0),\qquad
 A=E[F_T(Y_0)W],\qquad A_T-A=E[F_T(Y_0)(1-W)].                       \tag{7}
\]
这是两个值域在 [0,1] 内的路径读数。末项仍须补 \(1-A_T\)。

若取 \(T=\log(64d)/3\)，单球上 \(\lvert k_T-1\rvert\le 5/(64d)\)，乘积上下界和 (6) 分别给出
\(59/64\le F_T\le e^{5/64},\ \theta_T<1/25\)。于是
\[
 \boxed{\frac{59}{64}U\le A\le e^{5/64}U,\qquad
 \frac{59}{64}(1-U)\le 1-A\le\frac{25}{24}e^{5/64}(1-U).}            \tag{8}
\]
得到多项式指数只需 U。程序由 \(\mathcal H_TF_0=A r_T\) 计算存活概率并核对 (7)、(8)，未模拟随机微分方程。(7) 要求真后验均力和连续时间积分。将有限批次的无偏均力代入漂移、平方和指数不会自动保留等式。

## 5　较短时域的正负矩及其界限

在 \(T=\log(64d)/6\) 上，逐点相乘会重新引入维数代价。可改用两个公开证明中的步骤。

**正负矩。** [OpenAI/math 的球形随机感知机预印本，第 9 页式 (4) 后](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-free-energy-of-the-spherical-random-perceptron-September-24-2026/The-free-energy-of-the-spherical-random-perceptron-September-24-2026.pdf#page=9)对平均后的指数积分同时以 Jensen 控正矩和逆矩。这里对 \(\alpha\ge1\) 或 \(\alpha<0\)，各圆终点密度都是乘积热核的概率混合。先用 Cauchy，再在各自混合内用凸性，
\[
 E_{\rm Haar} F_T^\alpha\le
 (E_{\rm Haar}p_T^\alpha E_{\rm Haar}q_T^\alpha)^{1/2}
 \le(E_{\rm Haar} k_T^\alpha)^d .
\]
令 \(u=3/(4\sqrt d)\)。由 \(z=e^{-3T}=1/(8\sqrt d)\) 和 \((1+z)/(1-z)^3-1\le6z\)，有 \(|k_T-1|\le u\)。\(\log k_T\) 的取值跨度至多 \((\log 7)/\sqrt d\)，因为 \(\log((1+u)/(1-u))\) 凸且在零为零。令 \(C=(\log 7)^2/8\)，Hoeffding 引理与 \(E_{\rm Haar} k_T=1\) 给 \(-C/d\le E_{\rm Haar}\log k_T\le0\)，故
\[
 E_{\rm Haar} F_T^r\le e^{Cr^2}\quad(r\ge1),\qquad
 E_{\rm Haar} F_T^{-t}\le e^{C(t^2+t)}\quad(t>0).
\]
取 \(\Psi=W\) 或 \(1-W\)，记 \(v=E\Psi,\ L=\log(1/v)\)。两次 Hölder 给
\[
 v^{1+1/t}(E F_T^{-t})^{-1/t}\le E[F_T\Psi]\le
 v^{1-1/r}(E F_T^r)^{1/r}.
\]
选 \(t=\sqrt{L/C}, r=\max(1,\sqrt{L/C})\)，有
\[
 \left|\log E[F_T\Psi]-\log v\right|\le C+2\sqrt{CL}.                \tag{9}
\]
端点用极限。由 (7)，W 给 A。选择 \(1-W\) 后从 \(A_T-A\) 改成 \(1-A\)，对数上端再加 \(-\log(1-\theta_T)\) 即可。因此若待估量有固定多项式指数，两种热时间都保留该指数。

**用正性及接触点改进转移常数。** [Claude (Anthropic) 的无自旋模自举预印本，第 2.2 节式 (2.5)](https://hexagonmath.org/pdf/2611.00174v1#page=9)在允许谱上验证线性泛函的符号，用达到上界的支撑点限制极值。这里对应的是一个只给质量、均值、二阶矩和支撑范围的矩问题。令 \(X=k_T,\ EX=1,\ \sigma^2=E(X-1)^2=k_{2T}(1)-1\)。取
\[
 \eta=\operatorname{sgn}[\alpha(\alpha-1)(\alpha-2)],\quad
 z_*=1+\eta u,\quad b_*=1-\eta\sigma^2/u,\quad
 \xi=\sigma^2/(u^2+\sigma^2)
\]
且符号为零时选正号。二次多项式 Q 在 \(z_*\) 插值、在 \(b_*\) 与 \(x^\alpha\) 相切。Hermite 余项给
\[
 x^\alpha-Q(x)=\tfrac{1}{6}(x^\alpha)'''|_{x=\zeta}
                  (x-b_*)^2(x-z_*)\le0\qquad (1-u\le x\le1+u).
\]
两点律 \(\xi\delta_{z_*}+(1-\xi)\delta_{b_*}\) 支撑合法并匹配前两矩，积分 Q 时恰好取等号。故
\[
 E_{\rm Haar} F_T^\alpha\le
 [\xi z_*^\alpha+(1-\xi)b_*^\alpha]^d.                               \tag{10}
\]
这是约束下的单球最优矩上界。真实热核分布一般不取等号。取 \(d=4\cdot24^3+2\)，式 (10) 对 \(\alpha=-2,1.5,3\) 分别为 1.20708855、1.02372566、1.20644361。原文的随机约束和模不变性均未假设到 Wilson 场上，(9)、(10) 是这里的独立推导。

**热时间尺度的限制。** 对任意输入无法普遍将 \(\log d/6\) 的首项再缩小。令 \(\rho_\pm(v)=1\pm c v_0,\ 0<c<1\)，p、q 分别是 \(\rho_+^{\otimes d},\rho_-^{\otimes d}\) 的两种固定不同权重混合。热化只把 c 换成 \(ce^{-3T}\)。两个分量的亲和度至多
\((1-c^2e^{-6T}/8)^d\)，因为 Haar 下 \(Ev_0^2=1/4\)。若 \(de^{-6T}\to\infty\)，此量趋零。保留混合标签给亲和度下界，展开两组平方根的交叉项给同一下界加上至多两倍分量亲和度的上界。因此初、末两亲和度均趋向相同的两点权重亲和度，亏量之比趋一。此例限定的是对任意输入的统一收缩，不排除特定 Wilson 条件律有更快的衰减。

## 6　固定钉和、条件分组及单边上界的锐性

### 6.1　固定钉和不需要损失

用 \(Z_1(r)=2I_1(r)/r,\ F(H)=\log Z_1(|H|)\)，令 \(p_H(v)=e^{H\cdot v-F(H)}\) 为纯场。记 \(M(r)=(\log Z_1)'(r)\)，\(h(r)=M(r)/r\)。对球面积分用 \(\Delta_{\mathbb R^4}e^{H\cdot v}=e^{H\cdot v}\)，得到
\[
 rh'=1-4h-r^2 h^2,\qquad h(r)=1/4-r^2/96+O(r^4).
\]
在正的驻点有 \(rh''=-2rh^2<0\)，因此 \(h'<0\)。切向曲率 h 和径向曲率 \(M'=h+rh'\) 均至多 \(1/4\)。对 \(G,H\) 间线段积分得
\[
 \begin{split}
 -\log\int\sqrt{p_Hp_G}
 &=\tfrac12(F(H)+F(G))-F((H+G)/2)\le |H-G|^2/32=W_e/24,\\
 \mathrm{KL}(p_H\Vert p_G)
 &=F(G)-F(H)-\nabla F(H)\cdot(G-H)\le |H-G|^2/8 .                   \tag{11}
 \end{split}
\]
首式 \(W_e=\int|\Pi_v(H-G)|^2dv=3|H-G|^2/4\)，弱场极限达到该比率。若线段离原点至少 R，还可把两上界乘 \(4h(R)\)。

**可直接在四维原格使用的分组。** 每块 B 内取互不共面的边，或将原块按共面图着色后分次读。一个四维链接有六个相邻面，每面最多另接三边，因此最多 19 色即够。给定前缀和全部块外自由度，块律为 \(\prod_{e\in B} p_{H_e}\)。记 \(\mu_f\) 为圆 f 在给定前缀后整组钉和的真实联合律。若先积掉 B，块外权要包括 \(\prod_e Z_1(|H_e|)\)。对 r 和 f 的钉和作任意耦合 \(\pi\)，用相同的 \(\pi\) 分别混合两套纯场乘积。由联合凸性、乘积可加性及 (11)，
\[
 \mathrm{KL}(r_B\Vert f_B)
 \le\inf_{\pi\in\Pi(\mu_r,\mu_f)} E_\pi\sum_{e\in B}
 \left[F(G_e)-F(H_e)-\nabla F(H_e)\cdot(G_e-H_e)\right]
 \le \tfrac18 W_2^2(\mu_r,\mu_f).                                   \tag{12}
\]
\(W_2\) 用整组四元数的欧氏距离。选 \(f=p,q\) 代回 (2) 即可。可用任何已构造耦合上界第一项。一般不允许各边各取一个最优耦合再相加，因为这样可能破坏整组钉和的边际联合律。甚至单边上，若两个钉和分别有均匀方向和两个不同的固定半径，边混合均为 Haar，左边为零，右边为半径差平方的八分之一。无须读的树边应先去掉。

### 6.2　只保留 Haar 均力平方时，混合会改变最优量级

对[原上界 (15)](../neutral-tilt/FACES.md)，记 \(c_\beta=e^{6\beta}/Z_1(6\beta)\)，\(\ell=\log(p_e/q_e)\)，\(W_e=\int|\nabla\ell|^2\)。由原支撑平面论证，插值律 \(\rho_t\propto p_e^t q_e^{1-t}\) 密度至多 \(c_\beta\)。因此 \(\|\rho_t\|_{3/2}\le c_\beta^{1/3}\)。对去掉 Haar 均值的 \(f=\ell-\bar\ell\)，由[球面锐 Sobolev 不等式](https://annals.math.princeton.edu/1993/138-1/p05)及[概率归一的表述](https://www.ceremade.dauphine.fr/~dolbeaul/Preprints/Fichiers/stability-ppn.pdf#page=12)，
\[
 \operatorname{Var}_{\rho_t}\ell\le
 \|\rho_t\|_{3/2}\|f\|_6^2
 \le c_\beta^{1/3}(\|f\|_2^2+\tfrac43\|\nabla f\|_2^2)
 \le \tfrac53 c_\beta^{1/3}W_e .
\]
积分中点 Green 权后和原式取小，得到
\[
             -\log a_e\le \tfrac1{24}
                   \min(c_\beta,5 c_\beta^{1/3})W_e.                 \tag{13}
\]
大 \(\beta\) 时右侧系数为 \(O(\sqrt\beta)\)。

**同一正转移的反例。** 单个三球变量上取
\[
 k_j(v)=e^{j\beta v_0}/Z_1(j\beta),\quad
 \psi_j=\sqrt{k_j},\qquad
 T=\psi_2\otimes\psi_2+\psi_6\otimes\psi_6 .
\]
该核逐点严格正且算子半正定。重叠
\(t=Z_1(4\beta)/\sqrt{Z_1(2\beta)Z_1(6\beta)}\to(3/4)^{3/4}\)。
令 \(G=\left(\begin{smallmatrix}1&t\\t&1\end{smallmatrix}\right)\)。
若 \(G^{n-1}\) 的对角与非对角元分别为 a、b，同一转移长度 n 的单片边际为
\[
 p_n(v)=T^n(v,v)/\operatorname{Tr}T^n
       =(a k_2+2bt k_4+a k_6)/(2a+2bt).
\]
这三个场值都可写成共同 \(4\beta e_0\) 加 \(-2\beta e_0,0,2\beta e_0\) 之一。取 \(n=2,6\)。因 \(b/a\) 两极限不同，各分量极限权重有别，且均严格正。令 \(v_0=\cos\theta,\ y=\sqrt\beta\,\theta,\ s=\beta(1-\cos\theta)\)。由 Bessel 大参数渐近，\(p_n/\beta^{3/2}\) 收敛到不同的 \(j^{3/2}e^{-j y^2/2}\) 正混合乘一个公共常数。故 \(-\log a_e\) 趋向严格正的常数。

具体地，将 \(p_n\) 写成各分量的 \(e^{-js}\) 加权和，\(\bar j_n(s)\) 是以这些项归一后的 j 均值。两律都含有比例不消失的最慢项，因而 \(\Delta\bar j=\bar j_2-\bar j_6\) 一致为 \(O(e^{-2s})\)。由 \(\partial_\theta\ell=-\beta\sin\theta\,\Delta\bar j\) 和 Haar 径向权 \(2\sin^2\theta/\pi\)，得到
\[
 \sqrt\beta\, W_e\longrightarrow
 \tfrac2\pi\int_0^\infty y^4
          \big[\Delta\bar j_\infty(y^2/2)\big]^2dy\in(0,\infty).
\]
支配收敛用 \(s\ge2y^2/\pi^2\)，严格正性来自极限密度不成比例。程序在 \(\beta=4096\) 得 \(-\log a_e=0.0000399636664,\ \sqrt\beta\,W_e=0.0141060538\)，两者之比 0.0028330862。因此只靠场幅、正混合及同一正转移，(13) 的 \(\sqrt\beta\) 阶不能消掉。例子没有实现四维局域规范场及其全部几何约束，不能由此下断言说 Wilson 的真实条件律必然饱和。

## 7　来源与复算边界

[原仓库的固定版本](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e7282d19f96d15bf2f2d6d3e18a33f90bdb9f394/research/neutral-tilt-2026-12-03/math_tools/handoffs/2026-12-03/neutral-tilt/FACES.md#L33-L59)给出了单边亲和度路径和条件均力的定义。[Klartag 与 Ordentlich，命题 1.5](https://arxiv.org/pdf/2406.03427#page=7)处理两个密度共同高斯热化的相对熵导数。其生成元为 \(\tfrac12\Delta\)，式 (5) 在紧群上直接分部积分且使用 \(\Delta\)。[Polyanskiy 与 Wu，式 (7)、(8)](https://arxiv.org/pdf/1508.06025#page=5)列出信道总变差与凸散度收缩的关系，本文在 (6) 后按正部积分给出了所需情形的证明。

[复算程序](seed10-sources.py)使用 NumPy 和 SciPy，无需外部场档案。二维数值检验了 (1)、(5)、(7)、(8)，另核对了 (10) 和 (13) 的量级。四维大体积下仍要支付两对跨周期的真实条件差。固定格距上成立的恒等式和误差常数本身不提供这个随物理尺度衰减的输入。
