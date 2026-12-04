# 有限空间周期盒的反向二矩尾与静止剪切内窗

取四维各向同性 SU(2) 半迹 Wilson，每个空间周期为至少四的偶数，时间先取真空。令 \(P\) 为该盒单片规范不变空间上的真空正转移，\(h_c=\sum_p c_p B_p\) 为各取向、各位置基本面半迹的有限和。下文的谱变量 \(s\) 是 \(P\) 的本征值参数，\(d\mu_c=\langle h_c,dE_P(s)h_c\rangle\)，\(d\nu_c=(1-s^2)d\mu_c\)。取非空紧集 \(K\subset(0,\infty)\)。

**定理。** 每个 \(0<\theta<1/32\) 都有 \(C_{K,\theta}<\infty\)，使所有上述空间盒、\(\beta\in K\) 及系数表都满足
\[
 \big\|P^{-\theta}(P^{-1}-P)h_c\big\|_2
       \le C_{K,\theta}\|c\|_{\ell^2},\qquad
 \int_{0<s<r}s^{-2}\,d\nu_c(s)
       \le \frac{C_{K,\theta}^2}{1-r^2}r^{2\theta}\|c\|_{\ell^2}^2
       \quad(0<r<1).                                                     \tag{1}
\]
这给出[第 32 轮 §2](../../2026-12-03/corner-team/seed32-wilson.md)所需的一致可积性。特别地，令 \(V=L^3\)，取同一起点
\[
 h_L=V^{-1/2}\sum_x(B_{xz,x}-B_{yz,x})/\sqrt2 .
\]
存在仅依赖 \(K\) 的 \(0<a_K<b_K<1\) 和 \(c_K>0\)，使所有偶 \(L\ge4\)、\(\beta\in K\) 有 \(\nu_{h_L}([a_K,b_K])\ge c_K\)，因而同窗内 \(\mu_{h_L}\ge c_K\)。三个取向的单位无迹静止组合也有相同下端。最后这个内窗是格点单位的存在结论。

## 1　真实的一步回拉与其两臂配对

固定一张面 \(p\)，\(F_p\) 为四条空间边，\(x=X_0^{F_p},z=X_{-1}^{F_p},y=X_1^{F_p}\) 为时间规下的三组变量，\(b\) 为片零其余边。记 \(k_z(x)=\exp(\beta\sum_{e\in F_p}x_e\cdot z_e)\)，\(V_b(x)\) 为片内所有碰 \(F_p\) 的磁面指数之和。给定 \(F_p\) 的中央四边以外全部原场，\(x\) 的条件密度正比于 \(e^{V_b(x)}k_z(x)k_y(x)\)，参考律为四份 Haar。时间规与物理单片的识别见[整片 Markov 证明](../../2026-12-03/corner-team/seed19-sources.md)。

对电核积分算子 \(\mathcal K\)，写 \(A_{B_p}=\mathcal K^{-1}M_{B_p}\mathcal K\)，先在多项式上定义，Haar 伴随为 \(\mathcal K M_{B_p}\mathcal K^{-1}\)。置
\[
 G_p^-=\frac{A_{B_p}(e^{V_b}k_z)}{e^{V_b}k_z},\qquad
 R_p^-=G_p^--B_p(y).
                                                                    \tag{2}
\]
依[第 21 轮 (6)–(7)](../../2026-12-03/corner-team/seed21-proof.md)，\(R_p^-\) 的四边外条件均值为零，\(E[G_p^-\mid X_0]=P^{-1}B_p\)。取时间反射 \(R_p^+\)。两臂给定整片独立，两个混项分别作四边条件替换，于是
\[
 \begin{split}
 D_1(p,q)&=\langle B_p,(P^{-1}-P)B_q\rangle=E[R_p^- B_q(X_0)],\\
 D_2(p,q)&=\langle P^{-1}B_p,P^{-1}B_q\rangle-\langle PB_p,PB_q\rangle
          =E[R_p^-R_q^+] .
 \end{split}                                                           \tag{3}
\]
第二式把 \(P^{-2}\) 解释为二次型。两个混项都等于 \(E[B_p(X_1)B_q(X_{-1})]\)。若 \(F_p\) 与 \(q\) 的中央四边及其磁邻面的边均不交，\(R_q^+\) 对 \(F_p\) 外可测，右端严格为零。相同的条件证明也给 \(E[R_p^-R_q^-]=0\) 于相隔位置。一般地，凡局部 \(Z_p\) 均有同一四边外零条件均值，中央支架属于面及固定圈数的磁邻域，就有
\[
 \left\|\sum_p c_p Z_p\right\|_{\rm raw}
       \le \sqrt{d}\,\sup_p\|Z_p\|_\infty\,\|c\|_{\ell^2}.                \tag{4}
\]
这里 \(d\) 可取对称化的重叠图最大闭邻域大小。展开平方后对剩余每一对用 \(2|c_pc_q|\le |c_p|^2+|c_q|^2\)。环面识别只会减少固定几何邻域包含的不同位置。

若设 \(\nu_j=\int s^j\,d\nu_c(s)\)，(3) 直接给 \(\nu_{-1}=D_1(h_c)\) 及 \(\nu_{-2}=D_2(h_c)-\nu_0\)。因此在损失内积 \(\langle u,(1-P^2)v\rangle\) 中，以 \((P^{-1}h_c,h_c)\) 为读数向量，其 Gram 为 \(\bigl(\begin{smallmatrix}\nu_{-2}&\nu_{-1}\\\nu_{-1}&\nu_0\end{smallmatrix}\bigr)\)。各项由有限位移的 (3) 与原一步平方损失取得。

## 2　保持四边条件零的多项式逼近

以下在一条边的单位三球上工作，\(x_i\) 为四元数第 \(i\) 个坐标，\(M_i\) 为其乘法，\(\nabla_i\) 为第 \(i\) 个环境坐标方向的切向导数。电核的单边共轭及其 Haar 伴随是
\[
 A_i=\beta^{-1}(3M_i-\nabla_i+N M_i),\qquad
 A_i^*=\beta^{-1}(\nabla_i+M_i N),\qquad
 N_l=l+\beta I_{l+2}(\beta)/I_{l+1}(\beta).                            \tag{5}
\]
这里 \(N_l\) 是球谐次数 \(l\) 上的 Dirichlet 到 Neumann 乘子。可直接将 \(k_y(x)\) 向四球内部延拓并沿环境坐标求导，再取伴随。[第 21 轮 (14)–(15)](../../2026-12-03/corner-team/seed21-proof.md)。Bessel 导数递推给 (5) 的 \(N_l\)，正项级数逐项比较给 \(0\le N_l-l\le\beta^2/(2(l+2))\)。[NIST DLMF 10.29.2](https://dlmf.nist.gov/10.29.E2)、[10.25.2](https://dlmf.nist.gov/10.25.E2)。

对整数 \(J\ge0\)，在 \(t_l=l(l+2)\), \(0\le l\le J\) 上插值 \(p_J(t_l)=N_l\)，取次数至多 \(J\) 的实多项式。将 (5) 的 \(N\) 换为 \(p_J(-\Delta)\)，得 \(A_{i,J},A_{i,J}^*\)，两者仍为 Haar 伴随。对 \(l>J\) 和任一插值列 \(0\le j\le J\)，
\[
 \prod_{k\ne j,\,0\le k\le J}|t_j-t_k|
 =j!(J-j)!\prod_{k\ne j}(j+k+2)\ge 2^{-J}(J!)^2 .
\]
Lagrange 分子至多 \((l+1)^{2J}\)，且 \((l+1)^J/J!\le e^{l+1}\)。合并 \(l\le J\) 的精确值，得对所有 \(J,l,\beta\in K\) 有
\[
                          |p_J(t_l)|\le e^{C_K(l+1)}.                  \tag{6}
\]

半迹 \(B_p\) 是四条不同边的四线性坐标多项式。逐坐标单项，把四份 \(A_i\) 换成四份 \(A_{i,J}\) 的乘积并按原系数相加，记为 \(A_{B_p,J}\)。各因子作用于不同边。定义两个真正的两片函数及其差
\[
 U_{p,J}^-=\frac{A_{B_p,J}(e^{V_b}k_z)}{e^{V_b}k_z},\qquad
 W_{p,J}^+=\frac{A_{B_p,J}^*k_y}{k_y},\qquad
 Y_{p,J}=U_{p,J}^--W_{p,J}^+ .                                      \tag{7}
\]
将 (7) 乘回 \(e^{V_b}k_z k_y\)，对四个 \(x\) 作 Haar 分部积分，两个积分完全相等。因此 **每个 \(Y_{p,J}\)** 及相邻两阶之差都满足 (4) 的条件。各 \(A_{i,J}\) 在边的左右 SU(2) 旋转下按坐标矢量变换，(7) 随 \(B_p\) 的收缩给同时空间规变不变的词。

写 \(\Phi=V_b+\log k_z\)。它关于全部环境坐标的总次数至多四，在每条中央边上单独至多一次。\(e^{-\Phi}\Delta_e(e^\Phi Q)\) 展开为
\[
 \Delta_e Q+2\nabla_e\Phi\cdot\nabla_e Q+
              (\Delta_e\Phi+|\nabla_e\Phi|^2)Q .
\]
球面梯度内积使用 \(\partial f\cdot\partial g-(x\cdot\partial f)(x\cdot\partial g)\)，\(\Delta_e\) 保持总次数上界。每次共轭 \(\Delta_e\) 最多增八次，共轭 \(\nabla_i\) 最多增五次。因此 \(J\ge1\) 时，每条边的 (5) 最多增 \(8J+1\) 次，(7) 的两项都是度数至多
\[
                               m_J=32J+4                              \tag{8}
\]
的多项式。取 \(J=0\) 的项可单独按固定次数处理。四边、磁邻面及前后片同名四边构成公共支架，与 \(J\) 无关。

对每条中央边各自次数至多 \(k\) 的多项式 \(Q\)，(6) 和 \(\|\nabla_i Q\|_2\le\sqrt{(k+1)(k+3)}\,\|Q\|_2\) 给四边乘积算子的 \(L^2\) 成本至多 \(C_K^{k+1}\)。输出的逐边球谐次数至多 \(k+1\)，在固定四份三球上以投影核对角把 \(L^2\) 换为一致范数的成本至多为 \(k+2\) 的固定次幂。故 \(A_{B_p,J},A_{B_p,J}^*\) 及 (5) 的精确算子均以 \(C_K^{k+1}\|Q\|_\infty\) 控制输出的一致范数，外场取任意实值不改常数。

逐项作用于 \(e^\Phi=\sum_{k\ge0}\Phi^k/k!\)。若 \(k<J\)，即使在 \(N M_i\) 中先乘一次坐标，次数仍不超过 \(J\)，所以截断与精确算子在这一项完全相同。其余项的一致界从 \(k=J\) 起按阶乘可和。对 \(k_y\) 及伴随作相同计算，精确伴随满足 \(A_{B_p}^*k_y=B_p(y)k_y\)，可从 (5) 的球内平面波公式逐边验证。两个实指数的倒数在紧 \(K\) 上一致有界。于是
\[
 \|U_{p,J}^--G_p^-\|_\infty+\|W_{p,J}^+-B_p(y)\|_\infty
                         \le C_K^{J+1}/J! .                           \tag{9}
\]
此处原来 (2) 的指数级数和四线性电核都保留。两端同时作伴随逼近，才能在有限阶使用 (4)。

## 3　两片多项式的换端与负一次成本

固定一个有限边集 \(S\)，\(Q(X_0^S,X_1^S)\) 是总次数至多 \(m\) 的规不变实多项式，记 \(f_Q=E[Q(X_0,X_1)\mid X_0]\)。先把 \(Q\) 分成在两个整片变量互换下的两项 \(Q_\sigma\)，\(\sigma=\pm1\)。时间反射给同一端点像 \(f_\sigma\)。

对每个奇偶项构造有限支架 \(H_\sigma^-(X_0,X_{-1})\)。具体地将 \(Q_\sigma(y,x)=\sum_\alpha H_\alpha(y)q_\alpha(x)\) 在第一变量按累积至 \(m\) 次的实乘积球谐基展开。对中央 \(S\) 及过去一片写 \(\Psi=V_b^S+\beta x\cdot z\)，取
\[
       H_\sigma^-=e^{-\Psi}\sum_\alpha A_{H_\alpha}
                                      [q_\alpha e^\Psi](x).
\]
给定中央 \(S\) 外全部时空边，此式可换为 \(Q_\sigma(X_1,X_0)\)。将其下移一片后条件到 \(X_0\)，整片 Markov 给 \(P E[H_\sigma^-\mid X_0]=f_\sigma\)。可按同时空间规变作 Haar 平均来取物理代表。球谐项数和其一致范数至多为 \(m+1\) 的固定次幂。对 \(q_\alpha\Psi^k\) 用[第 21 轮 (5)、(8)](../../2026-12-03/corner-team/seed21-proof.md)的共轭估计，输入度数至多 \(m+4k\)，再对 \(k!\) 求和，得到
\[
       \|H_\sigma^-\|_\infty\le C_{K,S}^{m+1}m!\,\|Q_\sigma\|_\infty .
                                                                         \tag{10}
\]
时间反射得 \(H_\sigma^+\)。两个位置的中心支架及其固定磁邻域分离时，依次把 \(H_{\sigma,p}^-\) 换成 \(Q_{\sigma,p}(X_1,X_0)\)，把 \(H_{\sigma,q}^+\) 换成 \(Q_{\sigma,q}(X_{-1},X_0)\)。两次换端的符号相乘为一，余下两词分属中央片的两臂。因此
\[
 \langle P^{-1}f_{\sigma,p},P^{-1}f_{\sigma,q}\rangle
                -\langle f_{\sigma,p},f_{\sigma,q}\rangle=0
 \qquad(\text{支架分离}).                                               \tag{11}
\]
相接触各项用 (10) 与 \(\|f_\sigma\|_\infty\le\|Q_\sigma\|_\infty\) 上控，按 (4) 同样的系数计数求和。对两个奇偶部作平方根半范数的三角不等式，对固定有限类取向也可分别相加。于是单个两片词及其平移端点像满足
\[
 \left\|(P^{-2}-I)^{1/2}\sum_p c_p f_{Q,p}\right\|_2
       \le C_{K,S}^{m+1}m!\,\|Q\|_\infty\|c\|_{\ell^2}.                 \tag{12}
\]
换端用于 (11) 的非接触项，四边条件零用于 (4) 的归一和误差。两步分别承担度数大的回拉成本与阶乘小的逼近误差。

## 4　插值、周期盒内窗与反查

取 \(Y_{p,-1}=0\)，令 \(u_J=E[\sum c_p(Y_{p,J}-Y_{p,J-1})\mid X_0]\)。由 (4)、(9) 及条件期望收缩，
\[
 \|u_J\|_2\le C_K^{J+1}\|c\|_{\ell^2}/J!,\qquad
          \sum_{J\ge0}u_J=(P^{-1}-P)h_c .
\]
把 \(1/(J-1)!=J/J!\) 中的 \(J\) 吸收进 \(C_K^{J+1}\)。对 (7) 两端各自的邻阶差用 (9)、(12)，可能受 \(J=0\) 特殊次数影响的头两项并入固定常数。利用 \(\|P^{-1}u\|^2=\|u\|^2+\|(P^{-2}-I)^{1/2}u\|^2\)，得到
\[
     \|P^{-1}u_J\|_2\le C_K^{J+1}(32J+4)!\,\|c\|_{\ell^2}/J! .
\]
谱 Hölder 给 \(\sum_J\|P^{-\theta}u_J\|\le
\|c\|_{\ell^2}\sum_J C_K^{J+1}((32J+4)!)^\theta/J!\)。
后一级与前一级之比是 \(O(J^{32\theta-1})\)，因此在所述 \(\theta\) 范围可和。用 \(P^{-\theta}\) 的闭性得到 (1) 第一式。其平方的谱被积函数是 \(s^{-2-2\theta}(1-s^2)^2\)，在 \(s<r\) 用 \(s^{2\theta}/(1-s^2)\le r^{2\theta}/(1-r^2)\) 得第二式。

为核对周期盒内窗，记 \(A(h)=D_2(h)-2D_1(h)=\int ((1-s)/s)^2\,d\nu_h\)。在任一立方周期盒局域极限的无限格真空中，静止剪切的任意归一子盒和均有
\[
 \nu_h([0,1])\ge g_K=\min_{\beta\in K}\frac8{6(4+6\beta)(3+12\beta)},
 \qquad
 \int(1-s)^{-1}\,d\mu_h\le M=2\cdot 16\cdot 994555 .
\]
第一式用[原面损失 (4)](../../2026-12-03/edge-residual/EDGE.md)，第二式用[无限格空间镜奇界 (3)](../../2026-12-03/mirror-state/ODD.md)，其中 \(W=2\)，单个归一化半迹差的原平方至多二。取 \(0<\delta\le1/2\)，使 \(2M\delta^2\le g_K/2\)，则 \(\nu_h(s>1-\delta)\le2M\delta^2\)，从而 \(A(h)\ge\delta^2g_K/2\)。

对任意 \(L\to\infty,\ \beta_L\in K\) 序列，抽取 \(\beta_L\) 及局域原场均收敛的子列。由 (3)，静止 \(A(h_L)\) 是固定有限个位移的局域连续配对之和。精确 \(G_p^-\) 对耦合和实场的一致连续性来自 (5)、(9) 的一致逼近。所得极限也是无限格态中归一子盒 \(A\) 的极限，因为重叠体积分率逐个趋一。所以所有充分大盒有共同正下端。在余下各固定盒，严格正的连续转移核的简单首本征向量使真空随正耦合连续，由 (3) 知 \(A\) 也连续。原面损失正下端给 \(\nu_{h_L}((0,1))>0\)，此处还用了物理 \(P\) 单射。遂有 \(\eta_K=\inf_{L,\beta\in K}A(h_L)>0\)。

在全部这些周期盒上 \(\nu_0(h_L)\le D_2(h_L)\le B_K<\infty\)，后式由 (3) 的有限重叠与局部一致有界性给出。选 \(a_K<1/2\) 使 (1) 的尾上界至多 \(\eta_K/4\)，再选 \(1/2<b_K<1\) 使 \(B_K((1-b_K)/b_K)^2\le\eta_K/4\)。则
\[
          \nu_{h_L}([a_K,b_K])
          \ge \tfrac12\eta_K\bigl(a_K/(1-a_K)\bigr)^2>0 .
\]
立方轴置换与谱投影可交换，故三取向的频窗 Gram 在和零二维空间上为标量。这将相同下端传给任意单位无迹静止极化。扩盒阈值与内窗端点在此处由紧性取得，公式 (1) 的常数随 \(K,\theta\) 变化。

**反查。** 取抽象正谱 \(\nu_\epsilon=\delta_{1-\epsilon}+\epsilon^2\delta_\epsilon\)，\(0<\epsilon<1/3\)。有 \(\int_{s<2\epsilon}s^{-2}d\nu_\epsilon=1\)，而其二阶反向总量有界。它排除了单靠 (3) 的成本上界推出 (1) 的论证。对于单侧局部一致逼近的误差，让所有位置共用一个方差一的符号。单处误差为 \(\epsilon\) 时，体积平方根归一和具有范数 \(\epsilon\sqrt V\)。这两项都是对推理步骤的抽象对照。第 21 轮已经证明单个原面在 \(\theta=1/4\) 时 \(\|P^{-\theta}(P^{-1}-P)B_p\|\) 发散。本稿的 \(1/32\) 来自 (8) 的保守次数预算。

## 只读复算

在项目根执行下式，只用 Python 标准库。第一组用精确整数检查 (6) 的插值分母。第二组把一根三球坐标的多项式作指数共轭，用精确 Haar 偶矩检查 (7) 两边同时出现的 \(3M-\nabla\)、\(NM\) 及伴随次序。第三组取 \(\beta=2\)、相反的前后电钉和三个非零的共线磁外场。用 Bessel 正级数的 32 项有理数计算真实 \(p_2\) 的节点近似，对倾斜 Haar 密度截断后作精确残差与余项比较。条件均值的消去对任何实插值数值都是精确的。最后一组检验两步接触、窗权及反查的标量式。多边 DLR、插值极限与空间扩盒仍用正文证明。另可按[上游复算程序](../../2026-12-03/corner-team/seed21-proof.py)重算第 21 轮的球谐乘子与周期几何，用到 Python 和 mpmath。

~~~sh
python3 -B -m doctest math_tools/handoffs/2026-12-04/lag33-contact/README.md
~~~

    >>> from fractions import Fraction as F
    >>> from math import comb, factorial, prod
    >>> for jmax in range(22):
    ...     nodes = [l*(l+2) for l in range(jmax+1)]
    ...     for j, t in enumerate(nodes):
    ...         den = prod(abs(t-u) for k, u in enumerate(nodes) if k != j)
    ...         assert 2**jmax * den >= factorial(jmax)**2
    >>> def add(p, q):
    ...     n = max(len(p), len(q))
    ...     return [a+b for a,b in zip(p+[0]*(n-len(p)), q+[0]*(n-len(q)))]
    >>> def scale(p, a):
    ...     return [a*x for x in p]
    >>> def shift(p):
    ...     return [0]+p
    >>> def der(p):
    ...     return [i*c for i,c in enumerate(p) if i]
    >>> def cder(p, w):
    ...     return add(der(p), scale(p,w))
    >>> def one_minus_sq(p):
    ...     return add(p, scale(shift(shift(p)),-1))
    >>> def grad(p, w):
    ...     return one_minus_sq(cder(p,w))
    >>> def neg_lap(p, w):
    ...     first = cder(p,w)
    ...     return add(scale(shift(first),3), scale(one_minus_sq(cder(first,w)),-1))
    >>> def pj(p, w):
    ...     z = neg_lap(p,w)
    ...     return add(add(neg_lap(z,w),scale(z,-2)),scale(p,3))
    >>> def haar(p):
    ...     return sum(c*F(comb(2*k,k),4**k*(k+1)) for k,c in enumerate(p[::2]))
    >>> for w in [F(-3,2), F(-1), F(1,2), F(1), F(7,3)]:
    ...     one = [1]
    ...     u = add(add(scale(shift(one),3),scale(grad(one,-w),-1)),pj(shift(one),-w))
    ...     v = add(grad(one,w),shift(pj(one,w)))
    ...     assert haar(u) == haar(v)
    >>> def bessel_at_two(l):
    ...     return sum(F(1, factorial(k)*factorial(k+l)) for k in range(32))
    >>> n0, n1, n2 = [l+2*bessel_at_two(l+2)/bessel_at_two(l+1) for l in range(3)]
    >>> c1 = (n1-n0)/3
    >>> c2 = ((n2-n1)/5-c1)/8
    >>> def p2(p,w):
    ...     lp = neg_lap(p,w)
    ...     return add(add(scale(p,n0),scale(lp,c1)),scale(add(neg_lap(lp,w),scale(lp,-3)),c2))
    >>> for magnetic in [F(-2,3), F(1,3), F(1,2)]:
    ...     past, future = magnetic-2, F(2)
    ...     u = add(add(scale(shift(one),3),scale(grad(one,past),-1)),p2(shift(one),past))
    ...     v = add(grad(one,future),shift(p2(one,future)))
    ...     delta = scale(add(u,scale(v,-1)),F(1,2))
    ...     finite = sum(magnetic**k*haar([0]*k+delta)/factorial(k) for k in range(36))
    ...     bound = sum(abs(d) for d in delta) * abs(magnetic)**36/factorial(36)/(1-abs(magnetic)/37)
    ...     assert abs(finite) <= bound < F(1,10**40)
    >>> for s in [F(i,101) for i in range(1,101)]:
    ...     assert s**-2-s**2-2*(s**-1-s) == (1-s*s)*(1-s)**2/s**2
    ...     assert s**-2-s**2-(1-s*s) == (1-s*s)/s**2
    >>> for e in [F(1,n) for n in range(4,100)]:
    ...     assert e < 2*e < 1-e and e**2/e**2 == 1
