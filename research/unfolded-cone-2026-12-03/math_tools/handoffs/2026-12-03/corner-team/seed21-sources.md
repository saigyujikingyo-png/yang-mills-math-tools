# 第二十一轮　Wilson 单步回拉的两种费用

用[时间规和整片 Markov 性](seed19-sources.md)、[正耦合下的单射性](../mirror-state/INNOVATION.md)及[七边双侧归一](seed20-proof.md)的约定。以下全取四维无限格、任一平移不变 SU(2) Wilson Gibbs 态。每面作用写为 \(-\beta d_Q\)，\(d_Q=1-P_Q\)，\(P_Q\) 为半迹。时间规相邻片记 X、Y，时间一步记 P，在原片只对规范不变子空间取逆。\(F\) 为同起点 xz、yz 两面并集共七条边，\(h=t\) 或 \(h=t-u\) 为这两面的第一半迹或半迹差。

**结论。** 每个固定 \(\beta>0\) 有一个有界、只用片 0 和片 −1 的局域过去词 g，满足
\[
 E[g\mid\text{整张未来，始于片 1}]=h(Y),\qquad
 G(X)=E[g\mid X]=P^{-1}h(X).
\]
这里原场的过去词可用时间边平行搬运到片 0 表示。以下上界对 F 上任一固定规范不变多项式也成立。取 \(1\le p<5/4\)，有
\[
 \boxed{\quad \sup_{\beta\ge1,\,\mu}\ E_\mu |g|^p\le C_{p,h}<\infty .\quad}       \tag{1}
\]
另一方面，对上述两个 h，任意允许的态随 \(\beta\) 变化均有
\[
 \boxed{\quad \liminf_{\beta\to\infty}\ \frac1\beta\log\|P^{-1}h\|_2^2
 \ \ge\ 5(1-\cos(\pi/5))+4(1-\cos(\pi/4))>2.126 .\quad}               \tag{2}
\]
因此放宽到全部过去的精确回拉也没有共同的二范数上界。式 (2) 的单边方向和目标面取自原 Wilson 作用，估计保留了真实的真空密度。没有证明最优指数或临界 p。

**重整化的正向结论。** 对 \(h=t-u,\ t-1\) 或 \(t-Et\)，第 5 节进一步把 (1) 提升为 \(\sup E|\beta g|^p<\infty\)，并给出 \(\langle h,P^{-1}h\rangle\le C\|h\|_2^2\)。特别是两面差的归一相邻时间相关有与 β 无关的严格正下端。

**可直接使用的近似。** 取 \(1<p<5/4\)，在原过去词上截断 \(g_M=g\mathbf1_{|g|\le M}\)。所有未来有界词 B 同时满足
\[
 |E[g_M B]-E[h(Y) B]|\le C_{p,h} M^{1-p}\|B\|_\infty,\qquad
 \|g_M\|_2^2\le C_{p,h}M^{2-p}.                                      \tag{3}
\]
这个结论允许 \(B=v(Y_j)\)、\(j\ge1\) 及任意有界组合。它控制绝对误差。若晚时矩很小，仍需按目标精度增大 M。\(E[g_M\mid X]\) 的配对相同，但条件投影可能使用整片。式 (3) 不给固定中央空间盒的最坏相对预测份额。两面差源也不等于[有跳跃的符号源](../spectral-cut/README.md)。

## 1　将逆卷积改算成边界导数

每条边用 \(S^3\subset\mathbb R^4\) 单位四元数和归一 Haar。令
\[
 Kf(y)=\int e^{\beta x\cdot y} f(x)\,dx,
 \quad U_f|_{S^3}=f,\quad (\Delta-\beta^2)U_f=0\quad (|z|<1),
 \quad \Lambda f=\partial_r U_f|_{r=1}.
\]
记 \(\nabla_i f\) 为球面梯度在第 i 坐标的分量。在光滑函数上，Green 恒等式给 \(\Lambda\) 自伴，且 \(\nabla_i^*=3x_i-\nabla_i\)。定义
\[
 D_i f=\frac{x_i\Lambda f+\nabla_i f}{\beta},\qquad
 T_i f=D_i^*f=\frac{\Lambda(x_i f)+3x_i f-\nabla_i f}{\beta}.       \tag{4}
\]
对单位 y，平面指数的球内延拓恰为同一指数，故 \(D_i e^{\beta x\cdot y}=y_i e^{\beta x\cdot y}\)。逐边取乘积并作线性组合，得
\[
 K_F T_h f=h K_F f,\qquad K_F=\bigotimes_{e\in F}K_e .             \tag{5}
\]
这里 \(T_h\) 按多项式展开把每个坐标换成相应的 T。不同次序和不同球面多项式表示给同一结果，因 K 在有限有符号测度上单射。也可直接看 \(D_i f=\beta^{-1}\partial_i U_f|_{S^3}\)，导数仍满足原方程。无需在一般函数上定义无界的 \(K^{-1}\)。

**球谐核对。** 单边 n 次球谐上 K 的本征值为 \(k_n=2I_{n+1}(\beta)/\beta\)，归一化后为 \(I_{n+1}/I_1\)。可由 SU(2) 角色 \(\chi_n(\cos\theta)=\sin((n+1)\theta)/\sin\theta\) 以及类角密度 \(2\sin^2\theta/\pi\) 直接积分。角色展开系数还要除维数 \(n+1\) 才是卷积乘子。\(\Lambda\) 在同一层为
\[
 \ell_n=\beta I'_{n+1}(\beta)/I_{n+1}(\beta)-1
       =n+\beta I_{n+2}(\beta)/I_{n+1}(\beta).
\]
分离变量得到径向因子 \(I_{n+1}(\beta r)/(r I_{n+1}(\beta))\)。坐标乘法把 n 分成 \(n+1,n-1\) 两层，\(T_i\) 的两支分别再乘 \(k_n/k_{n+1},k_n/k_{n-1}\)，负层略去。由正积分表示 \(s^{-m}I_m(s)\propto\int_{-1}^1 e^{st}(1-t^2)^{m-1/2}dt\) 取对数导数，\(0<I_{m+1}/I_m<1\)。递推给上升支 \(2(n+2)/\beta+I_{n+3}/I_{n+2}\)。对照单位球热核 \(e^{\tau\Delta_{S^3}}\)，它的上升支恰为 \(e^{\tau(2n+3)}\)。二者的逆放大阶数不同，以下没有换成热核。

**接回原场。** 固定从过去至片 0 除 \(x=X_F\) 外的场 R。把 F 上从 0 通向 1 的七项电作用去掉，x 的归一密度为 \(f=p_R=e^{\beta V_R}/Z_R\)。每条边最多参与四个空间面和一个过去电面。给定 R 和整个未来，真实条件密度为
\[
       p_R(x)\exp(\beta\textstyle\sum_{e\in F}x_e\cdot Y_e)/(K_F p_R)(Y_F).
\]
取 \(g=(T_h p_R)(X_F)/p_R(X_F)\)。式 (5) 立即给条件恒等式。固定正 β 时所有外部参数在有限紧集上，\(p_R\) 光滑且有共同正下界，边界导数在光滑函数空间连续，故 g 有界。残余空间规变在每条边作正交变换，K、球内方程和归一相容，h 规范不变时 g 也不变。Markov 性使 \(E[g\mid X,\text{未来}]=G(X)\)。时间反射和单射性说明任何其他平方可积过去解在 X 上的投影也等于 G。原片在规范不变子空间与时间规转移一致。这一步只要求时间规的片链单射，不把有电荷的原片词当作物理逆像。

## 2　有权的边界导数估计

设 \(\alpha=(p-1)/p,\ w=p_R^{-\alpha}\)。固定其余边，一条边的对数密度为常数加 \(\beta H\cdot x\)，\(|H|\le5\)。故
\[
       w(x)/w(z)\le e^{b\beta|x-z|},\qquad b=5\alpha<1.
\]
以下范数相对 Haar。对任一光滑 a 和 \(\beta\ge1\)，有与外场无关的界
\[
 \boxed{\ \|w\Lambda a\|_p\le C_b\big(\beta\|wa\|_p+
                     \beta^{-1}\|w\Delta_{S^3}a\|_p\big).\ }          \tag{6}
\]

**证明。** 记 \(H_r a(x)=U_a(rx)\)。这个 Poisson 核由最大值原理非负，由旋转对称性为对称核。取 \(b^2<r_0<1\) 及 \(b/\sqrt{r_0}<\sigma<1\)。选有限个单位向量 \(\theta_j\)，使 \(\max_j\theta_j\cdot v\ge\sigma|v|\)，这是球面紧性。\(|z-rx|^2=(1-r)^2+r|z-x|^2\)。取 \(c=\sigma-b/\sqrt{r_0}>0\)，在 \(r\ge r_0\) 时
\[
 e^{b\beta|x-z|}\le e^{-c\beta(1-r)}\sum_j e^{\beta\theta_j\cdot(z-rx)},
 \qquad \int H_r(x,z)e^{\beta\theta_j\cdot(z-rx)}dz=1.
\]
第二式仍用平面指数的精确延拓。于是 \(w H_r w^{-1}\) 的核的行和、列和都不超过 \(C_b e^{-c\beta(1-r)}\)，列和用对称的距离上界。对核逐行用 Hölder 再按列积分，得到同一 \(L^p\) 算子界。

取光滑 \(\eta(r)\) 在 \(r\le r_0\) 为零、靠近 1 为一。延拓 \(\eta(r)a(x)\) 与任意 \(U_\phi\) 作 Green 恒等式，边界上延拓自身法向导数为零，得到
\[
 \Lambda a=\int_{r_0}^1 H_r\!\left[
 (\beta^2\eta-\eta''-3\eta'/r)a-\eta r^{-2}\Delta_{S^3}a
 \right]r^3 dr .                                                     \tag{7}
\]
使用上一段行列界以及 \(\int_0^1e^{-c\beta(1-r)}dr\le1/(c\beta)\) 即为 (6)。同一证明在 \(w=1\) 时也给 \(p=\infty\) 的界。

**乘积和高次。** 以每边三个四元数左乘的单位生成元 \(L_j\) 作正交标架，\(\Delta_{S^3}=\sum L_j^2\)。把 (6) 代入 (4)，利用坐标及其一、二阶导数有界，可得
\[
 \|wT_i a\|_p\le C_b\sum_{k=0}^2\beta^{-k}\sum_{|J|=k}\|wL_J a\|_p.
\]
右端只对 a 求导。Fubini 允许其余边一并积分。各边的导数与别边的 T 对易，同边则由旋转协变知 \([L_j,T_i]\) 为坐标 T 的常系数线性组合。于是对总次数 m 的固定多项式，逐个移过导数并归纳，右端只需 \(k\le 2m\) 的同类项，常数依赖 h 与 p。对 \(a=p_R\)，任一非空导数串作用在 \(V_R\) 至多给 5，因为第一条被求导的边至多落入五项，每次四元数左乘仍保持单位模。由乘积法则
\[
 |L_J p_R|\le p_R\,\beta^{|J|}\sum_{\pi\in\operatorname{Part}(J)} 5^{|\pi|},
 \qquad \|w p_R\|_p=1.
\]
分拆按导数位置计。故得真正的条件上端
\[
 \sup_R\int |T_h p_R|^p p_R^{1-p}\,dx\le C_{p,h}.                  \tag{8}
\]
(8) 取的是删键密度，下面另付恢复原律的费用。

## 3　把删键费用控制到所有平移不变态

对任意固定有限面集 B 和 \(0\le a<1\)，有
\[
 \sup_{\beta\ge1,\,\mu} E_\mu e^{a\beta\sum_{Q\in B}d_Q}<\infty,
 \qquad \log E_\mu e^{\beta\sum_{Q\in B}d_Q}=O_B(\log(2+\beta)).   \tag{9}
\]
特别地，有限个面同时趋近平坦，概率对态一致趋一。

**自由盒的两端。** 设 Q 是四维整数顶点立方盒，r 是其边图圈秩，\(Z_Q(s)\) 对全部内部面取 \(e^{-s\sum d}\) 积分。存在绝对常数 C 使
\[
 e^{-C|Q|}(1+s)^{-3r/2}\le Z_Q(s)\le e^{C|Q|}(1+s)^{-3r/2} .        \tag{10}
\]
平移左下角到 0，每个非零顶点沿最高编号的非零坐标退一步作树。给定树边后，把它们规变为一，余边仍是乘积 Haar。下界限制每条余边距一至多 \((1+s)^{-1/2}\)，球冠质量至少 \(c(1+s)^{-3/2}\)，每面付有界作用。上界针对一根余边 \((x,x+e_j)\)，有某个 \(k>j\) 使 \(x_k>0\)。取最大这样的 k，把余边沿 k 向下平移一步作方环。两条 k 边都是树边，留下本边与较低一条 j 边的配对。不同余边对应不同面。只保留这些面，按起点坐标和递减积分，每条余边给 \(e^{-s}Z(s)\le C(1+s)^{-3/2}\)，末界由球坐标密度直接积分。这证明 (10)。

**反射倍增。** 将 B 严格放在边长 L 的整数盒内部。沿盒的一张外墙反射，轴墙反射正性给 \((Ef)^2\le E[f\Theta f]\)，其中 \(f=e^{a\beta\sum_B d}\)。把所得词反复沿新外墙作同样操作，在四个方向各扩至 \(m=2^j\) 倍。则 \((Ef)^{m^4}\) 不超过大盒内所有面权 \(e^{a\beta\sum d}\) 的期望。原来 B 的副本互不重叠。大盒内部边用 DLR，穿界面的总费用至多 \(C\beta(mL)^3\)，故上端至多
\[
    e^{C\beta(mL)^3} Z_Q((1-a)\beta)/Z_Q(\beta).
\]
先固定 β 令 m 趋无穷，代入 (10) 即得 (9)。这里用的是[指定态的轴墙定理](seed19-sources.md)，无需把任意指定态预设为周期盒极限。

对七根电键 \(D_F=\sum_{e\in F}(1-X_e\cdot Y_e)\)，还能得到 \(\sup E e^{\beta D_F}<\infty\)。每根 e 都属于一个空间方环，其中另外三边全在 F 外。把这个方环向前拉一个时间单位成小立方体。由双不变弦距离的三角不等式，指定电面的缺陷至多其余五面缺陷和的五倍。也可将一侧三边路径依次换成另一侧，再用 Cauchy。把七份相加，令 B 包含这七面及所有辅助面，得到 \(D_F\le(35/36)\sum_B d\)。遂可用 (9) 的第一项。在 \(e^{\beta D_F}d\mu\) 下，给定其余全部变量，\(X_F\) 的密度正好为 \(p_R\)。结合 (8) 及 \(e^{\beta D_F}\ge1\)，得到 (1)。这个论证对满足同一绕行条件的其他 F 也成立。删去任意电面集时要重新检查绕行条件。

## 4　南极试词给所有精确解的下界

以下仍然固定物理 h，取 xz 面中位于 \(+x\) 端的私有 z 边 e。设 \(n=n(Y_{F\setminus e})\) 为同一面另三边按端点连接的单位四元数，使
\[
 h(Y)=Y_e\cdot n+c(Y_{F\setminus e}),\qquad c=0\quad\text{或}\quad -u(Y).
\]
记 \(s=X_e\cdot n\)，\(d_e=1-X_e\cdot Y_e\)，\(d\widetilde\mu=e^{\beta d_e}d\mu\)，不归一。片 0 的另外三个含 e 的空间面各有一条三边路径 \(n_j\)，方向与 n 一致。这九根路径边都在 F 以外。取
\[
 A=\{\max_{1\le j\le3}|n_j-n|\le\epsilon\},\qquad 0<\epsilon<1/12 .
\]
A 只用片 0 的 F 外链接与 Y 上除 e 外的链接。由 (9)，\(\mu(A,s\ge1/4)\to1\)。具体地，每个外面使 \(X_e\) 接近 \(n_j\)，目标面与三根时间键使 \(X_e\) 接近 n。

**带外部事件的精确恒等式。** 对任意光滑轴对称试词 \(\chi(s)\)，有
\[
 \int_A (G(X)-c)\chi(s)\,d\widetilde\mu
  =\frac1\beta\int_A [s(\Lambda\chi)(s)+(1-s^2)\chi'(s)]\,d\widetilde\mu .   \tag{11}
\]
先把左边 G 换回 g，因为乘在其上的所有因子只读 X 和未来，整片 Markov 性适用。给定 R 和未来，删去 e 的电键后 x 的积分权正比于
\(p_R(x)\prod_{j\in F\setminus e}\exp(\beta x_j\cdot Y_j)\)。g 抵消分母。把 \(T_h\) 的转置移到 \(\chi(x_e\cdot n)\) 和其余六个指数的乘积上。其余边每个 D 精确给相应的 \(Y_j\)，而 e 上的 \(D_n\) 按 (4) 给右侧，常数项 c 消去。A 与 n 均不读被积分的 x。整个推导没有把 A 当作只在未来的事件，直接对原条件等式乘 A 一般不合法。

**修正 Helmholtz 方程的跨球衰减下端。** 固定 \(0<\delta<1/2\)，取非零光滑 \(0\le\chi\le1\)，支撑在 \(s\le-1+\delta\)。则在 \(s\ge1/4\) 有一致估计
\[
          -\Lambda\chi(s)\ge \exp[-(2+o(1))\beta].                    \tag{12}
\]
令 \(U=U_\chi\)。由球平均的径向常微分方程，围绕任一内点 z 的半径 r 球面均值为 \(Z(\beta r)U(z)\)，其中 \(Z(v)=\int_{S^3}e^{v x_1}dx\)。于是 \(U(0)=\int\chi/Z(\beta)\ge e^{-\beta}\int\chi\)。取 \(a=\beta^{-1/2}\) 且 β 足够大。在 \(|z|=a\) 上，由 \(B(0,a)\subset B(z,2a)\)、体积比 16 和 \(1\le Z(v)\le e^v\) 得
\[
 U(z)\ge m=16^{-1}e^{-2\beta a}U(0).
\]
于 \(a\le r\le1\) 取
\[
 k=\sqrt{\beta^2+3/(4a^2)},\qquad
 V(r)=m(a/r)^{3/2}\,\frac{\sinh(k(1-r))}{\sinh(k(1-a))}.
\]
直接微分得 \((\Delta-\beta^2)V=(k^2-\beta^2-3/(4r^2))V\ge0\)。内外边界 \(U\ge V\)，由最大值原理全环上同样成立。在 \(\chi=0\) 的外边界沿半径取差商，\(-\Lambda\chi\ge -V'(1)=m a^{3/2}k/\sinh(k(1-a))\)。这就给 (12)。全边界还有 \(\|\Lambda\chi\|_\infty\le C_\chi\beta\)，由 (7) 的无权估计成立。

**能量计数。** 令 \(d(\theta)=1-\cos\theta\)，\(0\le\theta\le\pi\)。若 k 个球面步长的角度之和至少为 \(\theta\)，则 k 个缺陷之和至少 \(k d(\theta/k)\)。先缩短到总角 \(\theta\)，任意两项角和不超过 π，故把两角换成均值不会增加缺陷和。反复平均最大和最小项即得。四元数的球面角距离双不变，故该估计适用于三边路径的逐边替换及方环的逐面替换。

在 A 上，三个外空间面的各自缺陷 \(d_j=1-X_e\cdot n_j\ge1-s-\epsilon\)。因此只用这三面与被删电面在 (9) 的第二项中计费，得到
\[
 \widetilde\mu(A,s<1/4)\le \exp\{-[3(3/4-\epsilon)-o(1)]\beta\}.
\]
指数严格大于 2。结合 (12)，式 (11) 右边在 \(s\ge1/4\) 的贡献同为负号且绝对值至少 \(e^{-(2+o(1))\beta}\)，其余部分不能抵消。故 (11) 左侧的绝对值也有这一下端。

在 \(A\cap\{s\le-1+\delta\}\) 上取三组互不重复、均不含被删电面的面。

1. 三个外空间面各付 \(2-\delta-\epsilon\)。
2. 任选其中一个向过去跨一步形成小立方体。其余五面是过去的一张空间面和四张朝过去的电面。逐边把片 0 方环换为前片方环，角距离给这五面合计至少 \(5d(\arccos(-1+\delta+\epsilon)/5)\)。
3. 片 0 的 xz 目标空间面和其余三边朝未来的电面。把目标面上的三边路径换成 Y 的路径，四项合计至少 \(4d(\arccos(-1+\delta)/4)\)。

记三个下端之和为 \(D_{\delta,\epsilon}\)。将上述 12 面加上被删电面，代入 (9) 第二项，得
\[
 \widetilde\mu(A,s\le-1+\delta)\le e^{-(D_{\delta,\epsilon}-o(1))\beta} .  \tag{13}
\]
现在严格在原概率 \(\mu\) 下用 Cauchy，对 (11) 左侧得到
\[
 e^{-(4+o(1))\beta}\le \|G-c\|_{L^2(\mu)}^2
 \int_A e^{\beta d_e}\chi(s)^2\,d\widetilde\mu
 \le (\|G\|_2+1)^2 e^{(2-D_{\delta,\epsilon}+o(1))\beta} .          \tag{14}
\]
先取 β 极限，再令 \(\delta,\epsilon\downarrow0\)，即得 (2)。这里只扣了一次额外的 \(2\beta\)，因为 (13) 已经按带一个删键因子的测度计费。

更一般地，令 \(D_*=6+5d(\pi/5)+4d(\pi/4)\)。对 \(p>1\) 用 Hölder 重做 (14) 得
\[
 \liminf_{\beta\to\infty}\beta^{-1}\log(1+\|G\|_p)^p
       \ge (p-1)D_*-2p-2 .                                         \tag{15}
\]
因此 \(p>1+4/(D_*-2)\) 已经不能有共同上端。这里的 p 衡量原概率下逆像函数的可积性，和[同轮负时间临界值](seed21-proof.md)中衡量谱负幂的参数是两个问题。

## 5　两面差的归一负一阶矩

对 \(h=t-u,\ t-1\) 或 \(t-Et\)，仍取 \(1\le p<5/4\)，有
\[
 \boxed{\quad \|g\|_p\le C_p/\beta,\qquad
 c/\beta\le\|h\|_2\le C/\beta,\qquad
 \frac{\int \lambda^{-1}d\nu_h(\lambda)}{\|h\|_2^2}\le C' .\quad}       \tag{16}
\]
这里和下文的常数在 \(\beta\ge1\) 和全部上述态中共用。对前两个源，\(\beta g\) 直接回拉 \(\beta h\)。对第三个，常数项按所给态的期望取值。式 (3) 可在同一费用下应用于这些乘 β 的源。式 (2) 的下端对这些源及其乘 β 的版本仍成立，在 (11) 中只需对应地调整有界的 c，再考虑多项式尺度因子。

**边界导数的常数层。** 令 \(a_0(r)=Z(\beta r)/Z(\beta)\)，\(\ell_0=a_0'(1)\)。有 \(0<a_0\le1,\ |a_0'|\le\beta,\ 0\le\beta-\ell_0\le C\)。末界是单球面律 \(e^{-\beta(1-x_1)}\) 下 \(\beta(1-x_1)\) 的均值有界，由 \(v e^{-v}\le C e^{-v/2}\) 及 (10) 证明中同一球冠和一维积分的上下界得到。将 (7) 的延拓改成 \(\eta(r)a_0(r)a(x)\)。径向方程抵消 \(\beta^2\) 项，边界端变为 \(\Lambda a-\ell_0 a\)。含 \(\eta',\eta''\) 的项在距 1 固定距离处，行列和给指数小量。因此
\[
 \|w(\Lambda-\ell_0)a\|_p
 \le C_b\beta^{-1}(\|wa\|_p+\|w\Delta_{S^3}a\|_p).
\]
把 (4) 分成三个算子
\[
 T_i=M_{x_i}-\beta^{-1}\nabla_i+R_i,\qquad
 \|wR_i a\|_p\le C_b\left(\beta^{-1}\|wa\|_p+
         \beta^{-2}\sum_{|J|\le2}\|wL_J a\|_p\right).                \tag{17}
\]

**条件密度的半阶导数费用。** 对任一单边单位生成元 L，Haar 下分部积分给
\[
 E_{p_R}|LV_R|^{2k}=-\frac{2k-1}{\beta}
      E_{p_R}[(LV_R)^{2k-2}L^2V_R]
 \le \frac{5(2k-1)}\beta E_{p_R}|LV_R|^{2k-2} .
\]
所以每个一阶导数的任意固定有限阶矩范数至多 \(C/\sqrt\beta\)，对 R 一致。高阶导数仍直接用 5。对 \(L_Jp_R\) 的乘积法则，含 l 块、其中 s 个单点块的一项用 Hölder 后至多付 \(C\beta^{l-s/2}\le C\beta^{|J|/2}\)，即
\[
                \|wL_Jp_R\|_p\le C_{p,J}\beta^{|J|/2}.               \tag{18}
\]

每个方环的每个单项式在不同边各至多一次。将 (17) 代入，含一个 \(R_i\) 或至少两个一阶梯度因子的所有项，由 (18) 在加权范数下总共至多 \(C_p/\beta\)。这是因为不同边的算子对易，可以逐边使用 (17)，每个梯度因子付 \(\beta^{-1/2}\)，每个余项付 \(\beta^{-1}\)。剩下的项除回 \(p_R\) 后恰为
\[
             h(X)-\sum_{e\in F}\nabla_e h(X)\cdot\nabla_e V_R(X_F) .  \tag{19}
\]
条件余项用第 3 节同一删键上端转回原概率。对 (19) 直接使用原概率。由 (9)，每个固定面的 \(d_Q\) 在任一固定有限阶矩范数下都是 \(O(1/\beta)\)。单个方环半迹沿边的梯度模为 \(\sqrt{1-P_Q^2}\le\sqrt{2d_Q}\)，前片电项也相同。因此 h 的任意固定有限阶矩范数为 \(O(1/\beta)\)，两个梯度各为 \(O(1/\sqrt\beta)\)。这就证明 (16) 的第一项及第二项的上端。

**归一化。** 只给第一面私有边留出积分，给定余下原场，[上一轮单坐标密度界](seed20-proof.md)给 t 的条件 Lebesgue 密度至多 \(2D(6\beta)/\pi\le C\beta\)。这里用 \(e^{-s}Z(s)\ge c(1+s)^{-3/2}\) 与该稿第 5 节的 D。故以 u、1 或 \(Et\) 为中心，取半径 \(1/(4C\beta)\) 的区间，外部质量至少一半。这给二范数下端。最后固定 \(1<p<5/4\)，取共轭指数 \(p'=p/(p-1)\)。则
\[
 \int\lambda^{-1}d\nu_h=\langle h,G\rangle=E[h(X)g]
         \le\|h\|_{p'}\|g\|_p\le C_p\beta^{-2} .
\]
除以二范数平方即得 (16)。对归一谱用 Cauchy 和 Jensen，得到
\[
 \nu_h([0,a])\le C'a\|h\|_2^2,\qquad
 \langle h,P^n h\rangle/\|h\|_2^2\ge (C')^{-n}\quad(n\ge1).
\]
这里控制的是接近转移零值的高能谱重。对归一负二阶矩，(2) 表明同一路线的共同上端不可能成立。没有把这些估计外推到连续应力张量或低能隙。

## 6　来源、反向核查和复算

* [Oeckl 与 Pfeiffer，式 (5.2)、(5.3)](https://arxiv.org/pdf/hep-th/0008095v2#page=25)列出 SU(2) Wilson 基本表示的角色系数和热核作用的区别。最小核对是常数层给 \(2I_1/\beta\)，一次层给 \(2I_2/\beta\)，不能把角色维数再带进乘子的比值。[Grebenkov、Levitin 与 Polterovich，球的显式公式](https://arxiv.org/pdf/2604.11526v1#page=14)对应这里 \(d=4,\Lambda_{\rm paper}=-\beta^2\) 的内域。式 (4) 的转置、(6) 的有权界及 (12) 的单侧屏障在本文独立推出。
* [Faria da Veiga 与 O’Carroll，定理 1、式 (6) 及第 IV 节](https://arxiv.org/pdf/1903.09829v2#page=3)给自由边界规范群配分函数的两侧稳定界。[Biskup，定理 5.8](https://arxiv.org/pdf/math-ph/0610025#page=44)在具有相应反射正性的环面上给棋盘估计。前者没有替我们估计一次回拉，后者的有限环面不能直接指定任意无限格态。第 3 节给出这一情形所需的消元、倍增与 DLR 过渡，并把 \(a<1\) 和 \(a=1\) 的代价分开。
* GitHub 核读了 [OpenAI 的分部积分接口](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/lean/OAI/Analysis/PDE/Green/GreenReal.lean#L22-L51)、[径向 Bessel 归一化](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/lean/OAI/Analysis/Fourier/Radial/Bessel.lean#L12-L50)和 [Anthropic 的积分 Cauchy 不等式](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/proof/QL/Analysis/Measure/Inequalities.lean#L39-L54)。第一处是向量空间上紧支撑测试，球面上需增加 \(3x_i\) 项。第二处是振荡方程，本文用修正方程重新核对 \(3/(4r^2)\) 的符号。第三处的两个二阶积分必须在同一测度下，(14) 逐项保留 Radon–Nikodym 因子。这些是核查方法，本文没有运行或宣称已有对应的 Lean 定理。
* 2026 年 12 月 3 日读回近两日 GitHub、INSPIRE、arXiv `math-ph` 和 `hep-lat` 的项目缓存，`python3 -B math_tools/tool.py feeds | sha256sum` 得 `2ae20b349b1bd4c8c0f7f8e4a836d9c0d113ab916c050684265a2a155b05ebbd`，与[前一轮](seed20-sources.md)同批。DeepMind [AlphaProof Nexus 固定版本](https://github.com/google-deepmind/alphaproof-nexus-results/tree/0647711a71183c1ea492ad60860776617ce1ea88)的定向检索未取得可替代本节估计的条目。上述筛选不作首创优先权判断。

从项目根运行下面的[独立复算](seed21-sources.py)，只用 Python 标准库，不写文件。

    python3 -B math_tools/handoffs/2026-12-03/corner-team/seed21-sources.py

程序对球谐升降、径向屏障、树和三组面的计数作精确核对，并以有理区间检验 (2) 的常数与 (15) 的界线。反向对照删掉 \(3x_i\) 后常数层即失败。复算只覆盖代数、几何和常数，连续方程与无限体积极限依赖上述证明。
