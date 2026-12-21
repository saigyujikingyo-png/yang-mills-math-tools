# 附录 STI　真实隧穿时间上的八标签观测与反向得分

**PROVED-DRAFT，固定空间。** 使用 [ST1、ST7–11](Sector_tunnel.md) 和 [FT13](../wilson-feedback-2026-12-21/Feedback_toron.md)。在 [FO](../wilson-feedback-2026-12-21/Feedback_odd.md) 与 [FA](../wilson-feedback-2026-12-21/Feedback_cartan.md) 的同一平坦端片情形，允许 $m$ 越过各字符首态分裂的倒数。主要困难是极小信号的相对精度。直接以理想字符表替换八个首态的片形，所丢掉的 $e^{-c\sqrt\beta}$ 可能超过（V3）。下面保留每个标签内的八阶矩阵，并估计两片观测细化后能多获得的 Fisher 信息。

## STI.1　结论

固定三个空间周期 $N_i\ge4$，$\beta\to\infty$，取 $n=3m$、$m\ge\beta^6$，无上限。此多项式下限只为简化证明。取首态链
$$
 H_j(x,y)=\frac{(PT^j)(x,y)}{\lambda^j\phi(x)\phi(y)},\quad
 \pi(dx)=\phi(x)^2 dx,\quad u_\chi=\phi_\chi/\phi,\quad
 \gamma_\chi=-\log(\lambda_\chi/\lambda),\quad
 \gamma=\min_{\chi\ne1}\gamma_\chi,\quad
 \Gamma=\max_\chi\gamma_\chi .
$$
$H_j$ 同时表示相对 $\pi$ 的密度及其算子。字符按平凡字符在先排列，$u_1=1$，$\gamma_1=0$。两端先分别变规到同一代表 $B$，两速度 $v=(v_L,v_R)$ 不必切于平坦片。令 $d_m(v)$ 为真实后验给定 $x_m,x_{2m}$ 后的端点得分平方范数。以下记
$$
 E_m= C e^{-c m\beta^{-1/3}},\qquad
 A_m=[\,\beta^4(\Gamma+1/m)\,]^{1/2}=o(1).
$$
常数在不同公式中可变，依赖固定格型。特别 $E_m=o(\beta^{-2}m^{-2})$，包括 $m=\exp(O(\sqrt\beta))$。

存在一张分为八个标签的可测空间片图 $x\mapsto s(x)$。它可依赖 $B,\beta,m$，与 $v$ 无关，求端点导数时**固定这张图**。两张片用同一图。除 $\pi$ 质量 $O(A_m+e^{-c\sqrt\beta})$ 外，它与固定小中心轨道管的几何标签相同。以 $d_m^{\rm lab}$ 表示只读 $s(x_m),s(x_{2m})$ 的 Fisher 量，则
$$
 \boxed{\quad
 0\le d_m(v)-d_m^{\rm lab}(v)
 \le C A_m d_m(v)+E_m|v|^2 .
 \quad}\tag{STI1}
$$
以下（STI10）给出 $d_m^{\rm lab}$ 的八阶矩阵公式，绝对误差仅 $E_m|v|^2$。两项并用在（V3）方向上相对误差趋零。标签允许根据小概率片的位置调整，并未声称原有固定管在整段限序自动有同一相对误差。

若 $m\gamma\ge a>0$，另有
$$
 \boxed{\quad
 d_m(v)\ \asymp_a\
 \sum_{\chi\ne1} e^{-2m\gamma_\chi}
 (|du_\chi(B)[v_L]|^2+|du_\chi(B)[v_R]|^2)
 \quad\text{允许两边加性误差 }E_m|v|^2 .
 \quad}\tag{STI2}
$$
当 $m\gamma\to\infty$，两侧比较因子可用 $1+O(e^{-\gamma m})$。在 $a\le m\gamma\le b<\infty$，真实 Wilson 平坦端片中存在 $B_\beta$ 和单位反向速度 $v_L=-v_R$ 使 $d_m(v)\ge c_{a,b}>0$。该方向在（FO1）时间窗的得分趋零。本结论改变了桥的总长度，未违反固定一条桥上随观测内移的条件方差单调性。

## STI.2　长步正核的逐点时间比较

由（ST7–11）及首带微分，在任意两片上有
$$
 H_j(x,y)=\sum_\chi e^{-j\gamma_\chi}u_\chi(x)u_\chi(y)+R_j(x,y),\qquad
 \|R_j\|_\infty+\beta^{-1}\|dR_j\|_\infty
       \le C e^{-cj\beta^{-1/3}}\quad(j\ge J=\lceil\beta^2\rceil).
 \tag{STI3}
$$
确实将两端各传 $C_0\beta^{4/3}$ 步，核行在 $L^2(\pi)$ 有界，方向导数至多 $C\beta$ 乘相应行。中间步在八态正交补有（ST7）下方的物理转移范数界。另有 $|u_\chi|\le2$、$|du_\chi|\le C\beta$，后一式由 $u_\chi=e^{\gamma_\chi} H_1u_\chi$ 及 $|d_x H_1|\le C\beta H_1$。全域逐点 $H_j\ge e^{-C\beta}$ 对所有 $j\ge1$ 成立，由原一步核下界、首态上界和 Markov 性。$j\ge J$ 时 $H_j\le C$。

对固定 $D>1$，存在常数 $c,C_D>0$，当 $j\ge C_0'J$ 时
$$
 H_{j+l}(x,y)\ge cH_j(x,y)\quad(l\ge0),\qquad
 H_k(x,y)\le C_D H_j(x,y)\quad(j\le k\le D j).
 \tag{STI4}
$$
第一式用有限个小格覆盖七个非平凡 $u_\chi$ 的值域，划分数记作 $M$，与温度无关。每格内两点每坐标差至多 $1/4$，故各对应乘积至少 $-1/64$。由（STI3），两点间任意 $r\ge J$ 有 $H_r\ge1/2$。将 $j$ 分成 $M+1$ 段，每段至少 $J$。包括两端在内的各采样点至少一对同格。对每一候选对先留该同格事件并积分掉中间点，其段核 $H_r$ 至多 $C$，可用 $2C H_{r+l}$ 代替。去掉该同格限制后，剩余积分为 $H_{j+l}(x,y)$。对有限对数求和即得第一式。

再证 $k\le2j$ 的第二式。取步幅 $h=\lfloor j/16\rfloor$，自 $k$ 按 $h$ 回退至落在 $(j-h,j]$ 的一个整数，连同再向前的七个点，共八个初值，全在 $[j/2,j]$。由第一式各值至多 $C H_j$，必要时增大 $C_0'$。按（STI3），八态部分沿步幅 $h$ 满足特征多项式 $\prod_\chi(z-e^{-h\gamma_\chi})$ 的八阶递推，系数绝对值和至多 $2^8$。往前递推有界次即达 $k$，误差 $C e^{-cj\beta^{-1/3}}$ 可由 $H_j\ge e^{-C\beta}$ 吸收。固定次倍增给一般 $D$。

**指数和的一个估计。** 若 $p$ 为至多 $k$ 项实指数和，缩放到 $[0,1]$ 后指数绝对值至多固定 $M_0$，则
$$
 \|p\|_{C^1[0,1]}\le C\max_{1\le i\le k}|p(t_i)|
 \tag{STI5}
$$
对固定正间隔分离的 $k$ 个节点一致成立。证明把 $p$ 看成特征根为这些指数的常系数 $k$ 阶方程的解，不足时补零根。初始导数向量归一后，系数、节点及初值都在紧集内，伴随一阶系统的矩阵指数给连续依赖。任何非零极限解不能在 $k$ 个不同点消失，因除以一个实指数后求导使阶数减一，Rolle 定理归纳即可。故求值映射在单位球面上有统一正下界，也允许特征根合并。

## STI.3　短时切片的方差代价

记 $F(x)=H_m(B,x)$。两张片 $(x,y)$ 在桥中相对 $\pi\otimes\pi$ 的密度为
$$
 Z^{-1}F(x)H_m(x,y)F(y),\qquad
 Z=H_{3m}(B,B)\in[1,C].
$$
下界由正半定及常数首态。对单端速度 $w$，写 $V(x)=d_B H_m(B,x)[w]$，$r(x)=V(x)/F(x)$。有 $|r|\le C\beta |w|$。两端未居中得分为 $r_L(x)+r_R(y)$，省略的纯端点因子在居中时消失。置
$$
 \mathcal E_l(w)=\tfrac12\iint F(x)H_l(x,y)F(y)(r(x)-r(y))^2\,d\pi(x)d\pi(y)
 =\langle V^2/F,H_l F\rangle-\langle V,H_l V\rangle .
$$
令 $\mathcal E_0=0$。由 $H_m\succeq0$ 和左右交换对称，
$$
 \mathcal E_m(v_L)+\mathcal E_m(v_R)\le Z d_m(v).
 \tag{STI6}
$$
事实上把速度分为 $w_\pm=(v_L\pm v_R)/2$，两片上的和与差居中后正交。差的平方范数恰为 $2\mathcal E_m(w_-)/Z$。和的平方范数至少 $2\mathcal E_m(w_+)/Z$，因为减去单片边际均值后的同一函数 $g$ 的交叉项为 $\langle Fg,H_m Fg\rangle/Z\ge0$。再用平行四边形恒等式。

取 $q=\lceil\beta^4\rceil$。关键比较为
$$
 \mathcal E_q(w)\le C A_m^2 \mathcal E_m(w)+E_m|w|^2 .
 \tag{STI7}
$$
对所有 $l\ge0$，把右端两内积中的 $F,V$ 在被 $H_l$ 作用的槽中投到八首态，另一个槽保持原状。由（STI3），这两个投影误差在 $L^2(\pi)$ 至多 $E_m$、$E_m|w|$。又 $|V^2/F|\le C\beta^2 |w|^2 F$。所以 $\mathcal E_l$ 和一个实指数和 $p(l)$ 的差至多 $E_m|w|^2$，对 $l=0$ 也成立。该和的指数为 $-\gamma_\chi$。这里误差由 $m$ 而非 $l$ 决定。

取 $L=\min(m,1/\Gamma)$，在 $[L/3,2L/3]$ 等距选八个节点并舍入为整数。由（STI4）第一式，节点处 $\mathcal E_l\le C\mathcal E_m$。在 $[0,L]$ 缩放应用（STI5），得到 $|p'(l)|\le C L^{-1}(\mathcal E_m+E_m|w|^2)$。因 $p(0)=O(E_m)|w|^2$ 且 $q/L\le C A_m^2$，即得（STI7）。这个论证不逐项取字符系数的绝对值。

## STI.4　把方差比较交给一张分区

先给任意端点间 $2q$ 步桥的中点估计。若可测集合 $E$ 满足 $\pi(E^c)=o(1)$，则充分大 $\beta$ 时一致有
$$
 H_q 1_E H_q(x,y)\ge\tfrac12 H_{2q}(x,y).
 \tag{STI8}
$$
这里 $1_E$ 为乘子。令 $D=E^c$，$p_l=(H_l1_D H_{2q-l})(x,y)/H_{2q}(x,y)$。对 $q/2\le l\le3q/2$，由（STI3）及分母下界，$p_l$ 在整数点由至多 64 项指数和近似，误差 $O(e^{C\beta-cq\beta^{-1/3}})=o(1)$。缩放后指数至多 $q\Gamma=o(1)$。由于 $0\le p_l\le1$，取 64 个分离整数点，用（STI5）得缩放后一致有界的导数。若 $p_q>1/2$，则在中点附近长度 $c q$ 的区间上均有 $p_l\ge1/4$。

在该区间每隔 $J$ 步采样一次，点数 $N\asymp\beta^2$。给定任意 $k$ 个采样点，原桥这些点全在 $D$ 的概率至多 $e^{C\beta} C^{k+1}\pi(D)^k$，由各段核上界及分母下界。取 $k=\lceil N/8\rceil$，乘 $2^N$ 仍趋零，和计数期望至少 $N/4$ 矛盾。故（STI8）成立。

以（FT13）的符号，取固定小中心轨道管，再限制 $|u_\chi(x)-\chi(s)|\le1/8$ 对所有字符成立，得不交集合 $\Omega_s$。于是 $\pi(\Omega_s)=1/8+O(e^{-c\sqrt\beta})$，余集质量 $O(e^{-c\sqrt\beta})$，且由（STI3）同一 $\Omega_s$ 上任意两点有 $H_q\ge1/2$。定义
$$
 b_s=\int_{\Omega_s}F\,d\pi>0,\qquad
 E_s=\Omega_s\cap\{F\le b_s/A_m\},\qquad E=\bigcup_s E_s .
$$
由 Markov 不等式及（FT13），$\pi(E^c)\le C(A_m+e^{-c\sqrt\beta})$。以下只需 $\pi(E^c)=o(1)$。每个 $\pi(E_s)$ 有正下界。由（STI4），对 $x\in\Omega_s$ 有
$$
 C F(x)\ge H_q F(x)\ge b_s/2,\qquad
 \widetilde b_s:=\int_{E_s}F\,d\pi\ge c b_s .
$$
分区在 $E_s$ 内就取 $s$。若 $x\notin E$，取使 $H_q(1_{E_s}F)(x)$ 最大的 $s$，平手时按固定次序。对这样的 $x$，由（STI8）乘 $H_{m-q}(\cdot,B)$ 后积分，
$$
 H_q(1_{E_{s(x)}}F)(x)\ge\tfrac18 H_q(1_E F)(x)
      \ge\tfrac1{16}H_{m+q}(x,B)\ge c F(x).
$$
最后一步用（STI4）。这张分区与端点速度无关。

对任一单端 $r$，取 $\ell_s=\widetilde b_s^{-1}\int_{E_s}F r\,d\pi$。由同一 $\Omega_s$ 上的 $H_q$ 下界和平方差恒等式，
$$
 \sum_s\int_{E_s} F^2(r-\ell_s)^2\,d\pi
 \le A_m^{-1}\sum_s b_s\int_{E_s} F(r-\ell_s)^2\,d\pi
 \le C A_m^{-1}\mathcal E_q .
$$
对 $x\notin E$，用上面的 $c F(x)$ 下界，将 $F(x)^2|r(x)-\ell_{s(x)}|^2$ 控制为常数倍的
$$
 \int_{E_{s(x)}} F(x)H_q(x,y)F(y)
    (|r(x)-r(y)|^2+|r(y)-\ell_{s(y)}|^2)\,d\pi(y).
$$
再对 $x$ 积分。第一项由 $\mathcal E_q$ 控制，第二项由 $H_qF\le C F$ 及刚证的 $E$ 内界控制。真实单片边际为 $Z^{-1}F H_{2m}(B,\cdot)\,d\pi\le C F^2d\pi$，故
$$
 E_{\rm br}|r(x)-\ell_{s(x)}|^2
 \le C A_m^{-1}\mathcal E_q
 \le C A_m\mathcal E_m+E_m|w|^2 .
 \tag{STI9}
$$
末式中 $A_m^{-1}\le \sqrt m$，可吸收到 $E_m$。两端相加、居中，用（STI6）并投到标签对所生成的条件子空间，即得（STI1）。这里得分为真实导数，精度控制来自平方误差和条件投影的勾股等式。

## STI.5　有限时八阶矩阵及反向速度

记 $A_s=\{x:s(x)=s\}$，列向量 $u=(u_\chi)_\chi$，$a=u(B)$，$b_L=du(B)[v_L]$，$b_R=du(B)[v_R]$。定义
$$
 \begin{aligned}
 D&=\operatorname{diag}(e^{-m\gamma_\chi}),&
 R_s&=\int_{A_s}u(x)u(x)^\top\,d\pi(x),&
 M_{st}&=D R_s D R_t D,\\
 z_{st}&=a^\top M_{st}a,&
 q_{st}&=b_L^\top M_{st}a+a^\top M_{st}b_R,&
 Z_8&=\sum_{s,t}z_{st}=a^\top D^3a .
 \end{aligned}
$$
$R_s\succeq0$、$\sum_s R_s=I$。它们是八个单片二阶矩阵，所需的积分并未由八个首值单独决定。置 $p_{st}=z_{st}/Z_8$、$l_{st}=q_{st}/z_{st}$，则充分大温度参数下 $p_{st}>0$，且
$$
 \boxed{\quad
 d_m^{\rm lab}(v)=
 \sum_{s,t}p_{st} l_{st}^2-
       \left(\sum_{s,t}p_{st}l_{st}\right)^2
       +O(E_m)|v|^2 .
 \quad}\tag{STI10}
$$
事实上 $z_{st}$ 是把三段 $H_m$ 各取（STI3）的八态部分后，在 $A_s\times A_t$ 上积分的未归一质量，$q_{st}$ 是对两个端点分别求导而得。精确质量及其导数对应误差是 $O(E_m)$ 和 $O(E_m)|v|$。每个精确质量至少 $e^{-C\beta}$，因为三个核都有此前的全域下界且 $\pi(A_s)\ge c$。因此在这些商中至多付 $e^{C'\beta}$，仍被 $E_m$ 吸收。标签只在基点确定一次，求导时不移动边界。由真实正核得分分部，固定标签的得分即条件平均。

当 $v_R=-v_L$ 时，$q_{st}=-q_{ts}$，$z_{st}=z_{ts}$。得到
$$
 d_m^{\rm lab}(v)=
 \frac{2}{Z_8}\sum_{s<t}\frac{q_{st}^2}{z_{st}}+O(E_m)|v|^2 .
 \tag{STI11}
$$
求和次序任选。真实标签观测的对角得分也恰为零。于是由（STI1）及原核逐点对数导数界，
$$
 d_m(v)\le C\beta^2 |v|^2\Pr_{\rm br}\{s(x_m)\ne s(x_{2m})\}
          +E_m|v|^2 .
$$
该不等式约束的是两次观测标签不同的概率，没有把它等同于整条路径至少切换过一次的概率。

## STI.6　隧穿尺度和长时间结论

假设 $m\gamma\ge a>0$。取依赖 $a$ 的固定整数 $D_0$ 使 $D_0 a\ge5$。由（ST10），$H_{D_0m}\ge1/2$，故（STI4）给 $c_a\le H_m\le C$。于是两片对的密度与 $\pi\otimes\pi$ 上下可比，$F$ 也和 1 可比。特别可以直接在每个 $\Omega_s$ 上取该标签，因为 $A_m\to0$。对任一单端，$\int F r\,d\pi=\int V\,d\pi=0$，故
$$
 \inf_c \int(r-c)^2 d\pi\ \asymp_a\
 \inf_c \int(r-c)^2 F\,d\pi
 =\int V^2/F\,d\pi\ \asymp_a\ \|V\|_2^2 .
$$
以对任意常数取最小的方式比较联合方差，再用乘积测度下两变量独立，得 $d_m\asymp_a\|V_L\|_2^2+\|V_R\|_2^2$。由（STI3）及正交性，单端有
$$
 \|V\|_2^2=
 \sum_{\chi\ne1} e^{-2m\gamma_\chi}|du_\chi(B)[w]|^2
 +O(E_m)|w|^2 .
$$
这证明（STI2）。若 $m\gamma\to\infty$，全部密度比较可改用 $1+O(e^{-\gamma m})$。因此长期主项是两个单端的平方和，即使两端速度互为相反也一样。对每个固定 $a>0$，
$$
 d_m\le C_a\beta^2 e^{-2m\gamma}|v|^2\qquad(m\gamma\ge a).
 \tag{STI12}
$$
这也由（ST11）与核下界直接得到。若满足 [（V3）](../wilson-schur-2026-12-21/Schur_finite.md) 和 $d_m>0$，必有 $m\gamma\le\log m+2\log\beta+C$，故 $m\le C'\sqrt\beta/\gamma$。最后一步令 $x=m\gamma\ge1$，由（ST7）用 $x-\log x\le C\sqrt\beta$ 即得。小于一的情形自动满足后界。

**一个真实的再生方向。** 每个 $\beta$ 选取达到 $\gamma$ 的非平凡字符 $\chi$，再选一个使该字符翻号的坐标轴 $i$。取固定单位纯虚四元数 $n_0$，在第 $i$ 轴用常值链路 $\exp(n_0\theta/N_i)$，其余方向为单位，得到一条平坦片路径 $B(\theta)$，$0\le\theta\le\pi$。两端属于相差该中心翻号的轨道。由（ST8）和字符对称，
$u_\chi(B(0))-u_\chi(B(\pi))=2+O(e^{-c\sqrt\beta})$。由中值定理存在内点 $B_\beta$ 使 $|du_\chi(B_\beta)[\dot B]|\ge c>0$，$\|\dot B\|^2=V/N_i^2$，这里 $V$ 是空间顶点数。取
$$
 v_L=-v_R=\dot B/(\sqrt2\,\|\dot B\|).
$$
这是常值 Cartan 速度，入边和出边的协变散度相消，因而水平。对任意 $0<a<b<\infty$，由（STI2）得
$$
 \boxed{\quad
 a\le m\gamma\le b\quad\Longrightarrow\quad
 d_m(v)\ge c_{a,b}>0,\qquad d_m^{\rm lab}(v)\ge c'_{a,b}>0 .
 \quad}\tag{STI13}
$$
所选 $B_\beta,v$ 允许随 $\beta$ 改变，不需要随该窗内的 $m$ 改变。由（STI11），标签可见的这份信息完全来自两端观测标签不同的事件。对同一列端片与速度，若改取（FO1）时间窗，则由（FO3）得 $d_m(v)\to0$。这里未证明这族方向具有 $Q_\tau(G_b)/d_m$ 的一致上界，也未给它分配原物理端片族的权重。

**角速度的另一边界。** 若 $B$ 为中心平坦片，则核行的单端微分恒零，见（FO.5）。在一般同端平坦片上，对每个 $\chi$，首态 $u_\chi$ 在各空间平移及单轴反射下均不变。理由是这些对称作用保持中心号，每一字符的物理首态为单重，且其在全单位片处的取值由（ST8）非零。故 [FA.2](../wilson-feedback-2026-12-21/Feedback_cartan.md) 的三步对称性适用于 $du_\chi$。若两个端点**各自**的非中心轴 Cartan 平均均为零，则（STI3）及 $F\ge e^{-C\beta}$ 给 $d_m\le E_m|v|^2$。所以在这里满足（V3）的速度子空间维数至多 $2|I_B|$，未将（FA1）的同向投影直接沿用到隧穿时间。

[verify_sector_time.py](verify_sector_time.py) 只核对八态矩阵、对称分解、标签条件方差及有限指数递推。它不提供 Wilson 谱值的数值估计。以上证明固定空间，无扩盒一致性，使用了时间链路已积分的真实物理转移，未把它当作桥后验的构型生成元。

