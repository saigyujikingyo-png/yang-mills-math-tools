# 附录 ST　整片 Wilson 转移的隧穿下界、规范谱与全局混合

**PROVED-DRAFT，固定格型。** 沿用 [WT.2–4](../wilson-ward-2026-12-21/Ward_toron.md) 和 [FT](../wilson-feedback-2026-12-21/Feedback_toron.md)。三个空间周期 $N_i\ge4$ 各自固定，$V=N_1N_2N_3$，$D=9V$，$\epsilon=\beta^{-1/3}$，$\beta\to\infty$。常数允许依赖格型。$T$ 为未作顶点规范平均的整片算子，$P$ 为规范平均，$PT$ 为物理转移。两者在积概率 Haar 空间都为正半定自伴算子，共有归一首对 $(\lambda,\phi)$，$\phi>0$。全文时间按格点步数计。

## ST.1　结论与依赖

令 $\chi$ 取截缝中心群 $(\mathbb Z/2)^3$ 的八个字符，$1$ 为平凡字符，$\lambda_\chi,\phi_\chi$ 为（FT1–2）、（FT13）的物理字符首对，$\lambda_1=\lambda,\phi_1=\phi$。对所有 $\chi\ne1$，
$$
 e^{-C\sqrt\beta}\le\lambda-\lambda_\chi\le e^{-c\sqrt\beta}.
 \tag{ST1}
$$
下界对未投影 $T$ 的**整个首态正交补**成立，只需（WT3–8）。上界用（FT2），也可对按中心号截断的 $\phi$ 直接用（WT7）。下文再证明未投影算子的非规范不变部分恰有 $\Theta(\beta^{-1})$ 的隙，故两种转移在首值附近共有八个首态。长时间混合的均匀估计使用（FT1）、（FT13）。本附录不求（ST1）中的最优指数，不把整片转移与桥后验的构型生成元等同。

## ST.2　跨任意两个中心管的核下界

依（WT7）固定充分小的 $\rho>0$，再固定充分大的 $M_0$。置
$$
 G=\{d(x,\mathscr Z)\le\rho,\ \beta A(x)\le M_0\},\qquad p=\lceil\sqrt\beta\rceil .
$$
有常数 $C$ 使得
$$
 \boxed{\quad T^p(x,y)\ \ge\ \beta^{D/2}e^{-C\sqrt\beta}
               \qquad(x,y\in G).\quad}
 \tag{ST2}
$$
这里用未投影核，两个端片不必属于同一中心号。

按（WT8）的低作用路径，每一端都能在树规中以有界长度、沿途 $A\le C/\beta$ 到达自己的中心轨道。具体地，先将余边移到三个基圈的规定字，移动量 $O(\beta^{-1/2})$。再将近各自中心号的基圈对数一同缩到零。其虚部叉积长度不增，故各交换子保持 $O(\beta^{-1/2})$，固定字的磁面仍有该阶的环距。端点若需变规，显式走一条顶点群测地线即可，作用不变。紧规范群在固定片空间的作用导数有界，这一段长度亦一致有界。

将两个中心轨道各取为截缝代表。固定同一个单位纯虚四元数 $I$，使方向 $i$ 的所有跨缝边为 $\exp(I\theta_i)$，其余边为单位。三角度从一个中心号的 $0,\pi$ 三元组线性插值到另一个。相对边上的缝因子一致且所有方向的因子相互交换，整条路径 $A=0$。连接以上各段后总长度至多 $C$。按弧长均分为 $p$ 步，仅在各中间节点的半径 $c/\sqrt\beta$ 球积分。各磁面映射一致 Lipschitz，积分点的 $A$ 仍至多 $C/\beta$，相邻距离至多 $C/\sqrt\beta$。由（WT3）每步核至少 $c_0\beta^{D/2}$，中间每球体积至少 $c_1\beta^{-D/2}$。有 $p$ 个核和 $p-1$ 个球，得（ST2）。该证明保留了原电核和两端磁半权。

## ST.3　首态变换消除符号抵消

取（WT7）的固定阈值 $a<r_0$，使其适用于上述 $\rho$。对任一实归一特征向量 $Tf=l f$，$f\perp\phi$，若 $l<a$，则与 $\lambda$ 已相差固定量。若 $l\ge a$，则由（WT7）和
$\|1_{\{\beta A>M_0\}}T\|\le e^{-M_0/2}$，有 $\|1_G f\|^2,\|1_G\phi\|^2\ge3/4$。以下记 $u=f/\phi$。首态变换和（ST2）给出
$$
\begin{aligned}
 \lambda^p-l^p
 &=\tfrac12\iint T^p(x,y)\phi(x)\phi(y)|u(x)-u(y)|^2\,dx\,dy \\
 &\ge \frac{\beta^{D/2}e^{-C\sqrt\beta}}{\|\phi\|_\infty^2}
 \big(\|1_G f\|^2\|1_G\phi\|^2-
                         |\langle1_G f,\phi\rangle|^2\big)
 \ \ge\ c e^{-C\sqrt\beta}.
 \tag{ST3}
\end{aligned}
$$
第一步下界只留 $G^2$，再以 $\phi(x)^2\phi(y)^2/\|\phi\|_\infty^2$ 代替 $\phi(x)\phi(y)$。括号内的交叉项至多 $1/16$，因全域正交，故括号至少 $1/2$。另有 $\|\phi\|_\infty\le C\beta^{D/4}$，见（WT9）。由 $0\le l\le\lambda\le1$，左边至多 $p(\lambda-l)$。这就证明了（ST1）的下界及其全谱版本。没有对不同字符之间的两两差距给出正下界，它们可以简并。

## ST.4　去除顶点平均实际增加的模

**单顶点卷积。** $SU(2)$ 取单位三球度量和概率 Haar。若 $z$ 的密度正比于 $\exp(\beta b\cdot z)$，$b\in\mathbb R^4, |b|\le6$，置 $Q_b F(h)=E F(hz)$。则
$$
 \|Q_b\|_{L^2_0\to L^2_0}\le 1-\frac{c}{1+\beta}.
 \tag{ST4}
$$
这里 $L^2_0$ 表示均值为零。令 $R=(1+\beta|b|)^{-1/2}$。以峰值点为球心（$b=0$ 时任取），半径 $R$ 上的密度支配固定正份额的均匀球概率。确实，除去峰值后未归一密度为 $\exp[-\beta|b|(1-\cos\theta)]$，球内有固定正下界，整球面积分至多 $CR^3$。球心平移不改变卷积在 $L^2_0$ 上的范数。

设 $Q_R$ 为单位元处半径 $R$ 的均匀球卷积。$Q_R^*Q_R$ 的概率密度支配固定份额的半径 $r=R/2$ 均匀球概率，因为相应两球交集至少含一个半径 $R/2$ 的球。为估计其差分，取 $k=\lceil\pi/r\rceil$，将 Haar 随机元 $z$ 写成最短弧上的 $k$ 次根 $w$ 的 $k$ 次幂。割点是零测集。$w$ 支撑在半径 $r$ 的球内，其相对 Haar 密度为 $k\sin^2(k\theta)/\sin^2\theta$（$0<\theta<\pi/k$），至多 $k^3$，故支配它只需常数倍的均匀小球概率。记 $R_z F(h)=F(hz)$。对均值零的 $F$，
$$
 2\|F\|^2=E_z\|R_zF-F\|^2
 \le k^2 E_w\|R_wF-F\|^2
 \le C k^2 E_{w\in B_r}\|R_wF-F\|^2 .
$$
由差分恒等式得 $\|F\|^2-\|Q_R F\|^2\ge cR^2\|F\|^2$。原密度余下部分的卷积仍收缩，由三角不等式得到（ST4）。这里控制了算子范数，包括球平均可能出现的负谱。

**应用于原电带。** 对任一顶点 $v$ 令 $P_v$ 为该点的规范平均，写 $h\cdot x$ 表示只在 $v$ 变规。若 $P_v f=0$，则 $F_x(h)=f(h\cdot x)$ 对几乎所有 $x$ 均值为零。将二次型的两端分别平均，
$$
 \langle f,Tf\rangle
 =\iint (P_vT)(x,y)
 \left\langle F_x,Q_{b(x,y)}F_y\right\rangle_{L^2(SU(2))}\,dx\,dy .
 \tag{ST5}
$$
确实，$T(h\cdot x,g\cdot y)=T(x,(h^{-1}g)\cdot y)$。磁半权均不变，六条关联边的电指数各贡献关于 $z=h^{-1}g$ 的一个实线性函数乘 $\beta$，每个系数范数为一，因四元数左右乘和求逆都在 $\mathbb R^4$ 中正交。没有自环。因此归一化后恰得（ST4），归一化常数是 $(P_vT)(x,y)$。令 $F(x)=\|F_x\|_2$，则 $\|F\|=\|f\|$。由（ST4）与正核，
$\langle f,Tf\rangle\le(1-c/(1+\beta))\langle F,P_vT F\rangle\le(1-c/(1+\beta))\lambda\|f\|^2$。
各 $P_v$ 相互交换且与 $T$ 交换，$\ker P$ 为联合分解中至少一项 $P_v=0$ 的正交直和。因 $\lambda\to r_0>0$，可得下界
$$
 \boxed{\quad c/\beta\le\lambda-\|T|_{\ker P}\|\le C/\beta.\quad}
 \tag{ST6}
$$
反向取一条边 $e$，令 $f_i(x)=\phi(x)(x_e)_i$，$i=1,\ldots,4$ 为四元数的实坐标。它们属于 $\ker P$ 且平方范数和为一。由首态变换，
$$
 \sum_i\langle f_i,(\lambda-T)f_i\rangle
 =\tfrac12\iint T(x,y)\phi(x)\phi(y)|x_e-y_e|^2\,dx\,dy
 \le C/\beta .
$$
末步用 $T\le k_\beta$ 的逐点界、$2\phi(x)\phi(y)\le\phi(x)^2+\phi(y)^2$ 和（WT3）的二阶矩。至少一个非零试探给出所需上界。

令 $\gamma_\chi=-\log(\lambda_\chi/\lambda)$，$\gamma=\min_{\chi\ne1}\gamma_\chi$。由（ST1）、（ST6）和（FT1），充分大 $\beta$ 时
$$
 \boxed{\quad \|\lambda^{-1}T|_{\phi^\perp}\|
 =\|\lambda^{-1}PT|_{\phi^\perp}\|=e^{-\gamma},\qquad
 e^{-C\sqrt\beta}\le\gamma\le e^{-c\sqrt\beta}.\quad}
 \tag{ST7}
$$
两者扣除共同八态后的归一化范数上界分别为 $1-c/\beta$ 和 $1-c\epsilon$。前者的收敛比后者慢，最慢的字符分裂却相同。

## ST.5　任意端片上的首态比值

取（FT13）的实符号，单位轨道对应字符值一。对任意 $B\in M$ 以及任一字符，
$$
 \boxed{\quad |\phi_\chi(B)/\phi(B)|\le1+C e^{-c\sqrt\beta},
 \qquad \phi_\chi(B_0)/\phi(B_0)=1+O(e^{-c\sqrt\beta}).\quad}
 \tag{ST8}
$$
$B_0$ 为全单位片。第二式由（FT13）先作用一步 $T$，核行范数至多 $C\beta^{D/4}$，从 $B_0$ 跳出固定中心邻域的核尾指数小。再用（FT15）的 $\phi(B_0)$ 下界及（ST1）即可。其他中心轨道的值由字符对称性给出。

为证第一式及其后续，令 $\mathcal T=T$ 或 $PT$，$K_j=\mathcal T^j$ 的核，$W_j(B,x)=K_j(B,x)/(\lambda^j\phi(B))$。它非负且 $\langle W_j(B,\cdot),\phi\rangle=1$。令 $P_8$ 为共同的八态投影，分别取
$$
\begin{array}{c|c|c}
 \mathcal T &\eta & J\ \text{向上取整}\\ \hline
 T &\beta^{-1}& C_0\beta^2\\
 PT &\epsilon & C_0\beta^{4/3}\\
 PT\text{，仅平坦起点} &\epsilon & C_0\sqrt\beta\log(2+\beta)
\end{array}
$$
则 $C_0$ 足够大时，
$$
 \|(1-P_8)W_j(B,\cdot)\|_2\le C e^{-c\eta j}\quad(j\ge J).
 \tag{ST9}
$$
一般起点先用 $\inf_{x,y}T(x,y)\ge e^{-C\beta}$ 和 $\int\phi\ge1/\|\phi\|_\infty$，故 $\inf_B\phi(B)\ge e^{-C'\beta}$。于是 $\|W_1\|_2\le e^{C''\beta}$，再由（ST7）下方的余谱界即可。平坦起点在（FT14）给出的 $J/2$ 步后行范数仅为多项式，余下 $J/2$ 步够用。

对任意 $B$ 取第二行的 $J$。写 $a_\chi=\langle W_J,\phi_\chi\rangle=e^{-J\gamma_\chi}\phi_\chi(B)/\phi(B)$。按（FT13），$\phi_\chi$ 在 $L^2$ 中距某个绝对值不超过 $\phi$ 的函数至多 $Ce^{-c\sqrt\beta}$。非负性给
$$
 |a_\chi|\le1+Ce^{-c\sqrt\beta}\|W_J\|_2 .
$$
由正交分解和（ST9），$\|W_J\|_2\le\sqrt8\max_\chi|a_\chi|+Ce^{-c\eta J}$。吸收右端小系数，得 $|a_\chi|\le1+Ce^{-c'\sqrt\beta}$。因 $J$ 只按多项式增长，$e^{J\gamma_\chi}=1+O(e^{-c''\sqrt\beta})$，即（ST8）。此法没有在任意端片以绝对近似误差除以极小的 $\phi(B)$。

## ST.6　全局混合和长桥

设 $\pi(dx)=\phi(x)^2dx$，以
$H_t(B,C)=K_t(B,C)/(\lambda^t\phi(B)\phi(C))$
表示首态变换后相对 $\pi$ 的转移密度。对上述三行各自的端片范围（第三行两端都平坦）及 $t\ge2J+2$，
$$
 \boxed{\quad
 \sup_{B,C}|H_t(B,C)-1|
 =\Big(1+O(e^{-c\sqrt\beta}+e^{-c\eta t})\Big)
             \sum_{\chi\ne1} e^{-\gamma_\chi t}.\quad}
 \tag{ST10}
$$
事实上将核拆成前后两半的 $W$ 行内积。（ST9）给余谱误差至多 $Ce^{-c\eta t}$。八态部分由（ST8）上界，取 $B=C=B_0$ 给相应下界。除以和式时至多损失 $e^{\gamma t}$，由 $\gamma=o(\eta)$ 可吸收。这里的相对误差针对上确界，任意单对端片可能发生字符相消。

对前两行，以 $D(t)=\sup_B\|H_t(B,\cdot)\pi-\pi\|_{\rm TV}$ 记最坏起点的全变差距离。对所有 $t\ge 2J+2$，
$$
 \tfrac12 e^{-\gamma t}\le D(t)
       \le \tfrac{\sqrt7+o(1)}2 e^{-\gamma t},\qquad
 \sup_{B,C}\|d_{B,C}H_t(B,C)\|\le C\beta e^{-\gamma t}.
 \tag{ST11}
$$
下界取最慢非平凡字符的首态比值除以其上确界范数，起点在该绝对值最大处。上界由 Cauchy 及
$\int(H_t(B,x)-1)^2\,d\pi(x)=H_{2t}(B,B)-1$
得到。导数界先在首带逐点微分。因电指数和磁半权的导数有界于常数乘 $\beta$，有 $\|d_BK_J\|\le C\beta K_J$ 和 $\|d\phi\|\le C\beta\phi$。故 $\|d_B W_J\|\le C\beta W_J$ 逐点成立，且每个方向的导数与 $\phi$ 正交。利用
$H_t(B,C)=\langle W_J(B),(\mathcal T/\lambda)^{t-2J}W_J(C)\rangle$，
（ST8–9）及（ST7），得到导数界，其中 $e^{2\gamma J}=1+o(1)$。同一个导数界在第三行也成立，求导方向不必切于平坦集。当 $\gamma t\ge4$，由（ST10）还可将 $dH_t$ 换为 $d\log H_t$，仅改变常数。

特别，固定精度如 $1/4$ 的最坏起点全变差混合时间为 $\Theta(\gamma^{-1})$。这同时控制长桥的**整段内柱分布**。取原物理转移 $PT$，总步数 $n$，任意端片 $B,C$，从左去掉 $j$ 步，从右去掉 $k$ 步，$j+k\le n$，$\gamma\min(j,k)\ge4$。在剩余的整段空间片上，桥律相对平稳首态链的密度为
$$
 \frac{H_j(B,x_j)H_k(x_{n-k},C)}{H_n(B,C)}
 =1+O(e^{-\gamma j}+e^{-\gamma k}).
 \tag{ST12}
$$
这是逐点界，来自 Markov 分解和（ST10），无内柱长度乘数。时间链路已按原作用积分。该界不要求端片相同。对于尚未走过混合时间的桥，不可据此用一替代分母。

[verify_sector_tunnel.py](verify_sector_tunnel.py) 检查截缝平坦插值、顶点旋转的线性系数、首态变换和有限谱的混合恒等式。它不估计 Wilson 隧穿指数。这里没有对增长空间给一致性结论。
