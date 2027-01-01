# WP · 原作用宽 $La$ 的整条边带，积分掉错配顶点后还剩什么

**PROVED-DRAFT，化简无条件，剩余费用 OPEN。** 沿用 [ETD48 CR1](../etd48-fixed-buffer-20270101/CROSS.md) 的四维周期 SU(2) Wilson 场，两端独立 Gauss 投影。时间 $N=2b$，$b\ge2$，三条空间周期至少 6，单片有 V 个顶点。固定物理盒 $V\asymp n^3$，$a=1/n$，$\beta\asymp\log n$，$h=L/n$，L 固定。令 $F=\log Z$，$C=F_{st}$。

* **带符号费用。** 在四个角把每道缝向内推至任意 $x,y\le h$，只需保留两副本间的同键面元乘积和普通时间面，四角对数差的误差为 $O(n^{-1}\log^4 n)$。WP3 把剩下的费用写成单副本正算子的纯度，加权时每道缝最多需要 $O(n\log^2 n)$ 个随机插入，尾部可以显式截断。
* **绝对响应。** 在整条 $[0,h]\times[0,1]$ 上只改第一道缝，或在角方块上同时改两道缝。保留到四阶时，原响应与新响应之差的 $L^1$ 范数分别为 $O(n^{-1/2}\log^7 n)$ 和 $O(n^{-1}\log^7 n)$。四阶只多出单键、邻键对和一格方圈。这包括尖峰，无需先假设总绝对质量有界。WP5 允许把边带扩大到 $1/(48\beta)$，阶数取 $O(\log n)$。
* 这些结论控制**替换误差**。二阶主项还能随 n 增大。尚不能断言整条边带的费用或绝对质量趋零。

## WP1 · 精确 Haar 化简与统一解析半径

第一道缝离 0 或 1 的距离记作 x。右片按所靠端点的实际匹配重标。对正向空间键 $e=(p,q)$，记两对端点的单位四元数为 $(u_i,v_i)$，$f_{ie}=u_i\cdot v_i$ 是实际时间面半实迹。保留 CR 的端点辅助变量。把每对匹配端点的顶点变换同时左乘独立的顶点 Haar 族 $g_i$。这是端点积分的换元，保留 $f_{ie}$ 和其余层的权。令 $r_p=g_1(p)^{-1}g_2(p)$，各点独立且均匀于 $S^3$。错配的两项之和变成

$$
 Y_e=u_1\cdot(r_p v_2\bar r_q)+v_1\cdot(r_p u_2\bar r_q)
     =r_p^\top A_e r_q,\qquad
 A_e w=u_1w\bar v_2+v_1w\bar u_2.
$$

因此给定端点，精确有效对数权为
$$
 (\beta-z)\sum_e(f_{1e}+f_{2e})+P(z),\qquad
 z=\beta x,\quad P(z)=\log\mathbb E_r\exp(z\textstyle\sum_e Y_e).
 \tag{1}
$$
第二道缝可任意保留，或用另一套独立的 r 做同样化简。即使向内移动以后，(1) 仍是积分恒等式，无需声称倾斜后 r 仍独立。

**半径。** 在任意诱导子图 G 上记 $Z_G$ 为 (1) 的 r 积分。逐边展开指数，键重数为 $m_e$，总次数 $k=\sum m_e$。由顶点变号，对每个顶点的总入射次数必须为偶数。非空连通分量 $\gamma$ 权重为
$$
 w(\gamma)=\frac{z^k}{\prod m_e!}\,\mathbb E\prod Y_e^{m_e}.
$$
各分量顶点不交，权重相乘。选分量的支撑树，树外出现的每个因子用 $|Y_e|\le2$，树上每边留一次。依次积去树叶，固定邻端时 $\mathbb E|Y_e|\le(\mathbb E Y_e^2)^{1/2}\le1$，因为 $\|A_e\|\le2$ 和 $\mathbb E rr^\top=I/4$。分量有 v 个顶点时 $|w|\le(2|z|)^k 2^{1-v}$。

在 $|z|\le1/24$ 上按图的顶点数归纳 $|Z_G/Z_{G-p}-1|\le1/2$。空图取 1。去掉绝对值后的比值减一等于
$$
 \sum_{\gamma\ni p}w(\gamma)\frac{Z_{G-V(\gamma)}}{Z_{G-p}} .
$$
按归纳，依次删点，分式至多 $2^{v-1}$。每个含 p 的连通偶度多重图有从 p 出发的 Euler 回路。一次走法唯一确定各键重数，故 k 阶图数至多 $6^k$。求和得到 $\sum_{k\ge2}(12|z|)^k\le1/2$，同时排除零点。逐点取由原点延拓的比值对数相加，$|P(z)|\le V\log2$。此处的高温参数只乘**错配**，允许真实 Wilson 的 $\beta$ 趋于无穷。

写 $P(z)=\sum p_j z^j$。空间最短奇圈长大于 5，故 $p_1=p_3=p_5=0$。置 $\rho=24\beta h\le1/2$。以 $P_d$ 表示保留至 d 阶，$d=2,4$。Cauchy 估计逐项求和，在 $0\le x\le h$ 上给出
$$
 |P-P_d|\le \delta_d=2V\rho^{d+2},\qquad
 h|\partial_x(P-P_d)|\le b_d=(2d+6)V\rho^{d+2}. \tag{2}
$$
导数界用 $\sum_{j\ge k} j 2^{k-j}=2k+2$。这是逐端点估计，后续可直接取任意正的外层积分。

## WP2 · 两个局域系数

仅重边可贡献二次项。因 $\operatorname{tr}A_e^\top A_e=8(1+f_{1e}f_{2e})$，有
$$
 p_2=\tfrac14\sum_e(1+f_{1e}f_{2e}).
$$
迹式来自 $w\mapsto a w\bar b$ 的实矩阵迹 $4\Re(a)\Re(b)$。写 $D_{ie}=1-f_{ie}$，$q=z^2/4$，则相对端点的二次有效作用剔除单缝常数后为
$$
 (z-q)\sum_e (D_{1e}+D_{2e})+q\sum_e D_{1e}D_{2e}. \tag{3}
$$
例如所有 $D_{ie}=1$ 时，末项为 $3Vq$。即便取 $D_{ie}=1/\beta$，它仍有 $Vx^2$ 阶。不能靠 $x^2$ 很小直接删除。

给定入射点 p，$B_{ep}=A_e A_e^\top$（若 p 为终点则用 $A_e^\top A_e$）。$t_e=\operatorname{tr} B_{ep}$，$d_e=\operatorname{tr} B_{ep}^2$，二者与端点选取无关。沿方圈行走时，逆向的 A 改成转置。四次项恰为
$$
\begin{aligned}
p_4={}&\sum_e\left[\frac{3(t_e^2+2d_e)}{24\cdot24^2}
                     -\frac18\left(\frac{t_e}{16}\right)^2\right]\\
 &+\frac14\sum_p\sum_{\{e,f\}\subseteq E(p)}^{*}
      \frac{4\operatorname{tr}(B_{ep}B_{fp})-t_e t_f}{768}
 +\sum_{\square}\frac{\operatorname{tr}(A_1 A_2 A_3 A_4)}{256}.
\end{aligned}\tag{4}
$$
记 $E(p)$ 为 p 的入射边集。星号取不同入射边的无序对，方圈每个只取一次。由 $\mathbb E r_i r_j r_k r_l=(\delta_{ij}\delta_{kl}+\delta_{ik}\delta_{jl}+\delta_{il}\delta_{jk})/24$，有 $\mathbb E Y_e^4=3(t_e^2+2d_e)/24^2$。两重边共享 p 时先积另两个端点，剩 $\operatorname{Cov}(r^\top B_{ep}r,r^\top B_{fp}r)/16$。方圈逐点收缩各给 $1/4$。不相交的两重边在对数中抵消。偶度约束排除了所有其余支撑。式 (4) 是 $O(V)$ 的局部求值公式。

## WP3 · 带符号费用对应同标记的单副本纯度

对两道缝分别用 $x,y$ 向内移动，$F_{ij}(x,y)$ 表示从 $(i,j)$ 出发测得的 F。由同时交换和矩形差分，
$$
 D(x,y)=F_{00}(x,y)-F_{01}(x,y)
 =\tfrac12\int_x^{1-x}\int_y^{1-y} C(s,t)\,dt\,ds .
$$
$D(0,0)=D_b^*$。一条完整左边带的积分为 $D(0,0)-D(h,0)$。全部边带并集的半积分为 $D(0,0)-D(h,h)$，自动扣掉重叠。

在每道缝每条键上独立取 $k_e\sim\operatorname{Pois}(q)$，同一道缝的两副本**共用**这组标记。对单副本令 $S_{x,k}$ 为用下列动能权替换 T 内的动能权、保留磁权和两端 Gauss 投影的算子
$$
 \prod_e e^{(\beta-z-q) f_e}(1+f_e)^{k_e}.
$$
因为 $\mathbb E[(1+f_1)^k(1+f_2)^k]=e^{q(f_1+f_2+f_1 f_2)}$，其张量平方取期望、再乘 $e^{3Vq}$ 就给 (1) 的二阶版本。换配角再乘 J。$\beta-z-q\ge0$ 时 $S_{x,k}\succeq0$，这是非负系数的内积幂级数和投影压缩。有限格预算另要求 $0<h\le1/2$、$24\beta h\le1/2$ 及 $\beta\ge\beta h+(\beta h)^2/4$，目标窗口最终满足这些条件。

令 $R_{x,k}=T^{(b-1)/2}S_{x,k}T^{(b-1)/2}$，另一缝用独立标记 l 和对应参数 y。令 $K=R_{x,k}^{1/2}R_{y,l}R_{x,k}^{1/2}$。相同角的双迹为 $(\mathrm{Tr}K)^2$，异角有一个 J，给 $\mathrm{Tr}(K^2)$。常数精确抵消。由 (2) 得
$$
 \boxed{\left|D(x,y)-\widehat D(x,y)\right|\le4\delta_2,\qquad
 \widehat D=\log\frac{\mathbb E (\mathrm{Tr}K)^2}{\mathbb E\mathrm{Tr}(K^2)}\ge0 .} \tag{5}
$$
只有一道缝移动时界为 $2\delta_2$。$e^{-\widehat D}$ 是按 $(\mathrm{Tr}K)^2$ 偏置后的平均纯度，不能先对每个标记取对数再平均。把两种几何中相同的时间面改动放在单副本上，可直接比较 $\widehat D(h,h)$ 和未改动的 $D_b^*$。

**原内矩形本身非负。** 对 $0\le x,y\le1/2$，即使不展开也有 $D(x,y)\ge0$。CR 的指数对应副本矩阵的对角元 $1-x$、非对角元 x，两个本征值为 1 和 $1-2x$。因此指数是正半定内积核的逐点指数。经 Gauss 和磁权压缩，$W_x\succeq0$。记 $A=T\otimes T$，$X_x=A^{(b-1)/2}W_x A^{(b-1)/2}$。二者都与 J 对易，且 $W_{1-y}=J W_y$。故 $Z(x,y)-Z(x,1-y)=2\mathrm{Tr}(P_-X_x X_y)\ge0$，这里 $P_-=(I-J)/2$，在负交换扇区中取两个正算子的积迹。因而删带前后的带符号费用之差至多为原费用。此论证没有给出反向控制，也不保证逐点响应非负。

**显式稀疏截断。** 在上、下两个配分各自归一的联合律中，给定场后每个 $k_e$ 仍为独立 Poisson，均值 $q(1+f_{1e})(1+f_{2e})\le4q$，另一缝同理。故总标记数的条件均值至多 $\lambda=12V(q_x+q_y)$。用指数矩 $\mathbb E e^{\sum k_e+\sum l_e}\le e^{(e-1)\lambda}$，同时只保留总数不超过 $\lceil2\lambda+u\rceil$ 的项，$u>0$，(5) 右边的对数比改动至多 $-\log(1-e^{-u})$。例如 $u=2\log n$。这控制插入个数，未给枚举或采样的复杂度保证。

## WP4 · 四阶足以保住整条边带的绝对质量

一条边带取 $I\times J=[0,h]\times[0,1]$，只积掉第一道缝的 r 并保留至四阶。角窗则 $I=J=[0,h]$，两道缝都这样做。其余方向由坐标反射得到。写 $C_4$ 为改后对数配分的混合导数，换回原坐标时保留方向符号。置 $u=|I|,v=|J|$，各道被改的缝取 $\delta_i=\delta_4$，$a_i=b_4/|I_i|$，未改的缝两者取零。记 $M=12\beta V$，$\Delta=\delta_1+\delta_2$。则
$$
\begin{aligned}
\int_{I\times J}|C-C_4|
\le{}& (e^{4\Delta}-1)2M\sqrt{uv}\\
 &+e^{\Delta}\sqrt{2M}\big(a_1u\sqrt v+a_2v\sqrt u\big)+a_1a_2 uv .
\end{aligned}\tag{6}
$$

**证明。** 在精确的边缘律下令 $g_i$ 为各自局部有效对数权的一阶导数。它是原导数 $H_i$ 在给定外层场后的条件均值。两缝的辅助积分条件独立，故 $C=\operatorname{Cov}(g_1,g_2)$（差一个坐标方向符号）。$\operatorname{Var}g_i\le U_i=\operatorname{Var}H_i$。原作用线性，所以 $U_1=F_{ss}$，$U_2=F_{tt}$，且 $|F_s|,|F_t|\le M$。由一维积分
$$
 \int_{I\times J} U_1\le2Mv,\qquad \int_{I\times J} U_2\le2Mu.
$$
改后相对原边缘律的密度在 $[e^{-2\Delta},e^{2\Delta}]$ 内。以两个独立样本的差积除二表示协方差，单换律造成的误差至多 $(e^{4\Delta}-1)\sqrt{U_1U_2}$。改后 $g_i$ 的标准差至多 $e^\Delta\sqrt{U_i}$，这是用原均值试作中心。再将每个导数改动至多 $a_i$，引入的协方差误差至多 $e^\Delta(a_1\sqrt{U_2}+a_2\sqrt{U_1})+a_1a_2$。积分并用 Cauchy 即得 (6)。代入 (2) 给开头的速率。可将整圈边带分成四角和四段去角长条分别计算，无需对重叠区域作独立性假设。

**判读。** 式 (5) 可用来检验带符号删带误差。式 (6) 意味着原带上绝对质量趋零当且仅当对应的四阶模型绝对质量趋零。第一项只需局域二次作用，第二项的当前证明需要四次作用。这里没有估掉 (3) 在相距 b 步时的连通相关，也没有把 $x,y$ 很小当作普通 Wilson 场本身的高温条件。

## WP5 · 参数宽度扩大到 $1/(48\beta)$

令 $h=1/(48\beta)$，$d=2\lceil4\log_2 n\rceil$，仍在固定物理盒和上述对数耦合下。充分细时空间最短周期大于 $d+1$，故 (2) 对此 d 成立。$\rho=1/2$ 给出 $\delta_d=O(n^{-5})$，$b_d=O(n^{-5}\log n)$。在 (6) 以 d 替换 4，整条带或角方块的绝对响应替换误差均为 $O(n^{-2}\log n)$。这里只要求辅助积分的截断，不必把高阶模型解释成正算子。

**逐场求值。** 对顶点集 W 取
$$
 c(W)=\sum_{S\subseteq W}(-1)^{|W|-|S|}\log Z_{G[S]},
$$
求和含 W 自身。按子集反演有 $P=\sum_W c(W)$。若 W 不连通，分块可加的对数在交错和中消失。k 阶对数系数为若干个总次数 k 的非空偶度图的矩之积的线性组合。它们的顶点并集大小至多 k，故 $|W|>k$ 时交错和同样为零。只需在不超过 d 个顶点的连通支撑上计算。每个根顶点的候选支撑数至多 $\sum_{j=0}^{d-1}6^{2j}$，由支撑树的往返路径编码。每个支撑最多有 $2^d$ 个子集，每个子集至多 $3d$ 条边。总重数不超过 d 的分配数至多 $\binom{4d}{d}$。每次出现的 $Y_e$ 展为 16 个矩阵元，球面坐标的单项式矩在有奇次坐标时为零，其余用
$$
 \mathbb E\prod_{i=1}^4 r_i^{2a_i}
 =\frac{\prod_i(2a_i-1)!!}{\prod_{j=0}^{\sum_i a_i-1}(4+2j)}
$$
计算（标准高斯的极坐标，$(-1)!!=1$）。再由 $Z'=Z(\log Z)'$ 逐阶恢复对数。因此给定外层场，求值和导数的算术操作数为 $V\exp(O(d))$，即关于 n 的多项式。这里既没有优化次数常数，也没有给外层 Wilson 采样的多项式保证。更宽的化简窗口同样不表示窗口内的响应可以省去。

**来源和复算。** 投影和坐标约定见 CR1 及 [ETD49 WC4](../etd49-seam-response-20270101/CORNER.md)。聚合物相容性与零点问题对照 [Kotecký–Preiss 1986，第 2 节](https://www.math.ucla.edu/~biskup/290k.1.24w/PDFs/Kotecky-Preiss.pdf#page=2)。WP1 给出独立的删点证明和半径。[projected.py](projected.py) 用有理球面积分核验二、四阶系数和方圈取向，另核对偏置纯度、坐标面积因子及误差预算。没有生产格数据。
