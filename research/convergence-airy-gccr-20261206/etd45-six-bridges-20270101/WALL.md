# ETD45-R · 给 12 月 21–22 日交换与薄层路线的有限格接口

**优先核 R2–R3。** 独立有限格恒等式和界标为 **PROVED-DRAFT**。上游分支推论 **CONDITIONAL**。没有把某条分支的必要条件当作逆定理。下文把需要的旧稿输入逐项列出，无需访问私人附件即可复核新推导。这里 $T$ 为管长，$N$ 为一圈时间步数。符号与 W 分篇使用。

## R1 · 同一整片交换，读出两个不同的价格

沿用 12 月 21 日《Wilson 圆上的交换代价与两盒判据》W2。对非负实对称核 $L=G^{p/2}$，$p$ 偶，$G$ 取原始物理正算子，$Z_p=\int L^2$。两份独立的对径片记录有密度 $P=L(x,y)^2L(u,v)^2/Z_p^2$，交换第二片得 $Q$。由四核相接

$$
 a=\int\sqrt{PQ}=Z_{2p}/Z_p^2=1/C,\qquad R=\int\min(P,Q)\le a.
$$

所以 [T2–3](THERMAL.md) 的倍率可直接使用 $1/a$，若只有 $R$ 下界，也可用 $1/R$。$-\log R$ 与 $\log C$ 不同。再展开一个二阶行列式得

$$
 1-a=\frac1{2Z_p^2}\int
 |L(x,y)L(u,v)-L(x,v)L(u,y)|^2\,dx\,du\,dy\,dv .
$$

这是直接测偏离秩一的非负积分。用裸面作用差代替完整半程核、在规范平均后只交换部分边，都会改变读数。非负积分内部仍有差，必须控制其误差。

**全谱的另一种停机条件。** 热权最大项 $w\ge a$，其余各项至多 $1-w$。故 $(\lambda_2/\lambda_1)^p\le(1-a)/a$。若 $a>1/2$，有非平凡有限格界。欲给 $N$ 步上界 $e^{-g}$，充分条件为 $(1-a)/a\le e^{-gp/N}$。固定 $p/N$ 时，随体积增加的有隙旁观因子就能破坏此条件，见 T4。它不取代 N14/FN32b 的几何与共同相论证，也不主张只靠有限形状的单点数据即可外推。

## R2 · 把第 k 个奇异值变成可积的回程概率密度

接 12 月 22 日《固定高度的 Wilson 薄层与局部谱损失》K2、K5–7、K20–24。周期按同一物理单位为 $(4,T,8,32)$，薄层高度 $d$。固定同一冻结记录 $B$（余片和两盖板）及一个普通单位段 $i$，$X=W_i,\ Y=W_{i+1}$ 为两道墙，$\mu,\nu$ 为**给定该 B 后的实际边缘**。两墙之间的全部活动边已积分。记

$$
 r(x,y)=\frac{dP_{XY|B}}{d\mu\,d\nu},\quad
 Mv(x)=\int r(x,y)v(y)\,d\nu(y),\quad A=M^*M.
$$

在有限格的正连续密度、无共用未冻坐标下 $r$ 有界，以下也适用于 $r\in L^2$。每次 $A$ 从 $Y$ 按真后验回抽 $X$，再按同一律回抽 $Y'$。其相对 $\nu$ 的密度为 $a_1(y,y')=\int r(x,y)r(x,y')d\mu(x)$。记 $\ell$ 次的密度为 $a_\ell$。于是

$$
 D_\ell(y)=\int a_\ell(y,z)^2\,d\nu(z),\qquad
 \mathbb E_\nu D_\ell=\operatorname{Tr}A^{2\ell}=\sum_j\sigma_j(M)^{4\ell}.
$$

这是两条从同一起点出发的独立条件扫描的密度内积。不可在连续群中直接数相等次数。证明为 Hilbert–Schmidt 展开，或将 $2\ell$ 次转移接成闭环。原非负核和完整条件归一化均在。若给定冻结的 $m$ 个普通段上，K22 提供 $m^{-1}\sum_i-\log\sigma_k(M_i)^2\le C_\eta d$，则

$$
 \frac1m\sum_i\log\mathbb E_{\nu_i}D_{\ell,i}
 \ \ge\ \log k-2\ell C_\eta d .
$$

取 $k=\lfloor X(T)\rfloor$ 仍需 K22 的共同前缀质量扣除、QA2 及严格 Rényi 斜率分离，$X(T)$ 是旧稿的热有效维数。若只有 K0 的局部梯度根界，不能反推这项奇异值输入。这个均值可能由稀有起点承载。R3 另证典型起点，代价是不同指数。

## R3 · 截断密度与逐起点的下界

只用 K2、K5–7 的后验读数。另取同一真实远端标签 $Z$，边缘 $\xi=P_{Z|B}$。定义
$p_y=dP_{Z|Y=y,B}/d\xi,\ f(y)=\sqrt{p_y}\in L^2(\xi)$，类似地记内墙的 $f_X$。两者逐行单位。记

$$
 \delta=\mathbb E\|f(Y)-f_X(X)\|^2,\quad
 e_H=\Pr[\log p_Y(Z)<H\mid B],\quad
 u(y)=f(y)\mathbf1_{\{p_y\ge e^H\}}.
$$

内积均在标签空间中取。$c(y,z)=\langle u(y),u(z)\rangle\in[0,1]$，此处 $z$ 表示第二个外墙取值。逐个 $y$ 有

$$
 \int c(y,z)d\nu(z)\le e^{-H}.
$$

因为 $u(y)\le e^{-H/2}p_y$，逐标签平均 $p_z$ 恰为 1，且 $\int u(y)d\xi\le e^{-H/2}$。未作局部紧支假设。

另一方面，$1-\langle f,Af\rangle=\mathbb E\operatorname{Var}(f(Y)\mid X,B)\le\delta$，故 $1-\langle f,A^\ell f\rangle\le\ell\delta$。用 Cauchy 和 $\|u-f\|^2=e_H$ 付两端。置
$b_\ell(y)=\int a_\ell(y,z)c(y,z)d\nu(z)$。则
$\mathbb E_\nu(1-b_\ell)\le\ell\delta+2\sqrt{e_H}$。从而

$$
 \boxed{\Pr_\nu[D_\ell(y)<(1-\alpha)^2 e^H]\le
 (\ell\delta+2\sqrt{e_H})/\alpha,\quad 0<\alpha<1.}
$$

因为 $b_\ell(y)^2\le D_\ell(y)\int c(y,z)^2d\nu(z)\le D_\ell(y)e^{-H}$。这是对起点分布的约束，无法从迹均值直接读出。

**更适合反证的有界量。** 给定 $s\ge0$ 定义
$J_{\ell,s}(y)=\int\min(a_\ell(y,z),e^s)\,d\nu(z)$，则

$$
\boxed{\mathbb E_\nu J_{\ell,s}\le\ell\delta+2\sqrt{e_H}+e^{s-H}.}
$$

在 $1-c$ 上用 $a_\ell$，在 $c$ 上用 $e^s$ 即得。它等于从 $\ell$ 步端点联合律中能取出且密度不超过 $e^s$ 倍独立边缘积的最大子概率质量。特别是 $\ell=1$ 时，这个量比较的是回抽后两外墙与独立外墙，和 K24 的两内墙最优相遇概率不同。**验证下界不必估算全部密度。** 任给被真扫描联合律及 $e^s\nu\otimes\nu$ 同时支配的非负子测度，质量就是合格下界。若 $\pi$ 是任意候选概率律，则还有

$$
 \mathbb E_\nu J_{\ell,s}
 \ge 1-\mathrm{TV}(\pi,\nu A^\ell_{\rm pair})
        -\int(d\pi-e^s d(\nu\otimes\nu))_+ ,
$$

其中 $\nu A^\ell_{\rm pair}(dy,dz)=\nu(dy)A^\ell(y,dz)$。逐点取三律的最小密度即可。小 KL 只有在给出对这两个费用的有效控制时才有用。

**量词。** 原分支若在固定小 $d$、固定 $T$ 下先按原历史加细、扩外盒并取层限，再送 $T$ 大，普通段和冻结平均有 $\mathbb E\delta\le C d+o_*(1)$、$\mathbb E e_H\le 5e^{-w}+\epsilon_T$，其中 $H=\log K_N-6w-3\log r_*$，$r_*$ 为固定簇数，$K_N$ 已按共同首根归一，$\log K_N\ge\gamma T$。后一个输入是 K5 的较强阈值版本，须单独核对三次 QA2 的间距及同一支撑相。若只获原 K5 就用 $H=4bT$，不声称近 $\log K_N$ 的指数。取 $w=o(T)$ 且 $w\to\infty$，$s=H-w>0$。平均后对平方根用 Jensen。最后 $d\downarrow0$，可选 $\ell=\lfloor d^{-1/2}\rfloor$。则 $J$ 平均必须趋零，典型 $D_\ell$ 至少为 $(1-\alpha)^2 e^H$。这一步不调用 K22 的 Rényi 分离，**也未把 $e^H$ 提高到 $X(T)$**。

故若对上述次序、同一冻结边缘和普通段能保住固定正质量的子测度，或证明非消失比例的起点上 $D_\ell\le e^{o(T)}$，便可反驳此支。只对某个人工外围做到不够。外墙扫描、BR 的真空管、W 的物理时间和 WS556 的共同中心商观测是四种不同对象。

## R4 · 先找可直接合格的子测度

给定同一 $B$，令 $r_b(x,y)=\min(r(x,y),b)$，$b\ge1$。截下的核
$K_b(y,z)=\int r_b(x,y)r_b(x,z)d\mu(x)$ 满足 $0\le K_b\le a_1$ 且 $K_b\le b$。总质量至少 $(\int r_b\,d\mu d\nu)^2$。若只截**末次**的 $r(x,z)$，令其余步骤照旧，则总质量至少提高到 $\int r_b\,d\mu d\nu$，仍受 $b$ 控制。直接使用窄墙风险很大，故可把末段改为更长的真实缓冲带，但必须为改后的两墙重新核对 $\delta$。不得把原单步 $\delta$ 原封搬过去。

更一般地，把 $\ell$ 次扫描分为前后两段，最后 $q$ 步密度截到 $b=e^s$ 后组成，质量正好是 $\mathbb E J_{q,s}$。这只给单调性，不能靠重复截断抵消边界代价。下一步应寻找**允许部分失配的长缓冲带比较律**，将被舍去的质量和密度峰值分别做向外界。若只凭有限采样看不到尖峰，仍记作诊断。

[小矩阵复验](wall.py)覆盖整片交换、幂迹、非均匀边缘、有限真标签、截断和稀有起点。来源对照见[账本](EVENT-LEDGER.md)。
