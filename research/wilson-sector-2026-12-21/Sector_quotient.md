# 附录 SQ　扩盒支上，抹掉远端共同中心号后仍须支付（253）

2026-12-21 · WS546–WS556 · **CONDITIONAL / PROVED-DRAFT** · 待独立复核

本节可独立于（525）–（545）阅读。直接回到 $X\to\infty$ 的原限序，**不用**固定空间下的主谱近似、角距离或平坦片假设。上游假设和原推导见[（50）–（52）、（59）–（62）、（70）、（240）–（253）节选](Sector_inputs.md)。保留 PA1 普通 S1 无界支、B1、B11、B12、原有限菜单与格步相容性。此处 $h$ 只表示（242）的核比值，$\delta$ 为角宽。所有 $O_{\mathbb P}$ 按前稿的外端抽样解释。公式中 $U^3$ 为复合，积分内 $U(x,y)^2$ 为逐点平方。记 $T_0=X^{13/14}\ell$，$\ell=\log X$。

## 1　先明确丢掉哪部分观测

$\Gamma$ 为在单张空间片上保积 Haar 的有限对称群，保持各真时长转移核，作用在片对时**同时**改变两片。对周期 SU(2) Wilson 格，可取三个方向各一个固定截面，将穿过它的边乘 $-1$，得到八元群。每张磁面穿缝偶数次。相邻片同翻时每张电面中的两个相应空间边同翻。中心元与规范变换可交换，故规范平均也保持。可另考虑空间平移。群在抽取外端前给定。原分类器无须按群作用精确置换。

$z=(x,y)$ 仍是原端片，$w=Z_m$ 为远端片对。$K_z(w)=U(x,w_0)U(w_0,w_1)U(w_1,y)/U^3(x,y)$。保持 $\pi,q,\mu_s,g_s$ 及原可行速度类不变。只把 $w$ 的观测换成轨道 $[w]$，写
$$
 \begin{aligned}
 K_z^\Gamma(w)&=|\Gamma|^{-1}\sum_{g\in\Gamma}K_z(gw),\\
 I^\Gamma_z(v,v)&=\int |d_z\log K_z^\Gamma(w)[v]|^2 K_z^\Gamma(w)\,dw,\\
 \mathcal J_s^\Gamma&=\inf_{\delta_{\mu_s}v=g_s}
                 \int I^\Gamma_z(v,v)\,d\mu_s(z).
 \end{aligned}\tag{546}
$$
随机均匀重选代表与观察轨道等价，因为给定轨道的均匀代表不读 $z$。商得分是原得分在轨道上的条件均值。由条件期望正交性，$0\le I^\Gamma\le I$，且差恰为平均条件方差。**这里没有对给定外端的 $q$ 作群平均**，也未在有偏条件律下把得分作等权平均。两张远片的相对号仍能被读出。此结论也不等于将物理转移谱投到真空。

取（253）的 $v_0=1/64,\ \delta=\ell^{-49/768}$、两短弧滑动读数 $H_i$，$i$ 为原外端典型号。设 $J=J_i$，$M'=U^{v_0}\circ J$，$f$ 是其非负单位首向量。记 $f_g(x)=f(gx)$，$J_g(z)=J(gz)$，$\zeta_g(z)=(KH_i)(gz)=E_{K_z} H_i(gw)$，最后一步用 $K$ 的等变性。定义
$$
 L=\{g:\langle f,f_g\rangle\ge1/2\},\qquad n=|\Gamma|/|L|,\qquad
 H^\Gamma(w)=\min\left(1,\frac1{|L|}\sum_g H_i(gw)\right),
 \quad \zeta^\Gamma=KH^\Gamma=K^\Gamma H^\Gamma .
 \tag{547}
$$
$L$、$n$ 都只读外端编号和格型。令 $\theta^\Gamma=2\arcsin\sqrt{\zeta^\Gamma}$，
$E^\Gamma=\{\delta<\theta^\Gamma<2\delta\}$。在固定群，特别是八元群，以下不加群大小假设。若群随格型增长，也允许 $n\le X^\rho$ 以概率趋一，其中
$$
 0<\rho<\min(1/256,\sigma/4),\qquad
 \sigma=\tfrac18\inf_{\Lambda\in[1+c_b,C]}
 \left(1-\frac{\log((1+\Lambda)/2)}{\log\Lambda}\right)>0 .
$$
$1+c_b\le\Lambda=\|U\|\le C$ 沿用（59）。$\rho$ 是便于复算的充分条件。此条件约束可区分的变换数，无须对实际群的阶另付费用。

设 $p(s)=\mu_s\{\Psi\ge\ell-1\}$，$\alpha=p(4/7)$，$p(s_1)=\alpha/4,\ p(s_c)=\alpha/2$ 如原稿。另设 $p(s_0)=\alpha/(8n)$，$D_0=[s_0,s_1]$。则
$$
 \boxed{\begin{aligned}
 |D_0|&=O_{\mathbb P}((1+\log n)/\ell),\\
 \int_0^{4/7}\mu_s(E^\Gamma)\,ds
   &=O_{\mathbb P}(\ell^{-35/128}/T_0),\\
 \int_{D_0}\inf_{\delta_{\mu_s}v=g_s}
     \int_{E^\Gamma} I^\Gamma_z(v,v)\,d\mu_s\,ds
   & =\Omega_{\mathbb P}(T_0\ell^{7/48}).
 \end{aligned}}\tag{548}
$$
最后一行立即给整个区间 $[0,4/7]$ 的 $\mathcal J_s^\Gamma$ 下界。若再有 $3s_1\ell/4-\log n\to+\infty$ 依概率，末行也能在原区间 $D=[s_1,s_c]$ 使用。当 $n$ 随外端而变时，宽度上界指相应比值依概率有界。大 $X$ 好集外可约定空区间。下面逐项复核，不把数据处理的方向反用。

## 2　为什么近重合的标签不能按群的阶重复付费

写 $V=U^{v_0}$。由（241），$V$ 与 $M'$ 逐点非负，$V\ge M'$，且
$\|(V-I)f\|+\|M'-f\otimes f\|_{\rm HS}=O_{\mathbb P}(X^{-1/2})$。
第一项用正幂谱差商。对每个 $g$ 的同一比较误差由等距共轭保持。置 $p_0=\min(f,f_g)$，$a=\langle p_0,f\rangle$，$b=\langle p_0,f_g\rangle$，$c=\langle f,f_g\rangle$。
由 $0\le(V-M')p_0\le(V-M')f$ 及翻号版本，$Vp_0$ 分别距 $af,bf_g$ 至多 $O_{\mathbb P}(X^{-1/2})$。又
$$
 a+b=c+\|p_0\|^2\ge c,\qquad
 \|af-bf_g\|^2\ge (a+b)^2(1-c)/2 .
$$
故同时对全群有
$$
 \boxed{\quad
 g\in L\ \Rightarrow\ \|f_g-f\|_2=O_{\mathbb P}(X^{-1/2}),
 \qquad g\notin L\ \Rightarrow\ \langle f,f_g\rangle=O_{\mathbb P}(X^{-1/2}).
 \quad}\tag{549}
$$
三角不等式及逆元等距性给出 $L$ 在好事件上为子群。即使不用封闭性，固定一个 $g$，与 $f_g$ 接近的 $f_k$ 也恰有 $|L|$ 个，因为判据取决于 $kg^{-1}$。常数来自同一个典型号，不用逐个变换花掉失败概率。

置 $d_g=|J_g-\zeta_g|$。对任一 $l\in L$，用（59）、（241）给 $M_i=U\circ J$ 的秩一近似及（549），得到 $\|U\circ(J_l-J)\|_{\rm HS}=O_{\mathbb P}(X^{-1/2})$。又
$\|(U^3-U)\circ J\|_{\rm HS}=O_{\mathbb P}(X^{-1/2})$，
因为各号互斥、抽号概率至多 $C/X$，并且总 HS 平方为 $O(1)$。同样的界在每个 $J_g$ 上成立。用这两个估计于 $J\ne J_l$ 的并支撑，得 $X\pi(J\ne J_l)=O_{\mathbb P}(X^{-1})$。连同（241）给
$$
 \sup_{g\in\Gamma,\,l\in L}\int
  (d_g+|J_g-J_{lg}|)\,[XU(x,y)^2\,dxdy+X^2\,d\pi]=O_{\mathbb P}(1).
 \tag{550}
$$
这里 $J_{lg}(z)=J(lgz)$。不要求 $J_g$ 本身恰好是另一个 B11 标签。

## 3　角带占用不能直接套原单号

设 $t(z)=|L|^{-1}\sum_gJ_g(z)$，$D_1=|L|^{-1}\sum_g d_g$，
$D_2=|L|^{-2}\sum_{g\in\Gamma}\sum_{l\in L} J_g|J_g-J_{lg}|$。则
$$
 \zeta^\Gamma\le t+D_1,\qquad
 \zeta^\Gamma\ge |L|^{-1}\sum_{l\in L}\zeta_{lg}\quad(\forall g),\qquad
 t(1-\zeta^\Gamma)\le D_2+D_1 .
$$
第二式在取条件期望之前就成立，因为截断后的和至少为任一 $|L|$ 项的平均。第三式将第二式乘 $J_g/|L|$ 求和，利用 $g\mapsto lg$ 为双射。因此在 $E^\Gamma$ 上 $D_2+2D_1\gtrsim\delta^2$。由（550），
$$
 X\int_{E^\Gamma} U(x,y)^2dxdy +X^2\pi(E^\Gamma)
 +X\int_{E^\Gamma}U(x,y)e(x)e(y)\,dxdy
 =O_{\mathbb P}(n\delta^{-2}).
 \tag{551}
$$
最后一项将 $e\otimes e$ 换成 $U\circ J$，HS 误差乘第一项的平方根即可。另对所有 $z$ 有 $t(1-t)\le D_2$，理由是 $t$ 支配任一 $Lg$ 上的标签平均。

设 $R=n\delta^{-2}$。按（61）限制外端好集、取未归一化乘积平均。双首项、双偏差项、单侧非高谱项及 $e$ 换 $f$ 的误差，在 $E^\Gamma$ 上分别至多同阶于
$$
 R/X,\qquad R^{1/2}X^{-5/4},\qquad
 R^{1/2}X^{-7/8-\sigma+o(1)},\qquad R^{1/2}X^{-11/8}.
$$
这里 $r,l$ 端的谱差商至多 $O(\ell)((1+\Lambda)/2)^{r-1}$ 或其 $l$ 版本。保留（241）的两个高谱混合项。对 $s\ge1/2$，以上各余项相对 $X^{-1+s/8}$ 另乘
$R^{1-s}(X^{7/8}\int_{E^\Gamma}|R_0|)^s$，按 $\rho$ 的选取仍有严格的 $X$ 幂余量。对 $s<1/2$，直接以（551）和 $\int_{E^\Gamma}\bar q\le O_{\mathbb P}(R X^{-7/8})$ 得至多 $O_{\mathbb P}(R X^{-15/16})$，因 $15/16-13/14=1/112>\rho$ 足够。下节专门处理两个混合项。
## 4　同时控制角度的上、下阈值

后文使用（241）–（252）的 $G$，**不假设它群不变**。因 $UG\ge(1+\Lambda)G/2$ 且 $\|(U-1)f_g\|=O_{\mathbb P}(X^{-1/2})$，所有 $g$ 同时满足 $\sqrt X\langle f_g,G\rangle=O_{\mathbb P}(1)$。也可直接用（62）中的正级数验证。

记 $U_3=U^3(x,y)$。对任一 $F\subset E^\Gamma$ 和单位非负 $b$，写
$$
 \mathcal M_F(b)=X^{1-s/2}\int_F
 U(x,y) U_3^{1-s}\,[b(x)G(y)]^s dxdy.
$$
这就是（246）左端形式，$d\eta_b=b^2G^2dxdy$，$u_b,h_b$ 分别是 $\sqrt X U/(bG),\sqrt X U_3/(bG)$。由 $|b^s-f^s|\le|b-f|^s$ 和 Hölder，任一 $g\in L$ 都有
$$
 |\mathcal M_F(f_g)-\mathcal M_F(f)|
 \le (X^2\pi(F))^{1-s}
       \left(X\int_F U(x,y)^2dxdy\right)^{s/2}
       \|(f_g-f)\otimes G\|_2^s
 \le O_{\mathbb P}(R X^{-s/2}).
$$
在 $E^\Gamma$ 上有至少半数 $g\in L$ 满足 $\zeta_g\le 2\delta^2$。令 $F_g$ 为带中满足此条件的点集，则
$$
 \mathcal M_{E^\Gamma}(f)
 \le\frac2{|L|}\sum_{g\in L}\mathcal M_{F_g}(f_g)
       +O_{\mathbb P}(R X^{-s/2}).
 \tag{552}
$$
这是先按点平均再积分，未让一个随点变化的标签进入解析估计。

固定 $g\in L$。沿用（242）–（252），其中 $f,J$ 换成 $f_g,J_g$，测度为 $\eta_g=\eta_{f_g}$，$d\gamma=G^2dy$。所有短核 HS 误差由变换保持，包络项由本节首段控制。$F_g$ 上的**上**阈值给 $m_1+\bar m\le C\delta^2 h_g+\mathcal E$，其中 $m_t=\sqrt X U^t f_g/G$，$d=m_3$，仍有（243）的误差。于是 $h_g\le2d$ 的好部分按（244）–（245）给 $J_{\rm an}=\|\mathbf1_Yd\|_{L^2(\gamma)}=O_{\mathbb P}(\delta^{8/5})$，积分至多 $C_{\mathbb P}\delta^{2+(8/5)(2-s)}$ 加严格幂小量。

**下**阈值不能用 $\zeta_g$，它可能为零量级。对任意 $k\in\Gamma$，将 $\zeta_k h_g$ 按（243）的每个真实放置展开。
令 $M_k(y)=(\lambda')^2\operatorname{avg}_t(\sqrt X U^t f_k/G)$，包括全部原子和反向项。若 $kg^{-1}\in L$，左因子 $U^p f_k$ 可换为 $f_g$，因为两者的 $L^2$ 距离为 $O_{\mathbb P}(X^{-1/2})$。否则左因子与 $f_g$ 的内积为 $O_{\mathbb P}(X^{-1/2})$，可整项舍去。两处误差在 $L^1(\eta_g)$ 中均为 $O_{\mathbb P}(X^{-1/2})$，由右因子的 $\sqrt X\langle G,U^t f_k\rangle=O_{\mathbb P}(1)$ 和正性得到。平方短核的 HS 余项乘 $\sqrt X$ 后同阶。故
$$
 \begin{gathered}
 \zeta^\Gamma h_g\le\frac1{|L|}\sum_k \zeta_k h_g
       \le \bar M_g(y)+\mathcal R_g(x,y),\qquad
 \bar M_g=\frac1{|L|}\sum_{kg^{-1}\in L} M_k,\\
 \|\bar M_g\|_{L^1(\gamma)}=O_{\mathbb P}(1),\qquad
 \|\mathcal R_g\|_{L^1(\eta_g)}=O_{\mathbb P}(n X^{-1/2}).
 \end{gathered}\tag{553}
$$
绝对误差可取非负。关键在于右端的主项只平均一个陪集。令 $\epsilon=X^{-1/32}$，删去 $\mathcal R_g>\epsilon$ 并照（250）–（252）删去同样的短核例外。每个 $g$ 所删 $\eta_g$ 质量至多 $O_{\mathbb P}(X^{-3/32})$，其中（251）的 $L^1$ 项付 $X^{-1/8}/\epsilon$。例外对积分的贡献至多 $O_{\mathbb P}(R X^{-3s/64})$，由对 $(u_gh_g)^{1-s}u_g^s$ 作三因子 Hölder 及（551）得到。所有这些常数对 $g$ 一致，无须删去全群例外的并集。

于是 $F_g$ 的余下部分上 $h_g\le C\delta^{-2}(\bar M_g+\epsilon)$。令 $W$ 为其中 $h_g>2d$ 的部分。由（250）–（251），$h_g\le C(L_3+\epsilon)$、$u_g\le C(L_1+\delta^2 L_3+\epsilon)$ 于 $W$。其 $x$ 积分在 $L^2(\gamma)$ 中至多 $C_{\mathbb P}a_0$，这里 $a_0\asymp\ell^{-21/64}$，按（251）先删去 $y$ 坏集。用 $2(1-s)\le1$ 及（553）得
$$
 \int_W u_g h_g^{1-s}d\eta_g
      \le C_{\mathbb P} a_0\delta^{-2(1-s)} .
 \tag{554}
$$
反向混合项交换 $x,y$，原位置平均对称。代回（552）和（61），每项乘 $X^{-1+s/8}$。在 $s_*=4/7$，好、坏两主项同为 $\ell^{-35/128}$。在 $s\le s_*$ 到此点的指数损失至多 $\ell^{C(s_*-s)}$，由 $X^{-(s_*-s)/8}$ 吸收，积分另得 $O(1/\ell)$。先在整个区间积分，再用端片 Markov 及原好事件的总变差转移，得到（548）第二行。没有把随机端值代入仅在固定 $s$ 成立的平均估计。

## 5　真实似然上的早窗口与商得分

取（248）的斜坡 $\varphi$，记 $\Phi=\varphi(\theta^\Gamma)$，令 $B=\{t\ge1/2\}$。由 $t(1-t)\le D_2$，在 $B^c$ 时 $t\le2D_2$，在 $B$ 时 $1-\zeta^\Gamma\le2(D_1+D_2)$，故
$$
 |\Phi-\mathbf1_B|\le C\delta^{-2}(D_1+D_2).
$$
$\pi$ 下右端均值为 $O_{\mathbb P}(R/X^2)$。只对左端这个取值在 $[0,1]$ 的误差用 Hölder 及（50），在全部 $s\le4/7$ 下均值至多 $O_{\mathbb P}((R/X)^{1-s})=o_{\mathbb P}(1)$。还有
$\pi(B)\le 2n\pi(J)$，但要控制早端值需常数更精确。对 $t\ge1/2$ 有 $1\le t+2D_2$，故 $\pi(B)\le n\pi(J)+O_{\mathbb P}(n/X^2)$。在 $J=1$ 上 $1-\zeta^\Gamma\le |L|^{-1}\sum_{l\in L}(1-\zeta_l)$，由（550）同理得到 $\mu_s(J(1-\Phi))=o_{\mathbb P}(1)$。

（50）给 $q$ 与 $\pi(\cdot\mid J=1)$ 的平方 Hellinger 距离 $O_{\mathbb P}(X^{-3/4})$。由此一致于 $s\in[0,4/7]$ 有
$\mu_s(J)=(1+o_{\mathbb P}(1))\pi(J)^{1-s}/A_s$。上界按 Hölder，下界在 $q/\pi_i$ 距一为 $o(1)$ 的 $\pi_i$ 高概率集上积分即可。由（51）和 $\mu_s(B)\le\pi(B)^{1-s}/A_s$，
$$
 p(s)-o_{\mathbb P}(1)
 \le E_{\mu_s}\Phi\le
 (1+o_{\mathbb P}(1)) n^{1-s}
     [p(s)+O_{\mathbb P}(X^{-3/4})]+o_{\mathbb P}(1).
 \tag{555}
$$
因 $p(0)\le e/X$、$\alpha=\Omega_{\mathbb P}(1)$，两根存在。$s_1$ 与 $s_0$ 处的净变化至少 $\alpha/8-o_{\mathbb P}(1)$。在 $[s_0,s_1]$ 有 $1-p\ge3/4$，故（52）同一个 Jensen 估计给 $\partial_s\log(p/(1-p))\ge3\ell/4-O_{\mathbb P}(1)$，积分即得宽度。若要求原区间，另有
$\mu_s(B\cap J^c)\le O_{\mathbb P}(n^{1-s} X^{-3s/4})$，
由 $q(J^c)$ 和（50）得到。故上面声明的附加条件足以使 $D$ 上 $\mu_s(\Phi)=p(s)+o_{\mathbb P}(1)$，这里 $\mu_s(\Phi)$ 表示积分。

最后，对任一可行场，用 $H^\Gamma$ 作为轨道观测的固定读数，有 $|d\theta^\Gamma[v]|^2\le I_z^\Gamma(v,v)$。弱散度配对给
$$
 |\partial_s E_{\mu_s}\Phi|
 \le 2\delta^{-1}\sqrt{\mu_s(E^\Gamma)}
       \left(\int_{E^\Gamma}I_z^\Gamma(v,v)d\mu_s\right)^{1/2}.
$$
左端不读速度，故可逐 $s$ 取下确界。时间 Cauchy 后由 $35/128-2(49/768)=7/48$ 得（548）。在原（253）的可调参数下，用同样论证也保留该稿的任一固定次临界对数增益，所取群规模界无须随参数改变。

**窗口误判对照。** 仅在一个离散似然例子中，令 $\pi$ 在 $X$ 个标签上均匀，每八号一轨。$q$ 的未归一化权为指定号 $1$、同轨另七号各 $e^{-\ell^2}$、其余各 $e^{-\ell^4}$。此时 $s_1\sim\log(7/3)/\ell^2$，$s_c\sim\log7/\ell^2$，两端的指定轨道概率都已趋一。在 $p=\alpha/64$ 时该轨道概率趋 $1/8$。仅凭似然端值不能把早段通量挪回 $D$。[有限复算](verify_sector_quotient.py) 还检验商得分、截断读数及重叠二分。这个例子没有 Wilson 几何和连续散度。

**下一条可证伪目标。** 仍在同一历史和早窗口上，给出原弱散度的可行速度，使商得分 $E[S_m\mid[Z_m]]$ 的积分平方为 $o_{\mathbb P}(T_0\ell^{7/48})$，即会与（548）冲突。在八元群上只需对八种远端代表的**密度加权**得分和作上界。无需同时把条件方差压小。反过来，仅消去非平凡中心字符、或证明固定体积的中心翻号费用很大，都不能完成这个上界。
## 6　进一步只在两端的轨道上解连续性方程

固定八元中心群，或作用由光滑等距变换给出的上述有限群。用 $\mathsf P_\Gamma$ 表示概率测度的群平均。置
$$
 \bar\mu_s=\mathsf P_\Gamma\mu_s,\qquad
 \bar g_s\,\bar\mu_s=\mathsf P_\Gamma(g_s\mu_s)=\partial_s\bar\mu_s .
$$
注意这里先对原始两密度做几何插值，**再**对结果平均。一般不能从群平均后的 $q$ 直接重造这条曲线。定义 $\bar{\mathcal J}_{s,E}^\Gamma$ 为对 $\delta_{\bar\mu_s}V=\bar g_s$ 的所有平方可积向量场取 $\int_E I^\Gamma(V,V)d\bar\mu_s$ 下确界，甚至去掉额外水平和等变限制。则
$$
 \boxed{\begin{aligned}
 \int_{D_0}\bar{\mathcal J}_{s,E^\Gamma}^\Gamma ds
       &=\Omega_{\mathbb P}(T_0\ell^{7/48}),\\
 \bar{\mathcal J}_{s,E^\Gamma}^\Gamma
       &\le \inf_{\delta_{\mu_s}v=g_s}
                    \int_{E^\Gamma} I^\Gamma(v,v)d\mu_s
        \le \mathcal J_s^\Gamma \le \mathcal J_s .
 \end{aligned}}\tag{556}
$$
第一式直接用 $\Phi$。它、$E^\Gamma$ 和商核都在 $z$ 的群作用下不变，所以期望、导数和占用量不变。弱方程在 $\bar\mu_s$ 上仍能用同一试验。第二行取 $V\,d\bar\mu_s=|\Gamma|^{-1}\sum_g g_*(v\,d\mu_s)$，向量推前包含微分 $Dg$。测试光滑标量后即得平均散度方程。由核的不变性 $I^\Gamma_{gz}(Dg\,v,Dg\,v)=I^\Gamma_z(v,v)$，在各点用条件 Jensen 即得第一项比较。其余比较由非负性及（546）给出。也可以在原 $\mu_s$ 下只要求方程对群不变测试成立，仍有相同下界。未假定任一商空间具有无奇点的全局坐标。

于是反证所需的上界还可以再放宽。只需在平均后的真实曲线上处理 $\bar g_s$ 和商观测。平均源是轨道上按 $\mu_s$ 密度加权的原源，既没有取代表元的算术平均，也没有重置中心之间的相对概率。这个门槛仍是必要条件，尚无足够小的构造。
