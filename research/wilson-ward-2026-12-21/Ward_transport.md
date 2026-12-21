# 附录 HT　真实 Wilson 边上的热去相干与分尺度导数预算

本附录使用前稿（434）–（436）和 [HF](../wilson-filling-2026-12-21/Schur_Hessian.md)。$\beta\ge1$，$h=df$ 在乘法标架中写为 $h_e$，$\dot U_e=h_eU_e$，$N=E\sum_e|h_e|^2$。沿路的 $U$ 有序相乘，$R_\pi=\operatorname{Ad}_{U_\pi}$ 将末点颜色搬到起点。$n_e$ 为起点的**未折叠**时间坐标，$E_0$ 是（HF8）的固定内区。常数可以依赖该内区和下文的端点重数界。本文的尺度比较均指格点步数。

核心是两条不同的估计。远距部分直接用（HF8）给出有限格累积预算，不需要先去掉鞍点。近距部分则用（HF5）在稳定支上检验两张共享顶点的方格。全程只重抽真实链路，辅助高斯变量被积分掉后原 Wilson 律完全不变。

## HT.1　单边条件律与辅助变量

取任意一组确定性自由边 $S$，任意两条不在同一基本面上。给定 $S$ 外链路，$S$ 内独立，单边条件密度相对于概率 Haar 为常数乘 $\exp(\beta s_f\cdot U_f)$，其中 $s_f$ 为其余三边决定的六个单位四元数之和，$|s_f|\le6$。即使这些和接近零，也可作如下处理。

在原空间上附加独立标准四维高斯 $G_f$，令 $Z_f=12\beta U_f+\sqrt{12\beta}G_f$。给定外链路和全部 $Z$，条件密度仍然分解，每个因子为

$$
 \text{const.}\ e^{\kappa_f q_f\cdot U_f},\qquad
 \kappa_f q_f=\beta s_f+Z_f,\qquad |q_f|=1 .
 \tag{HT1}
$$

这是展开高斯平方后使用 $|U_f|=1$ 的结果。称 $3\beta\le\kappa_f\le21\beta$ 的边为好边。好坏由上述条件可读。给定原场 $U$ 时，坏边要求 $|G_f|\ge 3\sqrt{\beta/12}$，故各边例外概率至多 $C e^{-c\beta}$，且条件独立。再给定所有坏边的 $U_f$，所余好边仍是乘积律。记最终的条件期望为 $P_S$。令 $k=|S|\ge1$，$\mathcal B$ 为好边少于 $k/2$ 的事件。存在绝对 $\beta_0,c>0$ 使

$$
 \Pr(\mathcal B\mid U)\le 2^k(Ce^{-c'\beta})^{k/2}
 \le e^{-c\beta k}\quad(\beta\ge\beta_0).
 \tag{HT2}
$$

因此即使用任意原场可测的非负权重，坏事件的相对质量也只有此量级。此处没有要求链路总数在 $\beta$ 的多项式范围内。

## HT.2　三球上的两个一致界

设 $\lambda_\kappa(du)\propto e^{\kappa q\cdot u}\,du$，$\kappa\ge1$。有

$$
 \operatorname{Var}_{\lambda_\kappa}(F)
 \le\frac C\kappa E_{\lambda_\kappa}|dF|^2,\qquad
 \left\|E_{\lambda_\kappa}\operatorname{Ad}_{u^{\pm1}}\right\|_{\rm op}
 \le 1-\frac{c}{\kappa}.
 \tag{HT3}
$$

第一式的自足证明如下。记 $z=q\cdot u$，则 $\Delta z=-3z$、$|dz|^2=1-z^2$。对 $F^2\nabla z$ 按加权散度积分，再用 Young 不等式，

$$
 E\left[\left(\tfrac{\kappa}2(1-z^2)-3z\right) F^2\right]
 \le \frac2\kappa E|dF|^2 .
$$

对充分大 $\kappa$，括号在距 $q$ 大于 $5/\sqrt\kappa$ 的区域至少为 3，因为关于 $z$ 为凹函数，在 $-1$ 及 $\cos(5/\sqrt\kappa)$ 两端直接检验即可。球帽内至少为 $-3$。先从 $F$ 减去球帽内的条件均值。在法坐标把球帽放大至固定欧氏球，缩放后的度量和概率密度均与欧氏对应物一致可比，故球帽内的平方积分被 $C/\kappa$ 倍球帽内梯度平方积分控制。代回上式，得到全局方差界。有界 $\kappa$ 时与 Haar 比较即可。

第二式中先左乘 $q^{-1}$，使中心为 1。虚部方向均匀，故均值旋转为标量 $1-\tfrac43 E(1-z^2)$ 乘单位阵。由 $S^3$ 球坐标体元 $\sin^2 r\,dr\,d\Omega$，$r=\arccos z$，配分函数与 $e^\kappa\kappa^{-3/2}$ 可比。这可用 $1-\cos r\asymp r^2$ 及 $r\le1/\sqrt\kappa$ 的球帽验证。半径在 $[1/(2\sqrt\kappa),1/\sqrt\kappa]$ 的环带质量有绝对正下界，故 $E(1-z^2)\ge c/\kappa$。标量下界为 $-1/3$，得结论。右乘固定旋转、取逆均不改变范数。

第一式按独立坐标逐次方差分解。对原场的向量值读数 $F$ 在固定标架中有

$$
 E|F-P_S F|^2\le \frac C\beta E\sum_{g\in S}|d_g F|^2 .
 \tag{HT4}
$$

积分包括辅助变量。这里对保留下来的好边作条件微分时固定 $Z$。$F$ 只依赖原场，故导数就是原链路导数。若 $F=h_e$ 且 $e\notin S$，则 $d_g F=\nabla_g h_e$。若包含自身边，乘法标架与协变导数的差至多为 $C|h_e|$，仅计一次。

## HT.3　时间穿越与累积预算

对每个整数 $L\ge16$，取一组确定性端点对 $(e,f)\in\mathcal P_L$，两端都在 $E_0$，$|n_e-n_f|=L$。每根输出边在这一组的两端合计出现至多 $J$ 次，$J$ 固定。对每对选一条确定性不重边路径 $\pi$ 连接其起点。可以任意绕行，只须下面选取的各穿越边为自由边且各在路径中只出现一次。记

$$
 M_L=\sum_{(e,f)\in\mathcal P_L} E(|h_e|^2+|h_f|^2),\quad
 G_L=\sum_{(e,f)\in\mathcal P_L} E|h_e-R_\pi h_f|^2 .
$$

取 $n_e<n_f$ 的记号。在每个整数 $n_e+3L/8\le j\le n_e+5L/8$ 上选路径穿越 $j$ 到 $j+1$ 的一根时间边。不同时间带的时间边不共面，所得 $S=S_{ef}$ 至少有 $L/8$ 条边。每条边都离两端至少 $3L/8$ 的原时间距离，故 $e,f\notin S$。令

$$
 B_L=\sum_{(e,f)\in\mathcal P_L}\sum_{g\in S_{ef}}
 E\left(\|\nabla_g h_e\|_{\rm HS}^2+\|\nabla_g h_f\|_{\rm HS}^2\right).
$$

则存在绝对 $c,C>0$，对充分大 $\beta$ 有

$$
 \begin{aligned}
 \left|\sum_{(e,f)\in\mathcal P_L}E\langle h_e,R_\pi h_f\rangle\right|
 &\le \tfrac12(e^{-cL/\beta}+e^{-c\beta L})M_L
     +C\sqrt{M_L B_L/\beta},\\
 \sqrt{c\min(L/\beta,1)M_L}
 &\le \sqrt{G_L}+C\sqrt{B_L/\beta}.
 \end{aligned}\tag{HT5}
$$

**证明。** 对每一对单独构造（HT1）的条件期望，把 $h_e,h_f$ 替换成 $P_S h_e,P_S h_f$。两端合计的平方误差由（HT4）界为 $CB_L/\beta$。条件于保留的数据，路径乘积中每条好边独立且仅出现一次，因而期望旋转的范数由（HT3）界为 $e^{-cL/\beta}$，例外事件 $\mathcal B$ 上以 1 代替。即便夹有固定旋转，也可保持乘法次序逐项取期望。由（HT2）及条件 Jensen 不等式，$\mathcal B$ 上替换后向量的平方质量不超过 $e^{-c\beta L}M_L$。对配对误差应用 Cauchy 不等式即第一式。

对差分平方必须在开根之前保留投影范数。记 $a_L=1-e^{-cL/\beta}$。替换后的差分平方在非例外集上的期望至少为
$a_L[(1-e^{-c\beta L})M_L-CB_L/\beta]$，
这是因为替换后两端平方质量的损失恰为条件方差。用 $\sqrt{x+y}\le\sqrt x+\sqrt y$ 并对替换前后的差分取反三角不等式，得第二式。用第一式粗估第二式会损失短距离区间的幂次。

对任意单个 $L$，由（HF8）有 $L^2 B_L\le C J\beta N$。若取全部二幂 $L$，每个输出的输入距离壳 $[3L/8,5L/8]$ 两两不交，故还有

$$
 \boxed{\quad
 \sum_{L=2^j\ge16} L^2
 \left[\sqrt{c\min(L/\beta,1)M_L}-\sqrt{G_L}\right]_+^2
 \le \frac C\beta\sum_{L=2^j\ge16} L^2 B_L
 \le C_{E_0} J N .
 \quad}\tag{HT6}
$$

这里只求有定义的距离，空组计零。若同一端点对上再按与链路无关的概率分布抽路径，上述不等式也成立，$G_L$ 和 $B_L$ 先取路径平均即可。

若 $M_L\ge c_1 N$，$L/\beta^{1/3}\to\infty$，则 $G_L\ge c_2\min(L/\beta,1)M_L$。若更有 $L/\beta\to\infty$，第一式给 $G_L/M_L\to1$。因此，强于热尺度的长程路径相干会要求超出预算的构型导数。对 $L\ll\beta$，每个维持 $G_L=o((L/\beta)M_L)$ 的二幂距离消耗至少 $c L^3 M_L/\beta$ 的（HT6）左侧预算。$m\gg\sqrt\beta\log(2+\beta)$ 足以容纳 $\beta^{1/3}\ll L\ll m$，并不保证容纳 $\beta\ll L\ll m$。

## HT.4　两张小面和所有颜色的同时下界

设 $p_1,p_2$ 是以同一顶点 $x$ 为基点、分别在 $(1,2)$ 和 $(3,4)$ 平面的正向基本方格。各选一根位于对侧的边，使两边不共面且一张面不含另一根选边，例如第一张取 $x+\hat2$ 起的轴 1 边，第二张取 $x+\hat4$ 起的轴 3 边。令

$$
 \ell_x=\min_{|b|=1}\left(
 |(I-\operatorname{Ad}_{P_{p_1}})b|^2+
 |(I-\operatorname{Ad}_{P_{p_2}})b|^2\right).
$$

给定两边外的原链路，$\Pr(\ell_x\le\epsilon^2/\beta)\le C\epsilon^2$，$0<\epsilon\le1$。确实，两面四元数条件独立，密度分别为（HT1）型且浓度至多 $6\beta$（此步不用辅助变量）。此类四元数虚部在任意过原点二维平面上的投影，在中心半径 $1/2$ 的圆盘内具有至多 $C(1+\kappa)$ 的密度。证明时可令这两个坐标为 $y$，其余两坐标是半径 $r=\sqrt{1-|y|^2}$ 的圆。Haar 的 $y$ 为单位圆盘均匀律，余角均匀。若 $q=(q',q'')$ 按同样方式分量，则积分余角后密度至多

$$
 C(1+\kappa)^{3/2}
 \frac{\exp[-\kappa(1-q'\cdot y-|q''|r)]}
 {\sqrt{1+\kappa |q''|r}} .
$$

在此应用中只需要 $|y|\le1/2$ 的密度界。在该区，$|q''|\ge1/4$ 时分母补上半次幂，$|q''|<1/4$ 时指数有固定损失。全圆盘上不要求同样的界。圆周积分的估计由 $1-\cos t\asymp t^2$ 在 $[-\pi,\pi]$ 上直接得到。

写 $p,q$ 为两虚部。由 $|(I-\operatorname{Ad}_P)b|=2|\operatorname{Im}P\times b|$，当 $\epsilon/\sqrt\beta>1/2$ 时只需放大常数。在其余情形若事件发生，较短者到较长者张成的直线距离至多 $\epsilon/\sqrt\beta$。这是把候选 $b$ 与两虚部的夹角正弦分别相加，利用较短者的长度。按两种可能顺序分别固定较长者而不对另一边施加长短条件，再使用上述小圆盘密度，结论即得。因最小值取遍全部颜色，$b$ 本身可以依赖场。

对 $F_e=C_e h_e$ 使用（HF5）的门，$\chi$ 在 $E_0$ 上为一。按先令格子取极限再扩门的次序，

$$
 \frac1\beta\sum_{e\in E_0} E\sum_g |d_g F_e|^2=o(N).
$$

这由（HF5）、门导数有固定界、标架修正及 $D_m\le C\beta N/m^2$ 得到。最后一个界用确定性内区线性过渡代入（HF1）即可。对每根输出以（HT1）–（HT4）重抽所选两边，坏事件用任一坏边的并集界，无坏边时小圆盘论证仍适用，浓度上界改为 $21\beta$。故

$$
 \sum_{e\in E_0} E |F_e|^2\mathbf1_{\{\ell_{x_e}\le\epsilon^2/\beta\}}
 \le C\epsilon^2\sum_{e\in E_0} E|F_e|^2+o(N).
 \tag{HT7}
$$

误差来自以条件均值代替 $F_e$，在两次极限后除以 $N$ 消失。特别地，若左面所用内区的稳定门质量 $\sum E|F_e|^2\ge c_1 N$，取充分小的固定 $\epsilon$，得 $\sum E\ell_{x_e}|h_e|^2\ge c_2 N/\beta$。沿两张方格对原场的物理差分望远镜求和。每个相邻配对被计有界次，得到

$$
 \sum_{x,i,j} E|h_{x,i}-\operatorname{Ad}_{U_{x,j}}h_{x+\hat j,i}|^2
 \ge c_3 N/\beta .
 \tag{HT8}
$$

这里左边仅需加宽两格的内区，$i$ 是输出方向，$j$ 是物理平移方向，求和包括时间方向。若原输出限于空间根，可相应只取空间 $i$。被排除的是误差比 $\beta^{-1/2}$ 更小的平均近似平行。

## HT.5　依赖场的选路要付多少代价

允许每个尺度的候选路径有限，路径权 $p_\pi(U)\ge0$ 可依赖原场，逐构型每个端点的入射权和至多 $J$。假定 $\sqrt{p_\pi}$ 有所用的平方可积弱导数。把（HT5）的 $M_L,G_L,B_L$ 和左侧第一行配对都改为在期望内乘 $p_\pi$ 后逐路径求和，记 $M_L^p,G_L^p,B_L^p$ 和相应的配对。定义

$$
 I_L=\sum_{\pi:e\to f} E\left[(|h_e|^2+|h_f|^2)
                  \sum_{g\in S_\pi}|d_g\sqrt{p_\pi}|^2\right].
$$

在（HT5）证明中对每条路径单独替换两个向量为 $\sqrt{p_\pi}h_e,\sqrt{p_\pi}h_f$。由乘积法则，$B_L$ 换为 $2(B_L^p+I_L)$ 即可。距离壳求和在每个构型上先用入射权和界，于是

$$
 \boxed{\quad
 \sum_{L=2^j\ge16}L^2
 [\sqrt{c\min(L/\beta,1)M_L^p}-\sqrt{G_L^p}]_+^2
 \le C_{E_0} J N+\frac C\beta\sum_L L^2 I_L .
 \quad}\tag{HT9}
$$

这里右侧第二项与左侧取同一组距离。特别地，在 $M_L^p\ge c_1 N$、$L\gg\beta^{1/3}$ 的单尺度上，若 $G_L^p=o(\min(L/\beta,1)M_L^p)$，则选路本身必须支付 $I_L\ge c_2\min(L,\beta)M_L^p$。这是对构型导数的另一项检验，不需要 $p_\pi$ 与 $U$ 独立。

**可直接排除的一类自适应相干。** 再采用本轮前稿（460）的全格条件，特别是三个空间周期全部趋于无穷、$\log P=O(\beta)$、（V3）、（V11）及 $D_m\ge\delta d_m$。只考虑在固定内区同一条臂上单调穿越 $L$ 个原时间带的路径，每一步在这一个带内，沿空间至多走固定步数，恰好一次跨带。假设

$$
 p_\pi(U)=a_\pi\prod_{j=1}^{L} k_{\pi,j}(U),
 \qquad a_\pi\ge0 .
$$

$a_\pi$ 确定，$k_{\pi,j}$ 来自固定有限个严格正、光滑、规范不变的链路标量模板，每个只读该步固定邻域。保持逐端点权和界。双随机局部马氏转移的乘积是一个例子。则 $L\gg\beta^{1/3}$ 且 $M_L^p\ge c_1N$ 时仍有

$$
 G_L^p\ge c_2\min(L/\beta,1)M_L^p,\qquad
 G_L^p/M_L^p\longrightarrow 1\quad(L/\beta\to\infty).
 \tag{HT10}
$$

证明先说明任意这类路径经过的增长区间中，坏邻域只占小比例。固定 $\eta>0$，某步的预定固定盒中存在 $w(P_p)\ge\eta$ 就称其为坏步。由（458）取充分大的固定半径 $r(\eta)$，坏步迫使以该步起点为中心的 $g_{B_r}>\eta/2$。确实，若 $g_{B_r}\le\eta/2$，则在含该固定盒的固定内半径上用（458）使总作用严格小于 $\eta$。所有这些盒最终均嵌入无周期的原格并远离端片。

若任一连续 $l$ 步路径段上坏步比例至少为固定 $\xi>0$，便可按时间间隔抽出 $q\ge c_{r,\xi}l$ 个作用涉及的面互不相交的边盒。给定各盒并集外的数据，这些盒条件独立。用（460）证明的条件尾界，所有 $q$ 个 $g_{B_r}\ge\eta/4$ 的联合概率至多 $(C_{r,\eta} e^{-c_\eta\beta})^q$。把在 $\eta/4$ 至 $\eta/2$ 之间升到一的截断逐盒相乘，梯度平方至多 $C_{r,\eta}q^2$，且仅在上述联合事件内可能非零。用（460）的标量分部估计，记 $\mathcal A_l$ 为整个内区某段长 $l$ 的许可路径出现该比例的坏步，则

$$
 \frac{E[\mathbf1_{\mathcal A_l}|h|^2]}{N}
 \le C_{r,\eta}\,\beta^4 P^{15}(1+l^2) C_0^l
        (C_{r,\eta} e^{-c_\eta\beta})^{c_{r,\xi}l}=o(1)
 \qquad(l\to\infty).
$$

这里 $|h|^2$ 为所有输出槽的平方和。给定单段及指定的盒集，分部后以 $N\ge c m^2 D_m/\beta$ 作分母给 $P^{14}$，起点与几何路径段及抽盒选择数至多 $CP C_0^l$。路径段只按其几何步计数，模板的重复不必另付。常数 $C_0$ 与 $l$ 无关。因 $\log P=O(\beta)$，任意发散的 $l$ 已足够。

每个模板在局部平坦盒上可变规到全一。全局共轭不变性使标量在此处的一阶导数为零，因为每个输入槽在伴随表示中都没有非零的不变线性泛函。故由紧致性，$|d\log k|^2\le\omega(\eta)$ 在好步成立，其中 $\omega(\eta)\to0$，在坏步则有统一常数界。选 $S_\pi$ 为中间距离壳内连续 $l\asymp L$ 个时间带的穿越边。当 $L/\beta$ 有界时，每个输入边只影响固定数目的模板，故在 $\mathcal A_l^c$ 上

$$
 \sum_{g\in S_\pi}|d_g\sqrt{p_\pi}|^2
 \le C p_\pi\,[l(\omega(\eta)+\xi)+1] .
$$

末项允许路径段两端的固定数目附加步。例外集上用 $C p_\pi l$。逐端点求和，先取格子极限，再令 $\xi,\eta$ 趋零，得 $I_L=o(L N)$。代入（HT5）的第二式即得（HT10）的第一项。

当 $L/\beta\to\infty$，固定 $A>0$，只选中间 $l=\lceil A\beta\rceil$ 个时间带的穿越边。此时上式用相同的 $\mathcal A_l$ 给出 $I_L=o(\beta N)$，而（HF8）仍有 $B_L^p\le C J\beta N/L^2$。按（HT5）的第一式，收缩因子换为 $e^{-c l/\beta}$，坏事件界换为 $e^{-c\beta l}$。先取格子极限，再令 $A\to\infty$，得第二项。两个情形按子列合并即可。

## HT.6　剩余缺口

（HT9）允许自适应正权，但若权依赖响应标记的奇异比值，或其对数导数不一致有界，则（HT10）的证明未必适用。尤其不能把带符号的算子多项式逐路取绝对值后直接套用端点重数界。对 $L\ll\beta$，热去相干要求的差分仍可趋零。（HT8）亦允许固定邻域极限完全平坦。若要直接与（433）冲突，仍须在同一响应权下，从源外方程推出某批增长距离的过强平行，或把（HT9）转化成对真实算子传播的上界。
