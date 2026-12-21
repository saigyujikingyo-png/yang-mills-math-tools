# 附录 SD　竞争面的角宽、Cartan 得分与满秩 Fisher 峰

**PROVED-DRAFT / CONDITIONAL，固定空间。** 用 [正文](Wilson_Sector_20261221.md) 的（533）、（535）及 [FO1–2](../wilson-feedback-2026-12-21/Feedback_odd.md)、[FA1–2](../wilson-feedback-2026-12-21/Feedback_cartan.md)。先给只用固定角排除的度数结论。再从 Wilson 核证明一个单侧二阶估计，确定峰的高度和位置。

## SD.1　观测与结论

记 $h=\beta^{-1/2}$，$L_*=\min(\sqrt\beta,m\beta^{-1/3})$，取（FO1）时间窗，$j=j_0$ 如（FO8）。本节 $h$ 只作尺度。固定单位色 $n$，同端平坦片为
$$
 B(\theta)_{x,i}=\exp(n\theta_i/N_i),\qquad
 \theta\in[0,\pi]^3,\qquad t_i=\theta_i-\pi/2,\qquad d_i=|t_i|.
$$
速度 $u\in\mathbb R^3$ 表示**两端一起**取 $v_{L,x,i}=v_{R,x,i}=n u_i/N_i$，故 $|v|^2=2V_s\sum_i u_i^2/N_i^2$。定义 $\mathcal I(\theta)$ 为这个参数下真实 $\mathcal S_m^*\mathcal S_m$ 的拉回，$u^\top\mathcal I u=d_m(v)$。标签 $s\in\{\pm1\}^3$ 中 $+$ 对应角 $0$，$-$ 对应 $\pi$。取相同固定小半径的轨道管 $U_s$，
$$
 w_s=1_{U_s}\phi,\quad
 F_s=\lambda^{-j}(T^jw_s)(B(\theta))>0,\quad
 f_s=h\log F_s,\quad p_s=F_s^2/\sum_r F_r^2 .
$$
这与 FO 中的 $p_s$ 相同。规范平均可并到 $w_s$ 上，故只需未平均的 $T$。由（FO2）和有限维极化，
$$
 \begin{aligned}
 \mathcal I&=\mathcal I_p+O(e^{-cL_*}),\\
 \mathcal I_p&=\sum_s p_s\,d\log p_s\otimes d\log p_s
       =4h^{-2}\operatorname{Cov}_p(\nabla f_s).
 \end{aligned}\tag{SD1}
$$
误差按算子范数理解。平方出现于同端权，因而前系数是 $4$。坐标反射、截缝翻号和单端变规给
$$
 F_s(\theta_1,\ldots,\pi-\theta_i,\ldots)=F_{s^i}(\theta),
 \tag{SD2}
$$
$s^i$ 只翻第 $i$ 号。确实空间反射把对应整圈取逆，随后截缝翻号。管和首函数分别随标签等变及不变。特别在 $\theta_*=(\pi/2,\pi/2,\pi/2)$ 恰有 $p_s=1/8$。

记 $s^0_i$ 为最近中心号，即 $s_i^0 t_i\le0$，相等时任选。由下文得到如下定量结论。常数允许依赖固定格型、时间内区、固定管，以及注明的固定参数。

* **竞争区。** 充分小的固定管可选到使
$$
 C^{-1}e^{-C\Delta_s/h}\le p_s\le C e^{-c\Delta_s/h},
 \qquad \Delta_s=\sum_{i:s_i\ne s^0_i}d_i .
 \tag{SD3}
$$
* **真实得分。** 在全盒有
$$
 \operatorname{tr}\mathcal I\le C\beta\sum_i e^{-c d_i/h}+Ce^{-cL_*}.
 \tag{SD4}
$$
对任一非空坐标子集 $J\subset\{1,2,3\}$ 及固定 $K<\infty$，
$$
 \boxed{\quad
 \max_{i\in J}d_i\le Kh
 \ \Longrightarrow\
 c_K\beta I_J\preceq \mathcal I_{JJ}(\theta)\preceq C\beta I_J .
 \quad}\tag{SD5}
$$
这里是主子块，其他角完全任意。三面交点有三个独立的 $\Theta(\beta)$ 特征值，连同（FA2）也给出原端片 Fisher 的前三个本征值量级。在该角点（SD2）使 $\mathcal I_p$ 精确对角。真实矩阵也因原桥的相同等距对称而精确对角。对单个竞争面，主子块下界不排除其他方向也有得分。
* **权重。** 以普通角度 Lebesgue 测度计，
$$
 \int_{[0,\pi]^3}\operatorname{tr}\mathcal I\,d\theta\asymp\sqrt\beta .
 \tag{SD6}
$$
$\operatorname{tr}\mathcal I$ 达到某一充分小固定正倍 $\beta$ 的集合体积为 $\Theta(h)$。三轴都在 $Kh$ 内的盒子体积为 $(2Kh)^3$，其中满秩下界一致。此处没有断言所有满秩峰都落在该盒内，也没有将角度测度认作原物理抽样权。

## SD.2　仅靠固定角排除的积分结论

令 $b_i=\sum_s s_i p_s$，$b=(b_1,b_2,b_3)$。先只用（535）。在任意固定 $0<a\le\pi/2$ 的盒 $C_a=\{\max_i d_i\le a\}$ 上，$t_i=-a$ 面有 $b_i=1-o(1)$，$t_i=a$ 面有 $b_i=-1+o(1)$，对另两角一致。对任一固定 $0<\eta<1$，在目标 $[-1+\eta,1-\eta]^3$ 上，$b$ 与 $-t/a$ 的直线同伦边界避开目标，度数为 $-1$。故
$$
 \liminf\int_{C_a}|\det Db|\,d\theta\ge8.
$$
也可在目标内部取 $0\le\omega\le1$ 光滑紧支，积分三形式 $\omega(b)\,db_1\wedge db_2\wedge db_3$。直线同伦侧面没有贡献，故其积分等于 $-\int\omega$。逐次逼近目标即可，无需控制重数。

在标签 $L^2(p)$ 中，将三个去均值得分向量和三个去均值符号向量各取外积再作 Cauchy，得到
$$
 |\det Db|\le\sqrt{\det\mathcal I_p}\sqrt{\det\operatorname{Cov}_p(s)}
                  \le\sqrt{\det\mathcal I_p}.
$$
最后用各坐标方差至多一。由（FO7）各矩阵至多 $C\beta^2$，故（SD1）将根行列式积分的误差压为 $o(1)$，即
$$
 \boxed{\qquad\liminf\int_{C_a}\sqrt{\det\mathcal I}\,d\theta\ge8.\qquad}
 \tag{SD7}
$$
固定另两角时，$|\partial_i b_i|\le\sqrt{1-b_i^2}\sqrt{(\mathcal I_p)_{ii}}$，由 $\arcsin b_i$ 及（SD1）可得
$$
 \liminf\inf_{\theta_{\ne i}}\int_{-a}^a\sqrt{\mathcal I_{ii}}\,dt_i\ge\pi .
 \tag{SD8}
$$
两式不保证角点本身的下界。单靠对称性确实不够，例如独立号的概率正比于 $\exp(-\sum_i s_it_i^3/h)$ 在折叠盒中有（SD2）和固定距离的错号抑制，但中点三方向导数全零。若还要求整角周期和中心反射，可将 $-t_i^3$ 换为 $\cos^3\theta_i$。


## SD.3　平坦角变分只需支付前 $\lceil1/h\rceil$ 步

以下用（533）的统一结论
$$
 f_s(\theta)=-D_s(\theta)+o(1).
 \tag{SD9}
$$
$D_s$ 是到中心轨道 $s$ 的平坦加权距离，即（526）的 $d_a$，其中 $a_i=(1-s_i)\pi/2$，下文 $g=G$ 取（526）的度量，$V_s$ 为空间体积。若只保留任意小固定误差版，先以误差 $1$ 固定（SD10）的共同常数，再于（SD13）取定步长后，选取固定小管使 $\limsup\sup_{s,\theta}|f_s+D_s|$ 足够小。设 $\mathcal K$ 是与全部中心角保持正距离的任一紧集，可跨越折叠面，按原角略作延拓。在其上有
$$
 \boxed{\qquad |\nabla f_s|\le C,\qquad \nabla^2 f_s\succeq-CI .\qquad}
 \tag{SD10}
$$
常数不需要各 $F_s$ 在多项式尺度有正下界。证明只需 $F_s\ge e^{-C/h}$，此界由（SD9）及有界直径给出，常数可对充分小的固定管相同，充分大温度参数的起点可依赖管。

**角场。** 在常值非中心平坦片附近，平坦片集是光滑子流形，磁作用 $A$ 在其法向上非退化。可由 [WT5](../wilson-ward-2026-12-21/Ward_toron.md) 直接核对。零频中性色有三维核，其他各频色有一维核，核共 $3V_s+2$ 维。顶点规范轨道维数 $3V_s-1$，因为至少一条整圈非中心，稳定子为一维。三条常值 Cartan 角速度与轨道正交，格上沿每轴求差相消。以轨道局部截面和三角参数得到嵌入的 $3V_s+2$ 维平坦片。由正块的隐函数定理，法向驻点图唯一，故局部零集恰为该片，且 $A\ge c\,\operatorname{dist}(\cdot,\{A=0\})^2$。

对任意单位 $u\in\mathbb R^3$，选片空间光滑向量场 $X$，在上述图中沿角参数 $u$ 平移，切于平坦集。将场在法坐标中光滑延拓，乘上小图内的光滑帽，帽在所用小邻域恒一。它的流 $\Phi_t$ 在此满足 $\Phi_t(B(\theta))=B(\theta+tu)$。场可由三基场线性组合得到。有限覆盖使所需各阶界统一。由于 $A=dA=0$ 于平坦片且流保持平坦片，$XA,X^2A$ 和它们的一阶微分都在片上消失。Taylor 及法向正性给
$$
 |XA|+|X^2A|\le C A
$$
于整个片空间，支撑以外左侧为零。此处只在非中心区使用光滑正块。

**插值。** 写 $q=\lceil1/h\rceil<j$，$g=\lambda^{-(j-q)}T^{j-q}w_s$。有 $g\ge0,\ \|g\|_2\le1$。令 $x_0=B(\theta)$，$E(x,y)=\sum_e(1-\Re x_e y_e^{-1})$ 是积嵌入的平方弦距之半。前 $q$ 步积分的总代价记为
$$
 H=\beta\sum_{k=1}^q\left[E(x_{k-1},x_k)+\tfrac12 A(x_{k-1})+\tfrac12 A(x_k)\right].
$$
用概率积分 $\mathbb E_s$，密度正比于 $e^{-H} g(x_q)$，测度为各中间片及 $x_q$ 的概率 Haar。直接降低前段精度至 $\beta/2$ 得
$$
 \mathbb E_s e^{H/2}
 =\frac{\lambda^{-q}(z_{\beta/2}/z_\beta)^q
            (T_{\beta/2}^{q} g)(x_0)}{F_s}
 \le e^{C/h}.
 \tag{SD11}
$$
$z$ 取 [WT3](../wilson-ward-2026-12-21/Ward_toron.md) 的整片归一化。比值有界，$T_{\beta/2}$ 的一步行 $L^2$ 范数至多多项式，其余步为收缩，$\lambda$ 有固定正下界。故 $\mathbb E_s H\le C/h$。这里只改动前段积分来估尾，$g$ 仍为原温度的同一末段。

计算 $F_s(\theta+tu)$ 时，在片空间积分作可逆变量代换
$$
 x_k\longmapsto\Phi_{(1-k/q)t}(x_k),\qquad 0\le k\le q .
$$
起点随角移动，末点恒定，不微分 $g$。令 $Y_t$ 表示变换后的负代价加所有中间 Haar 的对数 Jacobian。对流的弦坐标在 $t=0$ 求一阶、二阶导数，邻点差分别至多 $C(|x_{k-1}-x_k|+q^{-1})$，因为速度及加速度光滑且相邻时间系数差为 $q^{-1}$。由平方弦距的乘积公式和磁项估计，
$$
 |Y'_0|+|Y''_0|\le C(H+\beta/q+q).
$$
Jacobian 每步两阶对数导数有界。有限格上可微分积分，从而
$$
 \partial_u f_s=h\mathbb E_sY'_0,\qquad
 \partial_u^2 f_s=h\big(\mathbb E_sY''_0+\operatorname{Var}_s Y'_0\big).
$$
使用（SD11）和方差非负得到（SD10）。若让起点单独移动，电面变化不能得到这里的 $\beta/q$。若忽略磁项或者让插值离开平坦集，一般也不能得到（SD10）。

## SD.4　每个扇区在自己的竞争面上都要横穿

加权长度在未折叠角环面上为
$$
 \int a(\theta)|\dot\theta|_g\,dt,\quad
 |\xi|_g^2=V_s\sum_i \xi_i^2/N_i^2,\qquad
 a=\sqrt{2\log(r_0/R(B(\theta)))} .
$$
$R$ 为 WT5 的局部振子首值。$a$ 连续，只在八个中心为零，在其余各处光滑严格正。它关于每一中面 $\theta_i=\pi/2\bmod\pi$ 反射对称，由（WT5）即得。折叠到 $[0,\pi]^3$ 保持绝对速度及权，端点中心不变，故对中心的距离也可直接在该环面上求。允许路径通过别的中心。

固定 $s,i$。在 $\theta_i=\pi/2$ 且该角盒其余分量任意时，从 $\theta$ 到 $s$ 的**每条**极短线的初速度都满足 $s_i\dot\theta_i<0$，初段用加权弧长。说明如下。

1. 带权距离给出原紧拓扑。除中心外局部度量正定，出入任一中心的固定小球必须越过权有正下界的环带。用近极小路径按加权弧长参数化，紧性给极短线。非中心处连续短弧为通常光滑度量的极短弧。
2. 若初速相切，中面反射固定初值和速度，测地线唯一性使其保持在该面上。中面与零权集合有正距离，不能到达目标。
3. 若初速进错一侧，为到达 $s$ 必须返回该面或同轴对面的另一不动面。将起点至第一次返回之间的弧段按 $\theta_i\mapsto\pi-\theta_i$ 反射，两个端点都不变，长度也不变。返回点不可能相切，否则逆向唯一性将迫使此前整段都在面内。因而反射产生非零折角，与该处光滑正度量的局部最短性矛盾。

由紧性有一致的横向下界，且可延拓到充分窄的固定带。确实收敛起点所出的极短线可取一致收敛子列，初段在非奇异区取同一小正长度，初速的极限由光滑测地线方程给出。对足够小的 $r>0$，令 $y$ 为该极短线上距始点 $x$ 加权长度 $r$ 的点。在 $x$ 附近有上接触函数
$$
 D_s(z)\le d_g^a(z,y)+D_s(y),\qquad
 D_s(x)=d_g^a(x,y)+D_s(y).
$$
$d_g^a$ 为带权距离。选取统一正常邻域后，右侧局部光滑且二阶导一致有界。其在 $x$ 的梯度是初始单位切向量的负度量对偶，可通过第一变分得到。故对某固定 $\eta,b>0$，若 $|t_i|\le2\eta$，取 $x=\theta+\tau s_i e_i$，对上式在 $x$ 沿 $-\tau s_i e_i$ 展开，即得
$$
 D_s(\theta+\tau s_i e_i)\ge D_s(\theta)+b\tau-C\tau^2,\qquad 0<\tau<\eta .
 \tag{SD12}
$$
这里把接触点放在**移位后**，故使用的是距离增量的下界。$r,\eta,b$ 可对所有 $i,s$ 一致选定。

在（SD10）沿同一方向用半凸下界，再用（SD9）、（SD12）给差商上界。先选充分小固定 $\tau$ 再令 $\beta$ 大，即得
$$
 \boxed{\qquad
 -C\le s_i\partial_i f_s(\theta)\le-c<0
 \qquad (d_i\le\eta).
 \qquad}\tag{SD13}
$$
此论证容许多条极短线，未要求 $D_s$ 可微，也没有直接对渐近等式的误差求导。

## SD.5　由斜率回到原桥

若 $d_i\le\eta$ 且 $s_i$ 取错号，由（SD2）、（SD13）从中面向该点积分，得
$$
 e^{-C d_i/h}\le p_s/p_{s^i}\le e^{-c d_i/h}.
 \tag{SD14}
$$
两端在中面相等。若所有错号都在窄带内，可以任意次序依次纠正，各次（SD14）对其他角一致。若某错号在带外，（535）给 $p_s\le Ce^{-c_\eta/h}$，而（SD9）和有限直径给 $p_s\ge e^{-C/h}$。此时 $\eta\le\Delta_s\le3\pi/2$。所有标签概率和为一，带外错误总质量指数小，其余标签各不超过 $p_{s^0}$，故 $p_{s^0}\ge c>0$。这证明（SD3）。

在中心角固定小邻域以外，（SD10）给全部梯度有界。以 $\nabla f_{s^0}$ 作参考，协方差的迹不超过 $C\sum_{s\ne s^0}p_s$。在中心角固定小邻域，用（FO7）的多项式界和（535）的指数小概率，或直接用（FO3）。于是（SD1）给（SD4）。

设单位向量 $u$ 支撑于 $J$，且 $\max_{i\in J}d_i\le Kh$。取两个标签，在 $J^c$ 上都取最近号，在 $J$ 上分别取 $s_i=\operatorname{sgn}(u_i)$ 及全部相反的号，零分量任选。二者概率由（SD3）均至少为 $c_K$。由（SD13），两个 $u\cdot\nabla f_s$ 分别至多 $-c\|u\|_1$ 和至少 $c\|u\|_1$。用方差的双样本公式即得（SD5）。单轴时同理还有
$$
 \mathcal I_{ii}\ge c\beta e^{-C d_i/h}-Ce^{-cL_*}
 \qquad (d_i\le\eta).
$$
远离竞争面时此下界可能已无信息。由（SD4）积分给出（SD6）的上界，由任一单面宽 $h$ 的带给出下界。

## SD.6　不同秩的峰在角盒中各有多大

仅凭（SD4）不能排除沿一张面出现很多满秩峰。对此再用一次（SD10），但这次先把所有扇区放在同一个对数和中。对 $J\subset\{1,2,3\}$，$r=|J|\ge1$，任意固定其他角，有
$$
 \boxed{\qquad
 \int_{[0,\pi]^J}\det\mathcal I_{JJ}\,d\theta_J
             \asymp h^{-r} .
 \qquad}\tag{SD15}
$$
两个比较常数对其他角一致。因而若 $\lambda_r^\downarrow$ 表示第 $r$ 大特征值，对某个 $c_0>0$ 及任一固定 $0<\gamma<c_0$，
$$
 \boxed{\qquad
 \big|\{\theta\in[0,\pi]^3:\lambda_r^\downarrow(\mathcal I(\theta))
                   \ge\gamma\beta\}\big|
 \asymp h^r=\beta^{-r/2},\qquad r=1,2,3 .
 \qquad}\tag{SD16}
$$
同一数量级适用于给定 $J$ 的 $\lambda_{\min}(\mathcal I_{JJ})$ 的阈值集。常数可依赖 $\gamma$。

证明取与中心角保持小固定距离的有限批开方盒，覆盖（FO3）已处理的中心小邻域以外区域。可按未折叠坐标取盒，再与 $[0,\pi]^3$ 相交。对每个盒置
$$
 G_*(\theta)=\tfrac h2\log\sum_s e^{2f_s(\theta)/h}
                         +\tfrac{C+1}2|\theta|^2 .
$$
$C$ 取（SD10）的下曲率常数。直接微分得 $|\nabla G_*|\le C'$ 且
$$
 \nabla^2G_*=(C+1)I+\sum_s p_s\nabla^2 f_s
                  +2h^{-1}\operatorname{Cov}_p(\nabla f_s)
 \succeq I+\tfrac h2\mathcal I_p .
$$
在固定其余角的凸切片上，$\nabla_J G_*$ 强单调，故单射。其像在固定半径球内。以此映射换元，得
$$
 (h/2)^r\int\det(\mathcal I_p)_{JJ}
 \le\int\det(\partial_J^2 G_*)\le C_r .
$$
在有限盒求和并用（FO3）、（SD1）替换成真实 Fisher。行列式误差至多多项式乘 $e^{-cL_*}$。另一方向在 $J$ 中每角取 $d_i\le h$ 用（SD5）并积分，得到（SD15）。将 $r$ 阶主子式相加得到特征值的第 $r$ 个基本对称多项式，它至少为 $(\lambda_r^\downarrow)^r$。阈值以上积分给（SD16）的上界。下界仍取 $K=1$ 的带交，由主子块的极小极大原理即可。该证明还允许以密度上下有固定正界的角权替换 Lebesgue 测度。

依（FA1–2）在每一角上嵌回整个端片，几何缩放常数只依固定格型。端速度正交余量的得分范数指数小，所以原端片 Fisher 的前三个有序特征值具有相同阈值体积阶，第四个及以后指数小。整个结论仍局限于同端平坦片，不涵盖不同两端、增长空间或一般抽根权。

## SD.7　与标量超低谱的衔接

在（SD5）的角带内，对 $\operatorname{supp}u\subset J$ 的任一非零 $u$（允许逐格选择），真实 $d_m\asymp\beta |u|^2$，故满足（V3）所用的数值下界。若使用（435）的短臂源并保留（V11），[FO12](../wilson-feedback-2026-12-21/Feedback_odd.md) 直接给
$$
 Q_\tau\!\left(1_{(0,e^{-c_*\sqrt\beta}]}(L_{\rm sc})G_b(v)\right)
 \ge(1-Ce^{-cL_*})d_m(v)\ge c_K\beta|u|^2 .
$$
三面相交时左侧作为 $u$ 的二次型秩至少三。因此这里的真实可分辨性同时给出指定源在极低构型频率上的质量。未由此确定角带在其他后验下的概率，也未证明 $Q_\tau(G_b)\le K_*d_m$ 或 $D_m\ge\delta d_m$。


## SD.8　单轴的精确峰形

再取另外两角均为中心角 $0$ 或 $\pi$。这节使用（SD9）的 $o(1)$ 版。以 $s^+,s^-$ 表示另两号正确、第 $i$ 号分别为正负的两标签。写 $w=\theta_i$，
$$
 a_i(w)=\sqrt{2G_{ii}V(we_i)},\qquad
 \kappa_i=a_i(\pi/2)>0 ,
$$
这里 $V(\cdot),G_{ii}$ 为（526）的势和角度量。令 $w=\pi/2+hz$，则在任意紧的 $z$ 区间上一致有
$$
 \boxed{\begin{aligned}
 p_{s^+}&\longrightarrow(1+e^{4\kappa_i z})^{-1},\\
 h^2\mathcal I_{ii}&\longrightarrow
      4\kappa_i^2\operatorname{sech}^2(2\kappa_i z).
 \end{aligned}}\tag{SD17}
$$
此外
$$
 \lim h\int_0^\pi\mathcal I_{ii}\,dw=4\kappa_i,\qquad
 \lim\int_0^\pi\sqrt{\mathcal I_{ii}}\,dw=\pi .
 \tag{SD18}
$$

证明沿正文（536）的投影校准，任何连接曲线的费用至少是第 $i$ 轴投影的费用，直轴曲线取等。各角分别有 $\pi$ 周期的势且关于中点对称，所以
$$
 D_{s^+}(w)=\int_0^w a_i(r)\,dr,\qquad
 D_{s^-}(w)=\int_w^\pi a_i(r)\,dr .
$$
在中点的小固定闭区间上，两距离沿该轴均光滑。由（SD10），$\partial_i f_s$ 夹在左右固定步长差商加减半凸误差之间。先由（SD9）取温度极限，再缩小步长，故该轴导数一致趋于 $-\partial_i D_s$。从（SD2）给出的等权点积分可得
$$
 \log(p_{s^+}/p_{s^-})
 =\frac2h\int_{\pi/2}^{\pi/2+hz}
       (\partial_i f_{s^+}-\partial_i f_{s^-})\,dw
 \longrightarrow -4\kappa_i z .
$$
其余标签的质量指数小。由（SD1）得（SD17）。换元后，将 $h^2\mathcal I_{ii}$ 在 $z$ 区间外延零。（SD4）给出可积的 $Ce^{-c|z|}$ 上界加至多 $Ce^{-cL_*}$ 的常数余项，后者连同其平方根在长 $\pi/h$ 的区间上积分仍为 $o(1)$。分别对峰及其平方根积分即得（SD18）。此结论也说明（SD8）的常数不可再普遍提高。扇区权在紧 $z$ 区间内有非退化极限，故（FO9）后的真实同标签概率也有同一极限。

**代数复算。** [verify_sector_degree.py](verify_sector_degree.py) 在耦合八标签模型核对（SD1）、（SD2）、（SD7）的点态行列式界和（SD15）中的对数和 Hessian 恒等式。另用独立号模型对照积分尺度。未对真实 Wilson 桥采样，数值只核对归一化与有限维代数。
