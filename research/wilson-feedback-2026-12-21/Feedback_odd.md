# 附录 FO　固定空间任意同端平坦桥的远端得分

**CONDITIONAL / PROVED-DRAFT。** 使用 [FT](Feedback_toron.md) 的（FT1）、（FT2）、（FT6）和 [WT](../wilson-ward-2026-12-21/Ward_toron.md) 的（WT3）、（WT7）–（WT9）。各中心字符分别保留一个首态，允许字符之间的首值差指数小。本附录不依赖时间桥上构型生成元的谱隙。

## FO.1　设定与结论

固定三个空间周期 $N_i\ge4$，$n=3m$。两端为同一平坦片 $B$，允许随温度变化。若两端规范等价，先将两速度一起拉回同一代表。速度 $v=(v_L,v_R)$ 取端片积度量，未要求速度切于平坦片集合。令
$$
 \beta\to\infty,\qquad m/(\sqrt\beta\log(2+\beta))\to\infty,
 \qquad \log m=o(\sqrt\beta),\qquad
 L=\min(\sqrt\beta,m\beta^{-1/3}).
 \tag{FO1}
$$
因此任意固定多项式 $(m\beta)^C$ 均可吸收到 $e^{cL}$ 中，$c>0$ 任意固定。以下 $O_\star(1)$ 表示 $O(e^{-cL})$，常数可依固定空间格型及固定内区。设 $S_t$ 是给定 $x_t,x_{n-t}$ 两张空间片后的端点得分，$S_m$ 如（435）。当 $t>b+1$ 时也有 $S_t=E[G_b\mid x_t,x_{n-t}]$，因为修正散度只读更外侧的输出。以下 $0<\rho<1/2$ 固定，$\rho m\le t\le(3/2-\rho)m$。

取八个中心轨道 $\mathscr Z_s$ 的不交固定小邻域 $U_s$，按截缝翻号相互置换。可取光滑规范不变帽 $\zeta_s$，在其更小的固定邻域恒一，支撑紧含于 $U_s$，且 $0\le\zeta_s\le1$。存在与 $t$ 无关的实数 $l_s$ 与概率 $p_s$，使 $\sum_s p_sl_s=0$，$\max_s|l_s|\le C\beta|v|$。写 $J(x)=\sum_s l_s\zeta_s(x)$。则
$$
 \boxed{\begin{aligned}
 \|S_t-J(x_t)\|_{L^2(\rho_{\rm br})}
 +\|d[J(x_t)]\|_{L^2(\rho_{\rm br})}
    &\le O_\star(1)|v|,\\
 \|J\|_\infty+\|dJ\|_\infty&\le C\beta|v|,\\
 d_m&=\sum_s p_s l_s^2+O_\star(1)|v|^2 .
 \end{aligned}}\tag{FO2}
$$
$\rho_{\rm br}$ 为原桥后验，$d$ 为全构型微分。第一行允许将 $x_t$ 换为 $x_{n-t}$，甚至换为任意固定正比例内层 $x_j$，误差对所有这些层一致。

对于充分小的固定 $\delta>0$，若 $d(B,\mathscr Z)\le\delta$，或 $v_L+v_R=0$，则
$$
 d_m\le O_\star(1)|v|^2 .
 \tag{FO3}
$$
于是这两类不能同时满足 [（V3）](../wilson-schur-2026-12-21/Schur_finite.md) 和 $d_m>0$。如果 $B$ 恰为中心平坦片，甚至逐个温度有 $d_m=0$。所有结论都允许首函数在一般平坦端片上很小。

## FO.2　不以极小端点密度支付剩余谱

令 $K_j=PT^j$，$u_j=K_j(B,\cdot)$，$\lambda,\phi$ 如（WT3），$\|\phi\|_2=1$。先证明对 $j\ge\rho m/3$，
$$
 R_j:=\frac{\|u_j\|_2}{\lambda^j\phi(B)}
       \le \beta^C e^{C\beta^{1/6}} .
 \tag{FO4}
$$
此处只需 $R_j=e^{o(L)}$，也可直接引用（FT14）的多项式上界。$R_j$ 单调不增。对 $j\ge C_0\sqrt\beta$，取 $C_0$ 充分大，$u_{j-1}$ 在 $[0,\lambda/2)$ 的谱投影范数相对其总范数至多
$C\beta^C 2^{-j}e^{C\sqrt\beta}$，由（WT9）及 $\|u_1\|_2\le C\beta^{D/4}$ 即得。故 $\|u_j\|_2\ge c\|u_{j-1}\|_2$。记 $w=u_j/\|u_j\|_2$，由一步核得 $\|w\|_\infty\le C\beta^{D/4}$，$w\ge0$。

对 $s\in[L_0\epsilon,s_0]$，$\epsilon=\beta^{-1/3}$，$L_0$ 固定充分大，$s_0$ 固定充分小，先看 $\langle w,Tw\rangle\ge\lambda-c_0 s$ 的情形。由（FT6）及 $|\lambda-r_0|\le C\epsilon$ 得
$$
 \int d_0 |w|^2\le C(c_0s+\epsilon).
$$
取 $c_0$ 小、$L_0$ 大，使 $d_0\le s$ 内有至少 $3/4$ 平方质量。另因 $w$ 是一步演化的归一化，$\|1_{\{\beta A>M_0\}}w\|_2\le C e^{-M_0/2}$，取定 $M_0$ 大即可。由此在 $G_s=\{d_0\le s,\beta A\le M_0\}$ 上有至少 $1/2$ 平方质量。（WT9）的构造在这个 $s$ 范围给出
$$
 \inf_{G_s}\phi\ge\beta^{-C}e^{-Cs\sqrt\beta}.
$$
为澄清移动半径，按（FT6）应用于 $\phi$ 本身，结合其高磁能截断和中心对称性，八个 $G_s$ 分量的 $\phi$ 平方质量均有一致正下界。沿（WT8）的同分量路径长度 $O(s+\beta^{-1/2})$，时间分成 $O(s\sqrt\beta+1)$ 步，每步常数损失一致，终点规范平均只付多项式。积分 $\phi$ 用 $\|\phi\|_\infty\le C\beta^{D/4}$。因而这里没有从逐固定 $s$ 的结论直接交换极限。

于是 $R_j^{-1}=\langle w,\phi\rangle\ge \beta^{-C}e^{-Cs\sqrt\beta}$。反之，若 $R_j>\beta^C e^{Cs\sqrt\beta}$，则 $\langle w,Tw\rangle<\lambda-c_0s$，由 $0\preceq T\preceq\lambda$ 得 $R_{j+1}\le(1-c_1s)R_j$。在 $s=s_0$ 处，初始 $R_j\le\beta^C e^{C\sqrt\beta}$，多走 $O(\sqrt\beta)$ 步可达阈值。随后每次将 $s$ 减半，阈值对数差最多 $Cs\sqrt\beta$，每轮仍至多走 $O(\sqrt\beta)$ 步。末次停在 $[L_0\epsilon,2L_0\epsilon]$。共用 $O(\sqrt\beta\log\beta)$ 步，得（FO4）。

## FO.3　八个字符与八个局部首态

取 $U_s$ 为固定小轨道管，$w_s=1_{U_s}\phi$，$b_*=\|w_s\|_2^2=1/8+O(e^{-c\sqrt\beta})$，与 $s$ 无关。记 $P_U$ 为八个 $w_s$ 张成空间的正交投影。由（WT7）有
$$
 \|(PT-\lambda)w_s\|_2\le C e^{-c\sqrt\beta}.
$$
事实上 $w_s$ 规范不变，故可在未平均的 $T$ 上计算 $[T,1_{U_s}]\phi$。输入点在各自更小轨道管内时，跨不同标签的输出必须走固定距离，电核有 $O(e^{-c\beta})$ 的尾。其他输入用（WT7）。于是对 $P_{\rm top}$ 为（FT1）八维谱投影，
$$
 \|P_{\rm top}-P_U\|\le C e^{-c\sqrt\beta}.
 \tag{FO5}
$$
这是对各 $w_s$ 在余谱上除以间隔 $c\epsilon$ 后，使用两空间等秩。等秩投影的差可直接由两向正交余量或主角度给出。亦可在每个字符内对 $\sum_s\chi(s)w_s$ 分别投影。按（FT2），对 $\rho m/3\le j\le 3m$ 有
$$
 \|\lambda^{-j}K_j-P_U\|\le C\left(e^{-c j\epsilon}+j e^{-c\sqrt\beta}\right)
            =O_\star(1).
 \tag{FO6}
$$
第二项为保留所有非平凡字符后，其本征值与首值尚未在这一时间窗拉开的代价。（FO6）是 $L^2(dx)$ 算子界，单独不能用来在任意端片取值。

置
$$
 W_t=\frac{K_t(B,\cdot)}{\lambda^t\phi(B)},\qquad
 W_{t,v_*}'=\frac{\partial_{v_*}K_t(B,\cdot)}{\lambda^t\phi(B)} .
$$
第二式只微分分子，$v_*$ 取任一端速度。在首带正核的积分中直接微分，逐点有
$$
 |W'_{t,v_*}|\le C\beta |v_*| W_t.
 \tag{FO7}
$$
磁半权、规范平均和固定端点均与此界相容。取整数 $j_0=\lfloor\rho m/2\rfloor$，对全部 $t\ge\rho m$，$t\le n$，先传入 $j_0$ 步再利用（FO4）、（FO6）及（FO7）。构造
$$
 a_s=b_*^{-1}\langle W_{j_0},w_s\rangle>0,\qquad
 a'_{s,v_*}=b_*^{-1}\langle W'_{j_0,v_*},w_s\rangle,\qquad
 r_{s,v_*}=a'_{s,v_*}/a_s .
$$
则 $a_s\le b_*^{-1}$，因为 $\langle W_{j_0},\phi\rangle=1$。且 $|r_{s,v_*}|\le C\beta |v_*|$。由（FO4）右侧为 $e^{o(L)}$，
$$
 \left\|W_t-\sum_s a_sw_s\right\|_2\le O_\star(1),\qquad
 \left\|W'_{t,v_*}-\sum_s a'_{s,v_*}w_s\right\|_2\le O_\star(1)|v_*| .
 \tag{FO8}
$$
这也说明 $b_*\sum_s a_s=1+O_\star(1)$。未在 $a_s$ 很小时用（FO8）直接除以它。

## FO.4　从核行到真实桥上的得分

给定两张片 $x=x_t,y=x_{n-t}$ 时，联合密度可写为
$$
 Z^{-1}W_t(x)\,H_{n-2t}(x,y)\,W_t(y),\qquad
 H_j=\lambda^{-j}K_j,\qquad
 Z=\langle W_t,H_{n-2t}W_t\rangle .
$$
$Z$ 与 $t$ 无关。由（FO6）、（FO8）有
$$
 Z=b_*\sum_s a_s^2+O_\star(1)\asymp1,\qquad
 p_s=\frac{a_s^2}{\sum_w a_w^2}.
 \tag{FO9}
$$
这里两端相同使分母为平方和。对两端乘 $1_{U_s}$、$1_{U_{s'}}$ 后用同样的估计，得到
$$
 \Pr(x\in U_s,y\in U_{s'})=\mathbf1_{s=s'}p_s+O_\star(1).
$$
把管缩到 $\zeta_s=1$ 的内管，或只看任意一张内片，变化仅 $O_\star(1)$，因为（WT7）允许任一固定正距离截断。更一般地，内柱 $[\rho m,n-\rho m]$ 以 $1-O_\star(1)$ 概率全在同一标签的内管中。逐层边际用 $Z^{-1}W_jW_{n-j}$；相邻层同时位于不同内管的概率用 $H_1$ 的跨管算子范数 $O(e^{-c\beta})$ 及两侧行的有界 $L^2$ 范数控制。规范平均不缩短两个不同规范不变管的集合距离。最后用（FO1）求并集。

给定片对后的左端未中心化得分为 $D_{t,v_L}(x)=W'_{t,v_L}(x)/W_t(x)$，右端类似。差一个仅依赖端点的磁因子时，中心化后该差消失。取 $r_{v_*}(x)=\sum_s r_{s,v_*}1_{U_s}(x)$，由（FO7）–（FO8）得
$$
 \begin{aligned}
 E_{\rm br}|D_{t,v_*}(x_t)-r_{v_*}(x_t)|^2
 &\le C\beta |v_*| Z^{-1}
    \langle |W'_{t,v_*}-r_{v_*}W_t|,W_{n-t}\rangle\\
 &\le O_\star(1)|v_*|^2 .
 \end{aligned}\tag{FO10}
$$
第一步仅以逐点上界支付一份绝对值，另一份分母由边际 $W_t$ 消去。这避免了稀有扇区上的倒密度损失。右端片同证。

令 $l_s=r_{s,v_L}+r_{s,v_R}-\sum_w p_w(r_{w,v_L}+r_{w,v_R})$。内柱同标签性、固定帽过渡区的指数小概率和（FO10）给出（FO2）。全构型微分只读一张空间片，帽的一阶导数固定，支撑在过渡区。端点速度虽可随外部固定数据而变，在本证明中不随桥内片变化。对 $t>b+1$，条件于从 $t$ 至 $n-t$ 的全部内层原边与条件于两张边界空间片得到的 $S_t$ 相同，由 Markov 性及散度分部即可。

## FO.5　近中心、反向及一般速度

若 $v_L+v_R=0$，按同一代表判定，$r_{s,v_L}+r_{s,v_R}=0$ 精确成立。故（FO3）由（FO2）直接得到。若 $B$ 恰属 $\mathscr Z$，选代表为全中心链路。所有整体同时共轭保持 $B$。内部规范平均使 $K_j(B,x)$ 对 $B$ 单独规范不变。其微分因此是同一伴随旋转固定的余向量，只能恒为零。

若 $d_0(B)\le\delta$，令 $s_0$ 为最近中心轨道，$\delta$ 比固定管半径小得多。由（FO5）及基底构造，取实归一首态 $\phi_\chi$ 的符号使
$$
 \left\|\phi_\chi-\sum_s\chi(s)w_s\right\|_2\le Ce^{-c\sqrt\beta}.
$$
由 $\phi_\chi=\lambda_\chi^{-1}K_1\phi_\chi$，一步核行 $L^2$ 上界 $C\beta^{D/4}$，及 $B$ 到 $U_{s_0}^c$ 的固定正距离，得
$$
 |\phi_\chi(B)-\chi(s_0)\phi(B)|\le C e^{-c_1\sqrt\beta}.
$$
其中 $c_1$ 对足够小的 $\delta$ 一致，不随 $B$ 改变。对平坦起点由（WT9）有 $\phi(B)\ge\beta^{-C}e^{-C\delta\sqrt\beta}$，选 $\delta$ 使 $C\delta<c_1/2$。于是 $\phi_\chi(B)/\phi(B)=\chi(s_0)+O(e^{-c_2\sqrt\beta})$。用 $\langle W_{j_0},\phi_\chi\rangle=(\lambda_\chi/\lambda)^{j_0}\phi_\chi(B)/\phi(B)$、（FO4）、（FT2）和字符正交性，得
$$
 b_*a_s=\mathbf1_{s=s_0}+O_\star(1).
$$
故（FO9）中的权除一个标签外都指数小，结合 $|l_s|\le C\beta|v|$ 及居中即证（FO3）。由（FO1），$\beta^2m^2e^{-cL}\to0$，故与（V3）冲突。

**一般平坦片的剩余条件。** 设 $d_m>0$ 并满足（V3）和 $Q_\tau(G_b)\le K_* d_m$，$\sigma=\theta/\tau$，$\theta>0$ 固定，$r=\sigma(\sigma+L_{\rm sc})^{-1}G_b$。由（FO2），所有固定正比例内层标签函数 $J_j=J(x_j)$ 都有
$$
 \|J_j-S_m\|_2+\|dJ_j\|_2\le O_\star(1)\sqrt{d_m}.
$$
此处 $S_m$ 作为全桥函数；标签在整个内柱一致的例外已付。取 $h=d(\sigma+L_{\rm sc})^{-1}G_b$，由（459）有 $\|h\|_2\le C\sigma^{-1/2}\sqrt{d_m}$ 和 $\|r\|_2\le C\sqrt{d_m}$。当 $j=t$ 且 $t>b+1$，以 $S_t$ 代替 $G_b$ 与 $J_t$ 配对得
$$
 \langle r,J_t\rangle
 =\langle S_t,J_t\rangle-\langle h,dJ_t\rangle
 =d_m+O_\star(1)d_m.
$$
取 $t=m$ 并换回 $S_m$，于是
$$
 \boxed{\quad
 D_m=\|\Pi r\|_2^2-d_m+O_\star(1)d_m .
 \quad}\tag{FO11}
$$
同理任意光滑扇区帽 $\zeta_s(x_t)$ 与 $G_b-r$ 的配对均为 $O_\star(1)\sqrt{d_m}$。因此若 $D_m\ge\delta d_m$，还须有 $\|\Pi r\|_2^2\ge(1+\delta-o(1))d_m$。例如 $\theta\le1$ 且 $K_*<1+\delta$ 就不可能。对任意有界 $K_*$，只凭 $S_m$ 在标签子空间附近，尚不能断言 $\Pi r$ 的正交剩余消失。这里没有把整片转移谱隙误用为后验构型空间的 Poincaré 常数。

## FO.6　构型超低谱的指数窗口

仍取（FO1），$d_m>0$，并把（V3）作为输入。设 $G_b$ 为（435）的短臂源，$1\le b\le m/8$，使用（V11）的多项式范数界。这里无需 $D_m$ 的下界，也无需在（V3）之外再次假定 $Q_\tau(G_b)/d_m$ 有界。存在固定 $c_*>0$，使在**真实桥后验**的标量算子上有
$$
 \boxed{\quad
 P_*=\mathbf1_{(0,\exp(-c_*\sqrt\beta)]}(L_{\rm sc}),\qquad
 Q_\tau(P_*G_b)\ge (1-O_\star(1))d_m .
 \quad}\tag{FO12}
$$
因 $\tau=(m-1)^2/(64\beta)$，该谱段最终包含在任意固定 $\eta>0$ 的 $(0,\eta/\tau]$ 中。因此（426）的下界必然达到，允许与 $D_m\ge\delta d_m$ 并存。

证明中将 $J(x_m)$ 居中，记作 $J^0$。由（FO2）、（V3）及 $ES_m=0$，有
$$
 \|J^0-S_m\|_2\le O_\star(1)\sqrt{d_m},\qquad
 \langle G_b,J^0\rangle=\langle S_m,J^0\rangle
 =(1+O_\star(1))d_m .
$$
微分只支撑在距 $\mathscr Z$ 固定正距离处。此处用（WT1）而非仅用（FO2）的粗误差，得到
$$
 \|dJ^0\|_2\le C\beta|v| e^{-c\sqrt\beta}
 \le C e^{-c'\sqrt\beta}\sqrt{d_m}.
$$
第二步所付多项式由 $\log m=o(\sqrt\beta)$ 吸收。有限格上自由原边空间连通，密度光滑严格正，$L_{\rm sc}$ 的核只有常数。故选 $0<c_*<c'$，由谱演算
$$
 \|(I-P_*)J^0\|_2\le e^{c_*\sqrt\beta/2}\|dJ^0\|_2
 \le C e^{-c'\sqrt\beta/2}\sqrt{d_m}.
$$
再由（V11）、（V3），$\|G_b\|_2/\sqrt{d_m}$ 至多是 $m,\beta$ 的固定多项式，因而 $\langle P_*G_b,J^0\rangle=(1+O_\star(1))d_m$。用 $\|J^0\|_2=(1+O_\star(1))\sqrt{d_m}$ 及
$Q_\tau(P_*G_b)\ge \|P_*G_b\|_2^2/(1+\tau e^{-c_*\sqrt\beta})$ 即得（FO12）。同一论证适用任何 $\Pi G=S_m$ 且 $\|G\|_2/\sqrt{d_m}=e^{o(\sqrt\beta)}$ 的源。

这里的指数窗口来自平滑标签过渡区的稀少性。它只给出指定源的谱质量下界，未将 $P_*$ 等同于八字符转移投影，亦未给出 $P_*$ 的秩上界。

本附录仅限固定空间、（FO1）时间窗和相同平坦端片。不同端片会使（FO9）的平方和变成交叉和，可能有指数小分母。任意增长空间及到达中心隧穿时间的极限均未由此处理。
