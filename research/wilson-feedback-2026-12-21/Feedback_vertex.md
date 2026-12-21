# 附录 FV　把低频逆的代价压回同一低曲率窗口

**PROVED-DRAFT / CONDITIONAL**　承接 [WS491–507](../wilson-vertex-2026-12-21/Wilson_Vertex_20261221.md)。原（503）将余差整个取绝对值，出现 $R^3/W_0$。本节用真实 Wilson 力、Bianchi、三槽分部和独立于两槽的局部平均，将对数窗口扩展到 $\log W_0$ 的完整首项。此处“独立”指平均中心是另一个求和指标，所有积分始终针对同一后验。

## FV.1　主张和输入

沿用（491）和 [VE](../wilson-vertex-2026-12-21/Vertex_equation.md)。$H=\operatorname{Hess}W_{\rm act}$，$K=-H$，$\mathcal A=K+DD^*$，$T=\nabla h$，$M=M_m$，$N\asymp M$。以 $W$ 表示窗口半径，作用另写为 $W_{\rm act}=\sum_p\Re P_p$。令 $W\to\infty$，$W^{20}\le C\beta$，$W=o(\min(m,N_i))$，$\log(2+\beta)=o(m)$。令
$$
 l=\log(2+W),\qquad L=\lfloor W/l\rfloor,\qquad R=\lfloor W/l^{15}\rfloor .
$$

除源外方程、水平性和上述量纲，要求式（479）右侧的好空间根在任一固定光滑紧支内区帽 $\chi$ 下满足
$$
 \frac1M E\sum_{e=(x,i),\,i\le3}\chi_x^2 |h_e|^2
 \mathbf1_{\{\max_{p\in B_{4W}(x)}(1-\Re P_p)<W^{-4}\}}
 \ge (\textstyle\int\chi)^2-o(1),\qquad
 \chi_x=\chi(j_x/m).
 \tag{FV1}
$$
若只需依实际好根质量表述，可直接保留下文的 $A$。标准选择是（474）–（479）给出的 $W=W_0$。

按前稿有序边对、起点位移及同一起点偏振定义，对于 $I=[u,v]\Subset(a,1)$，$\ell=v-u$，有
$$
 \boxed{\quad
 \liminf\frac{\beta\,\lambda_{\min}(\mathsf B_I)}{\log W}
  \ge\frac{\ell^2}{3\pi^2} .
 \quad}\tag{FV2}
$$
若另有 $\log(2+\beta)=o(R)$，则
$$
 \boxed{\begin{aligned}
 \liminf\frac{\lambda_{\min}(\mathsf J_I(R))}{\log W}
      &\ge \frac{7\ell^2}{3\pi^2},\\
 \liminf\frac{\operatorname{tr}\mathsf J_I(R)}{\log W}
      &\ge \frac{10\ell^2}{\pi^2},\\
 \liminf\frac{\beta\,\mathscr S_m(\Phi)}{\log W}
      &\ge \frac7{6\pi^2}\left(\textstyle\int|\psi|\right)^2 .
 \end{aligned}}\tag{FV3}
$$
迹界本身不需要额外的 $\log(2+\beta)=o(R)$。在（501）的额外空间尺度下，其实时间差正交余项同样可使用 $\log W$。大盒 $m,N_i\gtrsim\sqrt\beta$ 时前稿任意固定 $\kappa<1/60$ 的对数下界，由此可提高到任意固定 $\kappa<1/20$，即取 $\log W\sim\kappa\log\beta$。该结论没有给出 $\beta$ 量级的强制费用。

## FV.2　低曲率与小 Wilson 力同时选取

在每个内顶点 $t$ 中心的盒 $B_W(t)$ 取 Lipschitz 门 $Q_t\in[0,1]$。它是两个最大值的线性截断之积。若所有 $w_p=1-\Re P_p\le W^{-4}$ 且所有原边作用梯度 $|u_f|=|d_f W_{\rm act}|\le W^{-4}$，则门为一。任一个最大值达到其阈值的两倍，门为零。用面下角和正向边起点定位。$|dQ_t|\le C W^4$，这里及下文无下标 $d$ 表示构型微分。

小力条件仅损失 $o(M)$ 根质量。对任一固定相对位移的原边 $f=f(x)$，按 [HX4](../wilson-ward-2026-12-21/Ward_transverse.md) 的加权分部，有
$$
 E\sum_{x\ {\rm inner}} |u_{f(x)}|^2 |h_x|^2\le C M/\beta .
$$
确实逐方向对 $u_f |h_x|^2$ 分部，二阶作用系数有界，$\|\nabla h\|_{\rm inner}^2\le C\beta M$，故 Cauchy 后吸收即可，常数与位移无关。对半径 $2W$ 的全部位移并集，例外质量至多 $C MW^{12}/\beta$。所有内区均预留固定正比例余量。

在 $Q_t>0$ 的盒中采用从 $t$ 出发按固定轴次序的树规，用横线表示把物理原边起点颜色搬回 $t$ 的分量。构型导数作用前视其为依赖构型的正交矩阵，不能当成常标架。令 $\zeta_t(x)$ 为固定光滑、紧支于 $|x-t|_\infty\le L$ 的实帽经平移缩放归一化，使
$$
 \sum_t\zeta_t(x)^2=\sum_x\zeta_t(x)^2=1,\qquad
 |\partial^j\zeta_t|\le C_j L^{-2-j}.
$$
这里 $\partial$ 表示任意一步格差。记 $\mu_t=\zeta_t^2$，$\gamma_t=\chi_t^2Q_t^6$，
$$
 b_t=\sum_x\mu_t(x)\bar h_x,\qquad
 A=M^{-1} E\sum_t\gamma_t |b_t|^2 .
$$
则对固定 $0\le\chi\le1$，
$$
 (\textstyle\int\chi)^2-o(1)\le A\le N/M .
 \tag{FV4}
$$

证明上界只用 Jensen。求下界时先把 $|b_t|^2$ 换成 $\sum_x\mu_t(x)|h_x|^2$。若 $x$ 为（FV1）的好根，且 $2W$ 盒无大力，则距它 $L$ 内的 $Q_t$ 均为一，$\chi_t-\chi_x=O(L/m)$。剩下的 Jensen 差由双端差分平方控制。具体取一更宽的物理慢门 $q'_x$，当 $B_{W/2}(x)$ 的最大面作用至多 $2W^{-4}$ 时为一，门非零保证 $B_{W/4}(x)$ 的最大面作用至多 $4W^{-4}$。用 [（477）](../wilson-ward-2026-12-21/Wilson_Ward_20261221.md) 相同的距离锥截断，$|\partial q'|\le C/W$，$|d q'|\le C W^2$。加固定内区帽，该式证明给
$$
 \|\partial_A(q'h)\|^2+\beta^{-1}\|\nabla(q'h)\|^2\le C M/W^2 .
 \tag{FV5}
$$
在 $Q_t>0$ 的 $B_{10L}(t)$ 内 $q'=1$。树规内的相邻连接距单位元 $O(L/W^2)$，因为把末端一步搬过坐标路只用 $O(L)$ 次异轴交换。沿 $x$ 到 $y$ 的最短坐标路望远镜，对固定偏移 $x-t,y-t$ 逐 $t$ 求和时每一步只是换根。由（FV5）得平均双端差分平方至多 $C M (L^2/W^2+L^4/W^4)=o(M)$。这证明（FV4）。同一证明允许在 $\mu_t$ 的二次平均上把一个 $\bar h_x$ 换成 $b_t$。

## FV.3　补丁内连接的两个格导数

在 $Q_t>0$ 的树规中写 $p_{ij}(x)=\Im\bar P_{ij}(x)$，$B_i(x)=\bar U_{x,i}-1$。以下估计在固定倍数 $L$ 的内盒上使用，每一步可从更宽固定倍数的盒开始。由于 $L=o(W)$，总能留足余量。
$$
 \|B\|_\infty\le CL/W^2,\qquad
 \|\partial B\|_\infty\le C l/W^2,\qquad
 \|\partial^2 B\|_\infty\le C l^2/(LW^2).
 \tag{FV6}
$$

给出细证。用普通格外微分 $d_0$ 及余微分 $d_0^*$，$d_0d_0^*+d_0^*d_0=\Delta_0$ 逐方向成立。对任意格二形式 $p$，离盒边至少 $cL$ 处有
$$
 \|\partial p\|_{\rm in,\infty}
 \le C l\left(\|d_0p\|_\infty+\|d_0^*p\|_\infty+L^{-1}\|p\|_\infty\right).
$$
将 $p$ 乘一个宽 $cL/2$ 的平滑截断，代入 $\partial\Delta_0^{-1}(d_0^*d_0+d_0d_0^*)$。由 [VJ.4](../wilson-vertex-2026-12-21/Vertex_strip.md) 的分频证明再取二阶差分，核上界为 $C(1+|z|)^{-4}$，盒内绝对值和为 $O(l)$。截断差分贡献最后一项。

基础界为 $|p|\le C/W^2$ 和前述树规 $|B|\le CL/W^2$。闭立方体上六面先各自搬到同顶点，有序乘积为一。这个恒等式也可比较将三步路径 $ijk$ 换成 $kji$ 的两种相邻交换序列 $121$ 与 $212$ 得到。每次交换产生一张面，搬运前缀长度至多二。取虚部到一阶给 $d_0 p$，余项为有限个平滑系数乘 $Bp$ 或 $pp$，允许各因子在固定邻域内平移。反向面用相同下角的逆，实部由正支平方根确定。对 Wilson 力，以原边左乘速度对面实部微分，搬回该边起点得到带符号的 $\Im P$，系数为面前缀的伴随旋转。其单位标架常数项给 $\pm d_0^*p$，其余为同型 $Bp$。故
$$
 |d_0p|+|d_0^*p|\le C(W^{-4}+L/W^4),\qquad
 \|\partial p\|_{\rm in,\infty}\le C l/(LW^2).
$$

树规中的链路是有限个有序面串的乘积，逐串沿一个轴从坐标零面乘到目标坐标，总长度 $O(L)$。更明确地，在最后一个轴上连接为一，故 $\bar P_{i4}(x)=\bar U_i(x)\bar U_i(x+\widehat4)^{-1}$。用它把 $i<4$ 链路递推到第四坐标为零的片，再在片上对第三轴重复，依此类推，原点取 $t$。这给
$$
 \|\partial B\|_{\rm in,\infty}\le C(\|p\|_\infty+L\|\partial p\|_\infty).
$$
横向移动时对乘积作一次望远镜；沿串方向移动只改末端一个因子。对 $d_0p,d_0^*p$ 的表达式再差分一次。力的一阶差分可直接用 $2\sup|u|$。其余项由 $(|B|+|p|)|\partial p|+|p||\partial B|$ 的邻域最大值控制。因此
$$
 \|\partial^2 p\|_{\rm in,\infty}
 \le C l (l/W^4+L^{-1}\|\partial p\|_\infty)
 \le C l^2/(L^2W^2).
$$
乘积再差分给
$$
 \|\partial^2 B\|_{\rm in,\infty}
 \le C\left(\|\partial p\|_\infty+L\|\partial^2p\|_\infty+
      (\|p\|_\infty+L\|\partial p\|_\infty)^2\right).
$$
两次横向差分分别命中同一因子或不同因子，纵向差分还产生末端差和两末端乘积。穿越零坐标时用同一递推式，正负两段都满足它。实部二阶链式余量被末项涵盖。这证明（FV6）。

在此标架中可将 $\mathcal A$ 写成
$$
 \bar{\mathcal A}=\Delta_0+\sum_\nu B_\nu'\partial_\nu+C',\qquad
 |B_\nu'|\le C/L,\quad |\partial B_\nu'|+|C'|\le C l/L^2,\quad
 |\partial C'|\le C l^2/L^3 .
 \tag{FV7}
$$
$\nu$ 是固定有限个短偏移，$\partial_\nu$ 取平移减恒等，系数允许混合各轴。实际上非对角系数减去全平坦值为 $O(B)$，行和 $C'$ 只需用 $O(|\partial B|+|B|^2)$。后一点因为常链路的一阶变化在任一有限邻域内为无穷小纯规范，$\mathcal A$ 在规范变换时逐起点共轭。对常输入，其一阶变化是普通格 Laplacian 作用于仿射顶点场，为零。故局部 Taylor 一阶项可按链路差分重组，对行和再作差分只需 $O(|\partial^2 B|+|B||\partial B|)$。这给（FV7）。树规搬运沿 $O(L)$ 根互异边，故对构型取一阶导数时，每个局部系数及每个搬运矩阵的梯度范数至多 $C\sqrt L$，无需微分（FV6）。

## FV.4　三槽 Green 差

以下配对中的构型导数都用原始联络。树规只在写算子系数或具体试验场时使用。给定紧支的实矩阵核 $F_{ij}(z;w)$，线性依赖四元颜色组 $w$，对共同颜色旋转等变。令 $G=2\Delta_0 F$。以树规表示试验矩阵
$$
 \bar Z^t_{(x,i),(y,j)}
 =\gamma_t\zeta_t(x)\zeta_t(y)F_{ij}(y-x;b_t),\qquad
 Z=\sum_t Z^t=\mathcal B h .
$$
记 $Z(G)$ 为同式换核。$\mathcal B$ 包括所有换基、门及局部平均。以下物理移位一律使用完整补丁，仅在有门支撑处使用小曲率估计。范数记 $\|F\|_2$ 为位移及所有线性系数的平方和开根。
$$
 \|\mathcal B\|_{\rm op}\le C\|F\|_2,\qquad
 \|(\nabla\mathcal B)_{\rm gate}\|_{\rm op}\le CW^4\|F\|_2,\quad
 \|(\nabla\mathcal B)_{\rm frame}\|_{\rm op}\le C\sqrt L\|F\|_2 .
 \tag{FV8}
$$
导数的目标范数同时求和于构型微分方向。证明是 $\sum_t\mu_t(x)=1$ 和 Jensen。一般地，若每项被
$CL^{-4}\mathbf1_{x,y\in B_{2L}(t)}D(y-x)v_t$
支配，则合计的平方范数至多 $C\|D\|_2^2\sum_t |v_t|^2$，因为每对至多 $CL^4$ 个中心，固定中心每个位移至多 $CL^4$ 对。$v_t$ 可取补丁均方根。对输入项微分时亦可用 $\|\partial\mathcal B\|$ 对伴随求和的同型界，即
$\|\sum_\alpha(\nabla_\alpha\mathcal B) v_\alpha\|\le C(W^4+\sqrt L)\|F\|_2(\sum_\alpha\|v_\alpha\|^2)^{1/2}$
并按两类分别计，逐补丁先对 $\alpha$ 作 Cauchy 即可。

对 [VE2](../wilson-vertex-2026-12-21/Vertex_equation.md) 测 $Z$，减去源外 $[(\mathscr L+2+\sigma)/\beta+\mathcal A]h=0$ 与 $\mathcal B^*T$ 的配对。后式因 $D^*h=0$ 成立。得到
$$
 M^{-1}\langle \mathcal V_U(h),Z\rangle
 = M^{-1}\langle T, Z(G)+E_F\rangle+\mathcal E,\qquad
 E_F=\mathcal A Z+Z\mathcal A-\mathcal B\mathcal A h-Z(G).
 \tag{FV9}
$$
粗糙项只剩下
$$
 (\beta M)^{-1}\{\langle\nabla T,(\nabla\mathcal B)h\rangle
   -\langle T,\textstyle\sum_\alpha(\nabla_\alpha\mathcal B)\nabla_\alpha h\rangle
   +\langle 2T-2\mathcal R T,Z\rangle\}.
$$
这里 $\mathcal E$ 即上式。后文 $F(0)=0$，同边曲率项消失。

考虑以下两种子列。位移测试支撑在 $|z|_\infty\le R/10$，$\|F\|_2\le CR^3$。

* **偏振情形。** $F_{ij}=c_i c_j F_*$，$|c|=1$，$P_c=\beta c^\top\mathsf B_I c=O(l)$。由（502）有 $U_c=O(l)$。在（FV8）中门导数保留两端 $c$ 投影，标架导数及联络修正至少保留一端，因每个求导只涉及一个因子，各端的公共树规矩阵不改变轴。故 [VE11](../wilson-vertex-2026-12-21/Vertex_equation.md) 对第一项分别给 $C\sqrt{l/\beta}\,W^4\|F\|_2$ 和 $Cl^{1/4}\beta^{-1/4}\sqrt L\|F\|_2$。第二项用 $U_c$ 和 $\|\nabla h\|_{\rm inner}\le C\sqrt{\beta M}$。因此 $\mathcal E=o(1)$。
* **方向矩情形。** 若 $J_b=b^\top\mathsf J_I(R)b=O(l)$、$|b|=1$，且 $\log\beta=o(R)$，则用 [VJ2](../wilson-vertex-2026-12-21/Vertex_strip.md) 得在门支撑和所需位移中 $\|T\|^2\le Cl M$。这里和下文的局部门可改为一组更宽的距离锥，最大面阈值依次为 $2W^{-4},4W^{-4},8W^{-4},16W^{-4}$，物理半径依次由 $W/2$ 递减至 $W/16$，始终在前一门的正支撑及固定邻域内等于一。VJ2 的证明仅用这些固定倍数级的小曲率和门梯度。用 VE7 的局部 Caccioppoli 即得 $\|\nabla T\|^2\le C\beta M(1+l)$，门和邻域包含所有 $Q_t>0$ 的支撑。固定缓冲时 $8(R/10+O(1))<R$。若只需迹且 $\operatorname{tr}\mathsf J_I(R)=O(l)$，可用（498）后的零位移检验，无需 $\log\beta=o(R)$。因而用（FV8）有 $|\mathcal E|\le C\sqrt{l/\beta} W^4 R^3=o(1)$。

下文两类核都满足固定半径上 $|F(z;w)|\le Cl|w|$。因此（FV9）的左侧为
$$
 \frac1M E\sum_t\gamma_t
 \langle V(\cdot;b_t), F(\cdot;b_t)\rangle +o(l).
 \tag{FV10}
$$
事实上真实源只读固定邻域，树规内连接偏差为 $O(L/W^2)$，可按有限重数取平坦值。邻域内 $\bar h$ 换成 $b_t$ 由（FV4）证明的均方误差和（FV5）控制。再用 $\sum_x\zeta_t(x)\zeta_t(x+z)=1+O(|z|^2/L^2)$ 即可。

## FV.5　物理误差的精细分部

令 $f_j(z)$ 为距 $z$ 有界的所有 $j$ 阶位移差分系数绝对值之和，$j=0,1,2$。设
$$
 D_0=f_1/L+l^2 f_0/L^2,\qquad
 D_1=f_2/L+l^2 f_1/L^2+l^2 f_0/L^3 .
$$
在 $\bar{\mathcal A}Z^t+Z^t\bar{\mathcal A}$ 中，普通两槽 Laplacian 都打到相对位移时给 $Z^t(G)$，其余项至少一差命中 $\zeta_t$ 或来自（FV7）。在 $\mathcal B^t\mathcal A h$ 中，先把 $\bar{\mathcal A}$ 分部到平均系数 $\mu_t$ 上。其像由（FV7）至多 $Cl^2 L^{-6}$，没有要求 $\mathcal A h$ 本身逐点很小。取
$v_t^2=L^{-4}\sum_{z\in B_{3L}(t)} |h_z|^2$。
故每个中心的误差系数由以下各式控制，均只在 $x,y\in B_{2L}(t)$、$Q_t>0$ 有贡献，
$$
 |\bar E_F^t(x,y)|\le C L^{-4}D_0(y-x)v_t,\qquad
 |\partial_{x\ {\rm or}\ y}\bar E_F^t(x,y)|
 \le C L^{-4}D_1(y-x)v_t .
 \tag{FV11}
$$
$f_j$ 的固定邻域按需要扩大。第二式中一阶系数求差付 $Cl/L^2$，行和系数求差只付 $Cl^2/L^3$，这正是（FV6）二阶差分的作用。用（FV8）的计数，构型导数在 $h$ 上可用（FV5），在其余因子上只需粗糙估计，得
$$
 \frac{\|\nabla E_F\|}{\sqrt{\beta M}}\le
 C\left(\|D_0\|_2/W+W^4\|F\|_2/\sqrt\beta\right).
 \tag{FV12}
$$
求导时 $\mathcal B^t\mathcal A h$ 一律用分部后有限系数公式，打到 $\bar{\mathcal A}$ 的导数仅需粗界。回到原标架，协变物理邻差的上界可在 $D_1$ 中另加 $C D_0/L$，已可吸收到其常数。各式也对把 $E_F$ 按来源逐组分开成立。

**偏振恢复。** 取 [VD.4](../wilson-vertex-2026-12-21/Vertex_diagonal.md) 的奇核 $F_R^\delta$，半径换成 $\lfloor R/20\rfloor$，正则参数 $\delta>0$ 先固定。其 $\|f_j\|_2\le C_\delta R^{3-j}$，由紧支构造对线性函数乘对数求差即得，二阶差分在内环为 $O_\delta(1/(1+|z|))$。特别地
$$
 \|D_1\|_2+\|D_0\|_2/L=o(1),\qquad
 \|\nabla E_F\|/\sqrt{\beta M}=o(1).
$$
不能直接用 $\|D_0\|_2$ 测 $T$。每一组误差都在至少一端保留 $c$，因为 $\mathcal A$ 至多打到一端，$\mathcal B^t\mathcal A h$ 两端均保留。设保留在 $y$，则在原标架中写成 $c_j E_{x,i;y}$。将 $T$ 转置后，按 $x,i$ 构型方向对 $h_{y,c}$ 逐颜色分部。朴素标量导数与协变块差仅在原边相同发生，由（FV11）和 $f_j(0)\le C_\delta l$ 给归一化总误差 $O_\delta(l/L+l^3/L^2)$。剩余按每个固定 $y$ 与颜色求 $x$ 槽的加权散度。由（504）前的 Bochner 界，其散度总范数平方除以 $\beta M$ 至多
$$
 C\left(
 \|\nabla E_F\|^2/(\beta M)+\|D_1\|_2^2+
 (W^{-2}+\beta^{-1})\|D_0\|_2^2\right)=o(1).
$$
这里 $K$ 物理型由协变差分平方加 $CW^{-2}$ 范数平方控制，按（477）中的逐面估计，非零支撑各有小曲率邻域。拼接不同中心时用（FV8）计数，无交叉独立性要求。若保留在 $x$，交换两端即可。因此由 Cauchy，
$$
 M^{-1}|\langle T,E_F\rangle|\le o(1)+\sqrt{P_c}\,o(1)=o(l).
 \tag{FV13}
$$

对 $Z(G)$ 作同样分部，奇性使同边联络修正为零。为保留主常数，在固定输出 $x$ 时用 $\sum_t\mu_t(x)=1$，把每个中心的 $\zeta_t(x)$ 提到散度外，再作 Cauchy。剩下的是中心 $t$ 对固定 $x$ 的输入场 $\gamma_t\zeta_t(y)c_jG(y-x;b_t)^*$，两端另有正交搬运，求和于输出颜色。构型导数平方除以 $\beta M$ 至多
$C_\delta(R^2/W^2+W^8 R^2/\beta)=o(1)$，由（FV5）和（FV8）同样计数。物理型在树规中可用平坦旋度平方替换，因为每个面速度的系数差 $O(1/L)$，曲率余项 $O(W^{-2})$，而输入场的总范数除以 $\sqrt M$ 为 $O_\delta(R)$。对平坦旋度求差时打到 $\zeta_t(y)$ 再付 $O_\delta(R/L)$ 的归一化范数。主项保留 $\zeta_t(y)$，对 $x,y$ 求和利用 $\sum_y\zeta_t(y)^2=1$，得
$$
 M^{-1}E\sum_t \gamma_t^2 \mathcal K_c(G(\cdot;b_t))
 \le M^{-1}E\sum_t\gamma_t\Lambda_\delta(b_t)\log R +O_\delta(1).
$$
用了 VD14 的上界，主项为 $O_\delta(l)$，故前述范数误差在平方配对中为 $o_\delta(l)$。于是（FV9）–（FV10）、（FV13）和 VD13 给
$$
 \bar\Lambda_\delta\log R+o_\delta(l)
 \le \sqrt{P_c}\sqrt{\bar\Lambda_\delta\log R+o_\delta(l)},\qquad
 \bar\Lambda_\delta=M^{-1}E\sum_t\gamma_t\Lambda_\delta(b_t).
$$
先取格子下极限再令 $\delta\downarrow0$，用 VD15、（FV4）和 $\log R\sim\log W$，最后用 $\chi$ 从内部逼近区间即证（FV2）。

## FV.6　单方向费用为何能控制整壳

沿方向矩子列，记 $s(z)=b\cdot z$。在离对角距离 $\rho\le |z|<2\rho$ 的二进环带上，$\rho$ 为充分大常数至 $R/8$。对包含（FV11）支撑的边对，实际上有
$$
 \boxed{\qquad
 M^{-1/2}\|T\|_{\rm shell}\le
 C\sqrt l\,\frac{\log(2+\rho)}{\rho}.
 \qquad}\tag{FV14}
$$
这里的范数含后验，环带还限制两起点在所需有缓冲内区、距它们 $W/2$ 内的面作用小于 $2W^{-4}$。有限个较小半径只需 $C\sqrt l$。迹版本可直接以 $|z|^2$ 收费，省掉 $\log(2+\rho)$。

证明取乘子 $\xi\in[0,1]$，由内区帽、两端 FV.4 中的慢门和环带帽相乘，所需区域恒一，支撑在 $\rho/2<|z|<4\rho$ 及稍大内区。慢门可取 $B_{W/2}$ 内最大面作用小于 $2W^{-4}$ 时恒一，正支撑要求 $B_{W/4}$ 上小于 $4W^{-4}$，两端再宽一层的门供 VJ2 使用。对环带半径上端仅需涉及（FV11）的 $|z|\le R/10+O(1)$，可使 $4\rho\le R/2$。VJ2 如需覆盖至 $R/2$ 而非 $R/4$，可将其位移帽恒一段扩大到 $4.5r$，归零段取 $6r$，窄条投影覆盖至 $7r$，$r=\lfloor R/8\rfloor$，其余证明不变。于是 $\|T\|_{\operatorname{supp}\xi}/\sqrt M\le C\sqrt l$。令 $Z_p=\xi^p T$，$p\ge2$。因远离源的固定相对支撑，测（VE2）的右侧为零。用 $\xi^{2p}T$ 测左侧，物理算子由（VJ3）之前的低曲率比较控制两个槽的协变梯度，构型粗糙项分部后主项非负。利用 $|\partial\xi|\le C/\rho$，$|d\xi|/\sqrt\beta\le C/\rho$，得
$$
 \|\partial_A Z_p\|^2\le
 \frac{Cp^2}{\rho^2}\|Z_{p-1}\|^2 .
$$
物理相邻项需稍作说明。两槽 IMS 余项含 $(\xi_\alpha^p-\xi_{\alpha'}^p)^2 |T_\alpha||T_{\alpha'}|$。若两个门中较小者至少为 $p/\rho$，则两端 $(p-1)$ 次幂可比，用上式右端。否则两门均至多 $(p+C)/\rho$，须**另加**
$$
 C M l\,(C'p/\rho)^{2p}
$$
至上式右侧，VJ2 在稍宽支撑控制这一项。下文保留此加项。$CW^{-2}\|Z_p\|^2$ 也可吸收入首项。

令 $g_{ef}=|Z_{p,ef}|_{\rm HS}$，则 $|\partial g|\le|\partial_A Z_p|$。选 $|b_k|\ge1/2$，沿第二槽第 $k$ 轴对 $s(z)$ 的差分分部，得到
$$
 \|g\|^2\le C\|(1+|s|)g\|\|\partial g\|
          \le C\sqrt{Ml}\|\partial_A Z_p\|.
$$
位移代表在支撑上无绕行。写 $x_p=\|Z_p\|/\sqrt{Ml}$，可得 $x_1\le C$ 且
$$
 x_p^2\le C(p/\rho)x_{p-1}+C(C'p/\rho)^p .
$$
取 $P=\lceil\log(2+\rho)\rceil$，$D=C''P/\rho<1$。在 $2\le p\le P$ 用 $x_p^2\le D x_{p-1}+D^2$，归一到 $y_p=x_p/D$ 后 $y_p^2\le y_{p-1}+1$，故 $y_P\le C$，因为 $(1/D)^{2^{1-P}}$ 一致有界。环带内部 $Z_P=T$，即（FV14）。

## FV.7　带符号核和时间费用

用 $\mathcal B^0(z;w)$ 表示 [VS6](../wilson-vertex-2026-12-21/Vertex_symbol.md) 的齐次远场主项，以**起点**位移 $z$ 计算，设其零点为零。它是奇核，格特解 $\mathcal B$ 与它相差 $O(|w|(1+|z|)^{-4})$。取 $r_0=\lfloor R/l^3\rfloor$，定义
$$
 G_0(z;w)=\mathbf1_{|z|\le r_0}s(z)^2\mathcal B^0(z;w),\qquad
 F(z;w)=\tfrac12 \varphi(z/R)(\Delta_0^{-1}G_0)(z;w),
$$
$\varphi$ 光滑偶，半径 $1/25$ 内为一，$1/14$ 外为零。全格逆仅用于相对位移测试。由 VJ.4 的 Green 核及一阶差分界，
$$
 |F(z;w)|\le C l |z| |w|,\qquad
 |\partial F(z;w)|\le C l |w|,\qquad \|F\|_2\le C R^3 .
$$
确实 $\Delta_0^{-1}G_0$ 的一阶差分只需估计 $(1+|z|)^{-3}$ 与截断的 $(1+|z|)^{-1}$ 卷积。每个以原点为中心、半径 $d$ 的二进壳上，平移后的前一因子和至多 $Cd$，故得到对数界。奇性处理原点，无差分核在 $B_R$ 中同样估计为 $C R$。于是
$$
 G=2\Delta_0 F=G_0+E_{\rm out},\qquad
 |E_{\rm out}(z;w)|\le C|w|r_0^3/R^4
$$
且误差只在 $|z|\asymp R$。因为 $\sum_z |G_0|\le C r_0^3|w|$，离开支撑后核及其梯度分别为 $O(r_0^3/R^2)$ 和 $O(r_0^3/R^3)$。

由（FV11），在半径 $\rho$ 的壳上 $E_F$ 总范数除以 $\sqrt M$ 至多 $C l^3\rho^2/L$。与（FV14）配对再对壳求和，除以 $M$ 的总误差至多 $C l^{9/2}R/L=o(1)$。外截断误差同样以（FV14）支付，至多 $Cl^{3/2}(r_0/R)^3=o(1)$。所以（FV9）给出
$$
 M^{-1}\langle T,Z(G_0)\rangle
 =M^{-1} E\sum_t\gamma_t\langle V(\cdot;b_t),F(\cdot;b_t)\rangle+o(l).
$$
对平坦源按 $V=2\Delta_0\mathcal B$ 紧支分部，外截断误差在该配对里至多 $C(r_0/R)^3|b_t|^2$。将 $\mathcal B$ 换成 $\mathcal B^0$ 的误差可和。于是记
$$
 \mathcal L_s=M^{-1} E\sum_t\gamma_t
    \sum_{|z|\le r_0}s(z)^2|\mathcal B^0(z;b_t)|^2 ,
$$
上式右侧为 $\mathcal L_s+o(l)$。按左侧原配对用 Cauchy，第一份以 $sT$ 收费，乘 $\zeta_t(x)$；第二份乘 $\zeta_t(y)$ 并用 $\gamma_t^2\le\gamma_t$。两个平移平方和均为一，得到
$$
 \mathcal L_s\le\sqrt{J_b\mathcal L_s}+o(l),\qquad
 \mathcal L_s\ge\frac{7 A}{3\pi^2}\log r_0-O(1).
 \tag{FV15}
$$
第二式是 VS7 的角积分，适用于任意方向的主齐次项。迹版本把四个方向配对先相加再用 Cauchy，主系数改为 $10A/\pi^2$。因 $\log r_0\sim\log W$，由（FV4）及内区帽逼近得到（FV3）的前两式。

（507）版本沿用原证明的有限个分离区间及第二臂时间反射。取 $\chi<|\psi|$ 在支撑上有固定余量。$|x-t|\le CL=o(m)$，故在该中心的测试中 $m|\phi_e-\phi_f|\ge\chi_t |z_4|$，邻域还可用一个正常数控制 $|z_4|$。当 $\chi$ 不限于一时，Cauchy 之前以 $\chi_t$ 的一份给 $T$，保留另一份给平坦核，第一份用上述差分控制，第二份仍得 $\mathcal L_s$；这里 $\gamma_t=\chi_t^2Q_t^6$，用 $Q_t^{12}\le Q_t^6$。两臂和各区间先相加再用 Cauchy，得到（FV3）末式。在（501）的额外条件下，HC 的最优行费用仍是 $O(1)$，不影响对数主项。

**范围。** 三槽抵消和壳上估计将 $R^3=o(W)$ 的损失去掉至对数首项。此处 $W$ 仍只在同一先验好根预算内增长。没有将重叠的较小核再独立相加，也未将 $\log W$ 提高到 $\beta$。

