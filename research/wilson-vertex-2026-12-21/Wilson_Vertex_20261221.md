# Wilson 三阶顶角怎样迫使指定源跨轴传递

2026-12-21 · WS491–WS507 · PROVED-DRAFT / CONDITIONAL

**要排除的对象。** [上轮（479）](../wilson-ward-2026-12-21/Wilson_Ward_20261221.md) 要求源外低曲率区有正量的空间响应。单独使用规范旋转，按起点时间差加权的逐行最小费用可以只有常数量级。本轮在同一 Wilson 后验上推出两条更强的必要条件。第一，构型 Hessian 在真实时间差平方下也必须付对数费用。第二，任意实四维偏振的响应质量至少为总量的常数倍 $\log R/\beta$。这排除 $O(1/\beta)$ 量级的横向泄漏，但仍允许横向比例在极限中消失。下述证明不提供物理质量间隙。

## 1　记号和主结论

沿用 [WS470–479](../wilson-ward-2026-12-21/Wilson_Ward_20261221.md)。SU(2) 原格上自由边为单位三球，时间长 $3m$，空间周期 $N_i$，固定两端空间片，后验为归一化的 $e^{\beta W}$ 乘积 Haar，$W=\sum_p\operatorname{Tr}(P_p)/2$。$\dot U_e=h_eU_e$，$H=\operatorname{Hess}W$，$K=-H$。$G_b$ 是指定短臂源，$b/m\to a\le1/8$，内部规范不变且 $dG_b$ 在 $j>b+1$ 为零。$j$ 是到最近端片的距离，边取两端点最小值。$\Pi$ 是对离两端各 $m$ 步的两片取条件期望。记
$$
 \begin{gathered}
 \tau=(m-1)^2/(64\beta),\quad \sigma=\theta/\tau,\quad
 f=(\sigma+\delta_\rho d)^{-1}G_b,\quad h=df,\quad T=\nabla h,\\
 S_m=\Pi G_b,\quad d_m=\|S_m\|^2,\quad
 D_m=\|S_m-\Pi\sigma f\|^2,\quad
 M_m=m^2D_m/\beta,\quad N=E\sum_e|h_e|^2 .
 \end{gathered}\tag{491}
$$
$T_{ef}$ 是边对的三乘三颜色块。$\theta>0$ 固定。假设 $\beta\to\infty$，$m/\log(2+\beta)\to\infty$，三个空间周期都趋于无穷，$Q_\tau(G_b)\le K_*d_m$，$D_m\ge\delta d_m>0$，$K_*,\delta$ 固定。于是 $N\asymp M_m$。另用（474）的带根局部作用上界和相同增长参数。若要用（460）推出它，须保留（V3）、（V11）及 $\log(mN_1N_2N_3)\le C_0\beta$ 等前稿条件。这里没有从（70）推出这些输入。对所有固定 $\theta$ 均无 $D_m/d_m$ 正下界的子列另见（426）。

令 $W_0=\lfloor \min(\beta^{1/4},m,N_1,N_2,N_3)^\eta\rfloor$，$0<5\eta<\lambda<1$，前稿（474）另一个盒半径用指数 $\lambda$。下文
$$
 R\to\infty,\qquad R^3=o(W_0).
$$
例如 $m,\min_i N_i\gtrsim\sqrt\beta$ 时，给定 $0<\kappa<1/60$，可选 $\eta>12\kappa$，取 $R=\lfloor\beta^\kappa\rfloor$。该范围只为支付误差。

取内区 $I=[u,v]\Subset(a,1)$，$\ell=v-u$。$x\in I$ 表示起点折叠层号 $j_x/m\in I$，四轴朝正向，时间为第 4 轴。定义四乘四实 Gram 矩阵
$$
 \mathsf B_I(i,j)=M_m^{-1} E\sum_{x\in I}
      \langle h_{x,i},h_{x,j}\rangle.
$$
对有序边对 $e=(x,i),\,f'=(y,j)$，以 $z=y-x$ 表示起点位移，空间取短路，时间用原始层号之差，不折叠。以下 $f'$ 作输入边时亦简写 $f$。令
$$
 \mathsf J_I(R)=\frac1{M_m}E
 \sum_{\substack{x,y\in I,\ i,j\\ |z|_\infty\le R}}
       zz^\top\|T_{(x,i),(y,j)}\|_{\rm HS}^2 .
$$
内区可先缩小固定缓冲，最后再用逼近，所以改用边时间指标不影响下列下界。记 $e_4$ 为单位时间方向。

**结论一，构型导数在真实时间方向的费用。** 不附加 $R$ 与 $\log\beta$ 的下界也有
$$
 \liminf\frac{e_4^\top\mathsf J_I(R)e_4}{\log R}
       \ge \frac{\ell^2}{6\pi^2} .
 \tag{492}
$$
若另有 $\log(2+\beta)=o(R)$，则
$$
 \boxed{\qquad
 \liminf\frac{\lambda_{\min}(\mathsf J_I(R))}{\log R}
       \ge \frac{7\ell^2}{3\pi^2},\qquad
 \liminf\frac{\operatorname{tr}\mathsf J_I(R)}{\log R}
       \ge \frac{10\ell^2}{\pi^2}.
 \qquad}\tag{493}
$$
迹的结论不需要 $\log(2+\beta)=o(R)$。注意（492）只读一个方向，且不收同层项。

**结论二，任意方向都必须得到响应。** 无需 $\log(2+\beta)=o(R)$，有
$$
 \boxed{\qquad
 \liminf\frac{\beta\,\lambda_{\min}(\mathsf B_I)}{\log R}
 \ge \frac{\ell^2}{3\pi^2}.
 \qquad}\tag{494}
$$
每个格子规模可另选一个全局最小方向。这里先对真实响应取二阶矩再取最小本征值。逐点四个三维向量的 Gram 矩阵必有核，绝不能交换这两个操作。改用 $N$ 归一化时还须乘 $M_m/N$。证明见第 4–5 节。

## 2　从源外方程得到一个可解的相对位移方程

在三球构型空间写 $\mathscr L=\nabla_\rho^*\nabla$，作用于相应阶张量。物理格上的规范生成元为 $D\xi=\xi_x-\operatorname{Ad}_{U_e}\xi_y$，两端平均记 $M\xi$。令 $J_h b=[b,h]$ 逐边作用。真实构型 Hessian 满足 $TD=J_h M$。在两个源外槽同时作用，置 $\mathcal A=K+DD^*$。由 [VE1–2](Vertex_equation.md) 精确得到
$$
 \mathcal A T+T\mathcal A+
 \beta^{-1}[(\mathscr L+4+\sigma)T-2\mathcal R T]
   = \nabla_h H+\mathcal D+J_h M D^*+D M^*J_h^* .
 \tag{495}
$$
同边曲率和漂移修正 $\mathcal R,\mathcal D$ 的公式见 VE。补项把两槽的纵向退化变成有限程源。对全平坦背景，$\mathcal A$ 等于每个边方向上的正格 Laplacian。右侧对协变常标记 $w=(w_i)$ 记为 $V_{ij}(z;w)$。

[VS1–5](Vertex_symbol.md) 使用边中点相位 $p_i=2\sin(k_i/2)$，$d=|p|^2$，$Q_i=\cos(k_i/2)C(w_i)$，$C(v)b=[b,v]$，$S=\sum p_iQ_i$。取实空间核 $\mathcal B$，其对应的乘子为
$$
 \widehat{\mathcal B}_{ij}=-\mathrm i\,
 (Q_i p_j+p_i Q_j-\delta_{ij}S)/d,\qquad
 2\Delta_0\mathcal B=V .
 \tag{496}
$$
$\Delta_0$ 是正的相对位移格 Laplacian。若用起点相位，每块吸收 $\exp(\mathrm i k\cdot(\widehat j-\widehat i)/2)$。双横向投影 $P=1-pp^\top/d$ 给 $P\widehat{\mathcal B}P=\mathrm i PS/d$，为（HS8）对应块的三倍。该式只识别常系数特解，尚有调和余项，不能据此直接宣称真实 $T$ 等于 $\mathcal B$。

取固定 $0\le\chi\le1$ 光滑紧支于 $I$ 的内部，以（477）的门 $q_x$ 定义 $a_x=\chi(j_x/m)^2q_x^6$，
$$
 A_m=M_m^{-1} E\sum_x a_x|h_x|^2,\qquad
 A_{m,c}=M_m^{-1} E\sum_x a_x|\textstyle\sum c_i h_{x,i}|^2 .
$$
由（479）及好盒上 $q_x=1$，$A_m\ge(\int\chi)^2-o(1)$。以固定坐标路径从 $x$ 运到 $x+z$ 的伴随矩阵 $P_{x+z\leftarrow x}$，定义
$$
 \begin{aligned}
 M_{ij,s}(z)&= M_m^{-1}E\sum_x a_x
   (T_{(x,i),(x+z,j)}P_{x+z\leftarrow x})\otimes h_{x,s},\\
 \mathcal B_{ij,s}^{\,m}(z)&=M_m^{-1} E\sum_x a_x
             \mathcal B_{ij}(z;h_x)\otimes h_{x,s}.
 \end{aligned}
$$
这里的 $M_{ij,s}$ 与两端平均 $M$ 由下标区分。对 VE 中紧含在 $I$ 的缓冲区，用半径 $r=\lfloor R/10\rfloor$，有
$$
 \|2\Delta_0(M-\mathcal B^{\,m})\|_{\ell^2(B_r)}
 \le C(1+\sqrt U)/W_0 .
 \tag{497}
$$
$U$ 是（VE4）双门内、位移至多 $2r+6$ 的无权 Hessian 平方和除以 $M_m$。若只看 $44$ 块，只要算至少一槽沿时间的费用。若只看固定实偏振 $cc$，可用（VE10）的 $U_c$。方程来自配对后的一次分部和物理邻边平行性。它在 $\ell^2$ 计费中没有盒点数因子。

## 3　带一个方向权的调和余项和对数费用

令 $b'$ 为任意实单位向量，$s(z)=b'\cdot z$。为证（493），只需沿 $b'^\top\mathsf J_I(R)b'=O(\log R)$ 的子列工作。由 [VJ2](Vertex_strip.md) 得 $U=O(\log R)$。原因是薄条 $|s(z)|<1/5$ 内总有一根轴把最近邻移到条外。双槽物理 Laplacian 限制在条内有缺口 4。VJ 用门的高次幂吸收同层截断代价，剩下 $O(\beta e^{-cr})$，这一步用到 $\log(2+\beta)=o(R)$。边时刻与起点时刻相差一层时，VJ 可在 $I$ 内预留固定小缓冲。

证明（492）另有一个不花这项余差的办法。令 $b'=e_4$，只保留 $44$ 块。对 $x_4=y_4$、$f=(y,4)$，在 $y+\widehat4$ 取单点规范试探。该点关联的其他七条正向原边 $g$ 的起点全在 $y_4+1$。由于 $D\xi$ 在 $f$ 上是正交矩阵乘负号，$TD=J_h M$ 逐色给
$$
 \|T_{ef}\|_{\rm HS}^2\le
 C\sum_{g\ni y+\widehat4,\ g\ne f}\|T_{eg}\|_{\rm HS}^2
   +C\mathbf1_{\{e=f\}}|h_e|^2 .
 \tag{498}
$$
这里 $e$ 可沿任意轴，同层使 $e$ 只有等于 $f$ 才触及该顶点。转置后也控制第一槽沿时间的情形。每个输入只被有界次计数，故至少一槽为时间的无权费用由 $C(1+e_4^\top\mathsf J_I(R)e_4)$ 控制。现在用（VE9）。对迹下界，唯一未被径向权控制的位移为零。这时对任意 $f=(x,j)$ 取顶点 $x+\widehat j$ 的单点试探。其余关联边的起点全异于 $x$，故（498）换轴后直接用 $|z|^2$ 收费。这同样给出全 $U=O(\log R)$，不需要 $R$ 超过对数尺度。

**调和余项。** 对上述相应的块，$M$ 在 $B_r$ 上的无权及 $s$ 加权 $\ell^2$ 范数均为 $O(\sqrt{\log R})$，确实 $a_x>0$ 时有 $Q_x=Q_{x+z}=1$，故 Cauchy 给 $\sum_{B_r}|M|^2\le C(N/M_m)U$。加权时直接用 $b'^\top\mathsf J_I(R)b'$ 替换 $U$，只读 $44$ 块时无权用 $U_4$ 即可。对 $\mathcal B^{\,m}$ 由（VS6）也成立。把（497）残差在 $B_r$ 内用零边值的 $2\Delta_0$ 逆解掉。沿一维坐标线望远镜后求和给 Dirichlet 逆范数 $O(r^2)$。故此特解的无权及 $s$ 加权范数之和至多
$C R^3\sqrt{\log R}/W_0=o(\sqrt{\log R})$。剩下的调和场由（VJ6–8）在 $B_{r/\log r}$ 内满足
$$
 \|s(M-\mathcal B^{\,m})\|_2=o(\sqrt{\log R}).
 \tag{499}
$$
去掉的外环只占 $O(\log\log R)$ 的对数长度。在径向费用有上界的子列上可对四个 $s$ 同时使用（499）。

**把配对还原为真实 Hessian 的下界。** 取 $\mathcal C$ 为所用的轴对集合，$r'= \lfloor r/\log r\rfloor$，
$$
 L_s=M_m^{-1}E\sum_x a_x
  \sum_{z\in B_{r'},\,(i,j)\in\mathcal C}
     s(z)^2\|\mathcal B_{ij}(z;h_x)\|_{\rm HS}^2 .
$$
配对（499）与 $s$ 乘 $\mathcal B$ 的确定性线性系数，其范数 $O(\sqrt{\log R})$。于是将 $L_s$ 中平方的一份 $\mathcal B$ 换成 $T_{(x,i),(x+z,j)}P_{x+z\leftarrow x}$，误差为 $o(\log R)$。Cauchy 且 $a_x\le1$ 给
$$
 L_s\le \sqrt{b'^\top\mathsf J_I(R)b'}\,\sqrt{L_s}+o(\log R).
 \tag{500}
$$
若求迹，先把四份配对加起来再用 Cauchy。这里没有把配对张量 $M$ 的范数直接当成后验中的 Hessian 范数。

以起点位移替换中点只改变 $O(1)$，因为核的主项为 $O(|z|^{-3})$，位移偏差引起 $O(|z|^{-4})$ 的余项。由（VS6–7）的角积分，对全部轴对有
$$
 L_s=\frac{7A_m+2A_{m,b'}}{3\pi^2}\log R+o(\log R).
$$
这是对主齐次项的球面对称性，所取格子无需旋转对称。只取 $44$ 且 $s=z_4$ 时，主项的颜色向量为 $2n_4 h_{x,4}-n\cdot h_x$，$n=z/|z|$。球面四阶矩给
$L_s=(A_m+2A_{m,e_4})\log R/(6\pi^2)+o(\log R)$。代回（500），再让 $\chi$ 从内部逼近 $\mathbf1_I$，得到（492）及（493）。所有误差对单位 $b'$ 一致，故可选择最小本征方向。

**与逐行最小值分开。** 取 $w_{ef}=1+(x_4-y_4)^2$，$T_{0,e}$ 为 [HC2–3](../wilson-ward-2026-12-21/Ward_capacity.md) 的逐行最优解。若还可在同层嵌入边长为常数倍 $\beta^{1/3}$ 的三维盒，由（473）有 $M_m^{-1}E\sum_{x\in I,i,f} w_{ef}\|(T_0)_{ef}\|^2=O(1)$。对实际时间差权、实际局部窗口用反三角不等式，故当 $\log(2+\beta)=o(R)$ 时，
$$
 \boxed{\displaystyle
 \liminf \frac{E\sum_{x,y\in I,i,j,\ |z|_\infty\le R}
             z_4^2\|T_{ef}-(T_0)_{ef}\|_{\rm HS}^2}
                 {M_m\log R}
 \ge\frac{7\ell^2}{3\pi^2}.}
 \tag{501}
$$
只用（492）时可相应保留 $\ell^2/(6\pi^2)$。在全行 $w$ 范数下该差恰与最小行正交，在截断窗口不主张正交。时间窗口内两槽必位于同一臂。
若改按边的折叠层差来读（HF1），在第一臂就是 $z_4$，第二臂取绝对值之前可写成 $z_4+\mathbf1_{j=4}-\mathbf1_{i=4}$ 再整体反号。只用（492）时，第二臂用时间反射改为第一臂的正向边约定。反向时间边的切向变换是正交矩阵，完整构型 Hessian 是几何二张量，块范数在反向坐标下不变。两臂分别做证明时（500）的主系数按各臂实际的 $A_m$ 计算，相加后再用（479）。具体说，（479）的右端只读空间好根，两臂各自的 $q_x$ 在这些根都等于一（时间反射改变面下角至多一步，$4W_0$ 到 $3W_0$ 有余量）。无需每臂各有正下界。对（493）中的时间方向同理。故这两种下界都可用于折叠时间。对（501）的旧最小行仍有 $(j_e-j_f)^2\le 2(1+(n_e-n_f)^2)$，不要求反射后它保持最优。反向变换仅用于时间权，不用它搬运同起点的轴组合 Gram 矩阵。

## 4　将构型导数下界转成响应本身的下界

**为何需要另一种测试。** 从 $\sum |z|^2\|T\|^2$ 的下界直接去掉距离权会损失 $R^2$。我们用加权散度将一个构型导数移到试验场上，散度的代价由物理旋度计。这样测试核可以再带一个小动量逆平方。

给定任意实单位向量 $c$，令 $h_{x,c}=\sum_i c_i h_{x,i}$，$T_{cc}(x,y)=\sum_{i,j}c_ic_j T_{(x,i),(y,j)}$。为证（494）只需考虑
$$
 P_c=\frac{\beta}{M_m}E\sum_{x\in I}|h_{x,c}|^2=O(\log R)
$$
的子列。由 [VC4a–c](Vertex_capacity.md) 的光滑投影版，
$$
 U_c\le C(1+P_c).
 \tag{502}
$$
具体地，在有缓冲的完整输出四槽上取 $cc^\top\otimes I_3$，它与构型协变导数的交换子逐点仅含四槽联络系数，诱导导数算子范数一致有界。将 $\nabla(P h)$ 换成 $P\nabla h$ 再付 $O(N)$ 平方费用即可。这里 $P$ 表示这一投影。VC 的高频衰减依赖源外距离和 $m/\log(2+\beta)\to\infty$，没有用 $m/\sqrt\beta\to\infty$。仅用一槽方程与投影响应直接配对会出现 $\sqrt{N_cN}$，不够。

取实的紧支矩阵核 $F(z;w)$，令它线性依赖于四个三维颜色向量组成的 $w=(w_i)_{i=1}^4$。令 $G=2\Delta_0 F$。支撑在 $B_r$ 内，颜色满足同时共轭等变性。用 $\|F\|_2$ 表示对位移及所有线性系数的平方和开根。由（VE10）及紧支分部，
$$
 \begin{aligned}
 L&=\frac1{M_m}E\sum_{x,z}a_x
 \left\langle T_{cc}(x,x+z)P_{x+z\leftarrow x},G(z;h_x)\right\rangle\\
 &=\frac1{M_m}E\sum_x a_x
     \langle V_{cc}(\cdot;h_x), F(\cdot;h_x)\rangle
     +O\left(\|F\|_2(1+\sqrt{U_c})/W_0\right).
 \end{aligned}\tag{503}
$$
取 [VD3–9](Vertex_diagonal.md) 的显式核已能给出常数 $1/(4\pi^2)$。下节再保留纵向扣除。

**散度付费。** 对每个起点 $x$ 和正交单位色 $b_l$，构造物理边场
$$
 Z^{x,l}_{y,j}=a_x c_j P_{y\leftarrow x}G(y-x;h_x)^* b_l .
$$
用构型空间中取向量值分量的平凡实导数 $d$，有
$d_f(h_{x,c}\cdot b_l)$ 等于各 $T_{(x,i),f}^* b_l$ 的 $c_i$ 加权和加同起点联络修正。后者只与 $G(0;h_x)$ 配对。以下取奇核，$G(0;w)=0$。因此（503）的第一行等于
$M_m^{-1}E\sum_{x,l}(h_{x,c}\cdot b_l)\delta_\rho Z^{x,l}$。
乘积三球上的加权 Bochner 恒等式给每个场
$$
 \|\delta_\rho Z\|^2
 \le\|\nabla Z\|^2+2\|Z\|^2+\beta E\langle Z,KZ\rangle .
$$
取核满足 $\|G\|_2=O(R)$、$\|\partial G\|_2=O(\sqrt{\log R})$。由（VE8）同样的估计，所有场的前两项之和除以 $\beta M_m$ 至多 $C R^2/W_0^2$。固定 $x$ 时，$a_x$ 与 $h_x$ 对物理输入 $y$ 是常量。搬回根标架，$K$ 与平坦 $K_0$ 的局部块相差至多 $C(1+R)/W_0^2$，故归一化的物理型误差至多 $C(1+R)R^2/W_0^2=o(1)$。用 $a_x^2\le a_x$ 和平坦旋度非负，得到
$$
 \begin{aligned}
 L^2 &\le P_c\left[\frac1{M_m} E\sum_x a_x
                    \mathcal K_c(G(\cdot;h_x))+o(1)\right],\\
 \mathcal K_c(G)&=\sum_l\left\langle
          (c_j G^* b_l)_j,\ K_0(c_j G^* b_l)_j\right\rangle .
 \end{aligned}\tag{504}
$$
此处 $K_0$ 是旋度平方，未加 $DD^*$。等式（495）中的补全只用于分子。以上为各根单独分部后再相加，没有要求不同根之间独立。

## 5　保留旋度平方后的角积分

以下是（504）的紧支对偶构造。先固定 $0<\epsilon<1$，最后才令它趋零。取 $k=\varrho n$，$n\in S^3$，$w'=(2cc^\top-I)w$，记
$$
 a(n)=1-(n\cdot c)^2,\quad b_\epsilon(n)=a(n)+\epsilon,\quad
 B_*(k;w)=-\mathrm i\, C(n\cdot w')/\varrho.
$$
由（496）或（VD1），$\widehat V_{cc}=2\varrho^2 B_*+O(|w|\varrho^2)$，同起点相位也满足这个余差。平坦旋度在物理偏振 $c$ 的乘子为 $\varrho^2 a(n)+O(\varrho^3)$，这从 $\sum_{i<j}|c_j(1-e^{-\mathrm i k_i})-c_i(1-e^{-\mathrm i k_j})|^2$ 直接得到。

在频率原点附近取光滑径向帽 $\xi_R$，在 $[2/R,1/4]$ 为一，支撑在 $[1/R,1/2]$，过渡区使用固定缩放。先定义
$$
 \widehat F_\infty(k;w)=\frac{\xi_R(\varrho) B_*(k;w)}
                               {2\varrho^4 b_\epsilon(n)},\qquad
 F(z;w)=\varphi(z/r) F_\infty(z;w),\quad G=2\Delta_0 F ,
$$
$\varphi$ 光滑偶，在半径 $1/4$ 内为一、半径 $1/2$ 外为零。核为实且奇，颜色等变。Plancherel 给 $\|F\|_2=O_\epsilon(R^3)$。对 $F_\infty$ 的 $j$ 阶格差分，在 $|z|\ge r/5$ 有界
$C_{\epsilon,L}R^{1-j}(1+|z|/R)^{-L}$，$0\le j\le3$，任意固定 $L$。确实频带 $\varrho\asymp l$ 贡献至多 $C_{\epsilon,L} l^{j-1}(1+l|z|)^{-L}$，从 $l\asymp1/R$ 开始求和，可先多取几次分部。故截断对 $G$ 的 $\ell^2$ 误差为 $O_\epsilon(R)$，对一阶差分的误差为 $O_\epsilon(1)$。未截断的 $G_\infty=2\Delta_0F_\infty$ 有相同的 $O_\epsilon(R)$ 范数及 $O_\epsilon(\sqrt{\log R})$ 一阶差分范数。截断对（504）中 $\mathcal K_c$ 的影响因此为 $o_\epsilon(\log R)|w|^2$，而 $V_{cc}$ 支撑固定，配对不受影响。下标 $\epsilon$ 表示先固定该参数。

以 $\fint$ 表示单位三球平均，定义
$$
 L_\epsilon(w)=\frac1{\pi^2}\fint
             \frac{|n\cdot w'|^2}{b_\epsilon(n)}\,dn .
$$
逐项作 Fourier 配对得到
$$
 \begin{aligned}
 \langle V_{cc}(\cdot;w), F(\cdot;w)\rangle
   &=L_\epsilon(w)\log R+O_\epsilon(|w|^2),\\
 \mathcal K_c(G(\cdot;w))
   &=\frac{\log R}{\pi^2}
      \fint\frac{a(n)|n\cdot w'|^2}{b_\epsilon(n)^2}\,dn
        +o_\epsilon(\log R)|w|^2
   \le L_\epsilon(w)\log R+o_\epsilon(\log R)|w|^2 .
 \end{aligned}\tag{505}
$$
系数是 $8|S^3|/(2\pi)^4=1/\pi^2$，8 来自李括号平方。径向积分为 $\int\xi_R^j\,d\varrho/\varrho=\log R+O(1)$，$j=1,2$。符号余项多一个动量幂，故可积。由（502）–（503）误差至多 $O_\epsilon(R^3\sqrt{\log R}/W_0)=o_\epsilon(\log R)$。因此记 $\overline L_\epsilon=M_m^{-1}E\sum_x a_x L_\epsilon(h_x)$，有
$$
 L=\overline L_\epsilon\log R+o_\epsilon(\log R),\qquad
 P_c/\log R\ge\overline L_\epsilon-o_\epsilon(1).
$$
第二式用（504），取非零 $\chi$ 时 $\overline L_\epsilon$ 有正下界。按 $c$ 轴和垂直子空间分解，$\fint (n\cdot c)^2/(1-(n\cdot c)^2)=1$，因为三球该坐标密度为 $2\sqrt{1-t^2}/\pi$。三个垂直分量的系数各为 $1/3$。所以
$$
 L_0(w)=\frac{|w|^2+2|\sum c_i w_i|^2}{3\pi^2}.
$$
两本征系数分别收敛，故对所有 $c$ 的二次型收敛一致。先取格子下极限，再令 $\epsilon\downarrow0$，最后令 $\chi$ 逼近区间指标。由 $A_m\ge(\int\chi)^2-o(1)$ 得（494）。这一步允许 $c$ 随序列变化，无需同一最小方向收敛。以上只求一种对偶给出的界，没有证明该常数是所有真实场的最佳常数。[VD10–15](Vertex_diagonal.md) 通过物理空间的椭圆核族独立算出同一系数。

## 6　固定空间及尚缺的估计

固定空间时（492）–（494）的四维角积分不可用。[VT](Vertex_toron.md) 在另一限序下给出检测整圈的条件。空间周期固定，令 $R_t=\lceil L_*\beta^{1/3}\rceil$，$L_*$ 充分大，$b_t$ 为该层所有直空间整圈到 $\{\pm1\}$ 的最大距离。两端为同一平坦片或其规范等价代表，$m/\sqrt{\beta}\to\infty$，$\log m=o(\sqrt\beta)$，保留（491）的费用、指定源及 WT.1 所需的（V1）、（V3）、（V11），取非空内区 $I$。该区有正比例响应，因为在（HF1）取仅在其内部从 0 升至 1 的确定性测试即得 $D_m\le C_I\beta m^{-2} E\sum_{e\in I}|h_e|^2$。则在略宽内区 $I'$ 有
$$
 \liminf\frac1N E\sum_{e\in I'} |h_e|^2
 \mathbf1\left\{\frac{\sum_{|k|\le11R_t} b_{n_e+k}^2}{22R_t+1}
            \ge c\beta^{-2/3}\right\}>0 .
 \tag{506}
$$
这里 $n_e$ 是原时间起点。先用块截断和一维平方估计迫使一部分带根柱付足代价，再以空间非零频的固定缺口将该代价转给整圈。该结论比单纯均方下界多了一项正份额要求。此前（490）的 $\beta^{-1/49}$ 上界比 $\beta^{-1/3}$ 宽，不能从二者推出矛盾。此处的常数不能随空间扩盒使用。

## 7　代回原式

取 $\psi$ 为紧支于 $(a,1)$ 的固定连续实函数，$\Phi(t)=\int_{-\infty}^t\psi$，$\phi_e=\Phi(j_e/m)$，$I_\psi=\int\psi$。定义实际确定性测试在（HF1）中的余量
$$
 \mathscr S_m(\Phi)=
 \frac\beta{2D_m} E\sum_{e,f}(\phi_e-\phi_f)^2H_{ef}(h_e,h_f)
 -I_\psi^2-\frac\sigma{D_m}\|\phi h\|^2 .
$$
在增长空间第 1 节假设下，另有 $\log(2+\beta)=o(R)$ 时，
$$
 \boxed{\quad
 \liminf\frac{\beta}{\log R}\,\mathscr S_m(\Phi)
 \ge \frac7{6\pi^2}\left(\int|\psi|\right)^2 .
 \quad}\tag{507}
$$
不加这一半径条件可用 $1/(12\pi^2)$ 替代 $7/(6\pi^2)$。这一步在有限格用原始确定性测试，未把未估速率的（441）极限乘以发散因子。

证明如下。由（HF1）有
$$
 2\beta\mathscr S_m(\Phi)
 \ge M_m^{-1}E\sum_{e,f}m^2(\phi_e-\phi_f)^2\|T_{ef}\|_{\rm HS}^2
 =:\mathscr J_m .
$$
只看 $\mathscr J_m=O(\log R)$ 的子列。取有限个彼此分离的闭子区间，其上 $|\psi|$ 有正下界。在每个区间内再留固定缓冲。令非负光滑 $\chi$ 紧支在这些区间的内部，并使 $\chi<|\psi|$ 在支撑上有固定余量。若 $\chi$ 大于一，先整体缩放再在双线性配对中恢复，前面的能量误差只依赖固定帽。分别在两臂按朝内的正向边计。对于起点在帽支撑上的输出和距离至多 $R$ 的输入，由一致连续性和 $R=o(m)$，
$$
 m|\phi_e-\phi_f|\ge \chi(j_x/m)|z_4| .
$$
在各支撑的稍大邻域还可用同样理由将 $\chi$ 换成某个正常数。故（497）–（499）所需的无权及单轴矩估计均可逐区间使用。采用同一 $\chi$ 的各段，先合并（500）之前的配对，再用 Cauchy。因 $a_x\le\chi^2$，把 $\chi$ 的一份分给 $z_4 T$，另一份留给 $z_4\mathcal B$，即得
$L_s\le\sqrt{\mathscr J_m L_s}+o(\log R)$，其中 $L_s$ 对所有分段、两臂求和。好根质量按（479）用完整的 $\chi$ 一次取得，因此
$\liminf L_s/\log R\ge 7(\int\chi)^2/(3\pi^2)$。只取 $44$ 时同理。由 $|\psi|>0$ 的开集内的紧逼近，可使 $\int\chi$ 任意接近 $\int|\psi|$，即证。对单段从零线性升至一的折线，也可直接在内部用（493）后逼近两端，得到同一常数。

所以若某个固定非平凡测试在同一源上满足 $\mathscr S_m=o(\log R/\beta)$，该逃逸子列即被排除。等号只在极限成立仍不够，需要速率。

**仍需突破的量级。** 在增长空间，（501）证明真实 Hessian 的时间费用含有逐行最小化看不到的对数项。但（HF1）按 $D_m$ 归一化后，在斜率为一的内区这一下界只给 $\log R/\beta$ 量级。（494）也允许趋零的横向比例。四个轴的二阶矩有下界不保证每个根的颜色满秩，更不保证不同壳的独立性。若把已经平坦化的核延长到额外尺度，必须重证这些尺度上的配对误差，几何级数个重叠窗口不能反复收取相同边对的费用。

下一步可以直接检测（503）的残差。记 $\mathcal R_c=2\Delta_0 M_{cc}-V_{cc}$，实际只需控制 $\langle\mathcal R_c,F\rangle$ 的负部及（504）的散度费用。现用的上界 $\|\mathcal R_c\|_2\|F\|_2$ 在低频损失 $R^3$。若能在同一源上保留带符号的背景项、构型导数项和运输误差，并构造能跨越局部低曲率盒的测试，才有可能提高量级。即使排除了本分支，仍须另行处理（426）及原物理限序。
