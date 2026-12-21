# Wilson 桥的两片条件谱和指定源的构型谱

2026-12-21 · WS508–WS524 · 有限格证明稿及有条件的渐近推论

**本轮主结果是（512）。** 它只用真实原作用、层的分离性和指定源的支撑。任取源外若干不交时间段，用段长作权。端点得分在两片条件算子上保留的低损耗信号，有一个由同一短臂源的构型预解给出的上界。所有段长都可以不同。右侧没有段数因子。这个比较给出（426）的一条充分条件，也给出不走（426）的序列必须满足的实测限制。没有从（70）无条件推出费用控制或排除全部序列。

## 1　只用两对空间片的量

取 [WS434–435](../wilson-schur-2026-12-21/Wilson_Schur_20261221.md) 的有限 SU(2) Wilson 桥。两端空间片固定，时间长 $3m$，空间周期 $N_i\ge4$。自由边为单位三球，$\rho$ 是积 Haar 乘 $\exp(\beta W)$ 归一化，$W=\sum_p\operatorname{Tr}(P_p)/2$，$H=\operatorname{Hess}W$。$j_e$ 是边端点到最近固定片的最小格步数。$L=\delta_\rho d$ 是构型标量算子，$Q_s(G)=\langle G,(1+sL)^{-1}G\rangle$。$G=G_b$ 为中心化的短臂源，$b\le m/8$，只读 $j_e\le b+1$ 的边。为使用空间片分离，下文取 $b+2\le u<v\le m$。令
$$
 \begin{aligned}
 X_t&=(\text{时间 }t,3m-t\text{ 的两张空间片}),\qquad P_t=E[\,\cdot\mid X_t],\\
 S_t&=P_tG,\qquad d_t=\|S_t\|^2,\qquad
 \tau=(m-1)^2/(64\beta),\\
 K_{uv}z&=E[z(X_u)\mid X_v],\qquad
 B_{uv}=1-K_{uv}K_{uv}^*,\qquad t_{uv}=(v-u)/m .
 \end{aligned}\tag{508}
$$
$X_t$ 在正文只含空间片，[FI](Feedback_innovation.md) 中的同名字母另含时间边。$K$ 的两侧取各自的真实边际，伴随为反向条件期望。由两张空间片分离出内柱，$S_v=K_{uv}S_u$，$d_t$ 不增。$0\le B_{uv}\le1$，其核仅为常数，因为固定有限格任意两片对的联合密度处处为正。逆和谱函数取中心化空间。$B$ 的谱变量 $1-q$ 中，$q$ 是条件算子的奇异值平方。这里没有时间齐次、独立臂或平稳真空假设。

## 2　有限格的预解比较

任取 $\sigma>0$。对同一个源定义
$$
 f=(\sigma+L)^{-1}G,\quad r=\sigma f,\quad h=df,\quad N=\|h\|^2,\qquad
 g_v=P_v\delta_\rho h=S_v-P_v r .
$$
对每个跳跃 $b+3\le j\le m$ 取分层乘子 $\ell_j$。它在空间边为 $\mathbf1_{j_e\ge j}$，在时间边为两个端点的空间乘子均值。写
$$
 Z_j=(\delta_\rho(\ell_j h),\sqrt\sigma\,\ell_j h),
 \qquad C_j^\circ=\beta E\sum_{\{e,e'\}}(\ell_j(e)-\ell_j(e'))^2H_{ee'}(h_e,h_{e'}).
$$
记 $\phi=\sum_j x_j\ell_j$。因 $h$ 精确、$(d\delta_\rho+\delta_\rho d+\sigma)h=dG$ 且 $\phi\,dG=0$，用 $\phi^2h$ 测该式，从 $\phi h$ 的加权 Weitzenböck 公式相减。乘子相对构型为常数，仅混合 Hessian 有差，得 [HF1](../wilson-filling-2026-12-21/Schur_Hessian.md) 的等式
$$
 \left\|\sum_j x_jZ_j\right\|^2+\|d(\phi h)\|^2
 =\sum_j C_j^\circ x_j^2,\qquad
 C_j^\circ\ge0,\qquad \sum_j C_j^\circ\le c_0\beta N,\qquad c_0=3/2 .
 \tag{509}
$$
每张磁面乘子恒定。跨跳跃的电面在较深空间边、较浅空间边和两条时间边上分别取 $1,0,1/2,1/2$，且只有一个跳跃非常值。因此不同跳跃无交叉，每张电面的任一空间边所接平方差之和为 $1+2/4=3/2$，任一时间边为 $2/4=1/2$。一个空间边最多属于两张电面，一个时间边最多属于六张。各混合块范数至多一，无序对均分 $2|a||b|\le|a|^2+|b|^2$ 得 $c_0=3/2$。取 $j\ge b+3$ 保证半格插值不碰源。

令 $x_j$ 支撑在 $u<j\le v$ 且总和为一，记 $Z=\sum x_jZ_j$。对 $a=a(X_v),z=z(X_u)$ 分部得
$$
 \langle Z,(a,0)\rangle=\langle g_v,a\rangle,\qquad
 \langle Z,(z,0)\rangle=0.
$$
于是对 $a-K^*a$ 及 Cauchy 不等式有
$$
 |\langle g_v,a\rangle|^2\le\|Z\|^2
 \|a(X_v)-(K^*a)(X_u)\|^2
 =\|Z\|^2\langle a,B_{uv}a\rangle .
$$
先取谱截断再取极限，在（509）优化或取等权 $x_j=1/(v-u)$，得到
$$
 \boxed{\quad
 \langle g_v,B_{uv}^{-1}g_v\rangle
 \le\left(\sum_{u<j\le v} (C_j^\circ)^{-1}\right)^{-1}
 \le\frac{\sum_{u<j\le v}C_j^\circ}{(v-u)^2}.
 \quad}\tag{510}
$$
若有 $C_j^\circ=0$，取该跳跃，右边第一个界读作零。全过程无需 $D_m=\|g_m\|^2$ 非零。

取任意段族 $\mathcal P$，要求跳跃集合 $(u,v]$ 两两不交，允许共享端片。令 $t_i=t_{u_i v_i}$，$Y_i=B_{u_i v_i}/t_i$，$\rho_0=\sum_i t_i>0$，$p_i=t_i/\rho_0$。于是
$$
 \sum_i p_i\langle g_{v_i},Y_i^{-1}g_{v_i}\rangle
 \le c_0\beta N/(\rho_0 m^2),\qquad
 \sum_i p_i\|S_{v_i}-g_{v_i}\|^2\le\|r\|^2 .
 \tag{511}
$$
对正算子 $Y$ 和 $z>0$，配方得
$\langle S,(1+zY)^{-1}S\rangle=\inf_w(\|S-w\|^2+z^{-1}\|Y^{-1/2}w\|^2)$。
用（511）的 $g$ 试探，取 $s=z\rho_0 m^2/(c_0\beta)$、$\sigma=1/s$。右边恰有 $\|r\|^2+\sigma N=Q_s(G)$。所以
$$
 \boxed{\displaystyle
 \sum_{i\in\mathcal P}p_i
   \langle S_{v_i},(1+zY_i)^{-1}S_{v_i}\rangle
 \ \le\ Q_{z\rho_0 m^2/(c_0\beta)}(G_b)
 \quad (z>0).}\tag{512}
$$
这是同一后验上的比较。既可单取一段，也可任意细分。若 $G$ 是不同端点方向的任意线性组合，仍在相同支撑内，故（512）也是方向矩阵的半正定序比较。不要将不同划分的左侧直接相加。对同一个 $z$ 及总长度，下界测试可取所有划分的上确界。
## 3　只用得分方差的判据

本节取 $d_m>0$，$s>0$ 任意，取非空段族且跳跃不交。更一般地，取任意概率权 $p_i>0$，令 $a=c_0\beta s/m^2$。直接对（510）逐段配方，取 $\sigma=1/s$，得
$$
 Q_s(G)\ge
 \sum_i p_i \langle S_{v_i},(1+a p_i B_i/t_i^2)^{-1} S_{v_i}\rangle
 \ge\sum_i \frac{p_i d_{v_i}}{1+a p_i(1-d_{v_i}/d_{u_i})/t_i^2}.
 \tag{513}
$$
这里 $B_i=B_{u_i v_i}$。第二个界由 $\|K^* S_v\|^2\ge d_v^2/d_u$ 及标量 Jensen 得到。由 $d_m>0$ 有 $d_u>d_v>0$，因为两对片的联合密度严格正。置
$$
 H_t=\frac{d_m}{d_t},\quad 0<H_t\le1,\quad H_m=1,\qquad
 \mathcal R_m=\frac1{m^2}\sum_{j=b+3}^{m}(H_j-H_{j-1})^{-1}.
$$
此处 $H_t$ 是标量，勿与作用 Hessian 混用。对任意划分有 $\mathcal R_m\ge\sum_i t_i^2/(H_{v_i}-H_{u_i})$，这是 Cauchy 和区间细分。取全体单跳，概率正比于 $(H_j-H_{j-1})^{-1}$。将（513）最右项除以 $d_m$，每项为 $p_i/(H_{v_i}+a/\mathcal R_m)$。故
$$
 \boxed{\quad
 \frac{Q_s(G)}{d_m}\ge \frac1{1+c_0\beta s/(m^2\mathcal R_m)} .
 \quad}\tag{514}
$$
还能对概率权精确优化。写 $q_s=Q_s(G)/d_m$，任意段族满足
$$
 q_s\ge \min_{0\le w\le1}
 \left\{ w+\frac1a\sum_i
 \frac{t_i^2(1-\sqrt{w H_{v_i}})^2}{H_{v_i}-H_{u_i}}\right\}
 \quad\text{若 }q_s\le1 .
 \tag{515}
$$
事实上，对 $p/(H_v+a p\Delta H/t_i^2)$ 减 $wp$，在 $p\ge0$ 上的最大值为 $t_i^2(1-\sqrt{wH_v})_+^2/(a\Delta H)$，$w=0$ 时按上确界读。$w$ 从零增加直到各段最优 $p$ 之和等于一，连续单调性给出这样的 $w>0$。由此全域 $w\ge0$ 的最小值就是（513）标量界的上确界。若 $q_s\le1$，极小点不会超过一。在 $H_v\le1$ 上用 $(1-\sqrt w)^2$ 代替分子再优化，恢复（514）。

**反向进入超低谱。** 设 $Q_\tau(G)\le K_*d_m$，$K_*$ 统一有界。令 $X=\tau L$，$\epsilon>0$，$s=A\tau$，$A\ge1$。写 $\alpha_m(\epsilon)=Q_\tau(\mathbf1_{[0,\epsilon]}(X)G)/d_m$。分谱段得
$$
 \alpha_m(\epsilon)\ \ge\
 \frac1{1+c_0 A/(64\mathcal R_m)}
 -K_*\,\frac{1+\epsilon}{1+A\epsilon}.
 \tag{516}
$$
因此若 $\mathcal R_m\to\infty$，先固定 $\epsilon,A$ 取格子下极限，再令 $A\to\infty$ 后令 $\epsilon\downarrow0$，得到
$$
 \boxed{\quad
 \lim_{\epsilon\downarrow0}\liminf_m\alpha_m(\epsilon)\ge1 .
 \quad}\tag{517}
$$
这正是（426）的结论。它没有假定 $D_m/d_m$ 消失。在 $\mathcal R_m$ 发散时，甚至可取 $\epsilon_m\downarrow0$、$\epsilon_m\mathcal R_m\to\infty$，用 $A=\sqrt{\mathcal R_m/\epsilon_m}$ 得同样下界。一个正长度区间的 $H_v-H_u=o(1)$ 已足够。许多很短的平缓段也可能使（517）成立。

反之，在 $\alpha_m(\epsilon_0)\le1-\delta$ 的子列上，取 $A$ 使（516）的误差至多 $\delta/2$。于是 $\mathcal R_m\le c_0 A(2/\delta-1)/64$。任意正长度区间必有 $H_v-H_u\ge t_{uv}^2/\mathcal R_m$。还有更强的测度结论。取 $b/m\to a_0$，$H_{\lfloor mt\rfloor}$ 的任一单调极限的分布导数为 $\mu$，绝对连续部分密度为 $w(t)$，则
$$
 \int_{a_0}^1 \frac{dt}{w(t)}\le\liminf_m\mathcal R_m
 \tag{518}
$$
沿该收敛子列成立，$1/0=+\infty$。确实对任意有限个不交连续点区间先用细分界，再在任一紧内区取端点避开原子的等距细网，Lebesgue 微分定理和 Fatou 给出（518），最后耗尽内区。奇异增长部分不能代替正的绝对连续密度。因而只靠跳变或 Cantor 型变化的极限会在相应收敛子列上强制（517）。这个密度由两片得分直接定义，不需要先构造带根稳定背景。

## 4　哪些两片谱可以带走信号

保留 $d_m>0$ 和 $Q_\tau(G)\le K_*d_m$。设每段 $u_i-(b+2)\ge\gamma m$，$\rho_0\ge\gamma>0$。在（513）取单段 $[b+2,u]$，$s=\tau$，用 $B\le1$，得 $d_u\le(1+c_0/(64\gamma^2))K_*d_m$。按 $p_i=t_i/\rho_0$ 混合，记
$$
 \nu(F)=d_m^{-1}\sum_i p_i\|\mathbf1_F(Y_i)S_{v_i}\|^2,
 \qquad Y_i=\frac{m}{v_i-u_i}(1-K_iK_i^*).
$$
其总质量介于 $1$ 与 $C_{\gamma,K_*}$ 之间。由 $\langle S_v,B S_v\rangle\le d_u-d_v$ 逐段望远镜，并用（512）控制另一头，
$$
 \int y\,d\nu(y)\le C_{\gamma,K_*}/\rho_0,\qquad
 \nu([0,\eta])\le (1+z\eta)\, Q_{z\rho_0 m^2/(c_0\beta)}(G)/d_m .
 \tag{519}
$$
若在上述 $\alpha_m(\epsilon_0)\le1-\delta$ 的子列，先取 $z$ 充分大使右侧的预解比不超过 $1-3\delta/4$，再取 $\eta$ 小、$B_*$ 大，得到
$$
 \boxed{\qquad \nu([\eta,B_*])\ge\delta/2 .\qquad}\tag{520}
$$
这对每格任取的所有上述划分一致。含义是按段长加权后，至少 $\delta d_m/2$ 的得分平方落在 $1-q\asymp(v-u)/m$。若对每个固定阈值的格子上极限再让阈值减至零得到的超低谱份额为零，则窗外质量可任意小。没有断言每段、每个本征态或整个转移谱都有同一损耗。若（426）仅以全列下极限失败，需先挑出有固定亏量的子列。

（512）还允许以逐段试探代替奇异值分解。对中心化的任意 $a_i(X_{v_i})$，用
$2\langle S_{v_i},a_i\rangle-\|a_i\|^2-(z/t_i)\|a_i(X_{v_i})-(K_i^*a_i)(X_{u_i})\|^2$
替代相应内积即得下界。把 $K_i^*a_i$ 换成任何预测量 $b_i(X_{u_i})$ 只会减小该下界。这样可以用两侧实际片的联合矩给出单向证据，不需要数值求病态逆，也不可将拟合的失败当成上界。
## 5　保留不同段读数的全部协方差

对（511）逐段配方会忘记各 $P_v r$ 读的是同一个 $r$。还可以一起配方。取任意实的中心化 $a_i(X_{v_i})$，记 $k_i=v_i-u_i$。由（510）并在段指标上作一次 Cauchy，
$$
 \left|\sum_i\langle g_{v_i},a_i\rangle\right|^2
 \le c_0\beta N\sum_i k_i^{-2}\langle a_i,B_i a_i\rangle .
$$
加上 $\langle r,\sum_i a_i\rangle$，再对两项作一次带权 Cauchy 即得
$$
 \boxed{\quad
 |\langle G,\sum_i a_i\rangle|^2
 \le Q_s(G)
 \left[\|\sum_i a_i\|^2+
 c_0\beta s\sum_i k_i^{-2}\langle a_i,B_i a_i\rangle\right].
 \quad}\tag{521}
$$
（513）的第一步也可从这里把第一项放宽成 $\sum_i\|a_i\|^2/p_i$ 后对各 $a_i$ 求最优得到。对任一可观测量，$\langle a_i,B_i a_i\rangle$ 就是从 $X_{u_i}$ 预测它的最小均方误差。可以用任意具体预测器给上界。若观测量不在同一格子上或来自不同端点后验，不能套用（521）。

用所有单跳 $j=b+3,\ldots,m$，置 $a_j=z_j H_j S_j$。若 $i\le j$，则 $E[S_i S_j]=d_j$。故归一化协方差为 $H_{\min(i,j)}$，且 $H_j^2\langle S_j,B_{j-1,j} S_j\rangle\le d_m(H_j-H_{j-1})$。记 $\Delta H_j=H_j-H_{j-1}$，$U_j=\sum_{i\ge j}z_i$，有
$$
 \boxed{\quad
 \frac{d_m}{Q_s(G)}\le
 \min_{U_{b+3}=1,\ U_{m+1}=0}
 \left\{H_{b+2}+
  \sum_{j=b+3}^m\Delta H_j
     [U_j^2+c_0\beta s(U_j-U_{j+1})^2]\right\}.
 \quad}\tag{522}
$$
这是仅含 $d_j$ 的三对角问题。可从最后一层起递推，令 $\mathcal D_{m+1}=+\infty$，$a_j'=c_0\beta s\Delta H_j$，则
$\mathcal D_j=\Delta H_j+a_j'\mathcal D_{j+1}/(a_j'+\mathcal D_{j+1})$。最小值为 $H_{b+2}+\mathcal D_{b+3}$。以 $z_j\propto1/\Delta H_j$ 试探并只用 $0\le U_j\le1$ 即得（514）。更一般地，若仅在 $u<j\le v$ 这样取 $z_j$，则（514）分母中的 1 可换成 $H_v$，同时把 $\mathcal R_m$ 改成局部和。若局部和发散且 $H_v\to H_*>0$，由（516）相同证明，超低谱份额至少 $1/H_*$。这会与 $K_*<1/H_*$ 冲突。

**再保留实际的反向预测。** 对每段定义
$$
 J_{uv}=\frac{H_v^2}{d_m}\langle S_v,B_{uv}S_v\rangle
 =H_v-H_u-\frac{H_v^2}{d_m}
  \left\|K_{uv}^*S_v-\frac{d_v}{d_u}S_u\right\|^2 .
$$
等号由将 $K^*S_v$ 投影到 $S_u$ 的直线得到。$0<J_{uv}\le H_v-H_u$。在（522）中，梯度项的 $\Delta H_j$ 可换成 $J_{j-1,j}$，势项仍取 $\Delta H_j$。递推只需将 $a_j'$ 换成 $c_0\beta s J_{j-1,j}$。甚至对任意不交段，取 $a_i=z_i H_{v_i}S_{v_i}$，$z_i\ge0$、总和一，则（521）的归一化第一项至多一，第二项为 $c_0\beta s\sum_i z_i^2J_{u_i v_i}/k_i^2$。优化 $z_i$ 得（514）、（516）–（517）可将 $\mathcal R_m$ 加强为
$$
 \mathcal R_m^{\rm pred}=\max_{\mathcal P}\sum_i\frac{t_i^2}{J_{u_i v_i}}\ge\mathcal R_m .
$$
这里没有宣称细分会提高新的和。计算时可用任一预测器的均方误差上界替换 $J$ 中对应的条件方差，配合不交区间的动态规划直接给出 $\mathcal R_m^{\rm pred}$ 的下证。若 $S_v$ 易于预测但最佳预测偏离 $S_u$ 张成的方向，单看 $d_t$ 会漏掉这部分信号。

**（521）的对偶意义。** 令 $P_{\rm near}$ 条件于所有 $j_e\le b+1$ 边，$F=\sum_i a_i$。因（521）对任意光滑中心化近端源都成立，故有
$$
 \min_{P_{\rm near}w=P_{\rm near}F}
  (\|w\|^2+s\|dw\|^2)
 =\sup_{G=P_{\rm near}G\ne0}\frac{|\langle G,F\rangle|^2}{Q_s(G)}
 \le \|F\|^2+c_0\beta s\sum_i k_i^{-2}\langle a_i,B_i a_i\rangle .
$$
这里 $w$ 取一阶 Sobolev 空间。将约束写成对稠密光滑近端测试的线性配对，在 $(1+sL)^{1/2}w$ 坐标中，右侧有限即这些配对在 $(1+sL)^{-1/2}G$ 的闭线性张成上为有界泛函。Riesz 表示给出最小范数解，常数方向因居中不贡献。此结论允许换一个具有相同近端条件期望的代表，不给原始 $F$ 本身的梯度上界。

**对照和可证伪的目标。** 若 $b/m\to0$ 且 $H_j=j/m$，则 $\mathcal R_m\to1$。取 $s=A\tau$，$A>0$ 固定。由（522）得到的归一化费用下界趋于
$\tanh(1/\sqrt{\xi})/\sqrt{\xi}$，$\xi=c_0 A/64$。事实上将 $U_j$ 放在 $(j-1)/m$，分片线性插值的导数平方积分乘 $\xi(1-1/m)^2$ 恰为对应差分和，前一项为左端点 Riemann 和，能量有界时其误差由 Cauchy 为 $O(1/m)$。起端可用常数一延拓。极小解是 $\sinh((1-t)/\sqrt{\xi})/\sinh(1/\sqrt{\xi})$，代入或分部即得。反向由该解缩放到实际区间后采样。$A=1$ 时这一必要下界约为 $6.53$。这只是给定方差轮廓下的条件性数值。即使 $K_*$ 有界，也没有理由自动小于它。

## 6　回到（507）并区分两种余量

这一节恢复原来的整层跳跃 $\ell_j=\mathbf1_{\{j_e\ge j\}}$，$j=b+2,\ldots,m$，同样恢复对应的 $Z_j,\phi$，费用记 $C_j$，与前面的半格 $C_j^\circ$ 有别。取 $D_m=\|P_m\delta_\rho h\|^2>0$。原（507）只扣除末端投影和零阶项。[FB4](Feedback_balance.md) 表明，在 $N\le K m^2 D_m/\beta$ 下，固定非零紧支斜率留有正比例的空档，原余量有严格正常数下界。故上轮建议的原余量小量目标在这些条件下不能成立。这个障碍与颜色无关。

换用 [FI1–8](Feedback_innovation.md) 中整层尾条件期望的图范数，$Y_t$ 是投影向量，$A_t=\|Y_t\|^2$，$\mathfrak B_j=A_j+\gamma_j$，$L_j=(1/A_j-1/A_{j-1})^{-1}$。有 $D_m\le A_j<A_{j-1}$、$L_j\le\mathfrak B_j\le C_j$。只投到所有 $Y_t$ 的线性张成时，$Z_j$ 的投影为
$(A_{j-1}Y_j-A_jY_{j-1})/(A_{j-1}-A_j)$，
可用 $\langle Y_s,Y_t\rangle=A_{\max(s,t)}$ 和（FI3）逐项核对。这些投影互相正交且平方范数为 $L_j$。全部图测试把它提高为 $\mathfrak B_j$，得到
$$
 \begin{aligned}
 D_m(1/A_v-1/A_u)
 &=\sum_{u<j\le v}\frac{D_m}{C_j}
 +\sum_{u<j\le v}\frac{D_m(\mathfrak B_j-L_j)}{L_j\mathfrak B_j}
 +\sum_{u<j\le v}\frac{D_m(C_j-\mathfrak B_j)}{\mathfrak B_j C_j},\\
 \sum_j(C_j-\mathfrak B_j)x_j^2
 &=\|d(\phi h)\|^2+\|(1-P_{\mathcal E})\sum_j x_j Z_j\|^2 .
 \end{aligned}\tag{523}
$$
第三项与第二项可同时计算。第三项至少为 $D_m^{-1}\|d(\phi h)\|^2$，取 $x_j=D_m/C_j$ 于段内，余处零。按（491）、（474）和 [FK10–11](Feedback_kato.md) 的增长条件，$\mathsf T=\min(\beta^{1/4},m,N_i)$、$\log(2+\beta)=\mathsf T^{o(1)}$，全臂第三项至少 $c\log\mathsf T/\beta$。若只用原（507）的条件和其固定测试，因原证明只用了外微分项，可把（507）左侧中的余量换成 $\sum(C_j-\mathfrak B_j)x_j^2/D_m$，保留其相同系数。此项不再有（FB4）那种纯空档障碍。

**为何区分有用。** 对照取一维两端钉住的高斯链，精度 $\beta$ 乘离散 Dirichlet Laplacian，源为首个自由变量，时间单向，$f$ 线性、$h$ 确定。此时 $d(\phi h)=0$，且 $Z_j-Y_j$ 的标量分量为 $-\beta h_j(x_{j-1}-E_j x_{j-1})$，一形式分量只有 $\sqrt\sigma h_j$ 在第 $j$ 槽。它恰为 $(1-Q_j)B_{j-1}(-\beta h_j x_{j-1}-\sigma h_j x_j)$，此处 $B_{j-1}$ 为（FI1）的图嵌入。因此所有 $C_j=\mathfrak B_j$，新余量可以严格为零。这个对照不具有 Wilson 顶角。

最后，令 $T_{uv}=T_v\cdots T_{u+1}:\mathcal H_u\to\mathcal H_v$ 为（FI2）的图收缩，$\mu_{uv}$ 是 $T_{uv}^*T_{uv}$ 在 $y_u/\sqrt{A_u}$ 上的谱测度。则
$$
 \boxed{\quad
 (1/A_v-1/A_u)^{-1}
 \le\mathfrak B_{uv}:=A_u\int\frac q{1-q}\,d\mu_{uv}(q)
 \le \left(\sum_{u<j\le v}\mathfrak B_j^{-1}\right)^{-1} .
 \quad}\tag{524}
$$
左边是 Jensen。右边用（FI6–8）把单跳换成整段。具体地，$B_v\mathcal H_v$ 以及 $\overline{(1-Q_v)B_u\mathcal H_u}$ 为正交子空间，都在 $\mathcal E$ 内，后一点由 $Q_tB_u=B_tT_{ut}$ 逐层相减。对段内任意总和一的线性组合 $\sum x_j Z_j$，投到前者得 $Y_v$，与后者生成元的配对为 $-\langle y_v,T_{uv}z\rangle_v$。所以投到两者的平方和是 $\mathfrak B_{uv}$。投到 $\mathcal E$ 的代价为 $\sum x_j^2\mathfrak B_j$，取最小值即证。分母为零时按（FI6）处理。

以（519）的段长权混合 $\mu_{uv}$，将谱推至 $y=(1-q)/t_{uv}$。若 $N\le K m^2D_m/\beta$，则在该内区，$y$ 和 $1/y$ 的一阶矩均一致有界。事实上 $\sum C_j\le 3\beta N$ 由整层电面计数，$\sum_{j=b+2}^u1/C_j\le1/A_u$ 给出 $A_u\le C_\gamma D_m$。正矩由 $A_u-A_v$ 望远镜，逆矩为 $\sum_i t_i^2(1+\mathfrak B_{u_i v_i}/A_{u_i})/\rho_0$，写 $k=v-u$，用（524）和 $\mathfrak B_{uv}\le k^{-2}\sum C_j$ 即得。这个图谱结论依赖 $D_m$ 条件。普通两片谱（512）不依赖它。不同尺度的增益不能重复累加。

**尚缺的动力学。** 要针对（70）取得矛盾，需要对原端点及可行速度建立同权的费用控制，并独立限制（517）或（520）的信号。固定空间 [FT](Feedback_toron.md)、[FC](Feedback_count.md)、[FO](Feedback_odd.md) 显示，长桥可能确实保留近乎不动的中心标签，不能假定超低谱不存在。增长空间的 [FV](Feedback_vertex.md)、[FSH](Feedback_shell.md) 和 [FK](Feedback_kato.md) 仍没有把第三项提高为足够大的常数。上述算子分别是构型生成元、条件期望及其图范数版本，均不直接等于物理时间转移。
