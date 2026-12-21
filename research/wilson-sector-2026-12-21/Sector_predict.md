# 附录 SP　重叠时间段的最优预测与条件构型预解

**有限格证明稿。** 沿用 WS508–522。所有内积均含同一 Wilson 后验。第一部分允许每个跳跃使用全部后续空间片的加性测试，并给出最优消元。第二部分保留（509）的真实构型导数，得到可以按互相隔开的块同时扣除的预解损耗。两部分不要求扩盒或固定空间，不要求 $D_m>0$。没有把这些估计解释成物理谱隙。

## SP.1　重叠分配不必按段数付费

写 $p=b+3$，$j,t=p,\dots,m$，$\lambda=c_0\beta s$，$c_0=3/2$。$\ell_j$ 是（509）的时间边半格插值。$r=(1+sL)^{-1}G$，$h=s\,dr$，$W_j=\delta_\rho(\ell_jh)$。$X_t$ 只含两张空间片，$K_t=K_{t-1,t}$，$B_t=I-K_tK_t^*$，$\|z\|_{B_t}^2=\langle z,B_tz\rangle$。所有空间片函数居中。取任意正定实矩阵 $\Theta$，对角为一。允许取
$$
 f_j=\sum_{v=j}^m a_{jv}(X_v),\qquad
 b_j\in L^2_0(X_{p-1},\ldots,X_{j-1}),\qquad
 F=\sum_j f_j,\qquad P_j=f_j-b_j .
$$
例如任意重叠段 $(u_i,v_i]$ 上的 $a_i(X_{v_i})$ 可按任意有符号权分配给 $u_i<j\le v_i$，只需各段权和为一。若直接检验给定的具体预测器，下面的（SP1）仍允许每个 $b_j$ 使用更早的空间片以及 $\ell_j=0$ 的其他原边。

对构型分部，$\ell_j$ 在 $f_j$ 读的所有槽上为一，在 $b_j$ 读的槽上为零。因此
$$
 \langle G,F\rangle=\langle r,F\rangle+\sum_j\langle W_j,P_j\rangle .
$$
将（509）极化并与 $\Theta$ 收缩，右端只有对角。特别地
$\sum_{jk}\Theta_{jk}\langle W_j,W_k\rangle\le c_0\beta\|h\|^2$。
与 $Q_s(G)=\|r\|^2+s\|dr\|^2$ 一起使用 Cauchy 得
$$
 \boxed{\quad |\langle G,F\rangle|^2\le Q_s(G)
 \left[\|F\|^2+\lambda\sum_{jk}(\Theta^{-1})_{jk}\langle P_j,P_k\rangle\right].\quad}\tag{SP1}
$$
这一步也适用于任意联合未来函数 $f_j(X_j,\ldots,X_m)$。光滑函数稠密，结论延拓至平方可积函数。$\Theta=I$ 且段不交时，对 $u_i<j\le v_i$ 取 $f_j=a_i(X_{v_i})/k_i$、$b_j=(K_{u_i v_i}^* a_i)(X_{u_i})/k_i$，未用跳跃取零，即恢复（521）。若允许读取至 $X_{j-1}$ 的全部过去片，最佳预测器可进一步降低分母。若段重叠，同一跳跃上的预测误差必须先加起来再平方，不能把各段各自的平方直接相加。

## SP.2　完整单片空间上的精确消元

定义
$$
 u_t=\sum_{i,j<t}\Theta_{ij},\qquad v_t=\sum_{j<t}\Theta_{jt},\qquad
 \kappa_t=\frac{\lambda}{\lambda+u_t-v_t^2}.
$$
每个 $q_t\in L^2_0(X_t)$ 自由，记 $g_t=q_t-K_{t+1}^*q_{t+1}$，末端取 $g_m=q_m$。这里 $g_t$ 是测试变量，与（510）的读数无关。则
$$
 \boxed{\quad Q_s(G)\ge\sup_{q\ne0}
 \frac{|\langle S_p,q_p\rangle|^2}{
 \|K_p^*q_p\|^2+\displaystyle\sum_{t=p}^m
 \big[\lambda\|g_t\|_{B_t}^2+\kappa_t\|q_t+v_tg_t\|_{B_t}^2\big]} .\quad}\tag{SP2}
$$
右端恰为（SP1）中全部加性分配及指定过去空间片预测器的最佳商，固定 $\Theta$。无需使 $\Theta$ 或各层的条件算子交换。

**证明。** 令 $\mathcal L_t=\sigma(X_{p-1},\dots,X_t)$，记
$I_t z=z(X_t)-(K_t^*z)(X_{t-1})$。分离性使其为 $\mathcal L_t$ 的鞅差，$\|I_t z\|^2=\|z\|_{B_t}^2$。对 $j\le t$ 令
$$
 x_{jt}=\sum_{v\ge t} K_{tv}^* a_{jv},\qquad K_{tt}=I .
$$
这些变量独立可选，因为 $a_{jt}=x_{jt}-K_{t+1}^*x_{j,t+1}$。从第 $j$ 步起，$f_j$ 的第 $t$ 个鞅差为 $I_t x_{jt}$。在 $t<j$ 的所有步以及初始 $\mathcal L_{p-1}$ 上，$P_j$ 的分量由 $b_j$ 自由调整。对每个 $t$ 分别最小化二次型。前 $t-p+1$ 行已固定时，对其余行配方给出的系数矩阵是 $(\Theta_{\le t,\le t})^{-1}$，这是逆矩阵的 Schur 补。最优自由行是固定行的实线性组合，确实可用过去预测器实现。

令 $g_t=x_{tt}$，$c_t=\sum_{j<t}x_{jt}$，$c_p=0$。再固定这两个量并优化前 $t-p$ 行，所得矩阵是
$$
 \begin{pmatrix}u_t&v_t\\v_t&1\end{pmatrix}^{-1}.
$$
这是线性约束下的最小范数公式，约束矩阵两行分别为前面各行之和与末行。故第 $t$ 步的最小预测代价为
$$
 \|g_t\|_{B_t}^2+\frac{\|c_t-v_tg_t\|_{B_t}^2}{u_t-v_t^2} .
$$
$t=p$ 只留第一项。上述最小化在每个 $I_t$ 的像中由有限实线性组合达到，不用求条件算子的逆。

从 $g_t$ 向前递推 $q_t=g_t+K_{t+1}^*q_{t+1}$。由 $a_{jt}$ 望远镜得
$$
 F=\sum_t g_t(X_t)+\sum_{t>p} I_t c_t
   =(K_p^*q_p)(X_{p-1})+\sum_t I_t(q_t+c_t).
 \tag{SP3}
$$
$G$ 的支撑和片的分离性给 $\langle G,I_t z\rangle=0$。因此分子变成 $|\langle S_p,q_p\rangle|^2$。对 $c_t$ 配方，最优值由
$$
 c_t=\frac{\lambda v_t g_t-(u_t-v_t^2)q_t}{\lambda+u_t-v_t^2}
$$
达到，得到（SP2）。特别地，$\Theta=I$ 时 $v_t=0$，$\kappa_t=\lambda/(\lambda+t-p)$。相比只在（521）中取全部单跳，原先的系数一降到 $\kappa_t$。当 $\lambda\asymp m^2$ 时，对角方案这一改进至多是相对 $O(1/m)$。

**联合未来函数也不会再提高（SP1）的最优值。** 对一般 $f_j$，置 $g_j=E[f_j\mid X_j]$。由 Markov 分离，
$E[f_j\mid\mathcal L_j]=g_j$。对 $j<t$，把 $f_j$ 在第 $t$ 步的鞅差正交投到 $\overline{I_tL^2_0(X_t)}$，记为 $I_t x_{jt}$。有限格的相邻片联合密度光滑且处处正，在紧空间上相对两边际乘积有严格正下界，故 $B_t$ 在中心化空间有正下界，像闭。每一步对所有行用同一投影只会降低正二次型，$F$ 的平方范数也只会降低，初始分量和分子不动。投影后的数据由上面的三角反演重建，因而允许任意联合未来测试也得到（SP2）。这里不要求该正下界随格子一致。

## SP.3　只用方差轮廓的版本

若 $d_m>0$，写 $Y_t=H_t S_t$，则 $E[Y_iY_j]=d_m H_{\min(i,j)}$，$\langle G,Y_t\rangle=d_m$。只取 $Y_t$ 的线性组合，预测器也限于相应过去的线性组合。此时在上述证明中以 $Y_t-Y_{t-1}$ 代替 $I_t$，以恒等映射代替系数的反向传递，便有
$$
 \boxed{\quad
 \frac{d_m}{Q_s(G)}\le
 \min_{U_p=1,\ U_{m+1}=0}
 \left\{H_{p-1}+\sum_{t=p}^m\Delta H_t
 [\lambda z_t^2+\kappa_t(U_t+v_t z_t)^2]\right\},
 \qquad z_t=U_t-U_{t+1}.
 \quad}\tag{SP4}
$$
只用了线性投影，未假定 $E[Y_t\mid X_{t-1}]=Y_{t-1}$。取 $\Theta=I$ 就严格改进（522），只要有至少两跳。确实（522）的正系数三对角极小解在内部严格为正，用该解试探即可。一般 $\Theta$ 不保证逐一更好，故应取最小值。

$\Theta$ 的优化本身可降为一个实状态。可行参数的闭包恰为
$$
 u_p=0,\qquad |v_t|\le\sqrt{u_t},\qquad u_{t+1}=u_t+2v_t+1.
 \tag{SP5}
$$
将 $\Theta$ 表示为单位向量的 Gram 矩阵，$u_t$ 是此前向量和的平方范数，$v_t$ 为其与新向量的内积。反过来总能在二维平面逐步选取该内积。半正定矩阵用 $(1-\epsilon)\Theta+\epsilon I$ 逼近，已消元的（SP2）、（SP4）对固定试探连续。不能直接在（SP1）对奇异矩阵取伪逆并忽略值域条件。

## SP.4　保留真实 Wilson 生成元的非负余量

回到（SP1），这次允许 $0<\Theta_{jj}\le1$，仍取正定。令 $\ell(e)=(\ell_j(e))_j$。每张跨所选跳跃 $j$ 的电面 $a$ 记 $j(a)=j$，$H^a$ 为其单面 Hessian。用 $w_{ae}=3/4$ 于其空间边，$1/4$ 于其时间边，定义
$$
 \begin{aligned}
 \mathscr P_a(z)&=\sum_{e\subset a}w_{ae}|z_e|^2
 -\sum_{\{e,f\}\subset a}
 (\ell_j(e)-\ell_j(f))^2 H^a_{ef}(z_e,z_f),\\
 D_e&=1-\frac1{c_0}\sum_{a\ni e}\Theta_{j(a)j(a)}w_{ae}
       +\frac{\ell(e)^\top\Theta\ell(e)}{\lambda},\\
 \mathfrak a_\Theta(w)&=
 s E\sum_e D_e |d_e w|^2
 +\frac{s}{c_0}E\sum_a\Theta_{j(a)j(a)}\mathscr P_a(dw)
 +\frac{s^2}{\lambda} E\sum_{jk}\Theta_{jk}
      \langle d(\ell_j dw),d(\ell_k dw)\rangle_{\rm lat}.
 \end{aligned}\tag{SP6}
$$
所有电面和只计上述跨跳跃电面。由（509）的单面计数，$\mathscr P_a\ge0$ 且 $D_e\ge0$。最后一项逐无序边对也非负。不同边的混合块为
$(\ell_j(f)-\ell_j(e))\nabla_e d_f w$，同边为零。用这些平方项在光滑函数上定义闭包，记对应的非负自伴算子为 $\mathcal A_\Theta$。闭性可由正权一阶项、有限个混合导数各自的可闭性得到。确实有限固定格上 $D_e>0$，因为若 $\ell(e)=0$，该边只可能在所选跳跃的最外侧作为较浅空间边，至多付一次 $3/4$。光滑系数的单面项由一阶项控制。这里的 $D_e$ 下界无需一致。

将（509）极化后**保留所有项**，即有
$$
 Q_s(G)=\|r\|^2+\mathfrak a_\Theta(r)
 +\frac1\lambda\sum_{jk}\Theta_{jk}\langle W_j,W_k\rangle .
 \tag{SP7}
$$
确实 $h=s\,dr$，$\sigma=1/s$，收缩后的右端为
$\sum_j\Theta_{jj} C_j^\circ$。将它从 $s\|dr\|^2$ 扣去 $1/\lambda$ 倍时，正好留下（SP6）第一项的前两项及全部单面余量。$\sqrt\sigma\,\ell_j h$ 分量给 $D_e$ 中的末项。由（SP7）对 $r$ 和 $W$ 分别作带权 Cauchy 即得
$$
 \boxed{\quad
 |\langle G,F\rangle|^2\le Q_s(G)
 \left[\langle F,(1+\mathcal A_\Theta)^{-1} F\rangle+
 \lambda\sum_{jk}(\Theta^{-1})_{jk}\langle P_j,P_k\rangle\right].
 \quad}\tag{SP8}
$$
这是同一个有限格上的构型预解。若采用（SP2）的最优分配，可将（SP2）分母再扣去
$\langle F,\mathcal A_\Theta(1+\mathcal A_\Theta)^{-1}F\rangle$，
其中 $F$ 必须取（SP3）所给的同一试探。这样得到下界，未声称仍为新分母的最优配置。对（SP4）同理，须把扣项再除以 $d_m$。

**一个量纲差别。** 取 $\Theta=(1-\gamma)I+\gamma\mathbf1\mathbf1^\top$，$0<\gamma<1$。记 $n(e)=\sum_j\ell_j(e)$，则
$$
 sD_e\ge\frac{\gamma n(e)^2}{c_0\beta},\qquad
 \sum_{jk}(\Theta^{-1})_{jk}\langle P_j,P_k\rangle
 \le(1-\gamma)^{-1}\sum_j\|P_j\|^2 .
 \tag{SP9}
$$
对 $n(e)\asymp m$ 的边，仅比较 $s D_e$ 中来自半格插值的二次部分 $\ell(e)^\top\Theta\ell(e)/(c_0\beta)$，固定 $\gamma$ 时这一部分为 $m^2/\beta$ 量级，取 $\Theta=I$ 则为 $m/\beta$ 量级。这里没有估计其余两项之和。不能只用这个时间比宣称净改进，因为预测罚项也可能增大。

## SP.5　按条件块逐一计算可加的损耗

取一组原边块 $A$，任意两块之间没有共同的基本面，$\mathscr O$ 是全部块外边生成的条件域。固定外部构型后，不同块按真实条件 Wilson 密度相互独立。对每个块取
$$
 \mathfrak a_A(w)=s E_A\sum_{e\in A}D_e |d_e w|^2 ,
 \qquad \mathcal A_A=s\sum_{e\in A} D_e\,\delta_{\rho_A,e}d_e,
$$
其中 $E_A$ 只积分该块。也可保留（SP6）中整张面位于 $A$ 的单面余量和两槽均在 $A$ 的混合块平方，此时 $\mathcal A_A$ 相应换成这些项之和的关联算子。若给定试探在条件于外部后满足
$F=F_0(\mathscr O)+\sum_A F_A$，每个 $F_A$ 只读 $A$ 和外部，则
$$
 \boxed{\quad
 \langle F,(1+\mathcal A_\Theta)^{-1}F\rangle
 \le \|F\|^2-\sum_A E\big\langle F_A,
       \mathcal A_A(1+\mathcal A_A)^{-1}F_A\big\rangle_{\rho_A}.
 \quad}\tag{SP10}
$$
例如，按时间取若干彼此隔开的整段，每段同时包含两臂的完整空间片，片函数的和自动满足这一条件。不能对同一个非加性多块函数直接套用求和式。

为证明（SP10），用 $\sup_w(2\langle F,w\rangle-\|w\|^2-\mathfrak a_\Theta(w))$，删去块外项并逐外部构型求上确界。每个块上的常数均在其算子核中，条件均值及各块的中心化单块子空间正交且分别不变。故条件上确界等于条件均值平方加各个中心化块的预解配对。从原平方范数扣除损耗即得（SP10）。没有除以块数。不同覆盖族的损耗不能直接相加，可逐族比较后取最强者。

有可复算的单向检验。任取同一后验的光滑块试探 $z_A$，令 $R_A=\mathcal A_A$。每个（SP10）扣项在外部期望之后至少为
$$
 \frac{|E\langle F_A,R_A z_A\rangle_{\rho_A}|^2}
      {E[\mathfrak a_A(z_A)+\|R_Az_A\|_{\rho_A}^2]} .
 \tag{SP11}
$$
由谱 Cauchy，分母零则略去。若另有独立的 $Q_s(G)\le Kd_m$，则（SP11）跨块之和必不超过
$$
 \|F\|^2+\lambda\sum_{jk}(\Theta^{-1})_{jk}\langle P_j,P_k\rangle
 -\frac{|\langle G,F\rangle|^2}{K d_m}.
$$
这把长程可预测性与局部真实构型松弛放在同一必要条件中。量化违反仍须同一端点族上独立的成本上界、预测误差和块损耗。未由块可分离性断言存在这种违反。

## SP.6　仅重排不改变大尺度首项

记 $V_0$ 为（521）只用全体单跳、每跳允许完整单片空间时所得最优下界，$V_{\rm all}$ 为（SP2）对 $\Theta$ 再取上确界。则
$$
 \boxed{\qquad V_0\le V_{\rm all}\le
 \left(1+\frac1{2\sqrt\lambda}\right)V_0 .\qquad}\tag{SP12}
$$
同样的因子适用于（SP4）的最优下界与（522）的比较，按 $Q_s/d_m$ 的下界方向读。因而若 $s\asymp\tau$，单靠重叠分配和最佳预测，至多改善全单跳对应最优值的相对 $O(1/m)$。这不限制从纯方差测试换到完整单片空间的增益，也不限制（SP8）的动态扣项。

证明固定 $q_p$。定义 $J_0$ 为（SP2）分母中 $v_t=0,\ \kappa_t=1$ 的形式，即未重叠的全单跳。有限格下 $B_t$ 在中心化空间有正下界，故固定首项后有唯一极小解，记为 $\bar q,\bar g$，极小值 $D_0$。$t>p$ 的 Euler 方程为
$$
 B_t(\bar q_t+\lambda\bar g_t)=\lambda K_t B_{t-1}\bar g_{t-1}.
$$
令 $M_t=\langle\bar g_t,B_t\bar q_t\rangle$。由 $\bar q_{t-1}=\bar g_{t-1}+K_t^*\bar q_t$，
$$
 M_{t-1}=\|\bar g_{t-1}\|_{B_{t-1}}^2+M_t+
 \lambda^{-1}\|\bar q_t\|_{B_t}^2,\qquad M_m=\|\bar g_m\|_{B_m}^2 .
$$
对同首项的任意 $q$，$J_0$ 的极化内积 $J_0(q,\bar q)=D_0$。现在以（SP2）分母 $J_\Theta$ 作 Cauchy。对变量 $(g_t,q_t)$ 在 $B_t$ 内积下的二乘二系数矩阵的逆恰为
$$
 \frac1\lambda\begin{pmatrix}1&-v_t\\-v_t&\lambda+u_t\end{pmatrix}.
$$
代入对偶向量 $(\lambda\bar g_t,\bar q_t)$，首项 $K_p^*q_p$ 用普通 Cauchy，得
$$
 D_0^2\le J_\Theta(q)\left[D_0+
  \sum_t\left(\lambda^{-1}u_t\|\bar q_t\|_{B_t}^2-2v_t M_t\right)\right].
$$
用（SP5）及上面的 Euler 递推，方括号中的增量恰为
$\sum_t(M_t-u_{t+1}\|\bar g_t\|_{B_t}^2)$，
至多 $D_0/(2\sqrt\lambda)$。这就给出所需上界。下界取 $\Theta=I$。标量情形把 $B_t$ 换为权 $\Delta H_t$、$K_t^*$ 换为系数上的恒等映射即可。

**复算。** [verify_sector_predict.py](verify_sector_predict.py) 在严格正的非平稳有限 Markov 链枚举整个路径空间，将一般过去和未来函数直接优化同（SP2）、（SP12）比较。另用带二次源的 Gaussian 链检验（SP7）的二阶项和系数，并检查（SP10）中的独立块损耗相加。这些为有限维代数检验，不是实际 Wilson 采样。
