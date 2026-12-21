# 有限温度下的规范旋转、增长窗口与 Wilson 短臂响应

Kingyo · 2026-12-21 · WS470–WS490 · 数学工作稿

**结论。** 在下述指定源与增长条件下，实际构型 Hessian 的径向二阶矩在增长窗口至少要付对数费用。在四维盒能容纳 $\sqrt\beta$ 尺度时，逐行规范旋转恒等式能强制的最小费用恰为对数量级。它占可用预算的比例趋零。另一路的条件重抽表明，在相距远大于 $\beta^{1/3}$ 的时间层之间，不能保持优于热涨落尺度的单路径相干。二者相容。尚未排除（433）所允许的全部空间传递。

## 1　问题、量纲和独立输入

前稿见 [WS434–451](../wilson-schur-2026-12-21/Wilson_Schur_20261221.md)、[WS452–469](../wilson-filling-2026-12-21/Wilson_Filling_20261221.md) 和 [HF](../wilson-filling-2026-12-21/Schur_Hessian.md)。空间三轴周期 $N_i\ge4$，时间 $3m$，固定两端空间片，自由原边度量为单位三球，后验为积 Haar 乘 $e^{\beta W}$ 再归一，$W=\sum_p\Re P_p$，$\Re=\operatorname{Tr}/2$。$H=\operatorname{Hess}W$，$K=-H$。$j_e$ 是边两端点到最近时间端片的最小距离，$t_e=j_e/m$。对正向边 $e=(x,i)$ 用 $\dot U_e=h_e U_e$。写 $\nabla_f h_e$ 表示在**构型空间**沿输入边 $f$ 的三色协变导数，物理格上的差分另记为 $\partial_A$。所有物理距离都以格步计。

采用前稿指定短臂源 $G_b$，$b\le m/8$，$b/m\to a$。$dG_b$ 在 $j>b+1$ 没有输出，$G_b$ 在内部规范变换下不变。$\Pi$ 为给定离端各 $m$ 步的两片的条件期望，$\Pi G_b=S_m$。写 $L_{\rm sc}=\delta_\rho d$，$\tau=(m-1)^2/(64\beta)$，$\sigma=\theta/\tau$，$\theta>0$ 固定。用

$$
 \begin{aligned}
 f&=(\sigma+L_{\rm sc})^{-1}G_b,\quad h=df,\quad
 N=E\sum_e|h_e|^2,\quad d_m=\|S_m\|^2,\\
 D_m&=\|S_m-\Pi\sigma f\|^2,\qquad M_m=m^2D_m/\beta .
 \end{aligned}\tag{470}
$$

在需有信号的主论证中假设 $\beta\to\infty$，$m/\log(2+\beta)\to\infty$，$d_m>0$，$Q_\tau(G_b)=\langle G_b,(1+\tau L_{\rm sc})^{-1}G_b\rangle\le K_*d_m$，$D_m\ge\delta d_m$，$\delta>0$ 固定。由（459）与（HF1）在内部线性过渡的检验，$N\asymp M_m$。若 $D_m/d_m$ 在每个固定 $\theta$ 都趋零，须另走（426），此时不能强行除以 $D_m$。

第 2 节的容量上界、附录 HT 的远距估计不需要 $D_m$ 下界，只要求相应内区源外方程及规范不变性。第 3–5 节的增长窗口**另假设**三个空间周期全趋无穷，$\log(mN_1N_2N_3)\le C_0\beta$，前稿（V3）、（V11）成立。也可直接以（474）为局部输入。附录 WT 和 HK 单列固定空间，不把固定体积常数带进增长空间。

## 2　先算完整的逐行规范旋转代价

设 $E_0$ 是固定闭内区 $I\Subset(a,1)$ 上的输出边。内顶点的色场 $\xi$ 在端片取零，写

$$
 (D_A\xi)_{xy}=\xi_x-\operatorname{Ad}_{U_{xy}}\xi_y,\quad
 M_e\xi=(\xi_x+\operatorname{Ad}_{U_e}\xi_y)/2,\quad
 J_h u=[u,h_e].
$$

Ward 恒等式是 $(\nabla h)_e D_A=J_h M_e$。给定正权 $w_{ef}$，令 $W_e$ 为在输入槽上的对角权。单独固定一行，所有顶点规范旋转能强制的**最大下界**是

$$
 \begin{aligned}
 \mathcal P_e(w)
 &=\min_{T D_A=J_h M_e}\sum_f w_{ef}\|T_f\|_{\rm HS}^2
   =\operatorname{Tr}(J_h\Gamma_e^{-1}J_h^*),\\
 \Gamma_e^{-1}&=M_e(D_A^*W_e^{-1}D_A)^{-1}M_e^* .
 \end{aligned}\tag{471}
$$

这保留了三个本征方向、颜色相对夹角和全部顶点试探。实际行费用还要加与极小行正交的剩余平方，见 [HC2–3](Ward_capacity.md)。单纯重复不同壳的旋转测试，只要所耗权之和不超过原权，仍越不过（471）。

令 $r_{ef}$ 为起点最大坐标距离，周期走短路，时间用未折叠层号 $n_e$。取 $w^{\rm t}=1+(n_e-n_f)^2$，$w^{\rm r}=1+\min(r_{ef},m)^2$。确定性截断与（HF1）给出

$$
 E\sum_{e\in E_0,f} w^{\rm r}_{ef}\|\nabla_f h_e\|_{\rm HS}^2
 \le C\beta N .
 \tag{472}
$$

完整推导在 HC.1，空间用圆嵌入和高斯平均的确定性乘子。若要求径向权用欧氏中点，可按固定绝对常数比较。涉及锐常数时用附录 HS 的精确定义。

**真实热涨落给出反方向限制。** 以三张边互异的基本面作同点测试，令 $a_z=\min_{|v|=1}\sum_i|\operatorname{Im}P_i\times v|^2$。每个 $a_z$ 都直接限制让两端保持同一颜色的规范旋转。附录 HC 在两根活动边上证明余维四 Hardy 界，从而连 $a_z$ 很小时的逆矩也可控。四轴能嵌入半径 $2R+O(1)$ 的盒且 $R\lesssim m$ 时，（HC9）给

$$
 \boxed{\quad
 \frac{E\sum_{e\in E_0}\mathcal P_e(w^{\rm r})}{N}
      \le C(1+\log(2R)+\beta/R^2),\qquad
 \frac{E\sum_{e\in E_0}\mathcal P_e(w^{\rm t})}{N}
      \le C(1+\beta/R^3).
 \quad}\tag{473}
$$

第二式只须同层三维盒。若 $m,N_i\gtrsim\sqrt\beta$，取小常数倍的 $\sqrt\beta$，两式分别为 $O(\log\beta)$ 和 $O(1)$。只要至少一条空间轴增长，（HC9）另给两种权的 $o(\beta)$ 结论。此处的上界只控制逐行 Ward 所强制的部分，不能移到整个 Hessian 上。

## 3　把平坦空间传递定位到一个增长窗口

第（463）式只在每个固定尺度的极限识别全平坦空间分量。为了让半径随格子增长，这里直接构造一个有限格的标量校正。它会将曲率较大处附近的时间权设为常数，并将费用转移到有整块低曲率邻域的边上。

置
$$
 T=\min(\beta^{1/4},m,N_1,N_2,N_3),\quad
 W_0=\lfloor T^\eta\rfloor,\quad L=\lfloor T^\lambda\rfloor,
 \qquad 0<5\eta<\lambda<1 .
$$
下文 $W_0$ 表示半径，勿与对数作用 $W$ 混淆。固定包含所用测试支撑、有正缓冲的内区 $I'$。用 $w_p=1-\Re P_p$。$B_r(x)$ 为起点附近半径 $r$ 的坐标盒。下述唯一的稀疏性输入足够，对某个固定 $C_1,c>0$，

$$
 \frac1N E\!\sum_{t_e\in I'}|h_e|^2
 \mathbf1_{\{\sum_{p\subset B_{4L}(x_e)}w_p>C_1\}}
 \le C e^{-c\beta}.
 \tag{474}
$$

**由前稿推出（474）。** 取 $\lambda<\lambda'<1$，在半径 $r=\lfloor T^{\lambda'}\rfloor$ 用（460），$\epsilon=1/\beta$，$u>15C_0+2$ 固定。因 $r^4\log(2+\beta)=o(\beta)$，失效根的质量至多 $Ce^{-c\beta}$。其余根的 $g_{B_r}\le u+2/\beta$。由（458），$4L=o(r/\log^{\log2/\log(4/3)}(e+r))$，故总作用有常数上界。这里取 $\zeta=1$ 覆盖 $I'$ 且 $N\asymp M_m$。没有在全格上对所有根同时作并集估计。

### 3.1　按面作用构造局部标量校正

令 $\varepsilon=W_0^{-4}$，$\delta_0=(W_0^5/L)^{1/2}=o(1)$。在边起点或面下角上，用 $j_p$ 表示面四个顶点的最小折叠层号。给每个面一个可变半径

$$
 b_p=16W_0\,\operatorname{clip}_{[0,1]}(2w_p/\varepsilon-1).
$$

边的半径为零。对边或面标号 $u,v$，设
$d_0(u,v)=|j_u-j_v|+\delta_0\,\operatorname{dist}_\infty(x_u,x_v)$，
$d'(u,v)=(d_0(u,v)-b_u-b_v)_+$。$d_0$ 为伪度量。对每根边 $e$，允许选取下角在 $B_L(x_e)$ 的不同面构成任意有限序列，置 $p_0=e$，

$$
 s_e=\max\left\{j_e-L,\
   \min_{p_1,\ldots,p_k}\left[
       \sum_{i=1}^k d'(p_{i-1},p_i)+j_{p_k}-b_{p_k}
   \right]\right\}.
 \tag{475}
$$

空序列的值为 $j_e$。这是非负边长的最短路加终点势，可用一次到额外终点的最短路计算，终点势一起平移即可非负。半径为零的中间点可由三角不等式删去，末点为零半径时也可删去。重复点之间的环同样可删。

**局部性和导数。** 若（474）中的根盒满足作用上界，所有活动面 $b_p>0$ 的数目至多 $2C_1/\varepsilon$，半径和至多 $C W_0^5$。任何候选值都至少为
$j_e+\delta_0\sum_i\operatorname{dist}_\infty(x_{p_{i-1}},x_{p_i})-2\sum_i b_{p_i}$。
故截断 $j_e-L$ 不生效，极小序列总位移长至多 $CW_0^5/\delta_0=o(L)$。同盒内距根有界的其他边也有这个性质。于是两相邻边可互用最优序列，无须为各自的截取窗口付费，得到

$$
 \begin{aligned}
 |s_e-s_f|&\le |j_e-j_f|+\delta_0
        &&\text{当 }e,f\text{ 共面且至少一端满足上述盒界},\\
 s_e&=s_f
        &&\text{当另有一面 }w_p\ge\varepsilon
          \text{ 距其中一端至多 }5W_0 .
 \end{aligned}\tag{476}
$$

第二式沿用第一式至少一个盒受控的前提。因 $d_0(e,p),d_0(f,p)\le b_p$。例如把 $f$ 的最优序列前加 $p$ 给 $e$ 使用，则到第一面的新费用不超过旧费用。若旧序列为空，用 $j_p-b_p\le j_f$。若重复则删环。反向同理。

每个 $b_p$ 的导数范数至多 $CW_0/\sqrt\varepsilon$，因为 $|dw_p|\le C\sqrt{w_p}$，且只在过渡段求导。每候选中一个面至多计两次，每根链路只属于有界个面。故在上述盒界下 $|ds_e|^2\le C W_0^2/\varepsilon^2=CW_0^{10}$，无条件下至多 $CL^4 W_0^2/\varepsilon$。用有限个 Lipschitz 函数的极小与截断，以上均按几乎处处导数解释。只要 $W_0^{10}=o(\beta)$，这一项足够小。所选指数满足此条件。

### 3.2　局部能量和物理平行性

令
$$
 q_x= \min_p\left[1-c_p\left(1-\frac{(\operatorname{dist}_\infty(x,x_p)-2W_0)_+}{W_0}\right)_+\right],
 \qquad c_p=\operatorname{clip}_{[0,1]}(w_p/\varepsilon-1).
$$
当 $B_{3W_0}$ 中面下角所对应的面全部满足 $w_p\le\varepsilon$ 时 $q_x=1$。当 $q_x>0$ 时 $B_{2W_0}$ 中所有这些面均有 $w_p<2\varepsilon$。相邻点门差至多 $1/W_0$，且 $|dq_x|^2\le C/\varepsilon$。取 $0\le\chi\le1$ 光滑紧支于内区，令 $v_{x,i}=\chi(j_x/m)q_x h_{x,i}$，$j_x$ 为该顶点的折叠层号。以 $g_e=\chi(j_x/m)q_x$ 记门，所有空缺槽延零。则

$$
 \boxed{\quad
 \frac1\beta\|\nabla v\|^2+
 E\sum_{x,i,j}|v_{x,i}-\operatorname{Ad}_{U_{x,j}}v_{x+\hat j,i}|^2
 \le C N (\sqrt\varepsilon+W_0^{-2}+m^{-2}+1/(\beta\varepsilon))
 \le C'N/W_0^2 .
 \quad}\tag{477}
$$

**证明。** 源外方程给 $q_\sigma(h,g^2h)=0$，$q_\sigma$ 为前稿（440）的加权 Bochner 型。与 $q_\sigma(v,v)$ 相减得到
$$
 \|\nabla v\|^2+(2+\sigma)\|v\|^2+\beta E\langle v,Kv\rangle
 = E\sum_e |dg_e|^2|h_e|^2+
 \frac\beta2 E\sum_{e,f}(g_e-g_f)^2 H_{ef}(h_e,h_f).
$$
右边至多 $CN(\varepsilon^{-1}+\beta W_0^{-2}+\beta m^{-2})$。记 $T_j u(x)=\operatorname{Ad}_{U_{x,j}}u(x+\hat j)$，$\partial_j=T_j-1$。取正向面，微分的左乘标架表达式与 $\partial_i v_j-\partial_j v_i$ 的差由 $C|1-P_p|$ 乘四边范数和控制。这可沿最后两条反向边把平行移动改走另一半边界得到。单面 $-\operatorname{Hess}\Re P_p$ 是面乘积速度平方乘 $\Re P_p$ 再加 $O(|1-P_p|\sum_{e\subset p}|v_e|^2)$，沿各边测地线二次求导即得。只要一根输出非零，该面即受门控制。故
$$
 \left|\langle v,Kv\rangle-\sum_{i<j}\|\partial_i v_j-\partial_j v_i\|_{\rm lat}^2\right|
 \le C\sqrt\varepsilon\|v\|_{\rm lat}^2 .
$$
这里 $\|\cdot\|_{\rm lat}$ 只在物理格求和。水平性 $\sum_i\partial_i^* h_i=0$ 给 $E\|\sum_i\partial_i^* v_i\|_{\rm lat}^2\le C(W_0^{-2}+m^{-2})N$。把旋度与余散度平方展开，$\partial_i$ 是正规算子，交叉项相消到 $[\partial_i^*,\partial_j]$ 的配对。每个交换子仅比较绕同一面两条路径，误差同样至多 $C\sqrt\varepsilon\|v\|_{\rm lat}^2$。平移可在内区外任意延长，因支撑有缓冲。于是得到（477）。同证允许把门换成固定幂。
### 3.3　将费用强制到低曲率窗口内

取 $\psi\in C_c^1(a,1)$，$\Phi(t)=\int_{-\infty}^t\psi(s)\,ds$，$I_\psi=\int\psi$。构型依赖的逐边标量取 $\eta_e=\Phi(s_e/m)$。源上为零，远端读数上为 $I_\psi$，因为 $0\le j_e-s_e\le L=o(m)$。于是 $\Pi\delta_\rho(\eta h)=I_\psi(S_m-\Pi\sigma f)$。和上节使用相同的 Bochner 恒等式，

$$
 I_\psi^2D_m+\sigma\|\eta h\|^2
 \le E\sum_e|d\eta_e|^2|h_e|^2
 +\frac\beta2 E\sum_{e,f}(\eta_e-\eta_f)^2 H_{ef}(h_e,h_f).
 \tag{478}
$$

除以 $D_m$ 后，第一项由（474）–（475）至多为
$C(W_0^{10}+L^4W_0^6e^{-c\beta})/\beta=o(1)$。
把后一项按无序边对分到各面。只在转移窗口周围需要估计。折叠的中点在 $t$ 约为 $3/2$ 处，与测试相隔固定比例。由（459）、$D_m\ge\delta d_m$，将左侧 $\eta$ 换成 $\Phi(t_e)$ 的归一化误差至多 $C\sigma NL/(mD_m)=O(L/m)$。某面若至少一边的盒满足（474）中的作用界，就可用该盒同时控制面上四边的最优序列。若四边的盒全超界，则 $m|\eta_e-\eta_f|\le C(1+L)$，由（474）与 $2|h_e||h_f|\le |h_e|^2+|h_f|^2$ 知其总费用绝对值归一化后为 $o(1)$。

其余面上若某边起点 $5W_0$ 范围内有 $w_p\ge\varepsilon$，整个面的 $s$ 相同，费用为零。否则四边及近邻 $q_x=1$。同层配对的 $m|\eta_e-\eta_f|=O(\delta_0)$。电面上仅较深的空间边 $e$ 和其余三边 $f$ 有层差。它们的 $m^2(\eta_e-\eta_f)^2$ 互差 $O(\delta_0)$，均至多为 $\psi(t_e)^2+O(\delta_0+L/m)$。给这三项取一个共同的实际系数，绝对误差按有界重数估计。不能在带符号和之前直接按上界逐个替换。该面满足
$$
 \sum_{f\ne e}H^p_{ef}(h_e,h_f)
 = |h_e|^2+
 O\!\left(\sqrt\varepsilon\sum_{f\subset p}|h_f|^2
 + |h_e|\,|(\partial_i v_j-\partial_j v_i)_p|\right),
$$
取（477）的 $\chi$ 在转移区及其邻域为一。这由单面速度平方、对角块 $-\Re P_p$ 及双线性极化得到。余项取期望求和为 $o(N)$。每根内区空间边只在一个电面上是较深边，两个时间臂分别计。记
$\mathcal G_e=\{\max_{\operatorname{dist}_\infty(x_e,x_p)\le4W_0}w_p<\varepsilon\}$。上式仅在 $\mathcal G_e$ 上需要非零支付。得到

$$
 \boxed{\quad I_\psi^2+
 \frac{\sigma}{D_m}E\sum_e\Phi(t_e)^2|h_e|^2
 \le\frac1{M_m} E\sum_{e\ {\rm spatial}}
       \psi(t_e)^2\mathbf1_{\mathcal G_e}|h_e|^2+o(1).
 \quad}\tag{479}
$$

这一步不需要拿固定程校正的极限去逼近一个随格子增长的矩阵。构型权本身在有限格满足（478）。若某混合周期极限也能独立给出（474），同一标量校正及（479）仍成立，但后续四维径向试探需要无自交的覆盖盒。

## 4　真实增长窗口中强迫的对数费用

令 $\mathcal I=[u,v]\Subset(a,1)$，$0\le\chi\le1$ 支撑紧含于 $\mathcal I$ 内部。取（479）的 $\psi=\chi$，记 $A_m=M_m^{-1} E\sum_{e=(x,i)}\chi(j_x/m)^2q_x|h_e|^2$。因 $\mathcal G_e$ 上 $q_x=1$，空间根 $j_x=j_e$，有 $A_m\ge(\int\chi)^2-o(1)$。保留所有边轴只会提高它。取 $R=\lfloor W_0^\omega\rfloor$，$0<\omega<1$。

**逐行下界。** 当 $q_x>0$，在 $B_{2R}(x)$ 以固定次序的坐标路径从 $x$ 向外平移一套颜色标架 $F_z$。沿第 $r$ 壳的一根边比较两套标架时，消去往返后只需 $C(1+r)$ 次相邻异轴交换。故
$\|F_z-\operatorname{Ad}_{U_{zz'}}F_{z'}\|\le C(1+r)\sqrt\varepsilon$。
取 $\xi_z=F_z b(1-\log(1\vee r)/\log R)_+$，$r=|z-x|_\infty$。根边两端传输精确相符，$M_e\xi=b$。用 $w^{\rm r}$ 求（HF9）得到
$$
 \langle b,\Gamma_e b\rangle
 \le C |b|^2[(\log R)^{-1}+\varepsilon R^4]
 \le C'|b|^2/\log R .
$$
四维每壳 $O((1+r)^3)$，标量帽导数为 $O(((1+r)\log R)^{-1})$，标架误差用上式求和。由（471）得
$$
 \frac1{M_m}E\sum_{e\in E_\mathcal I}\mathcal P_e(w^{\rm r})
 \ge c A_m\log R .
 \tag{480}
$$

**集体下界。** 利用 $h=df$ 带来的整个 Hessian 转置对称性，可以改进常数。取中点欧氏距离 $\rho_{ef}$，按有序边对计，令
$$
 \mathcal E_m(R)=M_m^{-1}E
 \sum_{e,f\in E_\mathcal I,\ \rho_{ef}\le R}
 (1+\rho_{ef}^2)\|\nabla_f h_e\|_{\rm HS}^2 .
$$
[附录 HS](Ward_symmetric.md) 取标量对数场再加角向张量 $n_i n_\ell/3$，对称化后角向积分减半。对其（HS6）取 $a_x=\chi(j_x/m)^2q_x$。由（477）沿坐标路径逐步比较，再用位移换序，得 $D^2\le C R^2/W_0^2=o(1)$。该式的 $P\le C\sqrt\varepsilon$，且 $R^2P=o(1)$。于是
$$
 \boxed{\quad
 \liminf_m\frac{\mathcal E_m(R)}{\log R}
 \ge \frac{8}{\pi^2}(v-u)^2 .
 \quad}\tag{481}
$$
这里先取每个固定 $\chi$ 的下极限，再逼近区间指标。测试的门只参与点态 Ward 对偶，不对它另作微分。若 $m,N_i\gtrsim\sqrt\beta$，可取任意固定 $0<\kappa<1/20$ 和 $R=\lfloor\beta^\kappa\rfloor$，通过选择 $\eta,\omega$ 使 $\kappa<\eta\omega/4$，直接在这个较小的 $R$ 上用同一估计。没有声称 $1/20$ 为最佳指数。

**足不足以排除零模。** 在上面的尺度条件下，由（473）、（480）对固定正长度内区有
$$
 \frac{E\sum_{e\in E_\mathcal I}\mathcal P_e(w^{\rm r})}{M_m}
       \asymp\log\beta,\qquad
 c\log\beta\le\mathcal E_m(\lfloor\beta^\kappa\rfloor)
       \le C\beta .
 \tag{482}
$$
左边是逐行最小费用的双边估计。右边是真实 Hessian 的区间。不能给右边直接套用左边的上界。HS 的平坦 Fourier 对照表明线性 Ward 加转置对称性允许对数级的截断费用，但未实现指定源的全局构型 Hessian。原 HF 的时间权下甚至没有逐行径向对数的保证。

## 5　有限温度还对传递路径施加什么限制

[附录 HT](Ward_transport.md) 处理相距 $\ell$ 个真实时间步的端点族，内区端点重数至多 $J$。用 $M_\ell^{\rm pair}$ 记成对的两端响应平方之和的期望，用 $G_\ell$ 记沿指定路径将末端颜色搬回起点后的差分平方和的期望。路径可以不直，只要求所选中间时间穿越边各走一次。取辅助观测 $Z_f=12\beta U_f+\sqrt{12\beta}\,g_f$，其中 $g_f$ 是独立四维标准高斯。条件重抽时好边有一致 $O(1/\beta)$ 的 Poincaré 常数，平均伴随旋转收缩至少 $c/\beta$。在真实 Wilson 律下有
$$
 \boxed{\quad
 \sum_{\ell=2^j\ge16}\ell^2
 \left[\sqrt{c\min(\ell/\beta,1)M_\ell^{\rm pair}}
                       -\sqrt{G_\ell}\right]_+^2
 \le C J N .
 \quad}\tag{483}
$$

各尺度用时间距离壳 $[3\ell/8,5\ell/8]$，不会重复占用同一端点的同一输入费用。辅助变量积分掉后后验完全不变。证明不以独立面替代原作用。如果 $M_\ell^{\rm pair}\gtrsim N$，则
$$
 \begin{array}{ll}
 \ell/\beta^{1/3}\to\infty
 &\Longrightarrow\quad G_\ell/M_\ell^{\rm pair}\ge c'\min(\ell/\beta,1),\\
 \ell/\beta\to\infty
 &\Longrightarrow\quad G_\ell/M_\ell^{\rm pair}\to1 .
 \end{array}\tag{484}
$$
第二行的含义是有符号交叉配对相对两端总质量趋零。第一行只排除强于热涨落尺度的相干，绝不能把它当成第二行。两张不共边小面还迫使正质量内区至少有 $cN/\beta$ 的物理邻边差分平方，见（HT7–8），与（477）相容。

对构型依赖的选路，令 $p_\pi(U)$ 为路径权。额外费用是中段被重抽边上 $\sqrt{p_\pi}$ 的导数平方按两端响应加权，即（HT9）的 $I_\ell$。若固定一批局部光滑、严格正、规范不变的标量模板，按时间单调逐步相乘，并有逐端点权和上界，则（HT10）在其附加假设下仍给（484）。对一般正权，若 $M_\ell^{\rm pair}\gtrsim N$，$\ell\gg\beta^{1/3}$ 且 $G_\ell=o(\min(\ell/\beta,1)M_\ell^{\rm pair})$，则
$$
 \boxed{\quad I_\ell\ \gtrsim\ \min(\ell,\beta) M_\ell^{\rm pair}.\quad}
 \tag{485}
$$
由（HT9）只取这一尺度即得。它给出了依赖场的选路欲维持过强相干必须支付的代价。第（449）式仍含带符号的算子多项式，不能无代价取绝对值或把每项视为一个正概率。若能把同一指定源的传递分解到满足（485）反面并具有上述过强相干的路径族，就与（483）矛盾。这项分解尚未获得。
## 6　单轴空间传递无法保持纯净

这里有三个不同的检验。第一，由 [HA](Ward_axis.md)，取 $R\to\infty$，$R=O(W_0^{2/3})$，有
$$
 \liminf_m\frac{1}{M_m\log R}
 E\sum_{e,f\in E_\mathcal I,\ \rho_{ef}\le R}
 |\Delta x^{\rm mid}_{ef}|^2\|\nabla_f h_e\|_{\rm HS}^2
 \ge\frac{16}{15\pi^2}(v-u)^2 .
 \tag{486}
$$
$\Delta x^{\rm mid}$ 只包含三个**空间**中点坐标差。证明是对三个空间轴相加（HA4），用（479）给三个轴的门内质量之和作下界。这个费用即使在同一时间层内也可以产生，不能直接移到（HF4）的时间差项。

**第二个检验不需要全格填充。** 假设固定轴 $s$ 的空间输出在内区占至少 $cN$，较宽内区 $\mathcal I'\Subset(a,1)$ 上其余轴质量为 $p_\perp N$。取 $16\le l\le\min(\beta,N_s/16)$，沿该轴将每根 $s$ 边起点与正向隔 $l$ 步的同轴边起点配对。规范水平性给出
$\partial_s^* h_s=-\sum_{i\ne s}\partial_i^*h_i$，逐步望远镜后 $G_l\le C l^2p_\perp N$。该直线上选中间 $[3l/8,5l/8]$ 的共线边，它们两两不共面，均异于两端。故（HT5）第二式的重抽证明原样适用。对中段输入，纯 $s$ 中点差至少 $cl$，用（HA5）的确定相位乘子，取半径 $l$，可得 $B_l/\beta\le C N(\sqrt{p_\perp}/l^2+1/m^2)$。这里仅用（HA5）的上界证明，同向边的相位相同，所有其余共面配对至少一端为横向。支撑截断在 $\mathcal I'$ 的内部完成。由此
$$
 \frac l\beta\le C\left(l^2p_\perp+\frac{\sqrt{p_\perp}}{l^2}+\frac1{m^2}\right),
 \qquad
 p_\perp\ge c'\beta^{-8/7}
 \quad\text{若 }l=\lfloor\beta^{1/7}\rfloor,\ N_s\ge16l,\ m\gg\beta^{3/7}.
 \tag{487}
$$
后式取 $l$ 使两种损失平衡。第一式的常数依赖内区缓冲及 $s$ 分量占比。此检验未使用全平坦极限。
**第三个检验更强，直接使用非交换括号。** 取一张 $(s,a')$ 面，$s$ 是有响应的空间方向，$a'\ne s$ 可以是另外任一空间轴或时间轴。对该面依次记四条正向链路为 $A,B,C,D$，环积 $P=ABC^{-1}D^{-1}$。令 $X=h_A$，$Y=\operatorname{Ad}_D h_C$，$v_k=\operatorname{Ad}_A b_k$，$b_k$ 为单位虚四元数基。只沿 $B$ 边微分对边 $D$ 的混合 Hessian 系数，得到
$$
 T_k=\operatorname{Im}(Xv_kP-v_kPY).
$$
当 $P=1$ 且 $Y=X$，这是 $[X,v_k]$，$\sum_k|T_k|^2=8|X|^2$。即使 $X$ 落在非中心环绕留下的唯一色轴上，横向扰动仍能检测到它。

[附录 HX](Ward_transverse.md) 以 $B$ 方向的加权散度作局部测试，利用 $h=df$ 将所有 $\partial_B h_g$ 的误差转置到 $\partial_g h_B$，再分部一次，得到 $E\sum_{x,k}\chi_x^2|T_k|^2\le C\sqrt{\beta N N_{a'}}$。$N_{a'}$ 为稍宽内区上**单独一个** $a'$ 轴的响应质量。若 $A_s=\int_{\mathcal F,e\parallel s}\chi^2\,d\mu>0$ 且 $N/M_m\le K_1$，则
$$
 \boxed{\quad
 \liminf_m \beta\,N_{a'}/N\ge(8 A_s/(C K_1))^2
 \qquad(a'\ne s).
 \quad}\tag{488}
$$
只需正质量的平坦协变平行极限，无需增长空间。对第（463）式的幸存信号，时间轴总能用（488）。若三个空间轴的主轴随子列变化，先选沿子列具有最大平坦根质量的一轴。对另外两个空间轴的结论相对该选择成立。固定一条空间轴作为检验目标时，若它自己已承担正比例，当然也满足量级下界。因而在（463）的条件下，**四条轴每一条**在有固定缓冲的内区均须分到至少 $cN/\beta$。确实若某一轴的下极限为零，沿实现它的子列取根极限，对内侧一段非负且积分不为零的 $\chi$ 用（463），必有另一空间轴具正质量，与（488）矛盾。这里的 $c$ 可以依赖内区、预算常数及源条件。极限仍然可以只有一条轴保持非零份额。

## 7　固定空间时的另一条检验

固定三个空间周期，不能直接用（473）的四维大盒。令 $\pi^0$ 是把 $E\sum_{e\in E_0}\mathcal P_e(w)/(m^2D_m)$ 依背景及根位置分配所得测度的任一子列弱极限。用前稿平坦支的标记刚性和（HF5），[附录 HK](Ward_compact.md) 得到
$$
 \pi^0(\mathcal F)=0.
 \tag{489}
$$
对非中心环绕，颜色轴固定，局部 Hardy 只需控制横向误差。对中心环绕，沿三张空间切面同时旋转，时间上取宽帽，得到能量 $O_V(1/L)$ 的整圈变分。先固定每个 $L$ 取弱极限，再放大 $L$。该式是逐行**强制费用**的消失，无法推出 $\mu(\mathcal F)=0$。

若再要求端片为同一平坦片或其规范等价代表，固定 $V$，$m/(\sqrt\beta\log\beta)\to\infty$，则 [WT](Ward_toron.md) 与 [WR](Ward_shrinking.md) 从真实整片转移另得以下结论。$\mathscr Z$ 为三环绕均为中心元的平坦片集合，含全部规范代表。$d$ 为整片积球面距离，$n=3m$，$0<\epsilon_0<1/2$ 固定，取 $r=\beta^{-1/49}$，则
$$
 \sup_{\epsilon_0n\le j\le(1-\epsilon_0)n}
 \Pr\{d(x_j,\mathscr Z)\ge r\}
 \le C e^{-c\beta^{45/98}} .
 \tag{490}
$$
带根版本另需（V1）、（V3）、（V11）和 $\log m=o(\beta^{45/98})$。其时整个内区出现一张这样的片的根质量趋零。若两端为不同的平坦片，WT 只排除固定角偏离占固定比例的情形。局部二次模型的固定扭角惩罚在立方空间边长增长时按逆边长衰减，见（WT12），不能把这里的常数用于增长空间。

**剩余对象。** 当前得到的是实际 Hessian 至少有对数累积，逐行最小费用对数级见顶，真实指定源必须跨轴泄漏并符合热去相干。它们允许有限格上 $O(1/\beta)$ 的横向份额以及在固定邻域极限中完全平行的空间分量。要继续判否，须控制（HC3）的正交剩余、（449）的带符号传播，或证明同一指定源在（469）所需谱窗上的费用上界。对固定空间，$\beta^{-1/49}$ 窗口也未达到（HF12）所要求的整柱 $\beta^{-1/2}$ 近似平行标架。物理质量间隙仍开放。
