# 附录 VD　任意物理方向的紧支 Poisson 对偶

沿用 [VS](Vertex_symbol.md) 的颜色和 Fourier 约定、[VE](Vertex_equation.md) 的起点坐标和配对张量。$\Delta_0=\sum_i(2-\tau_{\widehat i}-\tau_{-\widehat i})$ 是**正**格 Laplacian。内积按所有相对位移和颜色的 Hilbert–Schmidt 配对求和，不带 $1/2$。本附录将输出、输入的两个物理轴都投到同一实单位方向 $c\in S^3$，特别包括单个坐标轴。$c$ 在物理四维方向空间，与颜色无关。

## VD.1　统一起点后的源矩

令 $v=(v_i)_{i=1}^4$ 为四个任意颜色，写
$$
 R_c=2cc^\top-I_4,\qquad w=R_c v,\qquad
 L_c(z;v)=C\left(\sum_i z_i w_i\right),\quad
 C(b)u=[u,b].
$$
$R_c$ 正交，故 $|w|^2=\sum_i |v_i|^2=|v|^2$。以下对核 $D_{ij}(z)$ 记 $D_{cc}(z)=\sum_{i,j}c_i c_j D_{ij}(z)$，$e=(x,i), f=(x+z,j)$。平坦源 $V_{ij}(z;v)$ 是（VE2）补上两个纵向项后的源。由（VS2）、（VS4）及 $D_0=\mathrm i p$，
$$
 \widehat V^{\rm mid}_{ij}(k;v)
 =-2\mathrm i\big(Q_i p_j+p_i Q_j-\delta_{ij}S\big)
 =2d\widehat T_{ij}(k;v).
 \tag{VD1}
$$
这里 $d=|p|^2$，$Q_i=\cos(k_i/2)C(v_i)$。将边中点位移换成起点位移，乘子乘以 $\exp(\mathrm i(k_j-k_i)/2)$。因（VD1）关于 $i,j$ 对称，投到 $cc$ 时该相位可换成余弦。故
$$
 \widehat V_{cc}(k;v)
 =\sum_z e^{-\mathrm i k\cdot z}V_{cc}(z;v)
 =-2\mathrm i L_c(k;v)+O(|k|^3|v|).
$$
起点乘子为三角多项式，源有固定有限支撑。精确有
$$
 \sum_z V_{cc}(z;v)=0,\qquad
 \sum_z z_\ell V_{cc}(z;v)=2C(w_\ell).
 \tag{VD2}
$$
若 $c=\widehat a$，则 $V_{aa}(z;v)=\sum_\ell C(w_\ell)(\mathbf1_{z=\widehat\ell}-\mathbf1_{z=-\widehat\ell})$。一般 $c$ 不需要此逐点公式，只需（VD2）。对应的平坦特解由可积乘子 $\widehat V_{cc}/(2d)$ 定义，按（VS6）的环带估计，
$$
 T_{cc}(z;v)=\frac{L_c(z;v)}{2\pi^2 |z|^4}+O(|v|\,|z|^{-5}).
$$

## VD.2　先截断原函数，再作离散 Laplacian

取 $R\ge32$，$r=|z|$ 为欧氏距离。取光滑径向函数 $\ell_R(r)$，$r\le2$ 时为 $\log R$，$4\le r\le R/2$ 时为 $\log(R/r)$，$r\ge 3R/4$ 时为零。内过渡只截断 $-\log r$，外过渡按 $r/R$ 截断。对各固定正阶 $k$ 有 $|\partial^k\ell_R|\le C_k(1+r)^{-k}$。内常值区覆盖（VD2）的源支撑，因为有作用的边对共面或共顶点。定义
$$
 \boxed{\quad F_R(z;v)=\frac{L_c(z;v)\ell_R(r)}{64\pi^2},
 \qquad G_R(z;v)=2\Delta_0 F_R(z;v).\quad}
 \tag{VD3}
$$
两者都在 $|z|_\infty<R$ 内有紧支撑，且 $\|F_R(\cdot;v)\|_2\le CR^3|v|$，因为 $\sum_{\rho=1,2,4,\cdots\le R}\rho^6(1+\log(R/\rho))^2\le CR^6$。对任意 $u,v$，离散分部和（VD2）给出
$$
 \boxed{\quad
 \langle G_R(\cdot;u),T_{cc}(\cdot;v)\rangle
 =\langle F_R(\cdot;u),V_{cc}(\cdot;v)\rangle
 =\frac{\log R}{4\pi^2}\langle u,v\rangle .
 \quad}\tag{VD4}
$$
因子为 $2\cdot8/(64\pi^2)$，其中 2 来自源的首矩，8 来自颜色括号。两轴投到同一 $c$ 之后，由 $R_c^\top R_c=I$ 消去反射。这里对任意满足 $2\Delta_0 T=V$ 的局部解均成立，所需方程只在 $F_R$ 支撑上。未知的调和补项不贡献。

测量对偶代价时，四维有 $-\Delta_{\mathbb R^4}(L_c\log(R/r))=4L_c/r^2$。在 $6\le r\le R/2-2$，
$$
 G_R(z;v)=\frac{L_c(z;v)}{8\pi^2 r^2}+O(|v|r^{-3}),\qquad
 \Delta_0 G_R(z;v)=\frac{L_c(z;v)}{2\pi^2r^4}+O(|v|r^{-5}).
 \tag{VD5}
$$
第一式用中心差分至四阶余项，第二式直接对 $2\Delta_0^2 F_R$ 展至六阶余项。外过渡环有 $G_R=O(|v|/R)$、$\Delta_0G_R=O(|v|/R^3)$，内固定球的两者均 $O(|v|)$，因为 $\log R$ 乘线性函数被 $\Delta_0$ 精确消去。因此
$$
 \boxed{\quad
 \langle G_R(\cdot;u),\Delta_0 G_R(\cdot;v)\rangle
 =\frac{\log R}{4\pi^2}\langle u,v\rangle+O(|u||v|).
 \quad}\tag{VD6}
$$
事实上（VD5）的主项逐点内积为 $\langle L_c(z;u),L_c(z;v)\rangle_{\rm HS}/(16\pi^4 r^6)$，其中角平均分子为 $8r^2\langle u,v\rangle/4$。乘球面积 $2\pi^2$ 后即得系数。主项的格和相对积分只花有界误差，因被积函数的一阶导数按 $r^{-5}$ 衰减。若对 $G_R$ 的前向差分按四个正轴各计一次，费用正是（VD6）。若正反向都计或用 $2\Delta_0$，系数为 $1/(2\pi^2)$。

这给出平坦问题中紧支测试的首项最优性。对任意支撑于 $|z|_\infty\le R$ 的核 $g$，与（VD5）的 $\Delta_0 G_{8R}$ 比较，
$\langle g,T_{cc}(\cdot;v)\rangle=\langle g,\Delta_0G_{8R}(\cdot;v)\rangle+O(|v|\langle g,\Delta_0g\rangle^{1/2})$。余项因 $O(|v|(1+r)^{-5})$ 可和且 $\|g\|_\infty\le C\langle g,\Delta_0g\rangle^{1/2}$，后者由 Fourier 反演、Cauchy 不等式及四维 $\int d^{-1}dk<\infty$ 得到。于是
$$
 \sup_{g\ne0,\ \operatorname{supp}g\subseteq B_R}
 \frac{|\langle g,T_{cc}(\cdot;v)\rangle|^2}{\langle g,\Delta_0g\rangle}
 =\left(\frac{\log R}{4\pi^2}+o(\log R)\right)|v|^2 .
 \tag{VD7}
$$
下界用（VD4）、（VD6），上界用 $G_{8R}$。此最优性只针对（VD1）的平坦可积乘子特解，未指定边界的调和补项可能改变一般 $g$ 的最优值。

## VD.3　作用于真实配对张量

沿（VE5），记 $A=\sum_s\operatorname{tr}B_{s,s}=M_m^{-1}E\sum_{x,s} a_x|h_{x,s}|^2$。令 $F_{R,s}$、$G_{R,s}$ 为三色张量，即将（VD3）中 $v_{s,\alpha}$ 的线性系数放在第三颜色槽 $\alpha$。设
$$
 b_R=\left(\sum_{|z|_\infty\le R,s}
 \left|2\Delta_0 M_{cc,s}(z)-V_{cc,s}(z;B)\right|^2\right)^{1/2}.
$$
有限分部精确给出
$$
 \boxed{\qquad
 \left|\sum_s\langle G_{R,s}, M_{cc,s}\rangle
       -\frac{\log R}{4\pi^2} A\right|
 \le CR^3 b_R .
 \qquad}\tag{VD8}
$$
源项按（VE5）线性展开，是将（VD4）取 $u=v=h_x$，乘 $a_x$ 并对起点和后验求和。误差仅需 $\sum_s\|F_{R,s}\|_2^2\le CR^6$，完全不需要 $\|M\|_2$ 上界。对（VE6）可取 $b_R\le C(1+\sqrt U)/W_0$，因为 $\sum_{i,j}c_i^2c_j^2=1$。坐标轴可改用（VE9）的局部费用，任意偏振可用（VE10）中的 $U_c$。只要 $R^3 b_R=o(\log R)$ 就保留首项。例如 $U=O(\log R)$ 时 $R=O(W_0^{1/3})$ 已足够。

若将对偶费用先对每个 $h_x$ 按（VD6）计算再加权，则
$$
 \frac1{M_m}E\sum_x a_x
 \langle G_R(\cdot;h_x),\Delta_0G_R(\cdot;h_x)\rangle
 =\left(\frac{\log R}{4\pi^2}+O(1)\right) A.
 \tag{VD9}
$$
这是固定起点、已统一颜色标架的相对坐标费用。若实际比较涉及起点变化或不同标架之间的物理差分，仍须另付门和运输误差。复算见 [verify_vertex_diagonal.py](verify_vertex_diagonal.py)。

## VD.4　物理空间中显式构造各向异性的对偶

若把费用从全 Laplacian 换成平坦 Wilson 的同向块，仍可直接在物理格构造紧支试探。这个补充可用于独立核对频域系数。记 $\partial_i=\tau_{\widehat i}-1$，$\partial_c^{\rm lat}=\sum_i c_i\partial_i$，则起点标架中的同向块 $K_{cc}=\Delta_0-(\partial_c^{\rm lat})^*\partial_c^{\rm lat}$。确实对边场 $u_i=c_i g$ 展开 $\sum_{i<j}\|\partial_i u_j-\partial_j u_i\|^2$ 即得。固定正则参数 $0<\delta\le1$，记 $\lambda=1-\delta$，
$$
 B_{\delta,c}=\Delta_0-\lambda(\partial_c^{\rm lat})^*\partial_c^{\rm lat}
 \succeq K_{cc}.
$$
以下先固定 $\delta$，常数与实单位 $c$ 无关，允许依赖 $\delta$。在连续空间定义 $D_t=-\Delta_{\mathbb R^4}+t\lambda\partial_c^2$，其中 $\partial_c=c\cdot\nabla$。写
$$
 A_t=I-t\lambda cc^\top,\quad
 \kappa=(\det A_t)^{-1/2},\quad
 q=z^\top A_t^{-1}z,\qquad y=\sum_i w_i(A_t^{-1}z)_i .
$$
$w=R_cv$ 与上文相同。在 $z\ne0$ 上取
$$
 Q_t=\frac{\kappa C(y)}{32\pi^2}\log\frac{R}{\sqrt q},
 \qquad H_t=D_tQ_t=\frac{\kappa C(y)}{8\pi^2 q},
 \qquad T_t=D_tH_t=\frac{\kappa C(y)}{2\pi^2q^2}.
 \tag{VD10}
$$
两次等式可在 $A_t^{-1/2}z$ 坐标下验证。这里 $Q_t,H_t,T_t$ 仅为本节的三组连续核。进一步有
$$
 \frac{d}{dt}H_t=-2\lambda\partial_c^2 Q_t,\qquad
 \frac{d}{dt}T_t=-\lambda\partial_c^2 H_t .
 \tag{VD11}
$$
为核对符号，置 $\alpha=c^\top A_t^{-1}c$、$b=c^\top A_t^{-1}z$、$o=\sum_i w_i(A_t^{-1}c)_i$，则 $\dot\kappa=\lambda\alpha\kappa/2$、$\dot q=\lambda b^2$、$\dot y=\lambda bo$，同时 $\partial_c q=2b$、$\partial_c b=\alpha$、$\partial_c y=o$。尤其
$$
 \partial_c^2\!\left(y\log\frac{R}{\sqrt q}\right)
 =-\frac{2bo+\alpha y}{q}+\frac{2b^2y}{q^2}.
$$
线性因子的两次混合微分均须保留。代入即得（VD11）。因此，取 $F=\int_0^1(1-t)Q_t\,dt$，逐次以 $t$ 分部，
$$
 2D_0F=\int_0^1(1-t)(2H_t+t\dot H_t)\,dt=\int_0^1H_t\,dt,\qquad
 D_1(2D_0F)=\int_0^1\big(T_t-(1-t)\dot T_t\big)\,dt=T_0 .
 \tag{VD12}
$$

在 $Q_t$ 中将 $\log(R/\sqrt q)$ 于 $r\le2$ 换为 $\log R$，于 $r\ge3R/4$ 换为零，保留 $4\le r\le R/2$ 的原式。两端以欧氏径向光滑截断过渡，内侧只截断 $-\log\sqrt q$。这样定义的紧支原函数记为 $F_R^\delta$，取 $G_R^\delta=2\Delta_0 F_R^\delta$。在源支撑上 $F_R^\delta$ 精确为关于位移的线性函数乘 $\log R$。以（VD2）配对即得
$$
 \begin{aligned}
 \langle F_R^\delta(\cdot;v),V_{cc}(\cdot;v)\rangle
    &=\Lambda_\delta(v)\log R,\\
 \Lambda_\delta(v)&=\frac1{2\pi^2}
       \int_0^1(1-t)\kappa\langle w,A_t^{-1}w\rangle\,dt .
 \end{aligned}
 \tag{VD13}
$$
内积按物理轴求和并在颜色上取内积。另一方面，
$$
 \langle G_R^\delta,B_{\delta,c}G_R^\delta\rangle
 =\Lambda_\delta(v)\log R+O_\delta(|v|^2).
 \tag{VD14}
$$
为证此式，只须将 $B_{\delta,c}G_R^\delta$ 与（VD1）的平坦特解 $T_{cc}$ 相比。在内外过渡之间且与过渡区隔开三个格步时，按（VD12）及格差分 Taylor 展开，两者点态相差至多 $C_\delta|v|r^{-4}$。确实 $2B_{\delta,c}\Delta_0$ 的四阶主部是 $2D_1D_0$，五阶余项按 $r^{-4}$ 衰减。该误差乘 $G_R^\delta=O_\delta(|v|/r)$ 可和。内外环的总误差为 $O_\delta(|v|^2)$，理由同（VD5），含截断系数的外环差分在 $k$ 阶至多 $C_{\delta,k}|v| R^{1-k}$。再用离散分部 $\langle G_R^\delta,T_{cc}\rangle=\langle F_R^\delta,V_{cc}\rangle$ 即可。上述构造还给 $\|F_R^\delta\|_2\le C_\delta R^3|v|$，故（VD8）完全相同地成立，右端常数改依赖 $\delta$，左端把原主项换成（VD13）的门内加权和。

最后令 $v_c=\sum_i c_i v_i$。由于 $\kappa=(1-t\lambda)^{-1/2}$，反射保持平行和垂直两部分的平方，得到
$$
 \boxed{\quad
 \lim_{\delta\downarrow0}\Lambda_\delta(v)
 =\frac{|v|^2-|v_c|^2}{3\pi^2}+\frac{|v_c|^2}{\pi^2}
 =\frac{|v|^2+2|v_c|^2}{3\pi^2}.
 \quad}\tag{VD15}
$$
具体地，置 $p=\sqrt\delta$，以 $u=\sqrt{1-t\lambda}$ 换元（$\delta=1$ 取连续延拓），垂直、平行的两个权重分别为
$$
 \int_0^1(1-t)(1-t\lambda)^{-1/2}\,dt=\frac{2(1+2p)}{3(1+p)^2},\qquad
 \int_0^1(1-t)(1-t\lambda)^{-3/2}\,dt=\frac{2}{(1+p)^2}.
$$
这里两部分的积分分别趋向 $\int_0^1(1-t)^{1/2}dt=2/3$ 与 $\int_0^1(1-t)^{-1/2}dt=2$。取 $\delta=1$ 则恢复（VD4）的系数。因 $K_{cc}\preceq B_{\delta,c}$，此构造在同向 Wilson 费用中给出（VD15）的可达下界，先取格子及半径极限，再降正则参数。未声称关于 $\delta$ 的截断误差一致。
