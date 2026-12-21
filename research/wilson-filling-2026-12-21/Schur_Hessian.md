# 附录 HF　Schur 校正后仍须支付的两项费用

这里把（439）中使用的 Bochner 范数重新拆开，保留外微分和预解参数的代价。即使所有电面平坦而 $DY=0$，后者仍给出依赖整条可用臂长的双曲函数界。结论不要求（282），只有 HF.5 中的导数局域化推论额外使用 $m/\sqrt\beta\to\infty$。

## HF.1　有限格恒等式

采用（434）–（436）的记号。用 $L_{\rm sc}$ 表示标量生成元，以免和下文的区间长度混淆。设 $D_m>0$，$h=df$，$N=\|h\|^2$。$q_\sigma$ 为（440）中的型，$\nabla_f h_e$ 的下标 $f$ 表示输入边，范数是三维颜色块的 Hilbert–Schmidt 范数。任取**确定性**逐边标量 $\phi_e$，在 $dG_b$ 的输出支撑上为零，在远端测试所读的所有边上为 $I$。则

$$
\begin{aligned}
 D_m I^2+\sigma\|\phi h\|^2
   +\frac12 E\sum_{e,f}(\phi_e-\phi_f)^2\|\nabla_f h_e\|_{\rm HS}^2
 &\le q_\sigma(\phi h,\phi h)\\
 &=\frac{\beta}{2} E\sum_{e,f}(\phi_e-\phi_f)^2 H_{ef}(h_e,h_f).
\end{aligned}
\tag{HF1}
$$

确实 $\Pi\delta_\rho(\phi h)=I(S_m-\Pi r_\sigma)$。标量 Hessian 的两个不同边块互为转置，故左侧第三项正好是 $\|d(\phi h)\|^2$。右侧等号只需减去 $q_\sigma(h,\phi^2h)=0$。两次求和都按有序边对。若 $\phi$ 不在远端取常值，仍可把第一项删去使用其余部分。

## HF.2　把两项费用放回颜色校正

假设 $\beta\to\infty$，$m/\log(2+\beta)\to\infty$，$\beta N/(m^2D_m)\le C_*$，沿子列令

$$
 b/m\to a,\qquad L=1-a\ge7/8,\qquad
 \sigma m^2/\beta\to\lambda\in[0,\infty),\qquad
 \nu_m=\frac{\beta}{m^2D_m}\sum_e E|h_e|^2\,\delta_{t_e}
 \Longrightarrow\nu,\qquad t_e=j_e/m .
\tag{HF2}
$$

$\nu$ 在 $[0,3/2]$ 上，包含源区和远端。任取 $a<u<v<1$，在包含 $[u,v]$ 的稍大开区间取（436）的截断等于一，并使支撑紧含于 $(a,1)$。这是对（436）改换确定性内区，附录 A 的帽定位、源外方程和 $g=O(\beta/m^2)$ 的证明不变，常数允许随该区间变化。每次只需固定一个区间，若使用可数个区间则取对角子列。在 $[u,v]$ 上未限稳定支的根时间边缘即为 $\nu$。

取 $\psi\in C_c^1(u,v)$，$\Phi(t)=\int_{-\infty}^t\psi(s)\,ds$，$I=\int\psi$，$s_e=\max(u,\min(t_e,v))$。定义非负测度

$$
 \Xi_m=\frac1{2D_m}\sum_{e,f}(s_e-s_f)^2 E\|\nabla_f h_e\|_{\rm HS}^2
 \ \delta_{(s_e,s_f,|j_e-j_f|)} .
\tag{HF3}
$$

其定义域为 $[u,v]^2\times(\mathbb N_0\cup\{\infty\})$，最后一维作一点紧化。对 $\phi=s-u$ 用（HF1），再用共面层差至多一和（HF2），得到一致总质量上界。取弱极限，记限制于最后坐标为 $\infty$ 的部分为 $\Xi_\infty$。它包括层距发散、宏观层差却趋零的部分。记 $B_\Phi(s,t)=(\Phi(s)-\Phi(t))/(s-t)$，对角值为 $\psi(t)$。则同一极限的（441）可增强为

$$
 \boxed{\quad
 I^2+\lambda\int\Phi^2\,d\nu+
      \int B_\Phi(s,t)^2\,d\Xi_\infty(s,t)
 \ \le\ \mathcal C_*[\psi] .
 \quad}
\tag{HF4}
$$

右侧按（441）定义，只需把宏观测试区间替换成 $(u,v)$。若可用附录 V、R 的消去，右侧可按（450）限制。左侧两项费用仍取全体响应。

**证明中的门截断。** 沿用（439）–（440）的移动截断 $\eta$ 和 $Z=Th$，$V=\eta h+Z/m$。先固定有限程规则 $A$、盒半径 $r$ 和正阈值 $\alpha$。源和远端与 $\operatorname{supp}\psi$ 均有固定正比例间距，充分大的格上仍有 $\Pi\delta_\rho V=I(S_m-\Pi r_\sigma)$。所以

$$
 D_m I^2+\sigma\|V\|^2+\|dV\|^2\le q_\sigma(V,V).
$$

固定门时 $\|\eta-\Phi\|_\infty=O_{r,\alpha}(1/m)$，$\|Z\|\le C_A\sqrt N$。于是第二项除以 $D_m$ 的极限是 $\lambda\int\Phi^2\,d\nu$。

为说明 $dZ/m$ 不吞掉远距费用，另取确定性时间截断 $\chi$，在 $\operatorname{supp}\psi$ 的一个固定开邻域恒为一，支撑紧含于先前根截断等于一的区域。令 $C_e=\chi(t_e)(1-q_{x_e})$，其中 $q_{x_e}$ 为（439）的小盒正方向门。因 $A$ 的程固定，对充分大的格，$T=\operatorname{diag}(\psi)A C$。这一步给 $A$ 读到的**输入**槽也留足了余量。对 $q_\sigma(h,C^2h)=0$ 展开，利用 $\|\nabla h\|_{\rm int}\le C'\sqrt{\beta N}$，得

$$
 \frac{\|C\nabla h\|^2}{m^2 D_m}
 \ \le\
 \frac{\beta E\langle C^2h,Hh\rangle}{m^2D_m}
 +O_{r,\alpha,\chi}(C_*/\sqrt\beta).
\tag{HF5}
$$

左侧包含每个选中输出对**全图**输入的导数。导数落在门上的项每行只读有限个输入，故上式无体积损失。右侧主项先取格子极限，成为根积分
$\int\chi^2(1-q_{x_e})^2\langle Y_e,(HY)_e\rangle\,d\mu$。再令 $r\uparrow\infty,\alpha\downarrow0$，稳定支上 $HY=0$，有正方向的支上门趋一。被积函数由常数倍的固定邻居标记长度之和控制，故极限为零。由乘积法则

$$
 \|dZ\|\le C_A'\|C\nabla h\|+C_{A,r,\alpha,\chi}'\sqrt N.
$$

这里包括从乘法标架换至协变导数的有界联络项。故 $\|dZ\|/(m\sqrt{D_m})$ 的迭代上极限为零。并且 $\|(d\eta)\wedge h\|/\sqrt{D_m}\le C_{r,\alpha,\psi}\sqrt{C_*/\beta}$，其中按输出逐行先求 $d\eta_e$ 再反对称化。

最后只在 $|j_e-j_f|>M$ 的边对上保留外微分。把 $\eta_e-\eta_f$ 换成 $\Phi(t_e)-\Phi(t_f)$，误差只在至少一端属于 $\operatorname{supp}\psi$ 的小邻域时出现，系数为 $O_{r,\alpha}(1/m)$。取确定性标量向量 $(\chi(t),t\chi(t))$，其中 $\chi$ 在该邻域恒为一。若一端在该邻域，两端向量差的平方至少为 $c(t_e-t_f)^2$，因为 $t_e,t_f\in[0,3/2]$。逐分量应用（HF1），得这些边对的
$\sum (j_e-j_f)^2 E\|\nabla_f h_e\|_{\rm HS}^2\le C\beta N$。所以归一化后的**范数**误差至多 $C_{r,\alpha,\psi}\sqrt{C_*}/M$。固定门先取格子极限，再取 $M\to\infty$，最后扩盒和降阈值。通过反三角不等式，外微分的归一化平方至少留下（HF4）中的 $\Xi_\infty$ 项。不能将固定层距的全部 Hessian 质量也一并扣去。右侧用（440），再对固定 $A$ 取下确界，即得（HF4）。

## HF.3　整条可用臂长上的双曲函数界

若在去掉可测时间原点的稳定支后，剩余传递完全由电面平坦背景承担，则由附录 S，
$\mathcal C_*[\psi]\le\int\psi^2\,d\nu$。固定空间和（V1）下这是附录 V 的推论。若没有平坦性结论，（443）仍给 $\mathcal C_*[\psi]\le c_0\int\psi^2\,d\nu$，其中 $c_0=2/\sqrt3$。下文在前一种情形取 $c_0=1$，后一种取 $c_0=2/\sqrt3$。令 $k=\sqrt{\lambda/c_0}$。由（HF4）有

$$
 \boxed{\quad
 \liminf \frac{\beta\|h\|^2}{m^2D_m}
 \ \ge\ 
 \begin{cases}
 \sinh^2(kL)/\lambda,&\lambda>0,\\
 L^2/c_0,&\lambda=0 .
 \end{cases}\quad}
\tag{HF6}
$$

这里下极限沿满足（HF2）中参数极限的序列，平坦性条件需适用于相应子列。证明时先取 $a<u<v<1$ 为 $\nu$ 的非原子点，让 $\Phi$ 在 $[u,v]$ 从 0 升至 1，取
$\Phi(t)=\sinh(k(t-u))/\sinh(k(v-u))$，$k=0$ 用线性插值，两侧常值延拓。可先把两端略向内收再作光滑卷积，导数有一致界，端点无原子保证取极限。区间内部
$c_0(\Phi')^2-\lambda\Phi^2=\lambda/\sinh^2(k(v-u))$
为常数，区间外左侧非正。舍去（HF4）的非负 Hessian 项并让 $u\downarrow a,\ v\uparrow1$，即得（HF6）。实际只需 $\nu((a,1))$ 来支付。这里用到的长度是 $1-\lim b/m$，没有把固定的 $(1/4,3/4)$ 当作整臂。

## HF.4　任意固定预解参数下的必要条件

设 $d_m=\|S_m\|^2>0$，$\tau=(m-1)^2/(64\beta)$，$Q_\tau(G_b)\le K_*d_m$，$\sigma=\theta/\tau$，$\theta>0$ 任意固定。设
$A_\theta=K_*\max(1,\theta)$。标量谱演算给

$$
 \sigma\|h\|^2+\|r_\sigma\|^2
  =Q_{1/\sigma}(G_b)\le A_\theta d_m .
$$

故 $y_m=\sqrt{D_m/d_m}\le1+\sqrt{A_\theta}$。任取 $y_m\to y>0$ 的子列，（HF2）的费用上界自动成立，$\lambda=64\theta$。若用（V1）–（V14），可取 $\delta$ 为 $y^2/2$，所有固定 $\theta>1$ 也可用相同证明，唯一的标量谱比较改为上式，预解最大值原理的常数允许依赖 $\theta$。又 $\|r_\sigma\|\ge|1-y_m|\sqrt{d_m}$。令 $C_\theta=\cosh(8L\sqrt{\theta/c_0})$，由（HF6）

$$
 \boxed{\quad
 C_\theta^2 y^2-2y+1\le A_\theta,\qquad
 y\le \frac{1+\sqrt{1+C_\theta^2(A_\theta-1)}}{C_\theta^2}.
 \quad}
\tag{HF7}
$$

若 $y=0$，单由投影也有 $A_\theta\ge1$，所以同一式仍成立，无需除以 $D_m$。沿任意子列都可进一步令 $b/m$ 收敛，统一版本可用 $L=7/8$。例如 $c_0=1,\theta=1$ 时必要条件之一是 $D_m/d_m\le K_*/\sinh^2(7)+o(1)$。这是固定小常数，不能替换成 $o(1)$。若随后放大 $\theta$，则结论按先固定 $\theta$ 取格子极限的次序理解。

## HF.5　有限温度的导数局域化与规范旋转

（HF8）只用（HF2）的费用上界和源外方程。（HF9）–（HF10）另用内部规范等变性。（HF11）和末段的推论还使用（HF5）及其局部极限与门截断。固定 $a<u<v<1$，令 $E_0=\{e:u\le t_e\le v\}$。用 $n_e$ 记**原格**有向边起点的时间坐标，范围从 $0$ 至 $3m$，不折叠两条臂。对 $\chi(t_e)$ 和 $\chi(t_e)n_e/m$ 用（HF1），其中 $\chi$ 在 $[u,v]$ 为一并紧支于 $(a,1)$。共面差为 $O(1/m)$。若 $e\in E_0$，两项对 $(e,f)$ 的差平方和至少为 $c(n_e-n_f)^2/m^2$。所以

$$
 E\sum_{e\in E_0,f} (n_e-n_f)^2\|\nabla_f h_e\|_{\rm HS}^2
 \le C_{u,v}\beta N .
\tag{HF8}
$$

因此（282）下可选 $\sqrt\beta\ll R\ll m$，所有相隔至少 $R$ 个时间步的输入对上述内区输出的导数平方和为 $o(N)$。这控制的是构型导数，未将其换成 $h_e$ 对远端变量的条件方差。

还能排除一类比局部极限平坦更强的假设。令 $B\ge1$ 固定，$w_{ef}=B^2+(n_e-n_f)^2$。对内部顶点颜色 $\xi$，在端片取零，写

$$
 (D_A\xi)_f=\xi_z-\operatorname{Ad}_{U_f}\xi_{z'},\qquad
 (M_A\xi)_e=(\xi_x+\operatorname{Ad}_{U_e}\xi_y)/2,
 \qquad f=(z,z'),\quad e=(x,y).
$$

定义颜色空间上的容量矩阵 $\Gamma_e$ 和它的从小到大第二个本征值 $\gamma_{e,2}$，

$$
 \langle b,\Gamma_e b\rangle
  =\min_{\xi:\,(M_A\xi)_e=b}\sum_f
       \frac{|(D_A\xi)_f|^2}{w_{ef}} .
\tag{HF9}
$$

端片钉住使 $D_A$ 单射，两端在内部使约束满射。取左乘速度 $\dot U_e=h_e U_e$。内部规范变换下 $h_e$ 的系数随起点作共轭，协变导数再减去 $\tfrac12[(D_A\xi)_e,h_e]$。因此

$$
 \sum_f(\nabla_f h_e)(D_A\xi)_f=[(M_A\xi)_e,h_e].
$$

取 $\Gamma_e$ 最小的两个正交单位本征向量为约束值，相应极小解的 $D_A\xi$ 在（HF9）的加权内积下正交，平方范数即相应本征值。逐输出颜色应用 Bessel 不等式，两个正交轴与 $h_e$ 的括号平方和至少为 $4|h_e|^2$，得到逐构型下界

$$
 \boxed{\quad
 \sum_f w_{ef}\|\nabla_f h_e\|_{\rm HS}^2
 \ge 4|h_e|^2/\gamma_{e,2}.
 \quad}
\tag{HF10}
$$

取（HF5）的门 $C_e$，在 $E_0$ 上有 $\chi=1$。将（HF10）乘 $C_e^2$ 并对 $E_0$ 求和。层距平方部分用（HF8），$B^2$ 部分用（HF5）。故

$$
 \limsup_{r\uparrow\infty,\alpha\downarrow0}\limsup_m
 \frac{\beta}{m^2D_m}\,E\sum_{e\in E_0}
       \frac{C_e^2|h_e|^2}{\beta\gamma_{e,2}}
 \le C_{u,v}' C_* .
\tag{HF11}
$$

常数独立于固定的 $B$。必须先固定 $B$ 再走两个极限。一个方向可平行尚不足以触发（HF10），因为 $h_e$ 可以与之共轴。

**固定空间的可检验后果。** 设 $V$ 固定，$R=o(m)$，$R^3/\beta\to\infty$。考虑根前后各 $R$ 层的全空间柱。若柱内有每点一个正交颜色标架 $F_x$，满足所有柱内边

$$
 \|F_z-\operatorname{Ad}_{U_f}F_{z'}\|_{\rm op}
 \le K_0/\sqrt\beta 
\tag{HF12}
$$

且 $K_0$ 固定，则在**稳定支门保持为一**的部分，满足此条件的根质量趋零。特别地，若再要求柱内每张基本面均靠近正中心元，如 $\Re P_p\ge0$，则无需附加门条件。此时（HF12）迫使每个固定邻域的基本面一致趋于 $+1$，所以固定盒的 Hessian 正部趋零，任一固定 $r,\alpha$ 下 $C_e=1$ 最终自动成立。只要求伴随标架接近平行会允许负中心元，故不能略去这个区分。

证明时令 $\xi_x$ 为 $F_x b$ 乘一个时间帽，内半柱恒为一，外半柱线性降为零，柱外取零。根的平均映射偏离正交变换至多 $K_0/(2\sqrt\beta)$，调整 $b$ 可精确满足约束，范数代价有界。由 $\sum_{k\in\mathbb Z}(B^2+k^2)^{-1}\le C/B$，帽变化只在外半柱，得

$$
 \beta\gamma_{e,2}\le C V\left(K_0^2/B+\beta/R^3\right).
$$

代入（HF11），最后令 $B\to\infty$。在（282）下总能选这种 $R$。这个结论排除了长柱内贴近正平坦且在热涨落尺度保持整套平行标架的响应。它没有涵盖非中心环绕留下单一平行颜色的情形，也没有从逐个固定窗口的极限平坦推断出（HF12）。
