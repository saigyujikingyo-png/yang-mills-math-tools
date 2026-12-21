# 附录 VC　构型谱截断与单轴传递的横向费用

本节加强 [HA5](../wilson-ward-2026-12-21/Ward_axis.md)。若一条空间轴在平坦支有正响应，则较宽内区的其余三轴合计至少要有 $c\log R/\beta$ 比例的质量，尺度见 VC.4。这比 $c/\beta$ 多一个随窗口发散的因子。这里没有对每一横轴分别获得此因子。

## VC.1　任意输出投影的构型导数上界

用（470）的原边记号。$H=\operatorname{Hess}W$，$W$ 是 Wilson 基本面实部之和，$h=df$，$N=\|h\|^2$，$\beta\ge1$，$\sigma\ge0$。构型导数采用各边单位三球的乘积联络，$L^2$ 内积含完整后验 $\rho$。令

$$
 A=\beta^{-1}(\nabla_\rho^*\nabla+2+\sigma) .
$$

这是非负的构型算子，对每个输出边单独作用。在源外有 $(A-H)h=0$。取 $u_e=\eta_e h_e$，其中实确定性标量 $\eta_e=\eta(j_e/m)$ 支撑在源外、有固定内区缓冲，$|\eta|\le1$，$|\eta'|\le C$。因 $H$ 只连接共面边，行列绝对范数和至多 24，

$$
 b=(A-H)u=[\eta,H]h,\qquad
 \|b\|\le C\sqrt N/m,\qquad
 \|u\|^2+\|A^{1/2}u\|^2\le C N .
 \tag{VC1}
$$

最后一项由 $(A-H)u=b$ 与 $u$ 配对得到。所有常数与体积无关。对任意确定性输出边子集的正交投影 $P$，有

$$
 \boxed{\quad
 \|\nabla Pu\|^2+(2+\sigma)\|Pu\|^2
 \le 27\beta\|Pu\|^2+C(1+\beta/m^2)N .
 \quad}
 \tag{VC2}
$$

关键在于右端用 $\|Pu\|^2$ 一次。直接把 $Pu$ 与 $Hu$ 配对通常只给 $\|Pu\|\sqrt N$。

**证明。** 在构型切丛上 $H$ 的诱导协变导数满足

$$
 \|(\nabla H)v\|\le C\|v\|.
$$

逐块看，每个 $H_{ef}$ 只来自含 $e,f$ 的基本面，读有限个输入边，所有一阶导数及联络系数一致有界。对固定 $e$ 求和使用有界邻接度，每个输入槽 $v_f$ 至多被有界次重复，故此估计没有格点总数因子。由 $H^*=H$、乘积求导及分部，两个导数分别落在 $v,w$ 上的项相消，得到型交换子界

$$
 |\langle v,[A,H]w\rangle|
 \le \frac C\beta(\|\nabla v\|\|w\|+\|v\|\|\nabla w\|).
 \tag{VC3}
$$

取 $Q=(1+A)^{-1}$。在（VC3）两侧代入 $Q$，由 $\|\nabla Q\|\le\sqrt\beta/2$ 得 $\|[Q,H]\|\le C/\sqrt\beta$。这里的交换子等式可直接对型定义，不需估计漂移项的逐点上界。

在 $[0,1]$ 上取固定光滑函数 $g$，$0\le g\le1$，在 $[0,1/28]$ 为一，在 $[1/27,1]$ 为零，向外光滑紧支延拓。令 $F=g(Q)$。由 Fourier 反演和 $\|[e^{itQ},H]\|\le |t|\,\|[Q,H]\|$ 得 $\|[F,H]\|\le C/\sqrt\beta$。于是 $z=Fu$ 支持在 $A>26$ 的谱段且

$$
 \|(A-H)z\|\le \|F b\|+\|[F,H]u\|
 \le C(\beta^{-1/2}+m^{-1})\sqrt N .
$$

在该段 $\langle z,(A-H)z\rangle\ge (1-24/26)\|A^{1/2}z\|^2$，故

$$
 \|\mathbf1_{[27,\infty)}(A)A^{1/2}u\|^2
 \le \|A^{1/2}z\|^2\le C(\beta^{-1}+m^{-2})N .
 \tag{VC4}
$$

$P$ 与 $A$ 交换，故高谱部分即使全落在 $P$ 中也只付（VC4）右端。其余部分至多 $27\|Pu\|^2$。乘回 $\beta$ 即得（VC2）。

**利用源外缓冲去掉 $\beta/m^2$。** 设 $P_0$ 为任何固定内区全部输出槽的投影，$P_j$ 为沿共面邻接关系从这一区域走至多 $j$ 步能到达的所有输出。令 $J\ge c m$，取 $c>0$ 足够小，确保 $P_j$ 在 $0\le j<J$ 时均落在源外。记 $z_j=F P_j h$。由 $P_j A h=P_j H P_{j+1}h$，$A,F$ 与各 $P_j$ 交换，有

$$
 A z_j=P_j H z_{j+1}+P_j[F,H]P_{j+1}h,\qquad
 26\|z_j\|\le\|A z_j\|\le24\|z_{j+1}\|+C\sqrt{N/\beta}.
 \tag{VC4a}
$$

从 $\|z_J\|\le\sqrt N$ 逆迭代，用 $24/26<1$，对 $j=0,1$ 有 $\|z_j\|\le C(\beta^{-1/2}+e^{-c'm})\sqrt N$。再按原式估计 $\|Az_0\|$，从而 $\|A^{1/2}z_0\|$ 也有同一上界。对任意确定性边子集投影 $P\le P_0$，分高低谱后得到

$$
 \boxed{\quad
 \|\nabla Ph\|^2+(2+\sigma)\|Ph\|^2
 \le 27\beta\|Ph\|^2+C(1+\beta e^{-c''m})N .
 \quad}
 \tag{VC4b}
$$

特别地，取 $P$ 只读该内区中一根坐标轴 $a$ 的全部输出，记这些输出总质量为 $N_a$。在 $m/\log(2+\beta)\to\infty$ 和 $N/M_m\le K$ 下，

$$
 \frac1{M_m} E\sum_{\substack{e\in\operatorname{supp}P\\f\text{ 任意}}}
 \|\nabla_f h_e\|_{\rm HS}^2
 \le 27\,\frac{\beta N_a}{M_m}+C K .
 \tag{VC4c}
$$

这里 $f$ 遍历全部输入，包括源区。甚至 $P_0$ 本身可取不光滑的输出集合，只须有上述缓冲。高谱估计也可直接用于 $u=\eta P_0h$，因为确定性逐槽乘子与 $F,A$ 交换。

（VC2）的原证明还允许 $P$ 为构型依赖的光滑输出投影，只要 $\|(\nabla P)v\|\le C\|v\|$ 一致成立。此时保留高谱测试 $F$ 的支撑阈值 26，在上一步直接对 $z=FPu$ 使用
$\|z\|\le\|P Fu\|+\|[F,P]u\|\le C(\beta^{-1/2}+m^{-1})\sqrt N$，但此式本身还没有高谱半阶矩。为给出半阶矩，将（VC3）中的 $H$ 改为 $P$，使用 $\|(1+A)^{1/2}Q\|\le1$、$\|\nabla Q(1+A)^{1/2}\|\le\sqrt\beta$ 得
$\|(1+A)^{1/2}[Q,P]\|\le C/\sqrt\beta$。Fourier 反演中 $e^{itQ}$ 与 $(1+A)^{1/2}$ 交换，故同样有 $\|(1+A)^{1/2}[F,P]\|\le C/\sqrt\beta$。再对 $PFu$ 用乘积法则和（VC4）中间的 $\|A^{1/2}z\|$ 界即可。若 $P$ 的所有输入均在 $P_0$，以 $P_0 h$ 替代 $u$，用（VC4a）所得的 $z_0$ 界可同样得到（VC4b）。下文只用确定性输出边投影。

## VC.2　同向与横向的混合块

固定空间轴 $s$，$P$ 取其余三个轴的投影，记 $u_\perp=Pu$、$u_s=(1-P)u$。用 $u_\perp$ 测试（VC1），得到

$$
 \langle u_\perp,H u_s\rangle
 = \|A^{1/2}u_\perp\|^2
 -\langle u_\perp,H u_\perp\rangle
 -\langle u_\perp,b\rangle .
$$

有界块范数、（VC2）和 Young 不等式给出

$$
 \boxed{\quad
 |\langle u_\perp,H u_s\rangle|
 \le C\big[\|u_\perp\|^2+(\beta^{-1}+m^{-2})N\big].
 \quad}
 \tag{VC5}
$$

只对**整个混合块**有这个估计。逐面先取绝对值会丢失（VC5）所需的等式。

## VC.3　空间相位恰好读出同一个混合块

固定嵌套内区 $I\Subset I'\Subset(\lim b/m,1)$，令 $\eta=1$ 于 $I$、紧支于 $I'$。记

$$
 p_\perp=\frac1N E\sum_{t_e\in I',\,e\not\parallel s}|h_e|^2,\qquad N>0 .
$$

用 [HA](../wilson-ward-2026-12-21/Ward_axis.md) 的正向边中点 $p_e$、周期欧氏距离 $r_{ef}$ 与短轴差 $z_s=(p_f-p_e)_s$。取 $16\le R\le N_s/16$，其中 $N_s$ 为空间周期，$k$ 为 $2\pi/N_s$ 的整数倍且 $1/(2R)\le k\le1/R$。在（HF1）对实、虚部分别使用确定性乘子 $R\eta_e e^{ikp_e^s}$，省去远端读数和屏蔽项后相加。乘子差平方为

$$
 R^2(\eta_e-\eta_f)^2+2R^2\eta_e\eta_f(1-\cos(k z_s)).
$$

在 $t_e,t_f\in I$ 且 $r_{ef}\le R$ 时至少为 $c z_s^2$。右侧共面项中第一部分按行列范数至多付 $C\beta R^2N/m^2$。第二部分按边轴分三种情况。

* 两边均平行 $s$ 时，相位相同。
* 两边均横向时，$R^2(1-\cos(k z_s))\le C$，至多付 $C\beta p_\perp N$。
* 一边沿 $s$、另一边横向时，只要 $H_{ef}$ 非零，就有 $|z_s|=1/2$。因此整组混合项的贡献恰为 $2\beta R^2(1-\cos(k/2))\langle u_\perp,H u_s\rangle$。此处未删除任何带符号配对。

使用（VC5）即得

$$
 \boxed{\quad
 \frac1N E\!\!\sum_{\substack{t_e,t_f\in I\\r_{ef}\le R}}
 z_s^2\|\nabla_fh_e\|_{\rm HS}^2
 \le C\left[\beta p_\perp+1+\frac{\beta R^2}{m^2}\right].
 \quad}
 \tag{VC6}
$$

此项没有引入辅助模型，没有假设平坦性。使用中点位置保证所有混合项的相位差完全相同。

## VC.4　合并单轴下界

沿（470）的序列，$N\asymp M_m=m^2D_m/\beta$。兼用前稿（474）及（477）至（479）的条件，所有空间周期趋于无穷。设 $s$ 的门内质量有固定正下界，精确定义采用（HA1）中的 $A_s$，门和内区如（HA4）。取 $R\to\infty$，$R=O(W_0^{2/3})$。由（HA4）、（VC6）得

$$
 \beta p_\perp+1+\frac{\beta R^2}{m^2}\ge c\log R .
 \tag{VC7}
$$

特别地，若 $m/\sqrt\beta\to\infty$，可取 $R=\lfloor\min(W_0^{2/3},m/\sqrt\beta)\rfloor$，于是
$$
 \boxed{\qquad p_\perp\ge c'\frac{\log R}{\beta} .\qquad}
 \tag{VC8}
$$

若主轴随格子改变，可逐格选门内质量最大的空间轴，只要三轴之和有正下界。此时其余轴的总质量下界也可转到任一预定空间主轴的补集。确实若预定轴不同于所选轴，其补集已包含所选轴的正质量。以上未声称每一个横轴单独满足（VC8）。

**不用增长门的较弱结论。** 只需所有空间周期趋于无穷、$N\asymp M_m$、$m/\sqrt\beta\to\infty$，以及固定内区根极限中有 $\mathfrak m_s=\int_{\mathcal F,e\parallel s}\chi(t)^2\,d\mu>0$ 且其上标记协变平行。则沿该子列 $\beta p_\perp\to\infty$。证明先固定 $R$，采用 [HS.3](../wilson-ward-2026-12-21/Ward_symmetric.md) 中的局部门，先取格子极限再放开门。在（HA1）的未估计对称测试中，此时对角项按换根计数，所有路径平移在全平坦事件中一致，故分母按（HA2）–（HA3）的球壳求和至多为 $(60\pi^2\log R+C)\int_{\mathcal F,e\parallel s}\chi^4\,d\mu$。分子为 $(8\mathfrak m_s\log R)^2$。这一步是在同一双线性型中展开后换根，不以零槽处的一侧平方直接取极限。故（VC6）在每个固定 $R$ 上给 $\liminf_m(\beta p_\perp+1)\ge c\mathfrak m_s\log R$，最后令 $R\to\infty$ 即得。

这排除横向响应只有 $O(N/\beta)$ 的单轴候选。由于 $(\log R)/\beta$ 仍可趋零，局部极限只有一条轴保持正质量的情形没有被排除。
