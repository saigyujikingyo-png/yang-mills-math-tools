# 附录 HX　一个电面或磁面的横向响应下界

本附录只用原 Wilson 乘积三球度量、真实指定源的源外方程、$h=df$ 的构型 Hessian 对称性及平坦支的协变平行结论。结论对每个横轴分别成立，不要求三个空间周期增长。单边局部热涨落已经足够给出 $1/\beta$ 量级的横向质量下界。

## HX.1　有限格结论

沿用（434）–（436）和 [HF](../wilson-filling-2026-12-21/Schur_Hessian.md)。设 $N=E\sum_g |h_g|^2$，$\beta\ge1$，$\sigma\ge0$，$\sigma/\beta$ 有界，所有空间周期至少四。$I\Subset I'\Subset(\lim b/m,1)$ 代表有固定缓冲的内区，充分大的格子上所有下述邻域都在源外。令 $s$ 为固定空间轴，$a\ne s$ 是任一其他轴，包括时间轴。取确定性 $0\le\chi_x\le1$，只在 $j_x/m\in I$ 的顶点非零，$j_x$ 为该点到最近时间端片的距离。写

$$
 N_a=E\sum_{g\parallel a,\ j_g/m\in I'}|h_g|^2 .
$$

固定乘法标架 $\dot U_g=v_g U_g$，取单位虚四元数正交基 $b_1,b_2,b_3$，$\partial_{g,k}$ 是左乘 $\exp(t b_k)$ 的标量方向导数，对系数逐项作用。$H=\operatorname{Hess}W$ 的块在此标架内写成实矩阵，$H_{a,\neg a}$ 表示只保留输出轴 $a$、输入轴不同于 $a$ 的块。对每个相关 $x$ 记

$$
 A=U_{x,s},\quad B=U_{x+\hat s,a},\quad
 C=U_{x+\hat a,s},\quad D=U_{x,a},\quad
 P=ABC^{-1}D^{-1},\quad f=(x,a).
$$

下标 $A,B,C,D$ 也指相应原边。定义

$$
 R_f=(H_{a,\neg a}h_{\neg a})_f,\qquad
 T_{f,k}=\sum_{g\not\parallel a}(\partial_{B,k}H_{fg}) h_g .
 \tag{HX1}
$$

$T$ 只微分 Hessian 的系数。下文证明

$$
 \boxed{\quad
 E\sum_x\chi_x^2\sum_{k=1}^3 |T_{f,k}|^2
 \le C\sqrt{\beta N N_a}.
 \quad}
 \tag{HX2}
$$

常数只依赖所需缓冲、$\sigma/\beta$ 的上界和固定的局部几何，不含空间体积。实际上可用加宽固定格数的内区代替 $I'$。同一个 $a$ 轴内的两条对边 $f,B$ 是这个估计的关键。

## HX.2　源外乘子与加权分部

记 $\mathcal L=\nabla_\rho^*\nabla$ 为构型上的粗糙 Laplacian，$\rho\propto e^{\beta W}$，$W=\sum_p\Re P_p$，$\Re=\operatorname{Tr}/2$。在源外逐槽有

$$
 \mathcal L h_g=\beta(Hh)_g-(2+\sigma)h_g.
 \tag{HX3}
$$

在本节使用的内区输出及其任一固定宽度邻域，$\|\mathcal L h\|\le C\beta\sqrt N$，$\|\nabla h\|\le C\sqrt{\beta N}$。第一式由每行每列有界和（HX3），第二式由逐输出与 $h_g$ 配对再分部。内区的选择与构型无关。粗糙 Laplacian 的连接只在同一个输出槽内作用，限制输出与其交换。

下列记账均允许对 $x$ 求和，每个 $x$ 取固定数目的固定距离邻边。令 $i=(l,k)$ 为这类方向，$w_i=\partial_i W$，$g$ 为这类输出。因乘法标架方向保持 Haar，$\|\partial_i w_i\|_\infty\le C$，对 $w_i |h_g|^2$ 分部并吸收交叉项，

$$
 \beta E[w_i^2|h_g|^2]
 \le C E|h_g|^2+
 2 E[|w_i|\,|h_g|\,|\nabla_i h_g|] .
$$

由邻接重数有界及上面的梯度界，

$$
 \sum_{x,i,g} E[w_i^2|h_g|^2]\le C N/\beta .
 \tag{HX4}
$$

这里求和仅指每个 $x$ 对应的有限组 $(i,g)$，不计全图笛卡尔积。度量相容性保证对范数平方用协变导数无误。

定义横向测试

$$
 Z_f=\chi_x^2\sum_{k,g\not\parallel a}
 \left[\beta(\partial_{B,k} W)(\partial_{B,k}H_{fg})
                 +\partial_{B,k}^2 H_{fg}\right] h_g ,
 \qquad Z_{\neg a}=0 .
 \tag{HX5}
$$

求和中 $k=1,2,3$，$g$ 取所有非 $a$ 轴边，实际只读有界邻域。方括号是系数的一维加权散度，$h_g$ 在此式不受导数。以 $Z=Mh$ 记这一局部矩阵。则

$$
 \|Z\|+\beta^{-1}\|\mathcal L Z\|\le C\sqrt{\beta N}.
 \tag{HX6}
$$

具体地，$M$ 的每行列仅有有界多个非零块。每块的范数至多 $C(1+\beta\sum_i|w_i|)$，一阶和二阶协变导数一致至多 $C\beta$，且只在固定数目的局部方向上非零。这里 Wilson 系数的固定阶导数有界，乘法标架的连接系数也有界。由（HX4）得 $Z$ 的界。用诱导连接展开

$$
 \mathcal L(Mh)=M\mathcal Lh-2\sum_i(\nabla_i M)\nabla_i h
                  +(\mathcal L M)h .
$$

第一项除以 $\beta$ 后，用（HX3）表示成 $M$ 乘一个局部有界矩阵作用于 $h$，故再用（HX4）即足够。第二项除以 $\beta$ 后至多花 $C\sqrt{\beta N}$，这里用的是选中输出对所有输入的梯度总和。最后一项的无权二阶部分除以 $\beta$ 后块范数有界，漂移部分为 $-\sum_i w_i\nabla_i M$，由（HX4）也符合（HX6）。没有要求上确界意义的 $|dW|=O(\beta^{-1/2})$。

以 $Z$ 测试输出轴 $a$ 的（HX3），将粗糙 Laplacian 全移至 $Z$。得到

$$
 E\sum_f\langle Z_f,R_f\rangle
 =\left\langle
   [\beta^{-1}(\mathcal L+2+\sigma)-H_{aa}]Z,h_a
 \right\rangle,\qquad
 \left|E\sum_f\langle Z_f,R_f\rangle\right|
 \le C\sqrt{\beta N N_a}.
 \tag{HX7}
$$

$H_{aa}Z$ 仅扩宽固定格数，所以右端只需 $I'$ 内的 $a$ 轴质量。

## HX.3　用 Hessian 转置消去伴随误差

对（HX7）左侧按（HX5）在 $B$ 边方向分部。由 $\int(\beta w_i L+\partial_i L)F\,d\rho=-\int L\partial_i F\,d\rho$，得

$$
 \begin{aligned}
 E\sum_f\langle Z_f,R_f\rangle
 ={}&-E\sum_{x,k}\chi_x^2|T_{f,k}|^2\\
 &-E\sum_{x,k}\chi_x^2\left[
 \left\langle\sum_{g\not\parallel a}(\partial_{B,k}H_{fg})
       \partial_{B,k}h_g,R_f\right\rangle
 +\left\langle T_{f,k},\sum_{g\not\parallel a}H_{fg}
      \partial_{B,k}h_g\right\rangle\right].
 \end{aligned}
 \tag{HX8}
$$

所有出现的 $g$ 都与 $B$ 不同。因为 $h=df$ 是标量势的梯度，不同边的乘法标架交换，故分量上有
$\partial_{B,k}h_g^j=\partial_{g,j}h_B^k$。这是原始构型 Hessian 的对称性，无需在同一边上交换非交换导数。余项每一项均为有界局部系数乘 $h_l\partial_{g,j}h_B^k$ 的有限和。沿 $g,j$ 再分部，把导数移给系数、$h_l$ 或密度。由 Cauchy 不等式、（HX4）和梯度界，三类总和分别至多为

$$
 C\sqrt{N_a N},\qquad C\sqrt{\beta N_a N},\qquad
 C\beta\sqrt{N_a}\sqrt{N/\beta}.
$$

这里 $B$ 总是横向边，所有槽的重数有统一界。结合（HX7）–（HX8）即证（HX2）。

## HX.4　非阿贝尔主项及后果

因为 $B$ 与 $f$ 仅共用一面，$\partial_{B,k}H_{fg}$ 仅在 $g=A,C$ 处可能非零，前提仍是 $g\not\parallel a$。令 $X=h_A$，$Y=\operatorname{Ad}_D h_C$，$v_k=\operatorname{Ad}_A b_k$。对 $D$ 的左乘梯度为 $\operatorname{Im}P$，故这一面作用在 $R_f$ 中的贡献为 $\operatorname{Im}(XP-PY)$，并且 $\partial_{B,k}P=v_k P$。于是

$$
 T_{f,k}=\operatorname{Im}(Xv_k P-v_k P Y),\qquad
 \sum_k|T_{f,k}|^2=8|X|^2
 \quad\text{当 } P=1,\ Y=X .
 \tag{HX9}
$$

最后一式使用 $[X,v_k]=2X\times v_k$。只需一个面及两条对边的颜色相干，未使用非中心环绕可消去的假设。交换群在此处没有同样的括号主项。

在（436）中令 $\zeta=1$ 于 $I$ 邻域，$M_m=m^2D_m/\beta$，假设 $N/M_m\le K$。取 $\chi_x=\chi(j_x/m)$ 为支撑紧含于 $I$ 的连续时间帽。若相应带根极限中

$$
 A_s=\int_{\mathcal F,\ e\parallel s}\chi(t)^2\,d\mu>0,
$$

其中 $\mathcal F$ 为全平坦支，且标记在该支逐轴协变平行，则（HX9）、非负核截断和弱收敛给
$\liminf_m M_m^{-1} E\sum_{x,k}\chi_x^2 |T_{f,k}|^2\ge 8 A_s$。这里以 $A$ 为根将 $h_A,h_C$ 同除以 $|h_A|$，原来 $h_A=0$ 的槽可能遗漏非负贡献，不会使下界失效。故（HX2）推出

$$
 \boxed{\qquad
 \liminf_m\ \beta\,N_a/N\ \ge\ (8A_s/(C K))^2>0
 \qquad (a\ne s).
 \qquad}\tag{HX10}
$$

对每一横轴都可单独使用。条件也可以改为一个正根质量的事件，其上（HX9）右侧的局部要求成立。固定空间周期、非中心平坦环绕留下的单一平行色同样满足上述局部要求。这个结果约束了有限格中消失的横向分量能有多小，但 $1/\beta$ 仍可趋零，故不能从中排除极限仅在一条轴上有质量的情形。
