# 附录 HK　固定三维空间的平坦支与整圈旋转

[HC](Ward_capacity.md) 在增长空间切片上给出了逐行规范约束的上界。固定三维空间时，单用局部三面会在（HC9）留下一项不趋零的费用。这里改用三条绕空间一周的环，证明**全平坦极限背景上**的逐行最小费用仍然消失。结论只用于（HC2）中的最小值。没有将（HC3）最后一项视为零。

## HK.1　把费用和响应分别取极限

固定周期 $N_1,N_2,N_3\ge4$，$V=N_1N_2N_3$。固定 $B\ge1$，用（HC1）任一权。在（HF2）的序列上取 $E_0$ 为（HF8）所用的内区，固定一条臂或同时考虑两臂。假定内部规范水平性及前稿局部极限的稳定支结论，包括（HF5）先固定门后扩大的估计。用 $\omega_e$ 表示以 $e$ 为根的背景，记录臂、轴、宏观层号以及链路，不记录 $Y$。考虑下列有限测度

$$
 \begin{aligned}
 d\mu_m^0&=\frac{\beta}{m^2D_m}\,E\sum_{e\in E_0}|h_e|^2\,\delta_{\omega_e},\\
 d\lambda_m^0&=\frac{1}{m^2D_m}\,E\sum_{e\in E_0,f}\|\nabla_f h_e\|_{\rm HS}^2\,\delta_{\omega_e},\\
 d\pi_m^0&=\frac{1}{m^2D_m}\,E\sum_{e\in E_0}\mathcal P_e(w)\,\delta_{\omega_e}.
 \end{aligned}
 \tag{HK1}
$$

它们分别由（HF2）、源外内区估计、（HC1）–（HC3）一致控制。沿共同子列取弱极限 $\mu^0,\lambda^0,\pi^0$。无需在半径增长的有限盒上先挑出平坦样本。记 $\mathcal F$ 为所有基本面为单位元的背景集合，包含一切环绕共轭类。则

$$
 \lambda^0(\mathcal F)=0,\qquad
 \boxed{\quad\pi^0(\mathcal F)=0.\quad}
 \tag{HK2}
$$

第一式直接由（HF5）获得。在 $E_0$ 上取 $\chi=1$，$C_e=1-q_{x_e}$。对固定盒和阈值，该连续门在每个全平坦极限背景均为一。因此 $\lambda^0(\mathcal F)\le\int(1-q)^2d\lambda^0$，右边随盒扩大、阈值下降趋零。

以下证明第二式。所有测试均先取只读有限坐标的有界光滑实函数 $\eta=\eta(\omega_e)$，支持在给定开柱集内，先逐格计算再通过弱极限。若两边得到关于 $\eta^2$ 的积分支配，则在开柱集上得到相应的 Borel 测度支配。这由连续非负测试开平方、光滑柱函数局部逼近和测度正则性推出。由此才在极限中限制到指定事件。求导时不使用事件指示。

## HK.2　非中心环绕

记 $C_i$ 为从 $x_e$ 出发沿正空间轴 $i$ 绕行一圈的链路乘积，$p_i=\operatorname{Im} C_i$。先讨论 $|p_i|>\delta>0$ 的开柱集。令 $n=p_i/|p_i|$，$h_e^\perp=(I-nn^*)h_e$。所有颜色系数均用起点标架。沿该圈求和，若 $\mathcal E=\sum_f|(D\xi)_f|^2/w_{ef}$，有

$$
 2\delta |n\times\xi_{x_e}|
 \le |(1-\operatorname{Ad}_{C_i})\xi_{x_e}|
 \le C(V,B)\sqrt{\mathcal E},\qquad
 |M\xi-\xi_{x_e}|\le B\sqrt{\mathcal E}/2.
$$

单圈长度和涉及的权均有界。以（HC4）的三张局部方格再得 $|M\xi|^2\le C(V,B)(1+a_{x_e}^{-1})\mathcal E$。将 $M\xi$ 在 $n$ 轴上和垂直方向拆分，用 $J_hM\xi=[M\xi,h_e]$，及（HC2）中秩至多三的迹至多为三倍算子范数平方，得

$$
 \mathcal P_e(w)
 \le C(V,B,\delta)\left[|h_e|^2+a_{x_e}^{-1}|h_e^\perp|^2\right].
 \tag{HK3}
$$

记 $\mu_m^\perp$ 按（HK1）第一行把 $h_e$ 换为 $h_e^\perp$，只在该开集上使用，若需全局定义可把投影算子平滑有界延拓，并在 $|p_i|\le\delta/2$ 处置零。在（HC6）用 $\eta h_e^\perp$ 替代 $h_e$。导数落在投影或 $\eta$ 上的项由 $C_{\eta,\delta,V}E|h_e|^2$ 控制，求和除以 $m^2D_m$ 后为 $O(1/\beta)$。故该开集上

$$
 d\pi^0\le C(V,B,\delta)(d\mu^\perp+d\lambda^0).
 \tag{HK4}
$$

$\mu^\perp$ 是原带标记根极限乘 $|(I-nn^*)Y_e|^2$ 后投影的子测度。若 $E_0$ 有边界原子，只需其被稍大内区的上述测度支配。前稿（463）的证明给出全平坦极限上 $Y$ 提升至覆盖格后逐轴协变平行，所以沿闭合空间圈返回原根时 $\operatorname{Ad}_{C_i}Y_e=Y_e$。非中心圈在伴随空间中只有 $n$ 这一条不动轴。因此 $\mu^\perp(\mathcal F)=0$。取三个 $i$ 和可数个正 $\delta\downarrow0$，由（HK4）消去全部至少含一非中心环绕的平坦支。

## HK.3　中心环绕

余下 $\mathcal F_{\rm c}=\mathcal F\cap\{p_1=p_2=p_3=0\}$。令 $a^\circ=\min_{|v|=1}\sum_{i=1}^3|p_i\times v|^2$。沿三条整圈取代基本面重复（HC4），根平均值与起点值之差仍由根边控制，得到

$$
 \mathcal P_e(w)\le C(V,B)(1+(a^\circ)^{-1})|h_e|^2 .
 \tag{HK5}
$$

所有中心环绕都落在此式的奇点上。直接用单根变量的 Hardy 估计会付 $O(\beta)$。下面通过三组切面上的同步变形降低这笔费用。

固定整数 $L\ge2$，先固定参考背景 $\omega_*\in\mathcal F_{\rm c}$。在根时刻前后 $L+2$ 个时间步的整空间柱中，参考伴随连接平坦，且基本群三条生成圈的伴随运输均为恒等。故能选正交标架 $F_z\in SO(3)$，使 $F_z=\operatorname{Ad}_{U_f^*}F_{z'}$ 对每条参考边 $f=(z,z')$ 成立，根起点处 $F_{x_e}=I$。上标星在这里表示参考链路。

令 $b_L(k)=(1-|k|/L)_+$，取固定单位正交颜色基 $b_\alpha$。定义九个光滑向量场 $Z_{i\alpha}$。只在正方向为 $i$ 的空间边 $f=(z,z+\hat i)$、$z_i=(x_e)_i$ 时赋值

$$
 Z_{i\alpha}U_f=b_L(n_f-n_e)(F_z b_\alpha)U_f ,
 \tag{HK6}
$$

其余取零。标架采用**冻结的参考背景**，不随当前链路变化。这些场保持积 Haar，平方长度至多 $C V L$。根层的第 $i$ 条环绕只在起始边穿过第 $i$ 个切面，因此对任意当前构型恰有 $Z_{i\alpha} C_j=\mathbf1_{\{j=i\}}b_\alpha C_i$。九个场无需相互交换。

在参考点，每个空间基本面的有序一阶变分为零。确实，若它穿过切面，穿过的是两根反向计入的平行边，在该面同一标架中的速度相同。每个穿过切面的电面则只剩相邻两层 $b_L$ 的差。由于每个参考面都为单位元，$-Z_{i\alpha}^2\Re P$ 等于面运输一阶变分的平方。故

$$
 -Z_{i\alpha}^2 W(\omega_*)\le C V\sum_k|b_L(k+1)-b_L(k)|^2
 \le C' V/L.
 \tag{HK7}
$$

左边只读固定柱。对每个参考点取开柱邻域，使九个上界在其中都以两倍常数成立。这里固定 $L$ 后才取邻域，不要求它在 $L$ 上一致。

在任一这样的邻域取 $\eta$。对（HC5）把 $q_i$ 换成 $p_i$。给定 $j$，用 $i\ne j$ 的六个 $Z_{i\alpha}$ 作梯度分量，用各自平方和作 Laplacian。由于每个场精确推动一个圈的左乘并保持第 $j$ 圈，仍有 $\Delta s_j=8-8s_j$、$|\nabla s_j|^2\le4s_j$。零向量处的 $n_j$ 无需横向可微。可先用 $|p_j|$ 的截断避开零点，所用六个方向对截断求导均为零，再放开。整圈乘积对积 Haar 具有连续分布。用（HC6）的分部计算，因每个 $Z_{i\alpha}$ 的 Haar 散度为零，保留（HK7）的上界，对 $u=\eta |h_e|\sqrt\rho$ 得

$$
 E\frac{\eta^2|h_e|^2}{a^\circ}
 \le C\left[
 (1+C' V\beta/L) E\eta^2|h_e|^2+
 VL\, E\eta^2\sum_f\|\nabla_f h_e\|^2+
 C_{\eta,L,V} E|h_e|^2\right].
 \tag{HK8}
$$

导数落在 $|h_e|$ 上时用 $|Z|h_e||\le |Z|\,|\nabla h_e|$。估计对每个根都用平移后的同一参考标架，常数与格子序号无关。乘（HK5）的系数、按根求和并除以 $m^2D_m$，在所选开柱邻域内得到

$$
 d\pi^0\le C(V,B)\left[L^{-1}d\mu^0+L\,d\lambda^0\right].
 \tag{HK9}
$$

对每个固定 $L$，这些邻域覆盖 $\mathcal F_{\rm c}$，系数一致。可取可数子覆盖，按首次进入的邻域将极限事件划成互不相交的 Borel 集再求和。于是
$\pi^0(\mathcal F_{\rm c})\le C(V,B)\mu^0(\mathcal F_{\rm c})/L$，因为 $\lambda^0(\mathcal F)=0$。令 $L\to\infty$ 即得（HK2）。

**限度。** 先固定窗口和门，取格子极限，再放大窗口。没有给有限温度下逐个构型的统一上界。虽然（HK2）可与（HF12）相容，它没有断言长柱上的颜色标架必处处接近平行。也没有排除跨输出行的 Hessian 对称性、进一步的水平导数方程或指定源条件产生额外正费用。
