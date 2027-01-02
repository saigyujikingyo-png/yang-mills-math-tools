# NS · 由满强度切口向中段倒推

**PROVED-DRAFT。** 在 [ETD59 RC1](../etd59-wilson-thermal-20270102/RECORD.md) 的实际 Wilson 律上，满强度切口之后的全部剩余信息由一次热迹平移控制。NS2 从端点向内覆盖一段显式宽度。NS3–4 将更宽区间的困难缩至只给定左侧记录时的空间协方差。后一条件未在目标弱耦合轨道证成。

沿用 [ON1](../etd59-wilson-thermal-20270102/ONE.md)。周期 h 是偶数，$h\ge4$，空间 $(2j)^3$ 不变，$m=3(2j)^3,\ n=4m$。令 $P=T/\lambda_0=DD^*$，D 为 RC1 除去首根平方根的因子。记 $Z_r=\operatorname{Tr}P^r,\ F(r)=\log Z_r$，
$$
 \Delta=F(h-1)-F(h),\quad B=2F(h/2)-F(h).
$$
由凸性，$0\le\Delta\le B/h$。$x,y$ 是一道时间步两端运输到同一标架的整片，$Y=x+y$。右侧满强度记录为 v。令 $U_s=\sqrt sY+G$，$G\sim N(0,I_n)$ 独立。定义
$$
 D_s=I(x,y;v\mid U_s),\qquad
 L(a)=\int_a^\beta E\|E[Y\mid U_s,v]-E[Y\mid U_s]\|^2\,ds
 =2(D_a-D_\beta).
$$
末式由 $D_s=I(x,y;v)-I(U_s;v)$ 及 ON1。整片平方和等于指定正向空间键的均方乘 m。对 RC2 双积分，任一侧强度超过 a 的并集代价至多 $2L(a)$。

## NS1 · 满强度后仍未解释的信息

令 $H=P^{h/2-1}D,\ K=D^*H$。在下式显式保留定向端点，用未作 Gauss 平均的 $D_0(x,u)=W(x)\exp(\sqrt\beta x\cdot u-\beta m/2)/\sqrt{\lambda_0}$，其中 W 取与 T 同一归一化约定。$D=G_{\rm Gauss}D_0$。H 的左端有 Gauss 投影，故 $K=D_0^*H$。给定真实跨步时间键，先将一侧运输到对侧，再用同一组顶点 Haar 元共同旋转两端。对被切开的两段弧，各段余下传递有至少一步，端点规范变换不改弧权。因而实际定向端点在共同标架下的密度是
$$
 p(x,y,u,v)=D_0(x,u)D_0(y,u)H(x,v)H(y,v)/Z_h .
$$
这里 u 是 $U_\beta$，记录用标准高斯底。沿 u 积分恰恢复 $D_0D_0^*$ 的未投影跨步权，其余弧上的 Gauss 投影仍在。将 $D_0$ 擅自换成 D 会对两端独立重选标架，破坏 Y 的生成律。$D_0$ 的算子范数也为一。事实上 $D_0D_0^*$ 为连续严格正核，在同步顶点变换下不变，唯一正首态必规范不变，在该子空间上与 P 相同。

记行长 $f_x=\|H_x\|,\ k_u=\|K_u\|$，单位行 $\psi_x=H_x/f_x,\ \phi_u=K_u/k_u$，令 $c=\langle\psi_x,\phi_u\rangle>0$。给定 u,v 时 x,y 条件独立同分布。给定 x,u 时 v 的密度是 $\psi_x\phi_u/c$，给定 u 时为 $\phi_u^2$。若 $J_x=\log[p(v\mid x,u)/p(v\mid u)]$，则
$$
 E[e^{J_x}\mid x,u]=c^{-2},\qquad
 E e^{J_x/2}\le E[1/c]
 =\langle f,D_0 k\rangle/Z_h\le e^{\Delta/2}.
$$
故 $I(x;v\mid u)\le\Delta$。同理于 y。由条件独立，
$$
 \boxed{D_\beta=2I(x;v\mid u)-I(x;y\mid u)\le2\Delta.}
$$
这个余量不含字母表大小、空间体积或熵对数。它本身不控制 $I(u;v)$。

## NS2 · 噪声方差变换给非零端带

参照 [van Erven–Harremoës 的 Rényi 散度及乘积可加性](https://arxiv.org/pdf/1206.2459#page=16)，这里计算同均值不同方差的似然矩。写
$$
 J=\log\frac{p(v\mid x,y)}{p(v\mid u)}
 =J_x+J_y+\log\frac{p(x\mid u)p(y\mid u)}{p(x,y\mid u)} .
$$
末项指数均值为一。Hölder 以权 $2/5,2/5,1/5$ 给
$$
 E e^{J/5}\le e^{2\Delta/5},\qquad
 E(J_+)^2\le50(e^{2\Delta/5}-1)
$$
因 $E J=D_\beta\ge0$，且 $e^z\ge1+z+(z_+)^2/2$。

把 $U_a$ 放大为 $\sqrt{\beta/a}U_a$，条件均值不变，噪声方差变为 $r=\beta/a\ge1$。将满强度的 $p(v\mid u)$ 作预测，$D_a\le E_r J$。用熵变分式，另在 $r<2$ 时直接积分似然比平方并用 Cauchy，得
$$
 \boxed{D_a\le\min\left\{
 2\Delta+\tfrac{5n}2(r-1-\log r),\quad
 \sqrt{50(e^{2\Delta/5}-1)}\,[1-(r-1)^2]^{-n/4}
 \right\}.}
$$
第二项在 $r\ge2$ 省去。方差比改变的是整条高斯通道，绝未改变裸作用。特别当 $B=O(1)$ 时，任取 $0<c_0<2$，$r-1=\sqrt{c_0\log h/n}$，有 $L(a)=O(h^{-1/2+c_0/4+o(1)})$。若 $\Delta=o(1)$，取 $n(r-1)^2=O(1)$ 也足够。以上是实际有限格不等式，关于加细的推论依赖所列热迹输入。

## NS3 · 只沿真实的单侧观测历史累计空间协方差

直接比较 n 维高斯无法到固定比例 a。改用 [Liu 讲义 Lemma 3.2 和 Remark 3](https://kuikuiliu.github.io/files/au2023/6S891-lec21.pdf#page=8) 的方差保护机制及 [El Alaoui–Montanari](https://arxiv.org/pdf/2109.00709) 的高斯观测。这里自行证明停时版，**不用**所有线性倾斜下统一的最大特征值。

在实际场上取 $O_s=sY+W_s$，W 是独立标准布朗运动，$\mathcal F_s$ 为截至 s 的观测，充分统计量是 $O_s$，对正 s 等价于 $U_s$。置
$$
 C_s=\operatorname{Cov}(Y\mid\mathcal F_s),\quad
 \Pi_x=|\psi_x\rangle\langle\psi_x|,\quad
 \Lambda_s=E[\Pi_x\mid\mathcal F_s],\quad
 b_s=1-\|\Lambda_s\|_{\rm HS}^2.
$$
这是单切口的空间协方差，未条件于 v。实际后验只需乘 $\exp(O_s\cdot Y-s\|Y\|^2/2)$，两端共享同一标架。块行和 $\max_e\sum_f\|(C_s)_{ef}\|_{\rm op}$ 可上界 $\|C_s\|_{\rm op}$。由 NS1 的逆重叠矩和 Jensen，
$$
 E b_\beta\le E\|\Pi_x-|\phi_u\rangle\langle\phi_u|\|_{\rm HS}^2
 =2E(1-c^2)\le2(1-e^{-\Delta}).
$$
按 [RC3](../etd59-wilson-thermal-20270102/RECORD.md) 的似然微分，
$d\Lambda_s=\operatorname{Cov}(\Pi_x,Y\mid\mathcal F_s)\,dM_s$，M 为创新鞅。条件 Cauchy 对每个 Hilbert 坐标再求和给
$$
 \|\operatorname{Cov}(\Pi_x,Y\mid\mathcal F_s)\|_{\rm HS}^2
 \le \|C_s\|_{\rm op}b_s .
$$
因此 $e^{\int_a^s\|C_r\|_{\rm op}dr} b_s$ 是次鞅。可先截有限坐标再按二次均值取极限，因 $\|\Pi_x\|_{\rm HS}=1,\ \|Y\|\le2\sqrt m$。在累计量首次达到 l 时或满强度时停止。令 $q=1-e^{-\Delta}$，得到
$$
 \boxed{E b_a\le d_a:=\min\left\{1,\ e^l\left[2q+
 \Pr\left(\int_a^\beta\|C_s\|_{\rm op}ds\ge l\right)\right]\right\}.}
$$
须付尾概率前的 $e^l$。另一可取上界是 $2q+\int_a^\beta E\|C_s\|_{\rm op}ds$，直接积分漂移即可。两式可取较小者。

## NS4 · 从投影方差严格返回信息

实际的 $v\mid x,y$ 是两条正行的归一化乘积。为避免误当成纯态测量，令 $\Omega$ 为 P 的单位正首态，$P_0=D_0D_0^*$（此段符号不表示记录纯度），$p_0=e^{-\Delta}$。构造辅助概率
$$
 Q(dx\,dy\,dv)=
 \frac{H(x,v)^2}{Z_{h-1}}P_0(x,y)\frac{\Omega(y)}{\Omega(x)}
 \,dx\,dy\,d\gamma(v).
$$
$P_0\Omega=\Omega$ 给归一化，$Q$ 下 $v\mid x,y$ 有密度 $\psi_x^2$。令 $Q'$ 交换 x,y，$\bar Q=(Q+Q')/2$。以共同测度计，实际三元律 p 满足
$$
 p_0 p=\sqrt{QQ'}\le\bar Q.
$$
加入给定 x,y 同样的 $U_a$ 通道仍成立，所以 $\bar Q=p_0 p+qR$。在 $\bar Q$ 下加混合标签，由条件互信息链式法则，
$$
 p_0 D_a\le I_{\bar Q}(x,y;v\mid U_a)+h_2(q)
 \le I_Q(x,y;v\mid U_a)+h_2(q).
$$
$h_2$ 是自然单位二元熵。第二步在 $\bar Q$ 下另揭示方向标签，方向与 $(v,U_a)$ 独立，因 Y 关于 x,y 对称。两个方向的条件互信息相等。

$Q$ 下用实际律的 $\Lambda_a$ 作预测，因 $Q\le2\bar Q$ 且投影与任一密度矩阵的平方距离至多 2，有
$$
 E_Q[1-\lambda_{\max}(E_Q[\Pi_x\mid U_a])]
 \le E_Q\|\Pi_x-\Lambda_a\|_{\rm HS}^2
 \le d:=2p_0d_a+4q.
$$
前一步用最大本征值不小于纯度及条件均值的最优性。无条件平均态为 $H^*H/Z_{h-1}$。非零谱与 $P^{h-1}/Z_{h-1}$ 相同。由 [Shirokov 的连续系综不等式](https://arxiv.org/pdf/1106.3297#page=11) 及 [EH2](../etd58-wilson-information-20270102/ENTROPY.md) 的余谱熵估计，当 $d\le1/2$，
$$
 B'=2F((h-1)/2)-F(h-1),\qquad
 \boxed{L(a)\le 2D_a\le
 2e^\Delta\big[h_2(q)+d(1+B'-2\log d)\big].}
$$
零点按连续性取值。B' 用谱幂，若只取整数迹，可用更早的 $F(h/2-1)$ 作上界。$d>1/2$ 时方括号第二项改用 $B'$，无需任何小方差。

若 $B'=O(1)$，则 $\Delta=O(1/h)$。当 $l=(1-\epsilon)\log h,\ 0<\epsilon<1$ 且尾概率为 $o(e^{-l})$ 时，整个 $[a,\beta]$ 的代价消失。在 $a=o(\beta/\sqrt m),\ \beta=O(\log m)$ 时，RC4 另给低带消失，故两者联用推出 $A(h)=o(1)$。反向地，若 $A(h)$ 有固定正下界且低带消失，则 $d_a$ 必有正下界。若使用停时式，尾概率至少为常数乘 $h^{-1+\epsilon}$。在 [WM](../etd59-wilson-thermal-20270102/WIND.md) 的条件小盒和同轨道 B' 有界时，这正是不能忽略的障碍。上式不排除固定比例 a 以下仍承载全部信息。

[noise.py](noise.py) 用有限正矩阵核对独立性、逆重叠、方向混合、熵与异常质量，并用高斯积分检验换方差。没有实测 Wilson 后验或证明空间协方差尾界。
