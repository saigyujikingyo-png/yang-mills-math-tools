# SE · 原始换片会损失多少，先积一层能取回多少

**有限格 PROVED-DRAFT。** 结论在目标裸参数 $\beta=2.299188$ 直接成立。无需 A0、质量隙、真空近似或强耦合收缩。以下只谈普通各向同性四维周期 SU(2) Wilson 圆，作用指数 $\beta\sum_p\mathrm{Re\,Tr}\,U_p/2$，各周期至少 4。这里的“裸换”只交换两份场在某个时刻 $V$ 的全部空间键。其余键连同两侧时间键均不变。

## SE1 · 结论与几何

两份独立真场的联合律为 $P$，裸换推前为 $Q$。也允许先固定两份相同的坐标记录 $B$ 再条件独立抽样，要求所用 $V$ 和下述邻层键都未冻结，B 只取其余固定格坐标。下述估计逐 B 成立。记亲和 $\mathcal A=\int\sqrt{dP\,dQ}$，裸换平均 Metropolis 接受率 $W=\int\min(dP,dQ)\le\mathcal A$。

取 $V$ 上任一组互不共空间面的键 $S$。在 $V-1,V+1$ 两层都取与 $S$ 同空间位置、同方向的平行键。两份场合计 $4|S|$ 条，记作 $J$。这些邻键两两不共面。**只积掉 J，完整保留 V**，得边缘亲和 $\mathcal A_{-J}$。令

$$
 D_\beta=(5+6\beta)(4+6\beta)/2+11\beta^2/18,\qquad
 c_\beta=\frac{\beta^2}{2D_\beta}.
$$

则
$$
 \boxed{
 W\le\mathcal A\le e^{-c_\beta |S|}\,\mathcal A_{-J}
 \le e^{-c_\beta |S|}.}
 \tag{SE}
$$

若三个空间周期均偶，设空间格点数 $V_s$。选沿 x 的键在 $y,z$ 均偶处、沿 y 的键在 $x$ 偶 $z$ 奇处、沿 z 的键在 $x,y$ 均奇处。按剩下坐标奇偶检查每个 xy、xz、yz 面恰好一条。由每键属于四个空间面，$|S|=3V_s/4$，达到计数上限。$3c_\beta/4$ 随 $\beta>0$ 递增，在 $2.299188$ 严格大于 $0.011629$，且 $\beta\to\infty$ 时趋于 $27/1340$。因此在该参数及以上

$$
 W\le\mathcal A < e^{-0.011629 V_s}\mathcal A_{-J}.
$$

在 AX 的 $V_s=(Tn)(8n)(32n)$ 上，裸换的单位物理长负对数至少 $2.977024 n^3$。只看一次邻层积分，**已能严格去掉至少同样大的亲和负对数项**。这笔代价甚至在目标时间片原封不动时也可以消除，不宜解释为远程信号。这里给的是亲和比的下界和原始接受率的上界，没有给边缘化后的接受率正下界。只在一侧作这次消元时，指数取一半。

## SE2 · 单键逆协方差

给 $S^3$ 上概率 Haar 施加 $e^{h\cdot y}$ 权重，记 $k=|h|$、轴坐标 $s$、均值函数的导数矩阵 $\Sigma_h=\operatorname{Cov}(y)$。记径向本征值 $R=\operatorname{Var}s$，切向本征值 $T=\mathbb E(1-s^2)/3$。有

$$
 T\ge\frac1{4+k},\qquad
 \mathbb E(u\cdot y)^4\le3 T^2\quad(u\perp h,\ |u|=1),\qquad
 \Sigma_h^{-1}\preceq(5+k)I+\frac{22}9hh^* .
 \tag{SE2}
$$

证明。归一函数写成 $F(k)=G(k^2)$，其中 $G(z)=\sum_{j\ge0}(z/4)^j/[j!(j+1)!]$。按第 j 项除以总和取权，则
$T=2G'/G=\mathbb E[1/(4+2j)]$，$\mathbb E j=k\,\mathbb E s/2\le k/2$。Jensen 给下界。系数比 $1/(4+2j)$ 递减，故 $G'/G$ 递减。沿垂向加场作四阶展开，得 $\mathbb E(u\cdot y)^4=12G''/G\le3T^2$。

轴密度正比于 $(1-s^2)^{1/2}e^{ks}$。对 $(s-\mathbb E s)(1-s^2)^{3/2}e^{ks}$ 分部积分，得
$3R=3T-k\operatorname{Cov}(s,s^2)\ge3T-2kR$，末步由独立复制及 $s^2$ 的 Lipschitz 常数 2。故
$1/R\le(1+2k/3)(4+k)\le 5+k+22k^2/9$，差额为 $(1-4k/3)^2$。$k=0$ 由连续性。无需引用外部 Bessel 比值精度。

## SE3 · 不会被外场抵消的一个方向

将 P、Q 的对数权按 $1-t,t$ 插值，$0\le t\le1$。固定一条 $J$ 中的邻键 $y$，条件于其余全部键。两端条件场为 $a,b$，插值场 $h_t=(1-t)a+tb$。在固定其余键时

$$
 \phi_y=\tfrac12(\log F(|a|)+\log F(|b|))-\log F(|h_{1/2}|)
 =\tfrac12\int_0^1 \min(t,1-t)\,\beta^2\delta^*\Sigma_{h_t}\delta\,dt,
 \qquad \beta\delta=b-a .
$$

假设 $\beta>0$。每条键有六个面，$\|h_t\|\le6\beta$。平行的 $V$ 层空间键 $x$ 在所选相邻时间面中只出现一次，另一份对应键为 $x'$。因群乘和取逆在四元数上正交，$a/\beta$ 与 $b/\beta$ 的这一个贡献分别为 $Ox,Ox'$，$O$ 只由该面时间键确定。其余五项不变。选 $x_0=x'$ 若 $t\le1/2$，否则取 $x$。于是

$$
 \delta=d\pm O x_0,\qquad h_t=c+r\delta,\qquad |r|\le\beta/2,
$$

其中 $c,d,O$ 不读 $x_0$。注意 $t$ 仅用于计算曲率。以下取期望的律永远是**全场**中点律 $P_*=\sqrt{PQ}/\mathcal A$。

在 $P_*$ 下再条件于除 $x_0$ 之外的全部变量，**包括 $y$**。$x_0$ 的条件密度仍为球面指数族，场为 $g$，$|g|\le6\beta$。这是因为两端各为原始作用或其置换，每条键仍恰出现六次。选二维子空间 $E\perp c,Og$，四维中总有解，可按标准基逐个投影选取。令 $Z=\|\Pi_E\delta\|^2$，对非零投影取 $u=\Pi_E\delta/\sqrt Z$。于是 $u\cdot h_t=r\sqrt Z$。套 SE2 和正矩阵 Cauchy（投影为零时用平凡界），有

$$
 \delta^*\Sigma_{h_t}\delta
 \ge\frac{Z}{5+6\beta+(22/9)r^2Z}.
$$

记 $a_0=\|\Pi_E d\|^2$，$T_g$ 为 $x_0$ 在 g 垂向的方差。平面 E 固定后，$\Pi_E O x_0$ 旋转对称，奇矩为零。两坐标四阶混合矩等于单坐标四阶矩的三分之一（沿和方向展开），故至多 $T_g^2$。于是

$$
 \mathbb E Z=2T_g+a_0,\qquad
 \mathbb E Z^2\le8T_g^2+8a_0T_g+a_0^2\le 2(\mathbb E Z)^2.
$$

在这个条件律中，用 $\mathbb E[Z/L]\ge(\mathbb E Z)^2/\mathbb E[ZL]$，$T_g\ge1/(4+6\beta)$，得到

$$
 \mathbb E_*\!\left[\delta^*\Sigma_{h_t}\delta\mid\text{除 }x_0\text{ 外的键}\right]
 \ge\frac1{(5+6\beta)(4+6\beta)/2+(44/9)r^2}.
$$

取 $r^2=\beta^2\min(t,1-t)^2$。在概率权 $4\min(t,1-t)\,dt$ 下均值为 $\beta^2/8$。对倒数用 Jensen，即得 SE1 分母。

这一步允许方向随 y 和其余环境变动。没有在给定 y 后重新断言 y 仍服从其原条件律。条件化的对象是已经写成其余坐标函数的协方差矩阵。积分即得 $\mathbb E_*\phi_y\ge\beta^2/(8D_\beta)$。

## SE4 · 精确取回的价格

记其余场为 $Z$。条件 $J|Z$ 在 P、Q 下都按边独立，因 $J$ 在每份场都不共面且裸换不动 J。故条件亲和为 $\exp(-\sum_{y\in J}\phi_y)$。中点律的 Z 边缘正比于两个 Z 边缘的几何平均再乘这个条件亲和。消去它得到

$$
 \frac{\mathcal A_{-J}}{\mathcal A}
 =\mathbb E_{P_*}\exp\Big(\sum_{y\in J}\phi_y\Big)
 \ge\exp\Big(\sum_{y\in J}\mathbb E_*\phi_y\Big).
$$

J 的 $4|S|$ 项给 SE。**两侧的损失可以相加**，即使两侧的 $\delta$ 用的是相同的 x。需要的独立性只在给定 Z 后用于消去 J。SE3 的逐项均值计算并未声称 x 被独立复制。若 $\beta=0$，两个原律相同，直接取等。

## SE5 · 对应的实算和禁用范围

1. 对已有的完整两副本，从裸交换对数比 $\Delta=\log(Q/P)$ 中逐个减去 $(b-a)\cdot y$，加上 $\log F(|b|)-\log F(|a|)$，即得积掉 J 后的精确边缘对数比。对其取 $\min(1,e^{\Delta_{\rm marg}})$ 为边缘接受率读数。用 $\mathrm{sech}(\Delta_{\rm marg}/2)$ 则期望为边缘亲和，因为交换为对合。两者在原直接样本上均可计算，不必先模拟 $P_*$。程序 [seam.py](seam.py) 直接输入两份全场，给出积分前后的方向区间。
2. 对任意继续丢弃且与交换相容的坐标，亲和及重叠都不减。对亲和 $A$、重叠 $W$ 有 $A^2/2\le1-\sqrt{1-A^2}\le W\le A$，由平方根和差的 Cauchy 可证。不能把亲和比的改善量照搬给 $W$。若后续被消的边共面，不能继续乘独立的 F 因子。
3. 若 B 为空，最终只留时间对径整片 $U,V$，亲和等于 $Z_8/Z_4^2\le1/K_T$，见 [ETD45 R1](../etd45-six-bridges-20270101/WALL.md)。中间任一层对径兼容的边缘亲和下界可给 $K_T$ 上界。反之，裸交换很小不能给 $K_T$ 下界。在 [QA3](POSTERIOR.md) 的内层裸换例子，$s$ 的质量至多 $e^{-c_\beta|S|}$，外层重叠再受其平方控制。应改用先积分的内层核。
4. SE 只约束指定原坐标置换。经过规范对齐、同时动时间键、缓冲带运输、有效核交换或不同边界时，要逐项重推。此处没有证明积分后的长程接受率充分大，没有推出质量隙。

**方法。** 以 [Nielsen 的指数族 Jensen 公式](https://arxiv.org/pdf/1102.2684#page=3) 分离积分前后亲和，参考 [Segura 的比值界思路](https://doi.org/10.1016/j.jmaa.2023.127211) 后改用球面分部积分和横向四阶矩。边缘化方向对照 [van Erven–Harremoës 定理 9](https://arxiv.org/pdf/1206.2459#page=8)。常数、联动条件、两侧同时消元和选键均在本文推导。

**数值输入。** `seam.pair` 要求精确单位四元数。`seam.from_numeric` 按转换到 binary64 后四元数的方向取值，用有理球极投影近似。每键的弦距误差由 $\|q-a\|_1+|1-\|a\|^2|$ 上界。每键在 P 和 Q 各至多六个面，每个面的半实迹对单键是 1-Lipschitz，逐点对数权误差在积分后仍成立，故对数比误差按 $12\beta$ 乘总误差向外加。只需包括实际进入比值或被积键局部场的坐标，公共常量已约去。回调必须对同一坐标给相同值。不涵盖采样误差与储存前的舍入。区间使用默认 Python Decimal 指数范围，要求输入尺度在此范围内。
