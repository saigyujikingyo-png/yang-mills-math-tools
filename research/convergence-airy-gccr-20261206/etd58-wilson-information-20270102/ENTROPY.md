# EH · 两片之间未保留的信息与早时热迹

**PROVED-DRAFT，有限格，物理推论有条件。** 普通四维各向同性 SU(2) Wilson，完整 Gauss 迹，无扭转，保留电通量和重数。偶时间 $j\ge4$、空间 $(2j)^3$。早时热迹也在**相同空间**读。X、Z 是同一周期场的两个对径片，p 为其联合律。两端分别读 U、V。允许随机化，但给定 X、Z 时必须按 $Q(du|X)Q'(dv|Z)$ 独立生成，不能在读数中复用对方的信息。

## EH1 · 随机读数和平方根核

在 X 一侧添 U、Z 一侧添 V。以增广后的两端边缘为底，联合密度比只依赖 X、Z。两端拉回都是等距映射，故增广不改变 [BR1](../etd57-wilson-audit-20270102/BRIDGE.md) 的奇异值和纯度，亦不改变两端互信息。此后 U、V 是确定性投影。设
$$
 \mathcal L=I(X;Z)-I(U;V)
 =I(X;Z|U)+I(U;Z|V)\le I(X;Z|U)+I(Z;X|V).
$$
[LO](LOSS.md) 可直接使用 $\mathcal L$ 和本盒读数纯度。比较外部参考 q 时仍须支付 $D(p_{UV}\Vert q)$。

记 $T$ 为未归一对称正传递，$P=T/\lambda_0$，$F(t)=\log\operatorname{Tr}P^t$，
$$
 B=2F(j/2)-F(j)=\log[Z(j/2)^2/Z(j)].
$$
对径平方根联合核 $A=P^{j/2}e^{-F(j)/2}$，行长 $f(x)=\|A(x,\cdot)\|_2$，单位行 $\psi_x=A(x,\cdot)/f(x)$，故 $p_X=f^2 dx$，$|\psi_x|^2$ 是给定 X 的 Z 密度。全体行的平均纯态为
$$
 \rho=\mathbb E|\psi_X\rangle\langle\psi_X|=P^j e^{-F(j)},\qquad
 \operatorname{Tr}\sqrt\rho=e^{B/2}.
$$

## EH2 · 条件熵上界

给每个 u 指定单位预测向量 $\phi_u$。设
$$
 D_X=1-\mathbb E|\langle\psi_X,\phi_U\rangle|^2,\qquad
 G_B(t)=t(1+B-2\log t),\quad G_B(0)=0.
$$
若 $D_X\le d\le 1/2$，则
$$
 \boxed{I(X;Z|U)\le G_B(d).} \tag{EH}
$$
另一端同理。D 允许平均误差，没有另乘切片键数。证明如下。

给定 U=u，令 $\rho_u=\mathbb E[|\psi_X\rangle\langle\psi_X|\mid u]$。对 Z 的位置测量用 Holevo 不等式，得 $I(X;Z|u)\le S(\rho_u)$。具体可先把 Z 分为有限类，测量算子为各类的乘法投影，对连续纯态系综使用相对熵在量子信道下的单调性。取递增生成分区，用相对熵的分区极限即可。参见 [Shirokov，连续系综](https://arxiv.org/pdf/1106.3297#page=11)。也可对 X 先离散分箱，每箱条件混合态只会减小 Holevo 上界。这里所有端点为标准 Borel 空间。

对 $\rho_u$ 去掉一份最大本征值及对应方向，余算子 $R_u\ge0$，迹 $\delta_u=1-\lambda_{\max}(\rho_u)$。选择可测，例如用最大本征投影在可数正交基上首个非零投影归一，投影可由归一幂的强极限取得。令 $R=\mathbb E R_u$，$\delta=\operatorname{Tr}R\le D_X$。则 $R\le\rho$。按最大本征值与余谱分裂，熵凹性给
$$
 \mathbb E S(\rho_u)
 \le h(\delta)+\delta S(R/\delta),
$$
其中 h 为二元熵，零质量按连续延拓。此处余谱的混合权为 $\delta_u/\delta$。由极小极大原理和标量 Jensen，
$$
 S(R/\delta)\le2\log\operatorname{Tr}\sqrt{R/\delta}
 \le B-\log\delta .
$$
因此即使 Hilbert 空间无穷维，右端也有限。亦可在 R 的本征基中先用对角熵上界再用逐项凹性。用 $h(\delta)\le\delta(1-\log\delta)$ 和 $G_B$ 在 $[0,1/2]$ 单调即得 (EH)。对照 [OpenAI 273 无限维熵截断](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-entropy-photon-number-inequality-September-24-2026/build/sections/01-preliminaries.tex#L23-L79)，这里的尾控制来自 Wilson 半时间迹，无需振子数算子。

## EH3 · 只需要一只较早物理盒的有界性

若某个整数 $r\le j/2$ 的同作用四维立方差 $C_r=16\log Z(r^4)-\log Z((2r)^4)$ 有上界，则 [LS2](../etd57-wilson-audit-20270102/LIMITS.md) 的 $K_r=r^4[\pi(r^4)-\pi_\infty]\le C_r$ 及压力单调给
$$
 B\le 2F(j/2)\le j (2j)^3 C_r/r^4=8(j/r)^4 C_r .
$$
这里只要求固定物理比例下的有界性，未要求 $C_r$ 小或先有正质量。其他裸参数、时间单位或几何上的界不能直接代入。B 也可直接由 $j/2,j$ 两个普通周期盒测。
