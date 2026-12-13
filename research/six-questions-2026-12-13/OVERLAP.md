# 只用真实相对两片，何时能按共同标签分组

下文是对 [CLUSTER](CLUSTER.md) 的加强。它区分两件事。第一件是能否由一张有限标签同时解释两个端点，使同组内接近独立。第二件是这些组的质量能否接近相等。即使有效秩发散，第一件有一个不含秩的判据。第二件可再接谱条件。全部交换均在**对径片**上，不能换成相邻片或历史中第一次选出的两片。

## 1　真实边与条件亲和度

令 $p(dx,dy)=\pi(dx)P_x(dy)$ 为任一对称联合概率，以下取标准 Borel 空间，联合律有相对于同一两因子乘积的密度。也可直接要求 $P_x$ 有共同可分的平方根空间。写
$$
 K(x,y)=\operatorname{Aff}(P_x,P_y),\qquad
 d(x,y)=\sqrt{1-K(x,y)},\qquad
 \chi=\iint d(x,y)^2\,p(dx,dy).
 \tag{F3}
$$
这是 Hellinger 距离的平方，约定最大值 1。外层按完整真实成对律 $p$，而 [GATE (2)](GATE.md) 的 $d_i$ 是两份独立起点。混用两者会改变结论。

允许任意有限或可数个两两不交的可测集 $S_i$，以及支撑于相应集合的概率 $\rho_i$ 和权重 $w_i$。定义
$$
 D_*=\inf_Q [1-\operatorname{Aff}(p,Q)^2],\qquad
 Q=\sum_i w_i \rho_i\otimes\rho_i .
$$
只取有限项定义相同的下确界。则
$$
                \boxed{\qquad \chi/5\le D_*\le226\chi.\qquad}       \tag{F4}
$$
上端构造可取 $w_i=\pi(S_i),\rho_i=\pi(\cdot|S_i)$，容许可数项。有限表时上端直接成立。常数只求显式。此处未假设逐元开根所得算子正定，也无最小组权下端。

**下端。** 若 $x\in S_i$，令 $r_x=\rho_i$，其它点任取同一概率。设 $D=1-\operatorname{Aff}(p,Q)^2$。先按第一片条件化，再对第一片用 Cauchy，得
$\int [1-\operatorname{Aff}(P_x,r_x)^2]\,d\pi\le D$。由于 $Q$ 仅支持同组，另有 $p(\bigcup_i S_i^2)\ge1-D$。在同组内用 $r_x=r_y$ 和平方三角不等式，代入两边相同的边缘，给 $\chi\le D+4D$。

**上端的分组。** 写 $a(x)=\int d(x,z)^2 P_x(dz)$，取 $a(x)<9/343$ 的为好点，其余为一组，质量至多 $343\chi/9$。两点的 Hellinger 三角不等式按 $\sqrt{dP_x\,dP_y}$ 积分，再用两次 Cauchy，给
$$
       d(x,y)[1-d(x,y)^2]\le \sqrt{a(x)}+\sqrt{a(y)}.              \tag{F5}
$$
当 $1/\sqrt7\le d\le2/\sqrt7$ 时，左边至少 $6/(7\sqrt7)$，两端取同值。故这样的两个好点不存在。好点间 $d<1/\sqrt7$ 构成等价关系，跨类 $d>2/\sqrt7$。在可分空间中只有可数个分开的类，各类由开球截出。忽略零权组。

**组内成本。** 同一好组有
$d^2\le(49/18)[a(x)+a(y)]$。记 $\bar P_i=\int P_x\,d\rho_i(x)$。由平方 Hellinger 对分布的凸性，
$$
 \sum_{i\ {\rm 好}}w_i\int d_{\rm H}^2(P_x,\bar P_i)\,d\rho_i(x)
                 \le (49/9)\chi.
$$
对称性给 $\bar P_i(dy)=P_y(S_i)\pi(dy)/w_i$。其与 $\rho_i$ 的总变差
$\sup_A|\bar P_i(A)-\rho_i(A)|$ 恰为 $\bar P_i(S_i^c)$。因此从 $\bar P_i$ 再换到 $\rho_i$ 的好组平均平方 Hellinger 至多是好点出组概率。到另一好组的概率至多 $7\chi/4$，到坏组的至多 $343\chi/9$。在好组上取二范数三角不等式，坏组另付自身质量，给
$$
 1-\operatorname{Aff}(p,Q)
       \le [343/9+(7/3+\sqrt{7/4+343/9})^2]\chi \le113\chi
$$
（$\chi=0$ 时为零）。这就给出 (F4)。任意可数组可先截去总重 $\theta$ 的尾部并将其余归一，平方亲和损失至多另付 $\theta$ 再按根距离合并，亦可直接把尾合成一组，按尾重付费。这里保证存在，未指定有效求各组的方法。

## 2　任意增长秩的等权版本

沿用 [GATE](GATE.md) 的谱量 $u,\mathcal E$。记 $D_{\rm eq}$ 为上式只取有限等权组的下确界。则
$$
 \boxed{\quad\chi/5\le D_{\rm eq}\le
       \left(2\sqrt{226\chi}+\sqrt{32\mathcal E/9}\right)^2.\quad}   \tag{F6}
$$
因而在三圆差 $J=\log(1+\mathcal E)\to0$ 的序列上，以同一有限等权标签解释两片、容许标签数增长、误差趋零，恰等价于 $\chi\to0$。这是存在性命题，允许词库随问题变化。

证明用逐元正根 $C=\sqrt p$ 与 $A=\sqrt Q$。上一节给 $\|C-A\|_{\rm HS}^2\le226\chi$。$A$ 的奇异值为 $\sqrt{w_i}$，按下降排好。其与 $C$ 的奇异值的平方差之和至多 $\|C-A\|_{\rm HS}^2$，由奇异值迹不等式及单位范数即得。由 [SIGNED (13)](SIGNED.md)，对某个 $k$，$C$ 的奇异值列至首 $k$ 个 $1/\sqrt k$ 的平坦列的平方距离至多 $32\mathcal E/9$。若 $Q$ 的组数小于 $k$，将后一个比较中与 $\sqrt{w_i}$ 配对的平坦列缩短为实际组数，只会增大内积。故可把 $A$ 取头部并改为等权，再由三角不等式得到 (F6)。平方亲和损失至多为根之间的 Hilbert–Schmidt 距离平方。

若 $C$ 还半正定，按 [CLUSTER (8)](CLUSTER.md) 以 $\pi$ 为底记 $A_0$ 为热核，$A_0^2$ 的核即 $K$。则
$$
 \left|\sqrt\chi-\sqrt{\iint K^2(1-K)\, d\pi d\pi/u}\right|
      \le\|A_0-A_0^2/\sqrt u\|_{\rm HS}\le\sqrt{\mathcal E}.
$$
末式对每个本征值用 $(1-\sqrt y)^2\le(1-y)^2$。于是
$\chi\le(\sqrt{\mathcal E}+\sqrt{\lambda_1/u-1})^2$
且 $\chi\le(\sqrt{\mathcal E}+(\mathcal E/u)^{1/4})^2$。这给出一个充分的纯谱条件。[边关联反例](REDTEAM.md)使 $\mathcal E/u\to36$ 且 $\mathcal E\to0$，仍然 $\chi\to1/2$。因此单用 $\mathcal E\to0$ 不能去掉增长秩时的额外条件。

## 3　如何用到原场

普通偶热圆，记转移半步弧 $L=T^{n/2}$。真实条件律为
$P_x(dz)=L(x,z)^2\,dz/T^n(x,x)$，从而
$$
              K(x,y)=\frac{T^n(x,y)}
                {\sqrt{T^n(x,x)T^n(y,y)}} .
$$
给定一张**真实短圆**的对径端点 $x,y$，再按 $P_x,P_y$ 条件独立各抽一份，比较原配对与交换两份终点的密度，亲和度是 $K(x,y)^2$。两种条件归一积相同。在保留两套内部路径的等先验实验中，任意保持此条件平衡的变号率下端 $a$（按正标签真根出发并对 $x,y$ 平均）给
$$
    a\le E_p K^2,\qquad \chi\le1-E_p K^2\le2\chi,\qquad
                                \chi\le1-a.                       \tag{F7}
$$
条件真根须额外提供。不能用同一张片的自配、有限扫后臆定平衡或条件密度缺失的两份独立场来代替。粗测量增大亲和，可给 $\chi$ 的下端，足以筛掉某些分组方案。上端必须付真实未读余项。

若 $\chi$ 小，可优先寻找共同标签并检 [GATE (2)](GATE.md) 的三阶费用。若 $\chi$ 有正下端，等权共同标签即使增长也会有不可消去的拟合误差，应转去带符号方法。它自身不判定质量，短圆的一次可分组也不控制任意晚时。这个区分在 [REDTEAM](REDTEAM.md) 的两个相反方向上都能复核。
