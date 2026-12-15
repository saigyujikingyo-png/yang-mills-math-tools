# 单侧条件重叠怎样给出双端公共标签

本节只用有限联合概率表，允许有零项和不同大小的两个字母表。在一张表上做推论时不引入转移时间。一般层上真实短步的作用见 [R14–R18](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d98d479024f01526620c214d85176e55e8c10f7d/research/physical-label118-2026-12-15/math_tools/handoffs/2026-12-15/physical-rate118/README.md)。这里研究另一种情形，即最大平方奇异值接近纯度。

## 1　矩形表的重叠与精确余项

设 $P(x,y)$ 是联合律，$B_{xy}=\sqrt{P(x,y)}$。算子积用 $BB^*$，逐元平方写成 $B^{\circ 2}$。记

$$
p_i=s_i(B)^2,\quad X=(\sum p_i^2)^{-1},\quad u_i=Xp_i,\quad
\kappa=\max_i u_i=e^c,\quad V=\sum_i u_i(u_i-1)^2 .
$$

有 $\sum u_i=\sum u_i^2=X$，故 $\kappa\ge1$。去掉零边缘，取左边缘 $\mu_x$ 和条件平方根行 $\xi_x(y)=\sqrt{P(y\mid x)}$。令 $x,x'$ 按 $\mu$ 独立取样，

$$
L_{xx'}=\langle\xi_x,\xi_{x'}\rangle,\qquad
r_x=X\mathbb E_{x'}L_{xx'}^2,\qquad
g_x=X\mathbb E_{x'}L_{xx'}(1-L_{xx'}).
$$

于是 $0\le L\le1$，$X\mathbb E L^2=1$。由 $X\sum_x\mu_x\xi_x\xi_x^*=XB^*B\preceq\kappa I$ 得 $r_x\le\kappa$。又 $X\mathbb E L=X\|B^*\sqrt\mu\|^2\le\kappa$。记

$$
e_*=X\mathbb E L^2(1-L),\quad
\tau=\mathbb E g=X\mathbb E L-1,\quad
\eta=\mathbb E(1-r)_+,\quad \Delta=\max(\tau,\eta).
$$

这里 $\mathbb E r=1$，故 $\eta=\mathbb E(r-1)_+\le\kappa-1$，$\Delta\le\kappa-1$。下面一道 Cauchy–Schwarz 用的是非负的 $L$，

$$
(\mathbb E L^2)^2\le\mathbb E L\,\mathbb E L^3
\quad\Longrightarrow\quad
\boxed{0\le e_*\le\frac{\tau}{1+\tau}\le1-e^{-c}\le c.}\tag{A1}
$$

更精确地，

$$
\kappa^2(1-1/\kappa-e_*)=
\kappa-X\mathbb E L+
X\mathbb E\big[L(\kappa L-1)^2\big].\tag{A2}
$$

右侧两项各自非负。[Collapse.lean](Collapse.lean) 的 Table 命名空间 在实数、任意有限行列上验证了 A2 和 A1 中的 $1-1/\kappa$ 界，算子范数输入写成了对所有向量的二次型不等式。

**与单步推导的关系。** 在对称正核上取 $\sigma=1$ 确实可以直接用 $F(2)=X$。在矩形表上应使用条件行 Gram 核，不能写未定义的 $B^2$。原三段和中 $\sqrt{2V/X}$ 一般只能记为 $O(\sqrt V/\sqrt X)$，当 $V\to0$ 时不可统一写成 $O(V/\sqrt X)$。A1 消除了这一处余项，也不要求 $V$ 有界。

## 2　只从左端分组，在右端确定解码

**定理。** 若 $\Delta\le1/1024$，存在确定性函数 $a(x),b(y)$，共用 $m\ge1$ 个标签，满足

$$
\begin{aligned}
|m/X-1|&\le528\Delta,\\
\Pr_P(a\ne b)&\le319\Delta,\\
d_{\rm TV}(a,U_m)&\le528\Delta,\qquad d_{\rm TV}(b,U_m)\le847\Delta .
\end{aligned}\tag{A3}
$$

常数用于逐步核验。定理允许 $V$ 随表增长。尤其在 $c\to0$ 时所有误差均为 $O(c)$。仅给 $e_*$ 小不足以支持下述解码，证明还要控制 $L$ 很小的大量行对。

### 2.1　好行

保留 $r_x\ge3/4,\ g_x\le1/96$ 的行，坏行质量 $\beta_0\le4\eta+96\tau\le100\Delta$。对好行置 $N_x=\{z:L_{xz}\ge31/32\}$，则

$$
X\mu N_x\ge r_x-31 g_x>3/8 .
$$

若两好行 $L_{xy}\ge1/2$，对 $z\in N_x$ 有 $L_{yz}\ge1/4$，因为 $\|\xi_x-\xi_z\|\le1/4$。若 $N_x,N_y$ 不交，则 $g_y\ge(3/8)(31/1024)>1/96$，矛盾。相交又给 $\|\xi_x-\xi_y\|\le1/2$，故 $L_{xy}\ge7/8$。两步这样的近邻距离至多一，对应内积至少 $1/2$。故好行上 $L_{xy}\ge1/2$ 确是等价关系。此段的 $y,z$ 也表示左字母表中的行。

### 2.2　组质量

记等价类为 $C$，$q_C=X\mu(C)$。将 $q_C-1$ 拆成 $q_C-r_x$ 与 $r_x-1$。同组用 $1-L^2\le (16/7)L(1-L)$，异组用 $L^2\le L(1-L)$，涉及坏行的一端由 $\int_{\rm bad}r\,d\mu\le\beta_0+\eta$ 结算。于是

$$
\sum_C \mu(C)|q_C-1|
\le2\eta+(16/7)\tau+\tau+\beta_0+\eta
\le107\Delta .
$$

删去 $q_C<1/2$ 的组，加上原有坏行总共至多丢 $314\Delta$。对留下的 $m$ 组，

$$
\sum_{\rm 留}|\mu(C)-1/X|\le214\Delta,\qquad
|m/X-1|\le528\Delta .
$$

故至少有一组。把删去的行任意分给保留组，左端至均匀律的总变差至多 $(214+314+528)\Delta/2$。后面的解码器仅由重新分配之前的保留组构造。

### 2.3　右端

令 $\bar\xi_C=\mathbb E[\xi_x\mid x\in C]$，$s_C(y)=\sqrt{\mu(C)}\,\bar\xi_C(y)\ge0$。右端输出使 $s_C(y)$ 最大的标签，平票按固定顺序。每组实际质量密度 $h_C(y)=\sum_{x\in C}P(x,y)$ 满足 $h_C(y)\ge s_C(y)^2$。在每一列，若 $b$ 为胜者，

$$
\sum_C h_C-h_b\le
\sum_C(h_C-s_C^2)+\sum_{C<D}s_Cs_D .
$$

这是因为每个落选项有 $s_C^2\le s_Cs_b$。第一项对列求和后为

$$
\sum_C\frac1{\mu(C)}\int_{C\times C}(1-L)\,d\mu^2
\le (16/7)\tau .
$$

第二项求和后为

$$
\sum_{C<D}\frac{\int_{C\times D}L\,d\mu^2}{\sqrt{\mu(C)\mu(D)}}
\le X\int_{\rm 有序异组} L\,d\mu^2\le2\tau .
$$

用到了组质量至少 $1/(2X)$ 和不同好组之间 $L<1/2$。总错配至多 $(314+16/7+2)\Delta\le319\Delta$，再用耦合界得右端总变差。证毕。

若两端字母相同且 $B$ 对称正半定，$P=B^{\circ2}$ 也正半定。用每个标签的两个指示向量代入二次型，同一规则在两端的两种成功率之和至少为交叉成功率的两倍。因而可择优在两端使用同一个规则。普通矩形表只主张双端解码。额外空间群的不变性需另行验证。

## 3　首项、阶数与适用边界

**A1 的首项不可降低。** 取 $m$ 个互斥组，每组两行等概率，每行把 $1-\epsilon$ 送给本组公共列，$\epsilon$ 送给本行私有列。记 $h=1-\epsilon$，则

$$
X=2m/(1+h^2),\qquad \kappa=(1+h)/(1+h^2),\qquad
e_*=\epsilon h^2/(1+h^2),\qquad
\frac{e_*}{1-1/\kappa}=h\kappa\to1 .
$$

取 $\epsilon=1/m$ 时 $V=O(1)$。本例组标签本身可精确匹配，故它只证明重叠界的首项。

**线性错配也确有必要。** 左端为 $m$ 个等概率顶点，右端以概率 $1-\epsilon$ 报顶点，以概率 $\epsilon$ 报一条均匀随机关联边。此时

$$
X=\frac m{1+\epsilon^2/(m-1)},\qquad
\kappa=\frac{1+\epsilon}{1+\epsilon^2/(m-1)},\qquad
e_*=\frac{\epsilon^2(1-\epsilon/(m-1))}{m-1+\epsilon^2}.
$$

在边报告上只能猜等概率两端之一。若左标签最大质量趋零，则一条均匀边同标签的两端比例趋零，故任何解码的错配率至少 $(1-o(1))\epsilon/2$。送 $\epsilon\downarrow0$ 给出 $c\sim\epsilon$ 和错配的线性下端。取 $\epsilon=1$ 则 $e_*\to0$ 但错配至少 $1/2-o(1)$。后者说明为什么 A3 使用 $\tau$，也与第 118 轮仅单端具有正实幂的障碍相容。

**非必要性。** 把一个均匀标签多次复制成不同可观测的细字母，不妨碍恢复。反之，有少数大根也可高概率匹配，见 [窗口反例](WINDOWS.md)。A3 是构造性充分条件，不能据此倒推出 $c\to0$。
