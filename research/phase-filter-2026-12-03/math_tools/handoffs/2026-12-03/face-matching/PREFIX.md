# 末端预算与同组真实前缀

普通 Wilson，单片树可按[上轮逐弦证明](../cycle-entropy/TAIL.md)独立固定，其余每片 $2N^3+1$ 弦。细分 $\mathcal C$ 用直积箱，叶可以依前缀自适应。先给出两种不同的前缀。原式 (7) 在同组两 x 给定后，沿远片 y 揭示。以下为估计细组内的总漏量，改在同一 m 圆给定远片 y 后，揭示**近片精值 x**。两者均须让剩余场按各自的完整条件律积分。

## 转向只须一次后验和一次先验

给定标签 c，设 $p_c=\mathcal L(X\mid c)$，$v_c=\mathcal L(Y\mid c)$，$p_{cy}=\mathcal L(X\mid c,Y=y)$。以 $\mathcal A$ 记 Hellinger 亲和度。由贝叶斯公式，
$$
 \mathbb E[f_X(y)\mid c]
    =\sqrt{v_c(y)}\,\mathcal A(p_{cy},p_c),\qquad
 \boxed{\eta_{\mathcal C}=\mathbb E_{c,y}
              [1-\mathcal A(p_{cy},p_c)^2].}                          \tag{4}
$$
外层按 m 圆的真实 $(c,Y)$。对不细的原分组此式也精确。Jensen 还给 $\eta_\alpha\le1-\exp[-I(X;Y\mid\alpha)]$，因为 $\mathcal A^2\ge e^{-{\rm KL}}$。用任意组内参照 $\tilde v_a$，$\mathbb E_X {\rm KL}(\mathcal L(Y\mid X)\Vert\tilde v_{\alpha(X)})$ 比条件互信息多各组真实远片律到参照的平均 KL，故提供充分上端。

## 同一叶上的 Wilson 真作用

两律只在 y 的条件不同。树外弦 e 给定前缀精值，其箱弦长直径 $h_e$。若条件于 y 的积分与未条件于 y 的积分各取一份完成值，比较 e 的两个取值，则两律各两张时间面，每张至多改变 $\beta h_e$。同一空间面另三边的完成值落在相同的箱中，固定树边及已揭示边没有差。钉差至多为未揭示三边的直径和，也至多为 2。对两个积分作交叉乘积后合并，得到条件 log 比振幅
$$
 r_e\le\beta h_e\left(4+\sum_{p\ni e,\;p\text{ 空间面}}
       \min(2,\sum_{b\in p\setminus e,\;b\text{ 未读}}h_b)\right).
$$
这是上界的记号，以下用右端作为 $r_e$。没有冻结时间键。每个周期至少 4，除非另证短周期的重复计数。仅要求真实一对相对片和相同近片叶。若另加的标签在叶内进一步筛选并破坏直积结构，该推导未必适用。

由对数矩母函数的二阶导数至多 $r_e^2/4$，单弦条件亲和度至少 $\exp(-r_e^2/32)$。倒序积分，$\Gamma=\sup_c\sum_e r_e^2$ 给 $\mathcal A(p_{cy},p_c)^2\ge e^{-\Gamma/16}$。式 (4) 与[短圆夹逼](SHORT.md)立即给
$$
 1-\eta_{\mathcal C}\ge e^{-\Gamma/16},\qquad
 \sqrt{u_m}B_{\mathcal C}\ge e^{-\Gamma/16}.
$$
若粗标签的边界依赖多个弦，可先保留直积细箱不与粗标签相交。此时 $B_\alpha$ 与 $B_{\mathcal C}$ 仍可分别用来做 (2)，上端取与 1 的较小值，下端取与 0 的较大值。只有宣称有序的增益和按父格分裂时才需要嵌套。

## 恢复精确的组内余量

若只要判指数，[短圆式 (2)](SHORT.md)已足够。需要近门槛的精值时，还可用细分表的非对角数据。以下要求 $\mathcal C$ 细化 $\alpha$。令
$$
 C_{cd}=\sqrt{J_{2m}(c,d)},\quad b_c=C_{cc},\quad B=\sum_c b_c,\quad
 j(c)=\alpha(c),\quad D_a=\sum_{j(c)=a}b_c,\quad \lambda=e^{-\Gamma/16}.
$$
删去空格。构造不含未知边缘的数
$$
 V=\frac1B\sum_a
 \frac{\sum_{j(c)=j(d)=a}\sqrt{b_c b_d}\ C_{cd}}{D_a}.
$$
则
$$
 \boxed{\lambda^2 V-\sqrt{2(1-\lambda)}
             \le 1-\eta_\alpha\le V/\lambda^2.}                       \tag{5}
$$

证明如下。记 $s_c=\sqrt{u_m} b_c/\pi_c\in[\lambda,1]$，其下端用 (4) 逐叶得到。对独立的 $X\mid c,X'\mid d$，记 $M_{cd}=(\mathbb E A^2)^{1/2}$。以粗组内两次独立抽样为外权，将 A 替换为 $M_{cd}$ 得总均值 U。在每个粗组内，
$$
 U=\sum_a\frac{\sum_{c,d\subset a}\sqrt{\pi_c\pi_d}\sqrt{u_m}\,C_{cd}}{\pi_a}.
$$
这里左侧定义为所有组的加权和。代入 $\pi_c=\sqrt{u_m}b_c/s_c$，且 $\lambda\le\sqrt{u_m}B\le1$，得 $\lambda^2 V\le U\le V/\lambda^2$。均方根减均值非负且至多标准差。独立对下
$\mathrm{Var}(A)\le\mathbb E\|f_X-\mathbb E_c f\|^2+
\mathbb E\|f_{X'}-\mathbb E_d f\|^2\le2(1-\lambda)$，
由先条件于一份再对条件均值取方差即得。平均后给 (5)。可将 (5) 与 (2) 的区间相交。所有这些误差界不乘粗组数。

统一直径 h 时，$\Gamma\le (2N^3+1)\beta^2h^2\min(12,4+12h)^2$。先固定物理 P 再细化，$\beta N^{3/2}h\to0$ 即足够。若 m 随格变而 $am\to0$，需核对目标的实际余量，不得将无速率的 $o(1)$ 自动当作 $o(am)$。
