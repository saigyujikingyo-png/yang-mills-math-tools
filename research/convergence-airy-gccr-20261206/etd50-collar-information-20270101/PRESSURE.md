# A · 用普通 Wilson 压力控制原作用角区的真实质量

**PROVED-DRAFT。** 这部分估计响应本身，区别于 [WP](PROJECTED.md) 的替换误差。固定空间耦合 $\beta$，时间耦合 $u\beta$，$u\in[1/2,3/2]$，两缝也使用时间耦合。目标在 $u=1$。记时间周期 $N=2b$，空间点数 V，各周期与 n 同阶，$\beta\asymp\log n$。对 $j=N,2N$，以亏损 $D_p=1-\operatorname{ReTr}U_p/2$ 写普通周期 Wilson 作用，令 $f_j(u)$ 为每四维格点的对数配分，未除首根。记 $\chi=f_N''+f_{2N}''\ge0$。常数以下可依赖固定的物理形状和 h 的上界系数。

## A1 · 高度

对四角任一顶点 c，在同一有限格有
$$
 |C_u(c)|\le \frac{4u^2 V}{b}\chi(u),\qquad
 \int_{1/2}^{3/2}\chi(u)\,du=O(1).
$$
实际 $C$ 的正负由 [WE](../etd49-seam-response-20270101/EDGE.md) 给出。证明令 $X_i=\beta\sum D_p$ 求和于一步时间面。$f_j''=V^{-1}\sum_{k=0}^{j-1}\operatorname{Cov}(X_0,X_k)$。不同层的协方差是 WE 中的正平方，按正谱展开为非负权的 $\lambda_r^{k-1}\lambda_s^{j-k-1}$ 之和，交换 r 与 s 对称。故从 1 到 $j/2$ 非增。两种周长都至少有 b 项不小于第 b 项。WE 的系数分别为 $2u^2$ 与 $4u^2$。再由 [L4](LOOPS.md) 在时间方向的单面下调式（见 [WH5](HIGH.md)）得 $|f_j'|\le 9/(2u)$，故曲率的积分一致有界。特别地，四角高度乘 $a^2$ 在 u 上一致 $L^1$ 有界。**这个平均不推出 $u=1$ 上的高度界。**

## A2 · 角方块

对任一角、任意 $0<h\le L_0/n$，充分大的 n 下有
$$
 \boxed{\ \int_{[0,h]^2_{\rm corner}} |C_u|
 \le C V h^2\left(1+\frac{1}{h}\int_{u-64h}^{u+64h}\chi(v)\,dv\right).\ } \tag{A2}
$$
故平均角质量为 $O(Vh^2)$。固定 $h=L_0 a$ 时是 $O(n)$，仍可能发散。若 $h=o(n^{-3/2})$ 则按 u 平均绝对质量趋零，也在 u 的 Lebesgue 测度意义下依概率趋零。此处每个 n 都对同一参数区间积分，不能为每个 n 另选有利耦合再称之为重整化轨道。

**第一步，乘积项不付额外的裸耦合幂。** 同一时间步任选不同面集 S，将其耦合同时减半。L4 的算子序逐键张量给
$$
 \mathbb E_u \exp\left(\tfrac12 u\beta\sum_{e\in S} D_e\right)
 \le 2^{3|S|/2},
 \qquad
 \mathbb E_u\prod_{e\in S}(\beta D_e)^2\le C^{|S|}.
$$
这里是任一普通角点的真实边缘。对任一固定 $c>0$ 和 $Y_i=\sum_e(\beta D_{ie})^2$，由于 $h\beta=o(1)$，逐键 $e^{ch^2(\beta D_e)^2}\le1+2ch^2(\beta D_e)^2$。展开后
$\log\mathbb E_u e^{ch^2Y_i}\le C_c Vh^2$。若同一长圆上有多个层，对层间只用 Hölder。

**第二步，保留凸性。** 在每道缝向内距离 x 上令 $z=u\beta x,\ q=z^2/4$，新参数 $w=(z-q)/\beta$，另一缝用 $w'$。在 $[0,h]$ 上均可逆，像在 $[0,2h]$，下述估计在新参数的 $[-2h,4h]^2$ 上作。由 WP1–2，消去确定性单缝常数后，该缝的对数扰动为
$$
 w(X_1+X_2)+q(w)\sum_eD_{1e}D_{2e}+R(w).
$$
这里 $X_1,X_2$ 使用该缝两条实际匹配，第二缝另有两层。$q(w)=(1-\sqrt{1-\beta w})^2$ 凸，乘它的和非负。由 WP1 解析半径，$R$ 从四阶起且 $|R''(w)|\le C V\beta^4 h^2=o(V)$。具体地 $z=2(1-\sqrt{1-\beta w})$，一、二阶导分别 $O(\beta),O(\beta^2)$，用 $|p_j|\le V24^j$ 求和即可。加 $Vw^2$ 后余项也凸、非负。再减去第一项在角点的平均斜率乘 w。两缝同做，令 G 为改后对数配分减去角点值。逐场凸与 Hölder 使 G 联合凸，且 $G(0,0)=0,\nabla G(0,0)=0$。这些单轴修正不改变混合导的面积元。

**第三步，传播到整圆。** 各 $X_i$ 所属普通周期记为 j。由 [WC3](../etd49-seam-response-20270101/CORNER.md) 的 Schatten Hölder，
$$
 \log\mathbb E_u e^{s(X_i-\mathbb E_u X_i)}
 \le V[f_j(u-s)-f_j(u)+s f_j'(u)]
 \le V |s|\int_{u-64h}^{u+64h}\chi(v)\,dv\quad(|s|\le 64h).
$$
同时 $q\sum D_{1e}D_{2e}\le Ch^2(Y_1+Y_2)$。将四个线性项与四个平方项的指数按八因子 Hölder 分开，$8|w|,8|w'|\le32h$，上述估计合并给
$$
 0\le G\le M=C Vh^2+C Vh\int_{u-64h}^{u+64h}\chi(v)\,dv .
$$
在扩展方块内负 s 用 Taylor 余项的右侧积分。于是 $[0,2h]^2$ 内任一偏导绝对值至多 $M/(2h)$，由两侧弦斜率得到。Hessian 半正定给 $2|G_{ww'}|\le G_{ww}+G_{w'w'}$，在 $[0,2h]^2$ 内积分至多给 $2M$ 的绝对混合质量。原变量的 Jacobian 在混合导中正好抵消，得 (A2)。Fubini 与 A1 即给平均界，扩大后的 u 区间可置于 $[1/4,2]$。这里用不同轴的正迹和凸性，没有把跨缝混合导假设成非负。
