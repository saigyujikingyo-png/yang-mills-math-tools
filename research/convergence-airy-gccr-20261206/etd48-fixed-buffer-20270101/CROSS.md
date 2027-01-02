# CR · 把两处接缝的自能消掉，只留跨物理距离的响应

**ETD49 补注。** [Bhattacharjee 等 v3，第 20.1 节](https://www.preprints.org/frontend/manuscript/5d32494805c6a439438e12fb9593307a/download_pub#page=194) 已有四角恒等式和连通响应积分。两种插值的端点辅助变量详见 [TH0](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/a4f39dc0865aff2de9474ed83e00c40cb094c548/research/convergence-airy-gccr-20261206/etd49-seam-response-20270101/THERM.md)。本稿的原插值在两个交叉角严格为负，见 [WE](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/a4f39dc0865aff2de9474ed83e00c40cb094c548/research/convergence-airy-gccr-20261206/etd49-seam-response-20270101/EDGE.md)。带符号积分有界不能推出原响应一致可积，见 [GC](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/a4f39dc0865aff2de9474ed83e00c40cb094c548/research/convergence-airy-gccr-20261206/etd49-seam-response-20270101/GAUSS.md)。

**PROVED-DRAFT。** [TR3](TRACE.md) 要精确相减两个体积量。这里固定同一裸参数与格数，不再对裸参数积分。用双份场的两道相距 b 步的接缝做相互作用的混合导数。若这条路线的上界可付，既可代入 TR1，也可两次代入 [LX1](LENGTH.md)。

## CR1 · 原作用上的混合导数

单步传递 $T=M P K P M$ 见 [FL-A](FLOCK.md)，用未除首根的真传递。取两个副本，$A=T\otimes T$，J 为交换，$U=(u_1,u_2),X=(x_1,x_2)$ 是两端的两副本空间片。以单位四元数表示键。设
$$
 B_0(U,X)=\beta\sum_e (u_{1e}\cdot x_{1e}+u_{2e}\cdot x_{2e}),\quad
 B_1(U,X)=B_0(U,JX),\qquad H=B_1-B_0 .
$$
用逐点 $\exp(B_0+sH)$ 替换 $K\otimes K$，两边保留 $P\otimes P$ 和 $M\otimes M$，所得核为 $W_s$。因 $B_1$ 交换左右不变，$W_s$ 自伴，$W_0=A$，$W_1=AJ=JA$。采样解释为每道缝两端先独立做顶点 Haar 变换，变换后的片进入上式，H 也在**同一组**变换后取值。内部作用不动。不要独立固定两端规范再省略平均，也不要把中间 s 当成未改动的原 Wilson 圆。插值始终有正的积分权；不需要假定 $W_s$ 算子非负。

在每份时间共 $2b$ 步的圆上把两个相对的单步换成 $W_s,W_t$。令
$$
 Z(s,t)=\mathrm{Tr}(W_s A^{b-1} W_t A^{b-1}),\qquad
 C(s,t)=\operatorname{Cov}_{s,t}(H_1,H_2).
$$
两个 H 按各自的缝读取。有限格上有界，可以对数求混合导数 $\partial_s\partial_t\log Z=C$。零次与两次交换均回到两普通圆，故 $Z(0,0)=Z(1,1)=(\mathrm{Tr} T^{2b})^2$。一次交换给 $Z(1,0)=Z(0,1)=\mathrm{Tr} T^{4b}$，这里用 $\mathrm{Tr}[(D\otimes D)J]=\mathrm{Tr}D^2$。积分得

$$
 \boxed{ D_b^*=-\log A_{b,b}=\tfrac12\int_0^1\int_0^1 C(s,t)\,ds\,dt .}
$$

归一化中依赖单独一道缝的任意常数都消掉，包括各自的表面自由能。**剩余量测的是隔开 b 步的两道缝。** 这不是同一缝上局部力的方差。对同一对参数可用两份独立插值样本，取 $\frac12(H_1-H'_1)(H_2-H'_2)$ 无偏估计 C。仍有采样方差。不能断言非对角 C 非负。

## CR2 · 只测一条对角线的充分条件

置 $R=A^{(b-1)/2}$，$X_s=R W_s R$，$\psi_s=X_s/\|X_s\|_{HS}$。则 $Z(s,t)=\langle X_s,X_t\rangle_{HS}$，$C(s,s)=\|\psi'_s\|_{HS}^2\ge0$。因为 $Z(0,0)=Z(1,1)$，端点内积为 $A_{b,b}$。记
$$
 \ell=\int_0^1\sqrt{C(s,s)}\,ds,\qquad
 \arccos A_{b,b}\le\ell.
$$
证明是将 $\psi_0$ 沿 $\psi_s$ 的分量去掉再用 Cauchy，给夹角导数绝对值不超过 $\|\psi_s'\|$，重合处用连续性。故若 $\ell\le q<\pi/2$，就有 $F_{k,L}\le-6\log\cos q$ 对所有 $L\ge k\ge b$。亦可用 $\ell^2\le\int C(s,s)ds$。若证书超过直角，这个单线条件失效，可退回完整 CR1。用 $W_{1-s}=JW_s$ 得 $C(1-s,1-s)=C(s,s)$。

**最小未付量。** $H= \beta\sum_e h_e$，$|h_e|\le4$，空间有 $3V_s$ 条正向键。若所有跨缝连通相关的绝对值不超过 $g_a(s,t)$，则
$$
 D_b^*\le (9/2)\beta^2 V_s^2\int\!\!\int g_a .
$$
固定物理盒及 $ba>0$ 时，$\beta^2\int\int g_a=O(a^6)$ 是一个充分条件。更弱地只需总和的带符号积分有界。这里未证明这种缩放，接缝上混合耦合可能另有临界行为。对 CR1 本身可用矩形网格做保守求积。若 $M=12\beta V_s$，则 $|H|\le M$，两个偏导是有两个相同变量的三阶中心矩，各至多 $8M^3$。网宽至多 h 的中点求积对 D 的误差至多 $4M^3 h$。只用此粗常数会很贵。

**来源与核验。** 参考 [SU(3) 复制几何作用插值，公式 (4.2)](https://arxiv.org/pdf/0911.2596#page=5) 和 [Kliesch 等，扰动响应定理 1](https://arxiv.org/pdf/1309.0816#page=2)。这里使用经典 Gibbs 权上的显式二阶导数、双接缝和归一 Gram 角，不调用量子局域性或任何高温外推。[cross.py](cross.py) 在二态双副本上核验四角、对角符号、全域积分和夹角方向。
