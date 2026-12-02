# 在稀疏的双面圆盘上严格降低双层变分能量密度

沿用双层 \(SU(2)\) Hamiltonian 的偶周期格、单面基态 \(h\)、\(\tau,\Gamma\) 与 \(e_\square\)。原乘积态 \(\Psi=\prod_{p\in S}h(U_p)\) 的能量密度趋于 \(3e_\square/2\)，其每体积能量方差有正极限。在互不相交的双面圆盘内乘上一个规范不变的实函数，就能在每个非零固定耦合下严格改进双层地能密度的变分上界。改进值只用到单面真空中的两个有界矩。[原试探态的均值与方差](surface_energy.md) · [铺法和曲面](plaquette_surface.md)

令 \(P(U)=\operatorname{Tr}U/2,\ w=h^2\)，定义
\[
 \mu=\int wP,\qquad s=\int w(1-P^2),\qquad
 c=\frac{3\mu^2}{4},\qquad v=\frac{s^2}{3},\qquad D=8s-4s^2.
\]
取 \(n=\lfloor L/8\rfloor\)，在坐标 \((8i,8j,8k)\) 处各选一条正向 \(x\) 链接，\(0\le i,j,k<n\)。记这些链接的集合为 \(I\)，数目 \(N=n^3\)，\(N/V\to1/512\)。对每个选中边 \(i\)，其两入射面 \(p,q\) 的七条链接构成圆盘 \(B_i\)。令
\[
 Y_i=\nabla_iP(U_p)\cdot\nabla_iP(U_q),\qquad
 J=\prod_{i\in I}(1+\lambda Y_i),\qquad \Phi=J\Psi .
\]
每个 \(Y_i\) 在两面公共基点的相同标架取点积，因此规范不变。又有 \(|Y_i|\le1\)，选 \(0<\lambda<1\) 使试探态严格为正。对这样任一固定 \(\lambda\)，有精确极限
\[
 \lim_{L\to\infty}\frac{\langle\Phi,H\Phi\rangle}{V\|\Phi\|^2}
 =\frac32 e_\square+
 \frac{-2\lambda c+\lambda^2D/2}{512\tau(1+\lambda^2v)}. \tag{1}
\]
这里时间连续、空间格距固定，磁作用仅取指定的两种铺法。

## 正密度圆盘的联合边际

每条选中边与下一条选中边在周期最大坐标距离上至少相隔 8，包括绕盒方向。双面盘再并入与其一条边相邻的第三面，所有顶点仍在锚点最大坐标距离 2 内。因此不同 \(B_i\) 的闭包不交，任一 \(B_i\) 扩为这样一个三面盘后仍与其他盘分离。两面盘和三面盘均嵌入曲面。移去有限多个彼此分离的开圆盘，任何横过被挖部分的路径都可沿相应边界绕行，故外部仍连通，亏格不变，边界有 \(N\) 个分量。此论证适用于随体积增长的 \(N\)。

取 \(m=V/2,\ \epsilon_m=\sum_{d\ge2}d^{-m}\)，并记 \(a_d=d^{-1}\int w\chi_d\)。在盘的各个边界链接固定时，外部 \(A\) 张面的角色核为
\[
 B(U_1,\ldots,U_N)=\sum_{d\ge1} d^{-m-N}a_d^A
                           \prod_{i=1}^N\chi_d(U_i).
\]
这是逐边 Schur 正交关系留下每个边界的一条角色迹，\(U_i\) 为相应环的 holonomy。每条迹绝对值至多为 \(d\)，刚好抵消因挖盘损失的各个 \(d^{-1}\)。因此对所有边界构型有 \(|B-1|\le\epsilon_m\)，常数与 \(N\) 无关。把一个盘扩大一面只减少 \(A\)，不影响该界。[曲面角色公式中的边界迹因子](https://www.sciencedirect.com/science/article/abs/pii/S0550321304004961) · [有限格的角色权与边界条件](https://arxiv.org/abs/1901.09830)

各个自由盘自身的 \(w\) 权重总质量等于一。记 \(\langle\cdot\rangle_B\) 为一个自由双面盘上的期望，\(z=\langle(1+\lambda Y_i)^2\rangle_B\)。盘之间使用不相交的链接，故
\[
 (1-\epsilon_m)z^N\le\|\Phi\|^2\le(1+\epsilon_m)z^N .
\]
对圆盘上任一实观测量 \(A_0\)，先按各独立自由盘乘子平方归一化为概率测度 \(\nu\)。从全曲面平均换成该乘积平均的误差至多 \(2\epsilon_m\mathbb E_\nu|A_0|/(1-\epsilon_m)\)。这个相对估计允许 \(z^N\) 随体积增长。

## 一张圆盘上的三个数

从公共边的同一基点正向写两面 holonomy，为单位四元数 \(U=(a,x),W=(b,y)\)，其中 \(x,y\in\mathbb R^3\)。在自由盘内它们独立，各有分布 \(w\,dU\)。按 \(U_i\mapsto e^{t\xi}U_i\) 对边求导，可得 \(P(U)=a,\ \nabla_iP(U)=-x\) 和 \(Y_i=x\cdot y\)。条件于标量部，向量的方向均匀。故 \(\langle Y_i\rangle_B=0,\ \langle Y_i^2\rangle_B=v,\ z=1+\lambda^2v\)。

置 \(X_i=\nabla_i\log h(U_p)\cdot\nabla_i\log h(U_q)\)。一个 holonomy 上 \(\nabla\log h\) 与 \(\nabla P\) 均沿同一类角方向。旋转不变性与独立性给
\[
 \langle X_iY_i\rangle_B
 =\frac13\left(\int w\,\nabla\log h\cdot\nabla P\right)^2
 =\frac13\left(-\tfrac12\int w\Delta P\right)^2
 =c .
\]
用到 \(\Delta P=-3P\)。给定两类角时，\(X_i,Y_i\) 都与两个方向的夹角余弦成正比；此余弦的奇次矩为零，故 \(\langle X_i\rangle_B=\langle X_iY_i^2\rangle_B=0\)，乘 \(J^2\) 后该盘的交叉平均变为 \(2\lambda c/z\)。

单盘的导数代价是 \(D=\langle\sum_{e\in B_i}|\nabla_eY_i|^2\rangle_B\)。在第一个 holonomy 中，左乘四元数的无穷小变化令 \(x'=a\xi+\xi\times x\)。第二个 holonomy 中相同。三条只属于第一面的外边各给梯度模 \(|a y+x\times y|\)，任一外边的实际标架可能带伴随旋转或反号，取模不变。三条只属于第二面的外边各给 \(|b x-x\times y|\)。在公共边，两个变化使用同一 \(\xi\)，叉积恰抵消，梯度模为 \(|a y+b x|\)。对平方求平均时 \(\mathbb E|x\times y|^2=2s^2/3,\ \mathbb E[ab\,x\cdot y]=0\)，从而
\[
 D=8(1-s)s+4s^2=8s-4s^2\le4 .
\]

## 动能、邻边与远边的余项

实试探函数的分部积分给
\[
 \frac{\langle J\Psi,H J\Psi\rangle}{\|J\Psi\|^2}
 =Fe_\square-\tau^{-1}\sum_e\langle X_e\rangle_{\Phi}
   +\frac{1}{2\tau\|J\Psi\|^2}\int\Psi^2\sum_e|\nabla_eJ|^2 .
\]
每条选中盘链接只对一个乘子求导，最后一项在独立盘平均中是 \(N\lambda^2D/(2\tau z)\)。积分为正，换回全曲面的相对误差至多 \(2\epsilon_m/(1-\epsilon_m)\)。

若未选中边 \(e\) 属于某个 \(B_i\)，它在盘外侧有一张额外的面。将 \(B_i\) 扩成包括这张面的三面盘，其他盘保持分离。对额外面一条自由边积分后，\(\nabla_e\log h\) 关于 \(w\,dU\) 的平均为零，而 \(Y_i\) 及 \(X_e\) 的另一因子均不依赖该边。因此局部乘子平方下 \(\langle X_e\rangle\) 仍为零。对选中边本身则使用上一节的 \(2\lambda c/z\)。

若 \(e\) 不在任何 \(B_i\) 的链接中，它所接两面都属外部，\(J\) 与该链接无关。对它分部积分一次，外区某张面权 \(w\) 换为 \(-\Delta w\)，并乘 \(1/4\)。于是外区核的平凡表示项消失，非平凡项带 \(C_d=d^2-1\)。同一边界角色界给这个有符号核的绝对值至多为 \(\eta_m=\sum_{d\ge2}C_d d^{-m}\)。对所有盘内剩余的正权积分至多给 \(z^N\)，再除以上述分母下界，即有
\[
 |\langle X_e\rangle_\Phi|\le\frac{\eta_m}{4(1-\epsilon_m)} .
\]

给出统一有限盒误差，记 \(K=\int|\nabla h|^2\)，\(\rho_L=N/V\)。每个盘涉及至多七个近边。在自由两面或三面盘下 \(\mathbb E|X_e|\le K\)，因为可先积分额外外面的自由边，两侧的 holonomy 均服从 \(w\,dU\)，再用 Cauchy–Schwarz。对唯一的局部乘子平方重新归一后，\(\mathbb E|X_e|\le(1+\lambda)^2K\)，其中 \(z\ge1\)。由此有
\[
 \left|
 \frac{\langle\Phi,H\Phi\rangle}{V\|\Phi\|^2}
 -\frac32 e_\square-\rho_L\frac{-2\lambda c+\lambda^2D/2}{\tau z}
 \right|
 \le \frac{3\eta_m/4+\rho_L\epsilon_m
   \{14(1+\lambda)^2K+\lambda^2D/z\}}{\tau(1-\epsilon_m)}.
\]
这里 \(\rho_L\le1/512,\ K\le\tau|\Gamma|/2\)，后者来自非正的单环基态能量及 \(|P|\le1\)。两项尾和均随体积指数趋零，得到式 (1)。

## 显式可选参数与一次耦合认证

设 \(r=\tau|\Gamma|>0\)。用单环的 \(1,\chi_2\) 两个归一化角色作变分，\(\tau e_\square\le3-\sqrt{9+r^2/4}\)。又有 \(2K=\tau e_\square+\tau\Gamma\mu\ge0\)，所以
\[
 |\mu|\ge p(r)=\frac{r}{4(3+\sqrt{9+r^2/4})}.
\]
置 \(c_0=3p(r)^2/4,\ \lambda=c_0/2\)。此 \(\lambda<1\)，而 \(D\le4,\ v\le1/3,\ c\ge c_0\)。由式 (1) 及变分原理，双层有限盒基态能量 \(E_0(H)\) 满足
\[
 \limsup_{L\to\infty}\frac{E_0(H)}V
 \le\frac32 e_\square-
     \frac{c_0^2}{1024\,\tau(1+\lambda^2/3)} .
\]
在 \(r=8\) 得到完全初等的改进量 \(9/(4195072\,\tau)\)。若代入实际单环数据，改进更大。在 \(\tau=1,\Gamma=8\) 用 \(\lambda=1/10\)，24 个角色与全空间残差给
\[
 \begin{aligned}
 0.469882462514&\le\mu\le0.469882462516,\\
 0.639465136253&\le s\le0.639465136255,\\
 3.0657698\times10^{-5}
 &\le (3e_\square/2)-
   \lim_{L\to\infty}\langle\Phi,H\Phi\rangle/(V\|\Phi\|^2)
 \le 3.0657699\times10^{-5}.
 \end{aligned}
\]
复算时可直接接在前一节单环有理包围代码之后，\(P,P^2\) 的算子范数均至多为 1。另用 24 组七条链接的四元数在全部 21 个群方向作中心差分，局部导数平方和与上式逐构型最大绝对差为 \(2.4\times10^{-10}\) 以内；对 \(L=8,16,18\) 的六对铺法逐一检查，挖盘后的外区全部连通，增加任一额外面后的邻域仍与其他被选盘分离。这个正差估计的是双层地能密度的变分上界，激发态的谱仍需要独立信息。[单环基态包围的完整代码片段](surface_energy.md)

~~~python
pg = apply_plaquette(ground)
mu = dot(ground, pg) / dot(ground, ground)
s = 1 - dot(pg, pg) / dot(ground, ground)
mu_lo, mu_hi = mu - 2*delta, mu + 2*delta
s_lo, s_hi = s - 2*delta, s + 2*delta
D_lo, D_hi = 8*s_lo-4*s_lo**2, 8*s_hi-4*s_hi**2
lam = Q(1, 10)
gain_lo = (2*lam*3*mu_lo**2/4-lam**2*D_hi/2)/(512*(1+lam**2*s_hi**2/3))
gain_hi = (2*lam*3*mu_hi**2/4-lam**2*D_lo/2)/(512*(1+lam**2*s_lo**2/3))
assert Q(30657698, 10**12) < gain_lo < gain_hi < Q(30657699, 10**12)
~~~
