# \(SU(N)\) 的单轴权与跨壁控制

取固定 \(N\ge2\)，群是 \(SU(N)\) 本身，原度量可来自任意固定忠实酉表示。用定义表示读角，记 \(d=N^2-1,\ Z=Z(SU(N))\)。按 [AXIS (6)](../spatial-flux76/AXIS.md) 的约定
\[
     \sum_{\alpha}\alpha(x)^2=C_{\rm ad}|x|^2 .
\]
在 \(\operatorname{diag}(i x_a)\) 上非零根为全部有序差 \(x_a-x_b\)，\(a\ne b\)。李代数范数仍由原表示给出。以下固定轴 \(i\)，写 \(m=L_i,\ M_i=V/m,\ c_i=\sqrt V/(m\sqrt{C_{\rm ad}}),\ Q=2(N-1)\)，用 [CURVATURE](CURVATURE.md) 的 \(h,\delta,\sigma,r_0\)，令 \(\kappa=(h^2/V)^{1/3},\ E=\kappa E_0\)。这里 \(E_0\) 是同一李代数内积下的慢真空。

## 1　闭室上每根的角积分

写 \(d(t)=\operatorname{dist}(t,2\pi\mathbb Z)\)，取固定光滑函数 \(\gamma\) 在 \([0,1]\) 为零，在 \([2,\infty)\) 为一，其值均在闭区间 \( [0,1] \)。定义
\[
 \begin{split}
 p(t)&=E/Q+h^{7/10}+h^{47/50}/d(t),\\
 w(t)&=\gamma(d(t)/r_0)\sqrt{2(\Phi_i(t)-p(t))}
                                     \qquad (d(t)>r_0),\\
 w(t)&=0\qquad(d(t)\le r_0),\qquad
 \ell(t)=\int_0^t w(u)\,du\quad(0\le t\le2\pi).
 \end{split}                                                       \tag{A1}
\]
\(p\) 只在 \(d(t)>0\) 使用。由 [SHAPE (P2)](../small-coulomb76/SHAPE.md) 的下端及 \(\omega(\ell_{\rm lat}(p))\) 在动量上的 Lipschitz 界，
\[
       c\,d(t)/m\le\Phi_i(t)\le P(L)d(t),\qquad
                    \operatorname{Lip}(\Phi_i)\le P(L).
\]
因此在 \(d(t)\ge r_0/3\) 时 \(p(t)=o(\Phi_i(t))\)，因为
\(P(L)(h^{2/3}/r_0+h^{47/50}/r_0^2)=o(1)\)。
在此范围 \(\operatorname{Lip}(p)\le P(L)\)。全域有 \(0\le w\le P(L)\sqrt{d(t)}\)，局部 Lipschitz 常数在 \(d(t)>0\) 至多 \(P(L)/\sqrt{d(t)}\)，包括截断过渡带。又
\[
          \ell(t)+\ell(2\pi-t)=\ell(2\pi).
\]

对 \(g\in SU(N)\) 及 \(z\in Z\)，取 \(z^{-1}g\) 的闭室坐标
\[
       x_1\ge\cdots\ge x_N,\qquad
       \sum_a x_a=0,\qquad x_1-x_N\le2\pi .
\]
这些实数是本征角的提升。可先按圆周切开再循环移动切点，每过一个根将相应本征角改一期。总和为零的选择给上述唯一非增表，重角处的本征向量无需选择。定义
\[
       r_z(g)=c_i\sum_{a\ne b}\ell(|x_a-x_b|),\qquad
       A_i=c_i Q\,\ell(2\pi).                                      \tag{A2}
\]
有 \(P(L)^{-1}\le A_i\le P(L)\)。闭室坐标在群距离下是 Lipschitz 的。具体取两共轭类间最近测地，其速度与起点对易，理由是到共轭轨道的一阶距离变分。起点和速度可同时对角化。将这条线段按仿射 Weyl 群的反射折回闭室不增加长度，端点是对应共轭类的闭室代表。这也给所有 \(r_z\) 的全局 \(P(L)\)-Lipschitz 界。

对相异中心 \(z,z'\)，令 \(z'/z=e^{2\pi i k/N}I,\ 1\le k<N\)。闭室表的变换是各角减去 \(2\pi k/N\)，再把最小的 \(k\) 个各加 \(2\pi\) 并循环到最前面。跨分组的有序根共 \(2k(N-k)\) 条，其绝对差取补角，所以
\[
               r_z(g)+r_{z'}(g)\ge c_i\,2k(N-k)\ell(2\pi)\ge A_i .
                                                                    \tag{A3}
\]
当 \(x_1-x_N=2\pi\) 时，极端一对及经每一中间角的两对，连同反向，已给 \(Q\ell(2\pi)\)。同样计算允许极端距离有少量误差，得到
\[
         r_z(g)\ge A_i-P(L)(2\pi-x_1+x_N).                          \tag{A4}
\]
于是若 \(r_z(g)\le 3A_i/4\)，则 \(x_1-x_N\le2\pi-1/P(L)\)。这种分支完全避开仿射壁。

## 2　平均与截顶

令
\[
 b_z(X)=M_i^{-1}\sum_y r_z(H_{i,y}(X)),\qquad
 \phi(X)=\min\{A_i/2-h^{4/5},\,\min_z b_z(X)\},\qquad
 {\cal A}=\{\phi>0\}.                                             \tag{A5}
\]
它们均为 \(P(L)\)-Lipschitz。由 (A3) 还有 \(b_z+b_{z'}\ge A_i\)。
对每个 \(X\in{\cal A}\) 且 \(\|R_X\|\le\delta\)，取 \(Y\) 为 (C1) 范围内任意另一活跃场。若以 \(X\) 为心半径 \(\delta\) 的球内没有低于截顶的分支，取 \(\zeta=0\)。否则该球内可能低于截顶的 \(z\) 至多一个。确实若有两个，则在 \(X\) 处它们的和至多 \(A_i-2h^{4/5}+P(L)\delta<A_i\)。在后一情形固定这个唯一 \(z\)，有
\[
                  |\phi(Y)-\phi(X)|\le |b_z(Y)-b_z(X)|.
\]
因同轴圈共轭后相差至多 \(P(L)\delta\)，全部圈都满足 \(r_z\le3A_i/4\)，邻近路径上也如此。以下在该分支取 \(\zeta=\nabla b_z(X)\)。在截顶接缝本身也能按此法选出单一行向量。

用 [LOW](LOW.md) 的基准圈角表，令
\[
             J=\{j:\theta_j\ge r_0/2\},\qquad
                         a=\min_{j\in J}\theta_j .
\]
即便所选行的 \(\zeta=0\)，活跃条件也保证 \(J\ne\varnothing\)。否则基准圈全部本征角的圆距离两两小于 \(r_0/2\)，因此可提升到一段长度小于 \(r_0/2\) 的实区间。由行列式一，其均值是某个中心的角。所有其他平行圈在共轭后仅差 \(P(L)\delta\)，同一中心的闭室坐标的极差也小于 \(r_0\)。于是在 (A1) 中每个根都不收费，(A5) 给零，矛盾。

## 3　重角处的分支导数

对球内的相关群元，左速度坐标下 \(r_z\) 可微，且其左梯度在基准圈或任意共轭副本的 \(P(L)\delta\) 邻域内有 Lipschitz 常数
\[
                             P(L)/\sqrt a .                       \tag{A6}
\]
证明如下。闭室内先看无重角点，置 \(F(t)=\operatorname{sign}(t)w(|t|)\)，\(|t|\le2\pi\)。实角逐项导数为
\(q_u(x)=2c_i\sum_v F(x_u-x_v)\)。左梯度在角本征基中即为
\(\operatorname{diag}(i q_u)\) 乘由度量固定的常数。因为原简单李代数的不变内积是定义迹内积的固定倍数，且 \(\sum q_u=0\)。重角处对应 \(q_u\) 相同，公式与本征基的选择无关。

在所取邻域，每个角差的圆距离要么小于 \(2r_0/3\)，要么至少 \(a-P(L)\delta\ge a/2\)。对两份接近的排序表 \(x,x'\)，因此
\[
 |q_u(x)-q_u(x')|\le P(L)\|x-x'\|/\sqrt a,\qquad
 |q_u(x)-q_v(x)|\le P(L)|e^{ix_u}-e^{ix_v}|/\sqrt a .
\]
第一式沿对应差的短段积分，小差上 \(F\) 恒为零。第二式先看
\(|x_u-x_v|\le a/8\)。若 \(a\le 4r_0\)，直接用全局 \(P(L)/\sqrt{r_0}\) 导数界。若 \(a>4r_0\)，两差中若有一条小于 \(2r_0/3\)，另一条不可能达到 \(a-P(L)\delta\)，故两项都为零。其余各项沿段的圆距离至少 \(a/4\)。这给分母为 \(\sqrt a\) 的差商。若 \(|x_u-x_v|>a/8\)，由 \(F\) 的局部导数界积分得全区 \(1/2\) 次 Hölder 上端 \(P(L)|x_u-x_v|^{1/2}\)，也足以给出同一差商。最后利用 (A4) 提供的仿射壁距离把实差换成弦距。

由两式对两套本征基的交叉矩阵元用平方求和，得
\[
 \|\nabla r_z(g)-\nabla r_z(g')\|
       \le P(L)\big(\|x-x'\|+\|g-g'\|\big)/\sqrt a .
\]
这里群元间用弦距或测地距离等价，闭室坐标的 Lipschitz 性给 (A6)。上述连续向量确是重角处的导数。可在邻域内将一条短指数线段的起点逼近为简单谱点。沿每条逼近线段本征多项式的判别式是解析且不恒零的函数，故只有有限多个重角点。逐段积分简单谱处的导数，再由连续性取极限即给整段公式。这避免在重角处微分单独的本征向量。

## 4　原场的轴向梯度和有角频率

在各圈配置中左梯度 \(\nabla r_z\) 都与该圈对易。把圈上的某根边作为起点时，复合函数在此边的左梯度就是以这个起点读圈后的 \(\nabla r_z\)。由 (A6) 和逐步电扰动积分，
\[
      |b_z(e^\eta X)-b_z(X)-\zeta\cdot\eta|
                             \le P(L)\delta^2/\sqrt a .
\]
且 \(\zeta\) 只在 \(i\) 向边上非零。对含该方向的一张面，面导数是两条对边上这个速度的平移差，加上至多 \(P(L)\delta\) 的面交换误差。两根对边基点的 \(i\) 向圈通过该横边共轭后距离至多 \(P(L)\delta\)，故由 (A6) 有
\(\|C_X\zeta\|\le P(L)\delta/\sqrt a\)。这就证明 [CURVATURE (C2)](CURVATURE.md)，也包括恒定截顶行。

最后，根形式满足 \(\sum_\alpha\alpha\otimes\alpha=C_{\rm ad}I\)。故对单个圈，由梯度公式或 Cauchy，
\[
    \|\nabla r_z(g)\|^2
       \le c_i^2 C_{\rm ad}\sum_{u\ne v} w(|x_u-x_v|)^2 .
\]
同一轴的不同圈没有共同边，每份梯度在 \(m\) 条边等距复制，且 \(m c_i^2 C_{\rm ad}/M_i=1\)。在各圈用 (A1) 并匹配到基准圈。基准小于 \(r_0/2\) 的角在各圈均不收费。其余有 \(d(t)\ge r_0/3\)，即使落进截断区也满足 \(w(t)^2/2\le\Phi_i(t)-p(t)\)。于是
\[
 \boxed{\qquad
      \|\zeta\|^2/2 \le
                \sum_{j\in J}(\Phi_i(\theta_j)-p(\theta_j))
                                  +P(L)\delta .
 \qquad}                                                          \tag{A7}
\]
若 \(\zeta=0\) 则由各项非负也成立。用 [LOW (H1)](LOW.md) 及 [CURVATURE (C3)](CURVATURE.md)，所有误差均由
\(\tfrac12\sum_{j\in J}(h^{7/10}+h^{47/50}/\theta_j)\)
吸收。这里 \(J\) 的最小角恰为 \(a\)。

若 \(|J|\ge Q\)，剩下的 \(E/Q\) 份数已足以支付 \(E\)。若 \(|J|<Q\)，在基准圈的 \(N\) 个本征角之间用圆距离小于 \(r_0/2\) 连边。图必连通，否则跨连通分量的有序差至少 \(2(N-1)\) 条。故最大根角至多 \(N r_0\)，而 \(J\) 非空，单独一项 \(h^{47/50}/(2a)\) 已大于 \(E\)。由 Schur 检验和 (C1) 的绝对尾，得到
\[
       \|1_{\cal A}K1_{\cal A}\|
                 \le\Lambda \exp(-E-c h^{7/10}).                   \tag{A8}
\]
这里 \(\Lambda=e^{-F_0}\)。未给不带角的非阿贝尔方向任何额外的慢真空能。
