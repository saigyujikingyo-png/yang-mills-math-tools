# 完整高斯噪声重抽的上端

采用 [BAND](BAND.md) 的固定无限格、同一平移不变态、三条联合谱锥及 [WALL](WALL.md) 的条件独立。无需面均值下端。对任意有限 $\beta>0$，$d=\langle u,(1-P)u\rangle>0$，$\eta=\|(1-P)u\|^2/d$。则
\[
 \boxed{\qquad J_F(u)\le\sum_{e\in F} J_e(u)
           \le 180\, |F|\,\eta^{1/4}d.\qquad}                         \tag{1}
\]
左侧允许保留全空间其余噪声，不能从纯局域见证的带宽界直接推出。常数不依赖 β。固定有限体积上若未取得空间谱锥，不用 (1)。

## 1　用另一臂控制任意多边的噪声梯度

取 M 条不同空间边的集合 S，$D=4M$。令 $T(G)=\beta\operatorname{Cov}(Y_S|G)$。这里 X,Y 是原相邻两片，$G=\sqrt\beta(X+Y)+Z$。固定 X 与 $G_{S^c}$ 后，$G_S$ 的密度 q 是平移标准高斯的混合。给定 G 后两臂独立同律，故后验中 Y 的协方差不因额外知道 X 改变。令 $\ell=\log q,\ J=\Delta q/q$，微分仅对 $G_S$。条件下
\[
 \nabla^2\ell=T-I,\qquad J=E[|Z_S|^2-D\mid X,G],\qquad
 |\nabla\ell|^2=D+J-\operatorname{tr}T .
\]
所以 $\int Jq=0,\ \int J^2q\le 2D,\ \int q\operatorname{tr}T\le D$。以下均对同一 q。欧氏 Bochner 分部积分给
\[
 \int\|\nabla^2\ell\|_{HS}^2 q=\int(J^2-\tfrac12J|\nabla\ell|^2)q
 =\tfrac12\int(J^2+J\operatorname{tr}T)q
 \le 2D+D\sqrt{2D}/4.
\]
末步用 $0\le\operatorname{tr}T\le D+J$，只保留 $J>0$ 的交叉，$E J_+\le\sqrt{2D}/2$。分部积分可先用大球截断，固定 M 和 β 下混合中心有界，所有导数所需的多项式尾由高斯支付。加回单位阵得到
\[
 E[\|T\|_{\rm op}^2\mid X,G_{S^c}]
 \le E[\operatorname{tr}T^2\mid X,G_{S^c}]
 \le 3D+D\sqrt{2D}/4\le (3.86)^2 M^{3/2}.                            \tag{2}
\]
没有对每个 G 断言这个上端。

现在直接从两臂联合高斯似然求导，
$\nabla_{G_S} Cf=\sqrt\beta\operatorname{Cov}(X_S,f(X)\mid G)$，Y 的交叉因独立而消。写 $V=\operatorname{Var}(f(X)|G)$。则
\[
 \sum_{e\in S}E|\nabla_{G_e} Cf|^2
 \le E[V\|T\|_{\rm op}]
 \le 3.86 M^{3/4}\|f\|\sqrt{\langle f,(1-P)f\rangle}.                \tag{3}
\]
第二步用 $EV=\langle f,(1-P)f\rangle$，再把 $V\|T\|^2$ 换成 $|f(X)|^2\|T\|^2$ 的期望，按 X 先套 (2)。这一步必须保留另一臂。对有界 f 先直接微分，再由 (3) 截断闭合。给定 X,Y 及其余噪声，单个 $Z_e$ 为标准高斯，Poincaré 常数 1。因此 $J_e(f)$ 不超过对应的梯度平方。

## 2　空间滤子

取 $t/4<1-x\le t$，$t\le1/4$ 的谱壳 u。三轴锥给 $|p_i|\le t/\sqrt{1-t-t^2/4}\le6t/5=:a$。令 $b=7a/2$，取圆上 $[-a-b,a+b]$ 的指标与 $[-b,b]$ 上的均匀概率卷积。$a+2b<\pi$，故滤子在目标带恰为一。按归一 Haar，单轴 Fourier 系数绝对值至多 $(a+b)/\pi$，由 Parseval 和 Cauchy，绝对和至多 $\sqrt{(a+b)/b}$。三轴取乘积，得
\[
 u=\sum_z c_z U_z u,\qquad
 \|c\|_1\le(9/7)^{3/2},\qquad \|c\|_\infty\le(27t/(5\pi))^3.
\]
对任一固定方向边 e，记 $a_e=E|\nabla_{G_e}Cu|^2$。由平移交织和 Cauchy，
$a_e\le\|c\|_1\sum_z|c_z|a_{e+z}$。把右和按 $|c_z|>s$ 的层数分解，代入 (3)，用 $\int\#\{|c_z|>s\}^{3/4}ds\le\|c\|_\infty^{1/4}\|c\|_1^{3/4}$。最后 $\|u\|\le2\sqrt{d/t}$，所以
\[
 \sup_e J_e(u)\le 2\cdot3.86\cdot2.91\, t^{1/4}d.                    \tag{4}
\]
这里 $(9/7)^{21/8}(27/(5\pi))^{3/4}<2.91$。若 $t>1/4$，直接用 $J_e\le\langle u,P(1-P)u\rangle\le d$ 更强。

## 3　连续移动分层起点

取 $t=4^{j+\theta},\,j\in\mathbb Z$，$0\le\theta<1$，记各壳损失为 $d_t$。有 $\sum d_t=d,\ \sum t d_t\le4\eta d$。能量 0 的不变部分满足 $J_e=0$。对 (4) 先开根，再按半范数三角相加。由 Cauchy，
\[
 (\sum t^{1/8}\sqrt{d_t})^2
 \le \tfrac43d\sum_t\frac{t^{1/4}}{1+t/(12\eta)} .
\]
对 $\theta$ 均匀平均，右和精确为 $(12\eta)^{1/4}\pi\sqrt2/\log4$，由 $\int_0^\infty y^{-3/4}/(1+y)\,dy=\pi\sqrt2$ 得出。因此 (1) 的常数可用
$2\cdot3.86\cdot2.91\cdot(4/3)\cdot12^{1/4}\pi\sqrt2/\log4<180$。这里没有假定不同能壳在重抽后仍正交。

## 4　逐层与增长带

任取确定的层表 $|F_j|\le k$。记 $d_j,\eta_j$ 为 $P^j u$ 的对应量。$\sum d_j\le D_m$，$\sum d_j\eta_j\le D_m\eta_m$，两式均因实际谱权还含 $1/(1+x)$。零损失层按零计。用加权 Hölder，
\[
 \sum_{j<m}J_{F_j}(P^j u)\le
 \sum_{j<m}\sum_{e\in F_j}J_e(P^j u)
 \le180 k\,\eta_m^{1/4}D_m.                                          \tag{5}
\]
真实完整重抽若要支付固定正份额，边数至少为常数乘 $\eta_m^{-1/4}$。仅用局域试词时 [BAND](BAND.md) 的几何限制更强。若靠外部混合分量突破带宽限制，还要按该稿 (3) 支付多块命中质量。β 一致的必要条件不等于沿指定连续提取已经有这些谱锥与源的匹配。
