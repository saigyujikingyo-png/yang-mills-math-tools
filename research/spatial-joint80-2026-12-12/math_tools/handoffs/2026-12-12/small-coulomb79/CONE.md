# 由闭室根角识别指定中心直线

取紧、单连通、李代数非阿贝尔简单的 \(G\)，固定一个忠实酉表示，度量用它的归一实迹。以下根取实值，\(\operatorname{ad}x\) 的非零复权写成 \(\mathrm i\alpha(x)\)。令 \(\mathfrak t\) 为一份极大环面代数，\(\Delta=\{\beta_1,\ldots,\beta_l\}\) 为简单根，\(\Phi,\Phi^+\) 为根与正根，\(\Theta=\sum m_s\beta_s\) 为最高根。单色扭角势一律带下标 \(\Phi_i(t)\)。根系固定，常数允许依赖此根系和度量。

## 1　闭室的坐标

取闭室
\[
   \mathfrak A=\{x\in\mathfrak t:\ \beta_s(x)\ge0,\
                            \Theta(x)\le2\pi\}.
\]
每个 \(g\in G\) 有唯一 \(x=x(g)\in\mathfrak A\) 使 \(g\) 共轭于 \(\exp x\)。这里使用单连通群的闭室参数，见 [Meinrenken §5.1，第 12–13 页](https://arxiv.org/pdf/math/0209194#page=13)。该文以一期为一，这里以一期为 \(2\pi\)。还有
\[
               |x(g)-x(g')|\le\operatorname{dist}_G(g,g').        \tag{A1}
\]
确实，取两共轭类之间一条最短测地，先将起点移到 \(\exp x(g)\)。测地的初速度右平凡化后为 \(v\in\ker(I-\operatorname{Ad}_{\exp x(g)})\)，由对起点轨道的正交性可知。将这个向量用稳定子单位分支中的共轭移到 \(\mathfrak t\)，因 \(T=\exp\mathfrak t\) 也是该分支的极大环面。终点遂为 \(\exp(x(g)+v)\)，允许将 \(v\) 同时改记为其共轭。把直线段 \([x(g),x(g)+v]\) 逐室折回 \(\mathfrak A\)。仿射根壁反射由普通反射和整数倍 \(2\pi\) 余根平移组成，保持指数的共轭类。折回是一条同长折线，或是此类折线的极限，且两端的闭室坐标已确定。对含在壁内或经过多重壁的线段，可先用一般线段逼近。闭室坐标的连续性由紧性和唯一性给出，故 (A1) 成立。

指定 \(z\in Z(G)\setminus\{1\}\)。由 [ORBITS 第 1 节](../small-bridge79/ORBITS.md)，有唯一 \(j\) 使
\[
       J=\varpi_j^\vee,\qquad \beta_s(J)=1_{s=j},\qquad
              m_j=1,\qquad z=\exp(2\pi J).
\]
这也可从闭室看出。中心元使每个简单根在 \(x\) 上的值是 \(2\pi\) 的非负整数倍，故只能是这些顶点或零点。各顶点两两不同，逐点由闭室唯一性可知。反过来，这些点的全部根角都是整圈，因此其指数在中心。对应的 \(2\pi J\) 是最短对数，由 (A1) 比较到单位即得。用 \(H=Z_G(J)\)，\(\mathfrak h=\ker\operatorname{ad}J\)，\(\mathfrak k=[\mathfrak h,\mathfrak h]\)，\(\mathfrak m=\mathfrak h^\perp\)。置
\[
   \Phi_0^+=\{\alpha\in\Phi^+:\alpha(J)=0\},\qquad
   \Phi_1^+=\{\alpha\in\Phi^+:\alpha(J)=1\},\qquad
   Q=2|\Phi_1^+|=C_{\rm ad}|J|^2 .                                  \tag{A2}
\]
这两表穷尽全部正根，因为每个正根的简单根系数逐项至多 \(m_s\)。约定 \(\sum_{\alpha\in\Phi}\alpha\otimes\alpha=C_{\rm ad}I\)，用度量把线性型与向量相认。特别是 \(\mathfrak h=\mathbb RJ\oplus^\perp\mathfrak k\)。下文称 \(\Phi_0^+\) 为内部根，称 \(\Phi_1^+\) 为跨根。

## 2　根角和实提升

对 \(x=x(g)\) 取
\[
  d(u)=\operatorname{dist}(u,2\pi\mathbb Z),\quad
  \rho=\max_{\alpha\in\Phi^+} d(\alpha(x)),\qquad
  D=\max_{\beta\in\Phi_0^+} d(\beta(x)) .                           \tag{A3}
\]
空表最大值为零。两者均为全局 Lipschitz 类函数，由 (A1)。\(\rho=0\) 恰在中心。以下结论的常数二对所有根系相同。

若 \(\rho>0,\ D\le\rho/4\)，则
\[
 \boxed{\quad
 \begin{gathered}
    0\le\beta(x)\le D\quad(\beta\in\Phi_0^+),\qquad
             0\le\Theta(x)-\beta_j(x)\le2D,\\
    \rho-2D\le d(\alpha(x))\le\rho
        \quad(\alpha\in\Phi_1^+),\qquad
    0<\beta_j(x)\le\alpha(x)\le\Theta(x)<2\pi .
 \end{gathered}\quad}                                                \tag{A4}
\]

下文只需独立两根内积负时和为根，内积正时差为根，参见 [Etingof，Corollary 19.11，第 91 页](https://math.mit.edu/~etingof/lnlg.pdf#page=91)。也可直接验算。两根非正交时相互的两个 Cartan 整数绝对值之积为夹角余弦平方的四倍，严格小于四。所以至少有一份绝对值为一，对应的反射便给出所需的根。

先证实角不会绕到另一壁。若某内部简单根 \(\beta_s(x)\ge 2\pi-D\)，因 \(D\le\pi/4\)，必有 \(m_s=1\)，且 \(\sum_{u\ne s}m_u\beta_u(x)\le D\)。所有正根的实值遂落在 \([0,D]\) 或 \([2\pi-D,2\pi]\)，与 \(\rho>D\) 矛盾。因此每个内部简单根的实值都不超过 \(D\)。对任一内部正根，可从某个内部简单根出发逐次加内部简单根到达它，且中间每步仍是正根。确实对非简单正根 \(\beta=\sum b_s\beta_s\)，由
\(\|\beta\|^2=\sum b_s\langle\beta,\beta_s\rangle\) 可选 \(b_s>0\) 且内积正。根串性质给 \(\beta-\beta_s\) 是正根，下降归纳即可。沿此正根链的每一步至多增加 \(D\)，而所有数都须落在上述两个区间中。由于 \(2D<2\pi-D\)，不能跳到第二个区间。

再证 \(\Theta-\beta_j\) 是至多两个内部正根的和。最高根满足
\(\langle\Theta,\beta_s\rangle\ge0\) 对所有 \(s\) 成立，否则可再加该简单根。至少一项严格正，选为 \(s\)。沿 Dynkin 图的一条从 \(j\) 到 \(s\) 的不重复路径取全部简单根之和 \(\gamma\)。它是正根，且 \(\gamma-\beta_j\) 是正根或零。原因是在路径的任一连续段逐次加入相邻新点时，其与已有和的内积严格负，由根串性质仍得根。又
\(\langle\Theta,\gamma\rangle>0\)，故 \(\Theta-\gamma\) 是正根或零。这两个差在 \(J\) 上均为零，因而都是内部根或零。这里仅对最高根使用支配性，对任意正根未假设相同内积符号。由已证实角上端得到
\(\Theta(x)-\beta_j(x)\le2D\)。

所有跨根实值均在 \([\beta_j(x),\Theta(x)]\)，且最大圆角径 \(\rho\) 来自其中之一。因 \(d\) 是一维的 \(1\)-Lipschitz 函数，余下结论随即成立。特别在标记壁 \(\beta_j(x)=0\) 或仿射壁 \(\Theta(x)=2\pi\) 上，除非已经在中心，必有 \(D>\rho/4\)。位于多壁交处也一样。

## 3　内域的标架

写
\[
   t=\frac{\langle x,J\rangle}{|J|^2}
       =\frac2Q\sum_{\alpha\in\Phi_1^+}\alpha(x),\qquad
   B=x-tJ\in\mathfrak t\cap\mathfrak k .                             \tag{A5}
\]
均值式由 (A2) 中根平方恒等式的一端取 \(J\) 得出。于是 (A4) 下
\[
  d(t)\ge\rho-2D,\quad
  |\alpha(B)|\le2D\ \ (\alpha\in\Phi_1^+),\qquad
  |\beta(B)|\le D\ \ (\beta\in\Phi_0^+),\qquad
                          |B|\le C_G D .                            \tag{A6}
\]
最后一式也由同一根平方恒等式得到。

取 \(h_0=h^{1/15},\ \eta=h^{2/5}\)。若主轴的基圈满足
\(\rho\ge h_0/4,\ D\le4\eta\)，由 (A6) 可写
\(g=k\exp(tJ)\exp(B)k^{-1}\)，其中 \(d(t)\ge h_0/5,\ |B|\le C_G\eta\)。
因此属于 [GENERAL (1352)–(1357)](../small-shape79/GENERAL.md) 的定向管。该处的方向 \(\Xi(g)=\operatorname{Ad}_kJ\) 与实参数 \(t\) 正好是这里的选择。管内任一表示为 \(C_t\exp B\) 且 \(|B|\le C_G\eta,\ d(t)\ge c h_0\) 的点，也可把 \(B\) 先在 \(H\) 内共轭到其闭正腔。此时内部简单根非负，所有跨根值在 \((0,2\pi)\)，从而 \(tJ+B\) 已在全群闭室中，(A5) 原样适用。由此既可在一般闭室角上检查支架，又可在水平标架中按矩阵光滑地求跨根权的导数。
