# 单轴高能权的判据

本组文件取固定单连通紧简单群 \(G\) 和固定忠实酉表示。三个整数周期为 \(4\le L_i\le L=h^{-o(1)}\)，\(h=\beta^{-1/2}\)。固定一个中心特征 \(\chi\) 及其检测的一条轴 \(i\)，即 \(\chi_i\ne1\)。写
\[
 m=L_i,\quad V=\prod L_j,\quad M=V/m,\qquad
      c=\frac{\sqrt V}{m\sqrt{C_{\rm ad}}}.
\]
用 [第 79 轮 CONE (A1)–(A2)](../small-coulomb79/CONE.md) 的闭室 \(\mathfrak A\)、根系、度量和坐标 \(x=x(g)\)。令 \(Q\) 为该轴检测到的非平凡中心步中的最小 \(C_{\rm ad}|J|^2\)。在本页内将该轴的原格单色势简记成 \(\Phi\)，其最大值为 \(P_0=\Phi(\pi)\)。定义
\[
 \begin{split}
   U(x)&=2\sum_{\alpha>0}\Phi(\alpha(x)),\\
   F_\lambda(t)&=\int_0^t\sqrt{2(\Phi(v)-\lambda)_+}\,dv
                   \qquad(0\le t\le2\pi),\\
   J_0&=F_0(2\pi),\qquad
   T_0=\int_0^{2\pi}\frac{dt}{\sqrt{2\Phi(t)}},\qquad
             S=c Q J_0,\quad T=c T_0.
 \end{split}                                                       \tag{D1}
\]
这里 \(F_0\) 是一维原函数，全表零点能另记 \(\mathscr F_0\)。\(S,T\) 正是该轴最短被检测直线的零能作用与时间。所有估计中的 \(P\) 表 \(L,1+|\log h|\) 的逐处可变固定多项式。

## 1　单角事实

由 [第 78 轮 CONVEX (C8)–(C16)](../small-coulomb78/CONVEX.md) 在全角上的形式，及 [第 80 轮 SUPPORT (B12),(B14)](../small-coulomb80/SUPPORT.md)，
\[
 \begin{gathered}
       \sin^2(t/2)\le \Phi(t)/P_0\le t(2\pi-t)/\pi^2,\\
       F_\lambda(2\pi-t)=F_\lambda(2\pi)-F_\lambda(t),\\
  F_\lambda(2\pi)\ge J_0-\lambda T_0,\qquad
    F_\lambda(t)\ge F_0(t)-\lambda T_0,\qquad J_0\le P_0T_0 .
 \end{gathered}                                                     \tag{D2}
\]
第一行分别来自单个对数对 \(\sin^2(t/2)\) 的弦下端、原势在 \(t(2\pi-t)\) 中的凸性。第三行第二式因删掉的积分非负且不超过整圈的删量。取 \(\lambda=P_0\) 得末式。\(\Phi\) 在 \([0,\pi]\) 上严格递增，\(\Phi(0)=0\)。

## 2　待构造的一份权

对每个
\[
                0<q<S/(2T),\qquad H_q=S/2-qT
\]
要求闭室上有一份 \(P\)-Lipschitz 函数 \(a_q\) 和取值于单位圆上的相位 \(D_i\)。记 \(\operatorname{lip} a_q(x)\) 为关于闭室常度量的局部 Lipschitz 常数，即点邻域两点差商上确界的下降极限。需要
\[
 \boxed{\quad
 \begin{split}
       &0\le a_q\le H_q,\\
       &\frac{m}{2M}\big(\operatorname{lip}a_q(x)\big)^2
                      \le U(x)-q\qquad\text{在 }a_q(x)>0\text{ 处},\\
       &D_i\text{ 在 }\{a_q<H_q\}\text{ 上局部常值，且 }
                   D_i(z\cdot x)=\overline{\chi_i(z)}D_i(x)
                   \text{ 在该集上成立}.
 \end{split}\quad}                                                  \tag{D3}
\]
这里 \(z\cdot x=x(z\exp x)\)。所构造的 \(a_q\) 均不随中心平移改变。中心对闭室的作用是仿射等距。事实上两共轭类间距离恰为两闭室点的欧氏距离，由 (A1) 和同一极大环面中的直线给出两向界。中心乘法保距，故所得闭室等距保持唯一的线段中点，从而为仿射。\(D_i\) 在平台上如何补足见 [FIELD](FIELD.md)。本组文件只在高能区使用 (D3)，另用 [LEVEL](LEVEL.md) 保留低激发的半单能量。

一项直接后果是，若 \(x(t)\) 从一个中心点走到被 \(\chi_i\) 区分的另一个中心，任何绝对连续路径都满足
\[
   \frac{\sqrt V}{m}\int
                 \sqrt{2(U(x(t))-q)_+}\,|\dot x(t)|\,dt
                              \ \ge\ S-2qT.                         \tag{D4}
\]
在中心 \(U=0\) 强制 \(a_q=0\)，途中必须碰到平台。沿两段积分 \(a_q\) 的变化即得。一般扭转路径的起点不必在中心，(D4) 本身不能替代谱配对。

## 3　极小分配

以下多次对有限个非负参数 \(\lambda_j\in[0,P_0]\) 施加固定总和，取某个非负和式
\[
    B(x)=\min_\lambda\ \sum_j b_j(x,\lambda_j),\qquad
       b_j(x,\lambda_j)=c_j\sum_\nu F_{\lambda_j}(t_{j\nu}(x)),
                   \qquad c_j>0 .                                  \tag{D5}
\]
每个 \(t_{j\nu}\) 在所用的闭多面体上是取值于 \([0,2\pi]\) 的仿射函数。可在一个有限分片上逐片使用该表述。参数集非空紧，目标和关于两组变量联合连续。固定参数时对 \(x\) 的梯度亦联合连续，包括转折点及 \(\lambda_j=P_0\)。

若 \(B(x)>0\)，任一极小分配都有以下性质。凡第 \(j\) 组全部 \(t_{j\nu}\le\pi\)，就有
\[
                   \lambda_j\le\max_\nu\Phi(t_{j\nu}).             \tag{D6}
\]
否则该组恒为零并可把 \(\lambda_j\) 减小一点而不改值。此时至少另有一组的和严格正，将等量参数加给那组会严格减小其值，矛盾。

对每个极小分配若所给和式的梯度范数上端为 \(B_1(x)\)，则 \(B\) 的局部 Lipschitz 常数也至多为 \(B_1(x)\)。为此取两点趋于 \(x\)，按函数值从低向高作差，使用较低点的极小分配同时估计两点。在任一取极限的子列上再取参数收敛子列，极限是 \(x\) 的极小分配，故线段微分给出所需界。在连续拼接的有限多面体上，分段积分即可。若在另一条连续曲面的两侧使用不同公式，但边界上同为固定常数，从两端分别积分至首次碰界也给相同局部上端。取若干函数的最大值、最小值或与常数截平时，局部 Lipschitz 常数至多为所有在该点取得当前值的分支上端之最大。即使截平后局部斜率为零，(D3) 中 \(U\ge q\) 仍须在整个平台核对。
