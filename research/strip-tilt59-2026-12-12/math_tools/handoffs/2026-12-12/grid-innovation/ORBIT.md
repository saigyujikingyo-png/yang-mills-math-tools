# 热噪声很大时，把整张图的试验化为基本面试验

在 [HORIZON](HORIZON.md) 第 5 节的独立群热噪声下，本页给出对**任何**输入连接均匀的化简。下一页才使用真实 Wilson 先验。令 \(G\) 为固定紧连通半单矩阵群，度量仍用给定表示的归一化实迹。粗图也可取原细格的子图。要求最大度不超过 8，所有简单四圈是基本面，没有更短圈。顶点数 \(N\)，每个无向闭圈只收一次。设 \(c>0\) 为单边 \(-\Delta\) 的第一非零本征值，\(\mathcal M\) 为相应的不可约表示类。取 \(c'>c\) 为下一个不同的值，令
\[
         \lambda=e^{-2ct},\qquad
         \sigma=\min(c/2,\,2(c'-c)).
\]
基本三球 \(c=3,\ c'=8,\ \sigma=3/2\)。

## 1　完整观测与简化观测

对固定连接 \(q\)，在每个顶点独立施加 Haar 框架，再在每边独立加热时间 \(t\)。用 \(y\) 表观测到的连接，\(p_q\) 为其乘积 Haar 密度。记 \(q_p,y_p\) 为同向面乘积。令
\[
  T_q(y)=\sum_p\sum_{\pi\in\mathcal M}
           \chi_\pi(q_p)\overline{\chi_\pi(y_p)},\qquad
   \widehat p_q(y)={\exp(\lambda T_q(y))\over
                     \int\exp(\lambda T_q)\,dy}.
\]
不可约特征标取普通迹。由于共轭的表示同属一层，此式为实且不依赖各面所选方向。对 \(t\ge t_0(G)\)，有
\[
 \sup_{q,y,e}|\nabla_{y_e}\log p_q-\lambda\nabla_{y_e}T_q|
              \le C_G e^{-(2c+\sigma)t},\qquad
 \sup_q\int(\sqrt{p_q}-\sqrt{\widehat p_q})^2
              \le C_G N e^{-(4c+2\sigma)t}.                        \tag{18}
\]
因此在 \(N e^{-4ct}\) 仅为 \(\log N\) 的任意固定幂的整个区间，两种试验总变差趋零，整图任意有界判别都同时有效。只取一个固定 \(t\) 再令图变大不在这个结论内。

## 2　逐边导数，先积顶点再取对数

写每边热核为 \(1+B_e\)。\(B_e\) 及其每个单位一阶角导数的模都至多 \(C_G e^{-ct/2}\)。例如先保留一单位时间的平滑热核，再对余时用 Peter–Weyl 衰减及一次固定时间的 \(L^2\) 到 \(C^1\) 平滑。相同理由，在删掉首个非零谱层后可取 \(C_G e^{-c't/2}\)。

展开乘积并积分顶点。对每个非空连通边集 \(\gamma\)，记
\(z_\gamma=\int\prod_{e\in\gamma}B_e\,d{\rm Haar}_{\mathrm{顶点}}\)。
若有悬端则 \(z_\gamma=0\)。断开的支撑按顶点不交的连通分量相乘，得到顶点不交的集合和 \(Z_\Lambda\)，其中 \(\Lambda\) 是保留的顶点集。此处不要求 \(z_\gamma\ge0\)。令 \(r=C_G e^{-ct/2}\)，则
\[
  |z_\gamma|\le r^{|\gamma|},\qquad
              |\nabla_e z_\gamma|\le r^{|\gamma|}.
\]
对任意 \(x\in\Lambda\)，按是否覆盖 \(x\) 展开有
\[
 {Z_\Lambda\over Z_{\Lambda\setminus x}}=1+
 \sum_{\gamma\ni x} z_\gamma\,
  {Z_{\Lambda\setminus V(\gamma)}\over Z_{\Lambda\setminus x}} .
\]
按顶点数归纳，该比值与一相差至多 \(C r^4<1/2\)。确实只需按较小集合的比值依次删掉其他各点，损失至多 \(2^{|\gamma|}\)。从给定顶点开始的双边遍历计数至多 \(64^{|\gamma|}\)，而首阶至少为 4，整个级数可求和。这里 \(\gamma\ni x\) 指顶点集含 \(x\)。

令 \(\Lambda\) 为全图。一个固定边在任何入选集合中至多出现于一个连通分量。故
\[
        \nabla_e\log Z_\Lambda
          =\sum_{\gamma\ni e}(\nabla_e z_\gamma)
                      {Z_{\Lambda\setminus V(\gamma)}\over Z_\Lambda}.
\]
所有长度至少 5 的项合计 \(O_G(r^5)\)。长度 4 只来自经过 \(e\) 的简单四圈，比值为 \(1+O_G(r^4)\)。在四圈上将各边的热核展成特征标，对逆向边先反向。每个顶点用一次不可约表示的矩阵元正交性，四个标签必须相等，边核的四个维数因子与四次正交的分母精确消去。余下
\[
              z_p=\sum_{\pi\ne1}e^{-2c_\pi t}
                      \chi_\pi(q_p)\overline{\chi_\pi(y_p)} .
\]
这也可由四次群卷积再作一次共轭平均得到。后继层及其一阶导数之和 \(O_G(e^{-2c't})\)。由 \(p_q=Z_\Lambda\) 得 (18) 第一式。避免了在可能极小的全图密度上直接除一个总误差。

## 3　由角导数到全图试验误差

紧半单群在此双不变度量下 Ricci 有正下界 \(\kappa_G\)，因为 \(\operatorname{Ric}(X,X)=\sum_j|[X,E_j]|^2/4\)，Lie 代数中心为零。乘积度量保留该常数。每条边只接固定数目的面，\(\|\operatorname{Hess}T_q\|_{\rm op}\le C_G\)。故 \(t\) 充分大时 \(\widehat p_q\) 的加权 Ricci 至少为 \(\kappa_G/2\)。用紧流形上加权 Laplace 的首个非常本征函数积分 Bochner 恒等式，得到 Poincaré 常数至多 \(2/\kappa_G\)。

在 \(\widehat p_q\) 下取 \(u=\sqrt{p_q/\widehat p_q}\)，则 \(E u^2=1\)，\(0\le Eu\le1\)。所求平方距离 \(2(1-Eu)\le2\operatorname{Var}u\)，而
\[
             E|\nabla u|^2
        ={1\over4}\int p_q|\nabla\log p_q-
                                \lambda\nabla T_q|^2 .
\]
代入逐边估计及边数上端 \(4N\) 即得 (18) 第二式。不需要全图密度比有共同的点态上端。

## 4　简化观测的交叉积分

令 \(T_a(y)=\sum_{p,\pi}a_{p,\pi}\overline{\chi_\pi(y_p)}\)。以下各组系数有共同绝对上端，满足复共轭配对，采用实内积。以 \(\widehat p_a\) 表相同的指数归一式。对任意三组 \(a,b,d\) 有
\[
  \log\int {\widehat p_a\widehat p_b\over\widehat p_d}
          =\lambda^2\langle a-d,b-d\rangle+O_G(N\lambda^3).         \tag{19}
\]
常数也可依赖系数上端。为证明，取复 \(z\) 替代 \(\lambda\)，写
\(\exp(zT_a)=\prod_p(1+[\exp(z T_{a,p})-1])\)。
这一次在**面相邻图**上按共享边连通。各面只有有界数目的邻面，因子减一为 \(O_G(|z|)\)。上一节的删点归纳从长度 1 开始，在固定小复圆盘内仍把每个比值与一的距离控制到 \(1/2\)。因此选取在零点为零的对数分支，逐个比值取对数相加，模至多 \(C_G N\)。Cauchy 公式控制二阶后的尾和为 \(O_G(N|z|^3)\)。在零点各非平凡特征标均值为零，不同面有只属于一方的边，积分即零。同面用 Haar 正交性，故二阶导数恰为 \(\sum_{p,\pi}|a_{p,\pi}|^2\)。把 \(a+b-d,d,a,b\) 四份对数按 \(+,+,-,-\) 合并得 (19)。

本页的随机框架不会损失对规范不变端点的预测。给定这样的端点读数后，原连接的条件律已在各顶点独立框架下不变。对整格原场作这些框架变换并保持读数，亦可直接用 (18)–(19) 比较联合律。仅对给定连接的非规范不变逐点预测则不能删掉开线。
