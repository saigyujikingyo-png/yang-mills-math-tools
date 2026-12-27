# 同一原律上，Hessian 随两条边间距的费用

2026-12-17。TT1–8。沿 [RT115–116](../physical-return171/FORCE.md) 记
\(D=\beta^{-1/2}\nabla,\ f=D Y,\ Y=\beta S,\ M=D f=\nabla^2 S\)，
\(H_1=D^*D+M+2/\beta\)。配置空间的张量微分用粗联络，星号用真实 \(\rho\)。右架中 \(G\) 是未缩放点规速度，\(B_\nu=I-T_\nu\) 是格上的协变差分，\(\Delta=\sum B_\nu^* B_\nu\) 逐轴作用。\(M=\Delta-GG^*+E\)，矩阵 \(E\) 近邻，行元受附近有限张面的 \(|1-U_p|\) 之和控制。无下标范数在全部指标、列与场上求总平方。\(\mathbb E\) 表原律期望。以下均为足够大的有限格，\(\beta\to\infty,\ \beta=O(\log L)\)。

## 1　两个试量共用的估计

取点规不变标量的光滑缩放梯度 \(u\)，可带任意多列，写 \(H=Du=H^\top\)，假定
\[
 \|u\|\le C,\qquad \|H_1u\|+\|D H_1u\|\le C\beta^{-3/4}.
 \tag{TT1}
\]
因 \(M\ge-C\)，有 \(\|H\|\le C\)。本页证明存在一套只读场的好边标志 \(g_i\in\{0,1\}\)，各边的三个色相同，坏率逐边至多 \(C e^{-c\beta}\)，使
\[
 \boxed{\quad
 \mathbb E\sum_{i,j}g_i g_j\,{\bf1}_{d(i,j)\le s}|H_{ij}|^2
      \le C\min\{\beta^{-1/2},(1+s)^2/\beta\},\qquad s\ge0 .
 \quad}                                                         \tag{TT2}
\]
\(d\) 是两根正边起点的最短环距，可用最大范数。这里不要求 Hessian 质量在坏边上小。坏边的**计数**会与另一个因子合并；不能把其概率乘入 \(|H|^2\)。

将各轴分长在 \(r,2r\) 间的段，\(r=\lfloor c_0\beta^{1/4}\rfloor\)，\(c_0>0\) 固定充分小，得小盒 \(A\)。沿各方向外扩 \(10r\) 后记
\[
 a_A=\sum_{p\ {\rm 在外扩盒内}} |1-U_p|^2,
 \qquad g_i={\bf1}_{a_{A(i)}\le a},\qquad
 \chi_A=\chi(a_A/a).
 \tag{TT3}
\]
\(A(i)\) 按正边起点，\(a>0\) 充分小且先于 \(c_0\) 固定。\(0\le\chi\le1\) 光滑，至一为一，自二起为零。由 [SH34](../physical-shell169/SHELL.md)，任意 \(l\) 个外扩面集互不相交的小盒同时有 \(a_A>a/2\) 的概率至多
\(\exp(-a\beta l/8+C r^4l)\le e^{-c\beta l}\)。选 \(c_0\) 后即得此界。\(|D\chi_A|^2\le C/\beta\) 逐场成立，由 \(|D a_A|^2\le C a_A/\beta\) 和面度数有限可见。

在 \(A\) 取空间截断 \(\xi_A\)，于本盒为一，在外扩 \(r\) 之外为零，单步变化至多 \(C/r\)。另取 \(\xi_A^+\) 在外扩 \(2r\) 上为一，外扩 \(3r\) 外为零，有相同上端。以下 \(P_A\) 或 \(P_A^+\) 是逐行乘 \(\chi_A\xi_A\) 或 \(\chi_A\xi_A^+\)。各支撑、各邻层均有固定重叠。空间截断与配置截断分开，后者对整块行使用同一因子。

## 2　一个槽先付 \(r^{-2}\)

若空间向量 \(v\) 支撑于外扩 \(3r\)，且 \(a_A\le 2a\)，则逐场
\[
 |(v,E v)|\le C\sqrt a\,\|v\|_{\ell^4}^2
       \le C'\sqrt a\sum_\nu |B_\nu v|^2 .
 \tag{TT4}
\]
第一步用 RT115 和固定邻域的 Hölder。第二步延零至整格，对模长用 [PF54](../physical-force163/README.md)，色搬运正交。可按每个附加指标分别用该式再求和。选 \(a\) 使右端系数至多 \(1/4\)。

对任一 \(P=P_A^+\)，\(p_i\) 是其对角元。乘积法则与矩阵对称性给
\[
 \begin{split}
 \langle Pu,H_1 Pu\rangle
 ={}&\langle P^2 u,H_1u\rangle
    +\mathbb E\sum_i|D p_i|^2|u_i|^2\\
    &-\tfrac12\mathbb E\sum_{i,j}
              (p_i-p_j)^2\langle u_i,M_{ij}u_j\rangle .
 \end{split}                                                      \tag{TT5}
\]
\(M\) 只连有限邻边。\(G^*u=0\) 逐场，故 \(G^*P u\) 可先在每顶点减去以该点为基点的同一乘子，只余 \(C/r\) 的空间差。对所有 \(A\) 求和，TT4、5 及 TT1 于是给
\[
 \sum_A\big(\|D(P_A^+u)\|^2+
                    \sum_\nu\|B_\nu P_A^+u\|^2\big)
 \le C(\beta^{-3/4}+\beta^{-1}+r^{-2}),\qquad
 \sum_A\|P_A^+ H\|^2\le C r^{-2}.
 \tag{TT6}
\]
最后一步再扣 \(D P_A^+\)。矩阵 \(H\) 对称，相同界也适用于列。加宽的截断为下一次分部预留一层。

## 3　两个槽再付一次 \(r^{-2}\)

由 [OD10](../physical-order166/README.md) 取 \(P_a=I\)，再乘 \(\beta^{-1/2}\)，得
\[
 D H_1u=D^*D H + M H + H M + Z(u)+J(u,H),\quad
 Z(u)_{\bullet j}=(D_j M)u,\quad
 \|J(u,H)\|\le C/\beta .
 \tag{TT7}
\]
确实曲率项至多 \(C\|H\|/\beta\)，漂移项至多
\(C\beta^{-1}\|(|f_e|\,|u_e|)_e\|\)，后者括号由 [SH12](../physical-shell169/DUAL.md) 和 \(\|u\|+\|H\|\le C\) 控制。\(Z\) 的两指标在固定邻域内，\(\|Z\|\le C/\sqrt\beta\)。因 \(u\) 是精确梯度，RT116 给
\(\|HG\|+\|G^*H\|\le C/\sqrt\beta\)。这里一个槽是配置微分的**方向**，不能只用 \(G^*u=0\)。

写 \(T_{AC}=P_A H P_C\)。记
\[
 \mathcal E=\sum_{A,C,\nu}
       (\|B_\nu T_{AC}\|^2+\|B_\nu T_{AC}^\top\|^2).
\]
在 TT7 与 \(P_A^2 H P_C^2\) 配对，求和。TT5 的粗 Laplace 部分作用在整张张量，对 \(M\) 用其两槽版本。按 TT4 吸收两边的 \(E\) 后逐项如下。

* 乘子 \(p_i p'_j\) 的配置导数平方和至多 \(C/\beta\)，故新增项至多 \(C\|H\|^2/\beta\)。\(D T_{AC}\) 的范数平方非负可略。
* 以行槽为例，矩阵乘子差为 \((p_i-p_k)p'_j\)，平方由 \(C r^{-2}\chi_A^2(p'_j)^2\) 控制，\(i,k\) 在 \(\xi_A^+=1\) 内。用 TT6 合计至多 \(C r^{-4}\)。点规余项 \(G^*T_{AC}\) 在顶点减同一乘子，差的平方也至多 \(C r^{-4}\)，剩下 \(G^*H\) 的平方至多 \(C/\beta\)。列槽相同。这里若只用全局 \(\|H\|\le C\)，会漏一份 \(r^{-2}\)。
* \(D H_1u,J\) 用 TT1、6、7 及有限重叠，付 \(C(\beta^{-3/4}+\beta^{-1})r^{-1}\)。
* \(Z\) 只在 \(d(i,j)\le C_1\) 上出现。固定列，对 \(T_{AC}\) 该列用四维标量 Sobolev，并在半径 \(s\) 内用计数 Cauchy，得
\[
 \sum_{A,C}\mathbb E\sum_{d(i,j)\le s}|(T_{AC})_{ij}|^2
              \le C (1+s)^2\mathcal E .                          \tag{TT8}
\]
因而 \(Z\) 项用 \(s=C_1\) 后至多 \(C\beta^{-1/2}\sqrt{\mathcal E}\)。它与遍及全格的任意小系数矩阵不同。

于是 \(\mathcal E\le C(\beta^{-1}+r^{-4})\le C'/\beta\)。任意一对好边，在各自所属小盒的乘子上都等于一。TT8 和 TT6 就给 TT2。全段未要求把截断向量当成水平或精确梯度。
