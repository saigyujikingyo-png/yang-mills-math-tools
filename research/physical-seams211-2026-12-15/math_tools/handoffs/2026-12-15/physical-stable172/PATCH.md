# 只在坏盒里继续拼接

NV24–30。承 [NV22–23](BOARD.md)。本页的关键是同时控制递推系数和尺度比。常数 \(C\) 均不依赖尺度比，允许依赖它的写成 \(C_R\)。\(R\) 在本页专指选定的整数尺度比。

## 1　一个确定性局部不等式

对任意 \(8\le d\le r=\lceil\sqrt\beta\rceil\)，各轴取 \(n=\lceil4L/d\rceil\) 个帽心 \(s_i=\lfloor iL/n\rfloor\)，下标循环。各中心左移 \(\lfloor d/2\rfloor\) 作闭块起点，四轴作积得 \(\mathscr Q_d\)。各轴间距在 \(d/8\) 与 \(\lceil d/4\rceil\) 之间，故 NV22 可用。取一维分段线性帽的乘积，再逐点归一到平方和一，记为 \(\chi_P\)。每点非零帽数有绝对上端，逐边差至多 \(C/d\)，帽的非零点连同邻边都在对应的宽 \(d\) 闭块内。

给任意顶点集 \(Q\)，记 \(\mathscr N_d(Q)\) 为与 \(Q\) 相交的上述闭块。则对每个场
\[
 \mathcal K(Q)\le C\beta^{3/2}|E_+(Q)|d^{-3}
                +C\sum_{P\in\mathscr N_d(Q)}\mathcal K(P).
 \tag{NV24}
\]
取 \(P\) 内达到最小值的点规 \(p_{P,x}\)，给各帽独立的四维标准高斯四元数 \(\xi_P\)，置
\[
 Z_x=\sum_P\chi_P(x)p_{P,x}^{-1}\xi_P,\qquad
 g_x=Z_x/|Z_x|,\qquad W_{xy}=Z_x-U_{xy}Z_y .
\]
在 \(Q\) 内以 \(g_x^{-1}\) 为试验点规，零点取任意值。左右乘单位四元数均为正交变换，\(Z_x\) 为标准高斯。每边写 \(W_{xy}=A Z_x+W_0\)，\(W_0\) 与 \(Z_x\) 独立，则 \(\|A\|_{\rm HS}^2+E|W_0|^2=E|W_{xy}|^2\)。由归一化弦距不超过 \(2|W_{xy}|/|Z_x|\)，以及 \(E|Z_x|^{-3}<\infty\)，
\[
 E|g_x-U_{xy}g_y|^3
 \le C(E|W_{xy}|^2)^{3/2}
 \le C\left(d^{-3}+\sum_{P\ {\rm 邻}\ xy}
                      |1-p_{P,x}U_{xy}p_{P,y}^{-1}|^3\right).
 \tag{NV25}
\]
末步只用独立高斯、帽的逐边差及有界重叠。按 \(Q\) 内边求和，得到 NV24。最小值不超过该期望，因而无需选择随场变化的高斯实现。此法即 [BT36](../physical-bath171/AREA.md) 取另一份为平坦场所得的确定性工具。对开盒内的帽也成立，沿各轴在两个端点各放一帽，其间近等分，支撑截到盒内，边界处按同一平方和归一。

## 2　合格子盒的费用

对 [NV22](BOARD.md) 前表中任一合格 \(d\) 盒有
\[
 \begin{array}{ll}
 \mathcal K(Q)\le A_0d^4, &D_*\le d\le r,\\[2pt]
 \mathcal K(Q)\le C d^4\big(b^{90}+\beta^{3/2}/D_j^3\big),
                  &D_j\le d<D_{j+1},\\[2pt]
 \mathcal K(Q)\le C d^7 b^{15}, &8\le d<D_1 .
 \end{array} \tag{NV26}
\]
第一行是定义。第二行按宽 \(D_j\) 取盒内帽，帽心之间近等分为约 \(D_j/4\)，每只帽支撑及内邻边补到盒内宽 \(D_j\) 的闭立方。即使两处截边的补盒有重合，任一位置也只在固定数目盒内。各帽上可直接用误差 \(h\) 的点规。由 NV25 及 \(\beta^{3/2}h^3=b^{90}\) 得第二行。第三行在盒内从角点取轴次序树规，每根边扫 \(O(d)\) 张面，边距至多 \(C d\epsilon b^5\)。

统一的上端为
\[
       \mathcal K(Q)\le C\beta^{3/2}\sqrt{rd}
                           \qquad(Q\text{ 合格}). \tag{NV27}
\]
第一行用 \(d^3\le C\beta^{3/2}\)。第二行有 \(d\le32\sqrt\beta b^{-K_0}\)，故 \(d^3 b^{90}\le C\beta^{3/2}\)。又 \(d/D_j\le b^3\)，所以 \(\beta^{3/2} d^4/D_j^3\le\beta^{3/2}d b^9\)，由 \(b^9\le C\sqrt{r/d}\) 收入上端。第三行用 \(d\le32\beta^{6/25} b^{3-K_0}\) 得 \(d^6 b^{15}\le C\beta^{36/25}\le C\beta^{3/2}\)。\(r\) 档仍用 NV26 第一行的固定常数。

## 3　先固定重复次数，再定尺度比

取整数 \(R\ge2\)，\(d_0=r\)，只要 \(d_i\ge8R\)，令 \(d_{i+1}=\lfloor d_i/R\rfloor\)，停在 \(8\le d_m<8R\)。相邻比在 \([R,2R]\)。每一级独立放上述全格网，记
\[
 N_i=\#\{Q\in\mathscr Q_{d_i}:Q\text{ 坏}\},\qquad
 T_i=\sum_{Q\in\mathscr Q_{d_i}:\ Q\text{ 坏}}\mathcal K(Q).
\]
先对整个原圆用 NV24，合格顶层盒的总费用由 NV26 第一行直接控制，\(r^3\ge\beta^{3/2}\)。对每只坏父盒再用 NV24 取下一层，得到绝对常数 \(A\ge1\) 使
\[
 \begin{split}
 \mathcal K(U)&\le A V+A T_0,\\
 T_i&\le C_R\beta^{3/2}\sqrt{r d_i}\,N_i+A T_{i+1}\qquad(i<m),\\
 T_m&\le C_R\beta^{3/2}\sqrt{r d_m}\,N_m .
 \end{split} \tag{NV28}
\]
具体地，首项的帽差每父盒至多 \(C\beta^{3/2}d_i^4/d_{i+1}^3\le C_R\beta^{3/2}d_i\)。与它相交的子盒数至多 \(C R^4\)，故合格子盒用 NV27 可以付 \(C_R\) 的系数。反过来，任一**坏子盒**每轴所能碰到的父盒起点在长度至多 \(d_i+d_{i+1}\) 的弧内，起点间距至少 \(d_i/8\)，所以父盒数至多 \(17^4\)，与 \(R\) 无关。这才得到 \(A T_{i+1}\)。末级逐边弦长按二支付，\(d_m<8R\) 足够。没有要求子盒嵌套在某个唯一父盒中。

现在固定 \(R\ge4A^2\)。因 \(d_i\le r R^{-i}\)，递推给出
\[
 \boxed{\quad\mathcal K(U)
 \le C V+C\beta^2\sum_{i=0}^{m}2^{-i}N_i.\quad} \tag{NV29}
\]
确实 \(A^i\sqrt{d_i/r}\le2^{-i}\)，且 \(\beta^{3/2}r\le2\beta^2\)（\(\beta\ge1\)）。所有常数至此固定。这里先将整个坏父盒的代价保留到下一级，在每个尺度只新增拼接项与已合格子盒项。若把首个坏工作盒的全部 \(O(\beta^{12})\) 个点直接按弦距二支付，无法得到这个熵半径。

由 [NV23](BOARD.md)，每层 \(n_i\le C V/d_i^4\le C V\)，在任意 \(\nu\) 上
\[
 E_\nu\mathcal K
 \le C V + C\,\frac{\beta^2}{b^{10}}
       \left[D(\nu\Vert\rho)+V e^{-c b^{10}}\right].
 \tag{NV30}
\]
末项可吸入 \(CV\)，得到 [NV2–4](README.md)。在同一倾斜律上逐层使用一次 KL 后乘以可和的权，没有对层与层的条件独立性作假设。等价地，对 NV29 的指数用权 \(2^{-i-1}\) 加余下权的凸性即可由各层指数矩直接得到 NV3。
