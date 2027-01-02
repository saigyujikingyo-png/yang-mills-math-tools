# LY · 正交增量分层与不同尺度的重叠

**PROVED-DRAFT。** [FR3](FAR.md) 即使在不同尺度的主方向互相正交时也会把方差比例相加。改为一套嵌套的真条件期望。只要求分层增量的方向重叠受控，大方向可另外按时间边界的增益计费。下述给出另一充分条件。尚未证明真实弱耦合满足它。

## LY1 · 用同一场把累计壳增益变成增量

参照 [Biskup 的区域 Markov 分解](https://www.math.ucla.edu/~biskup/PDFs/papers/PIMS-notes-4-Oren.pdf#page=34) 的分区思路。此处没有高斯独立增量。固定 [FL1](FLOW.md) 中 d，两端较近的边界 V 留在原律内。按 FR1 的时间树定规，在 V 之间只保留 $2d$ 个内部时间层的空间键。给定 z,V 后，内层与其余弧独立。外层标架固定方式不改变内层的条件律。

在空间按半开二进盒递归分裂，周期回绕处始终保留分割面，根盒按实际 L 截断。对分区的每个盒，留下其空间低端三张坐标面上的所有基点键作墙，厚度为一，在全部内部时间层一起留下。相邻盒的高端外第一层正是另一盒的低端。任意同层分割墙包含上一级的全部墙。截到固定最细边长 $r_0$，向上合并，最后再移去根盒低端墙。单点宽的截短盒可没有内部。按 FR1 每个因子的基点各轴相差至多一，给墙和 V 后，不同内部条件独立。不能用重叠盒或每一层独立重抽边界替代这一构造。

记 $\mathcal H_0$ 含 V 和全部内层键，$\mathcal H_1$ 只含 V 和最细墙，再往后逐次去掉墙直到 $\mathcal H_J=\sigma(V)$，所有条件再给定 z。定义
$$
 D_j=t\operatorname{Cov}(E[Y|z,\mathcal H_j]|z),\quad
 P_j=D_{j-1}-D_j\ (1\le j\le J),\quad P_{J+1}=D_J.
$$
则
$$
 S=t C=\sum_j P_j,\qquad P_j\succeq0,\qquad 0\preceq R\preceq D_J .
$$
R 是 FR6 的真实远端增益。每个非末增量是相邻两个条件均值之差的二阶矩乘 t。在第 j 层条件下，细一层新增给出的内部变量分属不同粗盒，条件独立，细条件均值也只读取本盒内部及已知墙。故 $P_j$ 在第 j 层粗盒上分块对角，墙上的行列为零。最后移除根墙是一个整盒，另有末项 $D_J$。这些等式先对给定 z 的真实条件律积分，未把后验协方差的两个随机实现直接相减。

## LY2 · 不按尺度数付费

对每个 j 作 z 可测分割 $P_j=B_j+E_j,\ B_j,E_j\succeq0$，例如本征值上截。受 [Cotlar–Stein 差尺度估计](https://terrytao.wordpress.com/2011/05/25/the-cotlar-stein-lemma/) 启发，定义非负对称矩阵 $G_{ij}=\|\sqrt{B_i}\sqrt{B_j}\|_{\rm op}$。沿列堆叠平方根得到 $U x=(\sqrt{B_i}x)_i$。$UU^*$ 的块范数恰为 G，故
$$
 \Big\|\sum_j B_j\Big\|_{\rm op}=\|U^*U\|_{\rm op}\le\|G\|_{\rm op}
 \le\max_i\sum_j G_{ij}.
$$
如果 $G_{ij}\le a\rho^{|i-j|}$，$0<\rho<1$，则只付 $a(1+\rho)/(1-\rho)$，即使每一尺度的范数都是 a 也可以使用。对任意固定 $K\ge0$，
$$
 \operatorname{Tr}SR\le K\operatorname{Tr}R+W_L,\quad
 W_L=(\|G\|_{\rm op}-K)_+\operatorname{Tr}D_J+\sum_j\operatorname{Tr}(E_j D_J).
$$
于是
$$
 \sup_{[c\beta,\beta]}\beta m g(t)
 \le ((1+1/h)/c)^{2K}
 \left[4h\Delta+2\int_c^{1+1/h}E W_L\,dv/v^2\right].
$$
证明同 FR6。没有固定比例小于一的吸收条件。不能只检验非末增量，特别 $D_J$ 必须作为最后一个尺度保留。若把某个方向的能量在许多尺度重复计入，G 检验会发现重叠。

**可选择先付近场。** 可把 $P_1$ 完全从 G 与余项中拿出。其分块每根键最多有 $3r_0^3$ 个邻居，且 $P_1\preceq S$，故 [LT1](LOCALTEST.md) 的近场估计可原样用于 $P_1$，邻接改为同一细盒。直接积分负导数，用 $K\int E\operatorname{Tr}R\,dv/v^2\le K(R_h+4\Delta)/c$，另加近场及只含 $j\ge2$ 的余项，各带因子 2。由此不必先假定最细增量已满足固定阈值的谱界。

**限制与反查。** 不同尺度在随机变量空间中条件正交，不意味着 $G_{ij}=0$。同一输出方向可以由独立隐变量逐层解释。只看每一层的范数而丢弃重叠会在完全同向时漏掉层数。这里的分割和阈值可先制定，再用各尺度成对的矩阵向量乘法或定向迹检查。

[layers.py](layers.py) 验周期墙、有限局部场上的增量分解以及同向与分向对照。
