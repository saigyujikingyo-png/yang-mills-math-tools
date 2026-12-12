# 全部 Schur 枢轴的乘积和生成树因子

下面的矩阵都是有向实一链上的矩阵。用[有限支撑的原场试验](TRIAL.md)连接它们与真实读数。固定 \(b\ge2\)，\(\lambda(k)=4\sum_{\nu=1}^3\sin^2(k_\nu/2)\)，空间 Fourier 频点在三维环面上，积分以概率体积归一。

## 1　正则化后统一局域化

在 (1) 的时空窗口内，先不固定树，在所有可动方向上记
\[
          H_\epsilon=d_1^*d_1+\epsilon I,\qquad 0<\epsilon<1/4.
\]
时间端片的空间边为零，紧贴端片的时间边可动。先消去中央空间边之外的所有变量，得 \(S_\epsilon\)，再取给定树外的主子阵 \(S_{\epsilon,\mathcal C}\)，\(\mathcal C\) 是 \(M=2V+1\) 根弦。对于读到第 \(i\) 根前的历史，令 \(R_i^\epsilon\) 为最小能量，约束与 (1) 相同。等价地，逆读序作 Schur 消元，有
\[
       \epsilon\le R_i^\epsilon\le 21/4+2\epsilon,\qquad
       \prod_{i=1}^{M} R_i^\epsilon=\det S_{\epsilon,\mathcal C}.   \tag{5}
\]
上端取中央当前边为 1，在两个电面各自的另三根边放 \(1/8\)，符号都取抵消当前边。这六根互相只在各自目标面发生配对，时间周期至少四。故 \(4+2[(5/8)^2+15/64]=21/4\)，正则化代价 \(1+6/64<2\) 倍 \(\epsilon\)。对其它空间弦不作任何改动。

固定 \(\epsilon\)。对任意在先弦集，固定坐标后的自由主块 \(H_{FF}\) 都在 \([\epsilon,25]\) 内，因为每根键邻六面，每面四边。精确最小向量的自由分量为 \(-H_{FF}^{-1}H_{Fi}\)。用
\[
            \frac1{25}\sum_{j=0}^{n-1}(I-H_{FF}/25)^j
\]
替代逆，能量误差至多 \(25(25/\epsilon)^2(1-\epsilon/25)^{2n}\)，支撑在距当前边至多 \(n\) 次共面的范围内。先固定 \(n=n(\epsilon)\) 使误差小于 \(\epsilon\)，再用 (1) 和 (3)。当 \(L,\beta\) 足够大，**对所有弦同时**有
\[
         N_i\ge d/(7\beta),\qquad
           1-\sigma_i/N_i\ge 1-(R_i^\epsilon+3\epsilon)/6 .         \tag{6}
\]
这里 \(n\) 和局部常数可依赖 \(\epsilon,b\)，(6) 仅在充分小的固定 \(\epsilon\) 下使用。若需让 (6) 的加性误差对数也消失，可改取局域化能量误差 \(\epsilon^2\)，并将 (1)、(3) 的误差压到同级，于是右式中的 \(3\epsilon\) 换成 \(3\epsilon^2\)。下文采用这一选择。

## 2　中央空间矩阵的符号

在时间 \(t\) 处写空间向量 \(A_t\)、跨片标量 \(a_t\)。每一频率的梯度向量 \(D_\nu=e^{ik_\nu}-1\)。曲率能量为
\[
 \sum_{|t|<b}\big(\lambda\|A_t\|^2-|D^*A_t|^2\big)
       +\sum_{-b\le t<b}\|A_{t+1}-A_t-Da_t\|^2 ,                   \tag{7}
\]
令 \(A_{-b}=A_b=0\)。加上所有变量的 \(\epsilon\) 质量。对垂直于 \(D\) 的分量只剩标量三对角问题，中央 Schur 枢轴为
\[
 q_b(\lambda+\epsilon),\qquad
 q_b(\lambda)=2\sinh\theta\,\coth(b\theta),\quad
                    \cosh\theta=1+\lambda/2,\quad q_b(0)=2/b .
\]
确实两侧解为 \(\sinh((b-|t|)\theta)/\sinh(b\theta)\) 乘中央值，代回中央行即得。零频取三个横向。非零频的纵向 \(D\) 可令其余片 \(A_t\) 全零并优化相邻两个 \(a_t\)，该方向枢轴至多 \(\epsilon+2\epsilon/(\lambda+\epsilon)\)。当 \(\epsilon=0\) 时纵向能量为零。

令 \(B\) 为从整数格点 0-链到空间正边的梯度矩阵，删去任一顶点对应的列。\(P\) 是 \(\ker B^*\) 的正交投影。于是极限矩阵
\(S_0=q_b(\lambda)P\)，按 Fourier 块理解。其在值域上的维数恰是 \(M\)。以下正则化处理说明为何不能在树规中直接丢掉全部小特征值。

## 3　生成树的确切位置

令 \(B_{\mathcal T}\) 为限制到树边的方阵。沿叶消去可知其行列式为 \(\pm1\)。于是
\[
 \begin{split}
 \det P_{\mathcal C,\mathcal C}
   &=\det(I-B_\mathcal C(B^*B)^{-1}B_\mathcal C^*)
      =\frac{\det(B_\mathcal T^* B_\mathcal T)}{\det(B^* B)}
      =\frac{V}{\prod_{k\ne0}\lambda(k)},\\
 \det S_{0,\mathcal C}
   &=\frac{V\,q_b(0)^3\prod_{k\ne0}q_b(\lambda(k))^2}
                     {\prod_{k\ne0}\lambda(k)} .                     \tag{8}
 \end{split}
\]
第一行最后一步可将完整 Laplace 矩阵按余子式展开，一次项是所有 \(V\) 个相同余子式之和；平移不变性使它们相同。第二行在 \(P\) 的值域取等距坐标，约束到弦的矩阵为方阵，行列式平方恰是第一行。因而每个树的乘积完全相同。少除一个空间生成树数会改变最终常数。

对任意 \(\epsilon>0\)，\(S_\epsilon\succeq S_0\)。固定 \(b\)，在 \(\lambda\ge\sqrt\epsilon\) 及零频，增量至多 \(C_b\sqrt\epsilon I\)。在其余频点另加至多 \(3\) 倍的低频投影，秩至多 \(C(1+V\epsilon^{3/4})\)，由 \(\sin(x/2)\ge x/\pi\)（\(0\le x\le\pi\)）得到。压缩到弦后秩不增。先给 \(S_{0,\mathcal C}\) 加全秩 \(C_b\sqrt\epsilon I\)，再给低秩那项，后者使每条弦平均对数行列式至多增加
\[
           C_b(V^{-1}+\epsilon^{3/4})\log(1+C_b/\sqrt\epsilon).
\]

为控制全秩那项，注意 \(S_{0,\mathcal C}\succeq(2/b)P_{\mathcal C,\mathcal C}\)。
\(P_{\mathcal C,\mathcal C}\) 的谱由 \(M-V+1\) 份 1 及下面商的 \(V-1\) 个广义特征值组成
\[
      \frac{\sum_{\mathcal T}|u_y-u_x|^2}
           {\sum_{\rm 全空间边}|u_y-u_x|^2},\qquad u\pmod{\rm 常数}.
\]
这由 \(I-AA^*,I-A^*A\) 的非平凡谱相同得到。分母在均值零的子空间上至多 \(12\|u\|^2\)。分子是任意生成树的能量。沿树作一次从根出发又返回的深度优先步行，每根边读两次，把顶点函数拉到 \(2V-1\) 个点的路径上。能量变成两倍，平方范数不减。对**未删常数**的低特征子空间用最小最大原理，故原树从 0 开始编号的第 \(j\) 个本征值至少为
\[
 \frac12\,4\sin^2\frac{\pi j}{2(2V-1)}
                     \ge\frac{j^2}{2V^2},\qquad 1\le j\le V-1 .
\]
由此全秩增量的每条弦平均对数费用至多
\(C_b\sqrt\epsilon+C_b\int_0^1\log(1+C_b\sqrt\epsilon/x^2)\,dx=O_b(\epsilon^{1/4})\)。
积分可换元后在零处分离对数、在无穷用 \(1/x^2\) 支配。估计对最差的树与读序也一致。

综合以上比较，先让 \(L\to\infty\) 再让 \(\epsilon\downarrow0\)，得
\[
 \lim_{\epsilon\downarrow0}\limsup_{L\to\infty}\sup_{\rm 树,序}
 \left|\frac1M\sum_i\log(R_i^\epsilon+3\epsilon^2)
       -\int\log\frac{q_b(\lambda)}{\sqrt\lambda}\,
                  \frac{d^3 k}{(2\pi)^3}\right|=0 .                 \tag{9}
\]
\(3\epsilon^2\) 相对每个枢轴至多 \(3\epsilon\)。由 (8) 到积分，唯一奇点是原点的 \(\log\lambda\)，可在半径 \(s\) 内按二进壳求和，以 \(C s^3(1+|\log s|)\) 控制去掉零点后的离散和及积分。故即使树随 \(L\) 最坏选择，也不需要交换一个非一致的格距极限。
