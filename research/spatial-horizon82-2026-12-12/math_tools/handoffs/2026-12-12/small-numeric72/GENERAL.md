# 任意无李代数中心紧群的显式隙

这个下端牺牲数值精度，只使用两个正负部和一次中点积分。设 \(\mathfrak g\) 为非零紧 Lie 代数，中心为零，取任意 Ad 不变实内积。记 \(d=\dim\mathfrak g,\ N=3d\)，
\[
 \Gamma=\max_{|v|=1}\|\operatorname{ad}v\|_{\rm HS},\quad
 \gamma=\min_{|v|=1}\|\operatorname{ad}v\|_{\rm HS},\quad
 \nu=\min_{|v|=1}\operatorname{tr}|\operatorname{ad}v| .
\]
算子 \(H=-\frac12\Delta+\frac12\sum_{i<j}|[x_i,x_j]|^2\) 作用于完整的 \(L^2(\mathfrak g^3)\)。令
\[
 s=1+9d/8,\qquad R=2s\Gamma/\nu,\qquad
 A=(R+1)^2/2+8s/3+R^2/6+5/36+N/60.
\]
则第一谱隙满足
\[
 \boxed{\quad
 \Delta(H)\ \ge\ \Gamma^{2/3}\,\frac{e^{-2A}}{512(8\pi N s)^{N/2}}
 \ \ge\ \Gamma^{2/3}\exp[-8s^2(\Gamma/\gamma)^2].\quad}              \tag{G1}
\]
同一界适用于包含真空的任意闭约化子空间，例如同时 Ad 不变空间。这里没有预设低态的重数或角动量。定量上 \(SU(2)\) 应优先用 [MOMENTS](MOMENTS.md)。

## 1　离井与同能量的两个非负波

置 \(y=\Gamma^{1/3}x\)，李括号缩为原来的 \(1/\Gamma\)。原 \(H\) 酉等价于 \(\Gamma^{2/3}\) 乘新算子。下文仍记新算子为 \(H\)，新势为 \(Q\)，有
\[
 Q(y)\le |y|^4/6,\qquad \Delta Q(y)\le2|y|^2,\qquad
 \Delta^2Q\le4N.                                                     \tag{G2}
\]
第一式用算子范数不超过 Hilbert–Schmidt 范数以及
\(\sum_{i<j}|y_i|^2|y_j|^2\le |y|^4/3\)。第二式由
\(\Delta Q=2\sum_i \|\operatorname{ad}_{\rm new}y_i\|_{\rm HS}^2\)，再微分给第三式。

有线性下界及高斯上界
\[
 H\succeq \frac{3\nu}{4\Gamma}|y|,\qquad E_0\le9d/8.                  \tag{G3}
\]
确实，随机正交旋转三列得到 \(X,Y,Z\)，保留 \(Y,Z\) 两个动能及含 \(X\) 的两个势，每项平均保留 \(2/3\)。固定 \(X\)，两个剩余谐振子的总底至少为
\(\operatorname{tr}|\operatorname{ad}_{\rm new}X|\)。若原三列的 Gram 矩阵特征值为 \(\lambda_i\)，则由平方根凹性及 \(\mathbb E_{u\in S^2}|u_1|=1/2\) 得
\(\mathbb E |X|=\mathbb E(\sum \lambda_i u_i^2)^{1/2}\ge |y|/2\)。上界用 \(e^{-|y|^2/2}\)，动能为 \(3d/4\)，势能至多 \(3d/8\)。

由 (G3) 与局部紧性有紧预解，基态严格正且简单，见 [small-valley71](../small-valley71/SPECTRUM.md)。若 \(E_1>s\)，缩放后的隙大于 1，已足够。否则取第一激发的实本征波，对正部和负部分别归一得 \(u,v\)。二者正交且各自的型均值均为 \(E_1\)，因为局部梯度的正负部交叉项为零。这里先在全空间估计，故无需正负部分别属于预定表示。

## 2　两端测试集和自由热流

令 \(K=\{|y|\le R,\ Q(y)\le8s\}\)。由 (G3) 和势能上界 \(E_1\)，对 \(w=u,v\) 有
\[
 \|1_{K^c}w\|^2\le 2/3+1/8=19/24 .
\]
自由热流 \(P_t=e^{t\Delta/2}\) 取 \(\tau=1/(16s)\)。因动能至多 \(s\)，
\[
 \|P_{\tau/2}(1_K w)\|\ge\sqrt{15/16}-\sqrt{19/24}>1/16 .
\]
这里用 \(\langle w,P_\tau w\rangle\ge1-\tau s\)。自由核至多 \((2\pi\tau)^{-N/2}\)，故
\[
 \int_K w\ge (2\pi\tau)^{N/4}/16 .                                   \tag{G4}
\]
同时控制 \(Q\) 避免了核下端中 \(R^4\) 的代价。

## 3　中间经过单位球的真热流

对 \(x\in K,\ |z|\le1\)，真热流一个单位时间的核可以在非负双线性型意义下用常数
\[
 k=(2\pi)^{-N/2}e^{-A}                                                \tag{G5}
\]
从下方估计。证明用有限乘积 \((P_{1/m}e^{-Q/m})^m\)。两个端点给定时，各中间点边缘为均值
\(b=(1-t)x+t z\)、协方差 \(t(1-t)I\) 的 Gaussian，其中 \(t=j/m\)。这是自由核配方。对乘积中的指数用 Jensen，取均值后求和，极限为时间积分。均值项连续且在所考察紧集上一致。由 Gaussian 四次矩及 (G2)，令 \(a=t(1-t)\)，
\[
 \mathbb E Q(b+\sqrt a\,\xi)
     =Q(b)+\tfrac a2\Delta Q(b)+\tfrac{a^2}8\Delta^2 Q
     \le Q(b)+a|b|^2+Na^2/2 .
\]
记 \(B(x)=([x_i,x_j]_{\rm new})_{i<j}\)。展开 \(B(b)\) 为
\(B(x),\ ([x_i,z_j]_{\rm new}+[z_i,x_j]_{\rm new})_{i<j}/2,\ B(z)\) 的凸组合，权为 \((1-t)^2,\,2t(1-t),\,t^2\)。中间向量的模方至多 \(R^2/2\)，故
\[
 \int_0^1 Q(b)\,dt\le 8s/3+R^2/12+1/18,\qquad
 \int_0^1 a|b|^2\,dt\le(R^2+1)/12 .
\]
最后一项积分为 \(N/60\)。加上端点代价 \(|x-z|^2/2\le(R+1)^2/2\) 即得 \(A\)。

为说明传到真热流没有数值近似，取任一归一本征函数 \(\phi\)，由 [AGMON](../small-valley71/AGMON.md) 的指数矩和本征方程，\(\phi\) 同时属于 \(\Delta\) 和 \(Q\) 的算子域。因此 \(\|(P_h e^{-hQ}-e^{-hH})\phi\|=o(h)\)。逐项望远镜、收缩性以及 \(e^{-jhH}\phi\) 只是 \(\phi\) 的标量倍，给出乘积在每个本征函数上强收敛。用本征基稠密性即得全空间强收敛，保正和 (G5) 的弱积分不等式一并通过。

在单位球内取立方体 \([-1/\sqrt N,1/\sqrt N]^N\)，对其中几乎每个 \(z\) 有
\((e^{-H}w)(z)\ge k\int_K w\)。于是
\[
 \langle u,e^{-2H}v\rangle
 \ \ge\ (2/\sqrt N)^N k^2 (2\pi\tau)^{N/2}/256
 \ =\ \frac{e^{-2A}}{256(8\pi N s)^{N/2}}.                            \tag{G6}
\]
取 \((u+v)/\sqrt2\) 的热流商，两个对角项分别由谱 Jensen 下界 \(e^{-2E_1}\)。所以
\(2(E_1-E_0)\ge e^{-2E_0}-e^{-2E_1}\ge\langle u,e^{-2H}v\rangle\)。恢复原归一，得到 (G1) 第一个下端。

## 4　常数和 \(SU(n)\) 的改进

实反对称矩阵的非零奇异值成对，故 \(\nu\ge\sqrt2\gamma\)。记 \(c=\Gamma/\gamma\ge1\)，则 \(R\le\sqrt2\,s c\)。非零无中心紧李代数 \(d\ge3\)，故 \(s\ge35/8,\ N\le8s/3\)。有
\(\log(8\pi Ns)\le 2s\)，可由 \(8\pi Ns\le 86s^2\) 在 \(s=35/8\) 检验后用导数。又 \(\log512<7\)。故 (G1) 第一项分母与指数的总对数代价至多
\[
 \frac{16}3s^2c^2+
 \left(3+\frac{16}3+\frac4{45}\right)sc + 7+\frac{23}{18}
 <8s^2c^2.
\]
这证明第二式。

对 \(\mathfrak{su}(n)\) 还可精确取 \(\nu=\sqrt{2(n-1)}\,\Gamma\)。若 \(v\) 的有序特征值为 \(\mathrm i\lambda_i\)，令
\(w=(\lambda_j-\lambda_i)_{i<j}\)，则
\(\operatorname{tr}|\operatorname{ad}v|=2\|w\|_1,\ \|\operatorname{ad}v\|_{\rm HS}=\sqrt2\|w\|_2\)。按相邻特征值的非负差将 \(w\) 展为阶梯向量的非负组合，每个阶梯向量有 \(k(n-k)\ge n-1\) 个单位分量。用一范数的可加性和二范数的三角不等式得 \(\|w\|_1\ge\sqrt{n-1}\|w\|_2\)。取一个单特征值和一个重数 \(n-1\) 的特征值即达等号。简单性使单位球上的 Hilbert–Schmidt 范数恒定。于是 (G1) 第一式中 \(R=\sqrt{2/(n-1)}\,s\)，总对数费用是 \(O(n^3)\)。该结论仍只是约化标量模型的定量保证。
