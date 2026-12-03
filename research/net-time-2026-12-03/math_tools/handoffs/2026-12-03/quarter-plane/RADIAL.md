# 逐个标量壳的精确快度展开

把 [PROJECTION](PROJECTION.md) 的 6.6% 提高到 **10.38%**。每张表固定同一种 Z，取任意正时间位置，允许任意复数相消。下述推导用的三维双曲壳径向计算也可对照[双曲空间球函数的积分表示](https://arxiv.org/pdf/2502.20739#page=5)。这里直接推导所需的卷积，不借用任何双曲空间动力学假设。

## 1　沿两个横向动量重新分层

在 [SHELL](SHELL.md) 的每个固定 s 壳上固定 \(M=\sqrt{s+p_y^2+p_z^2}\)。横向极坐标积分为常数乘 \(M\,dM\) 乘方位平均权 \(W_s(M)\)。在 \(M\ge\sqrt s\) 上该权随 M 不减，因为每个纵向二次项的变量是 \((M^2-s)\cos^2\varphi\)，系数非负。阈值以下补零，把阈值跃迁计入。故
\[
 W_s(M)=\int_{[0,M]}dW_s(m).
\]
任一径向时间方向 \(g(E)=\sum c_j e^{-r_j E}\) 的快度 Fourier 能量、普通范数都可先在 \(M\ge m\) 上用 \(M\,dM\,du\) 积分，再作上述正混合。这种内层恰是质量 m 的三维空间标量壳 \(d^3p/E\) 除去方位常数。因保持了 \(E=M\cosh u\) 和同一个快度 u，分层同时保持沿 x 的 boost 自相关。重分层的 m 不作为原粒子质量。纵向光锥的 \(W_0(M)\) 正比于 \(M^4\)，在 0 无原子。

## 2　快度频率的概率律

对于正 m，写 \(|\mathbf p|=m\sinh r\)，定义 \(h(r)=\sinh r\,g(m\cosh r)\) 并奇延拓到实线。在 \(d^3p/E\) 上的范数平方为 \(4\pi m^2\int_0^\infty |h(r)|^2dr\)。沿 x 作快度 t>0 的 boost 后，能量变成
\[
 m\cosh s=m(\cosh r\cosh t+\sinh r\sinh t\cos\vartheta).
\]
从 \(\cos\vartheta\) 换到 s，未归一自相关为
\[
 \frac{2\pi m^2}{\sinh t}
 \int_0^\infty\overline{h(r)}
       \int_{|r-t|}^{r+t} h(s)\,ds\,dr.
\]
奇延拓将内积分变成 \(\int_{r-t}^{r+t}h(s)ds\)，外积分延拓后付二分之一。用实线 Plancherel，将自相关除以范数平方，得到
\[
  \frac{t}{\sinh t}\int \operatorname{sinc}(\lambda t)d\sigma_m(\lambda),
 \qquad d\sigma_m=|\widehat h|^2d\lambda/\|h\|_{L^2(\mathbb R)}^2.       \tag{8}
\]
零范数的项忽略。若另外使用真正的无质量标量壳，取 \(r=\log|\mathbf p|\)，\(h(r)=e^r g(e^r)\)，从极角余弦改为 \(\log(\cosh t+\cos\vartheta\sinh t)\in[-t,t]\)，雅可比中的指数恰好消去 h 的平移因子，也给 (8)。

在快度方向作 Fourier 变换，(8) 正是归一化频率分布的特征函数。第一个因子对应
\[
      \rho_0(\omega)=\frac{\pi}{4}\operatorname{sech}^2(\pi\omega/2).
\]
例如令 \(v=e^{\pi\omega}\)，积分化为 \(\int_0^\infty v^{it/\pi}(1+v)^{-2}dv\)，Euler 的 beta 积分及反射公式给 \(t/\sinh t\)。第二因子是 \([-|\lambda|,|\lambda|]\) 均匀分布的混合，\(\lambda=0\) 时取点质量。故所有这些频率分布都是 \(\rho_0\) 的平移混合。因它偶且向外递减，对每个原点对称区间，混合后的质量都不超过原质量。相的重心和壳的正混合保持这个结论。

## 3　可以预置的同一个有理数

在原场行 (2) 把两个费用系数分别换为 \(2/(1+b),2/(1-b)\)，其中 \(0<b<1\)。逐频配方的最优 g 乘子为
\[
 \left(1+\frac{1+b}{1-b}e^{-\pi\omega}\right)^{-1}.
\]
旧费用的乘子为 \(2/(1+b+(1-b)e^{\pi\omega})\)。正负频率平均后，剩余比例为
\[
       \frac{b(1-b) z^2}{1-b^2 z^2},\qquad
       z=\tanh(\pi|\omega|/2).
\]
它随 \(|\omega|\) 不减。由上节，用 \(\rho_0\) 支付最坏值，此时 z 在 \([0,1]\) 均匀。故
\[
 \boxed{\quad V_\infty\succeq
   \frac{1-b}{b}\left(\frac{\operatorname{artanh}b}{b}-1\right)D_\infty .\quad}       \tag{9}
\]
\(V_\infty\) 取任一极限聚点。\(b=1/2\) 时给 \(\log3-1\)。选 \(b=16/25\)，原场两项费用是 \(50/41,50/9\)，份额下端 \(0.1038636427\ldots>519/5000\)。去掉真空所用时间差不计入费用。这个估计统一覆盖任意固定有限时间表。两种 Z 混表另用 [MIXED](MIXED.md)，因为混合角权不保证单调。

若企图只靠频率分布进一步提高常数，质量为正的单个标量壳上可令 h 的奇延拓宽度趋于无穷，归一 Fourier 能量趋于零频点质量，(8) 的极限恰为 \(\rho_0\)。这说明 (9) 的频率积分步骤在径向壳类上的边界。没有声称真实 Wilson 旧预测达到这个值。
