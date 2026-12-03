# 八阶横向源的偶频预算

本页接 [第 24 轮](../quarter-plane/README.md)。仅在同一物理点的一种固定 $Z=T_{33}$ 或四维去迹 33 分量上共同取 $\partial_z^8$。使用 [SHELL](../quarter-plane/SHELL.md) 的两反射面物理匹配、正壳、逐相前提及 [PROJECTION](../quarter-plane/PROJECTION.md) 的有限实角逼近。以下常数对任意固定有限正时间表的全部复方向一起成立。先逐布局传分离矩，再取逼近、去涂抹和晚时极限。这里不主张非线性后验整体收敛。

**结论。** 原旧半侧 A 在两张对跖墙上只读 x 闭负半侧内的链接。$F=E[O|Y]$，$D=F^*F$，$V=F^*(I-P_A)F$。按物理极限聚点，
\[
   V\succeq 0.3002D,\qquad F^*P_A F\preceq 0.6998D .                \tag{14}
\]
原 [TRANSVERSE (10)](../quarter-plane/TRANSVERSE.md) 的 .251 仍可用。这里把旧侧门槛降低 .0492。仅为空间预测界。

## 一　恰当的角权

写 $u=\operatorname{artanh}(p_x/E)$，横向变量统称 y，$f(u,y)=g(E)$，把横向导数的平方和壳权收入 $d\nu(y)\,du$。在每个固定壳和 $|\mathbf p|$ 上，$v=p_x/|\mathbf p|$ 的方位平均密度是 $(1-v^2)^{8+j}$、$j=0,1,2$ 的非负组合。允许零质量光锥。任意时间相消只改变径向乘子。因此
\[
 \frac{\int \cosh^9 u\, |f|^2}{\int |f|^2}
 \le \frac{J}{I},\qquad
 I=\int_{-1}^1(1-v^2)^8dv=\frac{65536}{109395},\quad
 J=\int_{-1}^1(1-v^2)^{7/2}dv=\frac{35\pi}{128}.
\]
确实 $\cosh^9 u\le(1-v^2)^{-9/2}$，从 j=0 到更高 j 的重权向球面中央偏，按 $|v|$ 反向单调作协方差比较。两处积分都用完整区间。$\int_{\mathbb R}\operatorname{sech}^9 u\,du=J$。

## 二　保留偶性再作 Cauchy

$f$ 即使是复时间组合也逐 y 关于 u 偶。Fourier 约定 $(2\pi)^{-1/2}$。故可先把指数换成余弦，在 $\cosh^9 u$ 权下使用 Cauchy。令 $x=\pi|\omega|$，按 $|\widehat f|^2$ 归一后的 x 的密度满足
\[
 \frac{d\mu_f}{dx}\le \frac{1+B(x)}{2L},\quad
 L=\pi^2 I/J^2=\frac{1073741824}{134008875},\quad
 B(x)=\frac{\prod_{j=1,3,5,7}(1+(2x/(j\pi))^2)}{\cosh x}.
 \tag{15}
\]
具体地，$\int\cos^2(\omega u)\operatorname{sech}^9u\,du=J(1+B(x))/2$。这里取到了正负频率的两份密度，雅可比为 $2/\pi$。变换从 $\int e^{itu}\operatorname{sech}u\,du=\pi/\cosh(\pi t/2)$ 开始，可将 $e^{2u}$ 代入 Euler 积分。对 $\operatorname{sech}^j u$ 作两次分部积分，由二阶导 $j^2\operatorname{sech}^j-j(j+1)\operatorname{sech}^{j+2}$ 得到上式。特别 $0\le B\le1$。只用 1 代 B 已有改进，保留它可以跨过 .300。

## 三　正向有限证书

同 [RADIAL §3](../quarter-plane/RADIAL.md)，取 $b=41/50$。两反射面各自用成本 $2/(1+b),2/(1-b)$，实角逼近后，归一余量下端为对下式的平均
\[
 \frac{b(1-b)\tanh^2(x/2)}{1-b^2\tanh^2(x/2)}
   =\frac b{1+b}-h_b(x),\qquad
 h_b(x)=\frac{2b}{(1+b)(1+b^2+(1-b^2)\cosh x)} .
\]
因 $h_b\ge0$，在全半线上用 (15) 上控被减项即可。不要求上包络的积分为一。对 $0\le x\le16$ 用步长 $1/4096$。每格用左端 $\cosh$ 的 32 次 Taylor 下端、右端正多项式、$\pi>314159/100000$ 及 $B\le1$，逐格将高度上舍至 $10^{-15}$。尾项至多 $4b e^{-16}/[(1+b)(1-b^2)L]$。用 $e^{16}>8000000$ 和 Machin 交错和。于是
\[
 \frac b{1+b}-\int_0^\infty h_b(x)\,d\mu_f(x)
 \ \ge\ \frac{28646968320995927861403}{95420416000000000000000}
 >0.300218438.
\]
[整数核算](even.py) 与 [记录](even.json) 含外舍入。这里的改动只涉及极限二点壳和既有费用。原格上任意有限表先有加性误差，再按真实 D 正支撑的最小特征值付相对误差。不同分量混用、存在真空常数、不同阶导数混用或任意 x 位置叠加，均不直接套此式。
