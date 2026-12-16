# 第 103 轮独立审计　中心热差与整动量

**同一截面的斜率假设可去掉。** 采用 [BRIDGE](../physical-roofaudit100/BRIDGE.md) 的相容实表、原格非负热核和 [第 87 轮整数标记](../../2026-12-13/physical-shift87/INTEGER.md)。设 \(K(t)=\sum_i e^{-tw_i}\) 为首值归一的热迹，含全部零能根、Gauss 谱和重数。\(M(t)\) 为同一热迹中至少一根整动量非零的部分。[TRIANGLE (T9)–(T11)](TRIANGLE.md) 证明，对任意 \(t>0\)，
\[
 \boxed{\quad M(t)\le C_*\left[K(t)-\frac{K(3t/2)^2}{K(2t)}\right].\quad}
\]
\(C_*\) 为绝对常数，与能量斜率、热秩和空间形状都无关。沿用 [affinex103](../physical-affinex103/README.md) 的 \(J\)，则
\[
 \sup_{1\le t\le32} M(t)/K(t)\le C'(1-e^{-J}).
\]
实平移缝的相对亏量至多为同一热概率的两倍。这加强 [ANGLE (5)](../physical-affinex103/ANGLE.md) 和 [SLOW (40)](../physical-affinex103/SLOW.md) 的动量项。证明使用非负热核围成的三角积分、Poisson 延拓水平导数以及固定有限群的正 Fourier 插值。[CONSTANT](CONSTANT.md) 给一个显式常数，极大，仅用于证明存在定量门槛。

## 1　可直接接入两节点判据

令 \(Z_n\) 只减共同全无限压强，沿用 [TWO §4](../physical-affinex103/TWO.md) 的六只盒和时间单位 \(u_n\)。定义普通读数
\[
 B_n(T;X\mid Y,Z)
 =Z_n(T;X,Y,Z)-\frac{Z_n(3T/2;X,Y,Z)^2}{Z_n(2T;X,Y,Z)}.
\]
因 \(Z_n(T)=e^{T a}K_n(T)\) 且三次读数空间相同，\(B_n\) 正好是 (T10) 的括号乘 \(e^{Ta}\)。因此该盒的半缝绝对亏量 \(H_n\le2C_* B_n\)。令
\[
 (X_j,Y_j,Z_j)=(32,4,8),\ (8,4,64),\ (4,16,64),
 \qquad j=0,1,2 .
\]
若
\[
 \liminf_{N\to\infty}\frac1N\sum_{n<N}J_n=0,\qquad
 \limsup_n\sum_{j=0}^2\left[
 4 B_n(12/2^j;2X_j\mid Y_j,Z_j)+
 3 B_n(X_j;32/2^j\mid Y_j,Z_j)\right]
 <\frac{9259}{20000 C_*},
\]
则有严格初值，在 BRIDGE 的原相前提下给共同正隙。确实 [TWO (37)](../physical-affinex103/TWO.md) 的有利六项给 \(\limsup \mathcal S_n^Z<9259/10000\)，应用 [AUDIT §六](AUDIT.md) 的加强门槛及 TWO §6。特别是上述六个普通绝对读数都趋零即可。只能在各自同空间的三点中消去线性项，最后的 \(B_n\) 仍保留共同体积减法。未验证真实 Wilson 读数满足此条件。

同样地，在有界绝对费用分支，原 [COUNT](../physical-affinex103/COUNT.md) 所需的 \(M_n(1)=O(1)\) 由 (T1) 直接推出。单独 \(J_n\to0\) 只给比例小，不能保证跨形状的首指数损失、绝对取整或严格初值。

## 2　独立复核和反向测试

* [AUDIT](AUDIT.md) 逐页核对 affinex103、ROWS 和 POWER。未发现所核版本中的致命错误。两节点判据的同一组四个时间读数可把 \(9/10\) 改成 \(9259/10000\)，两种归一分别计算。整秩相位倍乘已有第 87 轮来源。
* [PRODUCT](PRODUCT.md) 独立用严格序与 Bessel 不等式把正标记重叠比例降至 \(1/2\)，并联用共轭点乘将显式代价降至 \(e^{4d/31}\)。严格序与更新后的 POWER §2 重合，仅计一次。该路线不需要圆上的水平导数引理。
* [TRIANGLE §四](TRIANGLE.md) 的圆扩散反例保留正热核与整数动量。若从二阶差直接删掉真空项，归一费用趋零而剩余动量占比恒为一。[PRODUCT §四](PRODUCT.md) 说明只给标记表和正扭迹，缺少原格保正，也不足以套用定理。

## 3　复算

从项目根运行

~~~sh
python3 -B math_tools/handoffs/2026-12-14/physical-flataudit103/check.py
python3 -B math_tools/handoffs/2026-12-14/physical-affinex103/check.py
~~~

均用 Python 标准库，离线只读。[本目录脚本](check.py) 记录 11 份受审文件的 SHA-256，不同版本或未打包的文件列作提示。精确部分检查 1,023 个字符窗、角度能量恒等式、三角下端、显式常数、六个去缝时长、两节点有理门槛和二阶差的最小点。浮点部分独立检查向量和有限核三角积分、圆上水平导数、有限群插值、五只大斜率样例和删除真空的反例。大斜率样例在能量零的单点之外直和 \(2^{64L}\) 份谱 \(L+Lm^2\) 的圆，\(L=1,3,6,9,15\)。有限计算没有形式化无穷维证明，也没有测量生产格。
