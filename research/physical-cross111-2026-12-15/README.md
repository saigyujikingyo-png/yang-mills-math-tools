# 第 111 轮　删带、零频谱窗与定动量薄壳

本轮保留[同一张实表和有标记原历史](math_tools/handoffs/2026-12-14/physical-mark107/README.md)。在其适用的附加条件下，给出四个可以独立检验的必要条件。它们还没有给出原四维低温估计，故没有无条件的质量间隙结论。

## 1　两个相交的量子化方向

[删带 (E1)–(E7)](math_tools/handoffs/2026-12-15/physical-cross111/ERASE.md) 给出真实端片与真实内部场的比较。把一张原时间圆按 \(k\) 个等分点切开，\(U\) 为时间零片的分类。另一轴的分类 \(V\) 在沿原时间作 \(1/k\) 平移时不变。任意闭带占 \(s\) 段，可见其中全部原场 \(W\)。在 (E1) 的分类误差 \(\epsilon\) 下，令 \(\theta=(s+1)/k\)，有
\[
 H(V|U,W)\ \ge\ (1-\theta)H(V|U)
 -(2-\theta)\,[\epsilon\log|\mathrm{range}(V)|+h_2(\epsilon)] .
\]
带的两个端点要单列。多段联合可用所需分点和所需桥数中较大者除以 \(k\)。对 Hilbert 空间内有界读数，条件方差有同样的比例，不付标签数。两向同分布时，只要一侧能由另一分类加上缺固定比例的整带以趋零误差读出，便可仅从另一分类按一个排列读出。根据 [平坦有限群 (F1)–(F2)](math_tools/handoffs/2026-12-15/physical-cross111/FLAT.md)，两个方向分类都是精确的，仍可能有一整根绕数必须读完整圆。两轴分类能否对齐是独立问题。

[四端点复核 (A1)–(A6)](math_tools/handoffs/2026-12-15/physical-eraseaudit111/README.md) 对单闭带令每次只重建至多四张端点片，再用最大偏差控制全部长度。误差不再乘分段数，允许在规定的对数级增长的分点数下仍得绝对熵小量。把带长从离散份额换成连续比例需另付端点舍入。

具体应用取四轴等长，使用本轮第 2 节的 \(X_n J_n=O(1)\) 条件及无严格初值，并限于 \(X_n\to\infty\) 的子列。沿用[第 107 轮 (3)–(4)](math_tools/handoffs/2026-12-14/physical-mark107/README.md)和[第 110 轮 (T5)](math_tools/handoffs/2026-12-15/physical-arc110/SQUARE.md)。立方时间长取 1，取代先前的 \(1/2\)。的确
\(K_n(t;1,1,1)=e^{-t b_n}(h_n+O_t(1))\)，
\(b_n\) 有界，\(\sum_{\mathbf m\ne0}\exp(t\lambda_i)=O_t(1)\)。
故片秩 \(X=K_n(1;1,1,1)^2/K_n(2;1,1,1)=h_n+O(1)\)，
\(\kappa=e^{b_n}(1+O(1/X))\)，\(Q=O(1)\)。
将所有时间分数同时乘二对 (T3)–(T5) 的短端估计仅改常数。两个轴各用同一实际立方，有限平移群提前指定，每层先对齐原周期并完成原极限。固定 \(k\) 有 \(\overline\epsilon\log X\to0\)。热秩有界时不作这一推论。

## 2　只看同一空间的热概率

令 \(u_n=2^nu_0\)，\(S_*=(4,8,32)\)，\(K_n(t;S)\) 为在 \(u_n S\) 上除去普通首根的全热迹，时长 \(t u_n\)。令
\[
 X_S(T)=K_n(T;S)^2/K_n(2T;S),\quad
 X_n=X_{S_*}(1),\qquad
 J_n=\log\frac{\sqrt{K_n(1;S_*)K_n(32;S_*)}}{K_n(33/2;S_*)}.
\]
在 \(X_nJ_n=O(1)\) 且没有严格有限初值的反设下，固定正紧空间盒中 \(H=X_S(1)\)，时长一的完整热概率为 \(p_i\)，令 \(d_i=Hp_i-1,\ \delta=\max d_i\)。[原点窗 (N1)](math_tools/handoffs/2026-12-15/physical-noatom111/README.md) 要求
\[
 H\sum_{|d_i|\le M\delta} p_i d_i^2\ge c>0
\]
对统一的固定有限 \(M\) 成立。令 \(p_n^{(s)}\) 为一条长度固定为 \(s\)、另三条无限时在 \(u_n\) 单位下的压强。对一切实 \(T\ge2\)，[时间下端](math_tools/handoffs/2026-12-15/physical-noatom111/TIME.md) 和 [移动立方 (A4)](math_tools/handoffs/2026-12-15/physical-atomaudit111/MOVING.md) 合给
\[
 H-X_S(T)\ \gtrsim\
 \min\!\left(H,\ T^2,\ \max\left\{\frac{T^2}{\log^2(2T)},(p_n^{(s)})^{-2}\right\}\right).
\]
时间在实表形成后选取，允许随层移动。[独立复核](math_tools/handoffs/2026-12-15/physical-atomaudit111/README.md)指出原 (N49) 两条件同时成立时，沿单列已经与 (N18) 矛盾。使用原稿的密度论证时取[减弱的第二条件](math_tools/handoffs/2026-12-15/physical-noatom111/DENSITY.md)，即正原指数的平方和趋零。以上方向均是由无严格初值得必要条件。反向若假设成立且否定其中一项，则由[原相接口](math_tools/handoffs/2026-12-14/physical-roofaudit100/BRIDGE.md)回传所有指定支撑相。不存在将一个有限热盒的数值直接作为真空质量的步骤。

## 3　单片符号的原热浴

这里仍用 **空间边长一、时间长一半** 的 [B8](math_tools/handoffs/2026-12-14/physical-bath109/ODD.md) 与它的费用。单片半移变号的实本征函数取符号。其任意时间凸平均在原圆热浴的固定短正时间有 \(c/X\) 自相关下端，见[时间零频 (C1)–(C5)](math_tools/handoffs/2026-12-15/physical-cut111/README.md)。同一空间半移的两片条件预测有固定硬窗下端。令两片距缩短，可用[同一套辅助墙](math_tools/handoffs/2026-12-15/physical-classaudit111/README.md)取
\(\Lambda_j=C(1+\min(\log X_j,\delta_j^{-3}))\)，这里 \(\delta_j\) 是条件片距的相对尺度。单片本身的固定硬窗问题仍在。[可逆链](math_tools/handoffs/2026-12-15/physical-classaudit111/README.md)说明一般条件平均可在慢根上有投影而原符号与该根正交。该链没有实现原 Wilson 的局部作用。

## 4　剩余谱的三个整数标记

本节要求 \(X_nJ_n=O(1),\ b_n\to0\)，以及[实表的剩余聚点](math_tools/handoffs/2026-12-15/physical-cone110/README.md)。下端加无严格初值。令纵向动量 \(P\asymp T\)，旁观动量 \(|k_h|\le C M\)，\(T\ge M\gg1\)。[薄壳 (N1)–(N4)](math_tools/handoffs/2026-12-15/physical-thin111/README.md) 和[单点复核](math_tools/handoffs/2026-12-15/physical-thinaudit111/DOUBLING.md)合给固定三个整数时
\[
 \#\{\eta M^2\le E^2-P^2-|k_h|^2\le M^2\}\asymp TM^2
           \quad(M\ge C_0 T^{5/8})
\]
其中 \(C_0\) 充分大，\(\eta>0\) 固定充分小。上端可含零。若 \(T/M\) 任意增长，则按[短区间复核](math_tools/handoffs/2026-12-15/physical-thinaudit111/INTERVAL.md) 在 \(T/W=o(M^{16/17})\) 的纵向短窗中得到 \(WTM^2\) 级计数。标记与原四体积减法均在求聚点时保留。这里的 \(T\) 是剩余谱的动量尺度，与第 2 节的热时长不同。

## 复算

本目录运行 python3 -B check.py。在发行包根运行 python3 -B replay-all.py 可同时重放全部同轮目录。有限整数、分数及数值核查只验证所列例子与系数。四维原格取限、实际谱与上游构造条件仍需数学证明。没有新增生产链。
