# 两个冷端的同史输入

接 [下穿 C4](../physical-peakturn302/Cone.md) 和 [普通首根积分](Spectrum.md)。取 [Clock](Clock.md) 的符号。固定充分大的整数 \(m\)，用其末下穿时的立方边作单位。先走同一物理提取，才在这些位置升层。\(H=\log h,\ T=mH+o(1),\ a=A(1)\to a_*=1/m\)。下文也允许 \(T-mH=O_m(1)\)。对 \(A(x)\) 在每一正紧段取同一局部一致极限 \(A_*(x)\)。

## 单个下穿左侧的割线

固定 \(d>0\)。C4 只偏移一根短边，给
\[
 \liminf Z(T,1-d/H)/h\ \ge\ 1+e^{d/3},\qquad Z(T,1)/h\to2 .
\]
这里可以将 C4 原坐标的 \(\log X\) 换成 \(H\)，其差为 \(O(1/X)\)，或先对 \(d\) 留严格余量再趋近。对固定的 \(0<x<1\) 用真实正指数和的对数凸性向左延长割线。另一方面 [A277.2](../physical-peakrelay277/README.md) 给 \(Z(T,x)\le h+C_x(1+T)^2 e^{T A(x)}\)，这是从单位热时作两次积分得到的。合并两向界，
\[
 \max(1,m A_*(x))-1\ \ge\
       \frac{1-x}{d}\log\!\left(\frac{1+e^{d/3}}2\right).
\]
按层取极限后才送 \(d\to\infty\)。于是
\[
 A_*(x)/a_* \ge 1+(1-x)/3\quad (0<x<1). \tag{PG5}
\]
这一步只使用 C4 的保守常数。对 \(x\ge1\) 则用 [P3](../../2026-12-12/physical-thermal85/PRESSURE.md)。若 \(q_*=\lim P_{\rm unit}(\infty,\infty,1,1)>0\)，还有 \(A_*(x)\ge q_*x\)。

## 两处单位的换元

[Cold 第三节](Cold.md) 另取同一高秩段中 \(m<M\) 的两只峰。连续末点的顺序来自时长凸性。在第一点，单位时迹为 \(X+O(1)\)，时长 \(m\log X\) 时为 \(2X\)。升至 \(M\log X\) 必严格超过 \(2X\)。在区段右端两者均已低于门槛，故较大参数的末下穿在后。若改用相容网格点，以下只要求两处各自有上述极限，且
\[
 s_n=u_m/u_M\to s\in(0,1),\qquad H_m-H_M=O(1/X).
\]
比值不退化是本节的条件。用 \(u_M\) 为单位，按同一作用的四体积换元，恰有
\[
 s_n^4 P_{\rm unit}(\infty,s_n,s_n,s_n)\to1/m,\qquad
 P_{\rm unit}(\infty,1,1,1)\to1/M.                         \tag{PG3}
\]
四次幂来自同一四维压力的单位变换。没有把两张空间表的谱根按标签配对。只有一次下穿或比值未受控时，仍保留 [Cold](Cold.md) 第一、二、四节及 [Spectrum](Spectrum.md) 的单截面结论。
