# 一张表混用两个应力分量时的费用

[主结果](PROJECTION.md)和[逐壳加强](RADIAL.md)按每张表固定同一种 Z。若列可在 \(T_{33}\) 与 \(T_{33}+\Theta/4\) 之间任意混合，仍可用同一对反射面和同一组有限实角。此时在 s 和动量模 p 固定的标量块上，振幅随方向为 \(a+b\,n_z^2\)，其中 \(n=\mathbf p/p\)。剪切块保留共同的 \(1+p_z^2/s\)，零光锥的纵向项为 \(p_z^2\)。在 \(t,x\) 平面转动时，两个标签都不变。用共同直和记录各自系数后，快度变换、偶性和实角逼近仍成立。

以球概率为基准，对 \(1,n_z^2\) 的普通 Gram 与乘 \((1-n_x^2)^{-1/2}\) 后的 Gram 依次为
\[
 A=\begin{pmatrix}1&1/3\\1/3&1/5\end{pmatrix},\qquad
 \frac\pi2 C=\frac\pi2\begin{pmatrix}1&1/4\\1/4&9/64\end{pmatrix}.
\]
由 \(n_z^2=(1-n_x^2)\cos^2\varphi\) 逐项积分。取方向 \(1-n_z^2\) 即知 \(C\preceq A\) 不成立。两个主子式直接给 \(C\preceq R A,\ R=63/50\)。故 [SHELL (5)](SHELL.md) 的频率上端可换为 \(R\pi/4\)，用 [PROJECTION](PROJECTION.md) 的原 \(4/3,4\) 费用和区间 \([0,2/R]\) 得
\[
 \liminf V\succeq
 \left[\frac13-\frac{2R}3\operatorname{artanh}\left(\frac12\tanh(1/R)\right)\right]D_\infty
 \succcurlyeq\frac{451}{10000}D_\infty .
\]
这允许两个分量在同一表上作完全相干组合。时间差仍要逐相消去常值。若额外加任意空间模板，角权结构须重新证明。
