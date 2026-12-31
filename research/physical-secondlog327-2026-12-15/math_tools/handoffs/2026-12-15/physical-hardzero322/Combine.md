# 把真余谱筛选变成平移和余类的总变差估计

2026-12-31。沿 [Audit (2)](Audit.md) 的普通同史、正紧倍长和两个允许角。先按 [Review R1](Review.md) 选定一批真根 \(J\)，对余下原副本只作正加权。对固定 \(d>0\)，下文也可直接用 [Shortfilter (22)](Shortfilter.md) 及 R1。将 (22) 中每个移位时间的 \(h\) 换成同一 \(J\) 的热权，代价由 R1 乘 (21) 的绝对和控制，实偏置再缩小使 \((a-c)-(1-s)a<0\)。因删掉的全是三整数全零根，所有角通用。在余谱上恢复支撑时不用再对减项作 Taylor 展开。两角和可变 \(d\) 用 Audit 的高斯权。

## 1　同一份正权

设 \(D\ge d>0,\ d\le1\)，\(D\) 允许无穷，\(d\) 固定或趋零且
\(dY^{1/4}/\sqrt{\log(2Y)}\to\infty\)。固定 \(\epsilon>0\)。沿用 Audit 的正权 \(f\)，在 \([-D,-d]\) 上 \(1-f\le e^{-c d^2Y}\)，支撑于 \([-2D,-d/2]\)。置
\[
 p(k,l)=\sum_{i\notin J:\ k_i=k,\ \ell_{iz}=l}m_i f(W_i),\qquad M_p=\sum_{k,l}p(k,l).
\]
\(M_p=O(1)\)。对任意 \(t\in\mathbb Z\)，有
\[
 \sum_{k,l}|p(k+t,l)-p(k,l)|
       \le C\min(1,|t|/Y)M_p+C e^{-c' d^2Y}.                      \tag{C1}
\]
对任一整数 \(1\le q\le Y/(1+\epsilon)\)，有
\[
 \sum_{j=0}^{q-1}\sum_l\left|
 \sum_{k\equiv j\ (q)}p(k,l)-\frac1q\sum_k p(k,l)\right|
        \le C e^{-c'd^2Y}.                                        \tag{C2}
\]
这是同一余谱的**纵向整数及一根完整横向整数**的联合结论。对另一根单位边可轮换使用。这里没有同时保留两根横向整数。若 \(M_p\) 有固定正下端，可按其归一。另有
\[
             \sum_l \sup_k p(k,l)\le C M_p/Y+C e^{-c'd^2Y}.        \tag{C3}
\]
固定区间内部的质量能由 \(p\) 上控，但不能把 (C1)–(C2) 无代价地传给按能量硬切后的子表。

## 2　证明

Audit (2) 给
\[
 |\widehat p(\theta,\omega)|\le C e^{-c_1d^2Y},\qquad
 Y\|\theta\|\ge1+\epsilon,\quad\omega\in\mathbb R/\mathbb Z.
\]
这里 \(O(\sqrt Y\log(2Y))=o(d^2Y)\)。为把逐点误差求和，先删 \(|k|>C_0Y^2\) 或 \(|l|>\exp(c_1d^2Y/8)\) 的项。长边由 [Full F1](../physical-subarc320/Full.md) 给 \(O(e^{-cY})\)。横边需单独核查。用 [#308 Thermal I6](../physical-rootmarks308/Thermal.md) 的二次矩 \(\sum l^2 p(k,l)\le C Y\)，横轴删尾代价 \(CY e^{-c_1d^2Y/4}\)。先令 \(c_1\) 低于长边删尾的指数率。对完整横轴先作 Fourier 反演，每行高频上端仍为 \(C e^{-c_1d^2Y}\)，之后只须估计留下的行。每行再删长边尾也有同一高频上端，余类再作有限 Fourier 反演，非零角全在允许区间。乘 \(O(q\exp(c_1d^2Y/8))\) 仍指数小，恢复删尾总量即得 (C2)。

取实偶光滑 \(\psi\) 在 \([-1-\epsilon,1+\epsilon]\) 上等于一，支撑于两倍区间且 \(0\le\psi\le1\)。以圆上 \(\psi(Y\theta)\) 的 Fourier 系数
\(g_Y(k)=Y^{-1}\widehat\psi_{\mathbb R}(k/Y)\) 卷积每行。则
\[
 \|g_Y\|_\infty\le C/Y,\quad
 \|g_Y\|_1\le C,\quad \|g_Y(\cdot+1)-g_Y\|_1\le C/Y.
\]
末式由积分导数及分割实轴得到。对删尾表 \(p_0\)，每个剩余 \(l\) 的
\(p_0-g_Y*p_0\) 在每个 \(k\) 上至多 \(C e^{-c_1d^2Y}\)。
为求一范数，可先在 \(|k|\le2C_0Y^2+\exp(c_1d^2Y/2)\) 求和，外部按
\(|g_Y(k)|\le C Y^{-1}(1+|k|/Y)^{-3}\) 和 \(p_0\) 的支撑求和。得
\(\|p-g_Y*p\|_1\le C e^{-c_2d^2Y}\)。
对卷积的平移作望远镜及整体三角界，得 (C1)。卷积每行的上确界由该行总量乘 \(C/Y\) 支付，给 (C3)。
