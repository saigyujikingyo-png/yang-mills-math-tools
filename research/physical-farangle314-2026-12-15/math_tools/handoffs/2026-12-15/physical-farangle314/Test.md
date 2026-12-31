# 即使所有角迹非负，倾斜极限也可有零曲率点

2026-12-30。[J1–6](Pressure.md) 的标量反查。取 \(T\) 充分大。写 \(P_k=2\pi k/T\)，并令
\[
 f_T(v)=e^{-Tv^4},\qquad g_T(p)=\int_{\mathbb R} f_T(v)e^{ipv}\,dv,\qquad
                     \nu(k)\ \propto\ g_T(P_k)^2.
\]
\(g_T\) 实偶，分母正。可另设 \(\mu=-T\) 及横整数为零。能量为常数不影响任何给定频带的相位上端。

* 实角迹 \(\Phi(s)\) 是
\(\sum_{j\in\mathbb Z}\int f_T(v)f_T(v+s+jT)\,dv\)
除以零点值。由 Poisson 及 Schwartz 衰减得此式，特别处处严格正。因
\(v^4+(v+h)^4=2(v+h/2)^4+3h^2(v+h/2)^2+h^4/8\)，它在距 \(T\mathbb Z\) 至少 \(d>0\) 时为 \(O_d(e^{-c_dT})\)。故每个固定分母倍率的节点都成立。
* 有
\[
 |g_T(p)|\le C T^{-1/4}\exp(-c |p|^{4/3}/T^{1/3}) .
\]
令 \(z=v+i\,\operatorname{sgn}(p)\eta(|p|/T)^{1/3}\)。用 \(\Re z^4\ge v^4/2-C|\Im z|^4\) 移线，\(\eta>0\) 取足够小。归一分母 \(\asymp T^{3/4}\) 由上面的零点卷积给出。故 \(P\) 的尾在 \(r\ge T^{1/4}\) 时至多 \(C e^{-c r^{4/3}/T^{1/3}}\)，满足 G1。由 \(g_T(p)=T^{-1/4}g_1(p/T^{1/4})\) 及 Riemann 和，\(E P^2\asymp\sqrt T\)，即 \(E k^2\asymp T^{5/2}\)。
* 更强地，对固定充分小的实 \(y\)
\[
 \lim T^{-1}\log E_\nu[e^{yP}\mathbf1_{\{|P|\le T\}}]=y^4 .
\]
由尾估计，去掉截断的差在除 \(T\) 和取对数之前为 \(O(e^{-cT})\)。对 \(v\mapsto f_T(v+iy/2)\) 的 Fourier 模方取 Poisson，得到加权和除 \(T\) 等于
\(\sum_{j\in\mathbb Z}\int f_T(v+iy/2)\overline{f_T(v+jT+iy/2)}\,dv\)。
非零项总共为 \(O(e^{-cT^5})\)。零项为
\[
       e^{T y^4}\int_{\mathbb R}e^{-2T(v^2-3y^2/4)^2}\,dv .
\]
积分上端有界，取任一最小点附近 \(1/T\) 宽给多项式下端，结论随即得到。

所以连续极限严格凸且在零点的曲率为零。光凭节点、角正性、G1 和 J1 的组合，不能声称 \(E k^2\gtrsim T^3\)，也不能给出每点的正曲率下端。此例未实现同一历史的换轴关系、整数热重数或真实原场。不作为 Wilson 反例。

[grid.py](grid.py) 核 G6–10 和该模型，包括 Poisson 的两个闭式核、模数与相位。数值核验只覆盖有限参数。
