# 返回深度的反向检验

沿用[长时返回式 (2)–(3)](PR.md)。以下只用正收缩和高块假设，给出匹配的最坏深度。这个对照不指定四维 Wilson 作用。

固定 $0<\delta<1$，$m\ge1$，$k=2m+1$，$D=\operatorname{diag}(t_i)$，
\[
 t_i=\delta\cos^2(i\pi/k),\quad i=0,\ldots,m,\qquad Z=T_k(1/\sqrt\delta).
\]
令 $l_i$ 为这些降序节点的 Lagrange 基底在 1 处的值，符号 $(-1)^i$。对多项式 $T_k(\sqrt{t/\delta})/\sqrt t$ 插值给 $\sum |l_i|/\sqrt{t_i}=Z$。取 $w_i=|l_i|/(Z\sqrt{t_i})$，则对于一切次数不超过 $m$ 且 $r(1)=1$ 的多项式，
\[
 \sum_i w_i t_i |r(t_i)|^2\ge Z^{-2}.
\]
这是对 $1=\sum_i l_i r(t_i)$ 直接用 Cauchy。奇次残差在每个节点上取等。

取 $c=1/2$，$B_i=\sqrt{cw_it_i(1-t_i)}$ 为列向量，$A=1-B^*(1-D)^{-1}B$。块阵 $T_*$ 的四块为 $A,B^*,B,D$。对 $D$ 取 Schur 补得 $1-c>0$，对 $1-D$ 取补得零，故 $0<T_*\le I$，唯一顶向量可取 $v=(1,(1-D)^{-1}B)$。余谱由交错至多 $\delta$。以首坐标作保留块，到 $m$ 阶的返回空间中，高分量只能是 $p(D)B$，$\deg p<m$。令 $r(t)=1-(1-t)p(t)$，则顶向量到该空间的距离平方至少为
\[
 \min_p c\sum_i \frac{w_i t_i}{1-t_i}|r(t_i)|^2\ge c/Z^2 .
\]
又 $\|v\|^2\le 1+c\delta/(1-\delta)$。顶值为一、余谱至多 $\delta$，故压缩顶值 $\theta$ 满足
\[
 1-\theta\ge c_\delta/Z^2,\qquad c_\delta=c(1-\delta)^2/(1-\delta+c\delta).
\]
现在另加一个精确保留的单真空块 $[1]$，让星块乘 $1-N^{-2}$，$N\ge2$。返回空间不变，真空单重，归一后的第二谱值在第 $N$ 次幂的偏差至少
\[
 (1-N^{-2})^N[1-\exp(-Nc_\delta/Z^2)] .
\]
取 $a_\delta=\operatorname{arcosh}(1/\sqrt{\delta})$。故对于这个压缩方案和仅有这些假设的全体算子，要把最坏误差保持在固定的 $0<\epsilon<1$ 以内，必要且充分的最小深度满足
\[
 m_{\min}(N)=\frac{\log N}{4a_\delta}+O_{\delta,\epsilon}(1).
\]
上界由 (3) 给出。反例随 $m,N$ 变，给出一致估计的障碍。它不排除对某个给定转移、或已控制额外 Ward 结构的格族再降低深度。更不限制利用额外信息的其他算法。[有理实例](returns.py)在 $\delta=1/2,m=1$ 逐项核实加权余量的等号。
