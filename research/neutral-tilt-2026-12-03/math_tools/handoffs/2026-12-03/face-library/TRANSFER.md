# 从端片逼近到同一真空的谱阈值

本稿接续[四分之一圆定理](../diagonal-return/GAP.md)的 (14)–(16)。保留普通各向同性 Wilson 四维方环面、同一正转移 T、原分离矩估计和原相提取。用 P 表物理周期，\(N=P/a,\ L=1+P\)，不改变空间的 \(N^3\) 个格点。先在每个 P 细化，后沿原提取扩盒。以下增长条件及小量均按这个次序，也可先固定一个保留相同局域矩表的共同进一步提取。只用原正转移的正谱，按递减序计重数。记
\[
 p_i(m)=\lambda_i^m/Z_m,\qquad p_i=p_i(N),\qquad u_N=\sum_i p_i^2,\qquad
 \tau_r(m)=\sum_{i>r}p_i(m).
\]
\(u_N\) 是完整周期 N 的纯度，所需方向为**上界**。

## 一　一次降温

取偶数 \(2\le m\le N/4\)，同一空间和耦合。若
\(\tau_r(m)\le\eta<1\)，写 \(s=N/m\)（可以非整数）。每个 \(i>2r\) 都有 \(p_i(m)\le\eta/r\)，前 r 项的 s 次幂和至少为 \(r^{1-s}(1-\eta)^s\)。因此有
\[
 \boxed{\tau_{2r}(N)\le[\eta/(1-\eta)]^s.}                       \tag{1}
\]
分子用 \(\sum_{i>2r} p_i(m)^s\le(\eta/r)^{s-1}\eta\)。即使 r 非常大也没有额外 r 因子。若不多留 r 项，这个证明会失败。更一般地，多留 l 项时右侧可乘 \((r/l)^{s-1}\)。例如前 r 项各为 \(1/(r+1)\)，再有同样一项，第 r 项之后的余量不因降温而下降。

由[矩形熵恒等式](../diagonal-return/ENTROPY.md)与纯度单调性，
\[
 0\le\log W\le-\log u_m\le\log r-2\log(1-\eta).                    \tag{2}
\]
故可以同时付清斜切时的矩形配分项。若 \(N/4\) 为奇数，可用 \(m=2\lfloor N/8\rfloor\)，没有另取偶子列。只将 \(N/4\) 用于转移幂及矩形比较。

## 二　按每个输出只计一次

令 \(\omega_{il}=a^{-1}\log(\lambda_i/\lambda_l)\)。用上游 (14) 的固定 \(k=2^j\) 个反射词，带宽 b，\(h=N/2-2b\)，记
\[
 \nu_{il}=\lambda_i^{N-2b}\mathbb E|A_{li}|^2/Z_N,\qquad
 R_h=\mathbb E A T^h A^*/\sqrt{Z_N},\quad \mathcal K=\operatorname{Tr}R_h^2 .
\]
固定 k 及原局域词，来自分离四词及斜切的两个上端为
\[
 \sum_i(\sum_l \nu_{il})^2/p_i\le\mathcal F=O_k(1),\qquad
 \limsup_{a\to0}\mathcal K\le C_k[(1+\limsup_{a\to0}\log W)/L]^{3k}.
\]
**关键等式**为 \((R_h)_{ll}=\sum_i\nu_{il}/\sqrt{p_i}\)。对任意入端集合 J，令
\[
 r_l(E,J)=\sup\{p_i:i\in J,\ \omega_{il}\le E\},\quad
 \mathcal R_J(E)=\sum_l r_l(E,J)
\]
并约定空集的上确界为零。每列用 \(\sqrt{p_i}\le\sqrt{r_l}\)，再用 Cauchy 和 \(\sum_l |(R_h)_{ll}|^2\le\mathcal K\)。坏入端按行用 Cauchy，得到
\[
 \nu\{\omega\le E\}\le\sqrt{\mathcal F p(J^c)}+\sqrt{\mathcal K\mathcal R_J(E)}.       \tag{3}
\]
\(\mathcal R_J\) 恰是以概率向量 q 覆盖所有这些跃迁所需的最小 B，即 \(p_i\le B q_l\)。最优 q 正比于 \(r_l\)，全空时取 B=0。复制每个能级相同次数并等分概率，J 同步复制，这个量不变。

给一个数 \(A>0\)，取 \(J=\{i:p_i\le A/(2r)\}\)。由 \(p_i/p_l=e^{P\omega_{il}}\)，
\[
 p(J^c)\le 2r u_N/A,\qquad
 \mathcal R_J(E)\le\sum_l\min(A/(2r),e^{PE}p_l)\le A+e^{PE}\tau_{2r}(N).            \tag{4}
\]
亦可直接给 \(p(J^c)\) 上端。纯度是一个便于原格读出的充分输入。

## 三　条件定理

假定可取同一短圆及整数 r，在保留原极限的共同提取上满足
\[
 \log r\le L^{\rho+o(1)},\quad 0\le\rho<1,\qquad
 r u_N\le L^{b_0+o(1)},\qquad
 \tau_r(m)\le\frac{1}{1+\exp(am E_0)},\quad E_0>0.                  \tag{5}
\]
热时间 m 可随格变化。条件若只有渐近形式，最后一条按每个 \(0<E<E_0\) 取稍小常数即可。对任一固定 \(k=2^j\) 使 \(3k(1-\rho)>b_0\)，所有原支撑相均有
\[
                              \Delta\ge E_0/k.                      \tag{6}
\]
事实上选 \(b_0<b'<3k(1-\rho)\) 且 \(b'>0\)，取 \(A=L^{b'}\)。由 (1)–(5) 得 \(\mathcal R_J(E_0)\le A+1\)，而 \(\mathcal K(A+1)\to0\)。故 (3) 趋零。每个固定物理延时 t 的负跃迁部分由 \(\nu\{\omega\le E_0\}^{1/2}(\int e^{-2t\omega}d\nu)^{1/2}\) 压住，第二因子由固定分离矩控制。高端至多 \(O_k(e^{-t E_0})\)。先取原极限再用 (14) 的 k 次根，得到 \(E_0/k\)。六个方向的时间和空间联合差在任何正能量上都不为零。混合正性、支撑处固定平移矩的连续性和[原稠密词](../../../../scalar/local_word_density.md)给同一[指定相](../../../../scalar/phase_support.md)的结论。只要求每个固定词的常数有限。

反向，若有支撑相的谱底严格低于 \(E_0/k\)，保留该极限的任何子列都不能同时付出 (5)。若已单独给出矩形量，可直接使用 (3)–(4)，把 \(\log r\) 的要求去掉。允许 r 随盒增长，也允许第 r 个热权非常小，无需[固定秩判据](../../../../scalar/thermal_phase_multiplicity.md)的外幂分母下端。

**尚未证明的物理输入**为同一 Wilson 族的短圆余量与长圆纯度的联合控制。仅用小盒、固定裸参数或一项有限秩数值无法推出 (5)。
