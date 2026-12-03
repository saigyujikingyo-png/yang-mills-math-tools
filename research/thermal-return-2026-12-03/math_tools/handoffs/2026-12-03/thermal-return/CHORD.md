# 三个普通时长，同一平移字符内的重数如何抵消

下文的 c 始终标总空间平移字符，不是角动量。沿用[四词证明](GRAM.md)全部记号。这里把异常方向直接并入矩不等式，给出不损失对数因子的有限格必要界。m 可取偶数，N 取实际原圆。定义
\[
 {\cal K}=\sum_c\|R_c\|_{\rm HS}^2,\quad
 {\cal F}=Z_N^{-1}{\rm Tr}\,[T^{N-4r}(A^*A)^2],\qquad
 {\cal B}=\frac{Z_{2m}}{Z_N^2}
                 \left(\sum_c\sqrt{ Z_{2N-2m,c}}\right)^2 .          \tag{9}
\]
\(Z_{q,c}=\operatorname{Tr}\Pi_c T^q\) 非负。对增加 l 步中央空弧的原圆读数 \(D(l)=\int e^{-al\omega}d\nu\)，有
\[
                    \boxed{D(m/2)^4\le {\cal F}\,{\cal K}\,{\cal B}.} \tag{10}
\]
这是逐个原格的不等式，只需 \(2m<N,\ 4r<N\)。给出量纲检查，短圆是 2m，中央读数只加 m/2。

令 \(p_i=\gamma_N(i), u_i=p_i/\gamma_{2m}(i)\)，\(a_i=\sum_j\nu(i,j)/p_i\)，\(l_i=\sum_j\nu(i,j)e^{-am\omega}/\sqrt{u_i}\)。用一次行内 Cauchy–Schwarz 得
\[
 \sum_j\nu(i,j)e^{-am\omega/2}
       \le (p_i a_i^2)^{1/4}(p_i u_i)^{1/4}l_i^{1/2}.
\]
只需 \(\sum p_i a_i^2\le{\cal F}\)，由正算子的对角平方不超过平方对角成立。每个字符 c 内对 i 用 Hölder 指数 \(4,4,2\)。设 \(F_c=\sum_{i\in c}p_i a_i^2,\ x_c=\sum_{i\in c}p_i u_i,\ b_c=\sum_{i\in c}l_i\)，再对 c 用 \(4,2,4\) 得
\[
 D(m/2)\le\sum_c F_c^{1/4}x_c^{1/4}b_c^{1/2}
 \le {\cal F}^{1/4}\left(\sum_c\sqrt{x_c}\right)^{1/2}
             \left(\sum_c b_c^2\right)^{1/4}.
\]
代入 (7) 即得 (10)。可数谱用正项截断再取极限。任意 \(\omega\le E\) 的全谱权四次方至多为 \(\exp(2amE){\cal F}{\cal K}{\cal B}\)。反向热跃迁也包括在内。若 c 先限在 \(\mathcal A\)，读数也只取相同热端。此时 \({\cal B}_{\mathcal A}\le|\mathcal A|X\)，余部按 (6) 只在固定初始分离处扣，不能把该扣除直接用到增长的时距上。

## 对连续指定相的反向约束

取 \(2am\sim C\log L\)。如果某个指定支撑相有谱隙 \(\Delta<\infty\)，则沿保留该表的任何提取，
\[
 \liminf_P\liminf_a\frac{\log {\cal B}_{\mathcal A}}{\log L}
                      \ \ge\ 3-C\Delta,                              \tag{11}
\]
只要求 \(\gamma_N(\mathcal A^c)\to0\)。确实，对每个 \(E>\Delta\) 取混合读数在 \((0,E)\) 非零的固定空间差词。由分离读数及谱正性，\(\nu(\omega\le E)\) 必有正的迭代下极限。否则 (8) 后的三时距论证在一条相同极限的子列上矛盾。式 (6) 允许丢去例外标签。再用 (10) 及 \({\cal F}=O(1),\ {\cal K}=O(L^{-3})\) 即得。若 t 的物理时长为 \(o(\log L)\)，保留任一固定非零的正能谱窗就迫使 (11) 右端改为 3。这里的 3 来自三个空间方向。若仅沿一或两轴施差、平移并分组，代以相应维数即可。

还可令 \(q=N+\theta(N-t)\) 为整数，\(\theta>0\) 固定或取整后趋于固定正数。用
\[
 X_\theta=\left(\sum_i\gamma_N(i)u_i^\theta\right)^{1/\theta}
       =\frac{Z_t}{Z_N}\left(\frac{Z_q}{Z_N}\right)^{1/\theta}.
\]
(8) 中的 \(d_c\) 在所留标签取 \(X_\theta(\log L)^{1/\theta}\)，即可把 (2) 中的 X 换成 \(X_\theta\)。在 \(\mathcal A\) 内被丢弃的质量至多 \(1/\log L\)。\(\theta\) 越小代价越低。若让它趋零，需要另外保证尾部趋零和阈值只多付 \(L^{o(1)}\)，例如 \(\theta\log L\to\infty\) 时改乘 \(\exp(\sqrt{\log L/\theta})\)。从固定正阶直接换成平均对数缺少这种控制。

## 原作用只用两端和局域面差

令 \(K_j\) 是原正转移 j 步的真实核。按短圆的对面两片律 \(K_m(x,y)^2\,dx\,dy/Z_{2m}\) 取样。给定两片时，两臂独立。定义 \(Y=K_{N-m}(x,y)/K_m(x,y)\)，\(Y_z=K_{N-m}(x,U_z y)/K_m(x,y)\)。那么
\[
 X=\frac{EY^2}{(EY)^2},\quad
 \frac{EY_z}{EY}=\frac{{\rm Tr}(T^N U_z)}{Z_N},\quad
 \frac{E YY_z}{EY^2}=\frac{{\rm Tr}(T^{2N-2m}U_z)}{Z_{2N-2m}}.         \tag{12}
\]
方向约定改变时 z 换为 −z。平均第二式得到原圆粗零动量概率。对第三式作群 Fourier 变换即得 (9) 所需的 \(w_c(2N-2m)\)。这三式分别由半群拼接及空间平移对易，要求相同空间盒、全物理核、同一 Haar 参考。给定端片可定义长臂并不提供无偏低方差的核比估计器。

不带平移的 X 也有直接积分式。用同一时长的六种正向原面半迹均值 \(\bar p_j\)，在裸耦合 v 上
\[
 \log X=6N^3\int_0^\beta
  [t(\bar p_t-\bar p_N)+(2N-t)(\bar p_{2N-t}-\bar p_N)]\,dv .          \tag{13}
\]
零耦合值为零。共同的能量平移和时间无关的共同重数完全抵消。压力差必须按原符号相加。相同原格的空间粗非零动量概率若为 \(o(1)\)，(13) 的目标仅为 \(\le b\log L+o(\log L)\)，某个 \(b<3\)。数量 X 也等于从短圆到原圆两端律的二阶密度比积分。固定对数时间比对原整圆，正向条件比要求某个普通纯度趋一适用的情形有所不同。不能以任何固定裸耦合小盒代替真实原提取的这项估计。

原始资料见 [Giusti–Meyer 的平移接缝与热动量](https://arxiv.org/abs/1011.2727)、[Caselle、Nada、Panero 的四维 SU(2) 配分积分](https://arxiv.org/abs/1505.01106)。项目已有[移位热动量](../../../../scalar/thermal_momentum_transport.md)、[半圆两端密度比](../../../../scalar/mixed_paired_cover_locality.md)及[多簇计数](../../../../scalar/thermal_multicluster_rank.md)。本次新步骤是 (4) 的同字符矩阵平方和以及 (7)–(11) 的组合。多簇计数可容许任意固定的热迹幂次，本判据可容许更大的公共重数，两者的条件没有一般包含关系。
