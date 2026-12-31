# 端点原子和等重极限

用 [Spectrum](Spectrum.md) 的 \(b=q,\Delta=a-b\)，以及 [#318 的正测度](../physical-peaklaw318/Below.md)。若 \(T\Delta\to D<\infty\)，设 \(u_1,\ldots,u_l\) 为有界真能量系数，按重数保留。记
\[
 \nu_\tau=\lim e^{-aY}\sum_{i\notin C_Y}e^{\mu_i(Y)}
     \delta_{(P_i/\sqrt T,\,\mu_i/T)},\qquad
 E(\tau)=\sum_{j=1}^l e^{-\tau(D+u_j)},\quad Y=\tau T .
\]
\(C_Y\) 是 [#318 Z1](../physical-peaklaw318/Central.md) 使用的零纵动量固定中心窗。沿同一子列对所有 \(\tau>0\) 有
\[
 \begin{split}
 \nu_\tau&\ \ge E(\tau)\,\delta_{(0,\tau a_*)},\\
 \operatorname{Tr}_{P} e^{-\tau P\Gamma P}
       &\ \ge E(\tau),\qquad P={\bf1}_{\{a_*\}}(J),\\
 J_\tau(u,v)&\ \ge 2 E(\tau)e^{v\tau a_*}
           -\operatorname{Tr}\exp[\tau(-\Gamma+vJ)].
 \end{split}                                                     \tag{EP1}
\]
这里 \(P\) 与 \(P_i\) 分指矩阵投影和纵向频率。第一式由 [Finite](Finite.md) 的有限批真整数及真能量直接取极限。它们的热指数与中心窗相距线性长边，扣除不重叠。第二式按 Spectrum (14) 的变换在任意正倍长取 \(v\to+\infty\)，先取层极限。第三式对剩余测度积分 \(\cos(uR)\ge-1\)，不需全角非负。

由 \(\tau\downarrow0\) 得 \(l\le\operatorname{rank}P\)。若等号成立，按一阶项有
\[
             \operatorname{Tr}(P\Gamma P)\le lD+\sum_j u_j .
\]
若 \(D=0\)、所有 \(u_j=0\) 且两维数相同，则 \(\Gamma P=0\)，端点能量线上的全部质量都在纵向缩放频率零。因为 \(\Gamma\ge0\)，零迹压缩先给 \(\Gamma^{1/2}P=0\)，再由 EP1 两式同取等。这不意味着全部其它能量线上无质量。

更一般地，设 \(r\) 为有效矩阵的维数。若 \(2l>r\)，则对任何固定有限 \(v\) 区间、全部实 \(u\)，在充分小正倍长上 \(J_\tau(u,v)\) 有严格正下端。若 \(2l=r\)，在固定 \(v\) 处充分条件是
\[
           \operatorname{Tr}\Gamma-2\sum_j(D+u_j)
                      +v(2l a_*-\operatorname{Tr}J)>0 .
\]
这只是短时判据。还可对 \(\tau\to\infty\) 在 EP1 第二行依次去掉**两侧指数和重数均相同**的公共首项。首个不同项处，左边衰减率必须更小，或同率而重数较大。不能从全体正 \(\tau\) 的迹序推出逐项序。
