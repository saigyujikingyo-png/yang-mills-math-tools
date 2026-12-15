# 小频率窗的移送

在以下引理中，各实频率都按正整数重数计。只对有限多个谱表的正时长读数做线性组合。所有次数在取得相容实表以后才选择。

**引理。** 令 \(B\to\infty\)，\(F(t)=\sum e^{-t\nu_i},\ G(t)=\sum e^{-t\nu'_i}\) 为两张实谱。设固定 \(c>0\)，且
\[
 \nu_i,\nu_i'\ge-B^{-9/10},\qquad
 F(1/4)+G(1/4)\le \exp(B^{1/1000}),\qquad
 \sup_{1/2\le t\le 2}|F(t)-G(t)|\le e^{-c B}.                     \tag{F1}
\]
在任意固定 \(0<a<b<\infty\) 内，取
\[
 B^{-5/6}\le q\le B^{1/3},\qquad I=[A,D]\subset [a,b],\qquad
 \Delta=B^{-1/100}.
\]
记 \(N_F(I)=\#\{\nu_i/q\in I\}\)，另一边同理。若 \(B\) 充分大，则
\[
 N_F(I)\le(1+e^{-B^{1/30}})N_G(I+[-\Delta,\Delta])+e^{-B^{1/30}}.  \tag{F2}
\]
这里的 \(q\) 可以趋于零。若用 \(q\) 自身作多项式次数，短时间谱上端和分辨率都不够用。下面用 \(B\) 决定次数，在 \(\nu=0\) 一端借助余弦变量分辨 \(o(1)\) 的频率。

## 1　角变量中的非负核

令 \(L=\lfloor\delta B\rfloor\)，其中 \(0<\delta<1\) 最后按 \(c\) 固定。置
\[
 J=\lfloor\log_2(L/(8\log_2 L))\rfloor,\quad
 g_h(v)=\left|2^{-h}\sum_{k=0}^{2^h-1} e^{ik v}\right|^2,\quad
 K(v)=\prod_{h=1}^J g_h(v)^{\lfloor L/(J2^h)\rfloor}.
\]
该偶三角多项式的次数至多 \(L\)，全部 Fourier 系数非负且总和为一。因此 \(0\le K\le1\)，而在 \(|v|\le1/L\) 上 \(K(v)\ge\cos1\)。用圆上的概率 Haar 测度归一积分为一，所得核记 \(K_*\)。用 \(d\in[0,\pi]\) 表示到零的圆距离。存在绝对 \(C,c_1>0\)，使
\[
 K_*(v)\le C L\exp(-c_1 Ld/\log L).                              \tag{F3}
\]
事实上在 \(d\ge C_1\log L/L\) 时，可选最小 \(1\le h\le J\) 满足 \(2^h d\ge2\pi\)。于是 \(2^h d<4\pi\)，用 \(\sin(d/2)\ge d/\pi\) 得 \(g_h\le1/4\)，所用幂次至少 \(c_2 Ld/\log L\)。取 \(C_1\) 足够大即可。更近时直接增大 \(C\)。

## 2　正时间截断和两侧余项

置 \(r=B^{-9/10}\)，按频率 \(\nu\ge-r\) 设
\[
 z=e^{-(\nu+r)/L}\in(0,1],\qquad \phi(\nu)=\arccos(2z-1).
\]
取区间 \([\phi(q(A-\Delta/2)),\phi(q(D+\Delta/2))]\) 和它关于零的反射的并，将其指示函数与 \(K_*\) 卷积，所得偶多项式在 \(\phi(\nu)\) 处的值写作 \(U(z)\)。有 \(0\le U\le1,\ \deg U\le L\)。因 Fourier 系数绝对值至多一，用 \(T_n(2z-1)\) 逐项表示余弦，得到幂系数绝对和至多 \(e^{C_0 L}\)。确实由 \(T_{n+1}=2x T_n-T_{n-1}\) 直接归纳得代入 \(x=2z-1\) 的系数绝对和至多 \(7^n\)。

在 \(\nu\asymp q\) 上，\(\phi\asymp\sqrt{q/L}\)，\(\phi'(\nu)\asymp1/\sqrt{Lq}\)，因为 \(r=o(q)\)。故窗内的 \(1-U\) 和外扩窗外的 \(U\) 均至多
\[
 C L\exp(-c_3\Delta\sqrt{Lq}/\log L).
\]
这在 \(0\le\phi\le\pi\) 上使用到两段并的圆距离，靠近零一侧的反射不能删去。对于 \(C_4q\le\nu\le L^{2/3}\)，取 \(C_4\) 足够大，角距离本身就至少 \(c_4\sqrt{\nu/L}\)，故有更好的
\(U\le C L\exp(-c_5\sqrt{L\nu}/\log L)\)。

为只使用 (F1) 覆盖的时长，将 \(U\) 乘以
\[
 J_0(z)=\sum_{k=0}^{\lfloor\sqrt L\rfloor}\binom Lk(1-z)^k z^{L-k},
 \qquad P(z)=U(z)J_0(z).
\]
仍有 \(0\le P\le1\)。在 \(\nu\le C_4 q\) 上，\(L(1-z)\le C_4 q+r=O(L^{1/3})\)。用 \(\binom Lk\le(eL/k)^k\) 对 \(k>\sqrt L\) 求和，得 \(1-J_0\le e^{-c_6\sqrt L\log L}\)。当 \(\nu\ge L^{2/3}\) 时直接估计前 \(\lfloor\sqrt L\rfloor+1\) 项，
\[
 J_0(z)\le \exp(C\sqrt L\log L-(1-L^{-1/2})(\nu+r))
          \le e^{-\nu/2}.
\]
合并三段，充分大的 \(B\) 上有
\[
 \begin{array}{rl}
 P(z)\ge1-e^{-B^{1/25}},&\nu/q\in I,\\
 P(z)\le e^{-B^{1/25}-\nu/4},&\nu/q\notin I+[-\Delta,\Delta].
 \end{array}                                                       \tag{F4}
\]
第一段的指数有余量，因
\(\Delta\sqrt{Lq}\gtrsim B^{1/12-1/100}\)，且
\(\Delta\sqrt{Lq}/(q\log L)\to\infty\) 一致成立。中段的 \(\sqrt{L\nu}/\log L\) 同时压住 \(B^{1/25}\) 及 \(\nu/4\)。高段留出的 \(e^{-\nu/4}\) 用于无限谱尾。

## 3　比较和适用界限

\(P\) 的全部非零幂次在 \([L-\lfloor\sqrt L\rfloor,2L]\) 内，系数绝对和至多 \(e^{C_7 L}\)，因为 \(J_0\) 的相应和至多 \(3^L\)。取 \(\delta\) 使 \(C_7\delta<c/2\)。每一幂 \(z^k\) 在两表上求和，就是将时间 \(k/L\) 的原迹都乘以 \(e^{-rk/L}\le1\)。由 (F1)，两张表的 \(P\) 总和之差至多 \(e^{-c B/2}\)。用 (F4) 在左边只保留窗内，右边在外扩窗内用 \(P\le1\)，余项按 \(G(1/4)\) 支付。因 \(1/1000<1/30<1/25\)，得 (F2)。

这里不能直接把新表的**不同**频率数下端传给旧表。两个不同根可能被移进同一个外扩窗甚至同一个重根。传递的是总重数。另一处限制是 \(q\) 的下端。若 \(q\ll B^{-1}\)，即使 \(\Delta\) 固定，角宽乘次数也可能趋零。本页没有将 (F2) 用到这种窗口。
