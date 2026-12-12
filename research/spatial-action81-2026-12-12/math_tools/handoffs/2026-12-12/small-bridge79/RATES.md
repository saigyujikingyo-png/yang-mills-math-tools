# 每一单轴中心元的真实正速率

沿用 [MARKS (M1)–(M7)](MARKS.md)。记 \(C=Z(G)\)，\(\xi_i(z)\) 只在第 \(i\) 轴取 \(z\)。对 \(\rho\in\widehat C\) 记 \(\rho^{(i)}(\xi)=\rho(\xi_i)\)。以下 \(z\ne1\)。定义
\[
 \begin{split}
  a_i(z)&=-|C|^{-1}\sum_{\rho\in\widehat C}
              \overline{\rho(z)}d_{\rho^{(i)}}=\sum_{\xi_i=z}r_\xi,\\
  p_n^{(i)}(z)&=\sum_{\xi_i=z}p_n(\xi),\qquad
  A_i(z)=S_i(z)-\kappa(E_{\mathfrak g}-E_{\mathfrak k_z})T_i^* .
 \end{split}                                                         \tag{F1}
\]
这里 \(\mathfrak k_z\) 在商群最短提升处取，若并列则按 [ORBITS §3](ORBITS.md) 等距。定义 \(a_i(z)\) 用的是单轴扇区的实际首值，自动有 \(a_i(z^{-1})=a_i(z)\)。

只用第 71 至 78 轮，已可证下列结论。对固定群与固定表示、所有充分小的 \(h\)，每个非单位元都满足
\[
 \boxed{\begin{split}
   a_i(z)&>0,\qquad
   S_i(z)-C_0\epsilon\le-h\log a_i(z)\le A_i(z)+O_*(h^{7/10}),\\
   b_{\xi_i(z)},\ r_{\xi_i(z)},\
   n^{-1}p_n(\xi_i(z)),\ n^{-1}p_n^{(i)}(z)
       &\ =a_i(z)(1+O(e^{-\gamma/(2h)})),\quad n_0\le n\le h^{-C_1}.
 \end{split}}                                                        \tag{F2}
\]
第二行表示四个量分别有该估计。范围与 (M3) 相同，\(\epsilon=h^{3/50},\ \gamma=c L^{-4}\)。本轮 [CONTOUR](CONTOUR.md) 和 [LIFT](LIFT.md) 进一步把第一行的两端配平到 \(A_i(z)+O_*(h^{7/10})\)，并对更短的原圆证明单轴边缘的相对误差。

## 1　从真实端井到指定的缝

令 \(\psi\) 是真空，\(\mu=\psi^2dX\)。在 \(L^2(\mu)\) 上用 \(K=\psi^{-1}T\psi\)。这是自伴正半定的 Markov 核，常函数为首态。中心平移写成 \(U_\xi f(X)=f(\xi^{-1}X)\)，如取相反的朝向则全体取逆。写
\[
 H=\mathcal H_1,\quad H_\xi=\mathcal H_\xi,\quad
 D_\xi=1_H\otimes 1_{H_\xi},\qquad
 H_\eta=\{d_\eta\le M L^4 h^{2/3},\ S\le MVh^2\}.
\]
本节的 \(D_\xi\) 只表示秩一算子。按 [第 78 轮 SPLIT (S2) 后的真空回收](../small-bridge78/SPLIT.md)，\(M\) 可固定使 \(\mu(H)\ge7/(8m)\)，并对 \(\xi=\xi_i(z)\) 有
\[
  K^j\ge uD_\xi\quad\text{逐核},\quad
  u=e^{-(A_i(z)+C_*h^{7/10})/h},\quad
  j=2\lceil h^{-1/2}\rceil+\lceil T_i^*/h\rceil .                    \tag{F3}
\]
所有核积分相对于 \(\mu\)。\(C_*\) 为允许的多项式。
于是任意 \(n>j\)，
\[
 \operatorname{Tr}(U_\xi K^n)
  \ \ge\ u\operatorname{Tr}(U_\xi D_\xi K^{n-j})
  =u\langle1_{H_\xi},K^{n-j}1_{H_\xi}\rangle
  \ \ge\ u\mu(H)^2 .                                                \tag{F4}
\]
首步按非负核路径积分。最后一步只用正半定谱及常数本征向量。没有把常数首态的秩一投影当作 \(K^{n-j}\) 的逐点下界。

取 \(n=n_0\)，则 \(j<n_0\)，(M2) 分母为 \(m(1+O(e^{-c n_0\kappa}))\)。(F4) 给 \(p_{n_0}(\xi)\ge c_0 u\)。由于
\[
 |A_i(z)-S_i(z)|+O_*(h^{7/10})+O(h|\log h|)=o(\gamma),
\]
(M3) 强迫 \(b_\xi\ge c_0 u/(2n_0)\)。由 (M5) 和 (M3)，同一 \(z\) 上其余位移的 \(r_\eta\) 与 \(n^{-1}p_n(\eta)\) 各自绝对值至多 \(e^{-(S_i(z)+2\gamma)/h}\)。合并给 (F2)。推理没有先假设一个原始中心生成元足以读出非本原的真分裂。

## 2　不作谱相减的长圆下界

更一般地，只要有 (F3) 的逐核下端，对任意 \(n\ge j\) 就有
\[
 \operatorname{Tr}(U_\xi K^n)\ \ge\
           c_1\min\{1,\lfloor n/j\rfloor u\}.                        \tag{F5}
\]
写 \(n=qj+s,\ 0\le s<j\)。取 \(u'=\min(u,\mu(H)^2/(2q))\)，
\(R=K^j-u'D_\xi\)。其核非负，满足 \(|Rf|\le K^j|f|\)，所以 \(\|R\|\le1\)。展开 \((R+u'D_\xi)^q K^s\) 的有缝迹，只留恰好选一次 \(D_\xi\) 的 \(q\) 项。每一项除 \(u'\) 后，把其余 \(R\) 逐个换回 \(K^j\)，由 \(\|D_\xi\|_1\le1\) 及范数伸缩，迹的总变化每项至多 \((q-1)u'\)。换回后利用 \(U_\xi\) 与 \(K\) 对易及迹循环，恰得 (F4) 的内积，至少为 \(\mu(H)^2\)。这就给 (F5)。这里 \(j\ge2\)，\(R\) 是迹类，纯 \(R\) 项也可按非负核积分读取，\(q=1,s=0\) 时用 (F3) 的逐点式直接取对角。

这条下界适合向更大位移传递桥费用。它仍损失每段的长度 \(j\)，亚指数代价看不出真正的时间系数。精确的单轴热律由 (F2) 及 [THERMAL](THERMAL.md) 给出。

