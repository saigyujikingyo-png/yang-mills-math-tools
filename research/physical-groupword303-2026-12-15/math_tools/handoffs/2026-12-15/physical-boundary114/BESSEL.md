# 同一实时间上的相邻动量热和

在 [B16–B23](PRIMITIVE.md) 的同一张表上固定 \(Y,Z\)，非零纵标记非空，取 [C25](../physical-cusp114/README.md) 的 \(\gamma>0\)。允许全部整数 \(m\)，包括零。给定 \(P>0\)，取足够大的常数 \(C\)，令
\[
   R=x/C^2,\quad A=Rx,\quad p_m=2\pi m/x,\quad
   \epsilon(p)=\sqrt{\gamma^2+p^2},\qquad
   L_m=K_m(R;x)-{\bf1}_{m=0}G(\sqrt A;\sqrt A).
\]
这里的动量带符号。\(C\) 只在固定 \(P,\gamma\) 后选择。在 \(x\to\infty\) 时，以下结论对 \(|p_m|\le P\) 一致，包括 \(m\) 有界的情形。
\[
 \begin{split}
    & L_m>0,\qquad \log L_m=-R\epsilon(p_m)+o(R),                  \tag{B29}\\
    &\boxed{\displaystyle
      \frac{L_{m+k}}{L_m}=
      \exp\!\left(-\frac{2\pi k}{C^2}\frac{p_m}{\epsilon(p_m)}\right)
      +o(1)}\qquad(k\in\mathbb Z\text{ 固定}).                     \tag{B30}
 \end{split}
\]
特别地，\(L_k/L_0\to1\)。对非零 \(m\)，整数重数下端和 \(M(1;x)=O(1+x^2)\) 上端立即把 B29 送到 [U1](../physical-boost114/README.md)。下面独立证明，不用 U1，也不积分改变时间。本页所有实长度都属于同一张极限表。

## 1　实半圆的精确分解

记 \(I_0(z)=\sum_{n\ge0}(z^2/4)^n/(n!)^2,\ I_1=I_0'\)。对 \(a,b\ge0,\ \kappa\in\mathbb R\)，有
\[
 \begin{split}
 \int_{-a}^a e^{-i\kappa v}\cosh(b\sqrt{a^2-v^2})\,dv
     ={}& \pi a b\,\frac{I_1(a\sqrt{b^2-\kappa^2})}{\sqrt{b^2-\kappa^2}}\\
         &+\int_{-a}^a e^{-i\kappa v-b\sqrt{a^2-v^2}}\,dv .        \tag{B31}
 \end{split}
\]
第一项按 \(b^2-\kappa^2\) 整函数取值。先取 \(v=a\sin\theta\)。全圆积分
\(\int e^{ab\cos\theta-ia\kappa\sin\theta}d\theta=2\pi I_0(a\sqrt{b^2-\kappa^2})\)
由提常数项直接成立。对 \(b\) 微分再除以二，把左半圆反射到右半圆恰得双曲正弦的积分。补回余项即 B31，绝对值至多 \(2a\)。

用级数或积分
\[
 \frac{I_1(z)}{z}=\frac1\pi\int_{-1}^1 e^{z u}\sqrt{1-u^2}\,du
\]
可见 \(|\kappa|\ge b\) 时第一项模至多 \(\pi a^2b/2\)，而 \(|\kappa|< b\) 时第一项非负，上端再乘 \(e^{a\sqrt{b^2-\kappa^2}}\)。正实 \(z\to\infty\) 时令 \(u=1-w/z\) 作支配收敛，得
\(I_1(z)\sim e^z/\sqrt{2\pi z}\)。

## 2　所有绕向只用同一张较短空间表

取 \(P'=P+1\)，选固定非整数 \(T>2+2\epsilon(P')/\gamma\)。在 \(X=x/T\) 处记 \(q_i=2\pi |m_i|/X,\ E_i=E_i(X)\)，以下只对 \(q_i>0\) 求和。选
\(C>2T\)，再使 \(C^2 s_0/(2T^2)>2T\)，其中 \(s_0=\gamma/\epsilon(P')\)。
对 \(s_0\le s\le T\) 实，令
\[
 f(s)=G^{-i R\sqrt{T^2-s^2}/X}(RT;X)-G(\sqrt A;\sqrt A)
     =c_R+\sum_i e^{-RT E_i}\cosh(Rq_i\sqrt{T^2-s^2}).            \tag{B32}
\]
反射使两种符号的纵根热和相等，这里求和包含两种符号，故没有额外的二倍。由 C17，\(|c_R|\le3M(RT;X)\le e^{-\gamma RT+o(R)}\)。

用 [K58](../physical-cone110/SHELL.md) 在实长度 \(Rs,X\) 上取双曲余弦 \(T/s\)。换轴后空间为 \(Rs\)，时间 \(U=C^2R/s\)，虚位移模与时间之比 \(\lambda=\sqrt{1-s^2/T^2}\)。去缝误差至多 \(2M((1-\lambda)U;Rs)\)，且
\((1-\lambda)U\ge C^2 Rs/(2T^2)\)。因此 C25 及 B21 给
\[
 f(s)=\Phi_A(Rs)+O(e^{-\gamma TR}),\qquad
 \log f(s)=-\gamma Rs+o(R).                                      \tag{B33}
\]
这一步只比较实参数，不需给 \(\Phi_A\) 定义复延拓。

在 B17 中置原积分坐标为 \(Rd v\)。此时 \(x>R\)，\(\Phi_A(x)=0\)。由 B21 的上端，在 \(s=d\sqrt{1+v^2}\ge T\) 处截掉的总量至多 \(e^{-\gamma RT+o(R)}\)，因为支撑内只有 \(d\le C,\ |v|\le C\)。保留部分用 B33 后对每个 \(d<T\) 取
\[
        a_d=\sqrt{T^2/d^2-1},\qquad b_i=Rd q_i,\quad\kappa=Rp_m .
\]
积分范围正好是 \([-a_d,a_d]\)。逐项套用 B31，得
\[
 \frac{x}{R}L_m=
 \sum_{1\le d<T}c_d(m)
  \sum_{q_i>|p_m|/d} e^{-RT E_i}
    \frac{\pi a_d\,d q_i}{\sqrt{d^2q_i^2-p_m^2}}\,
             I_1(Ra_d\sqrt{d^2q_i^2-p_m^2})
       +O(e^{-\gamma RT+o(R)}).                                  \tag{B34}
\]
逐项积分可先用 B32 在 \(s=d\) 的正和支配。B31 的第二项以及第一项的虚轴部分只付
\(O_T(\sum_i(1+Rq_i)e^{-RT E_i})\)。由 \(q_i\le E_i\) 和 \(M(1;X)=O(1+X^2)\)，留两个单位的热时间即可吸收。B34 没有将非主绕向的 Ramanujan 和取成正数。

## 3　改变一个整数而保持同一正核

对于 \(q\ge |p|/d\)，写 \(z=\sqrt{q^2-p^2/d^2}\)。[C28](../physical-cusp114/README.md) 给 \(E_i^2-q_i^2\ge\gamma^2-o(1)\)。以该质量下界代入，有
\[
 T\sqrt{\gamma^2+q^2}-\sqrt{T^2-d^2}\sqrt{q^2-p^2/d^2}
   =T\sqrt{\gamma^2+p^2/d^2+z^2}-\sqrt{T^2-d^2}\,z
   \ \ge\ \sqrt{d^2\gamma^2+p^2}.                                \tag{B35}
\]
在 B34 的积分上端留两个单位热时长时将 \(T\) 的第一处系数改为 \(T-2/R\)，把 \(\gamma^2\) 改为 \(\gamma^2-o(1)\)，右边只改动 \(o(1)\)。在 \(|p|\le P'\) 上，\(d>1\) 项均比 \(e^{-R\epsilon(p)}\) 指数小。对 \(d=1\)，唯一取等点为
\[
     q_*(p)=\sqrt{(T^2-1)\gamma^2+T^2p^2},\qquad E_*(p)=T\epsilon(p).
\]
距该点固定正距离的项也都指数小。确实大 \(E_i\) 用 \(q_i\le E_i\) 和 \(T>\sqrt{T^2-1}\) 即可，其余在紧集上用严格极小。上述余量均可对 \(|p|\le P'\) 一致。

还须有真实根到达该点。取 \(s=\gamma/\epsilon(p)\)，于是
\[
 T\sqrt{\gamma^2+q^2}-\sqrt{T^2-s^2}\,q\ \ge\ \gamma s
\]
的唯一取等点仍是 \(q=q_*(p)\)。若不存在到达该点任意小固定邻域的根，在 B32 上留下一个单位热时间，和式便按同一严格极小估计小于 \(e^{-\gamma Rs}\) 一个固定指数，矛盾于 B33。这里可沿任意 \(p=p(R)\) 作反证，得到邻域距离一致趋零。保留一个这样的副本，B31 中实参数 \(I_1\) 的渐近式给出主项的指数下端。因 \(c_1(m)=1\)，B29 成立。

对 B30，令 \(p'=p+2\pi k/(C^2R)\)。保留 \(q_i\) 距 \(q_*(p)\) 小于固定 \(\eta>0\) 的公共集合，\(\eta\) 充分小使 \(q_i-|p|\) 有严格正下端。两边遗漏的项均是相对指数小，因为 \(q_*(p')-q_*(p)=O(1/R)\)。每个保留项的 \(e^{-RT E_i}\) 不变，且 B34 其余因子的比为
\[
 (1+o(1))\exp\!\left[
 -\frac{2\pi k}{C^2}\frac{\sqrt{T^2-1}\,p}{\sqrt{q_i^2-p^2}}+O(1/R)\right] .
\]
在 \(q_*(p)\) 上，分数等于 \(p/\epsilon(p)\)。先送 \(R\to\infty\)，再送 \(\eta\downarrow0\)，按真实正权取均值得 B30。跨越零点时只有**已经扣过同面积方形项**的 \(L_0\) 可用，不能将原 \(K_0\) 代回此式。
