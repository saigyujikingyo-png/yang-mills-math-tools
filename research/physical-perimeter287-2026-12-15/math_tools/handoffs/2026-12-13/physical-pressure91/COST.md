# 固定形状判据与压力的无速率版本

采用 [BALANCE (1)–(5)](BALANCE.md) 和 [两轴差分 (9)](PLATEAU.md)。这里只用第 89 轮 [伸盒 (21)](../physical-seed89/THREE.md) 传递给每个指定支撑相，不必使用 \(17/16\) 次放大。

**主结论。** 令 \(D=(L-1-\log L)/4\)，\(L>1\) 固定。
只要下列任一项在同一张相容的第二层实表成立，便有全部指定支撑相的共同正隙。
\[
\begin{array}{rl}
\displaystyle \liminf_{X\to\infty}
 \frac{\sup_{0\le Y\le X}\int_0^Y J_L}{\log X}
    &<D ,                                                     \tag{16}\\[6pt]
\displaystyle \liminf_{X\to\infty}
 \frac{\int_0^X b}{\log X}
    &<1/4 .                                                   \tag{17}
\end{array}
\]
不要求 \(b\to0\) 或 \(J_L\ge0\)。在 (16) 中换成正部积分也可以。
例如 \(L=16\) 时 \(D=15/4-\log2=3.05685\ldots\)。该式只检验同体积的两种固定形状，在 \(J_{16}\le c/(1+x)\) 时任何 \(c<D\) 都够用。它将 [BALANCE (2)](BALANCE.md) 的门槛乘以 \(113/17\)，算术上的提升来自热尾不可能在长段上停在对数能量。第 90 轮有衰减假设的 [FRONTIER (R7)](../physical-superlinear90/FRONTIER.md) 仍可独立使用。这里没有从原 Wilson 作用证成 (16) 或 (17)。

## 1　更一般的局部准则

取 \(0\le a<1,\ 0\le v<1-a\)。若有 \(R\to\infty\) 的一列实数，每次有一段长度 \(R\) 的对数时间区间 \(J\)，使
\[
       \sup_J F\le a\log R+O(1),\qquad
                   \int_J\Phi_L\le R^{v+o(1)},                    \tag{18}
\]
便有共同正隙。可将第二项换成 \(\int_J b\le R^{v+o(1)}\)，因
\(0\le\Phi_L\le(L-1)M\) 且 \(\int_J M\le\int_J b+\sup_J F/4\)。
也可直接用 \(\int_J e^F\Phi_L\le R^{1-\delta}\) 及 \(\sup_J F\le C\log R\)，其中 \(\delta>0\) 固定。

**证明。** 只需证最后一种说法，必要时减小 \(\delta\) 到 \(0<\delta<1\)。
平分为长度在 \(R^{\delta/4}\) 与 \(2R^{\delta/4}\) 之间的小段。选其中一段 \(J_1\)，有
\(\int_{J_1} e^F\Phi_L\le 2 R^{-3\delta/4}\)。
由 [BALANCE (4),(6)](BALANCE.md) 中对 \(M\) 的分割，在 \(M\le1\) 部分热能积分至多
\(O(R^{-\delta/4})\)，在 \(M>1\) 部分至多
\(O((1+\log R)R^{-3\delta/4})\)。于是
\[
             \int_{J_1} b\le\int_{J_1} M+\sup_{J_1}F/4=O(\log R).
\]
再分成长度在 \(R^{\delta/8}\) 与 \(2R^{\delta/8}\) 之间的段。某一段 \(J_2\)
的 \(\int b\) 为 \(O(R^{-\delta/8}\log R)\)。
因 \(e^{-4s}b(s)\) 非增，删去 \(J_2\) 左端长度 1 后，各点有
\(b(s)\le e^4\int_{s-1}^s b\)。所得区间满足 (9)，例如取 \(d=\delta/20\)。证毕。

## 2　应用

若 (16) 成立，取一列 \(X\)，固定 \(a<1\) 使
\(Q(X)\le a D\log X\)。在 \([0,X/3]\) 上由 [BALANCE (5)](BALANCE.md)
有 \(F\le a\log X+O(1)\)，且 \(\int\Phi_L\le Q(X)\)。代入 (18)，\(R=X/3\)，\(v=0\)。
若 (17) 成立，则 \(F'\le4b\) 直接给出 (18)，用 \([0,X]\) 本身即可。

(18) 也给出一个对长热尾的必要下端。无共同隙时，对任意长度 \(R\to\infty\) 的区间列，若 \(\sup_J F\le C\log R\)，则
\[
  \int_J e^F\Phi_L\ \ge\ R^{1-o(1)},\qquad
  \sup_J F+\log\left(1+\int_J b+\sup_J F\right)
                           \ \ge\ (1-o(1))\log R .              \tag{19}
\]
这里 \(o(1)\) 容许依赖表与固定的 \(C,L\)。尤其当 \(\int_J b=R^{o(1)}\) 时，
\(\sup_J F\ge(1-o(1))\log R\)。式 (19) 不含跨越整数的尾上确界，允许 \(J\) 后面出现任意压力尖峰。
