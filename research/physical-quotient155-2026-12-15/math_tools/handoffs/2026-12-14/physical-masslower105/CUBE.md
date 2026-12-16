# 立方空间的三时长压强上端

本页只用 [共同实表与 (P2)、(P3)](../../2026-12-12/physical-thermal85/PRESSURE.md)、[同序号比较 (R2)](../../2026-12-12/physical-thermal85/ROOTS.md) 和 [换轴 (X1)、(X2)、(X4)](../../2026-12-12/physical-thermal85/RECTANGLES.md)。保留全部 Gauss 重数，真空能量按每个空间的实际首根归零。每只有限盒先取原细化，再沿原外盒提取，所有操作在同一张第二层相容表上进行。

设 \(Z_t\) 是空间 \(u^3\)、时间 \(tu/2\) 的普通配分，已扣同一全无限密度。写
\[
 X=Z_1^2/Z_2,\qquad D=Z_1Z_3/Z_2^2-1,\qquad
 \epsilon=\sqrt{X D},\qquad b=u^4P(\infty,u,u,u).
\]
两个比值都可在扣减前读，也可先在这个空间除真空。对**每个** \(X\ge1\)、\(D\ge0\) 有
\[
 \boxed{\quad 0\le b\le294\left[2\log(1+\epsilon)+\log(1+6\epsilon^2)\right]
              \le1764\log(1+\epsilon).\quad}                       \tag{1}
\]
在 \(0\le\epsilon\le1/32\) 可改成 \(b\le644\epsilon\)。
第 89 轮 [THREE (19)](../../2026-12-13/physical-seed89/THREE.md) 用同一 \(\epsilon\) 时须先有 \(X^3\epsilon\le1/64\)。这里把高能尾随横轴扩张的代价留到与整个前部作比，因而不需要那项小量。门槛中仍有 \(\sqrt X\)，不能从相对误差 \(D\) 很小直接推出 \(b\) 很小。

## 1　只在较短的时间上控尾部

用 \(u\) 作单位。令 \(\rho=11/10,\ r=2\rho-1=6/5\)。第 \(j\) 个空间有 \(j\) 条边长 \(\rho\)，其余 \(3-j\) 条长 1。记有序真空以上能级为 \(E_{j,i}\)，
\(S_j(s)=\log\sum_i e^{-s E_{j,i}}\)，这里 \(s\) 是以 \(u\) 为单位的实际时间。初表令
\[
 w_i=e^{-E_{0,i}/2},\quad A=\sum_i w_i,\quad B=\sum_i w_i^2,\quad
 k=A/B,\quad y_i=k w_i.
\]
于是 \(k\ge1,\ X=A^2/B,\ \sum y_i=\sum y_i^2=X\)，
\[
 \sum_i y_i(y_i-1)^2=XD=\epsilon^2,\qquad
 k-1\le\epsilon,\qquad S_0(1)=\log X-2\log k.                       \tag{2}
\]
第二式只留一根真空。取 \(m=\#\{i:y_i>1/2\}\)，则
\[
 \sum_{i>m}w_i\le4\epsilon^2,\qquad
 m-X=\sum_{i\le m}(1-y_i)^2-\sum_{i>m}y_i(2-y_i)\le2\epsilon^2.
\]
以下各空间保留**同一序号截点**，不要求本征向量对应。

第 \(j\) 步伸一根单位边，另两根为 \(Y,Z\)。令
\[
 g_j(a)=aYZ[P(\infty,a,Y,Z)-P(\infty,\infty,Y,Z)].
\]
(X2) 给 \(S_j(1/2)\le r^j\log X\)。(X1) 给
\(g_j(1/2)-g_j(1)\le g_j(1/2)-g_j(1)/2\le S_j(1/2)\)。
因 \(g_j\) 凸非增，
\(g_j(1/2)-g_j(\rho)\le r[g_j(1/2)-g_j(1)]\)。
在 (R2) 取左端 \(1/2\)，得
\[
 E_{j+1,i}\ge r^{-1}E_{j,i}-(r-r^{-1})r^j\log X,
 \qquad E_{j,i}\ge r^{-j}E_{0,i}-(r^j-r^{-j})\log X .               \tag{3}
\]
最后一式按 \(j\) 归纳。只在 \(s_j=r^j/2\) 取热权，恰使初表时间为 \(1/2\)。对 \(0\le j\le3\)，\(s_j<1\)，且
\((r^{2j}-1)/2\le( (6/5)^6-1)/2<1\)。于是
\[
 \sum_{i>m}e^{-s_j E_{j,i}}\le X^{(r^{2j}-1)/2}\sum_{i>m} w_i
                  \le 4X\epsilon^2 .
\]
前 \(m\) 根各至多一。因此
\[
 S_j(1)\le S_j(s_j)\le \log X+\log(1+6\epsilon^2)=:L.            \tag{4}
\]
在更长时间上直接对 (3) 取指数，会为 \(\log X\) 付更大的系数。这里从短时刻起用的是首根归一后的单调性。

## 2　将同一个上端沿三根轴相减

记 \(W_j=L-S_j(1)\ge0\)，\(d=\rho-1/\rho=21/110\)，\(q_j=(\rho-s_j)/(1-s_j)\)。由 (X1)、(P3) 和 \(S_j\) 的凸性，
\[
 \begin{split}
 S_{j+1}(1)&=S_j(\rho)+\rho g_j(1)-g_j(\rho)\\
            &\ge q_j S_j(1)-(q_j-1)S_j(s_j)+d g_j(1),\\
 W_{j+1}+d g_j(1)&\le q_j W_j\quad (j=0,1,2).
 \end{split}                                                        \tag{5}
\]
从 \(b\) 逐条放开单位边，用 (X4) 的因子 \(1/[\rho(1-\rho^{-2})]=d^{-1}\) 将后两份的无限轴改读为 \(\rho\)，得
\[
 b\le g_0(1)+d^{-1}g_1(1)+d^{-2}g_2(1)
 \le d^{-3}q_0q_1q_2 W_0.
\]
第二步将 (5) 从末行向前代入，用 \(d<1<q_j\) 及 \(W_3\ge0\)。因
\(d^{-3}q_0q_1q_2=(110/21)^3(6/5)(5/4)(19/14)<294\)，(2) 即给 (1)。末式用 \(1+6\epsilon^2\le(1+\epsilon)^4\)。小量界由 \(294(2+6/32)<644\) 即得。

## 3　一次尺度与反向必要条件

设 \(M\ge1\)，把三根空间边从 1 伸到 \(M\)，热时间固定为 1。按 [THREE (20)](../../2026-12-13/physical-seed89/THREE.md) 沿每轴只付所在空间的首指数，
\[
 \log K(u;(Mu)^3)\le\log X+M^3 b.                                \tag{6}
\]
若采用 [ROOF](../../2026-12-13/physical-spectral92/ROOF.md) 及 [BRIDGE](../physical-roofaudit100/BRIDGE.md) 的所有上游假设，固定可用的 \(\nu>0\)，记其足够大门槛为 \(M_0\)。不存在全部指定相的共同正隙时，在该表上对每个 \(u\) 必有
\[
 \boxed{\qquad D\ge c_\nu X^{-(1+6/\nu)}.\qquad}                  \tag{7}
\]
确实取 \(M=L_*X^{1/\nu}\)，其中 \(L_*\ge\max(M_0,2)\) 固定。由逆否及 (6)，\(b>\nu\log L_*/M^3\)，再用 (1) 及 \(\log(1+\epsilon)\le\epsilon\)，可取
\(c_\nu=(\nu\log L_*/(1764 L_*^3))^2\)。这只是一个真实热圆的必要读数，没有证实任何实际 \(D\) 通过门槛。也可直接用 [第 89 轮 LINEAR](../../2026-12-13/physical-seed89/LINEAR.md) 取 \(\nu=1\)，仅需该文的前提。
