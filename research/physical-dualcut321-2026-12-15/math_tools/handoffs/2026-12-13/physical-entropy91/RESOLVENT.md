# 不损失端点幂次的离散估计

这一页解开 [CONTACT (34)](CONTACT.md) 的二次不等式。
记
\[
 k_j=2^{-4(-j)_+-j_+},\qquad
 b_i=\begin{cases}1&D>2^is,\\
 \min\{1,B(2^is)\}&D\le2^is.\end{cases}
\]
则对每个 \(s\ge D\)，
\[
 \boxed{\displaystyle
  Q(s)\le C\sqrt{\min(1,B(s))}
       \left[(D/s)^2+\sum_{2^j s\ge D}\sqrt{k_j\min(1,B(2^js))}\right].}       \tag{38}
\]
在靠近高频的一端，指数恰为二。式中 \(\min(1,B(s))\) 的外因子单独保留，
所以即使本时长的 \(B(s)\) 远低于其他时长的值，也不需把它换成邻域上确界。

## 32　正核的比较

令 \(u_i=Q(2^i s)\) 于 \(2^i s\ge D\)，其余处 \(u_i=1\)，再令
\(T_i=\sum_j k_{j-i}u_j\)。由 \(k_{l-i}\ge k_{j-i}k_{l-j}\)，
\[
              k_{j-i}T_j\le T_i .
\]
在 \(2^i s\ge D\) 处，全部 \(2^j s<D\) 项已给出至少
\((D/(2^i s))^4/16\)。所以 (34) 给 \(u_i^2\le C b_iT_i\)。
\(b_i=1\) 时直接用 \(u_i^2\le u_i\)。于是
\[
       T_i\le\sqrt C\sum_j k_{j-i}\sqrt{b_j T_j}
            \le\sqrt{C T_i}\sum_j\sqrt{k_{j-i}b_j}.
\]
消一份平方根即得 (38)。常数只用 (34) 的常数和几何尾。
若 \(D\) 随最终考察的 \(s\) 变化，对给定 \(s\) 的整张表仍用同一个 \(D\)。

## 33　四次端点以及可达到的对数

例如 \(D\) 固定，\(B(s)=O(s^{-4})\) 时，
\(Q(s)=O_D(s^{-4}\log(2+s))\)。
若另有 \(\sum_{j\ge0}2^{2j}\sqrt{B(2^jD)}<\infty\)，则
\(Q(s)=O_D(s^{-2}\sqrt{B(s)})\)。离开二分格点时用
\(t^2 P(t,\infty,\infty,\infty)\) 单调来控制邻近一档，见
[P3](../../2026-12-12/physical-thermal85/PRESSURE.md)。
即 \(B(t')\le(t'/t)^2 B(t)\) 对 \(t'\ge t\)。

仅从 (34) 不能去掉四次端点的对数。取 \(s_i=D2^i\)，
\(u_i=(i+1)2^{-4i}\)、\(b_i=2^{-4i}\) 于 \(i\ge0\)，其余皆为一。
此时
\[
         T_i\ge\sum_{j=0}^i 2^{-4(i-j)}(j+1)2^{-4j}
              =2^{-4i}(i+1)(i+2)/2,\qquad
         u_i^2\le2 b_i T_i .
\]
甚至可以用 \((D/s_i)^4\) 代替负指标尾。这个数列只检验离散估计，
没有四维 Wilson 实现。
