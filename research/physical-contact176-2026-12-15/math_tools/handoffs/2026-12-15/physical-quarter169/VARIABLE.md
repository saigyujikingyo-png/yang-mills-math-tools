# 逐层选择热圆、平移与符号路径

## 1　不同分母可以连续换层

沿用 [QT1–4](TURN.md)。令
\[
  q_n\in\{2,4,8,12,16,\ldots\},\quad q_{n+1}\le16q_n,\quad
 a_n=2/q_n,\quad p_n=q_n/(q_n-1),\quad
 Y_n=(Z_n(a_n)^{q_n}/Z_n(2))^{1/(q_n-1)} .
\]
这里 \(a_n\) 只指**时长**。所有分母在实表上使用。若依表选择，对任一有限前缀只要有限个分母。预先固定 \(q_0\) 时，候选在每层也只有有限个，不必根据原格样本改变时钟。

写 \(A_n=16a_{n+1}\)，从 \(Z_n(A_n),Z_n(32)\) 两点取对数割线，将其零点截距的指数记为 \(\widetilde Y_n\)。于是
\[
 \begin{aligned}
 s_{n+1}^{p_{n+1}}Y_{n+1}&\le \widetilde Y_n=Y_n-D_n,\quad D_n\ge0,\\
 D_n&\ge \eta_{q_{n+1}} v_n,\qquad v_n=X_n(1)-X_n(2).
 \end{aligned}\tag{QT5}
\]
首行由 QT2–3 及 \(A_n\ge a_n,\ 32\ge2\) 直接成立。第二行仍按 QT4。此时权
\[
 W_n(t)=p_n(t-a_n)_+-{(t-2)_+\over q_n-1}
        -p_{n+1}(t-A_n)_++{(t-32)_+\over q_{n+1}-1}.
\]
它先在 \([a_n,32]\) 上凹，再回到零。\(W_n(2)=\min(2,30/(q_{n+1}-1))\) 仍然成立。由 \(Y_n\ge X_n(1)\) 即得。

取 \(s_n\le r_n\) 如 QT1，固定起层 \(m\)。令
\[
 Q_m=1,\qquad Q_N=\prod_{n=m+1}^{N}s_n^{p_n},\qquad
 H_n=Q_n\min_{m<j\le n+1}\eta_{q_j}.
\]
对每一有限前缀均有
\[
 Q_NY_N+\sum_{n=m}^{N-1}Q_nD_n\le Y_m,\qquad
 \sum_{n=m}^{N-1}H_n v_n\le Y_m. \tag{QT6}
\]
从而
\[
 \boxed{\quad \sum_{n\ge m}H_n=\infty
       \quad\Longrightarrow\quad \text{同一物理表严格初值，}
                 b_n\to0,\quad\inf_\xi\Delta_\xi>0.\quad} \tag{QT7}
\]
若前缀平均的下极限严格正，必有 \(\sum_{j=m}^n v_j\ge c(n+1-m)-C\)。因 \(H_n\) 非增，部分求和使 QT6 第二式左侧至少为 \(c\sum_{n=m}^{N-1}H_n-C\)，矛盾。故 \(v_n\) 的前缀平均下极限为零，\(\log(1+v_n)\le v_n\)；再用[前缀定理 (18)](../../2026-12-14/physical-propagate107/PREFIX.md)。有限个初始层不影响结论。没有给任何单层自动分配全体积精度。

**反例边界。** 单用 QT6，权不可随意扩大。\(s_n=1,\ q_n=4(n+1)^2\) 时，\(\sum H_n<\infty\)。形式上取 \(v_n=1,\ D_n=\eta_{q_{n+1}},\ Y_n=2+\sum_{i\ge n}D_i\) 即满足 QT5–6 而 \(v_n\) 从不小。它只是数列，未满足真实谱与换轴。下节用真实谱回收平移费的一部分。

## 2　再留一部分真实降温量

令 \(C\ge1\) 为[中心三角比较 T10](../../2026-12-14/physical-flataudit103/TRIANGLE.md) 的绝对常数，\(\alpha=1/(2C)\)。若 \(q_{n+1}\le8q_n\)，有 \(2a_n\le A_n\)。这时
\[
 L_n:=\log(Y_n/\widetilde Y_n)
 \ge z_n(a_n)+z_n(2a_n)-2z_n(3a_n/2),\qquad
 {D_n\over Y_n}\ge\alpha (1-r_n). \tag{QT8}
\]
确实右侧热差在 \([a_n,2a_n]\) 以峰高 \(a_n/2\) 的单位斜率三角形积分 \(z_n''\)。该处 \(W_n=p_n(t-a_n)\)，逐点足够。取指数后，T10 控制时长 \(a_n\) 的非零标记概率，平移亏量不超过这概率的两倍。更一般令
\[
  \alpha_n=\alpha\min(1,(2A_n/a_n-2)_+).
\]
有 \(D_n/Y_n\ge\alpha_n(1-r_n)\)。若 \(a_n\le A_n<2a_n\)，在 \(3a_n/2\) 比较两个帐篷即可。此点 \(W_n\ge \min(a_n/2,A_n-a_n)\)，因 \(A_n\le 3a_n/2\) 时
\(W_n=p_n a_n/2-p_{n+1}(3a_n/2-A_n)\)
且 \(p_{n+1}\le p_n\)。若 \(A_n>3a_n/2\) 则只保留第一项。由凹性完成。

给定 \(\epsilon\in(0,1]\)，可逐层任取 \(0\le\theta_n\le(1-\epsilon)\alpha_n\)。令
\[
 B_n(r)=1-\theta_n+\theta_n r,\quad
 Y'_n=B_n(r_n)Y_n,\quad
 T_n(s)={s^{p_n}\over B_n(s)},\quad
 Q'_m=1,\qquad Q'_N=\prod_{i=m+1}^{N}T_i(s_i).
\]
\(T_n\) 非减且至多一。下端 \(s_n\) 只用在单调的一侧。
\[
 \begin{aligned}
 T_{n+1}(s_{n+1})Y'_{n+1}&\le r_{n+1}^{p_{n+1}}Y_{n+1}
        \le Y_n-D_n\le Y'_n-\epsilon D_n ,\\
 Q'_N Y'_N+\epsilon\sum_{n=m}^{N-1} Q'_n D_n&\le Y'_m.
 \end{aligned} \tag{QT9}
\]
于是 QT7 可把 \(Q_n\) 换成较大的 \(Q'_n\)。若尝试把 \(p_n\) 的幂直接换成 \(p_n-\theta_n\)，先要核对方向。加权几何均值不超过 \(B_n(s)\) 给出的是 **\(T_n(s)\le s^{p_n-\theta_n}\)**。要使用这个简化须另付二阶余量。确切说，当 \(s_n=1-c_n,\ 0\le c_n\le1/2\)，有
\[
 (p_n-\theta_n)c_n\le -\log T_n(s_n)
              \le(p_n-\theta_n)c_n+2c_n^2.\tag{QT10}
\]
这是 \(\sum_{j\ge1}(p_n-\theta_n^j)c_n^j/j\)。若 \(\sum c_n^2<\infty\) 两种乘积只差有界正因子。若仅 \(c_n\to0\)，用严格的前缀余量即可。

**固定分母两种情形。**

* 小分母只用 QT7。若至少一个固定 \(q\) 有
  \[
  \sum_{n=m+1}^N-\log s_n\le (1-1/q)(\log N+\log\log N)+O(1)
   \quad(N\gg1), \tag{QT11}
  \]
  则 \(\sum Q_n=\infty\)。例如 \(q=4,8,16\) 的三项前系数分别为 \(3/4,7/8,15/16\)，短时间分别为 \(1/2,1/4,1/8\)。对同一个 \(q\)，若 \(c_n\to0\)，下极限版本
  \[
        \liminf_{N\to\infty}{1\over\log N}\sum_{m<n\le N} c_n
                         \le 1-1/q \tag{QT12}
  \]
  也够。取 \(\theta_n=\alpha/2\)，在实现下极限的列上 \(-\log Q'_N\le (1-\epsilon')\log N\)，故 \(N Q'_N\) 无界。\(c_n\to0\) 时 \(m\) 可预先移到 \(c_n\le1/2\) 成立的位置。
* 固定充分大的 \(4\mid q\)，如 \(1/(q-1)<\alpha/2\)，QT12 右侧的 \(1-1/q\) 可换成 **一**。同样取 \(\theta_n=\alpha/2\)，此时 \(p_n-\theta_n<1\)。这是换取了更短的真实圆和更小的真实平移，绝不等于在 \(t=1\) 上放宽同一个观测的常数。判据另有逐层有界费版本，即从充分晚处要求 \(\sum\prod T_i(s_i)=\infty\)，无需 \(c_n\to0\)。
