# 原跨根权的斜率

在 [LINE (1301)](LINE.md) 中另要求轴绕圈两簇的内部圆角径至多 \(C\eta\)。即使原先只检查一根绕圈，所有其他根的变化仍为 \(O(P(L)\delta)\)，允许相应增加固定常数。本页不限制另外两个方向。使用 [WEIGHT (W2)–(W4)](../small-coulomb78/WEIGHT.md) 与 [WALL (W8)–(W10)](../small-coulomb78/WALL.md) 的同轴平均，也可取满足以下条件的任一实权。令
\[
 \begin{split}
 c_i&=\frac{\sqrt V}{m\sqrt{C_{\rm ad}}},\qquad
 r(g)=2c_i\sum_{a\le n<b}\ell(x_a-x_b),\qquad w=\ell',\\
 \phi(X)&=\frac1M\sum_{\text{轴线 }y}r(U_y(X)),\qquad
 |\ell^{(j)}(t)|\le P(L)d(t)^{3/2-j},\quad j=1,2,3 .
 \end{split}                                                       \tag{1335}
\]
轴线共 \(M\) 根，各绕圈任选同轴基点。只要求在内域及其 \(C\delta\) 邻域按此公式，在外部可用任意全局 \(P(L)\)-Lipschitz 规不变延拓。在实际的 (W8) 中两簇直径与跨角之比为 \(O(\eta/\theta)\)，故此处没有卷积改动。

## 1　逐圈的恒等式

对一圈 \(g\)，写
\[
  t=\frac1n\sum_{a\le n} x_a-\frac1k\sum_{b>n}x_b,\qquad
    x_a-x_b=t+\tau_a-\sigma_b,\qquad
                    \sum_a\tau_a=\sum_b\sigma_b=0 .
\]
实角的各簇跨度至多 \(C\eta\)。否则某簇跨度至少 \(2\pi-C\eta\)，另一簇落在剩余弧上，与跨角下端矛盾。因此
\(|\tau_a|+|\sigma_b|\le C'\eta\)，\(d(t)\ge\theta/2\)。
从这里起 \(a\) 遍历前簇，\(b\) 遍历后簇。令
\(w_{ab}=w(x_a-x_b),\ \bar w=(nk)^{-1}\sum_{a,b}w_{ab}\)。
精确有
\[
 \begin{split}
 b_i(g):=\frac{m}{2M}|\nabla r(g)|^2
    &=\frac1N\left\{\sum_a\left(\sum_b w_{ab}\right)^2+
                   \sum_b\left(\sum_a w_{ab}\right)^2\right\},\\
 \sum_{a,b}w_{ab}^2-b_i(g)
    &=\frac1N\left\{
       \sum_a\sum_{b<b'}(w_{ab}-w_{ab'})^2+
       \sum_b\sum_{a<a'}(w_{ab}-w_{a'b})^2\right\}.
 \end{split}                                                       \tag{1336}
\]
确实对角速度 \(u\) 的度量为
\(|u|^2=(2N/C_{\rm ad})\sum_a u_a^2\)
（此处和遍历全部 \(N\) 个角），由全部有序根的平方和得到。对角的一阶系数是
\(2c_i\sum_b w_{ab},\ -2c_i\sum_a w_{ab}\)，总和为零。代入 \(m c_i^2 C_{\rm ad}/M=1\) 即为第一式。第二式为按行、列各用一次平方差恒等式。

这里即使同簇中有重根，公式仍按连续梯度成立。为明确正则性，实角排序在局部按同簇置换；同簇重根处角导数系数相等。简单谱处的梯度和 \(g\) 在同一本征基中对角。各角系数至多为 \(P(L)\sqrt{d(t)}\)，同簇差至多为
\(P(L)|e^{ix_a}-e^{ix_{a'}}|/\sqrt{d(t)}\)，跨簇差也满足相同的弦长上端，由跨角下端与 \(d(t)\) 可比。对于两个足够近的圈，先以闭室角的 Lipschitz 上端比较同序系数，再把梯度矩阵写成两套本征基间的混合矩阵元。系数差乘本征基内积以刚才的弦长界控制，剩下的是两矩阵之差及其角表之差。这给右平凡化梯度的局部 Lipschitz 常数 \(P(L)/\sqrt\theta\)。简单谱可由短的解析测地逼近延拓到重根处。具体可选初点简单的近邻测地，其谱判别式沿测地解析且不恒零，只有有限个零点，分段积分梯度后取极限即可。

绕圈乘积的两次导数按乘法法则至多为 \(P(L)\)。将梯度嵌到电弦环境还要乘每条边的基矩阵，额外导数至多为 \(P(L)\)。因此 (1335) 满足 [SHIFT (1331)](SHIFT.md)，可取
\(M_2=P(L)/\sqrt\theta\)，且
\[
             b(X)=\tfrac12|\nabla\phi(X)|^2
                     =\frac1M\sum_y b_i(U_y(X)) .
                                                                    \tag{1337}
\]
因为不同轴线没有公共边，而同一轴线的 \(m\) 根边各给一份共轭等距的圈梯度。这里直接用原场求导。

## 2　中心化方向与簇内方向

在两簇均已对齐的基中，\(J\) 见 (1300)。沿 \(J\) 每个跨根的速度是一。故右平凡化梯度在 \(\mathbb R J\) 上的投影为
\(c_i C_{\rm ad}\bar w J\)，其余部分记为 \(g'\)，属于
\(\mathfrak{su}(n)\oplus\mathfrak{su}(k)\)，没有破缺方向。由 (1335) 和一阶差求和为零，
\[
 \begin{split}
 |\bar w-w(t)|&\le P(L)\eta^2/d(t)^{3/2},\qquad
             \|g'\|\le P(L)\eta/\sqrt{d(t)},\\
 b_i(g)&=\frac Q2\bar w^2+\frac{m}{2M}|g'|^2
                  =\frac Q2 w(t)^2+O(P(L)\eta^2/d(t)).
 \end{split}                                                       \tag{1338}
\]
末式使用 \(|w(t)|+|\bar w|\le P(L)\sqrt{d(t)}\)。在 \(k=1\) 情形仅有 \(\mathfrak{su}(N-1)\) 一个簇内方向。保留 \(g'\) 的正交性很重要，不能把其范数直接作为能量误差。

现在取 (1307) 的代表 \(X=e^p A\)，并令 \(t_A\) 为 \(A\) 的任一指定根 \(i\) 轴圈的上述 \(t\)。所有 \(X\) 的轴绕圈与相应的 \(A\) 绕圈相差至多 \(P(L)\delta/\mu\)。在 \(A\) 上不同平行线共轭后相差至多 \(P(L)\delta\)，由 (1319)。所以
\[
 \boxed{\quad
     \left|b(X)-\frac Q2 w(t_A)^2\right|
        \le P(L)(\eta^2/\theta+\delta/\mu)
                  \le P(L)h^{797/1000}.
 \quad}                                                            \tag{1339}
\]
这还使用 \((w^2)'=2ww'\) 有 \(P(L)\) 上端。若想逐边读斜率，以 \(\nabla^R\) 记右平凡化。对每根 \(i\) 向边，
\[
 \begin{split}
  \nabla^R_e\phi(X)
     &=\frac{c_i C_{\rm ad}}M w(t_A)J+g'_e+\mathfrak e_e,\qquad
          g'_e\in\mathfrak{su}(n)\oplus\mathfrak{su}(k),\\
  |g'_e|&\le P(L)\eta/\sqrt\theta,\qquad
  |\mathfrak e_e|\le P(L)
         \big(\eta^2/\theta^{3/2}+\delta/(\mu\sqrt\theta)\big).
 \end{split}                                                       \tag{1340}
\]
先由 (1331) 的右平凡化版本把斜率从 \(X\) 移到 \(A\)，再在每根边的始点用绕圈公式。\(A_e\in H\) 的搬运固定 \(J\) 并保持两个簇内李代数，故 \(g'_e\) 可按 \(A\) 的同块部分取。其余两轴的梯度为零。特别地，(1340) 并未说仅由 \(U(1)\) 行可以逐步线性替代原斜率而不收取 \(g'_e\)。在定向核中先用完整斜率作 (1332)，再取 (1339)，使 \(g'_e\) 只按平方计入。
