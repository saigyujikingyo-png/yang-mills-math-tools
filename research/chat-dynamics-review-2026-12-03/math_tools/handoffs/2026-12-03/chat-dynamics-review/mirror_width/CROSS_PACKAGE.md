# 与 mirror-axis 的同源组合：整时空旧半空间的新增份额

本节只整合两份已给出的估计，不主张获得新的晚阶动力学输入。采用 `mirror-axis` 固定版 `90ed7a23426118a26f30f19294134fd08e909d19` 的 WIDTH(1)，以及 `mirror-width` 固定版 `e90768aa2b641eba45eb1f99927955f40f7fd57a` 的 ODD(D)。两份长证明的上游整片 Markov、斜反射和联合谱前提均须保留。

固定同一真正无限格、平移不变 Wilson Gibbs 态，`2≤β≤3`，原符号剪切 `v=sgn(p_xz−p_yz)`，`m=aPv+bP²v`，`D=||m||²>0`。令 `L=2^50000000`，`W=2L`，`g` 是 `m` 在中央 `[-L,L]^3` 内规范不变、交换奇有限多项式空间上的最优正交投影。则

\[
 \|m-g\|\le\epsilon\sqrt D,\quad \epsilon\le2^{-40000}<.001,
 \qquad \|g\|\le\sqrt D.
\]

这张中央支架的各轴端点宽至多 `2L=W`，且 `|x−y|≤W`，符合 ODD 的共同宽度。中央片规范不变词的原路径 `L²` 范数与其时间反射物理范数相同。

若旧信息 `A` 包含于距该支架至少 `4W` 的旧 `z` 半空间，则即使 `A` 读取该侧的全部时间，仍有

\[
 \|\Pi_Ag\|^2\le .082\|g\|^2,
 \qquad \|\Pi_Am\|\le(\epsilon+\sqrt{.082})\sqrt D.
\]

若 `J` 包含 `A` 和中央盒，则投影嵌套给

\[
 \frac{\|(\Pi_J-\Pi_A)m\|^2}{D}
 \ge1-\epsilon^2-(\epsilon+\sqrt{.082})^2
 >1-10^{-6}-.288^2
 =.917055.
\]

其中 `sqrt(.082)<.287`。论证直接对中央波 `m` 与其近似 `g` 用三角和嵌套投影，不使用一般错误的 `Π_A E[Y|X_0]=Π_A Y`。因此旧信息不必局限在中央片。这一点不同于 mirror-axis ADJACENT 中 `.9998` 的更紧邻结果。

范围仍是两个固定格步、指定符号源、巨大充分宽度及真正无限格。不能将本结论直接移给有限热圆、无界晚阶、Ward 重整化源或连续极限。它是对已付成本的改进组合，不是质量间隙认证。

- [mirror-axis WIDTH](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/90ed7a23426118a26f30f19294134fd08e909d19/research/mirror-axis-2026-12-03/math_tools/handoffs/2026-12-03/mirror-axis/WIDTH.md)
- [mirror-width ODD](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e90768aa2b641eba45eb1f99927955f40f7fd57a/research/mirror-width-2026-12-03/math_tools/handoffs/2026-12-03/mirror-width/ODD.md)
