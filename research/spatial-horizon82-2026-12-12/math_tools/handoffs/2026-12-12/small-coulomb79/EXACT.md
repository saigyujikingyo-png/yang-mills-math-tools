# 保留整张跨根表的内域变体

本页是 [OUTER 第 4 节](OUTER.md) 的加强，不改变 [RETURN (A27)](RETURN.md) 的误差阶。除 \(\eta\) 外取相同常数。允许把管径放宽到
\[
      \eta=\varepsilon h_0,\qquad h_0=h^{1/15},
\]
其中 \(\varepsilon>0\) 是只依赖群、度量和标架常数的充分小固定数。下文不使用小量 \(\eta^2/h_0\)。三条轴中仍只标记一条。

## 1　跨根之间的二次型差额

取 [CONE (A2)](CONE.md) 的根表，
\(R=\Phi_1^+\)，\(C=C_{\rm ad}\)。令 \(A:\mathfrak t\to\mathbb R^R\) 由
\((A v)_\alpha=\alpha(v)\) 定义。对任意实数表 \(y=(y_\alpha)_{\alpha\in R}\)，
\[
 \begin{split}
 \|y\|^2-\frac{2}{C}\|A^*y\|^2
      &=\frac1C\sum_{\alpha,\beta\in R}
                    \langle\alpha,\beta\rangle(y_\alpha-y_\beta)^2\\
      &\ge c_G\sum_{\alpha\in R}(y_\alpha-\bar y)^2,\qquad
                 \bar y=|R|^{-1}\sum_{\alpha\in R}y_\alpha .
 \end{split}                                                       \tag{A30}
\]
由 (A5) 的均值式，\(\sum_{\alpha\in R}\alpha^\sharp=CJ/2\)，故根 Gram 矩阵的每一行和都是 \(C/2\)，展开平方得等式。各系数非负，因为若某对独立根内积负，它们的和也是根，然而该和在 \(J\) 上为二。又
\[
       2 A^*A=C I-
            \sum_{\beta\in\Phi,\ \beta(J)=0}\beta\otimes\beta .
\]
末项的核恰为 \(\mathbb RJ\)，因其根中含所有未标记简单根，且都在 \(J\) 上取零。因此 \(2AA^*/C\) 为非负收缩，特征值一的空间恰为常数表，得第二行。若 \(\mathfrak k=0\)，右端恒为零。否则 \(c_G\) 可取各半单因子在限制内积下的伴随常数除以全群 \(C\) 的最小值，因各因子的根平方和正是上述末项的正交块。特别 (A12) 的第一处上界实际有 (A30) 的余量，取 \(y_\alpha=w(\alpha(x))\) 即可。

## 2　不把同一圈的角改成均值

仍取 \(\theta=h_0/12,\ \mu=c\theta/m\)，内域为
\(\rho\ge h_0/4,\ D\le4\eta,\ \|R_X\|\le\delta\)。先固定足够小的 \(\varepsilon\) 使 (A6) 给 \(d(t)\ge h_0/5\)，且在 [GENERAL (1352)](../small-shape79/GENERAL.md) 的小常数条件中留固定余量。内域及 \(C\delta\) 步邻域的各圈都满足 \(D\le\rho/20\)。对 [TUBE (1360)–(1364)](../small-shape79/TUBE.md)，放宽后的 \(\eta\) 仍保证以下条件。

* 各圈上 \(|B|\le C_G\eta\le c'\theta\)。在主轴和商速度的比较中，\(c'\) 可先取足够小，故 (1354) 和 (1362) 的逆界保留。
* 短步和坐标变动对 \(t,B\) 的影响至多 \(P\delta/\theta^2=o(\eta)\)。极小化只需 \(\delta=o(\mu^5)\)。
* (A14) 给出原跨根权，内域斜率及二阶导数上端仍分别为 \(P\sqrt{d(t)},P/\sqrt{d(t)}\)，故 [SHIFT (1332)](../small-shape78/SHIFT.md) 的条件满足。

对 \(X\) 的所选标架令 \(X^k=e^p A\)，\(\|p\|\le C\delta/\mu\)。\(A\) 是 \(H\) 底表，以下 \(A\) 不再表示第一节的线性映射。设 \(g_y(A)\) 为它的各根主轴圈，\(x_y=x(g_y(A))\) 取在 \(G\) 的闭室。定义
\[
    B_\times(A)=\frac1M\sum_y
                  \sum_{\alpha\in\Phi_1^+}w(\alpha(x_y))^2 .
\]
由 (A12) 及逐圈的梯度计数，先在 \(X\) 上得到相应上端。由 (A7) 的导数估计，\((w^2)'\) 在整个区间模至多 \(P\)。利用 (A1) 与真实轴圈乘积的望远镜，直接换为 \(A\) 上的闭室坐标，得
\[
                \tfrac12\|\nabla\phi(X)\|^2
                   \ \le\ B_\times(A)+P\delta/\mu .               \tag{A31}
\]
这里虽换到一张不同的底表，误差中没有 \(\eta\)。对同一 \(A\) 的每个 \(g_y(A)=C_{t_y}e^{B_y}\)，由 (1364) 和上面的常数选择，\(|B_y|\le C_G\eta\)，且 \(d(t_y)\ge\theta\)。在 \(H\) 内共轭到半单正腔后，\(t_yJ+B_y\) 已是 \(G\) 的闭室提升，见 (A6) 后。故 \(\alpha(x_y)\) 这张跨根表恰好是 [SLOPE (1369)](../small-shape79/SLOPE.md) 第一行的完整正向角表。每个角都在 \([c h_0,2\pi-c h_0]\)，因此
\[
 \begin{split}
 \operatorname{Tr}_{\mathfrak m^V}\omega(\Delta_A)
       &\ge QD_0+\frac2M\sum_y\sum_{\alpha\in\Phi_1^+}
                                            \Phi_i(\alpha(x_y)),\\
 B_\times(A)-\operatorname{Tr}_{\mathfrak m^V}\omega(\Delta_A)
       &\le -QD_0-\kappa(E_{\mathfrak g}-E_{\mathfrak k})
                                      -Qh^{7/10}.
 \end{split}                                                       \tag{A32}
\]
\(D_0\) 为普通标量基频和。第二行对第一行逐项用 (A7)，这一步不需要把 \(t_y+\alpha(B_y)\) 换成 \(t_y\)。

## 3　核及拼接

在 [ENTRY (1370)](../small-shape79/ENTRY.md) 用
\(\mathscr V(A)=B_\times(A)-\operatorname{Tr}_{\mathfrak m^V}\omega(\Delta_A)\)。
(1371) 的证明将端点斜率移到底表时以 (A31) 代替 (1368)，所以乘性因子的对数至多
\[
        P\big(h^{71/75}+h^{251/300}+h^{89/50}+
                                      h^{277/300}\big)
                       \le P h^{251/300}.
\]
最后一项来自 \(\delta/\mu\)。此处其余电磁展开、坐标体积和频率比较都只用前述管内几何与实际磁弦上端。再用 (A32) 及同一剩余群真空上端得 (1374)。横向任意是需要该真实上端的地方。在外域 (A24) 后，额外内部根给 \(\eta/P\gg P h^{2/3}\)，而局部化费用变成 \(P\delta^2/h_0^2=P h^{277/150}\)。因 \(\varepsilon\) 固定，可以将其逆计入常数。故 (A17) 对这个更宽的内域仍成立。

这个变体也允许同时保留 (A30) 的非负梯度差额。直接用 \(y=w(\alpha(x_y))\) 时，要把平方差从 \(X\) 移到 \(A\)，工作在 \(d(t)\ge c h_0\) 的同一角段。各 \(w\) 是 \(O(P\sqrt{d(t)})\)，一阶导数是 \(O(P/\sqrt{d(t)})\)，故平方差仍只付 \(P\delta/\mu\)。
