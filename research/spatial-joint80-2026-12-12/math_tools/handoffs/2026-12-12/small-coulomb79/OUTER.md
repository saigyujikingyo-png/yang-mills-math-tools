# 原群电步在中心井补空间的上端

采用 [CONE](CONE.md)、[SLOPES](SLOPES.md) 的单连通 \(G\)、中心步 \(z\ne1\)、指定轴 \(i\)、标记 \(J\) 和 \(h_0=h^{1/15}\) 等尺度。用 [TRANSFER (1002)](../small-flat71/TRANSFER.md) 的全边正核 \(B_h\) 与原电归一。记
\[
    F_0=\dim G \sum_p\omega(\ell_p),\quad
       \Lambda=e^{-F_0},\quad E=\kappa E_{\mathfrak g},\quad
            \lambda_0=\Lambda\exp(-E+O(P\kappa^2)).
\]
这里 \(\ell_p\) 是普通空间标量 Laplace 的本征值，\(\omega(t)=2\operatorname{arsinh}(\sqrt t/2)\)。真空式用 [REDUCE (12)](../spatial-shape72/REDUCE.md) 的首阶。在所有中心井外工作，
\[
  {\cal B}=\bigcup_{\epsilon\in Z(G)^3}{\cal B}_\epsilon,\quad
  {\cal B}_\epsilon=\{d_\epsilon\le b_0\},\qquad
   {\cal O}={\cal B}^c,\qquad r_0/P\le b_0\le P r_0 .
\]
可直接取 \(b_0=r_0\)，\(d_\epsilon\) 如 [ROOTS (1019)](../small-flat71/ROOTS.md)。用 \(g_y(X)\) 表第 \(y\) 根轴向平行线从固定起点出发的绕圈，\(g=g_0(X)\)。未写角的基点时，\(\rho,D,x\) 均取在 \(g\) 上。置
\[
    \phi(X)=M^{-1}\sum_y a(g_y(X)),\qquad
    K_\pm(X,Y)=B_h(X,Y)\exp\{\pm(\phi(X)-\phi(Y))/h\}.                \tag{A16}
\]
\(a\) 见 (A15)，\(M=V/m\)。则对两种符号有
\[
 \boxed{\quad
     \|1_{\cal O}K_\pm1_{\cal O}\|
                 \le\Lambda \exp(-E-c h^{7/10}).
 \quad}                                                            \tag{A17}
\]
这里使用 [ENTRY (1374)](../small-shape79/ENTRY.md) 的内域结论。下文单独证明外域界并核对支架。在原群上两横向绕圈均自由。

## 1　整圈的一阶和二阶

用原群矩阵实环境中的磁弦
\(R_X=(P_f(X)-I)_f\)，\(C_X\) 表其关于 \(Y=e^\xi X\) 的一阶导数，\(D_X=C_X^*C_X\)。保留
\[
                 \|R_X\|,\ \|R_Y\|,\ \operatorname{dist}(X,Y)
                             \le\delta .                            \tag{A18}
\]
所删子核在 \(K_\pm\) 中的范数至多 \(\exp(P-c h^{-1/50})\)，全核范数至多 \(e^P\)，因 \(\phi\) 为全局 \(P\)-Lipschitz 类函数平均，可按 [CURVATURE (C1)](../small-coulomb77/CURVATURE.md) 先用部分电价吸收线性距离，再取行列和。记保留子核为 \(K_{\pm,0}\)。

若 \(\rho\ge r_0/2\)，则在 (A18) 的支架，\(\zeta=\nabla\phi(X)\) 以右平凡化读时满足
\[
 \begin{split}
 |\phi(Y)-\phi(X)-\langle\zeta,\xi\rangle|
            &\le P h^{-1/100}\delta^2/\sqrt\rho,\\
 \|C_X\zeta\|&\le P h^{-1/100}\delta/\sqrt\rho,\\
 \tfrac12\|\zeta\|^2
       &=\frac m{2M^2}\sum_y\|\nabla a(g_y(X))\|^2
         \ \le\ U_i(g)-cD/m+P(h^{2/3}+\delta).
 \end{split}                                                       \tag{A19}
\]
第一式用沿步的二阶导数界 (A15)。各平行圈在共轭后相差 \(P\delta\)，逐次换序支付条带面弦即可。沿电步的扰动也在 \(P\delta=o(r_0)\) 之内，所以 \(\rho\) 始终可比。第二式用到，任一轴边的速度正是由该边起绕一周所得群元处的右平凡化梯度除以 \(M\)。此式由圈函数为类函数以及边乘积的微分直接得出。同一横向面上只有两条轴边有速度。用横边共轭搬回，两个圈相差一排面，梯度差由 (A15) 上控。在真实有序面微分中，反向边的速度还可能多乘一次该面的伴随搬运，费用至多 \(P\delta\)。这与 [第 78 轮 WALL (W11)](../small-coulomb78/WALL.md) 一致。第三式因各线不共享边，线内各速度模相同，再对 (A15) 平均。最后把 \(U_i,D\) 换回同一基圈，只付 \(P\delta\)，由 (A1) 及单色势的 Lipschitz 性。

若还有 \(D<\rho/40\)，每个平行圈在 \(D\le\rho/20\) 区，原始跨根公式成立。由 (A4) 基圈各跨根角 \(\alpha(x)\) 到两端的距离至少 \(0.95\rho\)，其他平行圈至少 \(r_0/3\)。所以
\[
       \tfrac12\|\zeta\|^2\le
          2\sum_{\alpha\in\Phi_1^+}
                \{\Phi_i(\alpha(x))-p(\alpha(x))\}+P\delta .        \tag{A20}
\]
确实对 (A12) 第一式用 \(w(u)^2\le 2(\Phi_i(u)-p(u))\)。即使位于低端的开启区或零斜率区，此式仍成立，因为 \(|p|=o(\Phi_i)\) 已在 \(d(u)\ge r_0/4\) 成立。该区域内 \(\|p'\|\le P\)，因而可把整张表换回基圈，费用在末项内。

## 2　有向行估计和原谱表

取 [CURVATURE (C3)](../small-coulomb77/CURVATURE.md) 的正权 \(W(X)\) 和正则化函数 \(f\)，均在原右平凡化坐标上。对 \(\rho\ge r_0/2\) 有
\[
   \log\frac{\int K_{\pm,0}(X,Y)W(Y)\,dY}{W(X)}
    \le \tfrac12\|\zeta\|^2-\tfrac12\operatorname{Tr}\omega(f(D_X))
                                    +P h^{97/100}/\rho .           \tag{A21}
\]
这里按 [第 78 轮 OUTSIDE (O3)](../small-coulomb78/OUTSIDE.md) 保留符号，Gaussian 完成平方后的线性项由 (C6) 付掉，剩 \(C\|C_X\zeta\|^2/\sigma\)。因此 (A19) 给的两项新增费用仅为
\[
      P\left(
      \frac{h^{-1/100}\delta^2}{h\sqrt\rho}+
                      \frac{h^{-2/100}\delta^2}{\sigma\rho}\right)
                           \le P h^{97/100}/\rho .
\]
这一步不另乘二。若 \(\rho<r_0/2\)，本行所有平行圈及其短步沿途角径都在 \(3r_0/4\) 以下。由 (A7) 及 (A15) 的卷积式，\(a\) 在此域局部常值，因为卷积球中每个角仍在 \(r_0\) 以下。因此本行倾斜因子恰为一，可在 (A21) 用 \(\zeta=0\)，并把最后一项改为 \(P h^{97/100}\)。

在任一轴上，若所选的伴随角子表为 \(\Gamma\)，绝对角代表均满足 \(v\ge v_*=h^{12/25}\)，按 [LOW (H1)–(H7)](../small-coulomb77/LOW.md) 和 [OUTSIDE (O4)](../small-coulomb78/OUTSIDE.md)，有
\[
    \tfrac12\operatorname{Tr}\omega(f(D_X))
      \ge F_0+\sum_{v\in\Gamma}\Phi_{\rm axis}(v)
          -P\left(h^{73/100}+\sum_{v\in\Gamma}\sigma/v\right).
                                                                    \tag{A22}
\]
这里按重数取，正负根各占一份。最低角阈值的充分条件为 \(\sigma=o(v_*^2/P)\)，现有 \(49/50>24/25\)。只在同一轴取一张表，不假定平坦场可同时对角化。

## 3　外域

令 \({\cal E}\subset{\cal O}\cap\{\|R_X\|\le\delta\}\) 为满足
\[
                         \rho\le h_0/2\quad\text{或}\quad D\ge2\eta
\]
的场。证明
\[
         \|1_{\cal E}K_{\pm,0}1_{\cal E}\|
                        \le\Lambda e^{-E-c h^{7/10}} .             \tag{A23}
\]

* 若 \(\rho<r_0/2\)，(A21) 使用无倾斜行。所有井均在补集之外，因此 [ROOTS (1020)](../small-flat71/ROOTS.md) 给至少一轴的一个伴随角达到 \(r_0/P\)，换到该轴基圈误差至多 \(P\delta\)。它大于 \(v_*\)。只取此角用 (A22) 就有至少 \(r_0/P\) 的亏损，因 \(\Phi_{\rm axis}(v)\ge cv/L\)，且 \(P\sigma/v_*=P h^{1/2}=o(r_0/P)\)。即使主轴正好在另一中心的平台上也如此。
* 若 \(\rho\ge r_0/2,\ D\ge\rho/40\)，在主轴保留全部 \(\ge v_*\) 的角。缺失的 \(U_i\) 总额至多 \(P v_*\)，对 (A19)、(A21) 与 (A22) 代入，得行对数上端
\[
      -F_0-cD/m+
          P(h^{2/3}+\delta+v_*+h^{73/100}+\sigma/v_*+h^{97/100}/\rho).
\]
此处 \(D\ge r_0/80\)，所有误差合计 \(o(D/m)\)。这一支已覆盖 (A15) 中的全部平滑带和标记的两个奇壁。
* 剩下 \(\rho\ge r_0/2,\ D<\rho/40\)。保留主轴的全部 \(Q\) 个跨角，用 (A20) 得行对数上端
\[
       -F_0-2\sum_{\alpha\in\Phi_1^+}p(\alpha(x))
                       +P(h^{73/100}+h^{97/100}/\rho) .            \tag{A24}
\]
若 \(\rho\le h_0/2\)，每项中的主真空费恰是 \(E/Q\)，因为所有跨角的 \(d\) 值至多 \(\rho\)。其余 \(Q h^{7/10}\) 和每份 \(h^{47/50}/(2\sin(\alpha(x)/2))\) 吸收全部误差，尚余 \(c h^{7/10}\)。若 \(\rho>h_0/2\)，外域中必有 \(D\ge2\eta\)。此时在 (A22) 再保留一条达到 \(D\) 的内部根，另得至少 \(\eta/P\) 的亏损，因 \(\sigma/\eta=o(\eta/P)\)。这一项大于 \(P h^{2/3}\)，故足以抵消 (A7) 中全部半单减免。

三种情形均有要求的行界。两种方向互为伴随且使用同一 \(W\)，故 Schur 检验给 (A23)。

## 4　只有主轴标记的拼接

令
\[
 \mathcal I={\cal O}\cap
          \{\|R_X\|\le\delta,\ \rho\ge h_0/4,\ D\le4\eta\}.
\]
由 (A6)，条件 [TUBE (1359)](../small-shape79/TUBE.md) 可取 \(\theta=h_0/12\)。在 \(\mathcal I\) 及其短步邻域，所有平行圈都满足 \(D\le\rho/20\)，故 (A16) 确为 [SLOPE (1366)](../small-shape79/SLOPE.md) 的未改动形式，矩阵迹对应 (A14)。在所需的 \(d(t)\ge c h_0\) 上，(A7) 满足
\[
       \tfrac Q2 w(t)^2\le Q\Phi_i(t)
                -\kappa(E_{\mathfrak g}-E_{\mathfrak k})-Q h^{7/10},
\]
因 \(0\le\gamma\le1\) 且 \(E_{\mathfrak k}\ge0\)。用 [ENTRY (1374)](../small-shape79/ENTRY.md) 得
\(\|1_{\cal I}K_{\pm,0}1_{\cal I}\|\le\Lambda e^{-E-c h^{7/10}}\)。
两个文件中方向定义反号，两符号均适用。这里使用的是在单连通 \(G\) 上允许横向任意的剩余群上端。

在好磁场上取
\[
 t_0(X)=\gamma(4\rho/h_0)\{1-\gamma(D/(2\eta))\},\qquad
 \chi_{\rm in}=\sin(\pi t_0/2),\qquad \chi_{\rm out}=\cos(\pi t_0/2).
\]
其支架分别满足上述内、外域条件。因 (A1)，Lipschitz 常数至多 \(P/\eta\)。在 (A18) 内
\[
   1-\chi_{\rm in}(X)\chi_{\rm in}(Y)-\chi_{\rm out}(X)\chi_{\rm out}(Y)
        =\tfrac12\sum_\nu|\chi_\nu(X)-\chi_\nu(Y)|^2
        \le P\delta^2/\eta^2=P h^{59/50}.
\]
在原核双线性型的两侧先取绝对值。上式使保留核的型乘 \(1-P h^{59/50}\) 至多为两个局部型的和。用各自范数上端，再在两个标记的二项和上用 Cauchy，得到 (A17) 的保留核版本。因 \(59/50>7/10\)，这个乘性损失和 (A18) 的负指数尾均可吸收，证明 (A17)。
