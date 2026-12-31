# 在真实两端提取内档的非负项

沿 [G3–10](Fields.md)、[G11–19](Flux.md)。两次试场分别取 \((a,\delta)=(D,\alpha),(d,\gamma)\)。只在混合面导数里已把 \(\zeta_a\) 换成 \(\zeta_d\)，纯法向的完整导数由 G15–18 控制。以下记
\[
 \int_d=\int_{u_1}^{\infty}\zeta_d(u)\frac{du}{\pi u},\qquad
 K_{\chi,r}=\rho r^{-2}\sum_i \chi_i|A_r(i)-X_r(i)|^2+
                \rho\sum_{e=ih}\chi_i|(\partial_{Y_r}X_r)_e|^2,
 \qquad \mathcal J=\int_d K_{\chi,r(u)} .
\]
\(\mathcal J\) 只读给定的表值和许可的未改过去墙键。两个场的 \(\mathcal J\) 可不同。角、弧和半径对两臂共用，\(\tau=0,1\) 表两端。证明
\[
 \rho(S'_1(0)-S'_0(0))\ \ge\ 2\mathcal J-C_p c^{1/4}-o(1).
 \tag{G20}
\]
不将实际差的主项全部改成 \(2\mathcal J\)。截角余项在此只证了所需的下界。

## 1　内档的弧和

在 [IS7–9](../physical-wallcap289/Score.md) 取 \(\zeta_d\)。被用到的所有帽、路径和相邻档只需深度 \(C d\)，G8 给总面价 \(C_p\)。IS7 的二阶离散误差由 G14 首式给 \(C_p\sqrt{b+v}\)。IS8 的逐路比较按 [IA12–13](../physical-wallcap289/Arcs.md) 的双向估计，G12 给 \(C_p b\) 的平方上端。插入 \(\chi\) 时，切向差新增的平方和逐档至多 \(Cv\)。这是由于每个帽场与每个沿弧搬运的 \(X_r\) 的切向二范都至多 \(\sqrt{m_Q}\)，且每档弧权 \(\int\sum_{l\in P_u}du/(s u)\) 至多常数。故总导数误差至多 \(C_p\sqrt{b+\ell v}\)。弧和望远镜的二次余项至多 \(C_p\delta\)。合 G15–18 后得到
\[
 \rho S'_\tau(0)=\sum_{\rm 两臂}\rho\int_d
      \langle Z_u^\tau-Y_r,\partial_{Y_r}(\chi X_r)\rangle+O_p(c^{1/4}).
 \tag{G21}
\]
这里 \(O_p\) 仅指常数可依预定失效幂。\(Z^\tau\) 始终由未经更动的两端真弧和共同未来切向键得到。

在同一内档以 [IS10–12](../physical-wallcap289/Score.md) 相减。令 \(Y=Y_r,\ B=B_u,\ G=G_r,\ X=X_r\)。IS11 对 \(A_r\) 的要求仅是 IA8 及 \(|A_r|,|X|\le\delta\)。取
\(w_i=(|B_i-1|-2\gamma)_+\)，两次都用较大的 \(\gamma\)。有
\[
 |w_i-w_h|\le|(\partial_Y B)_{ih}|,\qquad
 w_i\le|B_i-G_i|+2\theta_i{\bf1}_{\theta_i>\gamma}.
\]
故由 IS11、IA5、G7、G12 和 \(\nabla\chi\) 的逐档 \(Cv\)，
\[
 \rho\int_d\sum_{e=ih}(|B_i-1|^2+|B_h-1|^2)
                   |(\partial_Y(\chi X))_e|^2
 \le C_p\{\gamma^2+\delta^2(1+\mu)+\ell v\}\le C_p c .           \tag{G22}
\]
注意 \(\theta_i>\alpha\) 本身没有当成可丢的大角。真实两端相减的恒等式为
\[
 Z^1(e)-Z^0(e)=(\partial_Y B)_e B_h^{-1}
       +B_i(Z^0(e)-Y_e)B_h^{-1}-(Z^0(e)-Y_e).
\]
按 G22 配 IA5，仅在内档用 Cauchy，即可换为 \(\partial_Y B\) 而付 \(C_p\sqrt c\)。右乘 \(Y_e^{-1}\) 后实虚正交，保留 \(\partial_Y\Im B\) 足够。

将 \(\chi\) 从第二梯度移到第一梯度，误差至多
\[
 \rho\int_d\sum_{e=ih}\frac Cn
       (|X_h|\,|(\partial_YB)_e|+|\Im B_h|\,|(\partial_Y X)_e|)
      \le C_p(\sqrt{\ell v}+d/n).                                \tag{G23}
\]
第一项用 IA5 及 \(\|X\|_2\le\sqrt{m_Q}\)。第二项用 \(|\Im B_h|\le\theta_h+|B_h-G_h|\)，后一个量按 IA5 的 \(r^{-2}\) 权和 \(r/n\le d/n\) 处理。IA8 正规方程再给
\[
 \rho\int_d\langle\partial_Y(\chi\Im B),\partial_YX\rangle
 =\rho\int_d r^{-2}\langle\chi\Im G,A_r-X\rangle +O_p(\sqrt b).
 \tag{G24}
\]
这里 \(B-G\) 的加权质量有界，\(A_r-X\) 的加权质量按 G12 为 \(O_p(b)\)。保留右边的真实 \(\Im G\) 是同时处理两种试场的关键。

## 2　非负项的两个来源

先把 \(\Im G\) 换成 \(A_r\) 的那一项单独看。逐 \(r\) 由 IA8 取 \(P=\chi X\)，有
\[
 \rho r^{-2}\langle\chi A_r,A_r-X\rangle
  = K_{\chi,r}
    +\rho\sum_{e=ih}(\chi_i-\chi_h)
                \langle Y_e X_h,(\partial_Y X)_e\rangle .
\]
第二项积分的绝对值至多 \(C_p\sqrt{\ell v}\)，由 G12 及切向二范界。以下专查换掉 \(\Im G\) 留下的项，简记 \(Z=\Im G\)。

**第一种角。** \(A_r=P_\alpha Z\)，而 \(|X_i|\le\alpha\)。球投影的变分式逐点给
\[
                (Z_i-A_r(i))\cdot(A_r(i)-X_i)\ \ge\ 0 .          \tag{G25}
\]

**第二种角。** \(A_r=P_\gamma Z-P_\alpha Z\)，\(|X_i|\le\gamma-\alpha\)。把 \(Z-A_r\) 分为 \(Z-P_\gamma Z\) 和 \(P_\alpha Z\)。前者只在 \(|Z_i|>\gamma\) 出现，此时 \(A_r(i)\) 与它同向且模为 \(\gamma-\alpha\)，故内积仍非负。后者逐点满足
\[
 (P_\alpha Z_i)\cdot A_r(i)=\alpha |A_r(i)|,\qquad
 (P_\alpha Z_i)\cdot X_i\le\alpha |X_i|.
\]
令 \(T_0=\nabla^*\nabla\) 为 \(Q\) 上仅用内边的标量图拉普拉斯，\(P_0=(I+r^2T_0)^{-1}\)。它对称、非负保常数且有
\[
                    |X_i|\le (P_0 |A_r|)_i .
\]
确实 IA7 正规方程逐点取模，右边邻点搬运等距，得 \((I+r^2T_0)|X|\le |A_r|\)，标量最小值原理给正逆。于是
\[
 \begin{aligned}
 \rho r^{-2}\langle\chi P_\alpha Z,A_r-X\rangle
 &\ge \rho\alpha r^{-2}\langle (I-P_0)\chi,|A_r|\rangle\\
 &\ge - C\rho\alpha n^{-2}\sum_{i\in Q}|A_r(i)|
 \ \ge\ -C v .                                                   \tag{G26}
 \end{aligned}
\]
中间用 \((I-P_0)\chi=r^2 P_0 T_0\chi\) 及 \(\|T_0\chi\|_\infty\le C/n^2\)，最后用 \(\alpha|A_r(i)|\le\theta_i^2\)。若只取分段线性帽并逐点套二阶差，这里不再有同样上端。积分后负部至多 \(C\ell v\)。合 G21–26 在两臂上即得 G20。内档两次测试可分别在真配对使用，无须先将较大角从目标场撤去。

## 3　回到同格两词

沿 [Fields §4](Fields.md)、G13 及 IS14 的段计数，令 \(\mathcal J_1,\mathcal J_2\) 分属两种角，有
\[
 \mathcal A_R[F]/L\le C_p(\mathcal J_1+\mathcal J_2+\sqrt c)+o(1).
 \tag{G27}
\]
具体 \(s\le d/32\) 时，每条段在 \(\chi=1\) 区内，长度 \(q\asymp s\) 的端差平方按起点求和由 \(Cq^2\) 倍区内梯度平方和及两端 \(A_r-X\) 平方和支付。乘 \(\rho/s^2\) 后由 \(C K_{\chi,r}\) 计。每档 \(8s\le r\le9s\) 的平均由该组弧积分支付，因 \(u_{r+1}-u_r\asymp1,\ u_{r+1}<d/3\)，不同档组不交。其余档已由 G10、G13、G4、G7 支付。保留原 WA1 的 \(r\)，弧用 \(-r\) 至 \(r+1\)。

取满足 G1 条件和大费用的首个 \(F\)，按 G27 选 \(\mathcal J_j\) 较大的一种。选择只用未动控制及 \(g\)。先按 \(\epsilon\) 固定足够小的正数 \(t\)，后将 \(c\) 取得足够小。在两端几何事件上，G20 给至少一端 \(|\rho S_\tau'(0)|\ge t\)，同端有 G19。该端的测试只依赖本端全场和已给的量。由 [WD1](../physical-wallcap289/Det.md)，
\[
 |\log J_z|\le C z^2(1+\log a)\|A\|_2^2
             \le C z^2\ell m_Q\le C z^2 c n^2=o(L).
 \tag{G28}
\]
首墙速度给定，原内场最大行扰动按 IS15 为 \(C|z|\delta\)，保证 \(|z|\le1\) 的压缩求逆。先固定未动变量再换元，不对控制的选法求导。两种角可能的球边界不处于内场求导列中。按 [IS17](../physical-wallcap289/Score.md) 分导数符号，用固定小步长沿下降方向换元，密度增益至少为 \(\exp(|z|tL/2)\)。G28 吞掉的损失小于一半，故任一单端命中导数兼二阶上端的原圆概率为 \(O(k^{-\eta_0})\)。先选见证避免对导数事件并遍几何。IA2 分端及几何坏集的先验并界得 G1。小 \(D_*\) 分支的门槛也一并先缩小。

对 [README](Growing.md) 中的 G2 或固定只数正比例条件，删失只在两窗中作上界，余部按 WA3 选同一原表门槛构词。没有采用带角试场的开核 Jacobian，也没有把普通圆二矩当成开核范上端。
