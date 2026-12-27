# EW88 的逐号形式与两端同时给号的形式

2026-12-17，XD141–147。直接沿 [EW87–88](../physical-correlation175/AUTONOMY.md)、[XD30–32](ADAPTIVE.md)。先给不使用短弧倾斜的逐号不等式。最后两式才补 [XD25–29](REPORTS.md) 和 XD42。

给 \(J=A_d(U_0), K=A_d(U_s)\)，或各自换成 \(F_d\)。报告 \(Y\) 读的是 \(U_0\)。记
\[
 \mu_j^Y={\cal L}(Y\mid J=j),\qquad
 \nu_j^Y={\cal L}(Y\mid K=j),\qquad
 \xi_{jk}^Y={\cal L}(Y\mid J=j,K=k).
 \tag{XD141}
\]
对每个 \(j\) 单独给一族允许报告及各自的容量 \(b_s(E_Y)\le B_j\)。先不要求相同支撑、相同位置、共同方向的带或任何热宽。只对正质量行计算。置 \(I_j={\bf1}_{J=j}\)，
\(a_j=\|I_j-\Pi_G I_j\|_1\)，\(q_j=1-w_{jj}/p_j\)。XD9 给 \(\sum_j a_j\le C/X\)。对每一份 \(|f(Y)|\le1\) 都有
\[
 \boxed{\quad
 p_j|(\mu_j^Y-\nu_j^Y)f|
       \le2a_j+8\sqrt{b_s(E_Y)\,p_j q_j\,{\rm Var}_\rho f(Y)} .
 \quad}\tag{XD142}
\]
左边正是 \(|\langle f,(1-P_s)I_j\rangle|\)。把 \(I_j\) 换为 \(\Pi_G I_j\)，用 \(L^1\) 收缩只损失 \(2a_j\)。余项分成
\(\langle m(H_0)\Pi_G(f-E_\rho f),m(H_0) I_j\rangle\)，因为平均与 \(P_s\) 对易。首项用 XD31 的伴随，次项范数平方恰为 \(p_j-w_{jj}\)。保留了该行的实际换号率，完全没有给定 \(J\) 后的马尔可夫假定。

以 \(t_j=\sup_Y{\rm TV}(\mu_j^Y,\nu_j^Y)\) 记各行都可自选的最坏距离，则
\[
 \begin{split}
 p_j t_j&\le a_j+4\sqrt{B_j p_j q_j},\\
 \sum_jp_j t_j&\le C/X+4\sqrt{\sum_j B_j}\sqrt{\Pr(J\ne K)},\\
 \boxed{\quad\sum_jp_j t_j^2\le C/X+32\sum_j B_j q_j.\quad}
 \end{split}\tag{XD143}
\]
第一行按 TV 对偶，第二行 Cauchy。第三行由 \(a_j\le2p_j\) 以及二项平方。取普通方向时可直接用全平移群及 [EX7](../physical-einstein168/SLICE.md) 的系数一，三处系数 \(8,4,32\) 分别可改为 \(1,1/2,1/2\)，并改用全平移定义 \(a_j\)。对给定起点或给定终点选出的报告，比较的是**同一张**指定表在两条件下的律。XD143 第一矩正是将选出的第 \(j\) 份记录连同 \(j\) 输出后两律的 TV。

例如所有允许支撑均满足 XD110 且 \(D_*\ge k X^2\ell^4\)，取 \(s\le C_0XL^2\ell\)。则
\[
 \sum p_j t_j^2\le C/X+C_{C_0}\ell^{-3},\qquad
 t_j\le a_j/p_j+C_{C_0}\ell^{-3/2}\sqrt{q_j}
                         \quad(p_j\ge c_*/X).
 \tag{XD144}
\]
逐号误差 \(a_j\) 没有先粗放成同一个 \(C/X\)。对平移不变的改号，例如以整个 \(G\) 的众数重配后，\(a_j=0\) 逐号精确成立，原号与众数总错率至多 \(2E_{\tau\in G}\Pr(J\ne J\circ\tau)\)。若沿用原始 \(A\)，仍按 XD144 付这一项，不能暗改原号。

若希望保留平方 Hellinger，可在 XD142 选 XD14 的分式测试 \(f\)，记
\(d=D(\mu_j^Y,\nu_j^Y)\)，\(r_{j,Y}={\rm Var}_\rho(f(Y))/d\)，\(d=0\) 时置零。用
\(8\sqrt{B_j p_jq_j r_{j,Y}d}\le p_j d/2+32 B_j q_jr_{j,Y}\) 有
\[
 p_j h^2(\mu_j^Y,\nu_j^Y)
                 \le4a_j+64 B_j q_j r_{j,Y}.
 \tag{XD145}
\]
\(r_{j,Y}\) 是可核对的原边缘与两种条件律的费用比，未假定它有界。

**另给另一端的号。** 补上 XD7、10–11 的短时输入，取每份报告属同一方向 \(d\) 的 XD35 窄带族，\(b_s(E_Y)\le B_s\)，位置、边集合、测试均可依 \(j,k\) 改变。由 XD25、29 取 \(Z=K\) 和 XD42 得
\[
 \begin{split}
 \sum_{j,k}w_{jk}\sup_Y h^2(\xi_{jk}^Y,\mu_j^Y)
          &\le C\ell^{-1/3},\\
 \sum_{j,k}w_{jk}\sup_Y h^2(\xi_{jk}^Y,\mu_k^Y)
          &\le C[\ell^{-1/3}+(X\ell^2 B_s)^{1/3}]=:C\Delta_s .
 \end{split}\tag{XD146}
\]
后一式只须插入前式和两行条件律的差。对 \(k\) 固定，
\(\nu_k^Y=\sum_j(w_{jk}/p_k)\xi_{jk}^Y\)，平方 Hellinger 对混合凸，故
\[
 \boxed{\quad
 \sum_k p_k\sup_Y h^2(\nu_k^Y,\mu_k^Y)+
 \sum_{j,k}w_{jk}\sup_Y h^2(\xi_{jk}^Y,\nu_k^Y)\le C\Delta_s .
 \quad}\tag{XD147}
\]
第二项再经 \(\mu_k^Y\) 作三角，利用两边缘同为 \(p\)。XD146–147 同时比较 EW94 所需的两条条件律，全部去向均在内。它们不给出 KL 的同阶上端。XD144 的更小数值及无时间窄带限制适用于只给一个端点时的两律比较，不能擅自传给 \(\xi_{jk}^Y\)。
