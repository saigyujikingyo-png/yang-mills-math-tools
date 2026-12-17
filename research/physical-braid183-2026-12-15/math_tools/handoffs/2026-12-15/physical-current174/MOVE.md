# 作用梯度的逐胞消项与单份换元

2026-12-17，JC29–45。用 [JC1–10](INPUT.md)、[JC11–28](FILTER.md)。全页固定 \(P\)。\(R=P(H)Y,\ u=DQ(H)Y,\ B=u/\sqrt M,\ z=\delta B\)，\(c=D_B y,\ v=D_B z\)。\(W\) 始终由原硬号及原 \(H,m\) 构造。先处理非零动量，再用另一种估计处理总量。

## 1　精确梯度之间的交叉分部

令
\[
 a^P_x(W)=\sum_{x(i)=x}(D_iR)W_i,\qquad
 r_P=R/\sqrt M=y-z.
\]
则有
\[
 \boxed{\quad E_\rho\mathscr G_+\!\left(a(W)-a^P(W)\right)\le C_P,\qquad
      \|Dz\cdot W\|_2\le C_P/L .\quad}
 \tag{JC29}
\]
第二式是第一式的零动量结论。所用 \(L^2\) 权仍小于所问的 \(m\)。

分组时把一根三色一起配对。因为 \(D(Y-R)=H_1u\)，有精确的逐根恒等式
\[
 \begin{split}
 (H_1u)_i\cdot W_i={}&u_i\cdot(H_1W)_i+\delta V_i\\
        &+\sum_j[W_i\cdot\mathcal M_{ij}u_j
                          -u_i\cdot\mathcal M_{ij}W_j],\\
 (V_i)_j={}&(D_j u_i)\cdot W_i-u_i\cdot D_j W_i .
 \end{split}                                                       \tag{JC30}
\]
在末行 \(j\) 保留方向，\(\delta\) 对这个槽取散度。粗 Laplace 两个导数交叉项相消，同球 \(2/\beta\) 也相消。第一项用 \(\mathscr G_+\le C L^2|\cdot|^2\)、JC8、9、16 至多 \(C_P L^2/m\)。具体地对 \(u_i\) 的 \(F_i^{1/2}\) 乘子用 JC9，求和时保留 \(\|H_1W\|^2+\|D H_1W\|^2\)，不把逐点上端乘体积。

末行方括号交换 \(i,j\) 变号，故零动量正好为零。把同胞外的每一对按一条固定最短粗格路接起来，得到邻胞流的散度。只有共面根或同根，路径长度、有向边的重叠次数均有绝对上端。由 \(\mathcal M\) 有界、JC16 和 JC9，流平方积分至多 \(C_P\)。\(K_*\nabla_{\rm lat}^*\) 为正交投影，故 \(\mathscr G\) 付同样上端。

对中项先应用空间算子 \((K_*,L\bar e^\top)\)，再按 JC9 的散度式。它与 \(\delta\) 交换。对固定散度槽 \(j\)，锚点取 \(x(j)\)。JC10 将所需平方和上控为
\[
 C\sum_{ij}\ell_{ij}^2
    \left(\|(V_i)_j\|^2+\|D(V_i)_j\|^2\right)\le C_P .
 \tag{JC31}
\]
含 \(D u\) 或 \(D^2u\) 的项由 JC16 指数衰减直接合计，未求导的 \(u_i\) 由 JC9 和 JC8 的距离矩升一阶支付。右端的 \(D\) 合计所有方向。当它落在 \(D_jW_i\) 上，原两个槽仍保留距离权。证得 JC29。

有一个不使用 \(H_1u\) 的复核。散度与向量场括号满足
\[
 Dz\cdot W=B\cdot D\delta W-\delta(D_B W-D_W B),\qquad
 \|D_B W\|^2+\|D(D_B W)\|^2+\|D_B a(W)\|^2\le C_P L^{-2}.
 \tag{JC32}
\]
第一式是 \(-{\rm div}_\rho[B,W]\) 的乘积法则。因 \(\sum_j\ell_{ij}^{-2}\le C L^2\)，
\[
 \|D_B W\|^2\le \frac{C_P L^2}{M}
      E\sum_{ij}\ell_{ij}^2 F_j |D_jW_i|^2\le C_P/L^2 .
 \tag{JC33}
\]
再微分一次，同一计算只升一阶，打到 \(B\) 的项用 \(\|DB\|_{\rm op}\le C_P/\sqrt M\)。\(D_B a\) 的两项是 \((\mathcal M B)_i W_i\) 及 \(f_i(D_B W)_i\)，逐根分别用有限邻域和 JC9。\(D_W B\) 的零阶和一阶平方至多 \(C_P/M\)，用 JC16 的第二导数指数和。故 JC9 与 \(D\delta W=H_1W\) 再次给 JC29 的零模。JC32 还会控制沿换元移动时 \(W,a(W)\) 本身的变化。

## 2　过渡权下的一项检查

对任意光滑向量场 \(A\) 和实 \(\psi\)，精确梯度 \(W\) 有
\[
 \begin{split}
 E[(\delta A)\psi |W|^2]
  =E\big[&(A\cdot D\psi)|W|^2-2(A\cdot W)(W\cdot D\psi)\\
         &-2\psi\,W\cdot D_W A+2\psi(A\cdot W)\delta W\big].
 \end{split}                                                     \tag{JC34}
\]
确实 \(DW\) 对称，\(W\cdot D_A W=A\cdot D_W W\)。移走 \(D_W\) 用一次散度即可。取 \(A=B,\ \psi=z\) 给
\[
                        E z^2 |W|^2\le C_P .
 \tag{JC35}
\]
前两项合并为 \(B\) 与 \(Dz\) 关于 \(W^\perp\) 的反射配对乘 \(|W|^2\)，上端 \(C_P(1+Y/M)|W|^2\)。在 \(Y\le A_0 V\) 用 JC8，余处用 JC22 和 \(\|W\|_\infty\le C\sqrt m\)。后两项由 JC15、\(|\delta W|\le2/\sqrt m\) 及 Cauchy 至多 \(C_P(M^{-1/2}+m^{-1/2})\|z W\|\)。这一步检查了过渡区可能放大的权。JC35 本身不够支付 [ZR75](../physical-zero173/FREQUENCY.md) 的任意大指数。

## 3　用一份场内的换元处理零模

任给一个固定指数 \(K>0\)。将先后选择 \(\eta\in(0,1/4),\ \alpha=1-\eta\) 及一个光滑截断 \(0\le\chi\le1\)，使在其支撑的一片开邻域内有光滑单射 \(F\)，且
\[
 \boxed{\quad y(FU)=y(U)-\alpha z(U)=r_P(U)+\eta z(U),\qquad
       j_F(U)\ge c_{P,K} e^{K\eta^2 z(U)^2} .\quad}
 \tag{JC36}
\]
\(j_F\) 是正测度雅可比，取行列式绝对值。允许换元反向。另有
\[
 \Pr_\rho(\chi\ne1)\le C e^{-cV},\quad
 \|D\chi\|_\infty\le C,\qquad
 \sup_{\operatorname{supp}\chi}\|dF\|_{\rm op}\le C.
 \tag{JC37}
\]
这里及以后允许常数依赖固定 \(P,K\)。\(F\) 可改动被测份的空间边，稍后另付硬号误差。该换元只在第一份场上使用。

令 \(\Psi_t\) 为 \(B\) 的流，\(B\) 按缩放标架。取 \(\eta\) 充分小，避开 \(c_0-\alpha v_0=0\)。由 JC13 有 \(2c_0-\alpha v_0\ge 2\eta c_0\)。在
\[
 Y\le A_0 V,\quad |c-c_0|,|v-v_0|\le\delta,\quad |z|\le\epsilon\sqrt M
 \tag{JC38}
\]
的一块稍大开邻域内，定义
\[
 F(U)=\Psi_{-\tau(U)}U,\qquad
           \int_0^{\tau(U)}c(\Psi_{-t}U)\,dt=\alpha z(U).
 \tag{JC39}
\]
先取 \(A_0\) 足够大，\(\delta\) 小于 \(\eta c_0\)、\(|c_0-\alpha v_0|\) 和 \(c_0\) 的充分小固定倍，然后取 \(\epsilon\) 充分小。因 JC15，在 \(Y\le 2A_0 V\) 上 \(B,c,v\) 有界，\(|Dc|+|Dv|\le C_P/\sqrt M\)。沿 \(|t|\le 10\epsilon\sqrt M/c_0\) 的轨道，\(|D_B Y|=\sqrt M|c|\le C_P\sqrt M\) 保证仍在扩大后的作用区，且 \(c,v\) 离各自中心不超过 \(2\delta\)。故 JC39 有唯一近零解，与 \(z\) 同号，\(|\tau|\asymp_P|z|\)。\(c-\alpha v\) 在整段严格同号。两起点若有同一像，则在同一条短流线上，且 \(y-\alpha z\) 相等。这个量沿连接它们的短段严格单调，故两点相同。于是 \(F\) 单射，无需假设整条无限流线不回返。

对 \(0\le t\le|\tau|\)，\(\sigma=\operatorname{sgn}\tau\)，固定时长雅可比满足
\[
 \log j_{\Psi_{-\sigma t}}(U)=\sigma\int_0^t z(\Psi_{-\sigma w}U)\,dw
  \ge |z|t-\frac{v_0+2\delta}{2}t^2
  \ge c_P\eta t^2 .
 \tag{JC40}
\]
最后用 \(|z|\ge(c_0-2\delta)|\tau|/\alpha\)。即使 \(z\) 在中途变号，这个有向积分仍有下端。变时长再多一个秩一行列式
\[
 j_F=j_{\Psi_{-\tau}}\left|1-D_B\tau\right|,\qquad
         1-D_B\tau=\frac{c(U)-\alpha v(U)}{c(FU)} .
 \tag{JC41}
\]
前式用 \((d\Psi_{-\tau})B(U)=B(FU)\)，后式对 JC36 的第一式沿 \(B\) 求导。由 JC40，终点指数至少为 \(c'_P\eta z^2\)，\(c'_P\) 可对充分小的 \(\eta\) 一致。只须先令 \(K\eta^2<c'_P\eta\)。截断取 JC38 中各标量的光滑截断乘积，在内部一半阈值取一。由 JC14、15、22 得 JC37 前两项。\(A_0\) 可预增使一半作用阈值也满足 JC22。

## 4　移动一形式的误差只花 \(L^{-1}\)

在 JC38 内以 \(\mathsf P\) 表示沿 \(\Psi\) 的平行搬运。固定时间的变分方程及 JC15 给 \(\|d\Psi_{-\tau}-\mathsf P\|_{\rm op}\le C_P|\tau|/\sqrt M\)。同样
\(\|(Dy)(FU)\,d\Psi_{-\tau}-Dy(U)\|\le C_P|\tau|/\sqrt M\)，这里 \(d\Psi\) 先按固定时长算。故
\[
 \begin{aligned}
 dF\,W&=d\Psi_{-\tau}W-B(FU)D_W\tau,\\
 c(FU)D_W\tau&=\alpha\,Dz\cdot W+
                    \big((Dy)(FU)\,d\Psi_{-\tau}-Dy(U)\big)W .
 \end{aligned}                                                    \tag{JC42}
\]
对任意方向同理，得 JC37 末项。对 \(W\) 用 JC29、35，
\[
 \int_{\operatorname{supp}\chi}|dF\,W-\mathsf P W|^2\,d\rho
                                   \le C_P/L^2 .
 \tag{JC43}
\]
另对任意张量 \(T\)，由 JC40 固定时间换元、Minkowski，
\[
 \left\|\mathbf1_{\operatorname{supp}\chi}
       \big(T(FU)-\mathsf P T(U)\big)\right\|_2
    \le 2\int_0^\infty e^{-c_P\eta t^2/2}dt\ \|D_B T\|_2 .
 \tag{JC44}
\]
标量的 \(\mathsf P\) 为恒等。证明时先按 \(\tau\) 两种符号分组，把积分写为 \(t\ge0\) 乘 \(t\le|\tau(U)|\) 指示。对每个固定 \(t\) 只在这个集合上需要雅可比下端。没有微分终时的指示。

记 \(E_F=dF\,W-W(FU)\)。对 \(T=W,a(W)\) 用 JC32、43–44，并用 JC29 和 \(\mathscr G\le C L^2|\cdot|^2\)，得到
\[
 \boxed{\quad
 E_\rho\mathbf1_{\operatorname{supp}\chi}\left(
        L^2|E_F|^2+\mathscr G\big(a(W)(FU)-a^P(W)(U)\big)\right)
       \le C_{P,K}.
 \quad}                                                          \tag{JC45}
\]
还可对 \(T=b_*\) 用 JC44，因 \(|B|\le C\) 在相关流段上，得
\(\|\chi(b_*\circ F-b_*)\|_2\le C\|Db_*\|\le C_{s_*}\sqrt{p_b(1)}\)。
第一步在 JC44 的积分中把 \(|D_B b_*|\) 限到扩大支撑再取上端，第二步用 \(x e^{-2s_*x}\le C_{s_*}(1-e^{-x})\)。这正是对改动第一份空间边的信号代价。
