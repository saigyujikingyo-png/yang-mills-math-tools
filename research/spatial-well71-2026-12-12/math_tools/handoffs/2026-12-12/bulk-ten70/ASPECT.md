# 角半径、白化低球与真 Haar 体积

本页先固定 \(A,K_\pm\) 如 [AXIAL (956)](AXIAL.md)，再取格极限。\(A\) 后续可取任意大的固定数。记 \(\alpha_i=l_i b_i\)，对应 [第 68 轮 ASPECT (A1)–(A4)](../spatial-pressure68/ASPECT.md) 中的 \(B_i\)。本文 \(B\) 只作频率分界。

## 1　图心与半径独立于长宽比

对每个候选交换四元组 \(a\)，先按 [RECT §3](../variance62/RECT.md) 的局部邻域、(A3) 的伴随颜色间隔及 [UNIQUE (985)](UNIQUE.md) 的环境矩阵颜色间隔，选同一个充分小角界 \(\max|\alpha_i|<d_a\)。这些步骤均不涉及 \(A\)。之后取有限子覆盖。对平凡图补入全中心时，[UNIQUE (986)](UNIQUE.md) 的角界也只依群。记 \(c_a^\circ\) 为独立于 \(A\) 的充分小正数。对任一非零动量，按有非零分量的方向估算可得
\[
    \|G_0^*G_b-\kappa^2 I\|\le \tfrac12\kappa^2,\quad
    s_{\min}(G_b)\ge \kappa/2,\quad \|G_b\|\le C_a^\circ A\kappa.
\]
最后一项允许 \(p_i=0\) 时该方向仍有 \(O(d_a/l_i)\) 的符号。因而可完全沿用 (A3)。再选 \(\epsilon_A>0\) 足够小，仅要求 \(m^2 f_b<\epsilon_A\)，由 (A4) 及 \(D_b=C_b^* C_b|_E+O(f_b)\) 得
\[
          c_a^\circ A^{-2}\kappa^2 I_E
              \ \preceq\ D_b(p)\ \preceq\ C_a^\circ A^2\kappa^2 I_E ,
         \qquad R=\iota_E D_b^{-1/2}.                             \tag{987}
\]
其中 \(C_b\) 为常值背景的面速度。下端用 \(E\) 投到 \((G_b W)^\perp\) 后最小奇异值 \(\gtrsim_a 1/A\)，再用 \(C_bG_b=O(f_b)\) 和协变 Hodge 恒等式，故允许令 \(\epsilon_A\) 依 \(A\) 缩小。\(R\) 保持每个扭转动量块。正交代表 (967) 满足 \(m^2 f_b=O_{a,A}(\epsilon)=o(1)\)，因而在每个固定 \(A\) 内可用 (987)。必要时还可把 \(\epsilon_A\) 替成趋零且 \(\gg_{a,A}\epsilon\) 的窗口。这里直接在这份固定名单上选代表，无需从另一份依长宽比的图心再作变换。

(959)、(971) 对底部有限个动量块使用的最小间隔可以依 \(A\)。(970) 的收缩只要求 \(C_{a,A}\epsilon\ell=o(1)\)。(975)、(976) 中阈值 \(B\) 可依 \(A,K\) 增大。它们均不反过来缩小角范围。此结论给出与 (A1)–(A4) 相同的角图。若需首值上端中极限后留下的常数按 \(A\) 至多多项式增长，需在实际高模积分及低模权中另行证明，图半径本身不给出该增长率。

## 2　与给定低频的条件积分对接

在 \(E\) 内分 \(P_L=\mathbf1_{0<\kappa<B/m},\ P_H=I_E-P_L\)，\(B\ge1\) 固定。写 \(y=\tau R(x+\eta)\)，其中 \(x\in E_L,\ \eta\in E_H\) 是白化坐标，内积仍为未归一数组二范数。对 (967) 的代表，由 (987) 和 (961)，
\[
  |x|\le C_{a,A}\frac{B}{m\tau}\|P_L y\|_2
      \le C_{a,A} B(1+B)^5\sqrt{m\ell} < m^{11/20}.                 \tag{988}
\]
右侧后一个不等式对 \(m\) 足够大成立。[后段 (992)](BANDS.md) 可将 \(B(1+B)^5\) 改为 \(C B^{3/2}\)。反之，\(N^{-1}\sum_{0<\kappa<B/m}\kappa^{-2}\le C_{a,A}B^2/m^2\)，在联合动量正交坐标上 Cauchy 即得
\[
                m\|\tau R x\|_\infty\le C_{a,A} B\tau |x|.          \tag{989}
\]
因此可直接用 \(|x|<m^{11/20}\) 作为低球，给定该球中的 \(x\) 后在 \(H\) 上积分。若选 \(M\) 充分大，[COVER (967)](COVER.md) 的代表在 \(\|P_H y\|_8<M\tau N^{1/8}\) 内。反过来，整个高球与低球的积都满足 (974)，取 \(C_*=M+1\) 及 \(\delta_m=C_{a,A}B\tau m^{11/20}\) 即可，因为低部分的八次范数为 \(o(\tau N^{1/8})\)。先按覆盖常数选 \(M\)，再按 \(M,A,K\) 选 \(B\)，最后增大 \(m\)。若采用整 \(y\) 的八次球也可，截面仍凸。

## 3　单图的精确换元和全部图的上端

取上述任一种图域 \(\mathcal D_a\) 并限 \(m^2 f_b<\epsilon_A\)。可再交保持共同共轭不变的限制，例如 (980)。设 \(H_a=\bigcap_i Z_G(a_i)\) 为完整共同中心化子，\(k=\dim H_a,\ j_G=1/\operatorname{vol}G\)。用正交体积 \(dy,db\)，其中 \(db\) 采用 \(\sqrt N |b|\) 的常值数组长度。对任一非负规范不变读数 \(F\)，单图的像 \(\mathcal C_a\) 满足
\[
 \int_{\mathcal C_a} F e^{-\beta\mathscr S}\,d{\rm Haar}^{4N}
    =\frac{j_G^{3N}}{N^{k/2}\operatorname{vol}H_a}
       \int_{\mathcal D_a} F(U_{a,b,y})e^{-\beta\mathscr S(U_{a,b,y})}
                               |\det\widetilde M_b(y)|\,dy\,db .     \tag{990}
\]
\(U_{a,b,y}\) 是将缝乘回的 \(e^y e^b\)。确实按 [LOW §1](../current-audit67/LOW.md) 取 \(H_a\backslash G^N\) 的局部截面，非连通群的各分支均作同一商。顶点水平空间为 \(W\)，常值竖直微分由 \([\phi,y],[\phi,b]\) 两组列吸收，所以剩下的实际微分是 \(\widetilde M_b\)。对角嵌入的每个长度放大 \(\sqrt N\)，商体积为 \(j_G^{-N}/(N^{k/2}\operatorname{vol}H_a)\)。由 (977) 可逆及 [UNIQUE §2](UNIQUE.md) 的单射性，即得普通换元公式。对全中心根坐标可直接沿用 [CENTRE (C6)](../pressure-ghost68/CENTRE.md)，把固定 \(X=mb\) 球改成 \(l_i|b_i|<d_*\) 并采用上述高低球。中心缝列通过中心规变消元为 \(\eta_i/l_i\)，四轴乘积因子仍为 \(N^{\dim\mathfrak z}\)，(986) 给合并域所需的单射。两种公式都可按 (977) 在非负积分中以相对 \(O_{a,A,K}(1/m)\) 代价换成简化末列。

若 \(0\le F\le1\)，全原格未归一积分的上端为各图 (990) 之和加 \(Z^{\rm raw}_\beta\,\beta^{-D}\)，由 (967) 得到。不同图间未主张不交。式 (990) 在固定低频后仍保留全体顶点、边和常值方向的密度。
