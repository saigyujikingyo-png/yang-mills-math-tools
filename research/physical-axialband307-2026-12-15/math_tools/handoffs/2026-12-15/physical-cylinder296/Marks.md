# 两端都断开的驻留段

沿[首页](Cylinder.md)和 [SR4–11](../physical-relay290/Time.md)。字母表 \(K\cup\{*\}\)，保留号 \(i\) 的核 \(Q_i=W_a\circ h_i\)，\(U_v=e^{-cv}W_v\)，\(u=e^{-ca}\)，\(Q_i=\rho_i g_i\otimes g_i+Z_i\)。\(g_i\ge0,\ \|g_i\|_2=1,\ \|Z_i\|_{\rm HS}\le d_i\)。以 \(\psi\) 表示 SR5 的正端权，免与间距参数 \(h\) 混淆。\(p_i=\langle\psi,g_i\rangle^2,\ \theta=\sum_Kp_i,\ b_i=p_i/\theta,\ \nu_i=g_i^2dx\)。所有信息量用自然对数。对零权先验，带权信息量取零。

## 1　单个槽，任意一侧或两侧要求断开

取细网弧数 \(r,\ell,s\)，\(g=r+\ell+s\)，
\[
 ca(r,\ell,s)\longrightarrow(\alpha,h,\gamma),\qquad
 \alpha,\gamma>0,\quad h\ge0,\qquad \ell\ge8 .
\]
记 \(H_{t,l}(i)\) 为从 \(t\) 起的 \(l\) 条细弧全报 \(i\)。槽内报告 \(Y=i\) 要求
\[
 H_{r,\ell}(i),\qquad H_{0,r}(i)^c,\qquad H_{r+\ell,s}(i)^c .
\]
未中报星。只需左右各出现至少一条异号弧，不要求紧邻弧异号。记 \(z=e^{-h}(1-e^{-\alpha})(1-e^{-\gamma})\)。容斥和 SR6 给
\[
 \sum_i\left|P(Y=i)-z p_i\right|=o(1),\qquad
 H_P(Y)=z\mathcal H+o(L).                                        \tag{CY1}
\]
只要求左侧断开时删 \(1-e^{-\gamma}\) 因子。熵式可按正号质量有正下端的子列归一，使用 \(\theta H(b)=\mathcal H+O(1)\) 和有限目标熵连续性。质量趋零时用一位命中位和 \(\log|K|\le L+o(1)\)。

令 \(F=(x_0,x_{ga})\)，\(O\) 为**包括 \(F\)** 的整条补弧，含原时间键。两侧断开时有
\[
                  I_P(Y:F)=o(L),\qquad I_P(Y:O)=o(L).             \tag{CY2}
\]
这两式不需要控制交叉墙，也不要求 \(b\) 接近均匀。

**证明。** 在整槽使用 SR5，定义
\[
 A_{i,r}=U_{ra}-(uQ_i)^r,\quad
 a_i=A_{i,r}g_i,\quad b_i'=A_{i,s}g_i,\quad
 R_i=\langle\psi,a_i\rangle,\quad S_i=\langle\psi,b_i'\rangle .
\]
\(A_{i,r}\) 逐点非负，逐点受 \(U_{ra}\) 控制，算子范数至多一。同理处理 \(s\)。由 \(u\rho_i\le1\) 和幂差作用在 \(g_i\) 上，
\[
 \sum_K\|a_i\|_2^2\le r^2\sum_K\|(W_a-Q_i)g_i\|_2^2\le X^{o(1)},
 \qquad \sum_K\|b_i'\|_2^2\le X^{o(1)} .                         \tag{CY3}
\]
这里 \(r+s=O((ca)^{-1})\) 为 \(L\) 的多项式量级。只对中段换首项。按号合计的一范误差至多 \(\eta+\sum_Kd_i^\ell=o(1)\)，因测试取绝对值后左右仍为正收缩，中央误差核取逐点模不增 HS 范数。故实得 \((Y,F)\) 的正号次律可换成
\[
       \tau_i\,\psi(x)a_i(x)b_i'(y)\psi(y)\,dx\,dy,\qquad
       \tau_i=(u\rho_i)^\ell\le1.                               \tag{CY4}
\]
沿 \(\liminf\theta>0\) 令 \(Z=\sum\tau_iR_i S_i=z\theta+o(1)\)。CY4 除 \(Z\) 后为概率 \(\pi\)。在 \((i,x)\) 边缘用积参考
\(Q=(S_i^2/\sum S_j^2)\otimes\psi(x)^2dx\)。则
\[
 \int(d\pi_{i,x}/dQ)^2dQ
       \le Z^{-2}(\sum S_i^2)(\sum\|a_i\|_2^2)\le X^{o(1)} .
\]
零分母行没有 \(\pi\) 质量。Jensen 和积参考的链式给 \(I_\pi(i:x)=o(L)\)，右端交换左右同理。给 \(i\) 后 \(x,y\) 独立，故 \(I_\pi(i:F)=o(L)\)。换回时对有限目标 \(i\) 的条件熵用 TV，命中位另付 \(\log2\)，得到 CY2 首式。若 \(\theta\to0\) 则 CY1 足够。原律 \(\mu\) 给 \(F\) 后内外独立。加二元筛选位再按两种次序展开，得到
\(I_P(Y:O\mid F)\le\log2/\mu(E)\)，证毕。

**少一侧时的限制。** 若去掉右侧断开，右端向量变为 \(U_{sa}g_i\)，平方和可达 \(X^{1-o(1)}\)。一侧的 CY3 不能把另一张端片也变成无信息。

## 2　给号的真片

在中段取 \(k\) 张细网片，各与端点及相邻所选片相隔至少四弧。正号次律满足
\[
 \sum_i\big\|P(Y=i,\mathbf x\in\cdot)-zp_i\nu_i^{\otimes k}\big\|_1=o_k(1).
                                                                    \tag{CY5}
\]
把中段分成 \(k+1\) 个隔块，逐块换首项。费用至多 \(C_k\sum d_i^4+\eta\)。绝对值上界与 CY4 相同，已换的投影仍逐点非负，实得片的任意联合测试先放开。剩余系数是 \(\tau_iR_iS_i\)，用 CY1、CY4 换成 \(zp_i\)。也可在两端之一撤去断开，改用该端的 \(U\) 核。于是给命中位，任何一张整片都能用 SR8 以平均 \(o(1)\) 错误恢复该槽所报号。这里没有声称从一张片判断该槽是否命中。在许多槽中，所有命中位的总熵只需槽数乘 \(\log2\)。

更一般地，所选片可各换成一段 \(r_0\) 弧的真实原记录，段间和两侧仍隔四弧，需 \(\ell\ge kr_0+4(k+1)\)。在给号后，积信道改成 [SR9](../physical-relay290/Time.md) 的 \(\nu_{i,r_0}^{\otimes k}\)。未换内段的算子仍是正收缩，积分质量给同一系数。此处 \(k\) 固定。

## 3　抽点总熵与整条补弧

给定 \(0\le h<D\)。取整数 \(g\) 使 \(cag\to D\)，取 \(\ell=8+\lfloor h/(ca)\rfloor\)，必要时按首页所述同表对齐。令 \(r+s=g-\ell\)，两侧尽量等长。在圈上放 \(N=\lfloor n/g\rfloor\sim L/D\) 个连续不重叠的槽，余下的不足一槽留空。槽 \(v\) 中段首端为 \(t_v=vg+r\)。两组正号读片位置为 \(t_v+4\) 与 \(t_v+\ell-4\)。除末尾绕回处外，两组各自的间距是 \(ga\)。若要不同的两张片，另要求 \(\ell\ge12\)。

定义 \(W_v\) 为中段命中且其左侧 \(g-\ell\) 条弧并非全报此号时的报告。每一极大同号段至多被记一次，因为其起点在
\((t_v-(g-\ell),t_v]\)，这些区间两两不交。\(Y_v\) 为 §1 的双侧报告，因 \(r\le g-\ell\)，故是 \(W_v\) 再加保留位。记
\[
         w=e^{-h}-e^{-D},\qquad
         z=e^{-h}(1-e^{-(D-h)/2})^2 .
\]
有
\[
 \begin{aligned}
 H_P(W)&=Nw\mathcal H+o(L^2),&
 H_P(Y)&=Nz\mathcal H+o(L^2),\\
 H_P(W\mid\mathbf x_{\rm left})+
 H_P(W\mid\mathbf x_{\rm right})&=o(L^2),&
 H_P(Y\mid W)&\le N\log 2 .                                      \tag{CY6}
 \end{aligned}
\]
真实恢复由 CY5 和命中位费用逐槽相加，有限目标错配用二元位加错号菜单。这里的估计是总条件熵和逐槽平均恢复，不能换成整字逐字全对的高概率。

给出总熵的一种短证。用 [SR10](../physical-relay290/Time.md) 中阈长八的起段字 \(J\)。任一槽报告由该槽候选起点集合内的 \(J\) 及一个提示确定。提示报实际起点或未命中，长度至多 \(\log(g+1)\)。每种报告的候选集合互不交。于是总相关至多
\(\operatorname{TC}(J)+N\log(g+1)=o(L^2)\)，因为加提示使各边缘熵和至多增加提示的熵和，联合熵不减。逐槽用 CY1 得前两式。若按上一抽点至本抽点之间开始的规则记录第一处命中，左侧长度换成 \(g\)，系数换成 \(e^{-h}(1-e^{-D})\ge w\)，仍包含同一批 \(Y_v\)。余槽引起的绕回间隙可不抽，或只改变首个报告，费用 \(O(L)\)。

双侧字还有一条不需 SR10 的估计。将全部时间端片和余槽外场给出，按 \(\mu\) 各整槽内部独立。按 \(P\) 的条件联合律到各槽 \(\mu(\cdot\mid F_v)\) 的积律的平均 KL 至多 \(-\log\mu(E)\)。故给所有端片和余槽记录的 \(Y\) 联合熵至少
\(\sum_v H_P(Y_v\mid F_v)+\log\mu(E)\)。
用 CY2 仍得 \(Nz\mathcal H+o(L^2)\)。[短柱网](Grid.md) 对各槽再给全部墙或其余格室时使用同一个 KL 估计。
