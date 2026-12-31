# 原网格上的同色长段

本页从 [A277.9、15](../physical-peakrelay277/README.md)、[B277.1–4](../physical-peakrelay277/BRIDGES.md) 的同一只普通峰圆出发。采用主前缀 \(L=\log X\ge e^{5m},\ c\sim1/m,\ cT=L+O(1+\log m)\)，\(n=T/s\) 为原偶数，\(1/2\le s<1\)。短圆校准核 \(W_t\) 和归首核 \(U_t=e^{-ct}W_t\) 都在同一格上。\(F(t)=\operatorname{Tr}W_t\)，\(W_1\) 的根为 \(y=e^{c-w}\)。用
\[
 F(1)=F(2)=X,\quad F(T)=2X+O(T),\quad V=\sum_y y(y-1)^2=O(1).
\]
按相容原步先取每个有限前缀。谱幂只在这些整步上作真核乘法。保留全部桥的原键，包括时间键。

原圆律为 \(\mu\)，\(a_t\) 是第 \(t\) 条粗弧的原两端色，时间下标按 \(n\) 取模，一格为 \(s\)。同一 \(i\in I\) 绕满才有 \(G=i\)。其余报空 \(E=\{G=\bot\}\)，\(\mu(E)=1/2+O(T^2/X)\)，\(P=\mu(\cdot\mid E)\)。\(P\) 在整数格平移下精确不变。

## 1　从谱到开弧的误差

写 \(Q_i=W_s\circ 1_{\{a=i\}}\)，\(\circ\) 表示核逐点乘，桥内仍用原条件律。\(d_i,I\) 依 B277.2。记非负首向量为 \(g_i\)，
\[
 Q_i=\rho_i G_i+Z_i,\quad G_i=g_i\otimes g_i,\quad
 G_i Z_i=0,\quad |\rho_i-1|,\ \|Z_i\|_{\rm HS}\le d_i\le1/(4n).
\]
以下为所需平方和，其中 \(\alpha_i=d_i+\|(W_s-Q_i)g_i\|\)。
\[
 |I|=X+O(T^2),\quad
 \Big\|\sum_I G_i\Big\|\le C,\quad
 \sum_I\alpha_i^2+\sum_{i\ne j\in I}\langle g_i,g_j\rangle^2\le C .
 \tag{LR1}
\]
这里以及下文无下标范数指算子范数或向量二范。为核对 [O2](../physical-peakrelay277/OPEN.md)，先取较宽名单 \(I_1=\{i\in I_0:d_i<1/2\}\)。互斥性和 \(D=O(1)\) 给 \(\sum_{I_1}\rho_i^2=X+O(1),\ \sum_{I_1}\rho_i^4\ge X-O(1)\)。逐点 \(0\le\sum Q_i^2\le W_s^2\)，算子序 \(Q_i^2\succeq \rho_i^2G_i\)。用前者对向量取模得第一范数界，再展开四阶迹，异号交项 \(\sum_{i\ne j}\operatorname{Tr}Q_i^2Q_j^2=O(1)\)，故重叠平方和有界。置 \(S=\sum_{I_1}G_i\)，余项平方和由
\[
 \sum_{I_1}\|(W_s-Q_i)g_i\|^2
 \le \operatorname{Tr}(W_s^2S)-\sum_{I_1}\rho_i^2
 \le (F(4s)+\|S\|_{\rm HS}^2)/2-\sum_{I_1}\rho_i^2
\]
控制。第一步使用 \(\langle g_i,(W_s-Q_i)g_i\rangle\ge0\)。降回 \(I\) 即得 LR1。

令 \(\Pi\) 投影到 \(\log y>1/T\)，\(R=\operatorname{rank}\Pi=O(T^2)\)。实正交本征基记为 \(\xi_v\)。置
\[
 H=\sum_{\Pi}y_v^T,\quad \omega_v=y_v^T/H,\quad
 h=(\sum_{\Pi}\omega_v\xi_v^2)^{1/2},\quad e=\sum_{\Pi}\omega_v w_v .
\]
有 \(H=X+O(T\sqrt X)\)，因为补部 \( |y^T-y|\le CT y|1-y|\)，再用 Cauchy。且 \(Te=cT-\log H+\operatorname{Ent}(\omega)\le C\log T\)。

以下误差记号 \(\eta_L=L^{-1/2+o(1)}\) 可逐行放大固定对数幂。对任何以网格点起止的开弧，长 \(t=rs\)，
\[
 s\le t\le C_0\sqrt L\,\log L/c,\qquad
 \left\|P_{\rm arc}-\Gamma_t\right\|_1\le\eta_L,\qquad
 \Gamma_t(d\omega)=h(x_0)U_t(d\omega)h(x_t).
 \tag{LR2}
\]
这里比较未归一正测度，一范数取全变差范数。特别地 \(\eta_L=o(c^d)\) 对任意固定 \(d>0\) 成立。取 \(C_0\) 为任一固定常数。

给出证明以标明长弧的费用。对全部原记录的测试 \(0\le f\le1\)，积分所得的 \(W\) 开核逐点在零与 \(W_t\) 间，算子范数至多 \(e^{ct}=X^{o(1)}\)，HS 范数至多 \(\sqrt{F(2t)}=O(\sqrt X)\)，后者由凸性和 \(1\le2t\le T\)。补弧体部满足
\[
 \left\|(1-\Pi)W_{T-t}-\sum_I P_i\right\|_{\rm HS}\le CT ,
 \quad P_i=f_i\otimes f_i\ \text{为 B277.4 的投影}.
\]
这是 [P277.4](../physical-peakrelay277/Two.md) 的 HS 界。具体地，补谱 \(|y^{T-t}-y^s|\le CT y^s|1-y|\)，高谱的 \(W_s\) 部分付 \(O(\sqrt R)\)。四分之一弧的 \(\sum_{I_0}P_i\) 到 \(W_{1/4}\) 的 HS 界由 B277.4 和 [#140 B3](../physical-bands140/README.md) 得到。展开 \(\sum(P_i^2-H_i^2)\) 时一端用 \(\sum\|P_i-H_i\|_{\rm HS}^2\)，另一端用 \(\|\sum H_i^2\|+\|\sum P_i\|\)，其中 \(H_i=W_{1/4}\circ1_{\{a=i\}}\)。删 \(O(T^2)\) 项付 \(O(T)\)，换到 \(s\) 付 \(O(1)\)。再将 \(P_i\) 换成 \(G_i\) 按迹范数合计付 \(O(\sqrt X)\)。

在真非空项中，补弧 \(Q_i^{n-r}\) 换成 \(G_i\) 的迹范数代价至多 \(Cn d_i\)。解除所见弧的同号要求最多付
\(\langle g_i,(W_t-Q_i^r)g_i\rangle\le Cr e^{ct}\alpha_i\)，由幂差和非负性。故减去真非空项抵掉体部，归一前总误差为 \(X^{1/2+o(1)}\)。高部除以 \(H\) 后余下的原场开桥为 \(U_t(d\omega)\)，端权为
\(\sum_\Pi\omega_v e^{tw_v}\xi_v(x_0)\xi_v(x_t)\)。
去掉指数的一范代价至多
\[
 \sum_\Pi\omega_v(e^{tw_v}-1)
 \le(e^{cT}R/H)^{t/T}-1\le C t\log T/T
\]
由正核收缩和 Hölder。去指数后的端权逐点受 \(h\otimes h\) 支配，质量至少 \(1-te\)，正上端质量至多一。\(F(T)\mu(E)/H=1+O(T/\sqrt X)\)，故得 LR2。顺便有
\[
 \|U_t h-h\|\le\sqrt{2te}
 \tag{LR3}
\]
由同一端权比较和收缩得到。未把 \(P\) 认作开链。

## 2　名单、精确长度和当次续留

以下用任意预定 \(K\subset I\)，要求
\[
 \alpha_i\le X^{-1/4},\qquad \kappa_i^2\le L^2/X,\qquad
 \kappa_i=\langle h,g_i\rangle,\qquad
 \Theta=\sum_K\kappa_i^2 .
 \tag{LR4}
\]
取通过两项的全名单时，删号数 \(O(\sqrt X+X/L^2)\)。它们仍留在 \(G\) 的原名单，计数中按区外处理。令 \(p=4,\ u=e^{-cs},\ \lambda=1-u\asymp c\)。定义
\[
 H_{j,r}(i)=\{a_j=\cdots=a_{j+r-1}=i\},\quad
 A_{j,r}(i)=H_{j,r}(i)\cap\{a_{j-1}\ne i\},\quad
 B_{j,r}(i)=A_{j,r}(i)\cap\{a_{j+r}\ne i\}.
\]
省略 \(i\) 表示对 \(K\) 取并。读数 \(Y_j=i\) 当 \(H_{j,p}(i)\)，其余为 \(*\)。所有 \(r\ge p,\ crs\le 4L^{1/8}\) 一致有
\[
 \begin{split}
 \sum_K|P(H_{0,r}(i))-\kappa_i^2u^r|&\le\eta_L,\\
 \sum_K|P(A_{0,r}(i))-\kappa_i^2\lambda u^r|&\le C\eta_L,\\
 \sum_K|P(B_{0,r}(i))-\kappa_i^2\lambda^2 u^r|&\le C\eta_L .
 \end{split}\tag{LR5}
\]
首行用 LR2 和 \(Q_i^r=\rho_i^rG_i+Z_i^r\)，其中
\(\sum_K d_i^p\le CX^{-1/2}\)，\(\sup_K|\rho_i^r-1|\le Cr X^{-1/4}\)。
末两行取一次、二次差。两事件本身已迫使 \(G=\bot\)，在未筛选律下只乘 \(\mu(E)\)。由首行有 \(\Theta\le1+O(c)\)。

令 \(M=\lceil L^{1/8}/(cs)\rceil\)。从 \(Y_0=i\) 看，给出过去 \(M\) 步内所有 \(Y\) 和当前号，甚至给出时间 \([-Ms,0]\) 的全部原场，下一步延续概率的加权误差满足
\[
 E_P\!\left[1_{\{Y_0\ne *\}}
 \big|P(Y_1=Y_0\mid Y_0,\mathcal F_-)-u\big|\right]\le\eta_L .
 \tag{LR6}
\]
\(\mathcal F_-\) 是上述既往，不含时间零以后的原场。与首块重叠的旧 \(Y\) 在给 \(Y_0=i\) 后由过去端和 \(i\) 确定。证明时对过去和 \(i\) 任取绝对值至多一的测试，有续留要求用 \([-M,p+1]\)，无要求用 \([-M,p]\)，各自应用 LR2。在两式中把 \(Q_i^p\) 换成 \(\rho_i^pG_i\)。合计代价至多 \(C\sum_K d_i^p\)。两式分别在右端给 \(u\rho_i\kappa_i,\kappa_i\)，左端共同系数模至多 \(C\langle U_{Ms}h,g_i\rangle\)，平方和有界。即得 LR6。该式没有给未来换号区的原键。

## 3　整圈计数与同号再现

沿圆记 \(D_+\) 为极大同色 \(K\) 段中长度至少 \(2p\) 的段数。整圈同号时按零段计。置 \(\Omega=n^{-1}\sum_j1_{\{Y_j\ne *\}}\)。有
\[
 \begin{gathered}
 E_P D_+=n\lambda u^{2p}\Theta+O(n\eta_L)=(\Theta+o(1))L,\\
 E_P|D_+/L-\Omega|=o(1),\qquad
 E_\mu|D_+/L-1_E\Omega|=o(1).
 \end{gathered}\tag{LR7}
\]
两条均值误差可写成 \(O(c\Theta)+L^{-1/16+o(1)}\)，首行指除 \(L\) 后。第一式由 LR5。对第二式先数长度至少 \(p\) 的段，即 \(\sum_j1_{\{Y_j\ne *,Y_{j+1}\ne Y_j\}}\)，多记均值至多 \(O(c\Theta L+n\eta_L)\)。分成长度不超过 \(M\) 的块。在每个块中减去在本块到当前的 \(Y\) 历史下的预测，剩余为正交鞅差，各块平方和的期望至多 \(CMc\)。用 LR6 把预测换成 \(\lambda 1_{\{Y_j\ne *\}}\)，合计一范代价至多 \(n\eta_L\)。对块求三角不等式后除 \(L\)，付 \(O((Mc)^{-1/2})+\eta_L O(1/c)\)。再用 \(n\lambda/L=1+O(c+\log m/L)\) 和 \(E_P\Omega=u^p\Theta+O(\eta_L)\)。这也说明为何没有把 \(\Omega\) 换成逐样本的常数 \(\Theta\)。

在距离 \(p\le a\le M\) 的两个起点放 \(Y\)，\(v=(a-p)s\)。由 LR2 在两端各换一块 \(Q_i^p\)，有
\[
 \sum_{i,j\in K}
 |P(Y_{-a}=j,Y_0=i)-u^{2p}\rho_j^p\rho_i^p\kappa_j\kappa_i
              V_{ji}(v)|\le\eta_L,\qquad V_{ji}(v)=\langle g_j,U_v g_i\rangle .
 \tag{LR8}
\]
先换左块时，右端放开所有色，用逐点 \(\sum Q_i^p\le W_{ps}\)。换右块时，用左端非负核和 \(\|\sum \rho_j^pG_j\|\le C\)。误差核取逐点绝对值不改变 HS 范数，故不乘号数。对 \(v=0\) 取恒等。LR1、幂差及 \(U_s\) 收缩给
\[
 |V_{ii}(v)-e^{-cv}|\le C v X^{-1/4},\qquad
 \sum_{i\ne j}V_{ji}(v)^2\le C(1+v)^2 .
\]
第二式先减去 \(e^{-cv}\langle g_j,g_i\rangle\)，用 \(\|(U_v-e^{-cv})g_i\|\le C v\alpha_i\)，再按 \(j,i\) 求和。故
\[
 \begin{aligned}
 P(Y_{-a}=Y_0\ne *,\ H_{-a,a+p}^{\,c})&\le C\eta_L,\\
 P(Y_{-a}\ne *,\,Y_0\in S_{Y_{-a}})&\le
 C\eta_L+C(1+v)\sqrt{k L^2/X}.
 \end{aligned}\tag{LR9}
\]
第二行每个 \(S_j\subset K\setminus\{j\}\) 至多 \(k\) 项，用 Cauchy 和 LR4。第一行比较全连号的嵌套事件。该消去对辨别离开后真重访很重要。
