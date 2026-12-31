# 同一套色的细分、起段与熵

沿 [首页](Clockwork.md)。以下 \(O_\infty\) 表示比 \(L\) 的任何固定负幂更小的非负误差，\(B_L=C\exp(Cq^3)=X^{o(1)}\) 可逐行放大，\(n=T/a=L^{1+o(1)}q\)，\(q^3=o(L)\)。\(U_v=e^{-cv}W_v\)，\(\|U_v\|=1\)。在每一有限格先按它自己的 \(F,X,L,c\) 做证明，网格长度及所有真核按实际整步。形状分母先固定，所有依原格的小误差允许在原限序中先送走。

## 1　原号只换时间幂

用 [B277.1–7](../physical-peakrelay277/BRIDGES.md) 的同一套两端对称色 \(h_i\)、\(I_0,f_i\)。选色时一次性在 [#119 W2](../physical-wide119/README.md) 允许的平移不变子空间内做，加入 [Grid](Grid.md) 所用 \(1/(4M)\) 平移。破同分仍在不变坐标上做。所有时间步长均用该函数。取
\[
 Q_i=W_a\circ h_i,\qquad
 d_i=\|Q_i-f_i\otimes f_i\|_2+
              \|W_{2a}\circ h_i-f_i\otimes f_i\|_2
\]
其中核二范数为 HS 范数。由 [B1](../physical-bands140/README.md)，在 \(a\le v\le 16\) 有
\[
 |F(v)-X|+\|W_v-W_{1/4}\|_2^2\le B_L.
\]
确实在 \(\log y\ge-1\) 上用根数、平方和与一阶带符号和，后者由 \(F(1)=F(2)\) 和窗外尾界得出。窗外在 \(a\) 时的和由半程二范给出。故 B277.2 的 \(D\le B_L\)，包括任一二分中间层。原 \(G\) 与每次二分后的全圈报告之间的错配总计 \(X^{-1+o(1)}\)。相邻两层先用 B277.3 细层全片比偶片，再对相同端片以同一色表只付两边筛号差集。删号数均至多 \(Cn^2 B_L\)，在另一方每号至多 \(2/F(T)\)，层数为 \(O(1+\log q)\)。

在 \(I_a=\{i\in I_0:d_i\le1/(4n)\}\) 上取
\[
 Q_i=\rho_i G_i+Z_i,\quad G_i=g_i\otimes g_i,\quad g_i\ge0,\quad
 \|g_i\|=1,\quad G_i Z_i=0,\quad |\rho_i-1|,\ \|Z_i\|_2\le d_i .
\]
最大根简单，故 \(g_i\) 不变。注意 \(G_i\) 是投影，整号 \(G\) 是随机量。置
\[
 \alpha_i=d_i+\|(W_a-Q_i)g_i\|,\quad
 \epsilon_L=e^{-\sqrt{L(1+q^3)}},\quad
 K=\{i\in I_a:\alpha_i\le\epsilon_L\}.
\]
有
\[
 \begin{gathered}
 \|\sum_{I_a}G_i\|\le C,\quad
 \sum_{I_a}\alpha_i^2+\sum_{i\ne j\in I_a}\langle g_i,g_j\rangle^2
      \le X^{o(1)},\qquad |\,|K|-X\,|+|I_0\setminus K|\le X^{o(1)},\\
 \sum_K d_i^4=O_\infty .
 \end{gathered}                                                  \tag{SR4}
\]
核对常数时用 \(0\le\sum Q_i^2\le W_a^2\) 逐点和 \(Q_i^2\succeq\rho_i^2G_i\) 的算子序。前者仅对输入取模后估范数。互斥性给 \(\sum_{I_a}\rho_i^2=X+O(n^2 B_L)\)，因为删去的核平方和至多用 \(\sum d_i^2\) 和删号数控制。四阶可用 \(\sum\rho_i^4\ge 2\sum\rho_i^2-|I_a|\)。展开 \(\|\sum Q_i^2\|_2^2\le F(4a)\)，异号项给重叠平方和 \(O(n^2 B_L)\)。记 \(S_0=\sum G_i\)，则
\[
 \sum\|(W_a-Q_i)g_i\|^2
 \le \operatorname{Tr}(W_a^2 S_0)-\sum\rho_i^2
 \le \tfrac12(F(4a)+\|S_0\|_2^2)-\sum\rho_i^2 .
\]
第一步用 \(g_i\ge0\)。由此平方和只付 \(O(n^2 B_L)\)，故 \(\epsilon_L^2\sum d_i^2=O_\infty\)。

在间隔 \(a\) 的整圈只接收 \(K\) 得报告 \(G_f\)，与原 \(G\) 错配 \(X^{-1+o(1)}\)。以下
\[
 E=\{G_f=\bot\},\quad P=\mu(\cdot\mid E),\quad P_+=\mu(\cdot\mid E^c),
 \qquad \mu(E)=1/2+X^{-1+o(1)} .
\]
\(E\) 在细网整数时移及所取空间平移下严格不变。短圆 \(8a\) 用同一 \(K\) 和同一套 \(h_i\)，全八弧都报一个保留号的补事件概率至多 \(X^{-1+o(1)}\)。这是 B277.3 在 \(n=8\) 的结论和额外删号费用。这里只用格步正性，没有跨方向、跨裸史或另选一套短圆号。

## 2　原空号上的开窗误差

按 [LR1–3](Runs.md) 在原立方的 \(\Pi={\bf1}_{\log y>1/T}\) 取
\[
 H=\sum_\Pi y_v^T,\quad \omega_v=y_v^T/H,\quad
 h=(\sum_\Pi\omega_v\xi_v^2)^{1/2},\quad
 e=\sum_\Pi\omega_v w_v=O(\log T/T),
 \quad p_i=\kappa_i^2,\quad \kappa_i=\langle h,g_i\rangle.
\]
最后的 \(h\) 与色指标 \(h_i\) 分开。\(0\le p_i\le1\)，\(\theta=\sum_K p_i\)，\(b_i=p_i/\theta\)。\(\theta=0\) 时相应带权项为零。记
\[
 u=e^{-ca},\quad\lambda=1-u,\quad
 m_0=\lceil L^{1/12}/\lambda\rceil,\quad
 \lambda^{-1}=L^{o(1)}q,\qquad m_0\lambda\to\infty .
\]
对任意以细网点起止的窗 \(t\le 3(m_0+10)a\) 保留整段原场，有
\[
 \|P_{\rm win}-hU_t(d\gamma)h\|_1\le \eta,\qquad
 \eta=L^{-11/12+o(1)},\quad m_0\eta/\lambda=o(1).               \tag{SR5}
\]
直接沿 LR2 的证明在**旧网格**向外包到整弧，长 \(v\le t+2s\)，可另多包一弧。体部与真非空项相减的误差为 \(X^{-1/2+o(1)}\)，因 \(cv=O(L^{1/12}+1)\)。峰头端权去掉 \(e^{vw_i}\) 的费用至多
\[
 (e^{cT}\operatorname{rank}\Pi/H)^{v/T}-1=O(v\log T/T).
\]
逐点包络与端权的质量差亦至多 \(ve\)。裁回内窗再付 \(2ve\)，由 [J10](Trace.md) 在两端用向量取模、积分后比较共同下测度。改成 \(G_f\) 的错配已计。这里 \(m_0\eta/\lambda\le L^{-1+2/12+2/3+o(1)}\)。使用 LR2 中固定更长弧的粗误差会丢失这个因子。另有 \(\|U_v h-h\|\le(2ve)^{1/2}\)，由向量取模和收缩。

记第 \(j\) 条细弧色为 \(a_j\)，\(p=4\)。\(H_{j,l}(i)\) 指从 \(j\) 起连续 \(l\) 条弧全报 \(i\in K\)，\(A_{j,l}(i)=H_{j,l}(i)\cap\{a_{j-1}\ne i\}\)。\(Y_j=i\) 若 \(H_{j,p}(i)\)，其余为 \(*\)。对 \(p\le l\le 2m_0\)，
\[
 \begin{split}
 \sum_i |P(H_{0,l}(i))-u^l p_i|&\le C\eta,\\
 \sum_i |P(A_{0,l}(i))-\lambda u^l p_i|&\le C\eta .
 \end{split}                                                      \tag{SR6}
\]
用 SR5 和 \(Q_i^l=\rho_i^lG_i+Z_i^l\)，\(\sum_K d_i^p=O_\infty\)，再取一次差。故 \(\theta\le1+O(\lambda+\eta)\)。

令 \(l\ge2p\) 固定，\(J_j=i\) 若 \(A_{j,l}(i)\)，其余为 \(*\)，\(N_l=\sum_j{\bf1}_{J_j\ne *}\)。有
\[
 E_P N_l=\theta L+o(L),\qquad E_P(N_l-2L)_+=o(L).                 \tag{SR7}
\]
第一式由 \(n\lambda\sim L\)。为核第二式，\(N_l\) 至多为 \(\sum_j{\bf1}_{Y_j\ne *,Y_{j+1}\ne Y_j}\)。在任一连续 \(m_0\) 步内，给本块至 \(Y_j\) 的既往，续留概率在 \(Y_j\ne *\) 上与 \(u\) 的加权平均绝对差为 \(O(\eta)\)。确实比较续留和未要求续留两式，对既往和 \(i\) 乘任意模不超过一的函数。既往横跨本块已知的 \(p\) 条同色弧时只用 \(i\) 和以前的原场。用 SR5，将 \(Q_i^p\) 换成首项，合计付 \(\sum_K d_i^p\)，两式右端系数为 \(u\rho_i\kappa_i,\kappa_i\)。左端系数模至多 \(C\langle U_v h,g_i\rangle\)，平方和由 SR4 有界。分块减去本块内的条件均值，鞅差平方和期望至多 \(Cm_0\lambda\)。各块取三角不等式，除以 \(L\) 后总误差至多
\[
 C(m_0\lambda)^{-1/2}+C\eta/\lambda+o(1)=o(1).
\]
预测之和至多 \(n\lambda+o_{L^1}(L)\)，得第二式。

## 3　一张片与同段的多次重复

置 \(f=\sum_K\kappa_i g_i\)。由逐点互斥 \(\sum_K u^p Q_i^p h\le U_{pa} h\)，得
\[
 f\le(1+O(\lambda+\epsilon_L))
       \Big(U_{pa}h+\sum_K |Z_i^p h|\Big),\qquad
 \|f\|^2\le (1+O(\lambda))\theta+O(\sqrt e)+O_\infty .
\]
第二式用 \(\langle f,h\rangle=\theta\) 及 \(\|f\|\le C\)。给号 \(i\) 后取单片 \(\nu_i=g_i^2dx\)，用 \(\arg\max\kappa_j g_j(x)\) 判号，破同分固定。则
\[
 \sum_K p_i\,\nu_i\{\text{错}\}\le
 \sum_{i\ne j}\kappa_i\kappa_j\langle g_i,g_j\rangle
 =\|f\|^2-\theta=o(1).                                            \tag{SR8}
\]
这是加权先验，保留了所有通过 SR4 的号，即使 \(p_i X\) 无界。

对固定正整数 \(k\)，取 \(l=p(k+1)\)，在一次 \(A_{0,l}(i)\) 中读 \(p,2p,\ldots,kp\) 处的片。条件在 \(P\) 内，其联合次测度按号到
\[
           \lambda u^l p_i\,\nu_i^{\otimes k}
\]
的一范误差和为 \(o(\lambda)\)。确实先在 \(H_{0,l}\) 中换每个 \(Q_i^p\) 为首项，误差合计 \(O_k(\eta+\sum_K d_i^p)\)。再减去多一条左端同色的 \(H_{-1,l+1}\)，最左块改作 \(p+1\)。两项系数分别为 \((u\rho_i)^lp_i,(u\rho_i)^{l+1}p_i\)。这一步只除了一次起段概率。另在 \(H_{0,4}\) 中读 \(x_a,x_{2a},x_{3a}\)，则按号到 \(p_i\nu_i^{\otimes3}\) 的一范误差和为 \(o(1)\)。先增两端各 \(p\) 弧，按 SR6 损失 \(O(\lambda+\eta)\)。两侧换首项后内段为
\[
 \nu_{i,r}(d\gamma)=\rho_i^{-r}g_i Q_i(d\gamma_1)\cdots
          Q_i(d\gamma_r)g_i\qquad(r=4).                           \tag{SR9}
\]
对内段的固定四个因子逐一用首项替换，每号费用 \(O(d_i)\)。求和用 \(\sum p_i\le C\)。这也证明保留整段原场时，\(P|_{H_{0,4}(i)}\) 到 \(p_i\nu_{i,4}\) 的一范误差和为 \(o(1)\)。

## 4　起段标号的总相关

对上节每个固定 \(l=p(k+1)\)，有
\[
 \operatorname{TC}_P((J_j)_{j<n})=o(L^2),\qquad
 H_P((J_j)_{j<n})=L\mathcal H+o(L^2),
 \quad \mathcal H=\sum_K p_i\min(L,\log(1/p_i)).                  \tag{SR10}
\]
若 \(\theta\to0\)，由 SR7、每处一位发生标志与 \(\log |K|\le L+o(1)\) 直接得。以下沿 \(\liminf\theta>0\)。把 \(J_0\ne *\) 记为 \(B\)，则 \(P(B)\asymp_l\lambda\)。最近的旧同色块记为
\[
 J_-=(r,Y_{-r}),\qquad
 r=\min\{p\le d\le m_0:Y_{-d}\ne *\}.
\]
未见记缺。给 \(B\) 后未见概率 \(o(1)\)。因在 \(B\) 上前 \(p-1\) 个 \(Y\) 必为星，未见的联合事件连续 \(m_0+1\) 个平移互斥。分母 \(m_0 P(B)\to\infty\)。

为避免把轻号菜单上端用在集中先验上，直接作带权平方比较。对 \(p\le r\le m_0,\ v=(r-p)a\)，置 \(V_{ji}=\langle g_j,U_vg_i\rangle\)。如 [LR8](Runs.md)，有
\[
 \begin{split}
 \sum_{i,j}\left|P(Y_{-r}=j,Y_0=i)
 -(u^2\rho_i\rho_j)^p\kappa_i\kappa_j V_{ji}\right|&\le C\eta,\\
 |V_{ii}-e^{-cv}|&=O_\infty,\qquad
 \sum_{i\ne j}V_{ji}^2\le X^{o(1)} .
 \end{split}                                                     \tag{SR11}
\]
第一行在 SR5 两端各留 \(p\) 弧，先换一端时另一端同色核之和逐点受 \(U_{pa}\) 控制。另一端换掉后，首投影之和的算子范数由 SR4 控制。误差取逐点绝对值，二范不变。第二行对 \(U_a^r\) 作幂差，有 \(\|(U_v-e^{-cv})g_i\|\le C r\alpha_i\)。平方求和再用 SR4。对角和减去完整同号的 \(H_{-r,r+p}\)，按 SR6 得在 \(B\) 上前号等于本号的总条件概率至多 \(C m_0\eta/P(B)=o(1)\)。

对每个 \(r\) 的异号格，限制 \(B\) 及最近性只会减小质量。把条件质量按 SR11 的主项除 \(P(B)\) 截小，加上缺失和同号格的删除，总代价 \(o(1)\)。所得次测度相对于参考 \(b_i b_j/(m_0-p+1)\) 的密度平方积分至多
\[
 \frac{C m_0}{P(B)^2}\sum_{r=p}^{m_0}\sum_{i\ne j}V_{ji}^2
 \le X^{o(1)} .
\]
零权位置按零处理。归一后到该积参考的 KL 由 Jensen 至多 \(o(L)\)，从而自身互信息亦至多 \(o(L)\)。有限目标 \(i\) 的条件熵按 TV 换回，只损失 \(o(L)\)。因此
\[
 I_{P(\cdot|B)}(J_0:J_-)=o(L).
\]

**为何还能给整块的既往。** 在 \([-m_0-1,l]\) 上用一次 SR5。给 \(B,r,j\) 后，最近性只取决于 \(j\) 与从 \(-r+p\) 往右的颜色。横跨这份已知块的早期起段，若结束于该块内，可由其以前的记录和 \(j\) 复原。若延伸到其右端以后并在零前结束，会违反最近性，因为末 \(p\) 条弧已组成更近的一个 \(Y\)。跨过时间零的早期起段由左端异号排除。因此所有 \(J_{-m_0},\ldots,J_{-1}\) 由 \(r,j\) 和 \([-m_0-1,-r]\) 的记录决定。在该块内积去原场，以 \((u\rho_j)^pG_j\) 换 \(u^pQ_j^p\)。误差合计至多 \(C m_0\sum_Kd_j^p\)，因对目标 \(i\) 的条件互斥，撤去它们后右边全用收缩。换后旧记录与目标号给 \(r,j\) 独立，总 TV 代价除 \(P(B)\) 后为 \(o(1)\)。故
\[
 I_P(J_0:J_{-m_0},\ldots,J_{-1})\le\log2+o(\lambda L).
\]

**接回整圈。** 按 \(m_0\) 个起点分组，组间和绕回预留 \(l+3\) 个空位。最后不足一组的余位并入舍弃区。舍弃位数 \(o(n)\)，其熵和用 SR6 的 \(O(\lambda L+1)\) 单位上端得到 \(o(L^2)\)。组内逐项用刚证的既往估计。每组与先前各组的原场跨度之间留两条至少 \(a\) 的真空隙。在未筛选圆中，空隙核 \(W_v(x,y)\le\sqrt{W_v(x,x)W_v(y,y)}\)，故两段对各自正端权积概率的支配对数至多
\[
 \log(e^{cT} F(v_1) F(v_2)/F(T))=O(L).
\]
这里 \(F(v)\le C X\) 于 \([a,T]\)，由短端界及凸性。给二元 \(E\) 时先加 \(\log2\) 再除 \(\mu(E)\)，仍为 \(O(L)\)。组数 \(O(n/m_0)=o(L)\)。总相关链式给 SR10 首式。由 SR6，单点熵和为 \(n\lambda u^l\theta H(b)+o(L^2)\)。\(\theta H(b)=\mathcal H+O(1)\)，因 \(\theta\log\theta=O(1)\)，且 \(\sum_{p_i<1/X}p_i\log(1/(Xp_i))\le |K|/(eX)\)。这证明末式。
