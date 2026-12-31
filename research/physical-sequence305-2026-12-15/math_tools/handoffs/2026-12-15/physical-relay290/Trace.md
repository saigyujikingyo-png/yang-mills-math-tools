# 空号弧上的可逆链，驻留区与删去区外时间

沿 [Reset.md](Reset.md) 的同格 A277.9 与 P277.6 输入，\(L\ge m,\ c\sim1/m\)。以下所有测量、开弧、跨步和乘法都只用原格相容整步。保留原 \(G=J_F\)。层与空间限序同 [#277 §1](../physical-peakrelay277/README.md)。字母和算子可以依格变化。以下把真实片写作 \(X_t\) 或 \(x_t\)，\(X\) 单独出现时仍是逆纯度。\(R\) 单独作标量时为高部秩，带片参数的 \(R(x)\) 为压缩后的读数。

有三层结论。

1. 空号条件下，在预定起点、长 \(O(1/c)\) 的开弧上，原场本身有一个从峰头算出的正端权近似。把大批单片区压成点，其余保留整张片，所得过程有定量的平稳可逆链近似。按平稳质量加权，保留点在 \(ct\) 时间下的离开率到一的平均绝对误差趋零。见 J8–J17。
2. 若保留点的质量有正下端，条件从保留点出发，删去区外的网格时刻，按剩下的时刻计时，有一个速率恰为一的可逆跳跃链近似。任意固定有界的这种时间段内，随格加密的整列读数总变差趋零。该链含至少 \(X^{1-o(1)}\) 个有质量的标签，且在有界时间内离开某标签后重访它的概率趋零。若空号的单片真律对非空号的单片真律单向连续，即任意依格事件的非空条件概率趋零则空号条件概率也趋零，可以保留原时间和原单片 \(J\)。见 J18–J21、J27 与 §10。
3. 单片读数足够弥散并不保证第二项中的时间无损。两张片与三张片的符号相关能排除原标签上的任何马尔可夫近似，见 [Models.md](Models.md)。整圈少重置的指数界 J5–J7 没有附加条件。

这里的可逆链是一列实际有限格上构造的链。未主张有共同可数状态空间上的极限，也未把绕回的整圈当作平稳开链。

## 1　分离完整开弧

写 \(U_t=e^{-ct}W_t\)。用 [F277.2](../physical-peakrelay277/Four.md) 的高部 \(\mathcal H=\{p:\log y_p>1/T\}\)，
\[
 H=\sum_{\mathcal H}y_p^T=X+O(T\sqrt X),\quad
 \omega_p=y_p^T/H,\quad w_p=c-\log y_p,\quad
 h=\Big(\sum_{\mathcal H}\omega_p\xi_p^2\Big)^{1/2},\quad
 e=\sum_{\mathcal H}\omega_p w_p\le C\log T/T.                         \tag{J8}
\]
末式由 \(Te=cT-\log H+\operatorname{Ent}(\omega)\)、\(\operatorname{Ent}(\omega)\le\log R\) 得到。首向量严格正，故 \(h>0\)，且 \(\|h\|=1\)。

取网格起点，在长 \(t=rs,\ s\le t\le A/c\) 的弧上保留全部原片。\(A>0\) 固定。记 \(\Gamma_t\) 为端权 \(h(x_0),h(x_t)\) 中间乘每一实际步 \(U\) 的非负测度，质量 \(q_t=\langle h,U_t h\rangle\)。有

\[
 1-te\le q_t\le1,\qquad
 \operatorname{TV}\big(\mathcal L_T(\text{开弧}\mid G=\bot),\Gamma_t/q_t\big)
                 \le C_A(T/\sqrt X+te).                              \tag{J9}
\]

证明。任一弧事件 \(E\) 的开核 \(K_E\) 按校准的 \(W\) 积分，逐点 \(0\le K_E\le W_t\)。其算子范数至多 \(e^{ct}\)，HS 范数至多 \(\sqrt{F(2t)}=O_A(\sqrt X)\)，后者由 \(2t\ge1\) 及首根界。将真实补弧的体部按 [P277.4](../physical-peakrelay277/Two.md) 换成 \(\sum_{i\in I} P_i\)，未归一误差 \(O_A(T\sqrt X)\)。再换为 [O2](../physical-peakrelay277/OPEN.md) 的 \(\sum_{i\in I} G_i,\ G_i=g_i\otimes g_i\)，用逐号迹范数 \(O(d_i)\) 和 Cauchy。这里 \(Q_i=\rho_i G_i+Z_i,\ g_i\ge0,\ \|Z_i\|_2\le d_i\)，与全报告 \(G\) 区分。

真非空事件的补弧为 \(Q_i^{n-r}\)，换成 \(G_i\) 的迹范数至多 \(Cnd_i\)，因为 \(n-r\ge2\)。此时解除所见弧的全部读号要求，按正路径嵌套，每个号多出的未归一质量至多
\[
 \langle g_i,(W_t-Q_i^r)g_i\rangle
                  \le C_A r\,\|(W_s-Q_i)g_i\|.
\]
最后一步为幂差逐项替换。按 O2 求和也是 \(O_A(T\sqrt X)\)。因而上述体部恰与真非空项相消，误差对弧事件一致。

剩下高部除以 \(H\)，是原场 \(U\) 的开路径乘有符号端权
\(\sum_{\mathcal H}\omega_p e^{tw_p}\xi_p(x_0)\xi_p(x_t)\)。
先去掉 \(e^{tw_p}\)，总代价至多 \(C_A te\)，因 \(\langle |\xi_p|,U_t|\xi_p|\rangle\le1\)。新端权逐点至多 \(h(x_0)h(x_t)\)，且总质量为 \(\sum\omega_p e^{-tw_p}\ge1-te\)。由 \(q_t\le1\)，改成 \(h,h\) 的费用至多 \(te\)。用 A277.15 归一化即得 J9。

还有一个方便的比较。置
\[
 h_a=\Big(\sum_{\mathcal H}\omega_p e^{-2aw_p}\xi_p^2\Big)^{1/2}
                         \le h,\ U_a h .                             \tag{J10}
\]
第二上端使用真实核正性，先对向量积分再取模。若在 \(\Gamma_t\) 的左、右各积去 \(a,d\)，所得测度与 \(\Gamma_{t-a-d}\) 都支配端权 \(h_a,h_d\) 的开路径，其质量至少为 \(\sum\omega_p e^{-tw_p}\)。后一句用向量 Cauchy 后代入 \(U_{t-a-d}\)。两测度的一范数差至多 \(2te\)，包括中间只留一个点。

## 2　从原格得到一条平稳可逆链

取 \(b\) 为 \(s\) 的倍数，\(\delta=cb\to0,\ b\to\infty\)。以下可取 \(b\) 最接近 \(m^{3/4}\) 的网格时长。定义

\[
 \sigma(dx)=h(x)U_b h(x)\,dx/q_b,\qquad
 P(x,dy)=\frac{U_b(x,y)h(y)\,dy}{U_b h(x)} .                         \tag{J11}
\]
平稳性和可逆性由对称性直接得出。这个核通常依赖 \(b\)。对 \(Nb\le A/c\)，J9 中等距 \(N+1\) 张片的律距 \(\sigma P^{[N]}\) 至多 \(C_A(T/\sqrt X+Nbe)\)，中括号表示全路径律。实际在 \(\sigma P^{[N]}\) 下，归一的 \(\Gamma_{Nb}\) 的密度为
\[
  \frac{q_b}{q_{Nb}}\prod_{j=1}^{N-1} (U_b h/h)(x_j).
\]
前因子至少一，由非负谱。乘积低于一的不足量至多各因子不足量之和。每项平均至多
\[
 q_b^{-1}\int U_b h\,(h-U_b h)_+\le
 q_b^{-1}\int (h^2-h_b^2)\le 2be/q_b.
\]
同理 \(\|\sigma-h^2dx\|_1\le Cbe\)。以上不需要 \(h\) 精确为首向量。

## 3　单片驻留区

取 P277.6 的单片号 \(J\)。从 \(I\) 留下集合 \(K\)，条件为
\[
 \alpha_i:=d_i+\|(W_s-Q_i)g_i\|\le X^{-1/4},\quad
 \int_{\{J\ne i\}} g_i^2\le c,\quad
 p_i:=\Pr_T(J=i)\le L/X,\quad \sigma(J=i)\le 6L/X .                   \tag{J12}
\]
若需要也可交 J4 的 \(B_1\)。由 O2、P277.6 后的平均界、\(\|g_i-f_i\|\le Cd_i\) 及计数，有
\[
 |I\setminus K|\le C(\sqrt X/c+X L^{-4/3}+X/L+nR)=o(X).
\]
设 \(\kappa_i=\langle h,g_i\rangle,\ \gamma=c/(c+\sqrt e)\)，定义互不相交的单片集合
\[
 D_i=\{J=i,\ h\le2(\kappa_i+\gamma/\sqrt X)g_i\},\quad i\in K,\quad
 D_*=\bigcup_{i\in K}D_i,\quad \epsilon=c+e/c+1/L.                    \tag{J13}
\]
若用 \(D_*\) 表示区域，后文 \(D\) 的旧费用仍只取 B277.2。下列三个估计同时成立，
\[
 \begin{split}
 &\sum_K\|1_{D_i}h^2-\kappa_i^2 g_i^2\|_1\le Cc,\\
 &\Pr_T\big(G\ne\bot,\ x_0\notin D_G\big)\le C\epsilon,
       \qquad D_G=\varnothing\ \text{若 } G\notin K,\\
 &\Pr_T\big(\text{中心报 }D_i\text{ 与前后各两条弧同报 }i\in K
                 \text{ 的两份报告有别}\mid G=\bot\big)\le Cc.
 \end{split}                                                        \tag{J14}
\]
第三行两份报告在未读到 \(K\) 内正号时各报同一个空符。

证明。由 O2 的 \(\sum G_i\preceq C I\)，\(\sum\kappa_i^2\le C\)。置 \(a=2s,\ v=U_a h,\ d=(v-h)_+\)。J10 给 \(\|d\|^2\le2ae,\ \int vd\le2ae\)。用逐点 \(Q_i^2\le W_{2s}\) 得
\[
  e^{-ca}\rho_i^2\kappa_i g_i\le v+r_i,\quad
 r_i=e^{-ca}|Z_i^2 h|,\qquad
 \sum_K\|r_i\|^2\le\sum_K d_i^4\le C X^{-1/2}.
\]
记
\(\Delta_i=\int g_i(h-\kappa_i g_i)_+=\int g_i(\kappa_i g_i-h)_+\)。
后式在 \(\{J=i\}\) 外至多 \(c\kappa_i\)，在其内用上式，得
\[
 \Delta_i\le Cc\kappa_i+C\|r_i\|+\int_{\{J=i\}}g_i d,\qquad
 \sum\Delta_i^2\le C(c^2+e),\qquad \sum\kappa_i\Delta_i\le Cc .
\]
平方和用互斥性。最后一项用 \(\kappa_i g_i\le C(v+r_i)\) 于各自的 \(\{J=i\}\)，再用 \(\int vd\le 2ae\)。这里没有将 \(\sqrt e\) 一概写成 \(O(c)\)。

在 \(\{J=i\}\setminus D_i\) 有 \(h-\kappa_i g_i\ge(\kappa_i+\gamma/\sqrt X)g_i\)。故
\[
 X^{-1}\sum_K\int_{D_i^c} g_i^2
       \le C(c+(c+\sqrt e)/\gamma)\le C(c+e/c),\qquad
 \sum_K\kappa_i^2\int_{D_i^c}g_i^2\le Cc .
\]
在 \(D_i\) 内，\(|h^2-\kappa_i^2g_i^2|\le(3\kappa_i+2\gamma/\sqrt X)g_i|h-\kappa_i g_i|\)，求和证第一行。由 [B277.11](../physical-peakrelay277/BRIDGES.md) 的单片收缩、B277.3 和 J12 删号得第二行。

在 \(\Gamma_{4s}\) 下，中心在 \(dx\) 且四弧全报 \(i\) 的真密度为 \(e^{-4cs}(Q_i^2 h)^2dx\)。按 \(K\) 求和，它们到 \(\kappa_i^2g_i^2dx\) 的一范数差之和至多 \(C(c+X^{-1/4})\)。用前述 \(r_i\) 平方和即可。两份报告在报同一 \(i\) 的交集上，质量即这份密度在 \(D_i\) 上的积分。用第一行、J9–10 证第三行。这一步只判中心的实际单片，未给预测器四条弧的额外信息。

## 4　一次压缩后的记忆和返回

定义 \(R(x)=i\) 于 \(D_i\)，在其余区域保留完整 \(x\)，使两类输出不相交。令 \(\pi\) 为 \(\sigma\) 的像，\(\mathsf P\) 是 J11 的平稳相邻对同时推到 \(R\) 后的条件核。对 \(\pi_i>0\) 的点有
\[
 \pi_i\mathsf P_{ij}
     =q_b^{-1}\langle 1_{D_i}h,U_b1_{D_j}h\rangle .                  \tag{J15}
\]
保留完整片的部分按同一公式对可测集合取值。这是可逆核。记 \(\theta=\pi(K)\)。对 \(Nb\le A/c,\ N\ge1\)，
\[
 \begin{split}
 &\operatorname{TV}\big(\mathcal L_T((R(x_{jb}))_{j=0}^N\mid G=\bot),
                        \pi\mathsf P^{[N]}\big)
       \le C_A\big(T/\sqrt X+N(c+be)\big),\\
 &\sum_{i\in K}\pi_i|(\mathsf P^l)_{ii}-e^{-l\delta}|
       \le C_A\, l(c+be),\qquad 1\le l\le N.                        \tag{J16}
 \end{split}
\]
特别
\[
  \sum_{i\in K}\pi_i
      \left|\frac{1-\mathsf P_{ii}}{\delta}-1\right|
           \le C(\delta+1/b+e/c)=o(1).                             \tag{J17}
\]
左侧只给保留点收费。其余未压缩部分的离开率可以很大。

证明第一行。在 J11 的三时刻平稳链中，先把中心的 \(D_i\) 事件换成四条弧同号 \(i\)。具体地，先用 §2 回到 \(\Gamma_{2b}\)，再用 J10 缩到中心窗和 J14 的证明，总代价 \(O(c+be)\)。积分余下两端，带号 \(i\) 的联合端点核为
\[
 h(x)h(y)e^{-4cs}\big(U_{b-2s} Q_i^4 U_{b-2s}\big)(x,y).
\]
以 \(\rho_i^4 G_i\) 替代 \(Q_i^4\)，各号一范误差和至多 \(C\sum_K d_i^4\)。这是先在核上逐点取绝对值，再用两侧向量的二范及 \(\|Z_i^4\|_2\le d_i^4\)。新联合核逐号分成两个非负向量的乘积。由边缘收缩，若一组联合非负测度总一范误差为 \(u\)，比较组逐号乘积，则用原组的质量与原组两条件边缘的乘积，误差至多 \(6u\)。可先逐号把比较组调到原质量，再各换一次边缘，零质量任取。

因此 \(X_{-b},X_b\) 在给 \(R(X_0)\) 后的条件独立误差，按 \(\pi\) 平均为 \(O(c+be)\)。在保留完整点的区域，条件独立本来精确。由 J11 的真实马尔可夫性，给左右邻点后可以各自补齐全部过去和未来，这个平均误差仍是上端。把预测下一个 \(R\) 的全过去条件律换为只给当前 \(R\) 的条件律，按真过去平均至多付这个误差。逐步替换后再用 §2，即证第一行。

第二行先比较 J11 的两个时刻 \(0,lb\)，把两端各向外增 \(2s\)。J10 及 §2 只付 \(O((lb+4s)e)\)。两处同时用 J14 的四弧条件后，同号 \(i\) 的未归一质量是
\[
 e^{-8cs}\langle h, Q_i^4 U_{lb-4s} Q_i^4 h\rangle .
\]
替换两端四次幂的总误差至多 \(C\sum_K d_i^4\)。由
\(\|(W_s-1)g_i\|\le\alpha_i\)，整步伸长给
\(\|U_{lb-4s}g_i-e^{-c(lb-4s)}g_i\|\le C lb\, X^{-1/4}\)。
所以各号质量到 \(e^{-l\delta}\kappa_i^2\) 的一范差至多 \(C_A(c+lbe)\)。再用 J14 第一行、\(\|\sigma-h^2dx\|_1\le Cbe\) 和 J16 第一行到 \(l\) 为止的误差，证第二行。这里的 \(lb\le A/c\) 及 \(L\ge m\) 保证 \(lb X^{-1/4}=o(c)\)。

## 5　返回、容量和删时

以下令 \(\delta\asymp m^{-1/4}\)，或更一般地 \(\delta\to0\) 且 \(\delta\ge m^{-1/4}/2\)。对任意固定 \(A>0\)，在 \(N=\lfloor A/\delta\rfloor\) 步内，平稳的 \(\mathsf P\) 链离开某个保留点后重新回到它的概率至多
\[
 \sum_{l=2}^N (N+1-l)\sum_i\pi_i
           \big((\mathsf P^l)_{ii}-\mathsf P_{ii}^l\big)
 \le C_A(c+be)/\delta^3=o(1).                                      \tag{J18}
\]
用 J16，另对一步对角误差作幂差，付 \(l\) 倍。最后一步因
\(e/c=O(\log L/L)\) 且 \(L\ge m\)。由 J16 第一行，空号真实弧的保留点也有这种不重访性质。这一结论检查的是给定网格，未要求所有原步都不折返。

令 \(\tau=\inf\{j\ge1:R_j\in K\}\)，从 \(i\in K\) 开始，置 \(P^\dagger_{ik}=\Pr_i(R_\tau=k)\)。平稳性给
\[
 \sum_{i\in K}\pi_i E_i \tau\le1 .
\]
把左边展开成尾和并平移到同一终点，所得事件是最后一次在 \(K\) 的位置各不相同。故在所有正质量保留点上首返有限，反转每条首返路径给详细平衡 \(\pi_i P^\dagger_{ik}=\pi_k P^\dagger_{ki}\)。区外部分保留了完整片，因此这个首返矩阵也正是 J11 从 \(D_i\) 内按 \(\sigma(\cdot\mid D_i)\) 起步、首次重入 \(D_*\) 的去向律。多次回访用到 J16 的近似。

以 J11 的实际 \(b\) 步可逆核定义集合容量
\[
 \operatorname{cap}_b(i)=
  \inf_{f|_{D_i}=1,\ f|_{D_*\setminus D_i}=0}
       \tfrac12\int \sigma(dx)P(x,dy)(f(x)-f(y))^2
      =\pi_i(1-P^\dagger_{ii}).                                    \tag{J19}
\]
证明等式，对区外点取先入 \(D_*\) 时落入 \(D_i\) 的概率，永不进入的事件给零。所得函数在区外调和，任意零边值扰动与它的交叉能量为零。按边值积分 \(\langle f,(1-P)f\rangle_\sigma\) 即得等号。这是正端权和 \(b\) 步压缩下的容量。未将其等同于原一步杀死或原 Wilson 更新的容量。

首返到同一点且至少用两步的质量，在 \(\tau\le N\) 时由 J18 去掉因子 \(N+1-l\) 上控，在 \(\tau>N\) 时至多 \(1/N\)。除以 \(\delta\)，先送层再送 \(A\to\infty\) 得零。由 J17，
\[
 \boxed{\quad
 \sum_i \left|\operatorname{cap}_b(i)/\delta-\pi_i\right|=o(1).
 \quad}                                                            \tag{J20}
\]
该式允许 \(\theta\to0\)，此时为绝对误差。

## 6　真正跳跃的时钟和标记

若 \(\liminf\theta>0\)，从真实空号条件再给 \(x_0\in D_*\)，在时间 \(0,b,2b,\ldots\) 只留下属于 \(D_*\) 的时刻，读原 \(J\)。删时后给每相邻留下的读数分配时间 \(\delta\)。任给固定 \(A>0\)，取前 \(1+\lfloor A/\delta\rfloor\) 个读数，不足报失败。其联合律到以下可逆连续时间链在 \(0,\delta,2\delta,\ldots\) 的联合律趋于零总变差。取
\[
 r_i=(1-P^\dagger_{ii})/\delta,\quad
 \widetilde \pi_i=\frac{\pi_i r_i}{\sum_k\pi_k r_k},\quad
 B_{ij}=\frac{P^\dagger_{ij}}{1-P^\dagger_{ii}}\ (j\ne i),\quad
 B_{ii}=0,\quad \mathcal Q=B-I.                                    \tag{J21}
\]
去掉零质量或 \(r_i=0\) 的点。持时为独立均值一的指数分布，跳转核为 \(B\)。\(\widetilde\pi\) 是可逆平稳律，且
\(\max_i\widetilde\pi_i\le C L/(X\delta)=X^{-1+o(1)}\)。这里 J12 的最后一道门槛与 J20 都用到了。保留标签个数及其平稳有效支持均至少 \(X^{1-o(1)}\)。

证明。在 \(\pi\mathsf P^{[N]}\) 上给定起点在 \(K\)，首返序列是平稳 \(\pi|_K/\theta\) 的 \(P^\dagger\) 链。由 §5 的均值上界，收集上述读数用时超过 \(A'/\delta\) 步的概率至多 \(C_A/(\theta A')\)。先固定 \(A'\)，由 J16 把观测序列送回真空号弧，再送 \(A'\to\infty\)。所需长度最终小于峰圆一圈。J20 给
\(\sum_i\pi_i|r_i-1|=o(1)\)，故 \(\widetilde\pi\) 与 \(\pi|_K/\theta\) 的 TV 趋零。将 \(P^\dagger\) 换成 \((1-\delta)I+\delta B\)，按原平稳律一步的平均 TV 至多 \(\delta\sum_i\pi_i|r_i-1|/\theta\)。零速点可先任填一行。再将一步换成 \(e^{\delta(B-I)}\)，Poisson 展开给逐行 \(O(\delta^2)\)。跨 \(O(1/\delta)\) 步的总误差趋零。由 J18 和收集时长界，这条极限近似链在任意有界段中重访已离开标签的概率趋零，网格漏掉同一小段内两次跳转的概率为 \(O_A(\delta)\)。

**原时间可保留的充分条件。** 先用 J12 除最后一道外的门槛得到不依赖 \(b\) 的 \(D_*^0\)。若 \(\lambda=\int_{(D_*^0)^c}h^2\to0\)，可选 \(\delta\) 接近 \(\max(m^{-1/4},\sqrt\lambda)\)，按 \(b\) 的整格要求取整。因 \(h^2dx\) 的每个 \(J=i\) 质量至多 \(F(T)p_i/H\le 3L/X\)，最后一道删去的 \(\sigma\) 质量至多 \(2\|\sigma-h^2dx\|_1=O(be)\)。于是 \(1-\theta\le\lambda+O(be)=o(\delta)\)。对有界段的 \(O(1/\delta)\) 个点求并，可撤销起点条件和删时，原始 \(J\) 在这些真实时刻已受 J21 近似。若空号单片真律对非空号单片真律单向连续，由 J14 第二行及 J9–10 的单点边缘即有 \(\lambda\to0\)。单片 TV 趋零是更强的一个充分条件。只有标签边缘 TV 趋零还不够，见 [Models.md](Models.md)。

时间尺度 \(ct\) 指短圆校准后的物理观测时间。删时过程和保平衡更新的离散步数无换算关系。

## 7　整圈的计数和逗留比例

保持 §5 的网格，令 \(n_b=\lfloor T/b\rfloor,\ Y_j=R(x_{jb})\)，最后不足 \(b\) 的间隙不计。只需知道 \(D_i\) 或区外，区外原片可不报给计数器。令
\[
 C_{\rm out}=\sum_{j=0}^{n_b-1}1_{\{Y_j\in K,\ Y_{j+1}\ne Y_j\}},\qquad
 A_{\rm miss}=\sum_{j=0}^{n_b-1}1_{\{Y_j\notin K\}} .
\]
空号端不要求 \(\theta\) 有任何下端。按真峰圆的 \(L^1\)，有
\[
 \boxed{\quad \frac{C_{\rm out}+\delta A_{\rm miss}}{n_b\delta}
                         =1_{\{G=\bot\}}+o_{L^1}(1). \quad}          \tag{J24}
\]
因 \(n_b\delta\sim L\)，这把实际离开已识别状态的次数与区外逗留比例分开了。若 \(\theta\to1\)，空号时 \(C_{\rm out}/L\to1\) 于 \(L^1\)。若 \(\theta\to0\)，空号时几乎所有时间在区外，不能把第二项改称实际跳转。

证明。非空端用 J14 第二行和网格平移，离开一步要求其首末至少一处未读到全号，故总期望除以 \(n_b\delta\) 至多 \(C\epsilon/\delta=o(1)\)。空号端先在 J11 压缩后的 \(\pi,\mathsf P\) 链上取 \(N=\lfloor A/\delta\rfloor\) 步。把每次 \(1_{\{Y_j\in K,\ Y_{j+1}\ne Y_j\}}\) 减去可预测项 \(1_{\{Y_j\in K\}}(1-\mathsf P_{Y_jY_j})\)。各步差正交，平方和的期望至多 \(N\sum_i\pi_i(1-\mathsf P_{ii})=O(A)\)。由 J17，改为减去 \(\delta 1_{\{Y_j\in K\}}\) 的总一范数代价为 \(o_A(1)\)。所以整段差的平均绝对值至多 \(C\sqrt A+o_A(1)\)。回到真空号弧时用 J16 第一行，统计有界于 \(2N\)，只付
\(O_A(T/(\delta\sqrt X)+c/\delta^2+e/(c\delta))=o_A(1)\)。
沿圆将这类弧首尾相接，按平移与三角不等式求和，无须独立。未计完的余段至多 \(N\) 步，除以 \(n_b\delta\) 后为 \(O_A(1/(L\delta))=o_A(1)\)。先取层限再令 \(A\to\infty\) 即证。最后 \(E[A_{\rm miss}/n_b\mid G=\bot]=1-\theta+o(1)\) 由 J16 的单点边缘得到。

## 8　用两张片检查能否保留原时间

有一个可从同格实核和两片真概率检查的版本。取 J12 除最后一道 \(\sigma\) 门槛外的条件，再加
\[
                 t_i:=\operatorname{Tr}(M_iW_sM_i)\le1+c,\quad
                 M_i=1_{\{J=i\}} .                                 \tag{J25}
\]
记所得名单为 \(K^0\)。§3–7 用此版时，令 \(K\) 为 \(K^0\) 再交 \(\sigma(J=i)\le6L/X\)。J25 不改变 J12 的删号个数阶。确实 \(F(s)=X+O(1)\) 且 \(\sum t_i\le F(s)\)。对每个 \(i\in I\)，置 \(u_i=\|(1-M_i)g_i\|^2\)，则
\[
 t_i\ge\langle M_i g_i,W_s M_i g_i\rangle
                \ge 1-2u_i-C\alpha_i .
\]
用 \(\|(W_s-1)g_i\|\le\alpha_i\) 展开，最后的二次项非负。由 P277.6 后的平均误差、O2 与 \(|I|=X+O(T^2)\)，有
\(\sum_I(t_i-1)_+\le C(XcL^{-4/3}+\sqrt X+T^2)\)。除 \(c\) 即得新增删号数。

对 \(i\in K^0,\ s\le t\le A/c\) 为网格时长，有逐块算子估计
\[
 \boxed{\qquad
 \|M_i U_t M_i-e^{-ct}M_i G_i M_i\|\le C_A c .
 \qquad}                                                           \tag{J26}
\]
证明。在 \(M_i\) 的空间内取 \(a_i=M_i g_i/\sqrt{1-u_i}\)，与之正交的单位向量 \(v\) 也正交于 \(g_i\)。由 J25 和上述 Rayleigh 下端，
\(\langle v,U_t v\rangle\le\langle v,U_s v\rangle\le Cc\)，因为 \(U_t\preceq U_s\)。再用 \(\|U_tg_i-e^{-ct}g_i\|\le Ct X^{-1/4}\) 有
\[
 |\langle v,U_t M_i g_i\rangle|
 \le Ct X^{-1/4}+\sqrt{\langle v,U_t v\rangle}\sqrt{u_i}=O_A(c).
\]
这里保留正半定性使第二项达到 \(c\) 阶。首对角元展开 \(M_i g_i=g_i-(1-M_i)g_i\)，误差 \(O(u_i+t X^{-1/4})\)。两块合并给 J26。

令 \(\vartheta=\sum_{K^0}\kappa_i^2\)。J14 的第一行及 §6 中 \(\sigma\) 门槛的费用说明 \(\theta=\vartheta+O(c+be)\)，\(\lambda=1-\vartheta+O(c)\)。在真空号开弧 J9 中，按 J26 求和，误差只付 \(C_A c\sum\|M_i h\|^2\)。又
\[
 0\le \kappa_i-\langle M_i h,g_i\rangle\le\kappa_i u_i+\Delta_i ,
 \qquad \sum_{K^0}\kappa_i\Delta_i\le Cc .
\]
故对所有这些间隔一致有
\[
 \boxed{\quad
  \Pr_T\{J(x_0)=J(x_t)\in K^0\mid G=\bot\}
          =\vartheta e^{-ct}+O_A(c+t e).
 \quad}                                                            \tag{J27}
\]
这也给出一个无须先猜跳转核的充要检查。若 \(t=s\) 的左端趋于一，则 \(\lambda\to0\)，J21 可原时间读取 \(J\)。反过来，若对某个 \(b\to\infty,\ cb\to0\)，给空号后在长 \(O(1/c)\) 的预定弧上，读 \(K^0\) 内原号、其余报空，能由只在 \(K^0\) 上且平稳平均速率有界的跳跃链趋零 TV 近似，则相邻时刻的同一保留号概率必趋于一。J27 使 \(t=s\) 的左端也趋于一。此反向仅针对这份预定菜单，未禁止别的重分类。

## 9　下一跳也需要指数多个候选

J21 的平稳字母很分散。实际连给定起点后的下一跳也有同阶的熵。采用 §5–6 的 \(\delta\) 及 \(\liminf\theta>0\)。对每个 \(i\) 预选最多 \(k_0\) 个候选 \(S_i\subset K\setminus\{i\}\)。只要 \(k_0=o(X\delta^4 c^2/L)\)，就有
\[
 \boxed{\quad
 \sup_{(S_i)}\sum_i\widetilde\pi_i B_i(S_i)=o(1),\qquad
 \sum_i\widetilde\pi_i\operatorname{Ent}(B_i)=(1-o(1))L .
 \quad}                                                            \tag{J28}
\]
此处 \(B_i\) 表示 J21 的第 \(i\) 行。候选可依起点和全部实核预选。可用 \(k_0=\lfloor X/L^5\rfloor\)，因为 \(c\sim1/m,\ \delta\ge m^{-1/4}/2,\ L\ge m\)。即使删去区外的时间，这个下一跳预测界也成立。

证明。两处四弧插入不再要求两号相同。对 \(1\le l\le A/\delta,\ t=lb-4s\) 以及 \(i,j\in K\)，置
\[
  V_{ij}(t)=\langle g_i,U_t g_j\rangle,\qquad
  D_{ij}(l)=e^{-8cs}\rho_i^4\rho_j^4\kappa_i\kappa_j V_{ij}(t).
\]
有
\[
 \sum_{i,j\in K}|\pi_i(\mathsf P^l)_{ij}-D_{ij}(l)|
                \le C_A l(c+be),\qquad
 \sum_{i\ne j\in K} V_{ij}(t)^2\le C(1+t)^2.                        \tag{J29}
\]
第一式用 J16 的两个端点与其第二行证明的四弧插入。为说明所有号对求和不付字母数，在 \(\langle h,Q_i^4 U_t Q_j^4h\rangle\) 中先替换左端，按右端求和时用逐点 \(\sum_j Q_j^4h\le W_{4s}h\)，左端先取 \(|Z_i^4 h|\)，故总误差至多 \(C\sum_i d_i^4\)。替换右端时用 \(\sum_i\rho_i^4 G_i\) 的核非负和算子范数有界，即得同一上端。第二式先减 \(e^{-ct}\langle g_i,g_j\rangle\)。因 \(\|(U_t-e^{-ct})g_i\|\le Ct\alpha_i\)，用 \(\sum G_i\preceq C I\)、\(\sum\alpha_i^2\le C\) 得误差平方和 \(O(t^2)\)。未减部分的非对角平方和是 O2 证明中的 \(O(1)\)。

若某列 \(\kappa_j^2>6L/X\)，由 J14 第一行与 \(\int_{D_j}h^2\le 3L/X\)，所有这样的列合计 \(\pi\) 质量至多 \(C(c+be)\)。在平稳两端律中直接删去。其余列对候选限值有
\[
 \sum_i\sum_{j\in S_i,\ \kappa_j^2\le 6L/X}
                     \kappa_i^2\kappa_j^2\le C k_0 L/X.
\]
用 J29 和 Cauchy 得
\[
 \sum_i\pi_i (\mathsf P^l)_i(S_i)
       \le C_A \left[l(c+be)+c^{-1}\sqrt{k_0L/X}\right].            \tag{J30}
\]
把首返时刻按 \(l\le\lfloor A/\delta\rfloor\) 展开，只放掉中间没有先入 \(K\) 的条件。更晚部分按 §5 的首返均值上控。于是
\[
 \frac1\delta \sum_i \pi_i P^\dagger_i(S_i)
 \le C_A\left[\frac{c+be}{\delta^3}
             +\frac{1}{c\delta^2}\sqrt{k_0 L/X}\right]+\frac2A.        \tag{J31}
\]
先送层再送 \(A\to\infty\)。由 J20–21，左端等于
\((\sum_i\pi_i r_i)\sum_i\widetilde\pi_i B_i(S_i)\)，首因子有正下端。选每行最重的 \(k_0=\lfloor X/L^5\rfloor\) 个，余项每个至多 \(1/k_0\)，其平均质量趋一。故平均熵下端为 \((1-o(1))\log k_0\)，上端直接用 \(\log |I|\)。这只给首项，不推出逐行接近均匀或独立刷新。

## 10　回到全部原格片的位置比例

当 J27 的一步同号概率趋一时，除 §6 的稀网格总变差外，还能在同一有界 \(ct\) 弧上耦合整条原格片列与 J21 的平稳连续时间链，使**标签不一致的原格时刻比例的期望趋零**。不要求最短一步的核有统一热迹界。

具体地，用 §6 的 \(b,\delta\)，选弧内每个完整或末段网格区间的左端。给任何整步偏移 \(0\le v\le b\)，J9–10 先在覆盖该段的 \(b\) 弧上取边缘，故同报 \(K^0\) 的概率为
\[
 \sum_{K^0}\langle M_i h,U_v M_i h\rangle+O(T/\sqrt X+be)
 \ \ge\ \sum_{K^0}\langle M_i h,U_b M_i h\rangle-O(T/\sqrt X+be).
\]
不等号用实际非负谱。由 J27，右侧至少 \(1-O(\lambda+\delta+c+be+T/\sqrt X)\)，对各偏移一致。按所有实际时刻求平均。先在稀网格把原 \(J\) 与 J21 链作最大耦合，再各按真实条件律补入两侧完整路径。速率一的链在一个长度 \(\delta\) 的小段中跳过的概率至多 \(\delta\)，三角不等式即得结论。此结论容许非常短的往返，不能替代 #140 对全部原步同时驻留的要求。
