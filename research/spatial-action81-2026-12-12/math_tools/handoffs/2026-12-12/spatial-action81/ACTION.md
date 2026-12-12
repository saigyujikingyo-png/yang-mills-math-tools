# 给原 Wilson 扭转迹的有限时间变分上端

\(G\) 为固定紧连通群，李代数非阿贝尔简单，表示及实内积同 [TRANSFER (1002)](../small-flat71/TRANSFER.md)。写
\[
  h=\beta^{-1/2},\quad 4\le L_i\le L=h^{-o(1)},\qquad
  \mathcal X=G^{3V},\quad V=\prod_iL_i .
\]
令 \(E,S,B_\beta,P\) 分别为电价、磁价、逐电边归一的对称原核和 Gauss 投影。记 \(T=P B_\beta P/\lambda_0\)，\(\lambda_0\) 为真实首值。
\(\mathcal F=\{X:S(X)=0\}\)，\(Q=\mathcal F/G^V\)。在 \(Q\) 的每个分支内用 [平坦商几何](../small-shape81/README.md) 的内在长度度量 \(d_Q\)，它由全表乘积 Riemann 度量给出。该度量已包括体积。在平坦表上仍用
\[
  D(X)=\operatorname{Tr}\omega(\Delta_X)-F_0,\quad
  \omega(u)=2\operatorname{arsinh}(\sqrt u/2),\quad
  F_0=\operatorname{Tr}\omega(\Delta_1)
\]
表示真实协变频率之差。该函数延伸到全部表上，规范不变，关于乘积距离为 \(O(\sqrt V)\)-Lipschitz，且在 \(Q\) 上非负。参见 [AXIS (2)](../spatial-flux76/AXIS.md) 及 [BLOCK (B2)](../small-bridge76/BLOCK.md)。

用 \(\zeta\in Z(G)^3\) 表沿三轴接缝的实际中心平移，端点规变自由。实际时长 \(\tau=nh\) 取于 \([P_0^{-1},P_0]\)，其中 \(P_0\ge1\) 是任一固定的 \(L,1+|\log h|\) 多项式。下文 \(P_*\) 是可逐次加大的此类多项式，\(O_*\) 允许乘这类因子。定义
\[
 \begin{split}
 {\cal I}_\zeta(\tau)
   &=\inf_{\substack{x\in H^1([0,\tau];Q)\\x(\tau)=\zeta x(0)}}
         \int_0^\tau\left\{\tfrac12 |\dot x|_Q^2+D(x)\right\}dt ,\\
 Y_n(\zeta)&=\operatorname{Tr}(U_\zeta T^n).
 \end{split}                                                       \tag{A1}
\]
\(H^1\) 意为绝对连续且度量速度平方可积。这里的 \(Y_n\) 没除中心标号数。按 (A1)，只有被 \(\zeta\) 保持的分支能取到闭合路径。起点任意，允许非环面交换三元组。取环面中连接单位至 \(\zeta\) 的匀速路便有 \({\cal I}_\zeta\le P_*\)。

**结论。** 同一裸格、相同首值归一，有
\[
             -h\log Y_n(\zeta)\ \ge\
                   {\cal I}_\zeta(nh)-O_*(h^{1/8}).                \tag{A2}
\]
配合 [实际随动桥](../small-bridge81/README.md) 得相反方向。这里单独给出 (A2) 的证明。取 \(U_\zeta\) 的相反约定时把 \(\zeta\) 换为逆，反向参数化为等价问题。

## 1　保留全部末规变

写 \(T^0=B_\beta/\lambda_0\)（上标 \(0\) 指未作 Gauss 平均）。时间规定向后
\[
 Y_n(\zeta)=\int dg\int\prod_{j=0}^{n-1}dX_j\
   \prod_{j=0}^{n-1}T^0(X_{j+1},X_j),\qquad X_n=g\cdot\zeta X_0.
                                                                    \tag{A3}
\]
\(dg\) 为 \(G^V\) 的概率 Haar。由于 \(T^0\) 与所有规变对易，末端这一份积分就是完整投影。对任意固定的 \(g\) 给上端。

可先删去
\[
          \sum_{j<n}\big(E(X_j,X_{j+1})+S(X_j)\big)>P_* h           \tag{A4}
\]
的路径，所删质量小于 \(e^{-(1+{\cal I}_\zeta)/h}\)。事实上将每步原价减半，未投影的逐步行积分至多 \(e^{CV}\)，最后一步逐点至多 \(e^{CV(1+|\log h|)}\)，由 \(z_{\beta/2}/z_\beta\) 有界及 \(\lambda_0\ge e^{-CV}\) 即得。其余一半在 (A4) 上给因子 \(e^{-P_*/(2h)}\)，取 \(P_*\) 充分大。下文固定这个门槛。

于是所余的每个格时刻
\[
 \sum_{j<n}d_E(X_j,X_{j+1})^2/h\le P_*,\qquad
 \max_j d_E(X_j,\mathcal F)\le P_* h^{1/4},                         \tag{A5}
\]
\(d_E\) 是全表 Riemann 距离。第二项由最大面弦 \(\le P_*\sqrt h\) 和 [CLOSE (1462)](../small-shape80/CLOSE.md) 得出。全表路径长由 Cauchy 至多 \(P_*\)。各时刻的近似真平坦表在同一分支，因不同分支的轨道距至少 \(P_*^{-1}\)，相邻时刻的距离由 (A5) 至多 \(P_* h^{1/4}\)。故若限制初片在固定分支的小管而 \(\zeta\) 不保持该分支，整项已在 (A4) 的尾内。

## 2　在一段上用整片的平坦商距离作权

置 \(r=h^{4/5},\ \sigma=h^{1/4}\)。对任意真平坦起点 \(q\in Q\)，用 [DISTANCE](../small-shape81/DISTANCE.md) 的规不变光滑 \(\phi_q\)，其在同分支的平坦表上与 \(d_Q(q,\cdot)\) 相差至多 \(P_* \sigma\)。可使
\[
 \|\nabla\phi_q\|_\infty\le P_*,\qquad
 \|\operatorname{Hess}\phi_q\|_\infty\le P_*/\sigma,\qquad
 |\nabla\phi_q(X)|\le1+P_* h^{3/20}
       \quad\text{若 }\max_f |1-P_f(X)|\le C r.                   \tag{A6}
\]
末项用 (1462) 的距真平坦 \(\le P_* h^{2/5}\)，环境终磨取 \(h^{2/5}\)，故斜率误差为 \(O_*(h^{2/5}/\sigma)\)。在有奇异轨道的分支也用同一个常数一。

令 \(N\) 为全表中距 \(q\) 轨道不超过 \(b\) 的邻域。对 \(0\le u\le P_* h^{-1/16}\)，记 \(K=e^{u\phi_q/h}T^0 e^{-u\phi_q/h}\)。则
\[
 \begin{split}
 \log\|1_N K1_N\|_{\rm op}
    &\le -D(q)+u^2/2+P_*\{b+h^{3/20}(1+u^2)\},\\
 \log\|K\|_{\rm HS}
    &\le P_*(1+u^2).
 \end{split}                                                       \tag{A7}
\]
第二行是电价平方吸收倾斜后用逐点界，\(P_*\) 可含对数。第一行逐图使用 [BARRIER (9)](../spatial-flux76/BARRIER.md) 的高斯比较。这里列明允许 \(u\) 增长时的变化。以 \(r\) 为逐边直径取 [TRANSFER (1004)](../small-flat71/TRANSFER.md) 的平方和一分片。图内若某面在所选点弦距超过充分大常数倍 \(r\)，则全图有
\(\log\|\cdot\|\le P_*(1+u^2)-c h^{-2/5}\)，远小于所求上端。其余各图在与 \(N\) 相交的点线性化 \(\phi_q\)，对数误差至多
\[
      O_*(u r^2/(h\sigma))= O_*(u h^{7/20}).
\]
电磁及频率误差仍为 \(O_*(h^{2/5})\)。斜率项在仿射磁势下精确上控为 \(u^2|\nabla\phi_q|^2/2\)。应用 (A6) 和 \(D\) 的 Lipschitz 界，并用 [GAP (1035)](../small-flat71/GAP.md) 的首值对数误差 \(O_*(h^{2/3})\)，得到所需的逐图上端。

取两个非负单位测试函数与 \(1_N K1_N\) 配对，若配对小于 \(e^{-P_*}\)（取 \(P_*>\sup D+1\)），已满足第一行。否则用同一配对归一，插入 \(e^{E/(4h^2)}\) 后的对数上端至多 \(P_*(1+u^2)\)，故 \(E\) 的平均至多 \(P_* h^2(1+u^2)\)。分片的相对损失至多 \(P_* h^2(1+u^2)/r^2=o(1)\)。用平方和一及 Cauchy 合并各图，取对数即得 (A7)。此法不按图的总个数付逐步误差，也没有把一般非自伴核的谱半径当作其范数。

## 3　把有限时间分段，逐段取距离的对偶斜率

取 \(\Delta=h^{1/8}\)。将 \(n\) 步分成 \(m\le P_*/\Delta\) 段，段长为整数 \(n_i\)，\(\Delta\le\Delta_i=h n_i\le3\Delta\)。这对充分小 \(h\) 总能做到。记切片为 \(Y_i\)，其中 \(Y_0=X_0,\ Y_m=X_n\)。每段的普通全表路径长向上取成 \(h^{1/4}\) 的正整数倍 \(l_i\)。由 (A5)，
\[
   \sum_{i<m}l_i\le P_*,\qquad
   \sum_{i<m}l_i^2/\Delta_i\le P_*,\qquad
   l_i\le P_*\sqrt{\Delta_i}.                                      \tag{A8}
\]
第二项用每段步数与该段逐步距离平方和的乘积，以及 \(\sum_i h^{1/2}/\Delta_i\le P_* h^{1/4}\)。

在每个平坦分支取全表距离精度 \(h^{1/4}\) 的有限网，点数至多 \(e^{P_*}\)。可直接用紧群乘积球堆积界，分支个数固定。按 (A5) 对 \(Y_i\) 取网点 \(q_i\) 使全表到该轨道的距离至多 \(\rho=P_*h^{1/4}\)，最后固定 \(q_m=\zeta q_0\)。把网用有限中心平移封闭，便可保证最后一个也属于网。对所取分支的
\(d_i=d_Q(q_i,q_{i+1})\)，[FIELD](../small-shape80/FIELD.md) 的轨道比较及 [分支等长提升](../small-shape81/README.md) 给
\(d_i\le P_*(l_i+2\rho)\)。这里即使用很粗的多项式失真也足够。故
\[
 \sum_i d_i\le P_*,\qquad \sum_i d_i^2/\Delta_i\le P_*,
 \qquad u_i=d_i/\Delta_i\le P_* h^{-1/16}.
\]
取所有可由一份 (A5) 路径实现的表 \((q_i,l_i)\)，总数至多 \(\exp(P_* h^{-1/8})\)。可改取满足上述距离和长度条件的所有表。每张表的第 \(i\) 段全落在距 \(q_i\) 轨道不超过 \(b_i=l_i+\rho\) 的邻域 \(N_i\)。端点落在各自半径 \(\rho\) 的小管 \(C_i\)。

固定一张表。核非负，放开除这些支架外的约束。用 (A7) 的权 \(u_i\phi_{q_i}\)，第 \(i\) 段的真实端到端核等于
\[
  1_{C_{i+1}} e^{-u_i\phi_{q_i}/h}
        (1_{N_i}K_i1_{N_i})^{n_i} e^{u_i\phi_{q_i}/h}1_{C_i}.
\]
抽出端点乘子后其共同对数上端为
\(-u_i d_i/h+P_*u_i(\rho+\sigma)/h\)。
在各段接缝将投影相乘，末端仍有酉的末规变和 \(\zeta\) 平移。用两次 Hilbert–Schmidt 乘积控制循环迹，其余取算子范数，前两次代替 (A7) 第一行的对数费用至多 \(P_*(1+\max u_i^2)\)。给上端乘 \(h\) 后，这个费用及所有网点计数总共只需 \(O_*(h^{7/8})\)。权重端点误差贡献
\[
          P_*\sum_i u_i(\rho+\sigma)\le P_* h^{1/8}.
\]
每步 (A7) 的其余误差乘 \(h\) 求和至多
\[
 P_* \sum_i \Delta_i\{b_i+h^{3/20}(1+u_i^2)\}
       \le P_*(h^{1/8}+h^{3/20}).
\]
此处按 (A8) 保留各自的 \(l_i\) 再求和，若每段预先取最大长度就会损失一半次数。整个表对 \(h\log Y_n\) 的贡献上端至多
\[
   -\sum_i\left(\Delta_i D(q_i)+\frac{d_i^2}{2\Delta_i}\right)
                          +O_*(h^{1/8}).                            \tag{A9}
\]
事实上 \(u_i d_i-\Delta_i u_i^2/2=d_i^2/(2\Delta_i)\)。在每段按时长 \(\Delta_i\) 取平坦商的匀速最短路，表中动能精确不变，势的积分误差至多 \(P_*\sum\Delta_i d_i\le P_* h^{1/8}\)。所拼路径符合 (A1) 的端点。由极小性及 (A4) 的尾界，即得 (A2)。

这里没有假设带扭转时存在靠近中心的起点，也没有假设短圆上仅中心扇区的首值贡献。若希望限制在某个被保持的平坦分支，将网点只放在该分支，并在 (A1) 取相同的限制。若不限制初片，必须对所有能闭合的分支取最小值。
