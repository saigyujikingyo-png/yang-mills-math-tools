# 平方根指数的原格误差账

核查 [原 SHELL](../physical-shell105/SHELL.md)、[原 RATE](../physical-shell105/RATE.md)。下文直接证明较强版本。中等增量另给一条仅用 [BANDS (13)–(15)](../physical-segments105/BANDS.md) 的四段密度证明，省去把 (E17) 的归一与长圆标量重新配准。本文 \(Q\) 始终指一单位原转移，按普通首根归一，\(Q\succeq0,\ \|Q\|=1\)。记 \(K_N(j)=\operatorname{Tr}Q^j\)。同标失败的**未归一**质量为
\[
    \eta_L=K_N(L)-\sum_{f\in\mathcal C}\operatorname{Tr}R_f^L,
  \qquad R_f=Q[1_{E_f}].                                          \tag{19}
\]
中心片读锥互不相交，在原路径给定后使用独立种子。故 (19) 确为全部 \(L\) 个标记不能取同一轨道的质量，奇数 \(L\ge2\) 亦然。\(R_f\) 自伴且核非负，允许有负特征值。

## 1　同一短圆的两个算子估计

记 \(\epsilon=(\beta_m')^{-1/2}\sim(c_GH)^{-1/2}\)，\(\ell=\log H\)，\(n=\ell^{A+o(1)}\)，\(S=V_s n^3,\ V_s=\prod_i a_i\)。沿 [BANDS §2](../physical-segments105/BANDS.md)，\(C_y\) 是把带值 \(y\) 的真实密度插入原段的核，\(C_{\theta y}=C_y^*\)。令
\[
 \begin{split}
 \rho(h)&=\max_i d(h_i,F),\qquad \psi(g)=\|\operatorname{Ad} g-I\|_{\rm HS}^2,\\
 B_i(y)&=S^{-1}\sum_x\psi(h_i(x,t_y)),\qquad
 d(y,z)=\|B(y)-B(z)\|_\infty,\\
 R_{\rm out}&=Q[1_{\rho\ge r_1}],\qquad
 W_s=\iint1_{\{d(y,z)\ge s\epsilon\}} C_y C_z\,dy\,dz,\\
 W&=\iint e^{d(y,z)/\epsilon} C_y C_z\,dy\,dz .
 \end{split}
\]
\(h_i(x,t_y)\) 是中心片从 \(x\) 出发的轴圈，\(\rho\) 只读固定空间根。下面对任意固定小 \(r_1>0\) 核对
\[
                 \|R_{\rm out}\|\le e^{-c_1},\qquad
                 \|W\|\le C_2,\qquad \|W\|_2\le H^C .              \tag{20}
\]

### 1.1　辅助积分的归一与角价

对 \(2\le j\le C_0\ell\)，只对有界联合检验用 [TRANSFER (19)](../physical-segments105/TRANSFER.md)。右侧是 \(e_0^j\chi\, e^{-\mathcal A_j}\) 的积分，外加 \(O_\infty\) 的绝对误差，\(O_\infty\) 仅指小于 \(H\) 每个固定负幂。截断域上可用同稿 (21) 前的逐场估计去掉其他项，仅留实际直接面与行平方，乘性损失 \(1+o(1)\)。用同稿 (23) 和 [矩阵稿 (M3)](../physical-matrixwell105/README.md) 取一致行数据，\(\log e_0+nB_{n,\beta}=O(H^{-1/3})\)。这项归一仅用固定正矩阵时间的输入。

以 \(\mathcal P\) 表 \(\ell\) 的固定幂。按 [PRODUCTS §2](../physical-gapaudit105/PRODUCTS.md)，保持实际四根圈 \(h_\mu\) 不变，在树规约后写 \(U_e=\exp X_e B_e(h)\)，\(B_e(h)\) 只在末缝非平凡。面填充给 \(|X|_\infty+\max q([h_\mu,h_\lambda])\le\epsilon\mathcal P\)。为核对非连通情形，在 [R91 SLICE §1](../../2026-12-13/physical-renorm91/SLICE.md) 的固定小图把 \(h\) 写成共同共轭后的
\((\exp w_i\exp Y_i\, g_i^0)_i\)，其中 \(g^0\) 严格交换，\(Y\) 在共同中心化李代数内，\(|w|+C(Y)\le\epsilon\mathcal P\)，\(C(Y)^2=\sum|[Y_i,Y_j]|^2\)。[GAP (16)](../physical-gapaudit105/GAP.md) 在这个紧李代数内给距离 \(\le\sqrt\epsilon\,\mathcal P\) 的交换元组 \(Y^*\)。取 \(g_i=\exp Y_i^* g_i^0\) 并撤去共同共轭即得群内严格交换近似。这里只用单位附近的指数图。

保留实际背景面项 \(C_h\)，只把线性外差分和颜色运输换成 \(g\) 的，主指数为
\[
           -\|M_g^{1/2}(D_gX+C_h)\|^2/(2\epsilon^2)+o(1).
\]
原因是每项的一阶替换误差为 \(\epsilon^{3/2}\mathcal P\)，槽数与字长损失为 \(\mathcal P\)，误差乘 \(\epsilon^{-2}\) 后仍趋零。完成仿射平方，去非负最小值，扩大积分域。设 \(T=jn\)，\(y_0=2+\log b_m\)，则对每份固定圈的上端为
\[
          \exp\{C_1\ell+o(j)-c j\sum_\alpha|\phi^\alpha|\}.
                                                                    \tag{21}
\]
\(\phi^\alpha\in[-\pi,\pi]^3\) 为联合空间伴随角。下列核对可避免把随 \(j\) 增长的代价藏入 \(C_1\)。

1. [DET (3)](../../2026-12-13/physical-renorm91/DET.md) 删树及四根圈后，每色删同一编号的四维零模。矩形树长 \(O_{\mathbf a}(n+T)\)，删列比较仍是固定秩，误差 \(O(\log((n+T)y_0))\)。高斯及 Haar 的项是
   \((3ST-3)(\log j_0+\tfrac{\dim G}2\log(2\pi\epsilon^2))\)。相对 (M3) 的常维差只花 \(O(\ell)\) 一次。
2. 符号 \(f_M=-\log\Delta+R\)。可先用未截断行的零点等式 \(M(0)=I\)，有限字长误差按 [TRANSFER (21)](../physical-segments105/TRANSFER.md) 另计。[FAR §3](../physical-matrixwell105/FAR.md) 对 \(R\) 的五阶分部积分同样适用于非零时间频率，系数上端为 \(Cy_0^C(1+\log(2+|l|))(1+|l|)^{-5}\)。故把时间格和换为积分的全部非零时间倍频贡献 \(\le Cj y_0^C(1+\log n)/n=o(j)\)，遗漏零编号的 \(R\) 亦可吸收。
3. 对 \(-\log\Delta\) 用时间乘积。空间非零编号的热修正绝对和为 \(O_{\mathbf a}(1)\)，因为 \(T\omega\ge c_{\mathbf a}j|k|\)。空间零编号删去时间零编号，余下乘积与 \(e^{T\omega}\) 之比的对数为 \(O(\log(T+1))\)。当 \(T\omega\le1\) 时用双曲余弦商的连续延拓，商与 \(T^2\) 可比。否则分子与 \(e^{T\omega}\) 可比，分母在 \(cT^{-2}\) 与常数之间。全部角包括严格零角均有效。见 [PRODUCTS (27)](../physical-gapaudit105/PRODUCTS.md)。
4. 剩下的是逐空间频率积分。减去 (M3) 的零角和，用 [FAR (F4)](../physical-matrixwell105/FAR.md) 得 \(-cT\sum|\phi^\alpha|/n\)。固定矩形只改格距常数。标量残差 \(j(\log e_0+n B_{n,\beta})=o(j)\)。所以 \(C_1\) 可先于 \(C_0\) 固定，最终 \(H\) 门槛可依赖 \(C_0\)。

若第一中心片 \(\rho\ge r_1\)，把树根放在该片，至少一个 \(\operatorname{Ad}g_i\) 离一有固定正下端，因 \(F=\ker\operatorname{Ad}\)。取足够大但固定的 \(C_0\) 和偶数 \(j\sim C_0\ell\)，得
\(\|R_{\rm out}\|^j\le\operatorname{Tr}R_{\rm out}^j\le e^{-c j}+O_\infty\)。
此处 \(e^{-c j}\) 仅为固定负幂，故取根给 (20) 第一式。

### 1.2　相邻增量的三个范围

令 \(j=2p\)，将段两两配对，时间缝置于两对之间。因 \(\psi\) 为光滑类函数，其在 \(g_i\) 的左微分向量 \(A_i\) 被所有 \(\operatorname{Ad}g_\mu\) 固定。每条 \(i\) 边在全部起点的整圈中出现 \(a_i n\) 次，故
\[
 B_i(t)=\psi(h_i)+\frac{a_i}{V_s n^2}
                  \sum_x\langle A_i,X_i(x,t)\rangle
                     +O(\epsilon^{3/2}\mathcal P).
\]
常数项必须用实际 \(h_i\)，在两片差中精确消失。沿时间差分望远镜，空间差分因求和及颜色不变性消去。背景电面只在时间缝出现。因此任意选取每对的方向、符号后，差的和为
\(\langle v,D_gX+C_h\rangle+O(p\epsilon^{3/2}\mathcal P)\)，其中 \(v\) 在每对的时间区间内电面上取对应的常向量。区间长 \(n\)，互不相交。于是
\[
 \|v\|^2\le Cp,\qquad
 \sum_\mu\|(T_\mu^g-I)v\|^2\le Cp/n,\qquad
 \langle v,M_g^{-1}v\rangle\le Cp(1+y_0^C/\sqrt n)\le C'p .
\]
最后一步用 \(M(0)=I\)、逆矩阵的 \(y_0^C\) 导数界及 Fourier 分解后 Cauchy。只用椭圆性会留下降不掉的 \(y_0^C\)。所有对都满足 \(d\ge s\epsilon\) 且 \(s\ge1\) 时，在至多 \(6^p\) 种选择中有一种给出线性项 \(\ge ps\epsilon/2\)。先作事件包含，再以参数 \(s/(2C')\) 在高斯完成平方，新的常数代价至多 \(-ps^2/(8C')\)。由 (21) 得有界事件的辅助质量上端
\[
                          \exp(C_1\ell+C_4p-c_4 ps^2).              \tag{22}
\]

* \(s_0\le s\le\sqrt{D_0\ell}\)。先固定足够大的 \(s_0,D_0\)，取 \(p=2\lceil L_1\ell/(2s^2)\rceil\)，\(L_1>4C_1/c_4\)。\(ps^2\) 在 \(L_1\ell\) 和 \((L_1+2D_0)\ell\) 之间。\(W_s\) 自伴，\(\|W_s\|^p\le\operatorname{Tr}W_s^p\)。由 (22) 及联合带值 (19) 的 \(O_\infty\) 误差，取根后 \(\|W_s\|\le e^{-cs^2}\)。较小的 \(s\) 用 \(W_s\le Q^2\) 的逐核上端。
* \(\sqrt{D_0\ell}\le s\le n^{9/2}\)。只用 \(p=2\) 真四段圆。原 [RECTANGLE §2](../physical-gapaudit105/RECTANGLE.md) 用 (E17) 可行。另可在 [BANDS §3–4](../physical-segments105/BANDS.md) 先固定足够大的 \(A\)，再取带内阈值指数 \(P_0'\) 足够大，使四段上任一带不健康的质量 \(\le e^{-\ell^{10A+2}}\)。确实在方体用 [本稿单面估计](LIFT.md) 于 \(v=H^{-1/2}\ell^{P_0'}<M_m/\sqrt{x_m}\)，负项至少 \(c\ell^{2P_0'-1}\)，固定形状移送的对数损失为 \(C\ell^C\) 且指数先于 \(P_0'\) 固定。按 (15) 再选 \(D>10A+3\) 兼满足其 (17) 后要求，最后选 \(P_2,P_1\)。把 (15) 对四带的两对指示积分，带底测度为概率，绝对误差 \(\le CK_N(4)e^{-\ell^D}\)。乘性误差乘在 (22) 上，不单独相加。于是
  \[
                    \|W_s\|_2^2=\operatorname{Tr}W_s^2
                             \le e^{-c s^2}
  \]
  对充分大 \(D_0\) 成立。\(P_0',P_1\) 的任意固定增大只改 \(\mathcal P\)，不改变 (21)、(22) 的常维损失。这里四带密度的**逐点**绝对余量是关键。
* \(s\ge n^{9/2}\)。在原四段圆，时间矩形填充给 \(d\le C n^2\max q_p\)。一张面须达到 \(c\epsilon s/n^2\)，若此数超过最大弦距则事件为空。用 [CELLS (P14)](../../2026-12-12/physical-rg83/CELLS.md) 后作局部移送，面数与 \(K_N(4)\) 一并计入，得
  \[
       \log\|W_s\|_2^2\le Cn^4\ell+C\ell^{P}
               -\frac{c}{\ell}\min(s^2/n^4,M_m s/n^2)\le-6s.
  \]
  这里 \(P\) 是 [MULTI (E16)](../../2026-12-13/physical-renorm91/MULTI.md) 的固定指数，可先于 \(A\) 选择。取 \(A>\max(3,P)\)，负项除以 \(s\) 后至少为 \(c\min(n^{1/2},M_m/n^2)/\ell\to\infty\)。

最后在 \(W=Q^2+\int_0^\infty e^s W_s\,ds\) 中积分。前段 \(W_s\) 的 Hilbert–Schmidt 范数只需 \(\|Q^2\|_2\le H^C\)，且 \(e^{\sqrt{D_0\ell}}\le H^C\)。即得 (20)。没有向带值传递误差中插入无界指数。若用 [EIGHT (37)](../physical-gapaudit105/EIGHT.md) 替代，远场直接检验 \(\rho\)，增量只需其 (39) 的空间边系数 \(Cn/S\)。下面的证明还可去掉对 \(\|W\|_2\) 的需求。

## 2　从一次同标失败到长圆

取 \(\delta=\min_{\rho(h)\ge r}\max_i\psi(h_i)>0\)，选 \(r_1<r/4\) 使 \(\rho<r_1\) 蕴含 \(\max_i\psi(h_i)\le\delta/8\)。在最粗全部面弦距 \(\le d_0/n^2\) 时，同片各基点的同向环经搬运后相差 \(\le C_{\mathbf a}d_0\)，故可使读数与空间平均相差 \(\le\delta/8\)。若所有片均有 \(\rho<r\)，同片交换子和相邻时间矩形填充使最近元严格交换、相邻片同轨道，见 [LIFT §5](LIFT.md)。其余情形要么全部 \(\rho\ge r_1\)，要么一低一高，后者的相邻增量总和至少 \(\delta/2\)。

在 \(2k\) 段圆，奇、偶配对至少一组增量和 \(\ge\delta/4\)。从该组丢弃最小项，\(k\ge2\) 时余和仍 \(\ge\delta/8\)。按位置取并，丢弃处留一份 \(Q^2\)。因 (20)、[本稿 (3)](LIFT.md)，得
\[
   \eta_{2k}\le
      2k\,\mathfrak e+K_N(2)e^{-c_1(2k-2)}
        +2kK_N(2)e^{-\delta/(8\epsilon)}\max(1,C_2)^{k-1}.
                                                                    \tag{23}
\]
第三项利用 \(|\operatorname{Tr}(W^{k-1}Q^2)|\le\|W\|^{k-1}K_N(2)\)。取 \(k_*=2\lfloor b_0\sqrt H/2\rfloor\)，\(b_0>0\) 足够小，便有
\[
   \eta_{2k_*}\le e^{-c_0\sqrt H},\qquad
   \eta_{2k}\le e^{-c_t H^{1/3}}\quad(k/H^{1/3}\text{ 在固定正紧集}).
                                                                    \tag{24}
\]
这也核对原 SHELL (S7) 所需的两类增长时长。若只用其 (S3)–(S6)，可得带对数幂损失的版本。该页在 \(l=\lceil\ell^D\rceil\) 引用 FAR 时须沿其证明用固定角下端，不能把 (F1) 的固定缩放时间区间直接换为 \(2l/\beta^{1/3}\)。由 \(T=2ln\le n\beta^{1/3}\) 和 \(T>10(W_{\rm word}+5)\)，该证明损失仍为 \(\mathcal P[1+T(\beta^{-1/80}+\beta^{-1/24+1/80})]=o(l)\)，只需先定 \(\mathcal P\) 再取 \(D\)。

令 \(J\) 为相邻两个单位段不能同标的弧核。由 \(0\le J\le Q^2\) 逐核及 \(Q\) 自伴，
\[
 \|JQ^{k_*-2}\|_2^2
       =\operatorname{Tr}(JQ^{2k_*-4}J^*)
       \le\operatorname{Tr}(JQ^{2k_*-2})\le\eta_{2k_*}.
\]
若所有相邻对都可同标，则唯一的标签沿环一致。由并集及 Cauchy，
\[
                     \eta_L\le L H^C \sqrt{\eta_{2k_*}},
                                    \qquad L\ge2k_* .                \tag{25}
\]
普通原格正谱给 \(\|Q^{L-k_*}\|_2\le H^C\)，无须此长度上的近似作用。

## 3　长圆上的有限群平均

令 \(0<b<c_0/4\)，取 \(L=2\lfloor e^{b\sqrt H}/2\rfloor\)。由 (25) 得 \(\eta_L=o(1)\)。写 \(J_f=\operatorname{Tr}(\widehat R^L\Pi_{P_f})\)。有
\[
 J_{\mathbf1}\le J_f\le [P:P_f]J_{\mathbf1}.
\]
下端由 \(L\) 偶、\(\widehat R\) 自伴、\(\Pi_{P_f}-\Pi_P\succeq0\)。上端由每个 \(\operatorname{Tr}(\widehat R^L U_a)\) 是非负核闭合积分，取子群和只会减少总和。两种理由不可互换。由 (19)、(25)、[LIFT (2)、(3)、(9)](LIFT.md) 以及 \(K_N(L)\ge1\)，
\[
     \sum_f J_f\ge 1-o(1),\qquad
     c_{G,0}\le\operatorname{Tr}R_f^L\le K_N(2)\|R_f\|^{L-2}.
\]
故每个 \(f\) 均有 \(-\log\|R_f\|\le C\ell/L\)。原 [SPLIT (31)](../physical-segments105/SPLIT.md) 给 \(Q^{k_*}\) 与 \(\bigoplus_f R_f^{k_*}\) 有序根相差 \(\le2\sqrt{\eta_{2k_*}}\)，因 \(k_*\) 偶，
\[
 \lambda_\nu(Q)^{k_*}
      \ge e^{-C k_*\ell/L}-2\sqrt{\eta_{2k_*}}\ge 1-e^{-c\sqrt H}.
\]
先取固定 \(H\) 的普通有序根物理极限，再取负对数并乘 \(H^{1/3}/k_*\)，即得 \(uH^{1/3}E_\nu\le e^{-c'\sqrt H}\)。

若只用幂长圆，原 RATE §3 的差投影 \(T_f=\widehat R^{m_0}(\Pi_{P_f}-\Pi_P)\) 为正半定。由 [逐图极限 (A6)](../physical-segaudit105/COMPONENTS.md) 和 (B1)，可取一个固定 \(j_0\ge3\) 使 \(\operatorname{Tr}T_f^{j_0}\le1/2\)。对 \(p\ge j_0\)，正谱直接给 \(\operatorname{Tr}T_f^p\le(\operatorname{Tr}T_f^{j_0})^{p/j_0}\)。取 \(p=\lceil\sqrt H\rceil\)、\(k=m_0p\)，误差仍为 \(e^{-c\sqrt H}\)。其余谱尾用 [TRANSFER (23)–(24)](../physical-segments105/TRANSFER.md) 及 (25) 后按 [CLUSTER (C3)](../physical-matrixwell105/CLUSTER.md) 即可。上面的长圆证明不需要这一步逐图首根隔离。
