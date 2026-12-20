# 所有许可群的真实最低簇上端

记号同 [SHELL](SHELL.md)、[LIFT](LIFT.md)。本页证明
\[
     \boxed{\quad u H^{1/3} E_\nu(u\mathbf a)\le e^{-c\sqrt H},
       \qquad H=\log(1/u),\
       \nu=\left|\{ f\in(\ker\operatorname{Ad})^3:
                         [f_i,f_j]=1\}/\!\sim_G\right| .\quad}      \tag{C1}
\]
式中 \(\nu\) 是同时共轭商的基数。形状 \(\mathbf a\) 为任意预定的正有理三元组，计重数，\(E_1=0\)。本页的指数常数依赖固定输入，未求最优。第一节若仅使用 SHELL，可将 (C1) 右端换成 \(e^{-c\sqrt H/(\log H)^C}\)，仍给任意固定 \(a<1/2\) 的 \(e^{-H^a}\)。去掉对数损失另用 [PRODUCTS §§2–3](../physical-gapaudit105/PRODUCTS.md)、[RECTANGLE §2](../physical-gapaudit105/RECTANGLE.md) 的原格估计，说明怎样允许非连通群。第 2 节的谱论用一次指数长的真实圆和有限群平均，不用矩阵极限。第 3 节另给只需幂次时长的证明。

## 1　把同标失败估计加强到平方根指数

用 [SHELL §1](SHELL.md) 的根圈标记，\(F=\ker\operatorname{Ad}\)，记
\(\rho(h)=\max_i d(h_i,F)\)，\(S=V_s n^3\)。这里将用于控制运动的统计量与实际标记分开。取
\[
  \psi(g)=\|\operatorname{Ad} g-I\|_{\rm HS}^2,\qquad
  B_i(t)=S^{-1}\sum_x \psi(h_i(x,t)),\qquad
  d(y,z)=\|B(t_y)-B(t_z)\|_\infty .
\]
\(h_i(x,t)\) 是该片从 \(x\) 出发的正轴整圈，\(t_y\) 是带的中面。取 \(\epsilon=(\beta_m')^{-1/2}\)。对任意固定小 \(r_1>0\)，有
\[
 \begin{split}
 \|Q[1_{\rho\ge r_1}]\|&\le e^{-c_1},\\
 W=\iint e^{d(y,z)/\epsilon}C_y C_z\,dy\,dz,\qquad
                         \|W\|&\le C_2,\qquad \|W\|_2\le H^{C_3}.
 \end{split}                                                       \tag{C2}
\]
其中 \(c_1>0\) 与 \(H,N\) 无关。以下核对改变读数与群后的输入。

1. 取 \(2\le j\le C_0\ell\)，使用 [PRODUCTS (25)–(28)](../physical-gapaudit105/PRODUCTS.md) 的固定四圈上端。这里 \(n=\ell^{A+o(1)}\)，\(A\) 足够大，\(\ell=\log H\)。该推导中由近交换实际四元组 \(h\) 选取严格交换 \(g\)，只需 [R91 SLICE §1](../../2026-12-13/physical-renorm91/SLICE.md) 的有限维轨道法向坐标和 [GAP (16)](../physical-gapaudit105/GAP.md) 对共同中心化李代数的估计，允许 \(G\) 非连通。图内 \(\|h-g\|\le \epsilon^{1/2}\ell^{O(1)}\)。联合对角化只作用于 \(\operatorname{Ad}g_\mu\)，即一组交换正交阵。故 (27) 在矩形上仍为 \(\exp[C\ell+o(j)-j\mathcal V(\mathbf g)]\)，固定 \(C\) 独立于事先指定的 \(C_0\)。归一亦可直接用 (23) 的 \(D_N=O(H^{-1/3})\) 和 [矩阵稿 (M3)](../physical-matrixwell105/README.md) 的逐格时间积分。零空间角与非零角的真空差用 [FAR (F4)](../physical-matrixwell105/FAR.md) 即足够，亦即直接把 \(j\mathcal V\) 换成 \(c j\sum_\alpha|\phi^\alpha|\)，\(\phi^\alpha\) 是联合空间角。
   
   若在第一张正中片有 \(\rho\ge r_1\)，在 (19) 右侧的截断域上，树规后的根圈仍使至少一个 \(\operatorname{Ad}g_i\) 离一有固定正下端。故真空差有 \(c(r_1)j\) 的下端。取充分大的常数 \(C_0\) 及 \(j\sim C_0\ell\) 偶，在 (19) 中保留所有片的同一指示。自伴偶幂得
   \(\|Q[1_{\rho\ge r_1}]\|^j\le e^{-c j}+O_\infty\)，给第一式。只用 \(\ker\operatorname{Ad}=F\)，未把 \(F\) 认作全群中心。
2. \(\psi\) 是光滑共轭不变量，所有导数有界。其左微分在 \(g_i\) 对应的颜色向量 \(A_i\) 被每个与 \(g_i\) 交换的元素的伴随作用固定，包括四个 \(g_\mu\)。因此 [PRODUCTS (31)](../physical-gapaudit105/PRODUCTS.md) 的全部计算适用。具体地，按树规在接缝背景 \(h_\mu\) 左乘 \(\exp X\)，得
   \[
       B_i(t)=\psi(h_i)+\frac{a_i}{V_s n^2}
                \sum_x\langle A_i,X_i(x,t)\rangle
                       + O(\epsilon^{3/2}\ell^{O(1)}) .
   \]
   常数项为实际 \(h_i\)，在配对差中恰消去。每个边在平均中被计 \(a_i n\) 次。颜色不变性使空间差分求和严格消去，时间配对均不跨时间缝。对不交的 \(p\) 对，可独立选方向和符号得到面系数 \(v\)，有 \(\|v\|^2\le Cp\)、\(\sum_\mu\|(T_\mu^g-I)v\|^2\le Cp/n\)。由色符号 \(M(0)=I\) 和逆阵导数界，(32) 的 \(\langle v,M_g^{-1}v\rangle\le Cp\) 保留。故线性指数估计、完成仿射平方与 (33) 不变，符号及方向选择数只需 \(6^p\)。
3. 令 \(W_s\) 在 \(W\) 公式中改用 \(1_{\{d\ge s\epsilon\}}\)。它自伴。小至中等 \(s_0\le s\le\sqrt{D_0\ell}\) 时按 [PRODUCTS §3.2](../physical-gapaudit105/PRODUCTS.md) 用 \(p\) 个不交配对，\(p\) 偶且 \(ps^2\asymp\ell\)，以 (19) 在 \(2p\) 段上估 \(\mathrm{Tr}W_s^p\)，得到 \(\|W_s\|\le e^{-c s^2}\)。更大 \(s\) 按 [RECTANGLE §2](../physical-gapaudit105/RECTANGLE.md) 只在真四段估 \(\|W_s\|_2^2=\mathrm{Tr}W_s^2\)。在 \(s\le n^{9/2}\) 用 (33) 和 [MULTI (E17)](../../2026-12-13/physical-renorm91/MULTI.md) 的受限密度上端，具体域外尾为 \(e^{-c n^{10}/y_0^C}\)，其中 \(y_0=2+\log b_m\)。在 \(s\ge n^{9/2}\) 用共轭不变性和 Lipschitz 界沿时间矩形估计，\(d\le C n^2\max q_p\)，再用单面实际指数矩。故分别有 \(\|W_s\|_2^2\le e^{-c s^2}\)、\(\|W_s\|_2^2\le e^{-6s}\)。在前段 \(\|W_s\|_2\le\|Q^2\|_2\le H^C\)。对 \(e^s ds\) 积分，注意 \(e^{\sqrt{D_0\ell}}\le H^C\)，得 (C2) 的其余两式。没有在 (19) 中直接插入无统一上端的指数。

下面只在真圆上使用 (C2)。取
\[
         \delta=\min_{\rho(h)\ge r}\max_i\psi(h_i)>0
\]
（若此集合为空，略去该情形）。再取 \(0<r_1<r/4\)，使 \(\rho(h)<r_1\) 时 \(\max_i\psi(h_i)\le\delta/8\)。将 [LIFT §2](LIFT.md) 的 \(d_0\) 再缩小，在最粗面全有 \(q_p\le d_0/n^2\) 时，各片 \(B_i(t)\) 与根圈的 \(\psi(h_i)\) 差小于 \(\delta/8\)。确实不同空间起点的同向圈经路径搬运后相差至多 \(C n^2\max q_p\)，且 \(\psi\) 是共轭不变量。由同一片交换子及相邻时间矩形的填充，如果所有正中片都有 \(\rho<r\)，则最近元两两交换、沿时间搬运后逐个相同。于是 (S2) 的同标失败必落在以下三者之一。

* 最粗面上限失败。由 (B3) 或该式的第一项证明，质量小于任意 \(e^{-D\sqrt H}\)。
* 全部正中片有 \(\rho\ge r_1\)。在 \(2k\) 圆上质量至多 \(H^C e^{-c_1(2k-2)}\)，用 (C2) 和 \(\|Q[1_{\rho\ge r_1}]\|_2\le\|Q\|_2\)。
* 某片有 \(\rho<r_1\)，另有某片 \(\rho\ge r\)。沿圈相邻增量 \(d\) 的总和至少 \(\delta/2\)。按奇偶两种配对分别用指数矩，未归一质量至多
   \[
          2e^{-\delta/(4\epsilon)}\mathrm{Tr} W^k
             \le 2H^{2 C_3} e^{-\delta/(4\epsilon)}
                             \max(1,C_2)^{k-2},\qquad k\ge2 .
   \]
   
取 \(k_*=2\lfloor b_0\sqrt H/2\rfloor\)，固定 \(b_0>0\) 充分小，使上式在 \(k=k_*\) 至多 \(e^{-c\sqrt H}\)。由 [SHELL (S8)](SHELL.md) 的相邻对核证明，得到任意固定 \(b<\infty\) 下的
\[
           \eta_L\le e^{-c\sqrt H},\qquad 2k_*\le L\le H^b .
                                                                    \tag{C3}
\]
同样在 \(k\asymp H^{1/3}\) 得 \(\eta_{2k}\le e^{-cH^{1/3}}\)。特别对连通群，[SHELL (S9)](SHELL.md) 后的整列热权误差、固定能窗电通量差可分别去掉对数损失。

**八段圆的替代输入。** 也可用 [EIGHT (37)](../physical-gapaudit105/EIGHT.md) 的两条证明取得 (C2) 前两项。将 \(L_0\) 取为 8 的倍数，改用其中只保留中心片的读法。对第一条，在 (38) 的第二个估计中把 \(N_*\) 换成 \(\rho\ge r_1\)，空间伴随角仍有固定下端，OPEN 的反证不变。对第二条，把统计量换成本页的 \(B_i\)。同片估计 \(\Psi\) 不依赖该替换，(40) 中每条边的微分系数仍至多 \(C n/S\)，故 (39)、(42) 及有限和论证适用。大增量仍由共轭不变性和 Lipschitz 界给出。参照 [分支扩展 §1](../physical-gapaudit105/COMPONENTS.md)，这些步骤容许 \(G\) 非连通。为免需要 \(\|W\|_2\) 的独立上端，在增量大的奇偶组中丢弃最小的一个，余和仍至少 \(\delta/8\)。对丢弃位置取并，将上面的 \(2e^{-\delta/(4\epsilon)}\mathrm{Tr}W^k\) 换成
\[
              2k e^{-\delta/(8\epsilon)}\mathrm{Tr}(W^{k-1}Q^2)
        \le 2k e^{-\delta/(8\epsilon)} C_2^{k-1}K_N(2).
\]
稍缩 \(b_0\) 就有同一 (C3)。此替代证明只用真八段或更短的固定形状输入，然后在原核上相乘。

## 2　用真实的指数长时间直接取得各类首根

第 1 节给 \(\eta_{2k_*}\le e^{-c_0\sqrt H}\)。由 [SHELL (S8) 的证明](SHELL.md)，任意 \(L\ge2k_*\) 有
\[
                   \eta_L\le L H^C\sqrt{\eta_{2k_*}} .
\]
取固定 \(0<b<c_0/4\)，令 \(L=2\lfloor e^{b\sqrt H}/2\rfloor\)。于是 \(\eta_L=o(1)\)。在这只圆上可用 [LIFT (B1)](LIFT.md)，因为 (B3) 在任意固定 \(b\) 上都足够小。记
\(J_f=\mathrm{Tr}(\widehat R^L\Pi_{P_f})\)，\(J_{\mathbf1}=\mathrm{Tr}(\widehat R^L\Pi_P)\)。则
\[
                      J_{\mathbf1}\le J_f\le |P|J_{\mathbf1}.
\]
第一式用 \(L\) 偶、\(\widehat R^L\succeq0\) 和 \(\Pi_{P_f}\succeq\Pi_P\)。第二式将两个投影都展开为有限群平均，每个 \(\mathrm{Tr}(\widehat R^L U_a)\) 是非负核的闭环积分。这里没有要求 \(\widehat R\) 自身的谱非负。

因 \(\mathrm{Tr}Q^L\ge1\)，(S2) 与 (B1) 给 \(\sum_f J_f\ge1-o(1)\)，从而每个 \(f\) 都有
\[
     (2\nu |P|)^{-1}\le \mathrm{Tr}R_f^L
            \le \|R_f\|^{L-2}\|R_f\|_2^2\le H^C\|R_f\|^{L-2} .
\]
因此 \(-\log\|R_f\|\le C\ell/L\)。只用了严格正常数级的轨道质量下端。

最后回到较短的 \(k_*\)。[SPLIT (31)](../physical-segments105/SPLIT.md) 的块行给 \(Q^{k_*}\) 与 \(\bigoplus_f R_f^{k_*}\) 的有序热权相差至多 \(2\sqrt{\eta_{2k_*}}\)，因为两个块积的非零谱相同，两个算子范数差各至多 \(\sqrt{\eta_{2k_*}}\)。\(k_*\) 偶，每个对角块的首根是 \(\|R_f\|^{k_*}\)，故
\[
          \lambda_\nu(Q)^{k_*}
           \ge e^{-C k_*\ell/L}-2\sqrt{\eta_{2k_*}}
           \ge1-e^{-c\sqrt H}.
\]
对固定 \(H\) 令 \(N\to\infty\)，用普通物理有序根极限 \(-\log\lambda_\nu(Q)\to u E_\nu\)，见 [AUDIT §1](../physical-gapaudit105/AUDIT.md) 在整单位时长的写法。取负对数和乘 \(H^{1/3}/k_*\) 即得 (C1)。此处不需先取得 \(L\) 随 \(H\) 增大的物理迹渐近。

## 3　只取幂次长圆的第二个证明

令 \(m_0\) 为不小于 \((c_G H)^{1/3}\) 的首个偶数。只看固定整数 \(j\ge1\)，由 [TRANSFER (18)–(24)](../physical-segments105/TRANSFER.md) 和 [COMPONENTS (A6) 前的分图极限](../physical-segaudit105/COMPONENTS.md)，有
\[
 \mathrm{Tr}R_f^{j m_0}\longrightarrow
 \mathrm{Tr}_{\mathscr H_f}\exp[-j({\cal H}-\lambda_0)],\qquad
 \mathscr H_f=L^2(\mathfrak g^3)^{K_f}.                              \tag{C4}
\]
确实 (18) 对任意带插入成立，右侧已经要求 \(\chi=1\)。由 [FAR (F1)–(F2)](../physical-matrixwell105/FAR.md) 在固定正时间的补集，全部正中片在同一最近元的 \(o(1)\) 小邻域，故本页的固定半径标记和该稿的缩小半径标记给相同极限。这里 (C4) 的精度只需 \(o(1)\)。

用 [LIFT (B1)](LIFT.md) 的同一真实核，令
\[
    T_f=\widehat R^{m_0}(\Pi_{P_f}-\Pi_P).
\]
两投影之差是与 \(\widehat R\) 交换的正交投影。因 \(m_0\) 偶，\(T_f\) 为正半定迹类。对每个固定 \(j\)，(B1)、(C4) 给
\[
 \mathrm{Tr}T_f^j\longrightarrow
   \mathrm{Tr}_{\mathscr H_f\ominus\mathscr H_{\mathbf 1}}
                    e^{-j({\cal H}-\lambda_0)} .
\]
全欧氏矩阵模型基态单重且在 \(\mathscr H_{\mathbf 1}\) 中，正时间迹有限。右侧随 \(j\to\infty\) 趋零。固定一个共同的 \(j_0\) 使所有右端小于 \(1/4\)，再取充分大的 \(H,N\)。有 \(\mathrm{Tr}T_f^{j_0}\le1/2\)，从而
\(\|T_f\|\le 2^{-1/j_0}<1\)。这一步使用真正的自伴核，只需一个固定矩。

记 \(p=\lceil\sqrt H\rceil,\ k=m_0p\)。于是
\[
   \mathrm{Tr}T_f^p\le 2^{-p/j_0},\qquad
   |\mathrm{Tr}R_f^k-\mathrm{Tr}R_{\mathbf 1}^k|\le e^{-c\sqrt H} .
                                                                    \tag{C5}
\]
第二式用 (B1) 在 \(L=k\) 的精度。由 (23) 的正谱矩及 (24) 的计数，\(\mathrm{Tr}Q^{m_0}\le C\)、\(\lambda_{\nu+1}(Q)^{m_0}\le\rho<1\) 在相同尾部成立。取 (C3) 于 \(L=2k\)，用 [CLUSTER (C3)](../physical-matrixwell105/CLUSTER.md) 得
\[
     1-\lambda_\nu(Q)^k
          \le C_\nu(\sqrt{\eta_{2k}}+e^{-c\sqrt H})+C\rho^{p-1}
          \le e^{-c'\sqrt H}.
\]
这里 \(k=O(H^{5/6})\)，(B1) 与 (C3) 仅需 \(b=1\)。在固定 \(H\) 取物理极限，\(-\log\lambda_\nu(Q)\to u E_\nu\)，再乘 \(H^{1/3}\) 即证 (C1)。未从矩阵模型的定比迹近似直接读取指数小的量。

若略过第 1 节，直接用 [SHELL (S8)](SHELL.md) 替代 (C3)，同一推理给 \(e^{-c\sqrt H/\ell^C}\)。这条独立版本不需空间平均或真实四段圆的中等增量估计。
