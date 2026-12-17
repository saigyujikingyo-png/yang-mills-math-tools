# 按切口面积付一次长标签

沿用[第 83 轮原层](../physical-rg83/INPUT.md)和[短圆延拓](../physical-axis84/BRIDGE.md)。本页先假设紧连通、单连通，李代数非阿贝尔简单。只在[大分支修补](../physical-axis84/SPARSE.md)用单连通性。[AREA](../physical-axis84/AREA.md) 和 [RECTANGLE §2](RECTANGLE.md) 对本轮需要的倾斜律用离散障碍计数取消这个限制。本页把短圆上端中的 \(R^\epsilon\) 去掉。所有误差先按总体积或切口面积保留，到分摊时再除以切口数。常数可依赖原时钟、惩罚、群和表示。

在 \(j\to j-1\) 中令 \(b=b_j,\ n=R d_j\)。在 [LOCAL](../physical-axis84/LOCAL.md)、[SPARSE](../physical-axis84/SPARSE.md) 和 [RECURSION](../physical-axis84/RECURSION.md) 中一律用 \(b\) 代替 \(x_j\)。固定任意 \(R\)，不要求 \(\log R\) 受 \(b\) 的幂控制。以下给出支撑整个替换的逐项估计。

## 1　归一以后长项仍能取对数

短支的截断与逐支下端照 SPARSE。各小支间距 \(D_1/2\) 以上，短标签尺度 \(R_g=\lceil b^{35}\rceil\)。先将大支修去。对一条长标签 \(\alpha\)，令 \(T_\alpha\) 为它可能影响的小支。包括离其支集至多 \(2R_g\) 的带旗小支。记 \(m_\alpha\) 为 (P9) 的覆盖数，\(B=\lceil(\log b)^2\rceil\)。由覆盖树遍历
\[
  m_\alpha\ge R_g/(2B+1),\qquad
  |T_\alpha|\le 1+C (B+1)m_\alpha/D_1 .
\]
放开所有长标签，以已抽出的 \(\prod g_i\) 归一。一组相容长标签的精确余因子是各小支剩余短项之和除以 \(g_i\) 的积。只有某个 \(T_\alpha\) 中的小支受影响，且每支因子绝对值至多 \(\exp(3b^{10})\)。此处若长标签抢占了部分旗，剩余清单相应减少，若清单冲突就取零。令长标签两两连边的条件为支集相交，或有共同的受影响小支。归一后的权按此图的连通分支因子化。因而精确得到一族互斥聚合物，每个聚合物是非空连通长标签组 \(A\)，两组间有一对相等或相邻标签便互斥。无论符号如何，组权满足
\[
 |z_A|\le\prod_{\alpha\in A} w_\alpha,\qquad
 w_\alpha=k_\alpha\exp(s_0 m_\alpha/3),
                                                               \tag{1}
\]
其中 \(s_0>0\) 是原共同支持指数下端。空项的权为一。

给支集上一点固定后，离该点 \(O(b^{64})\) 内的格点数是 \(b\) 的固定次幂。小支直径至多 \(Q_1 D_1=O(b^{63})\)。用 (P9) 并把 \(|P_\alpha|\le C(B+1)^4m_\alpha\) 代入，对充分大 \(b\)
\[
 \sum_{\gamma\sim\alpha} w_\gamma
                  e^{s_0 m_\gamma/3}
    \le e^{-2 b^{20}}m_\alpha,\qquad
 \sum_\alpha w_\alpha e^{s_0m_\alpha/3}\le n^4 e^{-2b^{20}} .     \tag{2}
\]
相邻关系在计数中含相等。即使取遍长支集，第一项也没有全体积前因子。

下面给出本页所需的初等聚合物估计。置 \(a_\alpha=s_0m_\alpha/6,\ a_A=\sum_{\alpha\in A}a_\alpha\)。含给定根 \(\alpha\) 的连通组的 \(\prod w_\gamma e^{a_\gamma}\) 之和至多 \(w_\alpha e^{2a_\alpha}\)。事实上每个组取一棵有根树，所有不同标签的各子树无序，对孩子数求和可用指数上界。按深度归纳，子树和的指数至多 \(\exp(e^{-2b^{20}}m_\alpha)\)，足够吸收。于是
\[
 \sum_{B'\not\sim_{\rm comp} A}|z_{B'}|e^{a_{B'}}
       \le\sum_{\alpha\in A} m_\alpha e^{-2b^{20}}\le a_A/4,
 \qquad
 \sum_A |z_A|e^{a_A}\le n^4 e^{-2 b^{20}}.
\]
第一和取所有与 \(A\) 互斥的组，含自身。为看出对数界，可先取任意有限组族。向已有组族中加入 \(A\)，按是否含新成员分开，配分比精确为
\[
             1+z_A\,\Xi_{\rm 无邻组}/\Xi_{\rm 原}.
\]
归纳假设每次加入的对数绝对值至多 \(2|z_B|e^{a_B}\)，删除全部邻组至多付 \(a_A/2\)。由 (2) 每个 \(|z_A|e^{a_A/2}<1/2\)，故比值为正，归纳成立。绝对可和给原族结论。于是已修去大支时的总对数误差至多 \(2n^4 e^{-2b^{20}}\)。用 (P11) 恢复大支便得
\[
 |\log\mathcal G-\log\bar{\mathcal G}|
       \le n^4 e^{-b^4}+ b^{a_0}\sum_z Z_z .                      \tag{3}
\]
这里 \(Z_z\) 是 LOCAL 的大支指标，\(a_0\) 取充分大的固定数。小支分母用的是只保留该支的真气体，故该下端不需对整盒的所有长项作并集上界。

## 2　整体相对熵和单切口误差

(P12) 的截断误差保留为 \(n^4 e^{-c b^4}\)。[CELLS](../physical-rg83/CELLS.md) 中 (P18) **之前**的 \(l\) 个指定坏胞概率仍至多 \(\exp(-M l)\)，其中 \(M=\exp((\log\log b)^2)\)。选取若干互不相交的连通集，每个至少 \(Q=\lceil b^2\rceil\) 胞，其中半数以上坏。总大小的最大值记为 \(M_{\rm all}\)。对各个大小 \(u\ge Q\)，在给定根后至多 \((2D_0+1)^{8u}2^u\) 种图与坏子集上界，\(D_0=\lceil b^{120}\rceil\)。每族以其成员的次序计数再除以阶乘，不交性允许对指定的坏点总数用一次概率上界。故
\[
 \log E\exp M_{\rm all}
 \le n^4\sum_{u\ge Q} e^u(2D_0+1)^{8u}2^u e^{-Mu/2}
 \le n^4 e^{-2b^2}.                                               \tag{4}
\]
由此 (L3) 的全体积余项改成 \(C n^4 e^{-c b^2}\)，倾斜律的相对熵仍只付一次。

在 (L4) 对一个切口交换时，冻结变量中只有与本切口自由区相邻的坐标会进入导数。自由区和读取它的所有项共至多 \(C n^3 b^a\) 个格点，因时间宽用格步计为 \(b\) 的固定次幂，空间截面是 \(n^3\)。故 (P23) 的两个梯度二范数各至多 \(C n^{3/2} b^a\)。保留混合差的**对数**上界，在 (L4) 中用 \(\varepsilon'=C n^3 e^{-c b^4}\)。不将指数直接改成与一之差。于是对 \(p\) 个切口和任意改变的概率律 \(\nu\) 有
\[
 \sum_i I_\nu(B_i:Y_i\mid C_i)
 \le b^A D(\nu\Vert P_R)
        +C n^4 e^{-c b^2}+C p n^3 e^{-c b^4}.                    \tag{5}
\]
其中 \(A\) 固定，不随 \(R,N,j\) 改变。各 \(J_i\) 的不交性及 \(C_i\) 宽度仍按 LOCAL。

## 3　直接的物理上端

先固定 \(\tau>0\)，取 \(t=4/d_v\le\min(1,\tau)\)。在 [延拓 (B1)](../physical-axis84/BRIDGE.md) 取 \(\ell_j=2/d_{\lfloor j/2\rfloor}\)，使 \(p=R/\ell_j\) 及 \(t/\ell_j\) 为偶数。在 (5) 代入延拓律并除以 \(p\)。由 \(d_j\le e^{C b_j}\)，单切口条件信息满足
\[
 I_{P_t}(B_j:Y\mid C_j)\le b_j^A\ell_j H_t/t+C R^3 e^{-c' b_j^2}.
                                                               \tag{6}
\]
仅在第 \(j\) 层使用该层自己的延拓。后续递推全在同一个短圆。取 [RECURSION (B9)](../physical-axis84/RECURSION.md) 中 \(m\ge2v\) 足够大，令 \(\sum_{j>m}3^{j-m-1} b_j^A\ell_j/t<1/4\) 即可吸收。于是同一裸参数下对每个 \(u\ge\tau\) 有
\[
 \boxed{\quad J_R(u)\le S(u)\le H_u\le C_\tau R^3
   \quad(\tau\le u\le R,\ N\ge v).\quad}                          \tag{7}
\]
\(u>R\) 仍有 \(S(u)\le H_u\le C_\tau R^3\)。取 \(v\le N<m\) 时只读顶层两片，如 (B10)。没有把不同时间长度的归一热谱当作同一分布。本结论控制每单位物理空间体积的热谱熵，在 \(t\to\infty\) 时仍须研究它的衰减。
