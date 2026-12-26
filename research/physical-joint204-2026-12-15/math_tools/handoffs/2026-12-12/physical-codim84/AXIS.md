# 与同轮短圆延拓合用时的体积因子

本页单独使用同轮 [延拓 (B1)–(B4)](../physical-axis84/BRIDGE.md)、[多带估计的结构](../physical-axis84/LOCAL.md)、[任意形状的修补](../physical-axis84/SPARSE.md) 和[短圆递推](../physical-axis84/RECURSION.md)。本页的附加假设是 \(G\) **连通且单连通**。前面 [原方体定理](THEOREM.md) 无此附加假设。这里使用上述四份稿件的 2026-12-12 版，标号以 (B1)–(B13)、(L1)–(L4)、(S1) 为准。

**结论。** 对每个 \(\tau>0\)，在原 \(R,N\) 上保留三个空间周期、细格及原裸耦合。取 \(v\) 使 \(4/d_v\le\min(\tau,4)\)。对 \(N\ge v,\ \tau\le t\le R\)，同轮短圆上端可加强成
\[
            0\le J_R(t)\le S(t)\le H_t\le C_\tau R^3 .             \tag{U1}
\]
该结论只对本页群假设和所引同轮引理有效。以下不要求局部误差在一个任意大的方体求和后仍小于一。记 \(x=b=b_j\)，与 \(\log R\) 无关，\(n=n_j\)。

## 1　每格点的气体对数误差

把 [SPARSE (S1)](../physical-axis84/SPARSE.md) 的右边换为
\[
                  C n^4 e^{-b^4} + b^a\sum_z Z_z .                \tag{U2}
\]
其 §1 可把任意形状大分支的全部面旗修掉，(P11) 付第二项。小分支的原短项 \(g_i\) 在修补中不变，每项下界 \(e^{-b^{10}}/2\) 的孤立修补证明与体积无关。余下只证在全是小分支的场上
\(\left|\log(\mathcal G/\prod_i g_i)\right|\le C n^4 e^{-b^4}\)。
直接比较含长标签项的全体绝对和会得到 \(\exp(C n^4 e^{-b^5})-1\)，在这里不够。

以 \(R_g=\lceil b^{35}\rceil\)、\(D_1=\lceil b^{60}\rceil\)，标签直径 \(>R_g\) 者称长。固定一组长标签 \(\mathcal L\)。若冲突或清单不合法，项取零。对每个小分支 \(i\)，余下的短项和只需覆盖尚未覆盖的旗，并且避开所选长标签原支集。再除以 \(g_i\) 得 \(a_i(\mathcal L)\)。该比值只依赖离 \(F_i\) 不超过 \(2R_g\) 的长标签，称这些标签触及 \(i\)。没有标签触及时值为一，否则绝对值至多 \(e^{3b^{10}}\)，因为剩余短项的绝对和至多 \(e^{w|F_i|}\)，\(|F_i|\le C b^3\)。不同分支间不会发生短项冲突。

建一个长标签图。两根标签若原支集相交或同触及某个分支，就相邻。将长标签集按该图的连通分支拆开。无边相连的各分支在比值中精确相乘。对一个非空连通集 \(C\) 的总系数 \(w(C)\)，有
\[
                   |w(C)|\le\prod_{\alpha\in C}
                                  k_\alpha e^{\sigma m_\alpha/8}.
\]
这里沿用 [G1](MARKER.md)。一根长标签触及的小分支数至多 \(1+C'(B+1)m_\alpha/D_1\)，按球覆盖中心往返计数。又 \(m_\alpha\ge R_g/(2B+1)\)。因此每个触及费用 \(3b^{10}\) 可以用每根长标签的 \(\sigma m_\alpha/8\) 支付。

记 \(N[\alpha]\) 是标签图闭邻域，\(q_\alpha=k_\alpha e^{\sigma m_\alpha/2}\)。对所有长标签有
\[
 \sum_{\alpha}q_\alpha\le C n^4 e^{-b^5},\qquad
 \sum_{\gamma\in N[\alpha]}q_\gamma
                         \le m_\alpha e^{-b^5}.                    \tag{U3}
\]
第一式直接用 (G1)。第二式用 \(|P_\alpha|\le C(B+1)^4m_\alpha\)。触及同一个小分支的两个标签的原支集相距至多 \(C b^3 D_1+4R_g\)，故所需考察的细站点数至多是 \(m_\alpha\) 乘一个固定的 \(b\) 多项式。在每个站点用长标签的剩余指数，足以支付这个多项式。

先只允许有限一批长标签 \(E\)，短标签仍全部保留。记总和除以 \(\prod g_i\) 为 \(Z(E)\)，空集时为一。令 \(N[C]=\bigcup_{\alpha\in C} N[\alpha]\)。对 \(\alpha\in E\) 有精确等式
\[
 Z(E)=Z(E\setminus\{\alpha\})+
       \sum_{\substack{\alpha\in C\subset E\\ C\ {\rm 连通}}}
                      w(C) Z(E\setminus N[C]).
\]
对 \(|E|\) 归纳，证明 \(Z(E)>0\) 及删去一标签时对数变化至多 \(q_\alpha\)。把等式除以第一项。由归纳假设逐个删标签，右边的和项绝对值之和至多
\[
    \sum_{\alpha\in C\subset E,\ C\ {\rm 连通}}
         \ \prod_{\gamma\in C} k_\gamma
                   e^{(\sigma/8+e^{-b^5})m_\gamma}
                    \le q_\alpha/4 .
\]
最后一步用以 \(\alpha\) 为根的生成树上控。每个孩子子树用 \(q_\gamma\) 作归纳上端，孩子互异，故求和因子至多
\(\exp(\sum_{\gamma\in N[\alpha]}q_\gamma)\le e^{m_\alpha e^{-b^5}}\)。
根上剩余的指数远大于 \(\log4\)。由 \(q_\alpha\le1\) 就得正性和对数界。再按 (U3) 全部删去，绝对收敛过限，即证 (U2)。这里的简单递推只用于大分支已能任意修掉的场。

## 2　多带条件信息中的误差

在 [LOCAL](../physical-axis84/LOCAL.md) 所有幂次里取 \(x=b\)。该稿的 \(M_{\rm all}\) 是若干互异、不交、每个至少 \(Q=\lceil b^2\rceil\) 点且至少一半为坏胞的连通集的最大总大小，连边距离 \(D_0=\lceil b^{120}\rceil\)。现在改用
\[
           \log E_{P_*}e^{M_{\rm all}}\le C n^4 e^{-c b^2}.        \tag{U4}
\]
证明时用各候选族的 \(e^{\rm 总大小}\) 之和上控最大权，包括空族。固定一批互不交的候选集，总大小为 \(u\)，由指定坏胞估计，其同时合格概率至多 \(2^u e^{-M u/2}\)。大小 \(a\) 的单个连通集数至多 \(n^4(2D_0+1)^{8a}\)。含 \(r\) 个集的族可先排序再除 \(r!\)。因此和至多
\[
      \exp\!\left(n^4\sum_{a\ge Q}
       (2D_0+1)^{8a}2^a e^{a-Ma/2}\right).
\]
这给出 (U4)，无须 \(4\log n/Q\) 小。以 \(D_*=D(\nu\Vert P_R)\)，熵变分遂给
\(E_{\nu_*}M_{\rm all}\le D_*+C n^4 e^{-c b^2}\)。

(P12) 的截断对全格对数误差至多 \(C n^4 e^{-b^4}\)。结合 (U2)，(L2) 中的 \(\varepsilon\) 改为 \(C n^4 e^{-b^4}\)。未归一局部密度 \(\mu\) 满足 \(\log\mu(1)\le\varepsilon\) 即足够。故 (L3) 右端可取
\[
         C b^{a_0}D_*+C n^4 e^{-c' b^2}.
\]
在局部双样本比较 (L4) 中，剩余误差必须按**本带自由区大小**计。记该带外扩区域为原稿 \(J_i\)。自由梯度范数的乘积用 Hessian 行界上控为 \(C b^6 (L+1)^4 |J_i|\)。原因是只有与自由区域相邻的冻结好坐标参与混合差，且每粗胞至多 \(C(L+1)^4\) 个细坐标。故 (L4) 的 \(\varepsilon'_i\) 可取
\(C (L+1)^4|J_i|e^{-b^4}\)。因 \(J_i\) 不交，\(\sum_i\varepsilon'_i\le C n^4 e^{-b^4}\)。其余按大支点数收费的项和该页的条件乘积完全保持。得到
\[
 \sum_i I_\nu(B_i:Y_i\mid C_i)
             \le b_j^A D(\nu\Vert P_R)+ C n_j^4 e^{-c b_j^2}.      \tag{U5}
\]
当全体分支的绝对误差很大时，(L4) 仍是指数型上端，取对数以后直接加 \(\varepsilon'_i\)，未用 \(e^{\varepsilon'_i}-1=O(\varepsilon'_i)\)。

## 3　按重复次数分摊

沿 [RECURSION (B5)–(B11)](../physical-axis84/RECURSION.md) 取 \(x_j=b_j\)，
\(\lambda_j=1/d_{\lfloor j/2\rfloor},\ p=R/(2\lambda_j)\)。用 [B4](../physical-axis84/BRIDGE.md) 和 (U5)，(B8) 中可取
\[
 D_j=\frac{2\lambda_j b_j^A}{t} H_t
           + C R^3\lambda_j d_j^4 e^{-c b_j^2} .
\]
第二项来自 \(n_j^4/p=2R^3\lambda_j d_j^4\)。这一处必须先除以全部弧数。因 \(d_j^4\le e^{C b_j}\) 且 \(b_j\) 至少线性增长，
\(\sum_{j>m}3^{j-m-1}\lambda_j d_j^4 e^{-c b_j^2}\le C\)。
取 \(t=4/d_v\)，按 (B11) 选与 \(R\) 无关的 \(m\)，第一项之和吸收 \(H_t\) 的方式不变。固定 \(m\) 后 (B10) 只付 \(C_v R^3\)，故 \(H_t\le C_v R^3\)。若 \(v\le N<m\)，直接对原薄片用单边条件密度上界和真实四分之一时距不等式。最后由 \(H_t\) 对时间单调得 (U1)。

本页未把 [REPAIR](REPAIR.md) 的随机修补用于任意 \(\nu\)。后者只保证**原律下**高概率的稀疏性。倾斜律可集中在罕见的大支，(U2) 所需的是逐场线性费用。对非平凡中心商及非连通群，本附录须另配[同轮的拓扑输送](../physical-axis84/TOPOLOGY.md)、[记录交换](../physical-axis84/MARKED.md)与[面积合并](../physical-axis84/AREA.md)才能扩展。原方体上的 (C1)–(C8) 不受这项限制。
