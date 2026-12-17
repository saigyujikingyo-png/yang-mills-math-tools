# 标记一块无旗区域时如何保留有符号气体的分母

这里沿用 [输入 (P7)–(P9)](../physical-rg83/INPUT.md)、[单边比较 (P11)](../physical-rg83/GAS.md) 和[修补区域 (R2)](REPAIR.md)。把强制标签记为 \(\alpha\)，支集 \(P_\alpha\)，非空清单 \(J_\alpha\subset P_\alpha\)，有符号系数 \(K_\alpha(U)\)，绝对上端 \(k_\alpha\)。记 \(B=\lceil(\log b)^2\rceil\)，\(m_\alpha=m(P_\alpha)\)，取固定 \(\sigma>0\) 使
\[
 \sum_{\alpha:y\in P_\alpha} k_\alpha e^{\sigma m_\alpha}
          \le w=e^{-M^{1/5}}\qquad\text{对每个细站点 }y.           \tag{G1}
\]
取一组实现 \(m_\alpha\) 的 \(B\) 球连通覆盖，将其并扩大两细层记为 \(P^*_\alpha\)。这含原系数和测试的全部实际读取，\(|P^*_\alpha|\le C (B+1)^4 m_\alpha\)，直径至多 \(C(B+1)m_\alpha\)。标签间是否相容仍按**原支集**相交与否判断。覆盖仅用于给抽象气体加一个外部标记。

给定 [修补结论](REPAIR.md) 成立的场，取 \(H\subset\Omega\)，使 \(H\) 到每个旗的细格距离至少 \(b^{505}\)。令 \(\mathcal G^H\) 为从原气体中删去所有含 \(P_\alpha^*\cap H\ne\varnothing\) 的标签的项所余的和。则
\[
 \boxed{\quad \left| \frac{\mathcal G^H(U)}{\mathcal G(U)}-1\right|
                  \le e^{-b^5} .\quad}                           \tag{G2}
\]
整个空间可任意大，\(H\) 也可依赖坏胞并集。没有给气体标签逐项指定概率。分母的严格正性来自真实推前和正密度。

## 1　按哪些区域仍在场上作有限差分

丢掉没有旗的修补区域，以 \(I\) 记余下的有限指标集，\(F_i\subset E_i\) 为其中的旗。预选前页给出的同时修补。对 \(A\subset I\)，用 \(U_A\) 表示只保留 \(A\) 中原区域，其余区域均修过的场，故其旗为 \(\bigsqcup_{i\in A}F_i\)。写 \(G_A=\mathcal G(U_A)\)、\(G_A^H=\mathcal G^H(U_A)\)。有 \(G_\varnothing=1\)。由 (P11) 只对改动的边收费，
\[
        0< \frac{G_{I\setminus S}}{G_I}
                 \le \exp\!\left(C b^3\sum_{i\in S}s_i^4\right)
                 \qquad (S\subset I).                             \tag{G3}
\]
这一步完全保留 \(S\) 远处的原场。

只考虑 \(J_\alpha\subset \bigsqcup_{i\in I}F_i\) 的标签。记 \(O_\alpha\) 为其清单碰到的区域指标，\(O_\alpha\ne\varnothing\)。记 \(N_\alpha=\{i:P_\alpha^*\cap E_i\ne\varnothing\}\)，有 \(O_\alpha\subset N_\alpha\)。当 \(O_\alpha\subset A\) 时，按布尔格的有限差分，
\[
 K_\alpha(U_A)=\sum_{D\subset (A\cap N_\alpha)\setminus O_\alpha}
       u_{\alpha,D},\qquad
 u_{\alpha,D}=\sum_{D'\subset D}(-1)^{|D|-|D'|}
                   K_\alpha(U_{O_\alpha\cup D'}).
\]
等式因 \(K_\alpha\) 只读 \(P_\alpha^*\) 成立。有限差分包含额外测试及在清单外又出现旗时的零值。各区域相距 \(\ge b^2/20\)。沿最小球覆盖的中心生成树往返，长度 \(O((B+1)m_\alpha)\)，每个触到的区域距某一中心至多 \(B+2\)。由分离性，
\[
 |N_\alpha|\le 1+C(B+1)m_\alpha/b^2,\qquad
 \sum_D |u_{\alpha,D}|
       \le 3^{|N_\alpha|}k_\alpha
       \le 3 k_\alpha e^{\sigma m_\alpha/16}.                       \tag{G4}
\]

## 2　精确抽出与标记连通的部分

在 \(G_A^H\) 内先列出所有标签集 \(\mathcal T\)，要求清单**两两不交且并为** \(\bigsqcup_{i\in A}F_i\)。这一步尚未强加原支集不交。逐标签用上节差分，构图如下。

- 顶点为 \(A\) 中的各区域、\(\mathcal T\) 中的各标签和一个标记 \(*\)。
- 固定边把 \(\alpha\) 连到 \(O_\alpha\cup D_\alpha\) 中每个区域。
- 可选边有两种。原支集相交的两标签间一条，\(P_\alpha^*\) 碰到 \(H\) 时标签与标记间一条。

对可选边的任意子集 \(J\) 乘 \((-1)^{|J|}\) 并求和，恰好恢复原相容性和标记限制。固定边总在图内。取**包含标记的连通分支**。若其中区域集为 \(S\)，其全部标签的清单完整覆盖这些区域内的旗，因为每张清单跟它碰到的所有区域都用固定边相连。分支中每个标签的差分也只涉及这些区域。定义 \(g(S,H)\) 为在这批区域、相应清单分割和标记上，按上述规则只收连通图的有符号和，含 \(\prod_\alpha u_{\alpha,D_\alpha}\)。空集时 \(g(\varnothing,H)=1\)。剩下的各图任取，可选跨边不取，合起来恰是无标记气体。因此
\[
          G_I^H=\sum_{S\subset I} g(S,H)\,G_{I\setminus S}.         \tag{G5}
\]
这里未展开远处的 \(G_{I\setminus S}\) 来取绝对值。原地址可数。每个格上清单不空且互异，标签数至多为全格旗数。先在有限地址集作代数，按 (G1)、(G4) 和固定格的有限图数绝对收敛过限即可。

固定标签和差分集合后，所有使图连通的可选边子集的交错和，绝对值至多为全部可用边的生成树数。证明时先缩固定边的连通分支。若有内部可选边，其取舍成对抵消。其余边定全序，逐个连通子图用 Kruskal 规则取树。给定这棵树后，额外可加的边正是那些比其树路上每条边都晚的边，可独立取舍，故每棵树贡献的绝对值至多一。再在每一固定分支内加一棵预定的树，得到原图的一棵生成树。允许在缩点图有平行边。为统一上界，以下可把所有 \(\alpha\) 到 \(N_\alpha\) 的边都作为可用边，这样树数不依赖差分集合。

## 3　只为连到标记的区域付修补费

对 (G5) 的 \(S\ne\varnothing\) 项除以 \(G_I\)，按 (G3)、(G4) 和树数取绝对值。每棵树删掉标记后，余下每一连通分支 \(\mathcal C\) 都含一根碰 \(H\) 的标签。取连通细格集
\[
   J=\bigcup_{\alpha\in\mathcal C} P_\alpha^*
        \ \cup\!\!\bigcup_{i\in\mathcal C}\{y:d(y,x_i)\le 10s_i\},
\]
\(x_i\) 为区域最高层中心。边的定义保证连通。根标签还含至少一个旗点，故 \(J\) 触到 \(\Omega\) 且 \(|J|\ge b^{505}\)。由 (R2)，
\[
 \sum_{i\in\mathcal C}s_i^4\le b^{-30}|J|
 \le C b^{-30}\!\left((B+1)^4\sum_{\alpha\in\mathcal C}m_\alpha
                           +\sum_{i\in\mathcal C}s_i^4\right).
\]
吸收末项，再合并各分支。可把全部区域的正修补费用转成衰减的区域权，具体有
\[
  e^{C b^3\sum_{i\in S}s_i^4}
        \prod_{\alpha\in\mathcal T} 3 k_\alpha e^{\sigma m_\alpha/16}
    \ \le\ \prod_{i\in S}e^{-b^4s_i^4}
           \prod_{\alpha\in\mathcal T}3 k_\alpha e^{\sigma m_\alpha/4}.
                                                                    \tag{G6}
\]
这里 \(\mathcal T\) 只含标记分支里的标签。先在实际连通树上做这一步，随后才能舍掉清单覆盖等限制。若一开始对全体簇的分母作最坏情形比较，就没有 (G6)。

## 4　带权树和

以标记为根。允许区域到相交 \(P_\alpha^*\) 的标签，标签之间仍限于 \(P_\alpha\) 真相交，标记到碰 \(H\) 的标签。保持每个标签的清单非空且属于原旗，放弃不同顶点的清单限制。令不含标记的根子树权上端为
\[
             T_i=e^{-b^4s_i^4/2},\qquad
             T_\alpha=3 k_\alpha e^{\sigma m_\alpha/2}.
\]
按树高归纳。给定一个顶点，原树的孩子种类互异，忽略不同孩子子树之间的重复限制，故子树和至多是 (G6) 的该点权乘以
\(\prod_{\rm 邻点}(1+T)\le \exp(\sum_{\rm 邻点}T)\)。
标签的邻标签和由 (G1) 至多 \(3w|P_\alpha|\le C w(B+1)^4m_\alpha\)，邻区域和由 (G4) 的个数界远小于 \(\sigma m_\alpha/8\)。区域的邻标签和至多 \(C s_i^4(B+1)^4 w\)。最后一项用到了
\[
 \sup_y \sum_{\alpha:y\in P_\alpha^*}
              k_\alpha e^{3\sigma m_\alpha/4}\le C (B+1)^4 w.       \tag{G7}
\]
确实，当 \(y\in P_\alpha^*\) 时，任一 \(z\in P_\alpha\) 到它距离至多 \(C(B+1)m_\alpha\)，可用剩下的 \(\sigma m_\alpha/4\) 对 \(z\) 求和，再用 (G1)。故两个归纳上端均成立，常数与 \(n\) 无关。

在标记处每个邻标签都要从 \(H\) 到一根原旗，故 \(m_\alpha\ge c b^{505}/(B+1)\)。由 (G7)，全部有至少一个孩子的标记树权之和至多
\[
 \exp\!\left(C |H| (B+1)^4 w e^{-c b^{505}/(B+1)}\right)-1
               \le e^{-b^5}.
\]
与 (G5) 合用得 (G2)。特别在所用场上 \(\mathcal G^H\) 本身为正。若标记把场分成两侧，分别提出的有符号因子无需各自有正的下界。
