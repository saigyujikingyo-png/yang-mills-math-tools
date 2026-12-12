# 全部平坦分支的仿射环面

固定紧连通矩阵群 \(G\) 及双不变度量。记
\({\cal C}=\{A\in G^3:A_iA_j=A_jA_i\}\)，\(G\) 同时共轭三元组。沿 [SLICE (1446)–(1447)](../small-shape80/SLICE.md)，\({\cal C}\) 只有有限个连通分支。每个分支任选一个 \(A\)，下文同一符号表示这份固定代表，绝不假设它可以共同共轭进 \(G\) 的极大环面。

## 1　共同中心化子的极大环面

置 \(H_A=Z_G(A)\)，取 \(K\) 为 \(H_A^\circ\) 的极大环面，\(\mathfrak a=\operatorname{Lie}K,\ \Lambda=\ker(\exp:\mathfrak a\to K)\)。\(K\) 允许是平凡群。定义
\[
           S_A=A K^3=\{(A_i t_i)_i:t\in K^3\},\qquad
                  {\cal C}_A=G\cdot S_A .
                                                                    \tag{1474}
\]
因 \(A_i\) 逐个都与 \(K\) 交换，\(S_A\subset{\cal C}\)。对每个 \(B=A t\) 有
\[
             K\text{ 也是 }Z_G(B)^\circ\text{ 的极大环面}.
                                                                    \tag{1475}
\]
确实，在 \(\mathfrak l=\operatorname{Lie} Z_G(K)\) 上，各 \(\operatorname{Ad}_{B_i}\) 都与 \(\operatorname{Ad}_{A_i}\) 相同。故
\[
     \mathfrak l\cap\operatorname{Lie} Z_G(B)
       =\mathfrak l\cap\operatorname{Lie} H_A=\mathfrak a ,
\]
最后一步因为 \(\mathfrak a\) 是 \(\operatorname{Lie}H_A\) 的 Cartan 代数。于是包含 \(K\) 的更大环面不存在。

由 (1475)，在 \(B\) 使用 (1446) 的局部切片，任何邻近的交换元组均为
\(g\cdot(e^{x_i} B_i)_i\)，其中 \(x_i\in\operatorname{Lie} Z_G(B)\) 两两交换。它们生成的连通阿贝尔子群的闭包是环面，故可在 \(Z_G(B)^\circ\) 内同时共轭入 \(\mathfrak a\)。因此附近所有交换元组仍在 \({\cal C}_A\)。共同共轭后其余点也成立。这说明 (1474) 的第二个集合相对开。又它是 \(G\times K^3\) 的连续像，紧且连通，所以恰是 \(A\) 所在的整个连通分支。

## 2　有限仿射作用

取闭子群
\[
  N_A=\{g\in N_G(K):\ g\cdot A\in S_A\},\qquad
        (g\cdot A)_i=A_i c_{g,i},\quad c_{g,i}\in K .
\]
它是 \(S_A\) 在 \(G\) 中的保持群。反向若 \(g\cdot S_A=S_A\)，取两份仅一坐标不同的元组并作商，得到 \(gK g^{-1}=K\)。在参数上，\(N_A\) 的作用为
\[
        t\longmapsto c_g\,(g\cdot t),\qquad
          \Gamma_A=N_A/K\quad\text{为有限群},\qquad
         {\cal C}_A/G\simeq K^3/\Gamma_A .
                                                                    \tag{1476}
\]
证明有限性。\(K\subset N_A\)，且 \(v\in\operatorname{Lie}N_A\) 在 \(A\) 的右平凡化共轭速度
\((I-\operatorname{Ad}_{A_i})v\)
既属于 \(\mathfrak a\)，又与 \(\mathfrak a\) 正交，故为零。\(v\) 同时在 \(\operatorname{Lie}Z_G(K)\) 内，因为 \(N_G(K)^\circ\) 在 \(K\) 的整格上的作用连续而离散。由 (1475) 的论证 \(v\in\mathfrak a\)，得到有限性。允许 \(\Gamma_A\) 有作用核。

若 \(g\cdot B=B'\) 且 \(B,B'\in S_A\)，\(gKg^{-1}\) 与 \(K\) 是 \(Z_G(B')^\circ\) 的两份极大环面。取 \(h\) 在这个单位分支中使 \(hg\) 正规化 \(K\)。它将 \(B\) 送到 \(B'\)，所以也将 \(A\) 送入 \(S_A\)，即属于 \(N_A\)。由此恰得 (1476) 的商识别，紧性给出同胚。每个作用的线性部分在三轴上都是同一个 \(\operatorname{Ad}_g|_{\mathfrak a}\)，正交且保持格。平移项 \(c_g\) 一般应当保留。

## 3　分支何时允许指定中心扭转

固定 \(\zeta\in Z(G)^3\)，用 \(\zeta B=(\zeta_i B_i)_i\) 表其作用。它排列全部连通分支。一个分支支持从某点到该点经扭转和任一共同共轭得到的终点的连续路，当且仅当它被 \(\zeta\) 保持。保持的充分必要条件也可写为
\[
        N_{A,\zeta}
          =\{n\in N_G(K): n\cdot(\zeta A)\in S_A\}\ne\varnothing .
                                                                    \tag{1477}
\]
若分支保持，先将 \(\zeta A\) 共轭入 \(S_A\)。因 \(Z_G(\zeta A)=H_A\)，可如第 2 节调整到正规化 \(K\) 的共轭。反过来，若存在这样的 \(n\)，分支与其扭转像有交，故相同。取其一记为 \(n_0\)，则 \(N_{A,\zeta}=N_A n_0\)，且 \(n_0\) 正规化 \(N_A\)。这是因为 \(n_0\cdot(\zeta S_A)=S_A\)，而 \(\zeta S_A\) 与 \(S_A\) 在共同共轭下的保持群相同。

每个允许的终点变换都可用有限份 \(n\in N_{A,\zeta}/K\) 表示。令
\[
 \begin{split}
 n\,\zeta_i A_i n^{-1}&= A_i \exp c_{n,i},\qquad c_{n,i}\in\mathfrak a,\quad
                   O_n=\operatorname{Ad}_n|_{\mathfrak a},\\
       R_n(t)&=(e^{c_{n,i}}\, n t_i n^{-1})_i,\qquad
       \widetilde R_{n,\gamma}(x)=(O_n x_i+c_{n,i}+\gamma_i)_i ,
                                      \qquad \gamma\in\Lambda^3 .
 \end{split}                                                       \tag{1478}
\]
每个 \(c_{n,i}\) 只需选定一份有界实提升。\(R_n\) 在 \(K^3/\Gamma_A\) 上诱导同一个中心扭转，且同一轨道上的任意目标代表都由某份 \(R_n\) 给出。实提升的每个末端差必须包括 \(\gamma\)，起点平移 \(\lambda\in\Lambda^3\) 时，若整条实路随之平移，末端参数相应改为
\(\gamma+(1-O_n)\lambda\)。
这也适用于 \(K\) 平凡时的零维约定。在单位分支可取 \(A=1\)，此时 \(K\) 为 \(G\) 的极大环面，\(\Gamma_A\) 为普通 Weyl 群，任意中心扭转都保持该分支。
