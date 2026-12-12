# 快消元、真空扣除与重谱

设 [LOCAL](LOCAL.md) 的假设和 [ORDER (1186)–(1192)](ORDER.md) 的量均已固定。写 \([A]_E=P_E A P_E\) 表在 \(H\) 的整个慢等能簇上的矩阵。按 [REDUCE (11)–(12)](../spatial-shape72/REDUCE.md) 取旧动作的有限矩阵 \(D^{[N]}_{0,E}\)，其首项为 \(hE I_E\)，末项到 \(h^N\)。对任意固定的中心角色，记 \(F_{s,E,j}=-\log(\lambda_{s,E,j}/\Lambda)\)，按 \(j\) 递增列出同簇的负对数。不同群时可分别选择角色。则
\[
 \boxed{\begin{split}
  F_{0,E,j}
    &=\operatorname{eig}_j(D^{[N]}_{0,E})+O(\epsilon_E),\\
  F_{1,E,j}
    &=C_b+\operatorname{eig}_j
          (D^{[N]}_{0,E}+[\mathcal A_b]_E)+O(\epsilon_E),\\
 \epsilon_E&=(1+L)^{C_{E,N}}h^{N+1} .
 \end{split}}                                                       \tag{1201}
\]
\(\operatorname{eig}_j\) 在有限维自伴矩阵上从小到大排列。常数可依固定的群和动作。这是真格上部谱的比较，包括 \(L=b^{o(1)}\) 的序列。它没有把一个群的不同中心真空间的指数小差当成正慢隙。

## 1　先去真空标量，再分离两类谱

写 \(\mathcal T_s=T_s/\Lambda\)，先在新动作中考虑 \(e^{C_b}\mathcal T_1\)。由 [WICK (1195)](WICK.md) 和 [ORDER §4](ORDER.md)，两张新面插入相乘或一次未列的 Taylor 插入都在 \(u^{2N}\) 以后。这个判断在快消元后仍成立，因为 [REDUCE (8)](../spatial-shape72/REDUCE.md) 的逆没有 \(u\) 的负幂。

快消元用该页 §1 的递归酉共轭。逐阶展开，它的快基态块是两端带快基态投影的有限个乘积之和，中间仅出现 [WICK §1](WICK.md) 列出的算子。每个单项式总阶为其中各正阶系数的阶数之和。对两份表作差，故到 \(u^{2N}\) 只能有一次中心化后的新插入。若尚有别步的正阶系数，由 [WICK §3](WICK.md) 这整个单项式为零。仅有一次正阶系数时，其系数恰是直接的 \(P\,\delta\mathcal T_j P\)，因为同阶新生成元 \(S\) 给 \(P[B,S]P=0\)，所有早阶的非线性修正均需要另外的正阶系数。

于是以 \(\widetilde{\mathcal B}_1,\mathcal B_0\) 表两份快基态块，形式上有
\[
  \widetilde{\mathcal B}_1-\mathcal B_0
       =-\mathcal A_b+O_{\rm form}(h^{N+1}),\qquad
 -\log\widetilde{\mathcal B}_1+\log\mathcal B_0
       =\mathcal A_b+O_{\rm form}(h^{N+1}).
                                                                    \tag{1202}
\]
第一式来自 [WICK (1200)](WICK.md)，奇次幂由 [SERIES (7)](../spatial-shape72/SERIES.md) 消去。第二式只用两份块的常项皆为单位，差始于 \(h^N\)，不需要任意两个系数对易。

再除 \(h\) 后，慢算子的主项为 \(H\)，首次差在 \(h^{N-1}\)。由 [REDUCE §2](../spatial-shape72/REDUCE.md)，其前所有生成元可取完全相同。用共同生成元共轭不会改变这一阶的差，而在差所在阶的新生成元给 \([H,S]_E=0\)，这里左侧指交换子的压缩。故仅需 \([\mathcal A_b]_E\)。在此之前没有用到任何簇内谱差的倒数。

以 [LOCAL §2–3](LOCAL.md) 和 [REDUCE §3](../spatial-shape72/REDUCE.md) 的原空间误差结论将有限表送回真实谱，指数缩放的 \(C_b=O(\operatorname{poly}(L)b^{-1})=o(h)\) 不影响簇隔离。最后撤掉缩放，在负对数上加回精确 \(C_b\)，得到 (1201)。

## 2　各条有序隙与谱簇平均

以 \(E_0\) 表唯一真空能级，令 \(a_0=[\mathcal A_b]_{E_0}\) 为数。分别减去两种动作的真实真空，写 \(G_{s,E,j}=F_{s,E,j}-F_{s,E_0,1}\)，可取全球真空或指定角色的同阶首值。置 \(R_E=[\mathcal A_b]_E-a_0 I_E\)，则
\[
 \begin{split}
  G_{1,E,j}-G_{0,E,j}
   &=\operatorname{eig}_j(D^{[N]}_{0,E}+R_E)
                   -\operatorname{eig}_j(D^{[N]}_{0,E})
                         +O(\epsilon_E+\epsilon_{E_0}),\\
  \frac1{\dim P_E}\sum_j(G_{1,E,j}-G_{0,E,j})
   &=\frac{\operatorname{Tr}R_E}{\dim P_E}
                         +O(\epsilon_E+\epsilon_{E_0}).
 \end{split}                                                       \tag{1203}
\]
这里 \(\dim P_E\) 指秩。每个有序差的主量均介于 \(R_E\) 的最小和最大本征值之间。比较不同的两个正慢簇时，可分别取上下端相减。若只比较同一簇两支，标量部分自动消失。

有序差一般不等于扰动矩阵的有序谱。例如 \(D=h^2\operatorname{diag}(0,1)\)，\(R=h^N\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)\)，\(N>2\)。本征值逐项之差在 \(h^N\) 阶都为零，而扰动有两个相反的非零系数。即使 \(R\) 与 \(D\) 对易，也要按旧分裂固定排列。固定盒时，可把每个较早的共同分裂依次分块，最终在尚未分裂的各块上分别对角化两种第 \(N\) 阶系数。这也是 (1203) 的直接有限维算法。沿盒形变化的序列优先保留 (1203) 的整块矩阵。

[RECT](RECT.md) 给径向响应的真空扣除与符号。[HARMONIC](HARMONIC.md) 给真实忠实表示中发生调和迟延的例子。
