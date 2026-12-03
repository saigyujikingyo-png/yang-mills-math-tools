# 正厚度的两侧命中也可用整个位置矩阵

采用[独立探索稿](../corner-team/seed11-explore.md)中实物理半宽 \(\ell\) 的双侧正读数。先在有限格作插值，格点非整除时用该稿补余段后的有效半宽。以下给出如何保留[锐常数](SHARP.md)。关键是给小本征方向加上严格正的余量，不能直接除以平移 Gram 的最小本征值。

令 \(F_j\) 为同一带权源的 K 个位置，\(D\) 为无标记反射范数平方，\(G\) 为它们按 D 归一的 Gram。对正臂带内同一组标记 \(g_i\)，逐构型 \(\sum_i|g_i|^2\le1\)。定义
\[
 (H_i)_{jk}=E[\Theta(g_iF_j)(g_i F_k)]/D,\qquad H=\sum_i H_i .
\]
保留标签求和，标记可逐标签选取。每个 \(H_i\ge0\) 由反射正性。双侧命中率为 \(\alpha_i=(H_i)_{ii}\)，它和整带上任意有符号事件的实部试验分别处理。由该稿的短带插值法，任取 \(\sum c_jF_j\)，在相同四读数条件下有
\[
    c^*Hc\le(c^*Gc)^{1-\theta}(M_*\,\|c\|_1^2/D)^\theta .           \tag{27}
\]
这里 \(\theta=\ell'/r\)，可删臂 \(r=T/2-O(1)\)，\(\ell'\to\ell\) 在扩盒后成立。\(M_*\) 是单源移到近端后的四读数范数平方上端。对平移和的四阶 Schatten 范数先用三角不等式，再将各标签平方加权求和，故无须另外假设所有混合四点读数具有相同的逐项符号。按探索稿对源加权或让截断表缓慢增长，可令 \(\log^+M_*=o(T)\)。还用到 \(-\log D=T(\Delta+o(1))\)，由固定窗的非消失质量及总权上端给出。以上条件若只对某个源方向成立，不能为其他方向调用 (27)。

取 \(\delta=T^{-2}\)。由 \(\|c\|_1^2\le K\|c\|^2\)，
\[
 H\le B(G+\delta I),\qquad B=\max(1,KM_*/(\delta D))^\theta.
\]
因为 \(c^*(G+\delta I)c\) 同时上控 \(c^*Gc\) 和 \(\delta\|c\|^2\)。先过固定 q 的原极限，\(K=O_b(\sqrt T)\) 后有 \(\limsup B\le e^{2\ell\Delta}\)。令 \(A_i=B^{-1}(G+\delta I)^{-1/2}H_i(G+\delta I)^{-1/2}\)，它们的和至多 I。对列 \((G+\delta I)^{1/2} e_i\) 应用[式 (2)](PACKING.md)的迹范数证明（无需列归一）得
\[
    \sqrt{\min_i\alpha_i}\le
           \sqrt B\left(\operatorname{tr}\sqrt G/K+\sqrt\delta\right).
\]
一切在固定有限 K 上做，因而允许取原迭代上极限，标记本身不需要收敛。最后由 \(\delta/\epsilon\to0\)，
\[
 \limsup_q\frac{\min_i\alpha_i}{\epsilon}
      \le e^{2\ell\Delta}(\operatorname{tr}\sqrt{\mathcal G_b}/b)^2 .
\]
固定有限 b 超过 \(1/b\) 就排除了零隙。若无界 b 序列上有左端至少 c，便有
\[
              2\Delta e^{4\ell\Delta}\ge\pi c^2 .                   \tag{28}
\]
左端严格递增，故得到唯一数值下端。正厚度的代价一般不能省。这里没有给任意厚度上的带测度预设逐点非负性。
