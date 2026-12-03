# 同一个普通圆上的概率序号检验

取原立方 \(P=Na\)，固定空间、格距与裸耦合。以真空归一、含 Gauss 投影的转移记作 \(T^u=e^{-uH}\)，上标用物理长度。将原完整热圆 \(\gamma=T^P/\operatorname{Tr}T^P\) 的正本征值按非增序计重数，记为 \(p_i\)，从 1 起编。有限秩时不足补零。\(p_i/p_l=e^{P(E_l-E_i)}\)。每个 P 先细化，再按原提取扩盒。以下“小量”均按此顺序。

## 1　主判据

给定物理 \(E>0\)，\(Q=e^{PE}\)，整数 \(M\ge2\)。定义
\[
 \epsilon_{M,E}=\sum_{i:p_i>0}p_i\,{\bf1}\{Qp_{Mi}\ge p_i\}.
 \tag{1}
\]
这是按热权抽取序号 i 后，从 i 到 Mi 的能量差不超过 E 的概率。在简并空间换基或分配等值坐标不会改变 (1)。若存在 \(M\le P^{b+o(1)}\)，b 固定有限，且 \(\epsilon_{M,E}=o(1)\)，则对任一整数 \(j\ge1,\ 2j+1>b\)，原构造的全体支撑相满足
\[
                \boxed{\Delta\ \ge E/k_j,\qquad
                   k_j=4^{(j-1)(j+2)/2}.}                            \tag{2}
\]
允许其中一个参数选得很大，另一个很小。M 可以随格距改变，增长上端必须在原两次极限有效。判据只读一个时间长度，无需上控全部热态数或将能量局限在同一小窗。

### 证明

[重叠窗证明](../corner-team/seed7-explore.md)第 1 节取宽 \(2\eta\)、间隔 \(\eta=(\log P)^2/P\) 的能窗。双弧上的外端矩阵元只需求和它们落入同一窗的 Hilbert–Schmidt 平方。近对全覆盖，每对重数至多二。过零差分始终用固定边界半圆。远对令两条等长外弧反向各移 \(P/4\)，依指数权取得任意幂的小量。这替换了[实轴放大](../real-crossing/AMPLIFY.md)式 (1) 所在的唯一一步，即式 (4) 的双弧总导数估计。其余每次反射、Schatten 插值及剥离均使用已经去掉全部投影的正矩。因此对第 j 级的任一合格布局、最终自伴核 A，短弧 s 上 \(K_A(s)\le P^{-\alpha+o(1)}\)，其中 \(b<\alpha<2j+1\)。对于固定物理时间 \(\tau>0\)，对数凸性从 s 与 \(P/4\) 的固定粗界还给 \(K_A(\tau)\le P^{-\alpha+o(1)}\)。这里 \((\tau-s)/(P/4-s)=O(1/P)\)。短弧、几何和各阶次的选择与上轮相同。

按[原谱传递](../real-crossing/SPECTRUM.md)式 (11) 的同一宽度与权，直接取 \(s=\tau\) 来读对角项，
\[
 \nu_\tau(i,l)=\sqrt{p_i}\,R_{i,ll}(\tau),\qquad
 R_{i,ll}\ge0,\qquad
 \sum_l\left(\sum_i R_{i,ll}\right)^2\le K_A(\tau).
\]
这里 s 是读数参数，已从求导时的小短弧移到 \(\tau\)。坏入端只花 \(C_\tau\sqrt{\epsilon_{M,E}}\)，用两侧各加 \(\tau/8\) 空弧后的原格四词 Cauchy。好入端且 \(E_l-E_i\le E\) 时必有 \(l<Mi\)。于是 \(p_i\le p_{\lceil l/M\rceil}\)，按列求和再用 Cauchy 得
\[
 \nu_\tau\{E_l-E_i\le E\}\le
          C_\tau\sqrt{\epsilon_{M,E}}+\sqrt{M K_A(\tau)}.              \tag{3}
\]
用的是 \(\sum_l p_{\lceil l/M\rceil}=M\)。未假定输入行有共同能量中心。再按原谱传递第 2–4 节，去导数只在紧正带上进行，复合阶段由最左叶的空间聚类消除零原子，宏标签数最后增大，逐层开根。第一阶段保留真空。由[原分级等时词的稠密性](../corner-team/seed5-jets.md)及混合测度的满支撑和连续性得到 (2)。

### 和早先条件有何关系

对入端集合 J 令
\[
 r_l=\sup_{i\in J,\ p_i\le Qp_l}p_i,\qquad \mathcal R_J=\sum_l r_l
\]
（空集取零）。这是[端片计数](../face-library/TRANSFER.md)里的最小覆盖费用。取 (1) 好集合即有 \(\mathcal R_J\le M\)。反之任取 J，若 \(i\in J\) 且触发 (1)，就有 \(r_{Mi}\ge p_i\)。序列 r 非增，所以
\[
      \epsilon_{M,E}\le p(J^c)+\sum_i r_{Mi}
                        \le p(J^c)+\mathcal R_J/M .                   \tag{4}
\]
把 M 放大一个任意缓慢发散的因子即可。故在允许任意固定多项式时两项输入等价，(1) 消去了搜索集合和压缩子空间的量词。若换用上轮 \(X_t\le P^{b_0+o(1)}\) 及 \(t\sim C\log P\)，可取 \(J=\{p_i/\gamma_t(i)\le P^{b_0+\delta}\}\)，则 \(\mathcal R_J\le P^{b_0+\delta}e^{tE}\)。这也由 (3) 恢复上轮阈值。

反向，若某支撑相在 \((0,E/k_j)\) 有正谱，则沿同一提取对 \(M\le P^{b+o(1)}, b<2j+1\)，(1) 的质量不能沿共同子列趋零。任意无隙支撑相会迫使每个固定 E、每个固定多项式的坏端概率有正下极限。此下极限允许依赖 E 和增长幂。坏端概率大本身不证明无隙，未与局域源耦合的旁观态也会改变排序。

## 2　固定次数的精度损失

为避免谱阈值是否正好取等，令
\[
 B_{M,E}=\sum_i\min(p_i,Qp_{Mi}),\qquad
 N(t)=\#\{p_i\ge t\},\qquad
 L_{M,E}=\int_0^\infty\min(N(t),N(t/Q)/M)\,dt .
\]
有
\[
 \epsilon_{M,E}\le B_{M,E}\le L_{M,E}\le B_{K,E}+(K-1)/M,\qquad
 B_{M,E}\le\epsilon_{M,E'}+e^{-P(E'-E)}\quad(E'>E).                  \tag{5}
\]
末个上端取任意整数 \(1\le K\le M/2\)。对 \(B_{K,E}\) 分层，第二个数是 \(\lfloor N(t/Q)/K\rfloor\)。写 \(n=N(t/Q)\)。当 \(n\ge K\)，有 \(\lfloor n/K\rfloor\ge n/(2K)\ge n/M\)。当 \(n<K\) 时只花 \((K-1)/M\)，并且只影响 \(0<t\le p_1\le1\)。第二式按 \(E'\) 的好坏集合拆分。若序号判据原来用 K，则新 M 取 K 乘缓慢发散的因子。不能写成 \(L_{M,E}\le B_{M,E}+1/M\)。最小审计例 \(p=(2/3,1/3),Q=2,M=3\) 给 L 为 4/9 而 B 为 0，已在程序保留。下一页给不用真谱的[空间片估计](DICTIONARY.md)。
