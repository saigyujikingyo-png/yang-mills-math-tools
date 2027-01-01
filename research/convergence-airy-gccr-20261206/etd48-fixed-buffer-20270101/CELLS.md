# CE · 有界之后，如何证明同一个极限

**PROVED-DRAFT / CONDITIONAL。** [TR1](TRACE.md) 只给有界性。[NX2](TESTS.md) 表明即便所有时长的热迹逐一相同，场基底上的交换量仍可能不同。这里给出只依赖同一短圆的可检验充分条件。空间盒固定，k 与 L 均按格步计。

## CE1 · 从同类换片读出平方根核的误差

在 $2b$ 周期圆上，用单份对径联合律构造
$T(x,y)=\sqrt{p(x,y)}=S_b(x,y)/\sqrt{Z_{2b}}$，Hilbert–Schmidt 范数为 1。两端用同一有限可测划分 $C_1,\ldots,C_N$，现场使用规范不变读数。记 $p_{ij}=\int_{C_i\times C_j}p$ 和 $p_i=\sum_jp_{ij}$，忽略零质量类。定义
$R_i=1_{C_i}TT^*1_{C_i}$，则
$$
 \mathrm{Tr}R_i=p_i,\qquad \mathrm{Tr}R_i^2=p_i^2\chi_i.
$$
第二式展开四个 T 就是 [TR2](TRACE.md) 中同类内交换另一端 Y 的亲和。正核可选非负单位首向量 $f_i$，支持于 $C_i$，其根至少为 $p_i\chi_i$。令 $\Pi$ 投影到这些互相正交的向量上，$e=\sum_i p_i(1-\chi_i)$。则

$$
 \|(1-\Pi)T\|_{HS}^2\le e,\qquad \|T-\Pi T\Pi\|_{HS}^2\le 2e.
$$

定义有限矩阵 $H_{ij}=\sqrt{p_{ij}}$ 及其提升 $\widehat H=\sum_{ij}H_{ij} f_i\otimes f_j$。$\Pi T\Pi$ 的系数 $c_{ij}$ 在 0 与 $H_{ij}$ 之间，后者是该块的二范数。故
$$
 \|T-\widehat H\|_{HS}^2=2\sum_{ij}H_{ij}(H_{ij}-c_{ij})
 \le 2\sum_{ij}(H_{ij}^2-c_{ij}^2)\le 4e .
$$

计算 H 不用知道 $f_i$，没有逆 Gram 或最小类质量。参照 [矩阵单位计重数的思路](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/VII/paper.tex#L1206-L1265)，此处的单位来自互斥支撑的条件首向量。多重性误差以丢弃的平方和逐类计，未使用算术结论。

## CE2 · 只用一张表计算任意整倍长圆

取 $k=mb,L=lb$，$1\le m\le l$。以 H 代替一步核，有限标签三片的未归一权为
$$
 (H^m)_{ij}(H^{2(l-m)})_{jh}(H^m)_{hi}.
$$
除以 $\mathrm{Tr}H^{2l}$，在两个独立副本中交换 i，得到 $A(H;m,l)$。中间零次幂照常表示恒等。H 可有负特征值，但各项非负、偶幂迹为正。提升核产生同样标签，给定标签后每个顶点独立按 $f_i^2$ 发射，交换后这些因子相消。对径重合顶点只算一次。

对 $2l$ 个顶点的未归一闭路密度逐因子相减，取绝对值，各项逐点绝对核乘积的积分由 HS 范数乘积控制（先合成再 Cauchy）。总 $L^1$ 差至多 $4l\sqrt e$。真质量
$$
 z=\mathrm{Tr}T^{2l}\ge(\mathrm{Tr}T^4)^{l-1}=A_{b,b}^{l-1}
$$
来自以特征值平方为概率的 Jensen。归一后单份总变差 $v\le\min(1,4l\sqrt e/z)$，投影不增，两份至多 $2v$。由 $\|\sqrt P-\sqrt Q\|_2^2\le2\,\mathrm{TV}(P,Q)$ 和对合保范，

$$
 \boxed{|A_{k,L}-A(H;m,l)|\le\min(1,4\sqrt v).}
$$

**收敛判据。** 对每个分辨率 j，有限标签数固定，随格距加细各 $p_{ih}^{(j)}$ 收敛，且 $\lim_{j\to\infty}\limsup_{a\to0}e_{a,j}=0$。先选一个固定 j 使 $e<1/2$，由 TR2 得 $A_{b,b}\ge1/(4N_j)$，这一下端对以后所有 j 都有效。再提高分辨率使上式误差任意小。固定 j 的有限矩阵表达连续，其分母由 $\sum\lambda_i(H)^2=1$ 和有限维数保证。故真实 A 满足 Cauchy 判据且由 TR1 严格离零，F 趋于唯一有限值。若要求 $W$，同一构造也适用（两份 TV 控制最小值积分）。此处收敛的是全量换片，单独有限观测量的弱收敛不够。

## CE3 · 自适应的有限描述与固定读数之间的距离

若 $r<b$，$Z_{2r}\le B$，将归一一步根 $s_i$ 递减排列，则 $s_{R+1}^{2r}\le B/R$，故
$$
 \sum_{i>R}\lambda_i(T)^2\le B(B/R)^{b/r-1}=:\epsilon_R .
$$
按 $p_X(x)$ 抽取单位行 $u_x=T(x,\cdot)/\sqrt{p_X(x)}$。投影到首 R 个右奇异向量，平均平方误差至多 $\epsilon_R$。取 R 维单位球的 $\delta$ 网，按最近网点分类，类数至多 $(1+2/\delta)^R$（极大分离集的半径 $\delta/2$ 球互不相交）。全行到所选网点的平均平方误差至多 $\epsilon_R+\delta^2$。同类内独立抽取两行，
$\chi_i=\mathbb E_i\langle u_x,u_{x'}\rangle^2$，故
$$
 e\le\sum_i p_i\mathbb E_i\|u_x-u_{x'}\|^2\le2(\epsilon_R+\delta^2).
$$
最后一步用类均值最小化均方误差。反向，CE1 已给尾和 $\sum_{i>N}\lambda_i(T)^2\le e$，由秩 N 最佳投影即得。

这保证在 $b/r$ 一致大于 1 时存在可自适应的少数类。类可能随格距变化，数目也可能极大。有限表沿子列可对角抽取，不能因此断言同一套物理观测的全序列收敛。与 [Schatten 条件下的圈密度分割逼近，定理 7.1](https://arxiv.org/pdf/2206.04493#page=60) 对照，此处直接在平方根核上操作，避免用割范数去代替亲和距离。

## CE4 · 处理取整及两外片合并的端点

先设在所需每个更短的固定正物理长度上 $Z_{2r}$ 一致有界。若 $q\ge p>r$，由 $\sup_{x\ge0}x e^{-x}=1/\mathrm e$ 逐根估计，
$$
 \|S_q-S_p\|_{HS}\le \frac{q-p}{\mathrm e(p-r)}\sqrt{Z_{2r}} .
$$
在三个弧长 $(k,2L-2k,k)$ 的物理长度均离零时，逐因子相减如 CE2，其余两项的 HS 范数有界，未归一质量至少 1。因此物理长度的小误差给单份 TV 的一致连续模。对径两片亦同。

若 $h=L-k$ 很小，第三弧不能用上述范数。改用 TR1 的真空概率与 Markov 密度 $D_j$。三片未归一权 $D_k(v,x)D_{2h}(x,y)D_k(v,y)$ 中，把末因子换为 $D_k(v,x)$，即从对径片 x 附送一个与 v 条件独立的 y。交换亲和恰为 $A_{k,k}$。在 $d\mu^3 D_{2h}(x,y)$ 下 Cauchy 得未归一 $L^1$ 差
$$
 \le \sqrt{2 Z_{2k}(Z_{2k}-Z_{2k+2h})}.
$$
交叉项来自半群合成。由上式的 HS 连续性，此差随 $ha\to0$ 一致趋零。真实归一质量至少 1，故 TV 也趋零。结合 TR1 离零界，在 $0<d_0\le ka\le La\le\tau_0$ 上 F 等度连续（格点间比较）。所以只要 CE2 在一族稠密的整倍物理时钟上成立，任意取整与非有理比的极限也唯一。此处先在同一格比较，再取网格点极限，无须跨格直接比较密度。
