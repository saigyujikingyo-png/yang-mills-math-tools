# 切开一个空间块时，Gauss 定律如何影响热纯度测量

在基本表示的四维各向同性 \(SU(2)\) 周期 Wilson 格上，记 \(T\) 为带全部 Gauss 投影的对称正转移，\(n\) 为偶数时间周期，\(\rho=T^n/Z_n\)。把两份格点在两个相距 \(n/2\) 的切片上重新接线。近片只交换空间链接集 \(D\)，远片交换任意集 \(F\)。设 \(K=T^{n/2}\otimes T^{n/2}\)，\(S_D,S_F\) 是原链接张量积 Hilbert 空间上的两复制局部交换，定义
\[
 W(D,F)=\frac{\operatorname{Tr}(K S_D K S_F)}{Z_n^2}.
\]
每个分子都是两个正 Wilson 半圆核的 Haar 积分，只需按所选链接交换接缝处的变量。\(0<W(D,F)\le1\)，上界来自 Hilbert–Schmidt Cauchy–Schwarz。全片链接记为 \(E\)，则 \(W(\varnothing,\varnothing)=W(E,E)=1\)，\(W(E,\varnothing)=W(\varnothing,E)=u_n=Z_{2n}/Z_n^2\)。问题是部分交换能否在物理块上把 \(1-u_n\) 分解成有动力学意义的局部量。[Wilson 连续极限使用的原格](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L17-L29) · [两个相对切片的热纯度](opposite_slice_purity.md)

**在原格上可证一个空间边界估计。** 称 \((v,p)\) 为切口的一个角，其中 \(p\) 是空间基本面，经过顶点 \(v\) 的两条面边恰有一条在 \(D\) 内。在切口上选 \(k\) 个这样的角，要求各选中顶点的空间图距离彼此至少为三。因此一张面至多含其中一个顶点。对每个坐标周期至少为 \(\beta^{1/20}\) 的格以及充分大的 \(\beta\)，有同一个常数 \(C\) 使
\[
       W(D,F)\ \le\big[C/\beta\big]^k
       \qquad\text{对任意远片重接 }F.                              \tag{1}
\]
特别地，取 \(F=\varnothing\) 得 \(\operatorname{Tr}\rho_D^2=W(D,\varnothing)\)，其中 \(\rho_D\) 为原链接空间上的约化密度矩阵。其二阶 Rényi 熵至少为 \(k(\log\beta-\log C)\)。固定空间先令 \(n\to\infty\)，同一界适用于有限空间真空。固定物理边长 \(\ell\) 的立方块若按起点分配正向边，在一张平直侧面的内部每隔四个格点选一个角便有 \(k\ge c(\ell/a)^2\)（块及其外部足够大）。这给该切口上随格距发散的定量下界。[四维 \(SU(2)\) 复制切口的格点研究](https://arxiv.org/abs/0802.4247)

## 一张被切开的面迫使边界表示分散

最高权 \(j=0,1,\ldots\) 的维数为 \(d_j=j+1\)。只把 \(D\) 中以 \(v\) 为端点的边按 \(g_v\in SU(2)\) 作规范变换。记它的 \(j\) 表示投影为 \(P_{v,j}\)，这是部分规范生成元平方的谱投影。它与该点完整 Gauss 变换对易。记 \(P_{\mathbf j}=\prod_iP_{v_i,j_i}\)，\(p_{\mathbf j}=\operatorname{Tr}\rho P_{\mathbf j}\)。对上述角有
\[
             p_{\mathbf j}
              \ \le (C_0\beta^{-3/2})^k\prod_{i=1}^k d_{j_i}^{\,2}.
                                                                         \tag{2}
\]
单个角因此满足 \(\Pr_\rho(j+1\le B)\le C_0 B^3\beta^{-3/2}\)（调整绝对常数）。特别是任何 \(B=o(\sqrt\beta)\) 留下的概率趋零。这里的 \(j\) 标记一个边界顶点上部分链接的总表示。

写 \(s_p=1-\operatorname{ReTr}U_p/2\)，取 \(c=1/6\)。由于只涉及三种空间取向，[多面联合指数矩 (4)](plaquette_spreading.md) 给
\[
   \operatorname{Tr}(\rho\, e^{c\beta\sum_i s_{p_i}})\le C_1^k.
\]
这是原 \(n\) 周期 Wilson 律在同一片上的矩，适用于任意这样的面集，常数独立于 \(k\) 和体积。令 \(B_0=\exp(c\beta\sum_i s_{p_i}/2)\)。在原链接的积 Haar 空间，对上述 \(k\) 个部分规范作用取轨道坐标。每个顶点选它在 \(D\) 内的一条面边作坐标，其他边作相应 Haar 换元。这些作用互不干扰，沿轨道的积分为 \(k\) 个独立归一 Haar。每个 \(s_{p_i}\) 在自己的坐标上形如 \(1-\operatorname{ReTr}(g_i V_i)/2\)，也可含 \(g_i^{-1}\)，其中 \(V_i\) 在该轨道纤维上固定。这利用了面在该顶点只含一条被转动的边。

给定其他坐标，\(P_{\mathbf j}\) 在轨道上是 Peter–Weyl 投影，其积分核在对角线的值为 \(\prod_i d_{j_i}^2\)。正算子 \(P_{\mathbf j}B_0^{-2}P_{\mathbf j}\) 的纤维范数不超过该纤维的迹。每个 Haar 积分均等于
\[
 h(c\beta)=\int_{SU(2)}e^{-c\beta(1-\operatorname{ReTr}g/2)}\,dg
     =2 e^{-c\beta}I_1(c\beta)/(c\beta) \le C_2\beta^{-3/2}.
\]
末个幂次也可直接对类角密度 \(2\sin^2\theta/\pi\) 积分得到。因此
\[
 p_{\mathbf j}=\|P_{\mathbf j}B_0^{-1}B_0\rho^{1/2}\|_{\rm HS}^2
 \le h(c\beta)^k\!\prod_i d_{j_i}^2\ \operatorname{Tr}(\rho B_0^2).
\]
这证明 (2)。\(\rho\) 可在完整积空间上按 Gauss 投影延拓为零，乘法与轨道投影的顺序如上，无需假设它们彼此对易。对于取向相同的 \(k\) 张面，可单独选 \(c=1/4\)。用四维单位格点能量的渐近式，(2) 中的 \(C_0\) 可取 \(\sqrt{2/\pi}\,8(4/3)^{9/2}+o(1)\)，误差对各周期一致。另一个方向，对一条空间边，端面核的复平移给出 \(j\gg\sqrt\beta\) 的一致上尾。[单边电表示的尾与物理能量截止](physical_spin_cutoff.md)

## 两份场重接时的表示匹配

两份场的 Gauss 投影都记入 \(\mathcal P\)，令 \(C_D=\mathcal P S_D\mathcal P\)。在所有切口顶点，将 \(D\) 一侧和补集一侧分别按边界规范群分解为表示空间和重数空间。每个物理分量将一侧的 \(V_j\) 与另一侧的 \(V_j^*\) 缩并为归一 singlet。交换 \(D\) 后再分别投影，两个副本在每个边界顶点的表示必须相同。在共同标签 \(\mathbf l\) 上，\(C_D\) 等于 \(D\) 一侧重数空间的交换乘以 \(\prod_{v\in\partial D}d_{l_v}^{-1}\)。这一系数就是交换两个归一 singlet 各自一侧的重叠，可由 \(d^{-1/2}\sum_{m=1}^d e_m\otimes e_m^*\) 直接求出。因而 \(C_D^2\) 是匹配标签投影的加权和。[Donnelly 的边界表示与重数分解](https://arxiv.org/abs/1109.0036)

对 (1) 只保留所选 \(k\) 点的匹配条件，丢去其余点的小于等于 1 的因子。两份场在 \(K^2/Z_n^2=\rho\otimes\rho\) 下独立，故
\[
 \frac{\|C_D K\|_{\rm HS}^2}{Z_n^2}
 =\operatorname{Tr}[(\rho\otimes\rho)C_D^2]
 \le \sum_{\mathbf j}\frac{p_{\mathbf j}^2}{\prod_i d_{j_i}^2}
 \le(C_0\beta^{-3/2})^k\sum_{\mathbf j}p_{\mathbf j}.
\]
最后的和为 1。用 \(\|K C_F\|_{\rm HS}\le Z_n\) 对两个插入作 Cauchy–Schwarz，已得 \([C\beta^{-3/4}]^k\)。进一步，\(C_D\) 自伴，分解成正负两部给 \(\|K C_D K\|_1\le\operatorname{Tr}(K|C_D|K)\)。在该平均中逐个标签取迹得到
\[
 W(D,F)\le \sum_{\mathbf j}p_{\mathbf j}^2/\!\prod_i d_{j_i}
          \le (C_0\beta^{-3/2})^k\,\mathbb E_\rho\prod_i d_{j_i}.
\]
对每个所选部分规范作用同时沿一条单位轴虚移 \(iy\)。在 \(T^{n/2}\) 的初片，有两个该点被转动的面边时群元在面词中相消，有一个时该项沿群轨道为线性四元数坐标。每点最多触及十二个半权空间面和六个整权时间面，各面至多涉及一个所选顶点。由端面核的模长估计和 Hilbert–Schmidt 积分，
\[
 \operatorname{Tr}\rho\,e^{2y\sum_i L_i}\le e^{24k\beta(\cosh y-1)} .
\]
完整 Gauss 变换可以在各点分别转动这些轴。在任一共同表示 \(\mathbf j\) 内，平均后的指数特征标是 \(\prod_i\left[d_{j_i}^{-1}\sum_{m_i\in\{-j_i,-j_i+2,\ldots,j_i\}}e^{2ym_i}\right]\)。单点至少四分之一的权满足 \(m_i\ge j_i/2\)。当 \(0<y\le1\)，每个因子至少为 \(e^{y j_i}/4\ge y d_{j_i}/4\)。取 \(y=\beta^{-1/2}\)，即得 \(\mathbb E_\rho\prod_i d_{j_i}\le(C_3\sqrt\beta)^k\)，从而证明 (1)。[复平移的单边证明](physical_spin_cutoff.md#端面群变量的复平移)

## 在两个物理时间切片随机交换整块

把空间切成 \(J\) 个固定物理大小的块。在第一张片上以概率 \(p\) 独立决定是否交换每一块，在第二张片上用概率 \(q\)。随机性是配分函数的先验权，取期望得到
\[
 z(p,q)=\mathbb E_{D,F}^{p,q} W(D,F).
\]
这是真实局部接线的正积分。令 \(p=(1+e^{-x})^{-1},\,q=(1+e^{-y})^{-1}\)。在联合归一律下用 \(N_D,N_F\) 表示交换块数，有 \(\partial_{xy}\log z=\operatorname{Cov}_{x,y}(N_D,N_F)\)。四个角相减给
\[
  \int_{\mathbb R^2}\operatorname{Cov}_{x,y}(N_D,N_F)\,dx\,dy
       =2 S_2(n), \qquad S_2(n)=-\log u_n.                          \tag{3}
\]
在有限格先取有限正方形，再令边长趋于无穷。此构造与随机扩张复制切口的算法相关。[D’Emidio 的可变复制接线](https://arxiv.org/abs/1904.05918)

甚至只需 \(|x|,|y|\le R=\log(4J+3)\)。记该方形积分为 \(I_R\)，\(z_0=1-2/(4J+4)\)。每个块的交换是自伴对合，各块交换相互对易。以 \(p_0=1/(4J+4)\) 平均的接线算子 \(D_0=\prod_i[(1-p_0)I+p_0S_i]\) 满足 \(z_0^J I\le D_0\le I\)，并与全交换 \(S_E\) 对易。相反端的接线算子是 \(S_E D_0\)。对全交换的正负子空间分别写 \(A_\pm=\operatorname{Tr}(K D_0 K D_0 P_\pm)\)。在 \(D_0\) 的谱基内逐项比较平方矩阵元，得 \(z_0^{2J}\operatorname{Tr}K^2P_\pm\le A_\pm\le\operatorname{Tr}K^2P_\pm\)。又 \(e^{-I_R/2}=(A_+-A_-)/(A_++A_-)\)，\(z_0^{2J}\ge e^{-1}\)。从而
\[
        e^{-1}(1-u_n)\le 1-e^{-I_R/2}\le e(1-u_n).
\]
参数范围完全独立于格距。

然而在原四维轨迹上，(1) 确定了这项测量的极限形式。普通立方块铺砌中，每个非空真子集均切过基本面。设每种真子集至少容得 \(k_*\) 个彼此分离的角，\(k_*\ge1\)。以 \(A_p=(1-p)^J,\ B_p=p^J\) 记两种全片接线的先验概率。由于每项 \(W\ge0\)，有一致的双边估计
\[
 0\le z(p,q)-A_p A_q-B_pB_q-u_n(A_pB_q+B_pA_q)
     \le [C/\beta]^{k_*}.                                              \tag{4}
\]
两个切片中只要一个是部分交换就能用 (1)，一个也没切开的四种取值由全交换对称性给出。固定 \(P,J\) 先去格距时，局部接线的全部贡献因此消失。式 (3) 的剩余信号只读取整片规范不变态的热纯度。单个块的交换信号即使非常小，也可以全由界面表示匹配解释。相对切片的**条件分布**仍是另一种测量，它保留真实外部条件，可以先在块内部把细链接积分掉，再比较留下的墙数据。[块内部条件积分与墙数据](block_uv_disclosure.md) · [原有质量下界的充分条件](opposite_slice_purity.md#用对数长度的时间圆启动迭代)

附带程序按 singlet 指标独立核对 \(1/d\) 的压缩因子，在非零磁作用的四边 \(SU(2)\) 环上分别用角色传输、边界标签和两张切片的随机接线复算 (3) 及有限 \(R\) 的双边界。该小图用来验证操作与归一。四维估计 (1) 依赖正文的联合面能矩和规范投影。[复算程序](gauge_swap_boundary.py)
