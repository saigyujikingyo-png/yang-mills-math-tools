# 立方盒原环分离两个不可约分量

本页使用 [第 71 轮谱及原圈读数](../spatial-well71/README.md)、[第 72 轮首簇投影](../small-numeric72/OVERLAP.md) 和 [本轮三阶分离](../spatial-anisotropy73/SPLIT.md)。基本 \(SU(2)\)，空间周期均为 \(L\ge4\)，取 \(L=\beta^{o(1)}\)，\(\kappa=(\beta L^3)^{-1/3}\)。用原 Gauss 转移 \(T_\beta\)，只比较中心中性扇区，\(S_\beta=T_\beta/\lambda_{0,1}\)，真空为 \(\Omega\)。

## 1　同一基点的有限条环

在原点取正方向整轴 holonomy \(H_i\)。按循环 \((i,j,k)\) 记
\[
 \begin{split}
 Z_i(\sigma,\rho)&=[H_j^\sigma,H_k^\rho]_{\rm gr},\qquad
              a=L^2\kappa^2,\qquad \mathscr L(Z)=(Z-Z^{-1})/2,\\
 R_i&=\bigl(1-\operatorname{Tr}Z_i(+,+)/2\bigr)/a^2,\\
 b_i&=(4a)^{-1}\sum_{\sigma,\rho=\pm1}\sigma\rho\,
                        \mathscr L(Z_i(\sigma,\rho)).
 \end{split}                                                        \tag{L1}
\]
三项都严格中心中性。\(b_i\) 本身随基点规变换作伴随变换，只取点积作读数。取实对称无迹 \(W\)，定义线性的实标量源
\[
 F_W=2\sum_i W_{ii}R_i+
                 \sum_{i\ne l} W_{il}\, b_i\cdot b_l .                \tag{L2}
\]
由于 \(\mathscr L(U)\cdot\mathscr L(V)
=(\operatorname{Tr}(UV^{-1})-\operatorname{Tr}(UV))/4\)，(L2) 只需固定有限条同伦平凡原环的实半迹组合。

立方有符号置换矩阵 \(P e_i=\epsilon_i e_{\pi i}\) 作用在配置上，\(H_{\pi i}(PU)=H_i(U)^{\epsilon_i}\)。反向交换子的任一生成元只使交换子成为原逆元的一个共轭，故实半迹不变。交换两个生成元则整个交换子取逆。于是
\[
 R_{\pi i}(PU)=R_i(U),\qquad b_{\pi i}(PU)=(\det P)\epsilon_i\, b_i(U),
 \qquad F_W(PU)=F_{P^{\mathsf T} W P}(U).
\]
这在有限格上精确成立。特别地，选两份 Frobenius 单位系数
\[
 W_E=\operatorname{diag}(1,-1,0)/\sqrt2,\qquad
 W_T=(e_1e_2^{\mathsf T}+e_2e_1^{\mathsf T})/\sqrt2 ,
 \qquad F_E=\sqrt2(R_1-R_2),\qquad F_T=\sqrt2\, b_1\cdot b_2 .           \tag{L3}
\]
对角无迹平面是 \(E^+\)，非对角三维空间是 \(T_2^+\)。前者由置换作用不可约，后者先由坐标反向分离三条字符线再由置换合并。真空在全群作用下不变，所以两类源的真空均值严格为零。

## 2　谱簇和真实格时相关

在 [READOUT (34)–(36)](../spatial-well71/READOUT.md) 中取有向绕圈。中心归一的绕圈一阶差商在取逆时趋于原极限的相反数，因此对每个固定高矩，
\(\mathscr L(Z_i(\sigma,\rho))/a\to\sigma\rho[x_j,x_k]\)。有限和给 \(b_i\to B_i=[x_j,x_k]\)，乘积和矩阵元由同一读数结论通过。再用 [OVERLAP (30)](../small-numeric72/OVERLAP.md) 的 \(R_i\) 极限，得到
\[
 F_W\longrightarrow\sum_{il}W_{il} B_i\cdot B_l .
\]
两类单位源在慢问题上有相同的总范数与第一激发投影范数。将 \(F_W\Omega\) 投到原格首个五维簇的映射，最小奇异值趋于 [OVERLAP (29)](../small-numeric72/OVERLAP.md) 的 \(2^{2/3}M>0\)，这由五维极化和完整簇投影收敛给出。故充分大 \(\beta\) 时它是立方群的等变同构。簇上的原转移恰有一个二维 \(E^+\) 标量块和一个三维 \(T_2^+\) 标量块。

令 \(\delta_E,\delta_T\) 为两块相对真空的负对数。由 [三阶系数](../spatial-anisotropy73/SPLIT.md) 和 [符号证书](VIRIAL.md)，其余三阶项在五维簇中为共同标量。因此
\[
 \delta_T-\delta_E=\kappa^3(c+o(1)),\qquad
 c=\mathcal A_T-\mathcal A_E\in(1.100327,1.100337).                    \tag{L4}
\]
正号和重数把原格两块按顺序识别为第 1、2 项及第 3、4、5 项。这里从真空 0 开始编号。下一态相对任一块的负对数差至少为 \(\kappa/2\)（充分大 \(\beta\)），因为 [第 72 轮谱表](../small-numeric72/README.md) 的
\(2^{2/3}(6.3863457-6.0144991608)>1/2\)。

对任一源 \(O\) 用
\(f_O=(O-\langle O\rangle_\Omega)\Omega/\|(O-\langle O\rangle_\Omega)\Omega\|\)，
\(C_O(n)=\langle f_O,S_\beta^n f_O\rangle\)。
写 \(p_O\) 为该向量在首五维簇上的平方权。[OVERLAP (31)](../small-numeric72/OVERLAP.md) 的计算给
\[
 p_{F_E},p_{F_T}\longrightarrow \theta\in(0.270,0.271),\qquad
 p_{R_i}\longrightarrow \theta_R\in(0.142,0.144).
\]
单个 \(R_i\) 只能落在平凡型和 \(E^+\) 型，其在首簇内的投影全在 \(E^+\)。由非负转移，记 \(j=E\) 对应 \(O=F_E,R_i\)，\(j=T\) 对应 \(O=F_T\)，有
\[
 0\le e^{n\delta_j}C_O(n)-p_O\le (1-p_O)e^{-n\kappa/2}
                        \qquad(n=0,1,\ldots).                       \tag{L5}
\]
所以**单条** \(\operatorname{Tr}Z_i(+,+)/2\) 的去真空归一相关同时满足
\(0.142 e^{-n\delta_E}\le C_{R_i}(n)\le e^{-n\delta_E}\)。
这一步利用了精确立方对称和 (L4)，不能直接搬到任意长宽比。

## 3　两轴型的相关比

对 (L3) 两个归一相关，有比单独下端更精细的陈述
\[
 \sup_{n\in\mathbb Z_{\ge0}}
 \big|\log(C_{F_E}(n)/C_{F_T}(n))-n(\delta_T-\delta_E)\big|
                 \longrightarrow 0 .                               \tag{L6}
\]
对任一反向序列，先取子列使 \(n\kappa\to t\in[0,\infty]\)。当 \(t=\infty\)，(L5) 与两个 \(p\) 的同极限即给结论。当 \(t<\infty\)，用 [READOUT (39)](../spatial-well71/READOUT.md) 以及 (L1) 的同一高矩收敛。两个归一相关趋于同一严格正值，因为慢热流在五维源参数上给出旋转不变的二次型，且两个 \(W\) 等范数。(L4) 给 \(n(\delta_T-\delta_E)\to0\)。故不存在反向序列。

特别地，若 \(n\kappa^3\to\tau\in[0,\infty)\)，则
\[
 C_{F_E}(n)/C_{F_T}(n)\longrightarrow e^{c\tau}.                       \tag{L7}
\]
若 \(n\kappa^3\to\infty\)，则对数比除以 \(n\kappa^3\) 趋于 \(c\)。在此长时尺度，单个相关可以极小。(L6) 保留实际格点指数，没有假定 (L4) 的余项乘任意 \(n\) 都趋零。原圈的支撑仍占整轴，不能据此推出固定物理支撑局域源的同类结论。

(L6) 也能读取下一阶。固定立方 \(L\)，若已求出
\(\delta_T-\delta_E=\kappa^3 c+\kappa^4 c_4(L)+o_L(\kappa^4)\)，
则沿 \(n\kappa^4\to t<\infty\) 有
\[
 \log(C_{F_E}(n)/C_{F_T}(n))-n\kappa^3 c
                      \longrightarrow t\,c_4(L).                    \tag{L8}
\]
这里必须减去精确的 \(c\)，一个固定精度的中点无法承受发散的 \(n\kappa^3\)。[FOURTH](FOURTH.md) 只计算四阶拆分所需的一项列矩差。
