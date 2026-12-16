# 镜面差和局部标架的线性读数

沿用 [FIELD (1)](FIELD.md)。下面只用普通格的局部积分及站点反射。所有 \(L^p\) 阶数固定。写 \(B_p=\epsilon^{-1}\pi U_p^o\)，\(U_p^o\) 由原面左下角沿坐标树送到根 \(o\)。取根到各点的路为从根出发，依次走固定顺序的坐标轴，负向以逆元计。坐标盒都嵌在同一原环面里。方向取 \(U_{xy}\mapsto g_x U_{xy}g_y^{-1}\)。

每张面有 \(\|U_p-I\|_{L^p}\le C_p\epsilon\)，用[单面矩](../../2026-12-12/variance69/TRANSFER.md)。尺度 \(M\) 盒内，任一条长 \(O(M)\) 的路与另一路相比较，逐一交换坐标步，代价 \(O(M^2)\) 张面，故运输改变 \(O_{L^p}(\epsilon M^2)\)。特别对邻点，树路只须移过一根边，代价 \(O(M)\)。在该树规下每根边离单位元 \(O_{L^p}(\epsilon M)\)，且
\[
                   \|(d B)_q\|_p\le C_p\epsilon M                 \tag{6}
\]
对每个单位三胞成立。这来自有序 Bianchi 积。相对于原起点，送到同一三胞角的共轭每次只改变 \(O(\epsilon M)\) 乘该面弦距。所有二次余项用面矩处理。

## 1　精确旋度的矩

给确定的一形式 \(\eta\)，取每条正边在其起点的左速度，等于
\(\epsilon\eta_e\) 从根送回。若送回的路经过了该边，在这一个方向中绕邻面改路，故分量不读本边，Haar 散度严格为零。记这一导数为 \(D_\eta\)，令 \(Y_\eta=\langle d\eta,B\rangle\)，内积按格点、方向和颜色求和。根坐标下有
\[
 \begin{split}
 \|D_\eta(\beta S)-Y_\eta\|_p
    &\le C_p\epsilon M\|\eta\|_1 ,\\
 \|D_\eta\langle z,B\rangle-\langle z,d\eta\rangle\|_p
    &\le C_p\epsilon M\|\eta\|_\infty\|z\|_1.                     \tag{7}
 \end{split}
\]
第一行逐面用归一实迹的左导数公式。改路与每张面的前缀运输误差由 (6) 前的邻点界支付。第二行直接作用于四边时也有这些误差，以及乘 \(U_p^o-I\) 的误差。求根路径的导数时每个经过位置出现一次与 \(U_p^o-I\) 的交换子，约去 \(\epsilon\) 后费用 \(C_p\epsilon\|\eta\|_\infty\)，总长度 \(O(M)\)。不需给路径导数附加独立性。

对偶整数 \(p\ge2\)，用
\(E Y_\eta^{p-1}D_\eta(\beta S)=(p-1)E Y_\eta^{p-2}D_\eta Y_\eta\)，
再用 Hölder 和二次不等式，得
\[
 \|Y_\eta\|_p\le C_p\big[
  \|d\eta\|_2+
  \sqrt{\epsilon M\|\eta\|_\infty\|d\eta\|_1}
                +\epsilon M\|\eta\|_1\big].                       \tag{8}
\]
中间的 \(\|\cdot\|_2\) 是确定系数的计数范数。复数测试先拆实虚部。

## 2　有限支撑的分解

\(G\) 是四维正格 Laplace 在无限格的基本解，
\(g_M(x)=\chi(x/M)G(x)\)，其中 \(\chi\) 为光滑径向函数，在半径 \(1/2\) 内为一，在半径一外为零。可取 \(0\le\chi\le1\)。令 \(r_M=\delta_0-\Delta g_M\)。[第 103 轮 (27)](../physical-maxwell103/BILINEAR.md) 给
\[
 \begin{split}
 |\nabla^j g_M(x)|&\le C_j(1+|x|)^{-2-j},\\
 \|\nabla^j r_M\|_\infty&\le C_j M^{-4-j},\quad
 \|\nabla^j r_M\|_1\le C_j M^{-j}.
 \end{split}                                                       \tag{9}
\]
任一 \(O(R)\) 盒内确定的二形式 \(z\) 满足
\[
 \langle z,B\rangle
   =Y_\eta+\langle d(g_M*z),d B\rangle+\langle r_M*z,B\rangle ,
                   \quad\eta=d^*(g_M*z).                            \tag{10}
\]
取 \(M=\lceil R^{9/8}\rceil\)，所有出现的根路径都在 \(O(M)\) 盒。由 (9) 及离散 Hodge，
\[
 \|d\eta\|_2\le C\|z\|_2,\quad
 \|\eta\|_\infty\le C\|z\|_1,\quad
 \|d\eta\|_1+\|\eta\|_1+\|d(g_M*z)\|_1\le CM\|z\|_1.
\]
第一条用 \(d d^*/\Delta\) 正交投影及 \(\Delta g_M=\delta_0-r_M\)。因此前两项合计的 \(L^p\) 范数至多
\(C_p(\|z\|_2+\epsilon^{1/2}M\|z\|_1+\epsilon M^2\|z\|_1)\)。
这里 \(\epsilon^{1/2}M\le C R^{-23/8}\)。还需处理 (10) 末项，不能预设原格零频质量足够小。

## 3　不损阶的镜像平滑

对任意固定 \(A\)，\(O(R)\) 盒内单取向的权 \(z\) 若
\[
 \|\nabla_1\cdots\nabla_4 z\|_\infty\le A R^{-8}
\]
且格外取零，则
\[
                 \|\langle z,B\rangle\|_p\le C_p A R^{-2}.         \tag{11}
\]
这里对所有颜色同时取向量范数。按四次望远镜可把 \(z\) 写为轴向矩形指示的线性组合。矩形在原盒内，取共同低角，每项系数为一次混合四差，绝对值和不超过 \(C A R^{-4}\)。因此只需 \(z=R^{-4}1_{\mathcal R}\)，其中 \(\mathcal R\) 可细至单面。

沿该面的第一条轴，取 \(h\asymp R\)，使矩形与平移后的矩形分离，且两组面中心的对称中面是站点面。记 \(S_h\) 为平移读数、再把新根沿该轴搬回原根的算子。它在向量值 \(L^p\) 上为等距映射，迭代时根沿同一直线前进。记 \(W=\langle z,B\rangle\)。用镜面上一点为共同根，在两侧各用进入本侧的反射路径。给镜面和对径面后，两个半圆独立同律，反射使同取向的面投影反号，起角改变时加一条边搬运。故将 \(W\) 和 \(S_h W\) 同时搬回镜面根后，在 \(L^p\) 误差 \(C_p\epsilon R^2\) 内得到 \(V,-V'\)，其中 \(V,V'\) 条件独立同律。比较误差只用 (6) 前的换路界，**共同**正交运输不改和或差的范数。对于这种条件双份有
\[
 \|V\|_p\le \tfrac32\|V+V'\|_p .
\]
确实条件期望先给 \(\|V+E_*V\|_p\le\|V+V'\|_p\) 和 \(2\|E_*V\|_p\le\|V+V'\|_p\)。于是
\(\|W\|_p\le\tfrac32\|(1-S_h)W\|_p+C_p\epsilon R^2\)。

为控制高次差，置 \(D=1-S_h\)。任给 \(\eta>0\)、固定整数 \(k\)，有
\[
 \|DW\|_p\le\eta\|W\|_p+C_{\eta,k}\|D^kW\|_p .
\]
对任意 \(v\)，整数 \(l\ge1\)，把 \(Dv\) 与
\(l^{-1}\sum_{j<l}S_h^jDv\) 比较，得到
\(\|Dv\|\le (2/l)\|v\|+(l/2)\|D^2 v\|\)。先取 \(l\) 使 \(2/l<\eta/2\)，再对 \(Dv\) 用归纳假设并把 \(\|Dv\|/2\) 吸回。取小固定 \(\eta\) 后有
\[
            \|W\|_p\le C_k\|D^k W\|_p+C_{p,k}\epsilon R^2 .
\]
固定 \(k=16\)。把 \(D^kW\) 各个路径都改为同一坐标树，误差 \(O_{p,k}(\epsilon R^2)\)。这时系数为普通平移差 \(z_k=(1-\tau_h)^kz\)，有
\(\|z_k\|_1\le C_k,\ \|z_k\|_2\le C_k R^{-2}\)。在 (10) 用 (9) 给
\(\|r_M*z_k\|_1\le C_k(h/M)^k=O(R^{-2})\)。
每个 \(B\) 的 \(p\) 矩一致有界，得到 (11)。没有用 \(k\) 次搬运的独立性。

最后取 \(z=\nabla^\alpha r_R\) 及其任意 \(O(R)\) 平移，(9) 与 (11) 给
\[
           \sup_{|x|\le C R}\|\nabla^\alpha(r_R*B)(x)\|_p
                        \le C_{\alpha,p}R^{-2-|\alpha|}.           \tag{12}
\]
支撑跨越起始小盒时将树规和镜面计算区按固定倍数增大。求任意固定阶差仅改变常数。在整个证明中，\(M\) 尺度只用于分析，(2) 的读数在 \(O(R)\) 内生成。
