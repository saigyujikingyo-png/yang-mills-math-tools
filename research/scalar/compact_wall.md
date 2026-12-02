# 紧矩阵规范群上的稀疏墙与局部对数

设 \(G\) 为紧李群，有固定的连续忠实酉表示 \(\rho:G\to U(D)\)，其像为闭子群。考虑四维偶周期、各向同性的 Wilson 格，使用这个表示的归一化实迹。将边长 \(R=\lfloor\beta^\gamma\rfloor\) 的完整空间立方盒的内部空间链接及内部顶点的全部时间链接积分掉，保留墙上的链接。若 \(0<\gamma<1/16\)、\(\beta(a)\to\infty\) 且 \(\limsup_{a\downarrow0}\beta(a)/\log(1/a)<\infty\)，则在固定正物理时间弧上，给定墙时的最坏端点影响 \(\alpha_{\rm arc}\) 满足
\[
 \mathbb E_{\rm Wilson}\alpha_{\rm arc}
   =O_\epsilon\bigl(\exp[-a^{-1+\epsilon}]\bigr),\qquad 0<\epsilon<1.
\]
这里对原平衡律取平均。空间周期能被 \(R\) 整除时，保留链接的比例为 \(O(1/R)\)。周期边长 \(L\) 有余数时，可保留不足一盒宽的残层，比例再加 \(O(R/L)\)。时间圆上两个支撑之间的两条空弧都要有正物理长度。这个结论包括紧连通群、非单连通群，以及有有限个连通分支的闭矩阵群。常数允许依赖固定的 \((G,\rho)\)。长程质量谱仍取决于墙边际测度自身的动力学。[空间分盒与两弧条件协方差](finite_column_patches.md) · [Wilson 作用原文](https://doi.org/10.1103/PhysRevD.10.2445)

## 固定表示、局部对数与 Haar 球

以下把 \(G\) 与其矩阵像等同，记 \(\|A\|_\rho=D^{-1/2}\|A\|_{\rm HS}\)。双不变的弦距离与每面缺额为
\[
 d(g,h)=\|g-h\|_\rho,\qquad p(g)=1-D^{-1}\operatorname{ReTr}(g)
  =\tfrac12d(1,g)^2,\qquad |p(g)-p(h)|\le d(g,h).
\]
最后一个不等式由迹的 Cauchy–Schwarz 不等式给出。乘积的距离至多为各因子距离之和，反演和同时共轭保持距离。这些等式对任意固定酉表示成立。忠实性保证 \(p^{-1}(0)=\{1\}\)。中心商群可以用其自身的忠实表示。若在覆盖群上使用有核的表示，这个作用和相应探针只读到像群，结论适用于该商群的可观测量。[矩阵像与忠实性](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L94-L103) · [弦距离及实迹](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L112-L121) · [三角不等式与共轭](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L146-L170)

存在 \(r_0>0,L_0<\infty\)，使 \(d(1,g),d(1,h)\le r_0\) 时，某个取值于所给李代数的局部对数满足 \(\log1=0\)、\(\exp(\log g)=g\) 和 \(\|\log g-\log h\|_\rho\le L_0 d(g,h)\)。十月源码在单位矩阵的环境空间邻域构造解析映射 `plog`，且对群上足够近的点给出指数的右逆。在更小的凸矩阵球上导数有界，得到所用的两点 Lipschitz 界。对斜 Hermitian 矩阵 \(A,B\)，积分 \(e^{(1-u)A}(A-B)e^{uB}\) 得 \(\|e^A-e^B\|_\rho\le\|A-B\|_\rho\)。对归一化 Haar 概率和闭球，有可直接使用的下界
\[
 \mu(B(g,r))\ge (r/4)^H,\qquad H=2D^2,\quad 0<r\le1.
\]
这里用的是环境实矩阵维数。估计对所有球心和闭矩阵子群成立，包括非连通的情形。[局部解析性及群上右逆](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Chart.lean#L147-L175) · [Haar 球下界](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Size.lean#L79-L91)

对紧**连通**群，原来允许一般固定边簇的粗证明也逐步成立。轴向树上的每次换序用一个面的弦距离，到平坦集一步的系数为 \(K_R=O(R^{11})\)。连接平坦集中的两组顶点规范值时，每个顶点选一条长度至多为群的测地直径的道路，分成 \(j\) 步，全部边的动能至多 \(2m\operatorname{diam}(G)^2/j\)。结合 \(m=O(R^3)\) 得 \(j=O_\delta(R^{14})\)，Haar 熵误差 \(O_{G,\rho,\delta}(R^{17}\log(2\beta)/\beta)\)，墙的作用误差 \(O_\delta(R^{18}\sqrt{s})\)。取 \(s=c_\delta R^{-36}\) 给出 \(\gamma<1/36\)。下面完整立方盒的证明在关键的一步保留了内部规范投影。[粗估计的准势与树换序](finite_column_patches.md)

## 完整立方盒里的一次小作用跃迁

空间盒为 \(\{0,\ldots,R\}^3\)，\(R\ge2\)。暂取全单位墙。内部顶点集 \(I\) 有 \((R-1)^3\) 点，至少一端为内部顶点的空间边数为 \(m=3R(R-1)^2\)。令 \(W(U)=\sum_p p(U_p)\) 为各空间面的总缺额，\(k(U,V)=\frac12\sum_e d(U_e,V_e)^2\)，\(\mathcal A(U,V)=k(U,V)+[W(U)+W(V)]/2\)。记 \(Z=\{W=0\}\)。存在只依赖 \((G,\rho)\) 的正数 \(u_0,K\)，使
\[
 W(U)\le u_0R^{-2}\quad\Longrightarrow\quad
   \min_{V\in Z}\mathcal A(U,V)\le K R^2 W(U).                 \tag{1}
\]
为说明局部对数的确切作用，沿 \(x\) 方向把一行链接从边界乘至其第 \(i\) 个顶点，记所得为 \(P_i(r)\)，行标为 \(r=(y,z)\)。记 \(H_r=P_R(r)\)，在横截面边界它等于 \(1\)。对横截面相邻点 \(r\sim r'\)，记 \(D_{i,rr'}=P_i(r)U_{rr'}(i)P_i(r')^{-1}\)。初值为 \(1\)，每向前一步的距离等于相应 \(xy\) 或 \(xz\) 面的 \(d(U_p,1)\)。相邻横向行总输运的距离等于 \(d(D_{R,rr'},1)\)。用 Cauchy–Schwarz 对条带求和，再从 \(y=0\) 沿各行累加，得
\[
 \sum_{i,r\sim r'}d(D_{i,rr'},1)^2\le 2R^2W,\quad
 \sum_{r\sim r'}d(H_r,H_{r'})^2\le2RW,\quad
 \sum_r d(H_r,1)^2\le2R^3W,\quad \max_r d(H_r,1)^2\le2R^2W.
\]
最后一项也可直接沿由至多 \(R^2\) 个彼此不同的小方格组成的条带求和。取 \(2u_0<r_0^2\)，所有 \(A_r=\log H_r^{-1}\) 均在同一局部图中。令 \(g_{i,r}=\exp((i/R)A_r)P_i(r)\)。它在全部墙顶点等于 \(1\)，故 \(V_{vw}=g_v^{-1}g_w\) 是保留墙的平坦构型。沿 \(x\) 的平方误差之和至多为 \(R^{-1}\sum_r\|A_r\|_\rho^2\)。横向每条边的误差至多为 \(d(D_{i,rr'},1)+(i/R)L_0d(H_r,H_{r'})\)。代入上面的四个不等式即得 (1)。[SU(2) 盒内条带几何](flat_patch_cost.md)

## 在规范投影后拼合两个端点

令 \(f(X)\) 为从 \(X\) 经任意有限步到 \(Z\) 的总作用下确界。一跳至单位构型给 \(0\le f\le C=6m\)。给定 \(\eta>0\)，取一条离最优值不超过 \(\eta\) 的路径。若超过 \(j\) 步，前 \(j-1\) 个中间点中有一点满足 \(W\le(C+\eta)/(j-1)\)，因为每个中间点的 \(W\) 在总作用中计一次。取 \(j=\lceil C_{G,\rho,\delta}R^5\rceil\)，令 \(\eta\downarrow0\)。增大系数后，所选点落在 (1) 适用区，且跳到平坦集的额外作用小于 \(\delta\)。抵达后可零代价等待。于是恰好 \(j\) 步到 \(Z\) 的最小作用介于 \(f(X)\) 和 \(f(X)+\delta\) 之间。

完整立方盒可缩，边界顶点图连通，所有平坦构型均为 \(g_v^{-1}g_w\)，且可取 \(g|_{\partial}=1\)。这是内部规范群 \(G^I\) 的单一轨道。实际内部时间链接使切片核等于 \(K_t^0\Pi_I=\Pi_I K_t^0\)，其中 \(K_t^0\) 在内部设时间链接为单位元，\(\Pi_I\) 为 \(G^I\) 的 Haar 平均。乘 \(n=2j\) 步只需在末端作一次投影。在平坦墙上这对应最小作用 \(\widetilde A_n(X,Y)=\min_{g\in G^I} A_n(X,gY)\)。从两端各到达一个平坦点后，以一个固定的 \(g\) 对齐两者，给出
\[
 -4K R^2 C/(n-1)\le\widetilde A_n(X,Y)-f(X)-f(Y)\le2\delta .  \tag{2}
\]
下界来自经单位构型的总作用至多 \(2C\)，故最优路径有一点 \(W\le2C/(n-1)\)。在该点往平坦集附加 (1) 的一步，两端各用一次，并利用 \(f(gY)=f(Y)\)。中点轨道对齐允许不在恒等分支内的规范变换。这说明真实投影核的 (2) 也覆盖不连通的闭矩阵群。若改作未投影核并在零集中逐步连结两端，这一论证需要考虑分支。[内部投影和周期时间](finite_column_patches.md) · [格点规范转移原文](https://doi.org/10.1007/BF01614090)

## 把最小作用送回真实平衡律

在 \(n-1\) 个中间切片的最优空间链接，以及末端最优的各 \(g_v\) 上，取半径 \(1/\beta\) 的 Haar 球，\(\beta\ge1\)。每条边只出现在有界个作用项中，每个末端顶点至多改变六条边。真实平坦墙核 \(K_{\bf1}^{(n)}\) 采用归一化 Haar 测度，并删去纯墙常数，得到
\[
 0\le-\beta^{-1}\log K_{\bf1}^{(n)}(X,Y)-\widetilde A_n(X,Y)
  \le C_{G,\rho}\,(mn+|I|)\log(2\beta)/\beta
  =O_{G,\rho,\delta}(R^8\log(2\beta)/\beta).                    \tag{3}
\]
在每面 \(p(U_p)\le s\) 的完整时空窗内，以先时间后三空间的树规范处理墙。时间边至多换序 \(3R\) 次，空间边至多 \(2R\) 次，故各墙边离单位元至多 \(3R\sqrt{2s}\)。由一个实际好样本选出这组变换之后将它固定，同一墙的所有候选内部路径一起换元。读取墙边的混合空间面至多 \(48R^2\) 个，时间键中读取墙时间边的动态空间边只有 \(6(R-1)^2\) 条。把墙值全改为单位元，归一化路径作用的变化至多 \(CnR^3\sqrt{s}\)。这个估计可在投影积分的每个末端 \(g\) 上应用。选 \(s=c_{G,\rho,\delta}R^{-16}\)，充分缩小正系数，并在 (2) 中预先取适当小倍数的 \(\delta\)。在 (3) 的误差趋零时，四个端点的 \(f\) 两两抵消，真实好窗 \(n\) 步核的对数交比直径至多 \(\delta\beta\)。[好窗规范、表面项计数](flat_patch_cost.md) · [正核的交比收缩](https://doi.org/10.1017/S0305004100072911)

棋盘估计可给出显式群依赖。设周期各边均为偶数且至少为四。一个闭四胞元若有一面缺额大于 \(s\)，就称之为坏。镜面切向链接给定后，两半的完整配置积分互为镜像，迹的实部保持不变，故顶点镜反射正性及对坏胞元的棋盘并界对该量度成立。格点总体积为 \(V\) 时，每面邻接四个四胞元，若全部四胞元坏则至少 \(V/4\) 个面坏。另一方面，将所有 \(4V\) 条链接限制在半径 \(\beta^{-1/2}\) 的球中，每面 \(p\le8/\beta\)，共有 \(6V\) 个面。由此，对 \(b\) 个互异胞元，
\[
 \Pr(\text{全部 }b\text{ 个坏})\le u_\beta(s)^b,\quad
 u_\beta(s)=\min\{1,\exp[-\beta s/4+48+4H\log4+2H\log\beta]\}.
\]
以长度为 \(n\) 的 \(M\) 个不重叠窗分割一条时间弧。每窗有 \(O(nR^3)\) 个候选坏胞元。公共端面上的坏面可用各自窗内的四胞元见证。不同窗始终可选到互异胞元。当 \(CnR^3u_\beta(s)<1\)，半数以上窗坏的概率至多 \(2^M[CnR^3u_\beta(s)]^{M/2}\)。其余样本上的影响至多 \(\exp[-M e^{-\delta\beta/2}/2]\)，由好窗在任意共同正终端权下的总变差收缩系数至多 \(\tanh(\delta\beta/4)\) 得到。若 \(\gamma<1/16\)，则 \(\beta s/\log\beta\to\infty\)，且 (3) 趋零。对物理时长至少 \(\ell>0\) 的弧，\(M\ge\lfloor\ell/(an)\rfloor\)。由于 \(\delta\) 可先固定得任意小，取两项之和即得开头的估计。好窗事件读取完整场，核及其交比只依赖给定的墙，故这里的平均是原平衡测度的墙边际平均。[任意偶边长的棋盘证明](column_pair.md) · [反射正性与棋盘估计原文](https://doi.org/10.1007/BF01940327)

## 十月构造选取的群和裸耦合

核对公开提交 `3456e5e75cf8d4cd558955a5c7638fba2d68f464`。`GaugeGroup` 给出 \(U(n+1)\) 的闭子群以及由全部单参数子群指定的实李代数，`IsSimple` 明写这代数非阿贝尔且没有非平凡实理想。它对群的连通性与单连通性均无假设。矩阵像本身的包含映射是模型选定的忠实表示，`YangMills.wilsonEnergy` 按同一归一化实迹对每个无向坐标面计一次，`wilsonLaw` 取 \(\exp(-\beta\sum p)\)。`constructed` 要求 `IsSimple` 与正参数，并通过桥接使用该 Wilson 族。[公开群定义](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicTheory.lean#L25-L45) · [公开 Wilson 作用](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L20-L33) · [群及能量桥接](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/WilsonBridge.lean#L10-L30) · [构造定理入口](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/Construction.lean#L15-L31)

源码以 \(a_N=1/\mathrm{denominator}(N)\) 和 \(\mathrm{scale}(N)=\log(1/a_N)\) 标定格距，所有周期边长为四的倍数。`YM.Pert.Asymptotics.zeroUp_bound` 对 \(m\le N\) 和所有体积参数一致。在 \(m=N\) 处，实际裸系数为 \(\beta_{N,p}=C.\mathrm{path}.\beta(N,p,N)\)，故
\[
 \frac{\beta_{N,p}}{\log(1/a_N)}\longrightarrow
 c_{G,\rho}=\frac{11 C_A^\rho}{24\pi^2},\qquad
 C_A^\rho=-\frac{1}{\dim\mathfrak g}\sum_i
  \operatorname{Tr}_{\mathfrak g}\big((\operatorname{ad} T_i)^2\big),\qquad
 -\operatorname{ReTr}_\rho(T_iT_j)/D=\delta_{ij}.
\]
对满足上述单性条件的李代数，源码证明斜率为正。于是十月该固定表示的实际截断满足上文的两条 \(\beta(a)\) 条件。对阿贝尔或乘积李代数，本文的格点估计可沿单独指定的裸系数路径使用，十月 `constructed` 的输入条件仍是 `IsSimple`。[裸系数取值](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Construction.lean#L35-L42) · [周期](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L73-L76) · [格距及对数](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L99-L116) · [一致裸系数渐近](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Pert/Asymptotics/RawAxis.lean#L13-L26) · [色坐标度量](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Colors.lean#L71-L75) · [Casimir 与斜率](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Colors.lean#L179-L184) · [正性](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Casimir.lean#L160-L176)

基本表示下的 \(SU(D)\) 有 \(C_A^\rho=2D^2\)，因为 \(\operatorname{Tr}_{\rm ad}[(\operatorname{ad} X)^2]=2D\operatorname{Tr}(X^2)\)。这可在全矩阵代数上展开 \((L_X-R_X)^2\)，其中 \(\operatorname{Tr}X=0\)，标量矩阵上的伴随作用为零。于是 \(SU(2)\) 的斜率为 \(11/(3\pi^2)\)，\(SU(3)\) 的斜率为 \(33/(4\pi^2)\)。\(SO(3)\) 的三维定义表示中，通常的旋转生成元 \(L_i\) 满足 \(-\operatorname{Tr}(L_iL_j)=2\delta_{ij}\)，正交单位基为 \(\sqrt{3/2}L_i\)。其每个伴随平方的迹为 \(-3\)，故 \(C_A^\rho=3\)，斜率为 \(11/(8\pi^2)\)。这两个具有相同局部李代数的群采用各自所列表示时，裸系数归一化确有差别。

## 两个可复算的非 SU(2) 检验

**SU(3) 单内点立方盒。** 取 \(R=2\)，将六条臂均从中心指向边界。四条臂为单位元，正 \(x,y\) 臂分别为 \(A=\operatorname{diag}(1,e^{iu},e^{-iu})\) 及 \(B=F^\dagger A F\)，其中 \(F_{jk}=e^{2\pi\mathrm i jk/3}/\sqrt3\)，\(0\le j,k<3\)。令 \(c=(1+2\cos u)/3\)。相邻的两臂共一个面，各自另有三个含另一条单位臂的面。由于 \(B\) 的对角线元素都是 \(c\)，有 \(p(AB^{-1})=1-c^2\)，所有其余面的缺额为零。因此
\[
 W=(1-c)(7+c),\qquad k(U,\mathbf1)=2(1-c),\qquad
 \mathcal A(U,\mathbf1)/W=\tfrac12+2/(7+c)\quad(c\ne1).
\]
在 \(u=0.01\) 时，矩阵直接相乘给 \(W=0.000266663333359\)，比值为 \(0.7500010417\)。在 \(u=2\pi/3\) 时，两臂的交换子为非平凡中心元，缺额为 \(3/2\)，而 \(W=7\)，跳向单位构型的比值恰为 \(11/14\)。两次计算分别检验局部小场及非对易群乘的归一化。

**SO(3) 主对数的割面。** 对三维定义表示，\(d(1,R_z(t))^2=(8/3)\sin^2(t/2)\)。从 Haar 随机基点 \(p\) 同时看 \(1,R_z(t)\)，考察 \(\log(p^{-1})\) 与 \(\log(p^{-1}R_z(t))\) 的通常轴角主对数，取角 \([0,\pi]\)。取 \(p^{-1}\) 的对称均匀四元数提升 \(q\)，记 \(q_t=\cos(t/2)+\mathbf k\sin(t/2)\)。两个提升 \(q,qq_t\) 的实部异号概率恰为 \(t/(2\pi)\)，\(0<t<\pi\)，因为两半球法向量的夹角为 \(t/2\)。异号时两个实部绝对值均至多 \(\sin(t/2)\)，原四元数相距至多 \(t/2\)。选择实部为正的主代表会反转其中一个轴，两主角均至少 \(\pi-t\)。充分小的 \(t\) 下，两对数之差的范数因此有一个正的常数下界。其平方均值至少为 \(c_*t\)，而 \(d(1,R_z(t))^2=O(t^2)\)。SU(2) 全作用量证明中的“随机共同基点主对数均方 Lipschitz”这一步，对 SO(3) 的这个自然选择确实失效。式 (1) 只对同一局部图内的行输运取对数，故避开了这一障碍。[SU(2) 的随机基点步骤与墙谱算例](flat_patch_cost.md)

以上是有限 Wilson 格上的推导及矩阵算例。十月固定源码提供群的定义、Haar 界与裸耦合路径。本文的墙估计尚未在 Lean 中形式化。它将固定分离的格点关联转移到墙的有效理论，连续质量间隙仍需墙上保留的低能谱在增长物理时间下得到控制。[实际局部场和反射内积的适用范围](wall_fields.md)
