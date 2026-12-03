# 同一裸耦合下的四维 Wilson 压力差与面能响应

取基本表示的 \(SU(2)\)，所有时空链接以概率 Haar 积分。设 \(s(q)=1-\operatorname{ReTr}(q)/2\)，\(Z_n(v)=\int\exp(-v\sum_p s(U_p))\) 对应 \(n^4\) 周期等边格，\(\bar s_n(v)\) 是每个正向基本面的平均期望。对所有偶数 \(N=2L\ge8,\ B\ge0\)，定义

\[
 k_v(g)=e^{v\operatorname{ReTr}(g)/2}/z(v),\qquad
 z(v)=2I_1(v)/v,\qquad K_v=k_v(1)=v e^v/(2I_1(v)),
 \qquad
 \epsilon_N(B)=\frac{N}{N-1}\frac{8N^3+15}{6N^4}\log K_B .
\]

零耦合处连续取 \(z(0)=K_0=1\)。本文得到两项有限格结论

\[
 \begin{split}
 0\le {\cal D}_N(v)
   &=16\log Z_L(v)-\log Z_N(v)
    \le 6N^4\epsilon_N(v),\\
 \int_0^B|\bar s_N(v)-\bar s_L(v)|^2\,dv&\le \epsilon_N(B).
 \end{split} \tag{1}
\]

第一项对每个给定的裸耦合成立。第二项直接估计面能差的平方，允许两个周期的响应曲线相交。大 \(v\) 时 \(\log K_v=\frac32\log v+\frac12\log(\pi/2)+O(v^{-1})\)。因此总压力差的上界为 \(O(N^3\log(1+v))\)。十月轨迹上固定物理周期 \(P=aN\) 时，这个上界仍随 \(a\to0\) 发散，热纯度传递所需的 \(o(P)\) 还未得到。数值工作中的压力积分采用相同的作用导数原理，两种几何及差值精度须分别核对。[热纯度中的压力恒等式](thermal_purity_transfer.md) · [Lüscher 的严格 Wilson 转移](https://doi.org/10.1007/BF01614090) · [四维 \(SU(2)\) 状态方程研究](https://arxiv.org/abs/1505.01106) · [Bessel 渐近式](https://dlmf.nist.gov/10.40)

## 跨切片的规范积分

在一张连通横截面图上记顶点数为 \(V\)，正边数为 \(E\)。取完整的切片 Haar 空间，\(P_G\) 表示所有顶点的规范平均，\(D=P_G k_v^{\otimes E} P_G\)，其中每个 \(k_v\) 按卷积作用。时间基本面常数随步数匀次出现，以下热谱比均可用此归一。半片磁权 \(M\) 取任何有界、规范不变、非负且不恒零（几乎处处意义）的乘法函数。真实空间 Wilson 磁权包含在内。每边旋量 \(\ell/2\) 的卷积本征值为 \(I_{\ell+1}(v)/I_1(v)\)，常数通道为 1，其余为非负数。规范投影与卷积对易。于是

\[
 D\ \ge\ |1\rangle\langle1|,\qquad
 T=MDM\ \ge\ |M\rangle\langle M|,\qquad
 \lambda_0=\|T\|\ \ge\ \int M^2 .
\]

对固定空间链接 \(U\)，\(D(U,U)\) 是在顶点变量 \(g_x\) 上的概率 Haar 积分，每边一个形如 \(k_v(U_e^{-1}g_x U_e g_y^{-1})\) 的因子。选任意生成树，把所有非树边的因子以 \(K_v\) 从上估计。在树叶依次积分 \(g_y\)，由 Haar 不变性，每个树边积分恰为 1。剩余根积分亦为 1。正连续卷积核的对角积分给出迹，乘上有界 \(M^2\) 同理（也可先对卷积核作正谱展开）。故

\[
 D(U,U)\le K_v^{E-V+1},\qquad
 \operatorname{Tr}T=\int M(U)^2D(U,U)\,dU,\qquad
 \frac{\operatorname{Tr}T}{\lambda_0}\le K_v^{E-V+1}.       \tag{2}
\]

该指数按切片的独立闭路计数。它对单步最坏对角在大 \(v\) 的幂次也是尖锐的。在固定有 \(V\) 个顶点的连通图取所有 \(U_e=1\)，利用公共同转固定一个根。剩余 \(V-1\) 个群元同时为 1 是积分作用唯一的极小值，二次型是有根图拉普拉斯与三维颜色单位阵的张量积。用根子式的行列式 \(\tau\)（生成树数），同一 Haar 单变量 Laplace 常数在 \(K_v^{E-V+1}\) 中抵消，得到 \(D(1,1)/K_v^{E-V+1}\to\tau^{-3/2}\)。这是固定截面的渐近式。

对任意整数 \(b\ge1\) 令 \(r_i=\lambda_i(T)/\lambda_0\)，\(A_j=\sum_i r_i^j\)。把 \(b\) 写成 \(1\) 和 \(2b\) 按权重 \(b/(2b-1),(b-1)/(2b-1)\) 的平均。Hölder 及 \(A_{2b}\ge1\) 给

\[
 S_2(b)=2\log A_b-\log A_{2b}
 \le\frac{2b}{2b-1}\log A_1 .
\]

从 \(L^4\) 沿四轴各加倍一次。第 \(j+1\) 个热熵有 \(b=L,\ V_j=2^jL^3,\ E_j=3V_j\)，在总压力差中权为 \(2^{3-j}\)，\(0\le j\le3\)。于是 \(\sum_j2^{3-j}(2V_j+1)=8N^3+15\)。四项均非负，这证明 (1) 第一行。这个论证只在重复的方向使用同一转移，任意横截面的磁作用强度均可出现在 (2) 中。[概率 Haar 及真正的 Wilson 配分函数](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L52-L88)

## 同一耦合的响应

写 \(f_n=\log Z_n/(6n^4)\)，\(h=f_L-f_N\)。有 \(f'_n=-\bar s_n,\ f''_n=\operatorname{Var}(\sum_p s_p)/(6n^4)\ge0\)。独立 Haar 链接使 \(f'_n(0)=-1\)，非负作用给 \(f'_n(v)\le0\)。又 \((\log K_v)'=1-z'(v)/z(v)\ge0\)，故 \(0\le h(v)\le\epsilon_N(B)\) 于 \([0,B]\)。分部积分并使用 \(h(0)=0\)，得到

\[
 \begin{split}
 \int_0^B(h')^2
 &=h(B)h'(B)-\int_0^B h f''_L+\int_0^B h f''_N\\
 &\le \epsilon_N(B)\big[(h'(B))_+ +1+ f'_N(B)\big]\le\epsilon_N(B).
 \end{split}
\]

最后括号等于 \(1+\max(f'_L(B),f'_N(B))\)。特别地，对每个固定 \(B\)，\(N_j=2^jN_0\) 及 \(0<\delta<1/2\)，\(\sum_jN_j^{1-2\delta}\int_0^B|h'_{N_j}|^2<\infty\)。因而对几乎处处的固定 \(v>0\)，\(\bar s_{N_j}(v)-\bar s_{N_j/2}(v)=o(N_j^{-1/2+\delta})\)。有限差分也给每个 \(0<t<v,\ v+t\le B\) 的确定性估计

\[
 |h'(v)|\le \epsilon_N(B)/t+ f'_N(v+t)-f'_N(v-t).
\]

在大耦合窗 \(B\le v\le2B\) 内，若 \(L\ge(2B)^{1/20}\)，已有真实四维有限盒能量界给 \(|f'_L|+|f'_N|\le C/B\)。对这一窗口重做分部积分，两端的 \(h h'\) 和 \(\epsilon_N(2B)\int_B^{2B} f''_N\) 各至多 \(C\epsilon_N(2B)/B\)，因此

\[
 \int_B^{2B}|v(\bar s_N(v)-\bar s_L(v))|^2\,\frac{dv}{v}
 \le C\epsilon_N(2B).                                             \tag{3}
\]

这里 \(B\) 可以随 \(N\) 增长。给定 \(0<\eta\le1\)，在 \([B,(1+\eta)B]\) 至少存在一个共同裸耦合 \(v\)，在该点 \(v|\bar s_N(v)-\bar s_L(v)|\le [C\epsilon_N(2B)/\log(1+\eta)]^{1/2}\)。例如让 \(B\) 对数增长并取 \(\eta=N^{-1/3}\)，该点的相对耦合位移至多 \(N^{-1/3}\)，面能相对差为 \(O(N^{-1/3}\sqrt{\log(2B)})\)。若要落实到预先指定的一串裸耦合，仍需该串附近的逐点模量。即使在某些裸耦合获得了 (3) 所示典型量级，将面能差乘回整盒 \(6N^4\) 后仍须提高精度。[四维有限盒的单位格点能量估计](equilibrium_energy.md)

式 (1) 的两条结论还适用于任一固定紧连通矩阵 Lie 群及其忠实酉表示 \(\rho\)，将 \(K_v\) 换为 \(e^v/\int\exp[v\operatorname{Re}\chi_\rho(g)/\dim\rho]\,dg\)。归一实角色是 \(\rho\oplus\bar\rho\) 的归一角色，其幂是张量幂的归一角色，故指数卷积核正。单位表示的本征值归一为 1，生成树证明照用。此时 \(-f'_n(0)=1-\dim(\rho^G)/\dim\rho\le1\)，分部积分仍给同一上界。忠实性使单位元是单边分子的唯一最大点，其 Hessian 是负定的表示迹度量。因此 \(\log K_v=(\dim G/2)\log v+O_G(1)\)。[一般酉表示的 Wilson 正转移](plaquette_spreading.md)

## 热插入与十月的局域标签

公开 Wilson 能量在每张面读 \(s(U_p)\)。被选 Run 的局域节有一项强于匹配 Taylor 系数的性质。有限维节的每个基向量都逐配置等于有限个被路径平移的曲率槽上的多项式。槽的值是路径平移后的 \(\operatorname{proj}_{\mathfrak g}[(U_p-U_p^{-1})/2]\)。经过最细级场匹配，插入仍是这些基向量的线性组合，单位也在组合内。[实际 Run 的场族](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Cross.lean#L39-L54) · [固定节的 valuation](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Next/FOUNDATIONS/Primary.lean#L96-L107) · [逐配置的多项式恒等式](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Bid/Source.lean#L39-L56) · [槽的路径平移](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/PathActions.lean#L37-L56) · [反厄米投影](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Colors.lean#L172-L177)

考虑每条链接均在中心 \(\{\pm1\}\) 的配置。全部槽在所有位置均为零，因此所有这些标签的值与全单位配置相同。只翻一条链接会使它所邻六张面的缺额都从 0 变到 2。更强地，在偶周期上取

\[
 U_{x,\mu}=(-1)^{\sum_{\nu<\mu} x_\nu},\qquad \mu=1,2,3,4 .
\]

这个取值在环面单值，每张基本面的值都是 \(-1\)。于是平均裸面在两个配置上分别为 0 和 2。同一截断上，任何以有限个十月标签值组成的连续函数（允许任意位置、维数和附加常数）与平均裸面的 \(L^\infty\) 误差至少为 1。全支持 Wilson 律下连续函数的本性上确界等于上确界。这个反例排除了逐配置恒等式和一致振幅逼近。通过实际 Gibbs 权在两盒取期望后，相消程度仍是动力学问题。[实际裸能量定义](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L20-L33)

写 \(q=q_0+i\vec q\cdot\vec\sigma\)，曲率槽在基本表示的归一迹度量下满足 \(|C(q)|^2=|\vec q|^2\)。逐点有 \(s(q)-|C(q)|^2/2=s(q)^2/2\)。平滑背景的物理格距取 \(a\) 时，\(s(U_p)=O(a^4)\)，平方项消失到 \(a^8\)。对真实弱耦合平衡律，单面指数矩仅直接给 \(\mathbb E s^2=O(\beta^{-2})\)，两个盒还须比较此余项。这说明四阶径向 jet 相同的两种插入何以仍需独立的真空匹配。[原节的径向匹配条件](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Local.lean#L72-L105) · [真实单面指数矩与有限体积条件](plaquette_spreading.md)

还有一个对真实 Gibbs 律的单面条件检验。给定目标面一条边以外的全部链接，目标面四元数 \(q\) 的热浴密度为 \(e^{h_0 q_0+\vec h\cdot\vec q}/z(|h|)\)，\(|h|\le6\beta\)。可把外部配置和目标面自己的曲率 \(\vec q\) 都提供给估计器。在 Haar 下，给定 \(\vec q\)，\(q_0\) 等概率为 \(\pm u\)，\(u=\sqrt{1-|\vec q|^2}\)。加入热浴倾斜后，最小均方误差即条件方差的均值。令 \(r=6\beta\)，利用 \(\vec q\leftrightarrow-\vec q\) 对称性，它精确等于

\[
 \frac1{z(|h|)}\int u^2\frac{\cosh(\vec h\cdot\vec q)}
                          {\cosh(h_0u)}\,dq_{\rm Haar}
 \ \ge\ R_*(r):=\frac{2}{\pi z(r)}
       \int_{-1}^1\frac{y^2\sqrt{1-y^2}}{\cosh(ry)}\,dy .
\]

外部全为单位时右侧取等。由变量替换 \(y=t/r\)，\(R_*(r)\asymp r^{-3/2}e^{-r}\)，\(R_*(0)=1/4\)。此界允许任意可测估计器，但提供的曲率限于这一张面。再向估计器提供共同依赖所积分边的其余五个槽会改变条件方差。

## 原 RG 轨迹共同提供的真空常数精度

用 \(k\) 表示细级、\(m\le k\) 表示选定粗级、\(p\) 表示物理周期索引。格点数的边长记为 \(n_{k,p}\)，避免和级数混用。公开接口的裸耦合为 \(\beta_{k,p}\)。其与 \(\log(1/a_k)\) 的比值一致趋于同一正常数。粗端耦合达到共同目标，细端耦合和逐级有效表示各自保留 \(p\) 索引。共同的局域节、单位传递及固定标签的有界性不含裸端同耦合的两个周期比较。小盒物理边长 \(P/2\) 也需确实出现在所选排程，才可直接引用它的场定理。[公开耦合与分离点取极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L35-L57) · [共同渐近斜率](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/ChallengeSpec.lean#L11-L22) · [实际历史的共用路径和单盒配分函数恒等式](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L220-L249)

场端具体用 \(a_k^{-d}\operatorname{Section}_d(\operatorname{scaled}_{\theta_k^{-1}} T_{d,k,p}^{-1}v)\)。\(T_{d,k,p}\) 是每个级和周期各自的一张校准矩阵。物理单位标签被严格送到常数 1。这不强迫一般标量标签的裸单位坐标系数跨周期相同。对已校准坐标的逆矩阵有固定维数、单位坐标球上一致于 \(p\) 的次幂增长界。固定标签分离核与其位置差分有遍及 \(p\) 的上界。两者都没有给出这一外部指定的裸面缺额在耦合区间上的跨周期单位减项误差。[起始场、单位向量、校准矩阵及其单位列](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Insertion.lean#L71-L114) · [逆矩阵的预算](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Work/D01.lean#L90-L114) · [分离核的量词](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L48-L52)

无场插入时，实际 RG 仍给出一个对细格一致的结论。记 \(V_{m,p}=n_{m,p}^4\)，\(v_{k,p,m}\) 为有效表示的逐站点真空常数。每一固定 \(m\) 有只依赖该级排程预算和群的 \(C_m<\infty\)，使

\[
 \left|\log Z_{n_{k,p}}(\beta_{k,p})- V_{m,p}v_{k,p,m}\right|
      \le C_m V_{m,p},\qquad k\ge m,\quad\text{所有 }p.             \tag{4}
\]

原 RG 的积分恒等式允许在级 \(m\) 积分同一个未归一化配分函数。令 \(H=2\widehat\beta_m,\ \theta=\mathrm{threshold}_m,\ A=\mathrm{paths}_m,\ \Lambda=\mathrm{loopCap}_m,\ \delta=\mathrm{allowance}_m,\ w=\mathrm{forcedAllowance}_m\)。置 \(X=\delta+H A(\theta^3+\theta^4)+\Lambda\theta^2\)。减去粗真空常数后，指数部分不超过 \(V_{m,p}X\)。强迫活动的逐根预算给 \(\sum_i b_i\le V_{m,p} w\)。对任意配置，聚合物和的绝对值不超过 \(\prod_i(1+b_i)\le e^{V_{m,p}w}\)。下界来自原文在平坦小球的积分。故 (4) 的 \(C_m\) 可取

\[
 X+\max\left\{w,\ H\,\mathrm{baseBudget}(\mathrm{clip}_m,A,\theta)
              +4\dim_{\mathbb R}(\mathrm{Mat})\log(16/\theta)\right\}.
\]

原文还把每步真空常数的总增量精确写为完整交互核在单位粗背景下取值的对数。在固定 \(m,P\) 时，(4) 的右侧随细格加密保持有界。如果排程确有一对相差两倍的周期 \(p',p\)，就得到

\[
 16\log Z_{N/2}(\beta_{k,p'})-\log Z_N(\beta_{k,p})
 =V_{m,p}(v_{k,p',m}-v_{k,p,m})+\mathcal E,\quad
 |\mathcal E|\le 2 C_m V_{m,p}.
\]

这里把需要真正比较的两项真空常数明确取出。此余项在后续 \(P\to\infty\) 中仍可为 \(O_m(P^4)\)。[粗标量的剥离和正下界](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Scalar.lean#L86-L108) · [指数上下界及 Haar 球代价](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Vac/Shelter.lean#L97-L120) · [逐根预算](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Vac/Caps.lean#L20-L38) · [强迫活动乘积上界](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/ActivityBounds.lean#L50-L63) · [每步平背景真空增量](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/SectorNext/VACUUM_NORMALIZATION/Composition.lean#L19-L47)

把小盒的调谐裸耦合 \(\beta'\) 换回大盒的 \(\beta\) 有可量化的代价。若二者在 \([B,2B]\)，\(L=N/2\ge(2B)^{1/20}\)，在同一小盒积分已有的 \(\bar s_L(v)=(3/(4v))[1+O(B^{-1/80}\sqrt{\log B})]\) 得

\[
 16[\log Z_L(\beta')-\log Z_L(\beta)]
 =-\tfrac92 N^4\log(\beta'/\beta)
       [1+O(B^{-1/80}\sqrt{\log B})].                              \tag{5}
\]

余项对任意短或反向积分区间有相同的相对界，\(\beta=\beta'\) 时两边为零。因此单独忽略这项达到 \(o(P)\) 精度需要 \(|\log(\beta'/\beta)|=o(P/N^4)\)。若同时控制其与 RG 真空常数差的相消，也可以整体估计。源无关的 (1) 始终在原大盒的裸耦合上使用，绕开了这种替换。[有限盒弱耦合能量的假设和系数](equilibrium_energy.md)

## 确定性复算

用 \(\beta=2.299188\) 在单空间方环的 \(SU(2)\) 角色转移上计算，\(D(1,1)=1.21781906,\ \operatorname{Tr}T/\lambda_0=1.02869937,\ S_2(2)=0.00160089728\)。旋量最高标签从 47 提至 71，两次结果差小于 \(10^{-12}\)。另一项用四维有限群 \(\mathbb Z_2\) 的 \(2^3\) 空间横截面，保留全部空间与时间 Wilson 基本面。通过 \(2^{17}\) 个规范闭流字符作 Walsh 变换精确求一个和两个时间片的迹，再由 \(2^7\) 个有根顶点规范变换独立求核对角。在同一 \(\beta\) 得 \(D(U,U)=103060.784\)，生成树上界为 \(110547.328\)，\(S_2(1)=2.07944241\)。对这次时间加倍将 \(h=S_2(1)/(2\cdot6\cdot8)\)，在 \([0,1.2]\) 对各个时间迹求导并分段积分，得 \(\int h'=0.0217224882\)，与端点迹一致，\(\int(h')^2=0.0111490283\)，生成树与凸性给出的上界为 \(0.214735156\)。这组有限群数字用于核对三维横截面的计数、Haar 迹归一及有符号响应。程序另逐面检查两个中心配置，并对 \(R_*\) 做一维积分。[复算代码](cubic_pressure_response.py)

    OPENBLAS_NUM_THREADS=1 python3 -B -m scalar.cubic_pressure_response
