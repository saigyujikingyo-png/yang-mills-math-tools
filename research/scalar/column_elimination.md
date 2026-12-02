# 消去四分之一空间边的完整周期 Wilson 时间列

在 \(L^3\times T\) 的周期 \(SU(2)\) 格点上，\(L\ge4\) 为偶数，\(T\ge4\)。空间面与时间面的系数分别为 \(\beta_s,\beta_t>0\)，之后可以取相等。作用使用每个无向基本面一次、\(W_p=\operatorname{ReTr} U_p/2\)，权为 \(\exp(\sum_p\beta_p W_p)\)。下述消元保留全部时间链接。在真实各向同性 Wilson 律上，它把指定的四分之一空间链接的整条时间历程精确积分。每个被积列产生的有效作用对两个远时保留链接的混合导数有一致上界。一次消元后，同色保留列之间已经出现严格非零的相互作用。[Wilson 有限格点的原始定义](https://doi.org/10.1103/PhysRevD.10.2445) · [前一阶段的时间列正核比较](discrete_strong_time.md)

## 精确的空间着色和条件链

用 \((x,y,z)\) 表示正向空间链接的起点。选择下表中的三组链接，包含它们在所有时刻的副本。

| 边方向 | 选择条件 |
| --- | --- |
| \(x\) | \(y\) 偶，\(z\) 奇 |
| \(y\) | \(x,z\) 都偶 |
| \(z\) | \(x,y\) 都奇 |

这是对偶空间格的一组四边环铺法。原格的空间面与一条对偶边相交，原格的四条面边对应于包含该对偶边的四个对偶面，后者恰有一个被选中。也可对三种原格面逐一核查表中奇偶条件。三种选择条件在每个顶点互斥，而且选择条件与沿边坐标无关，故每个顶点有零或两条被选中边。选中 \(3L^3/4\) 条空间边。用 \((0,0,0),(0,1,1),(1,0,1),(1,1,0)\) 四个平移着色，每个空间面的四条边各有一种颜色。[对偶铺法](strong_layers.md) · [几何复算](column_elimination.py)

给定其余全部链接，每个空间面只含一个被积变量，每个涉及被积变量的时间面只连接同一条原格空间边 \(e\) 的相邻两个时刻。各被积列在此条件下独立。把 \(SU(2)\) 作单位四元数 \(x_t\in S^3\)，该列的配分函数恰为

\[
  Z_e=\int\prod_{t\in\mathbb Z/T} dx_t\ 
   \exp\!\left[\sum_t h_t\cdot x_t+
           \sum_t\beta_t\,x_{t+1}\cdot R_t x_t\right],
    \qquad |h_t|\le4\beta_s .
\]

\(dx\) 是归一化 Haar 测度，\(R_t\in SO(4)\) 为两个端点时间链接产生的左右群乘。四个空间 staple 决定 \(h_t\)。任意时间 holonomy 都已留在 \(R_t\) 中。若 \(B_{\rm ret}\) 为完全由保留变量组成的原始 Wilson 指数，则有效作用的约定为
\[
 S_{\rm eff}=-B_{\rm ret}-\sum_e\log Z_e
\]
（相差与保留变量无关的常数）。

## 周期圆上的两条弧

设一个时间键的系数为 \(\beta\)。给定左端点 \(x,x'\) 时，两条 \(S^3\) 过渡密度之比的对数随右端点的振幅为 \(2\beta|x-x'|\le4\beta\)。不论后续留下何种共同的正终端权，归一化后的总变差不超过 \(q=\tanh\beta\)。具体地，给两个正密度 \(f,g\)，在所有相同正终端权 \(w\) 上取 \(\operatorname{TV}(fw/\int fw,gw/\int gw)\) 的上确界，等于 \(\tanh(\operatorname{osc}\log(f/g)/4)\)。上界从似然比两端点的概率优化得到，下界由集中在这两个近极值点邻域的终端权逼近。[Birkhoff–Hopf 的正核交比](https://ow3.math.rutgers.edu/~nussbaum/Pubs/evesonnuss1995.pdf)

一条具有固定内部场及时间输运的弧，令 \(a_\gamma=\prod_{k\in\gamma}\tanh\beta_k\)。从任意共同正终端权向前写条件转移，每一步的 TV Dobrushin 系数都受各自的 \(\tanh\beta_k\) 控制。因此整条弧的终端边际差至多 \(a_\gamma\)，对所有终端权有效。借助上一段的反向公式，弧核的对数交比振幅至多 \(4\operatorname{artanh} a_\gamma\)。

在时间圆上给定互不相交的两个连续支撑区间 \(I,J\)，两条间隔弧分别连接 \(I,J\) 的相邻端点，各含至少一个时间键。把沿两弧的乘积记为 \(a,b\)。固定 \(I\) 后，\(J\) 内的条件密度是内部权乘以两条弧的端点核。改变 \(I\) 时两个对数似然比相加，故 \(J\) 的条件总变差至多
\[
    B(a,b)=\tanh(\operatorname{artanh}a+\operatorname{artanh}b)
           =\frac{a+b}{1+ab}. \tag{1}
\]
终端权的论证也适用于反向走过的弧。对仅分别依赖 \(I,J\) 的实有界函数，由条件期望和振幅协方差不等式，
\[
 |\operatorname{Cov}_e(F,G)|\le
       \frac{\operatorname{osc}F\,\operatorname{osc}G}{4}\,B(a,b).
       \tag{2}
\]
两个单时刻相距 \(d\) 时，常时间系数给 \(a=q^d,b=q^{T-d}\)。在无场周期 Ising 链上，两个自旋的协方差恰好等于式 (1)，也允许各键耦合不同。这给出了包括绕回弧与分母在内的独立检查。

## 有效作用的远时混合导数

在两个保留链接 \(r,s\) 分别取单位虚四元数方向的左导数。单个归一化迹的这类导数绝对值至多一。记 \(C(r)\) 为能看到此保留链接的被积列。如果 \(r\) 是空间链接，四个空间面对应四列且彼此不同，单列对数权的一阶导数 \(F_{e,r}\) 支持在一个时刻，\(|F_{e,r}|\le\beta_s\)。如果 \(r\) 是时间链接，表中的直线互不共顶点，故最多涉及两列，\(F_{e,r}\) 支持在两个相邻时刻，\(|F_{e,r}|\le\beta_t\)。写 \(b(r)\) 为相应系数。

积分是在紧群上进行，有限体积允许对群变量求导并移入积分。对远离到既无共同原始面、各自时间支撑也互不相交的 \(r,s\)，原始局部指数项与同一被积指数的直接二阶导数均为零。剩余的是同一列上两个局部对数导数的协方差，
\[
 \partial_r\partial_s S_{\rm eff}
     =-\sum_{e\in C(r)\cap C(s)}\operatorname{Cov}_e(F_{e,r},F_{e,s}),
 \qquad
 \boxed{\ 
 |\partial_r\partial_s S_{\rm eff}|
       \le \sum_{e\in C(r)\cap C(s)}b(r)b(s) B(a_e,b_e).
 \ } \tag{3}
\]
每一项都条件于同一完整的剩余背景。两支撑的两条时间间隔弧决定 \(a_e,b_e\)。无共同被积列时式 (3) 的导数严格为零。该空间支撑和常数均与 \(L,T\) 无关。

## 与标准及十月 Wilson 裸耦合的关系

标准 \(SU(2)\) 基本表示取 \(\beta=4/g_0^2\)，单圈微扰 \(b_0=11/(24\pi^2)\) 给 \(\beta/\log(1/a)\to c=8b_0=11/(3\pi^2)\)。\(a\) 以已固定的参考尺度计量。单圈渐近是裸耦合和格距的关系，有限格距上还有可观测的标度修正。[Fingberg、Heller、Karsch 的 \(SU(2)\) 格点标度研究](https://arxiv.org/abs/hep-lat/9208012)

十月提交的公开 Wilson 指数也使用归一化迹，即 \(SU(2)\) 中的 \(\operatorname{ReTr}/2\)。工作组的 \(\beta_{\rm lgt}=\beta_{\rm submission}/2\) 换算用于不除表示维数的迹，式 (1) 使用的是 \(\beta_{\rm submission}\)。公开命题 \(\mathrm{WilsonRegularity.running}\) 只声明存在正斜率。固定提交的内部定理 \(\mathrm{zeroUp\_bound}\) 将同一个 \(\mathrm{Family.Makes}\) 的路径斜率确认为 \(11 C_A^{\rm code}/(24\pi^2)\)，对 \(p\) 一致。有限格点参数是路径的对角终点 \(\beta(N,p,N)\)，而 \(\mathrm{scale}(N)=\log(1/a_N)\)。[公开格点作用](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L25) · [工作组的有限律换算](https://github.com/yang-mills-group/YM/blob/319ecd5274241200b27bb5b143a59133fd670ea6/submissions/openai-20261028/checks/AcceptanceSpec.lean#L34) · [公开运行条件](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/ChallengeSpec.lean#L12) · [实际裸耦合端点](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Construction.lean#L38) · [端点及中间层的斜率定理](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Pert/Asymptotics/RawAxis.lean#L15) · [对数格距](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L115)

还可直接在主构造的运行条件上复核这一步。其中心值为 \(\widehat\beta_m=\bar\beta+\mathrm{slopeConstant}\cdot\mathrm{scale}(m)\)。对每个 \(\epsilon>0\)，最终对所有 \(N\ge m,p\) 有 \(|\beta(N,p,m)-\widehat\beta_m|\le\epsilon\,\mathrm{scale}(m)\)。取 \(m=N\)、除以 \(\mathrm{scale}(N)\)，参考常数项趋零。公开的 Wilson 家族原样取用这一 \(\mathrm{Family.beta}\)、周期和分母。[实际中心路径](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L79) · [运行误差条件](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L228) · [对外家族的逐字段等同](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/WilsonBridge.lean#L20)

该提交的正交颜色基满足 \(-\operatorname{Tr}(T_iT_j)=\dim(\mathrm{rep})\delta_{ij}\)。在二维基本表示可选 \(T_i=i\sigma_i\)（\(\sigma_i\) 为 Pauli 矩阵），括号常数为 \(\pm 2\epsilon_{ijk}\)。每个 \(\operatorname{tr}(\mathrm{ad}(T_i)^2)=-8\)，按源码定义求和再除以李代数维数，给 \(C_A^{\rm code}=8\)。因此该表示的斜率正是 \(11/(3\pi^2)\)。直接把常用 \(\operatorname{Tr}(t_it_j)=\delta_{ij}/2\) 下的 \(C_A=2\) 代进该源码会差四倍。这里的 Pauli 矩阵换算是根据源码定义所作的解析计算。[颜色内积、伴随 Casimir 与斜率定义](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Colors.lean)

对于偶周期盒，取两弧的物理长度均至少为固定 \(\ell>0\)。若 \(\beta/\log(1/a)\to c<1/2\)，则
\[
 -\log \tanh\beta=2\operatorname{artanh}(e^{-2\beta}),\qquad
  \frac{-\log\tanh\beta}{a}=a^{-(1-2c)+o(1)} .
\]
这里 \(1-2c=1-22/(3\pi^2)\simeq0.256978\)。所以 (3) 的每个远时项至多为 \(2b(r)b(s)\exp[-\ell a^{-(1-2c)+o(1)}]\)，可以吸收任意固定次数的 \(1/a\) 因子。几何也与实际十月提交一致。该构造的 \(\mathrm{Schedule.period\_four}\) 与 \(\mathrm{side\_four}\) 保证每个实际四维盒的格点边长都是 4 的倍数，即使各级细分因子为奇数也可应用此着色。所得结论适用于整个基本表示 \(SU(2)\) 构造序列上，被积列对剩余有效作用的局部响应。[十月源码的边长四整除定理](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L74)

## 连续链的额外信息与再消元障碍

四元数 Haar 积分给单个中间时刻的精确消元公式。用时间平移后的单位向量 \(x,y\) 表示两端，令 \(D(r)=2I_1(r)/r,\ D(0)=1\)，则
\[
  \int_{S^3}e^{(\beta x+h+\beta y)\cdot z}\,dz
       =D(|\beta x+h+\beta y|).
\]
在 \(h=0\) 时，对两步核取最优任意终端权的 TV 系数是 \((D(2\beta)-1)/(D(2\beta)+1)\)，端点为一组反足向量即可达到交比上确界。其距 1 约为 \(4\sqrt\pi\,\beta^{3/2}e^{-2\beta}\)，比通用两步乘积多出一个 \(\beta^{3/2}\) 量级的改善。零场无限时间链的实际基本角色传播因子更是 \(I_2(\beta)/I_1(\beta)\)。对真实 Wilson 的时变 \(h_t\) 尚须另证一致的改善。[单链角色及 Haar 积分](../columns/README.md) · [修正 Bessel 函数渐近](https://dlmf.nist.gov/10.40)

若先选各 \(x_t\) 的中心商代表 \(u_t\in S^3/\{\pm1\}\)，写 \(x_t=z_tu_t\)，则条件符号 \(z_t=\pm1\) 构成精确的周期 Ising 链，场为 \(H_t=h_t\cdot u_t\)，键为 \(J_t=\beta_t u_{t+1}\cdot R_tu_t\)。以 \((-1,+1)\) 为矩阵指标，除去与自旋无关的因子，每步的正矩阵为
\[
  A_t=\begin{pmatrix}v_t&1\\ u'_t&u'_tv_t\end{pmatrix},
  \qquad u'_t=e^{2H_t},\quad v_t=e^{2J_t}.
\]
点或键 score 在对应步逐元素乘入矩阵后，周期迹和四次这类积直接给协方差。附带程序支持有理 Boltzmann 比的精确运算，另以完整 \(2^8\) 枚举复核了一个点–键协方差 \(15672454144/493381212921\)。选取无场、非均匀正耦合时，所有点–点距离都精确复现式 (1)。符号条件化还留下中心商代表的协方差。例如无限零场链上 \((x_t\cdot n)^2\) 的条件符号方差恒零，但它与 \(d\) 步外同一探针的连通关联为 \(\frac1{16}[I_3(\beta)/I_1(\beta)]^d\)。这提示哪一项应在接续估计中保留。[精确 \(2\times2\) 条件矩阵与几何复算](column_elimination.py)

对任意 \(\beta_s=\beta_t>0\)，还可证明第二种颜色已经不能按同一独立列方式消元。取 \(L\ge6\)，选被积 \(x\) 链 \(e\) 的起点为 \((0,0,1)\)。令 \(r_\pm\) 是以 \((0,\pm1,1)\) 为起点的正 \(x\) 链，两链属于同一剩余颜色，二者能看到的被积列的交集恰为 \(\{e\}\)。除求导用的链接外，保留背景取单位元并在单位元评价。沿同一单位虚四元数 \(n\) 转动 \(r_+,r_-\)，两个 score 各为符号乘 \(\beta_s N(x_t)\)，其中 \(N(x)=x\cdot n\)。这是因为每个保留边各自只通过与 \(e\) 共有的一个面影响此列。两条保留边之间没有原始共同面。

在此背景 \(h_t=4\beta_s(1,0,0,0)\)，\(R_t=I\)。记 \(\mathcal T=e^{h\cdot x/2}K_\beta e^{h\cdot x/2}\)。其时间卷积 \(K_\beta\) 的所有 Fourier 乘子 \(I_{j+1}(\beta)/I_1(\beta)\) 均正，故 \(\mathcal T\) 为半正、单射的紧算子。反射垂直于实轴的 \(n\) 坐标保持此链并使 \(N\) 变号。于是对 \(0<d<T\)，混合 Hessian 绝对值为
\[
 \beta_s^2\,
 \frac{\operatorname{tr}(\mathcal T^{d}N\mathcal T^{T-d}N)}
      {\operatorname{tr}(\mathcal T^T)}>0 .
\]
分子是 \(\mathcal T^{d/2}N\mathcal T^{(T-d)/2}\) 的 Hilbert–Schmidt 范数平方，严格正来自两个正幂的单射与稠密值域以及 \(N\ne0\)。等时时它是严格正的方差。这给出了任意时间距的同色相互作用见证。后续分块必须处理有效作用的这些项，保留层的动力学仍未由式 (3) 控制。

~~~bash
python3 -B -m scalar.column_elimination
~~~
