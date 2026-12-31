# 沿总能壳平滑，去掉读数的正则性要求

2026-12-17。RT83–95。加强 [RT58–71](SWAP.md)，这里不需要普通 S1 或标签的任何输入。仍为四维等边 Wilson，\(8\mid L,\ \beta\to\infty,\ \beta=O(\log L)\)，沿用 [RT46](CUT.md) 的 \(q\) 取值。用 \(\sigma\) 表示交换头两份。任一偶数 \(n\ge2\)，\(T_n\) 按 [RT1](MATCH.md) 均匀重配，固定中央色或每对另外独立均匀抽色。特别 \(n=2\) 固定色仍是原 (29)。记
\[
 D_0=qL^3,\qquad
 \epsilon_{\rm box}=E_{\mu,\kappa}(1-\chi_{\rm box}) .
\]
在 \(q=\sqrt\beta\) 档有 \(\epsilon_{\rm box}\le e^{-cL^4/\beta^5}\)，在另用 DA 单盒的 \(q=(1+\log\beta)^{C_1}\) 档有 \(\epsilon_{\rm box}=o(\beta^{-A})\) 对每个固定 \(A\) 成立。后式只用 RT51 的大盒证明和坏帽体积比例，不对全格取成功交集。

有固定 \(c,C>0\)，对 \(m\ge1\)，所有逐场有界的有限实列 \(v\) 满足
\[
 \boxed{\quad
 \sigma v=-v\quad\Longrightarrow\quad
 \langle v,T_n^m v\rangle
 \le C\left[\epsilon_{\rm box}+e^{-cD_0}+{e^{C D_0}\over m}\right]
                                      \|v\|_\infty^2 .
 \quad}                                                           \tag{RT83}
\]
这里的上确界取逐场欧氏列范数。特别取 \(q=\sqrt\beta\)，对充分大 \(C'\) 有
\[
 \sup_{n\ {\rm 偶},\ m\ge\exp(C'\sqrt\beta L^3)}
   \big(\Gamma_m^{(n)}+\langle Jh,T_n^m Jh\rangle\big)
       \le C e^{-c\sqrt\beta L^3}.                                \tag{RT84}
\]
这条不需要 \(p(1)\) 的上端、点规不变性或读数只用空间片，标签只需 \(p_j\asymp1/M_{\rm lab}\)。费用与 \(n\) 无关。它仍是由 \(L^\infty\) 控制的弱式，不能给所有壳上的正谱加隙。以下给出证明。

## 1　把交换末点改成严格互换

RT62 的原末点为 \((g\cdot V',g^{-1}\cdot U)\)，\(a\cdot W\) 表示点规作用。追加按预定次序逐点撤销两份点规的路径。对每个点只需 RT59 后的两张局部对数图，选取只依赖 \(g\) 的单位分解。一次只动一处点规，两个相邻片段的端点相同，累计 \(O(V)\) 项。固定 \(g\) 时每段映射均为
\[
       Z=(a\cdot V',d\cdot U),\qquad
   (a_x,d_x)=(g_x,g_x^{-1})\ \text{或 }(1,1)                        \tag{RT85}
\]
（当前点例外），处处保 Haar 与总作用。没有流修正。换元后 \(\kappa_{X_0}(g)=\kappa_Z(k)\)，其中
\(k_x=a_x g_x^{-1}d_x^{-1}\)。这是对候选点规作 \(h_x\mapsto a_xh_x^{-1}d_x^{-1}\)，逐边错配保持，分母相同。非当前点上 \(k_x=g_x\) 或 \(g_x^{-1}\)，均保 Haar。对当前点给其余点后，单点条件密度至多 \(C(1+\eta)^3\)，证法同 RT49。先对当前点用这个上端，再积分其余点的边缘密度。因此
\(\int \kappa_{X_0(Z,g)}(g)\,dg\le C(1+\eta)^3\)。
其它导数与 RT65 的处理相同。由此 RT64 左边可用**任意** \(w\)，不再假设点规不变。

还有一个可用的弱化。RT64 对 \(f_\circ\) 的有限阶导数其实只要求**沿总作用的切向**。确切地说，若在
\(|D P|>0\) 内，以未缩放原球右架正交投到 \(P\) 水平的切空间，所得场为 \(T_i\)。假设 \(f_\circ\) 光滑、范数至多一、在 \(|D P|\le\delta\) 为零，所有至某固定阶的 \(T_{i_1}\cdots T_{i_j} f_\circ\) 范数至多 \((V\beta/\delta)^{C_j}\)，其中 \(0<\delta<1/2\)。则 RT64 的右边至多改为
\[
               e^{C D_0}(V\beta/\delta)^C \sqrt{\langle w,G w\rangle}.
 \tag{RT86}
\]
原因是 RT67 和 RT27 只沿基本切向场作有限次分部。每个有效 \(F_t\) 在 \(\chi_Q\) 支撑的一个开邻域上精确保 \(P\)。因此 RT65 中反向拉到 \(X_0\) 的所有这类场仍切向。将拉回场按右架原分量展成 \(T_i\) 的和，系数就是未投影的原分量，因为该场已经切向。其任意预选有限阶导数为多项式。若在 \(|D P|\ge\delta\) 处微分投影矩阵，分母至多再付 \(\delta^{-1}\) 的固定幂。\(f_\circ\) 的非零导数只在此处。允许按所有架指标直接求和，每次至多 \(24V\) 项，阶数固定。对于输出场 \(Z\) 不必对整体 RT65 做切向投影，分部所用的基本场本身光滑并处处切向。这证明 RT86。

## 2　保 Haar 的基本流

以下只在固定两份上，原场的力写 \(g_i=D_i P\)，架指标共 \(24V\) 个。取基本场如下。

* 每一根同份边，在外部固定六钉四元数 \(s_e\) 下，取任一标准四元数基向量 \(a\)，以
\[
           \dot U_e=*(U_e\wedge s_e\wedge a)                       \tag{RT87}
\]
为速度，星号是定向欧氏四维 Hodge 星。它是固定斜矩阵作用在 \(U_e\) 上的旋转，固定 \(s_e\cdot U_e\)，保该球 Haar。原 SH7–9 的同根 \(X_{ij}=g_jD_i-g_iD_j\) 可用这四个场作系数线性组合。实际球速度是六钉在切超平面上的投影与剩余一根切架向量的三维交叉积，差至多一个定向符号。将该切架向量按四元数基分解即可，系数光滑，**无需除六钉或力**。
* 每个中央色同名对取所有跨份 \(X_{ij}\)。未缩放球速度中 \(\sqrt\beta\) 与 \(\beta^{-1/2}\) 约去。跨份导数对易，故其 Haar 散度 \(D_i g_j-D_j g_i=0\)，并且 \(X_{ij}P=0\)。

每个这样的场 \(Y\) 的流 \(\Psi_t^Y\) 保 \(\mu\)，只动对应单根或同名对，且精确保基本条件域。若对应投影为 \(P_Y\)，则
\[
 \|w-w\circ\Psi_t^Y\|\le2\|(1-P_Y)w\|
                     \le2\sqrt{\langle w,G w\rangle}
              \quad(t\in\mathbb R).                               \tag{RT88}
\]
这里 \(P_Y\) 仅在本式表示相应单投影。直接在两项中减去 \(P_Y w\)，用保测即可。同根的原 \(X_{ij}\) 本身未必保 Haar，所以特取 RT87 作为可迭代的基本流。

## 3　小范围内的定量切向张成

在两份上用 RT67 的 \(u_{r,x}\)，令
\(\mathcal O_\delta=\{\min_{r,x}u_{r,x}>\delta\}\)，\(K_0=V\beta/\delta\)。
这里 \(\delta\) 允许指数小。存在 \(O(V)\) 个基本场或其嵌套李括号 \(Y_j\)，长度、每个支撑半径和各固定阶导数上端均有固定界，且
\[
 \inf_{\substack{\xi\perp \nabla P,\ |\xi|=1}}
                 \max_j|\langle Y_j,\xi\rangle|
              \ge K_0^{-C}\qquad\text{在 }\mathcal O_\delta.       \tag{RT89}
\]
为证此式，逐点把 \(\xi\) 按 RT67 分解。架从实际球速改为 \(D_i\) 至多付 \(\sqrt\beta\)。每个 \(t_j^{r,x}\) 至多 \(\delta^{-1}\)。余项的 \(O(V)\) 个系数分别沿至多 \(C L\) 个粗格步走，每一步用 RT29，局部系数含至多两个逆力，未缩放架下 \(X_{ij}\) 的大小有固定上端。每一局部所需的跨份或同份 \(X_{ij}\) 用 SH7–9 的**括号恒等式**表达。每次把 \([aY,Z]\) 写成 \(a[Y,Z]-(Za)Y\)，SH8 的逆有逐点上端，字长只与固定半径有关。再把同根基本场代为 RT87。由 Jacobi 可取左端逐次作用的嵌套括号。所有新系数及所需阶导数至多 \(\beta\) 的固定幂。整格只需固定局部词表的格平移，故所用 \(Y_j\) 的不同项为 \(O(V)\)。展开 \(\xi\) 的系数绝对和至多 \(K_0^C\)。与 \(\xi\) 自己配对得 RT89。没有用到高阶 Bracket 的逆矩，只在好集内用逐点小分母。

将 RT89 换为固定次数的真正流。对
\([Y_1,[Y_2,\ldots,[Y_{l-1},Y_l]\ldots]]\)
考察
\[
   (\Psi_{t_1}^{Y_1})_*\cdots(\Psi_{t_{l-1}}^{Y_{l-1}})_*Y_l .
\]
在零处的全混合导数是所求括号乘一个符号。每个 \(t_i\) 在 \(0,\varepsilon\) 作一次差分并除 \(\varepsilon\)，误差 \(O(\varepsilon)\)，因为各原球速度的任意预定有限阶导数一致有界且这些局部运算只用固定维数。取 \(\varepsilon=K_0^{-C_3}\) 的固定大幂。收齐差分中所有推前场 \(Z_j\)，共有 \(J\le C V\) 个，RT89 对它们仍成立，只扩大固定指数。每个 \(Z_j\) 的流是一个基本流被固定多次基本流共轭，仍保 \(\mu\) 和 \(P\)。

## 4　平滑只沿守恒方向进行

取足够大的固定 \(C_4\)，\(\tau=K_0^{-C_4}\)。在 \((-1,1)^J\) 用一份固定光滑紧支撑概率密度的乘积 \(d\nu(\theta)\)。令
\[
      A_\theta z=\Psi^{Z_J}_{\tau\theta_J}\cdots
                        \Psi^{Z_1}_{\tau\theta_1} z,\qquad
      \mathcal S v(z)=\int v(A_\theta z)\,d\nu(\theta).
\]
由 RT88 对基本流乘积直接望远镜，包括各自共轭和逆，
\[
       \|(I-\mathcal S^*)w\|\le C V\sqrt{\langle w,Gw\rangle}.
       \tag{RT90}
\]
这是对任意 \(w\) 的二范估计。保 \(\mu\) 的前缀只用作酉乘法，没有假设它与 \(G\) 对易。

对任意光滑 \(\|v\|_\infty\le1\)，在 \(\mathcal O_\delta\) 上有
\[
       |T_{i_1}\cdots T_{i_r}\mathcal S v|\le K_0^{C_r}           \tag{RT91}
\]
对每个预定的固定阶成立。下面核对常数不因乘积中的 \(J\) 而指数增长。

按未缩放球右架，在 \((z,\theta)\) 处记
\(B=D_\theta A_\theta z:\mathbb R^J\to T_{A_\theta z}\)，这里的 \(D_\theta\) 用普通实导数。每列除 \(\tau\) 后等于原 \(Z_j(z)\) 加 \(O(J\tau)\) 的误差，用环境四元数坐标比较即可。各时段的一次空间变分范数至多 \(e^{C\tau}\)，链长 \(J\) 只给 \(e^{C J\tau}\)。任意固定高阶导数在复合时同阶线性项同样受控，新增低阶项逐步求和，按阶归纳为 \(J\) 的固定多项式。把 \(\theta\) 也作为不变的附加坐标可同时控制混合导数，每一步联合映射的一阶范数仍是 \(1+O(\tau)\)。据 RT89 及算子范数扰动 \(O(J^{3/2}\tau)\)，\(\tau^{-1}B\) 至少有 \(24V-1\) 个奇异值 \(\ge K_0^{-C}\)。总作用守恒只许这么多个，且 \(|\nabla P(A_\theta z)|\ge c\delta\)，由 \(P\circ A_\theta=P\)、空间变分上端及起点 \(|D P|\ge\delta\) 可见。

写 \(n_0\) 为像点的总作用单位法向量。用
\[
       b_i=B^*(BB^*+n_0 n_0^*)^{-1}\,(D_z A_\theta)T_i(z).
\]
右端最后一个向量切向，故 \(B b_i=(D_z A_\theta)T_i(z)\)。所有预定固定阶的 \(b_i\) 及其空间和参数导数至多 \(K_0^{C_r}\)。这是因为求逆时每个新增导数只添一次逆，指标求和次数由阶数决定。于是 \(T_i[v(A_\theta z)]=b_i\cdot\partial_\theta[v(A_\theta z)]\)。在 \(\theta\) 上分部将导数移给 \(b_i\) 和概率密度，再逐阶重复。每个有限阶指定参数导数的乘积密度一范只受该阶控制，其余坐标积分为一。至多 \(J^r\) 项可以收入 \(K_0^{C_r}\)，得 RT91。未对 \(v\) 作任何逐点正则性假设来取常数。

取光滑 \(\chi_\delta\) 为各 \(u_{r,x}^2/\delta^2\) 的非降截断乘积，任一比值 \(\le 2\) 为零，全都 \(\ge4\) 为一。各固定阶导数至多 \(K_0^{C_r}\)，且
\[
   E(1-\chi_\delta)\le C V(C\delta)^{b^4},\qquad
   f_\circ=\chi_\delta\,\mathcal S v
       \ \text{满足 RT86 的切向要求}.                            \tag{RT92}
\]
首条是 SH11 的小球界。\(f_\circ\) 非零处的梯度法向可定义，截断的切向导数至多再付 \(\delta^{-1}\) 的固定幂。对每个固定有限格和光滑 \(v\)，该函数全空间光滑；所用统一费用只涉及其切向导数。

## 5　任意有界读数与任意偶数份

取 \(\delta=e^{-D_0}\)。对光滑 \(\|v\|_\infty\le1\) 和任意双份 \(w\)，先把 \(v\) 换成 \(\mathcal S v\)。RT90 作用于 \(w-w\circ\sigma\)，因 \(G\) 与交换对易，误差至多 \(C V\sqrt{\langle w,Gw\rangle}\)。再插入 \(\chi_\delta\)、\(\chi_Q\)、\(\chi_{\rm box}\)。误差至多
\(C(\epsilon_{\rm box}+e^{-cD_0})^{1/2}\|w\|\)，用原两份边缘和截断概率即可。这些截断均按**同一起点**放置。RT86、92 后得到
\[
 \|w-w\circ\sigma\|_{L^1(\mu)}
 \le e^{C D_0}\sqrt{\langle w,(I-T)w\rangle}
       + C(\epsilon_{\rm box}+e^{-cD_0})^{1/2}\|w\| .              \tag{RT93}
\]
左边对向量取欧氏一阶矩。确实先对所有光滑单位列的配对取上确界，光滑热流可逼近其余有界列并保上确界。右端从 \(G\) 改为 \(I-T\) 使用 SH5 中 \(w'=P_{\diamond,C}(K\otimes K)w\)，同时有
\(\|w-w'\|^2+\langle w',G w'\rangle\le C\langle w,(I-T)w\rangle\) 且 \(\|w'\|\le\|w\|\)。平方前的另两项误差由 \(\|w-w'\|\) 收取。

在 \(n\ge4\) 份中，先固定其余场，把 RT93 用于任意一对，再以 Cauchy 合并。由
\(\sigma_{12}=\sigma_{1l}\sigma_{2l}\sigma_{1l}\)
及乘积律的置换不变，
\[
 \|w-w\circ\sigma_{12}\|_1
  \le 2\|w-w\circ\sigma_{1l}\|_1+\|w-w\circ\sigma_{2l}\|_1 .
\]
对 \(l\ge3\) 平均，按 RT1 的 \(p=1/(n-1)\) 得
\[
 \|w-w\circ\sigma_{12}\|_1
 \le e^{C D_0}\sqrt{\langle w,Hw\rangle}
       + C(\epsilon_{\rm box}+e^{-cD_0})^{1/2}\|w\| .              \tag{RT94}
\]
这一步去掉了只保留配对 \(\{1,2\}\) 所损失的 \(n-1\)。若先对每对再取随机色，RT93 对各色成立，先平均再作 Cauchy 即可。

对反对称 \(v\) 取 \(w=(I+mH)^{-1}v\)。此时
\[
 2\big(\|w\|^2+m\langle w,Hw\rangle\big)
   =\langle v,w-w\circ\sigma_{12}\rangle
   \le \|v\|_\infty\|w-w\circ\sigma_{12}\|_1 .
\]
由 RT94 再作平方吸收。RT2 在一步给 \(I-T_n\succeq cH/(1+H)\)，故
\[
       T_n^m\preceq C\big[(I+mH)^{-1}+m^{-1}I\big].
       \tag{RT95}
\]
这证 RT83。最后对整张 \(B=e_{A_1}\wedge e_{A_2}\) 使用一次 RT83，逐点列范数至多一，末端换序有负号；按 RT71 的归一化得到 RT84。这里先合成整张表才取上确界，没有按 \(M_{\rm lab}^2\) 个坐标分别计坏集。

