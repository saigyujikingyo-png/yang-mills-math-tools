# 第 178 轮狄拉克　沿同一总作用层过隙的双向判据

2026-12-17。只在[原式 (29)](../physical-stride168/INPUT.md) 的固定两份上计真次数。沿 [DE1–2](../physical-entire177/README.md) 的历史，不设 \(R_c\) 上端，不用 DE11，不加新副本。下文 DP 编号。

**原史直接结论见[第十一节](#十一原史的不分带结论)的 DP111。** 任意固定 \(0<\eta<1\)，若原作用比热小于 \(c_\eta X^2\log v_0\)，则原号 \(h\) 和一只有界标量 \(b_D\) 在单份 \(1-K\) 正窗 \((0,v_0^{-1+\eta}]\) 的投影平方合计至少 \(c_\eta v_0^{-\eta}\)。若比热上端为任意固定倍 \(X^2\)，窗可缩到 \(C/v_0\) 且检出质量有固定正下端。这项结果不设分带、名单、密度平台或双份慢的额外前提。裸维数会受到 [AG1–4 的极稀有壳](../physical-angle160/README.md) 干扰，投影质量是这里保留的关键量。

**回到原 (29)。** DP113–115 给另一张无 \(R_c\) 充分判据。原作用比热为 \(o(X^2\log v_0)\) 时，只须在七批扫描中查两只读数各一个时刻的自相关，减去给作用的条件均值平方。若 \(C_h(m_A)=o(1)\)、\(C_{b_D}(\lfloor v_0^{1-\eta}\rfloor)=o(v_0^{-\eta})\)，则 \(1-\Gamma_{m_A}\) 有固定正下端。没有从热史假定这两项已小。

**本轮的几何结果。** 对给定总作用，按第一份的作用从左到右摆放质量。允许把一部分质量从一处配到另一处。经过 \(y\) 的各笔质量一律相加，**相加后才平方**，再除以该处两份作用密度的乘积。在 DP22 的密度区域内，这项积分对真实 \(n\) 步至多 \(C n\)，在 DP25 的时长内只损失指数小的端点质量。反过来，若给积分的每一点另乘
\(1+\kappa_n(y)+\kappa_n(s-y)\)
仍不超过 \(C n\)，那么能配出正量的不同读数就有真实固定下降。这里 \(s\) 为两份作用之和，\(\kappa_n\) 只是一份场、一个指定标量、扣尽角向固定投影的自相关积分。没有要求角向谱隙。对硬号可直接用有符号的 DP33，若能由两份作用近似读出，直接用无修正项的 DP34–36。上下端都来自同一张 Wilson 面表。

* [一至三](#一同史和计量) 构造沿作用坐标移动的速度。用原投影允许的方向复合时，每一条微分算子乘积只有一次机会微分标量权，并且带 \(V^{-1/2}\)。在作用密度低至 \(\exp(-c_* V/\beta^2)\) 的地方，所需局部力和逆矩仍有统一条件上端。
* [四至五](#四真实端点的穿越量) 给双向判据。穿越量只读两个端点，路线可以交叉、接续和反向，成本计重叠。没有把单次投影接成假想的逐层独立重抽。
* [六至七](#六单份去向和分开的作用带) 在 DE57 的分带支上给 DE11 的新充分条件、离带概率的必要下端及等间距时的锋利检验。以 \(\sqrt V\) 为单位，中心间距 \(D\)，各间隙内的边缘密度约为 \(\delta/(MD)\) 时，真实过隙还要支付来自**伙伴和同一总作用层**的因子 \(D/\delta\)。
* [八](#八整批三球的反查) 给符合大量独立三球、逐对条件、单份涨落、DE11、全函数一步比较及无反对称固定根的反查。单份首达为 \(D^2/\delta\) 阶，真实降半为 \(D^3/\delta^2\) 阶。该例保留整批条件三球，外部和角向运动没有原 Wilson 几何。
* [九](#九回到原场逐个定位慢角向方向) 回到纯 Wilson 场。若相邻间距很接近、间隙有文中的密度下端，足够长时仍无下降，几乎每一隙都须有平移与点规不变的正低角向谱，且都由同一个不读号的局部和检出。
* [十](#十不设带形时稠密去向必须在哪里付费) 在原号有按箱名单、时钟满足 DP84 时，把稠密去向变成单份角向费用至少放大 \(k^2\) 倍的必要条件。另在 \(D^2=o(\log v_0)\) 的分带支上，从原场涨落和短时稳定直接证几乎每隙都有正低角向方向，不用 DP53、DP84 或双份慢的前提。

未证明原历史落在分带支，也未证明 \(\kappa_n\) 对所需穿越质量足够小。没有无条件排除 DE11 的稠密去向，没有推出 \(1-\Gamma_{m_A}\) 一致正下端或四维质量间隙。

## 一　同史和计量

取 [CT1、2](../physical-contact176/INPUT.md) 的普通 S1 无界支。在 \(u_j(4,8,32)\) 读
\[
 X=K_j(1)^2/K_j(2)\longrightarrow\infty,\qquad
 X[K_j(1)K_j(3)/K_j(2)^2-1]=O(1),\qquad v_0=XL^2\log X .
 \tag{DP1}
\]
工作方盒 \(L a_{\rm lat}=16u_j,\ 8\mid L,\ L\ge X^4,\ V=L^4\)。同一原提取、指定支撑相、第一根一份、全 Gauss 迹、通量与平移动量标记、重数、共同四体积减法。先定有限物理前缀、几何及精度，在同史充分晚参考外盒取相容充分细格，再扩外盒，最后增长物理层。沿用 \(\beta\to\infty,\ \beta=O(\log L)\)。物理传递首根归零、方盒一周为一，\(c=\log(\operatorname{Tr}T^{\rm phys}_1/\operatorname{Tr}T^{\rm phys}_2)\)。以下估计不含 \(1+Xc^2\)。

四维基本 \(SU(2)\)，单位三球、正边概率 Haar，逆向取逆，每张正向面一次，实部为半迹。写
\[
 Y=\beta\sum_p(1-\operatorname{Re}P_p),\quad
 \rho=e^{-Y}dU/Z,\quad x=Y/\sqrt V,\quad p(x)\,dx=x_\#\rho,\quad
 D_i=\beta^{-1/2}\partial_i,\quad f_i=D_iY,\quad
 \delta_\rho=D_\rho^*,\quad H=\delta_\rho D .
 \tag{DP2}
\]
\(\partial_i\) 用速度 \(v U_e\) 的正交右不变架，\(i\) 含根与方向。用 \(D\) 作带宽时不带指标。\(A=A(U_{-L/8},U_{L/8})\) 读两张完整空间片，\(h=e_A\) 为正交单位向量，\(p_j=\rho(A=j)\in[3/(4M),5/(4M)]\)，\(M=X+O(1)\)。\(m_A\) 为平稳的 \(e^{-vH}\) 辅助扩散首次以至少 \(1/4\) 的概率前后异号的整数。沿 [DK15](../physical-dirac170/SHELL.md)、[RT83–95](../physical-return171/SMOOTH.md)，
\(m_A\gtrsim v_0,\ \log m_A=O(\sqrt\beta L^3)\)。

真次数 \(n\) 只计独立同参启动的 \(U,Z\) 和以下核。中途不重抽伙伴。
\[
 \begin{split}
 K&=Q_0Q_1Q_2Q_3Q_2Q_1Q_0,\quad T=(K\otimes K)P_{\diamond,C}(K\otimes K),\\
 {\sf A}&=\sum_e(1-Q_e),\qquad
 {\sf A}_2={\sf A}\otimes1+1\otimes{\sf A},\quad
 G={\sf A}_2+\sum_{e\in C}(1-P_{\diamond,e}),\\
 D_n(W)&=\langle W,(1-T^n)W\rangle,\qquad
 \mathcal L_n=1-\Gamma_n,\qquad Jh=h(U)-h(Z).
 \end{split} \tag{DP3}
\]
\(Q_e\) 给外部和本根六钉内积后重抽角，数字下标指按 [SC2](../physical-scales159/README.md) 的整色。预定中央色 \(C\)，其中每对同名边保留**各自那一对**的六钉内积之和。记第二份作用坐标 \(z=Y(Z)/\sqrt V,\ s=x+z,\ q_s(y)=p(y)p(s-y)\)。总量积分为 \(ds\,dy\)，\(q_s\) 不除层质量，\(\partial=\partial_x-\partial_z\) 是固定 \(s\) 后对 \(y=x\) 的导数。给 \(x,z\) 后两份仍为各自的独立条件律。以下条件式均为相应密度几乎处处的式子。

由 [SH5、6](../physical-shell169/DUAL.md)，对任意整数 \(n\ge1\)
\[
 D_n(W)\asymp\min_u\{\|W-u\|^2+n\langle u,G u\rangle\},\qquad
 D_n(Jh)\asymp\mathcal L_n .
 \tag{DP4}
\]
第一式的范数是双份平衡二范，可取 Hilbert 列。第二式的 \(\Gamma_n\) 是 (29) 归一反对称列 \(b_{ij}\) 的平均，按原序扣换序。确实 \(e_i-e_j\) 和 \(e_i\wedge e_j\) 在有序号对上各自都只把同号对合并成零，其余点互异，各自的非零差平方有绝对上下界。再用 \(p_i p_j\asymp M^{-2}\) 即得双向。任意 \(W\) 的 \(D_n(W)\) 自动等于 \(D_n((1-\mathbf1_{\{1\}}(T))W)\)。不作逐层固定空间恰好一维的假设。

## 二　作用坐标的速度及其条件矩

### 1　每处只用有限个时间边

沿 [SH10–13](../physical-shell169/DUAL.md) 取足够大的固定整数 \(b\)，每一细点 \(a\) 取 \(I_a\) 为起点 \(4\lfloor a/4\rfloor+4j,\ j\in\{0,\ldots,b-1\}^4\) 的时间边及其三方向。令
\[
 u_a^2=\sum_{i\in I_a} f_i^2,\quad
 R_a=\sum_{i\in I_a}\frac{f_i}{u_a^2}D_i,\quad
 R=V^{-1/2}\sum_a R_a,\quad
 d_a=R_a^*1,\quad d=R^*1=V^{-1/2}\sum_a d_a .
 \tag{DP5}
\]
从此将 \(R,d\) 在这张时间边网的 \(4^4\) 个格平移版本上取算术平均，展开时每次只用其中一版。\(R_a Y=1,\ Rx=1,\ Rh=0\)，末式指沿时间边的分布导数。在 \(u_a=0\) 处随意定义。SH11 的私边为沿第一空间轴平移一格的平行对边，给其余原边以后私边相互独立，每根只进一根所选时间边的力。把该力投影到既有单位长度又与私边六钉方向垂直的一行后，密度有绝对上端。故
\[
 \Pr(u_a<r)\le(Cr)^{b^4},\quad
 E|d|^2\le C,\qquad E|d|^4\le CV^2,\qquad E|Rd|\le C .
 \tag{DP6}
\]
逆矩用任意 \(k<b^4\) 的 \(E u_a^{-k}\le C_{b,k}\)。力的任意固定阶矩由逐根分部给出，正阶指定导数由局部 Wilson 面给出。\(d_a\) 的不同处只在有限邻域内有非零内积，因为 \(E d_a d_l=E R_a d_l\)，远处为零。这给第二式。第三式只用逐项四范和三角。末式用 \(Rd=V^{-1}\sum_{a,l} R_a d_l\) 的有限重叠。可先以 \(u_a^2+\varepsilon^2\) 替分母，再按逆矩收敛。下文只要固定阶，取 \(b\) 使 \(b^4\) 大于所有所需的 \(O(1+b)\) 阶。

写 \(\bar d(x)=E[d\mid x]\)。由对 \(R\phi(x)\) 与 \(R(d\phi(x))\) 分部有
\[
 p'=-p\bar d,\qquad p''=p\,E[d^2-Rd\mid x],\qquad
 \operatorname{Var}(d\mid x)=(\log p)''+E[Rd\mid x].
 \tag{DP7}
\]
前两式先按分布导数，右边在 \(L^1\)，故 \(p\) 有 \(C^1\) 版本且 \(\|p\|_\infty+\|p'\|_\infty\le C\)，末式在 \(p>0\) 上。作用范围在 \([0,12\beta\sqrt V]\)。内点确有 \(p>0\)。取单位虚四元数 \(\mathfrak i\)，各边
\(U_{a,i}=\exp(\mathfrak i t\,((\sum_{j<i} a_j)\bmod 2))\)，\(0<t<\pi\)。
各面角为 \(\pm t\)，\(x=6\beta\sqrt V(1-\cos t)\)，沿曲线导数非零。局部正密度坐标给该点邻域内的正下端。

### 2　很小的作用密度处仍可分部

下述条件估计用于排除“中间穿过一处低密度就要除以一个极小数”的损失。设 \(B\ge0\) 是固定格距邻域内有限项的和，每项为若干 \(1+|f_i|\)、\(1+u_a^{-1}\) 的固定幂的乘积，另可含
\[
 1+w_e,\qquad w_e=\beta(|s_e|-s_e\cdot U_e) ,
 \tag{DP8}
\]
其中 \(s_e\) 是六钉合向量。所有涉及的 \(u_a^{-1}\) 的总次数乘 16 小于 \(b^4\)。也可取这类 \(B\) 的任意确定凸平均。存在固定 \(\xi>0\) 使
\[
 p(y)E[B\mid x=y]\le C p(y)+C e^{-\xi V/\beta^2}.
 \tag{DP9}
\]
常数只随固定邻域和次数变，不随作用位置、格长和裸值变。

**证明。** 固定含所有力的根、所需私边及 DP8 各根的一小块，允许再把邻域扩大固定格距。给块外任何值后，块内原条件律下 \(E B^4\le C\)。SH11 的私边证明在给定外部后照用，力矩用块内根的分部，\(w_e\) 给外部的密度为
\[
 q_a(w)\ \propto\ e^{-w}\sqrt{w(2a-w)}\,\mathbf1_{0<w<2a},\qquad a=\beta|s_e|.
 \tag{DP10}
\]
\(a=0\) 时取零。\(a\le2\) 时有界，\(a\ge2\) 时约去 \(\sqrt{2a}\) 后归一分母有绝对下端，故 \(E e^{w_e/2}\le C\)。各乘积用 Cauchy 或 Hölder。正阶导数的有界因子可事先换成常数。

另在远处留 \(N\asymp V\) 根互不共面、与小块无共面的边作独立余量，记 \(W\) 为小块和余量以外的资料。可取间距四的时间边去掉有限根。给 \(W\)，有
\[
 Y=c_W+Y_{\rm loc}+\sum_{i=1}^N w_i,\qquad
 \operatorname{osc}Y_{\rm loc}\le C\beta .
 \tag{DP11}
\]
小块与各 \(w_i\) 相互独立，\(c_W\) 已知。除去 \(Ce^{-c_* V}\) 的例外，至少 \(c_*V\) 根余量有 \(|s_i|\ge 3\)。否则由六面缺损和及各星不共面有 \(Y\ge c_*\beta V\)，用 [SH34](../physical-shell169/SHELL.md)。在此良好外部上，令 \(M_W\) 为和的条件均值，\(k_W\) 为和的未缩放密度。有
\[
 \begin{split}
 &\Pr\big\{\big|\sum w_i-M_W\big|>V/\beta\,\big|\,W\big\}
       \le C e^{-c_*V/\beta^2},\\
 &k_W(t+v)/k_W(t)\asymp1\qquad
    (|t-M_W|\le 2V/\beta,\ |v|\le C\beta).
 \end{split} \tag{DP12}
\]
第一式用 DP10 的统一指数矩。第二式把每根按 \(e^{\lambda w}\) 倾斜，仅用来计算这条密度。对 \(|\lambda|\le 1/4\) 方差和在 \([c_*V,CV]\)，因好根在 \([1,2]\) 有统一密度下端，三阶绝对矩和至多 \(CV\)。由均值导数为方差可取 \(|\lambda|\le C/\beta\) 使倾斜均值为 \(t\)。倾斜和的密度在 \(t+v\) 为 \(\asymp V^{-1/2}\)，再退回去只付 \(e^{-\lambda v}\)。为核实密度估计，归一到总标准差后，特征函数在任意固定有界频段由三阶 Taylor 一致收敛至标准高斯的特征函数。好根含固定质量均匀成分，其未缩放特征函数模至多 \(e^{-c_*\min(1,\omega^2)}\)。在 \(|\omega|\le1\) 积掉中心段以外的尾，在 \(|\omega|>1\) 留两只好根用密度的统一二范，其余给 \(C\sqrt V e^{-c_*V}\)。Fourier 反演给所需一致性。这里 \(\beta=o(\sqrt V)\)。

在 DP12 中心部分形成 \(x=y\) 密度时，若有一个小块值参加，其余所有小块值只把密度自变量移动 \(O(\beta)\)。按 DP12 后一式和 \(E[B\mid W]\le C\)，带 \(B\) 的密度至多原密度的常数倍。剩余的坏外部及偏离均值事件合计概率 \(\le Ce^{-c_*V/\beta^2}\)。为把这个余项也变成密度界，另留一根 \(e_*\) 远离小块和所有余量，不让 \(B\) 及这两个事件读它。余量网事先删去它邻近的有限根。给其它场以后 \(x\) 的密度至多 \(C\sqrt V(1+1/(\beta|s_{e_*}|))\)。给除一根平行对边之外的场后，\(s_{e_*}=v+T U\)，\(T\) 正交，\(U\) 的条件密度相对 Haar 至多 \(C(1+\beta)^{3/2}\)，单位三球上的半径 \(r\) 球帽质量至多 \(Cr^3\)。故 \(E|s_{e_*}|^{-2}\le C(1+\beta)^{3/2}\)。对坏事件、\(B\) 和密度上端用 \(4,4,2\) 次 Hölder，缩小 \(\xi\) 吸收多项式，得到 DP9。余量的外部记号 \(W\) 虽含 \(e_*\)，DP12 的均值和良好根数仅用各余量的六钉，故最后这一步成立。

下文统一取
\[
 \alpha_V=e^{-\xi V/(4\beta^2)},\qquad
 O=\{y:p(y)>\alpha_V\},\qquad
 \mathbf E_y[B]\le C,\quad
 |\bar d(y)|^2\le CV,\quad |(\log p)''(y)|\le C+\operatorname{Var}(d\mid y)
       \quad (y\in O).
 \tag{DP13}
\]
\(\mathbf E_y\) 是给定 \(x=y\) 的单份条件均值。有限类的 \(\xi\) 取最小。末两式用 DP5、7、9，\(Rd\) 只有有限重叠的局部平均。尤其 \((\log p)''\ge-C\)。本结论允许密度多峰，不要求有比热上端。


## 三　把沿总作用层的速度接到真实投影

### 1　一次跨份方向的次数

在两份原场的右架中，用 \(i,j\) 同时注明份号，令 \(X_{ij}=f_jD_i-f_iD_j\)。同根同份的 \(X\) 是角向基本场，中央色跨份同名根的 \(X\) 是中央基本场。它们分别杀死 \(Q_e,P_{\diamond,e}\) 的像，由条件域的光滑生成函数逼近即可作分布解释。前者杀死 \(x,z\) 两个标量，后者仅保证杀死 \(s\)。

取相距 \(O(b)\) 的任意异份 \(i,j\)。[SH7、8](../physical-shell169/DUAL.md) 展开 \(X_{ij}\) 时有下述加强。每项为局部系数乘一个微分算子乘积，长度 \(O(1+b)\)，每个乘积含**恰一个**中央基本场，其余都是角向基本场。确实从所用中央色的一对同名边出发，沿共面邻接扩展第一份端点。令 \(k,l\) 是新根的两个方向，则
\[
 [X_{ij},X_{kl}]=(D_i f_l)X_{kj}-(D_i f_k)X_{lj},\qquad
  \operatorname{tr}(B^\top B)I-B^\top B\succeq I,\quad B_{il}=D_i f_l .
 \tag{DP14}
\]
共面异根只有一项正交双线性四元数配对。限制到两个切超平面后至少有两个单位奇异值，给出 Gram 下端和有界的各固定阶缩放导数。旧端的三个方向一起推进，用这个光滑左逆即可恢复新根上的三个方向。括号每次只加入一个角向算子，若该算子击中旧系数，旧乘积仍保留。对另一份端点同样操作。共面图沿横向可走一步，沿本轴可借另一轴，故距离和字长为所列阶。没有用完整整色总和替换任何一对。

对标量或有限实列 \(\phi(x,z)\) 令
\[
 {\cal X}_\phi=\phi(x,z)(R^{(1)}-R^{(2)}),\qquad
 {\cal X}_\phi^*1=\phi(d_1-d_2)-\partial\phi .
 \tag{DP15}
\]
各列分别作伴随。若 \(\phi\) 支撑于 \(O^2\) 内，原律下任意 \(u\in L^2(\rho^2)\) 的配对有
\[
 \boxed{\quad
 |\langle u,{\cal X}_\phi^*1\rangle|^2
 \le C\langle u,G u\rangle
       \int p(x)p(z)\left(|\phi|^2+V^{-1}|\partial\phi|^2\right)dx\,dz .
 \quad} \tag{DP16}
\]
先证光滑紧支撑的情形。写 \(r_i^a={\bf1}_{i\in I_a}f_i/u_a^2\)，则
\[
 R_a^{(1)}-R_a^{(2)}
       =\sum_{i,j\in I_a} r_i^a(U)r_j^a(Z)\,X_{ij}^{12}.
 \tag{DP17}
\]
在 DP14 的每个乘积中从左到右取伴随，最右的基本场作最后一次分部，所得向量落在该根的亏投影像。展开所有系数微分时，任一角向场都杀死 \(\phi\) 及 \(\partial\phi\)。唯一的中央基本场在这两份中按次序取向时，给出
\[
        X_{ij}^{12}\phi=V^{-1/2} f_i(U)f_j(Z)\,\partial\phi .
 \tag{DP18}
\]
所以只出现一次导数，而且没有沿 \(s\) 的导数。系数微分只产生固定邻域力的有限乘积、其有界正阶缩放导数、以及 \(u_a^{-1}\) 的至多 \(C(1+b)\) 次幂。具体地 \(r_i^a\) 的 \(l\) 阶指定缩放导数受 \(C_{b,l}(1+u_a^{-1-l})\) 控制。每次推进的左逆不含任何力倒数。先在分母加 \(\varepsilon^2\)，再按 DP6、9 的矩界在二范取限，最后才用 DP17 的精确左端。

把未乘 \(V^{-1/2}\) 的每个点 \(a\) 的这些末项平方相加，给定 \(x,z\) 后由 DP9、13 和条件乘积律，上端是
\(C(|\phi|^2+V^{-1}|\partial\phi|^2)\)。
同一末投影只在固定多个点及有限个乘积中出现。按末投影归组用 Cauchy，恢复 DP5 的 \(V^{-1/2}\)，得 DP16。只在乘积的伴随整体落入末投影亏像后才展开系数，不要求展开后的每个微分项分别正交。紧支撑在 \(O^2\) 内、仅有 \(\phi,\partial\phi\in L^2(dx\,dz)\) 的列可在 \((s,y)\) 中卷积逼近，DP13 和给定 \(x,z\) 后的 \(E(d_1-d_2)^2\le CV\) 保证 DP15 同时收敛。

### 2　只剩单份的角向自相关

写 \(\Pi=\mathbf1_{\{0\}}({\sf A})\)，\(\Pi_x\) 为给 \(x\) 的投影，定义
\[
 d^\perp=(1-\Pi)d,\qquad
 r=(\Pi-\Pi_x)d,\qquad
 d=\bar d(x)+d^\perp+r,\qquad \|r\|_2\le C e^{-c_* V}.
 \tag{DP19}
\]
最后一项用 [SC3、19](../physical-scales159/README.md) 或 [DK20](../physical-dirac170/SHELL.md) 在截到 \(e^{c_1V}\) 的 \(d\) 上，取 \(c_1\) 充分小。截尾由 DP6 四次矩支付。所有单根角向投影和 \(x\) 的乘法对易，故谱投影、预解式也对易。沿总作用层使用的额外权只有
\[
 \boxed{\quad
 \kappa_n(y)=\left\langle d^\perp,
              ({\sf A}+n^{-1})^{-1}d^\perp\right\rangle_y
       =\int_0^\infty e^{-t/n}
              \left\langle d^\perp,e^{-t{\sf A}}d^\perp\right\rangle_y\,dt,
 \qquad
 \Lambda_n(x,z)=1+\kappa_n(x)+\kappa_n(z) .
 \quad} \tag{DP20}
\]
这里 \(\langle\cdot,\cdot\rangle_y\) 指原单份 \(x=y\) 条件内积。连续角向钟是给每根单位速率的 \(Q_e\)，只用来计算一张单份表。固定方向全部剔除，包括罕见壳的其它固定方向。恒有 \(\int p\kappa_n\le Cn\)。逐层 \(\kappa_n\le n\operatorname{Var}(d\mid y)\)，但这两条都不能当作 \(\kappa_n=O(1)\)。

## 四　真实端点的穿越量

### 1　不假设投影后是一维 Markov 过程

给可测的次概率配对 \(d\gamma=ds\,d\gamma_s(a,b)\)，要求两个端点边缘都受 \(ds\, q_s(y)dy\) 支配。这里的 \(a,b\) 是固定 \(s\) 时第一份作用坐标的两个位置。定义
\[
 \Theta_s(y)=\int {\bf1}_{\min(a,b)<y<\max(a,b)}\,d\gamma_s(a,b),
 \qquad
 {\cal R}_\Lambda(\gamma)=
     \int ds\,dy\,\frac{\Theta_s(y)^2}{q_s(y)}\,\Lambda(y,s-y).
 \tag{DP21}
\]
零分子约定为零。两向的穿越同号计数，所有过该点的质量先相加。若要先接几段，首末的穿越指示至多各段指示之和，故费用开根满足三角上端。各段须确实有共同中间边缘才能拼接。可沿同一条原路径读中间位置，也可只在构造试验配对时按给定中间边缘作条件乘积，实际运动仍为 DP3。

取真实 \(n\) 步的 \((s,x_0,x_n)\) 联合律 \(\gamma^T\)。写
\[
 \mathcal O_s=\{y:y,s-y\in O\},\qquad
 \int ds\int_{\mathcal O_s}\Theta_s^T(y)^2\,q_s(y)^{-1}\,dy\le C n .
 \tag{DP22}
\]
完全不筛首末号或总作用。证明如下。取任意非负有界 \(g(s,y)\)，仅在 \(\mathcal O_s\) 上非零，令 \(V_s(y)=\int_{-\infty}^y g(s,l)\,dl\)。则
\[
 \begin{split}
 \int\Theta_s^T(y) g(s,y)\,dy\,ds
   &=E_T|V_s(x_n)-V_s(x_0)|,\\
 D_n(V_s(x))&\le C n\int q_s(y)g(s,y)^2\,dy\,ds .
 \end{split} \tag{DP23}
\]
第一式用单调性。第二式中 \(K\otimes K\) 固定读数，一步损失正是中央条件方差的平均。给外部和每对 \(t_e=w_e+w'_e\)，各对独立。由 [DE54、55](../physical-entire177/README.md) 每对条件密度单峰，支撑长至多 \(t_e\)。给其余对后 \(x\) 随 \(w_e\) 的斜率是 \(1/\sqrt V\)。方差张量化给一步上端
\(E[g(s,x)^2 V^{-1}\sum_{e\in C}t_e^2]\)，用 DP9、13 得 \(C\int q_s g^2\)。再用 \(1-T^n\preceq n(1-T)\)。给定 \(s\) 的绝对连续原函数可直接用在各对单峰积分。取 \(g=\min(K_0,\Theta_s^T/q_s){\bf1}_{\mathcal O_s}\)，第一式平方用第二式的两倍上控，且 \(\int q_s g^2\le\int\Theta_s^T g\)，令 \(K_0\uparrow\infty\) 即得 DP22。

同一原单份辅助扩散在时长 \(v\) 的实端点作用配对 \(\gamma^{\rm ref}\) 有
\[
              \int_O(\Theta^{\rm ref})^2/p\le Cv .
 \tag{DP24}
\]
这里去掉 \(s\) 和另一份，用 \(1-e^{-vH}\preceq v H\)。因
\(\sum_i f_i^2/V=|D x|^2\) 的条件均值在 \(O\) 上有 DP9 上端，证明相同。单份还可以不作密度截断，直接在任意 \(x\le A_0\sqrt V\) 上用 \(|Dx|^2\le C Y/V\) 得同一上端，\(A_0\) 固定。高端平衡质量由 SH34 给 \(Ce^{-c_* V}\)。

### 2　同时截掉首末和整个中间开区间

下文采用
\[
               \log(1+n)=o(V/\beta^2).
 \tag{DP25}
\]
这包括 \(m_A\) 及任何固定幂次的 \(m_A\)，也包括比它短的时间。若直接只用 \(\mathcal O_s\) 内的配对作下端，DP25 可省。

在 DP22 的配对中舍去任一端 \(\min(p(x),p(z))<\sqrt{\alpha_V}\) 的部分，再舍去沿端点直区间上这两个密度中任一个达到或低于 \(2\alpha_V\) 的配对。总损失至多
\[
 C\beta\sqrt V\sqrt{\alpha_V}
  + C\left(n\,\beta\sqrt V\sqrt{\alpha_V}\right)^{1/2}
       \le C e^{-c_* V/\beta^2}.
 \tag{DP26}
\]
首项按边缘和支撑长。第二项从一个端点起至首次下穿 \(2\alpha_V\) 处，这以前两密度都在 \(O\) 内。对下穿者从最后一次等于 \(\sqrt{\alpha_V}\) 起，\(|(\log p)'|\le C\sqrt V\) 由 DP7、13 给出。故在
\(\mathcal O_s\cap\{\min(p(y),p(s-y))\le\sqrt{\alpha_V}\}\)
内走了至少 \(c_*\sqrt V/\beta^2>1\) 的长度。用 DP22 在这个集合上对 \(\Theta_s^T\) 积分作 Cauchy，得到第二项。这里计的是连接两个端点的实区间，与实际轨迹是否跳过其中的点无关。DP24 同理。由此不用给极低密度的中间位置另加实测假设。

称满足 DP21 的边缘条件且 \(p(y),p(s-y)\ge2\alpha_V\) 在每条闭端点区间上成立的配对为**可用配对**。真实端点经 DP26 就有这项性质。记
\[
              \bar W_s(y)=E[W\mid x=y,z=s-y].
 \tag{DP27}
\]
本稿所有条件均值都只按原平衡律取。没有条件于“这次真配对发生”再改变角向算子。

## 五　反向只付一份角向积分

### 1　对任意有界真读数

取 \(|W|\le C_0\) 的实 Hilbert 列。写
\[
 {\cal B}_{n,s}(y)=
 E\!\left[
 W\,(1+n{\sf A}_2)^{-1}(d^\perp_1-d^\perp_2)
       \ \middle|\ x=y,z=s-y\right].
 \tag{DP28}
\]
预解式只作用于括号里的差，不作用于 \(W\)。因为是加性差，它恰等于
\((1+n{\sf A})^{-1}d^\perp(U)-(1+n{\sf A})^{-1}d^\perp(Z)\)。
若 \(W=F_s(x)\) 只读作用，DP28 为零。对每张可用配对
\[
 \boxed{\ \left(\int
   \left|\bar W_s(b)-\bar W_s(a)+\int_a^b{\cal B}_{n,s}(y)\,dy\right|
                d\gamma\right)^2
 \le C\,[D_n(W)+e^{-c_* V}]
             (1+{\cal R}_{\Lambda_n}(\gamma)/n) .\ } \tag{DP29}
\]
右侧无 \(M\)、\(R_c\) 和路线宽度乘子。常数可随 \(C_0\) 变化。

**证明。** 对每条配对取任意可测向量 \(v_{s,a,b}\)，\(|v|\le1\)。令
\[
 J_s(y)=\int v_{s,a,b}\,[{\bf1}_{a<y<b}-{\bf1}_{b<y<a}]\,d\gamma_s,
 \quad
 \phi(y,s-y)=J_s(y)/q_s(y),\qquad
 j_s(y)=-J_s'(y)/q_s(y).
 \tag{DP30}
\]
零分子零延拓。则 \(|J|\le\Theta,\ |j|\le2\)，因为负导数是向量末端边缘减起端边缘。\(J\) 沿 \(y\) 有绝对连续版本，\(|J|\le\int q_s\le\|p\|_\infty\)，\(\|\phi\|_\infty\le C\alpha_V^{-2}\)。DP7 给
\[
 {\cal X}_\phi^*1=j+\phi(d_1^\perp-d_2^\perp)+\phi(r_1-r_2),\qquad
 \int q_s\left(|\phi|^2+|\partial\phi|^2/V\right)
       \le C\big({\cal R}_1(\gamma)+1/V\big).
 \tag{DP31}
\]
省略的积分元为 \(ds\,dy\)。确实
\(\partial\phi=-j+(\bar d(y)-\bar d(s-y))\phi\)。
支撑在 \(O^2\) 的紧子集内，满足 DP16 的逼近条件。由 DP19，末项二范至多 \(C\alpha_V^{-2}e^{-c_* V}\)，可缩小 \(c_*\) 吸收。特别这里扣掉罕见壳固定项没有乘 \(n\)。

取 DP4 的极小点 \(u\)，列范数至多 \(C_0\)，因为 \((1+nG)^{-1}\) 为 Markov 收缩。DP16、31 控制 \(\langle u,{\cal X}_\phi^*1\rangle\)，将 \(\langle u,j\rangle\) 换成 \(\langle W,j\rangle\) 只需 \(2\|u-W\|\)。对 \(g=\phi(d^\perp_1-d^\perp_2)\)，记 \(v_*=(1+n{\sf A}_2)^{-1}g\)，则
\[
 \begin{split}
 |\langle u,g\rangle-\langle W,v_*\rangle|^2
 &\le(\|u-W\|^2+n\langle u,{\sf A}_2u\rangle)
                        \langle g,(1+n{\sf A}_2)^{-1}g\rangle,\\
 \langle g,(1+n{\sf A}_2)^{-1}g\rangle
 &=\frac1n\int q_s|\phi|^2
             (\kappa_n(y)+\kappa_n(s-y))\,dy\,ds .
 \end{split} \tag{DP32}
\]
第一行把左侧平方内的差写成
\(\langle u-W,v_*\rangle+n\langle u,{\sf A}_2v_*\rangle\)。
第二行用作用乘子对易、给定两份作用后的独立性及各 \(d^\perp\) 的条件均值为零。DP4 与 \({\sf A}_2\preceq G\) 给出 DP29 的右端。同时左边的目标是
\(\langle W,j\rangle+\langle W,v_*\rangle\)，按 DP30 的导数和 Fubini 恰是 DP29 被积向量与 \(v_{s,a,b}\) 的平均配对。取它的单位方向，零向量取零，便得到所列的绝对值。任意紧支撑内积分合法，因 \(p\) 有正下端和 DP6。

对原号 \(W=Jh\)，记 \(H_*(y)=E[h\mid x=y]\) 和
\(b_n(y)=\langle h,(1+n{\sf A})^{-1}d^\perp\rangle_y\)。DP29 的被积向量为
\[
 H_*(b)-H_*(a)-H_*(s-b)+H_*(s-a)
      +\int_a^b [b_n(y)+b_n(s-y)]\,dy .
 \tag{DP33}
\]
这是单份角向表和单份静态表给出的固定下降充分判据。加号来自第二份行走的方向与 \(Jh\) 中的负号同时反转。一般不能删除后面的积分。比如因 \(Rh=0\) 正有 \(H_*'(y)=-\langle h,d-\bar d\rangle_y\)，由 DP7 同一分部得出。当 \(h\) 只由慢角向分量承担时，校正可以抵消端点信号。

### 2　能从作用估读的支上有两侧判据

给任意 \(|F_s(y)|\le 2\)，定义
\[
 {\cal M}_\Lambda(F;n)=
   \sup_{\gamma\ {\rm 可用},\ {\cal R}_\Lambda(\gamma)\le n}
             \int |F_s(b)-F_s(a)|\,d\gamma .
 \tag{DP34}
\]
若只满足费用 \(\le K n\)，把配对缩小 \(\min(1,K^{-1/2})\) 即可。用 DP29 的零校正版本和 DP22、26 的真实配对，得
\[
 c_*{\cal M}_{\Lambda_n}(F;n)^2-Ce^{-c_*V}
       \ \le\ D_n(F_s(x))\
       \le C{\cal M}_1(F;n)+Ce^{-c_* V/\beta^2}.
 \tag{DP35}
\]
右边直接用 \(2D_n=E|\Delta F|^2\le4 E|\Delta F|\)，按 DP26 后缩小常数倍。它不要求实际端点是任何一维 Markov 链的样本。左边不要求 \(\gamma\) 来自实际运动。

若 \(e=E|Jh-F_s(x)|^2\)，由 \(0\preceq1-T^n\preceq1\) 及 DP4，
\[
 \boxed{\quad
 c_*{\cal M}_{\Lambda_n}(F;n)^2-C(e+e^{-c_*V})
       \le \mathcal L_n
       \le C\left({\cal M}_1(F;n)+e+e^{-c_* V/\beta^2}\right).
 \quad} \tag{DP36}
\]
下端可换成任一有界硬号合并 \(h=e_{B(A)}\) 的相应量，因合并后 \(Jh\) 的首末变化仍被原楔积差支付。上端在此情况下只控制合并读数的 \(D_n\)。

因此若 \(e=o(1)\)，在 \({\cal M}_1\) 取到固定正量的一张配对上，只须
\(\int \Theta_s^2(\kappa_n(y)+\kappa_n(s-y))/q_s=O(n)\)
便有固定下降。更一般地，若证出这项对于一切 \({\cal R}_1\le n\) 的配对都为 \(O(n)\)，则原固定下降与仅用静态密度的 \(\liminf{\cal M}_1>0\) 等价。没有要求每层全部角向根快混合。相反，当 \(\mathcal L_n+e\to0\)，**每一张**配出固定正信号且 \({\cal R}_1\le Cn\) 的表都满足
\[
 \frac{1}{n}\int \frac{\Theta_s(y)^2}{q_s(y)}
              [\kappa_n(y)+\kappa_n(s-y)]\,ds\,dy
       \ \gtrsim\ \frac1{\mathcal L_n+e+e^{-c_*V}} .
 \tag{DP37}
\]
这是沿相同过隙处的必要条件。若上式把两只 \(\kappa_n\) 换成各自的 \(\operatorname{Var}(d\mid y)\) 后有界，则 DP37 中只留 \(0<{\sf A}\le K(\mathcal L_n+e+e^{-c_*V})\) 仍有同阶下端。因为谱窗以外的逆乘子至多该截点的倒数，取足够大的固定 \(K\) 即可。若没有方差输入，DP7、13 另指出大的条件方差须由 \((\log p)''\) 的正峰支付。不得把这条逐层判据换成无条件比热上端。


## 六　单份去向和分开的作用带

### 1　等概率区段给 DE11 的独立判据

取原单份辅助时长 \(m\)，可直接取 \(m_A\)。以 \(p\) 把作用轴从左至右等分成 \(M\) 个概率 \(1/M\) 的箱，箱号为 \(I\)。定义
\[
  \sigma(y)=p(y)E[|D x|^2\mid x=y],\qquad
  {\cal C}(\pi)=\int\Theta^\pi(y)^2\,\frac{dy}{\sigma(y)},\qquad
  {\cal C}(\pi^{\rm ref}_m)\le 2m .
 \tag{DP38}
\]
\(\pi\) 为任意两个边缘均为 \(p\) 的端点表，\(\Theta^\pi\) 按 DP21 去掉 \(s\)。最后一式即 DP23–24 的原权版，不需删去高端。若 \(\sigma=0\) 先用 \(\sigma+\varepsilon\) 再下送，内点按 DP7 后的正则小块有正下端。由 [DE3](../physical-entire177/README.md)，第一份作用在真 \(T^m\) 的首末表也有 \({\cal C}\le Cm\)。这些积分只查端点之间的实区间，没有在真实路径上数反复穿过的次数。

对整数 \(k\ge2\)，把标签 \(1,\ldots,M\) 的**箱号**按次序分成每组 \(k\) 箱，末尾不足 \(k\) 箱丢开。写 \(B\) 为一组箱在实轴上的区间，定义
\[
 \boxed{\qquad
 \forall C_1<\infty,\qquad
 \limsup_{k\to\infty}\limsup_{\text{同史}}
  \frac{k}{M}\#\left\{ B:\ \frac{k}{mM}\int_B \frac{dy}{\sigma(y)}
                                                  \le C_1\right\}=0 .
 \qquad} \tag{DP39}
\]
每个实宽均由同一份原静态表决定。给 \(I\) 后，若原号 \(A\) 可在任意预定精度下用有界项名单命中，则 **DP39 推出原号的 DE11**。不必假定 \(m=O(v_0)\)。而且只要 \({\cal C}(\pi)\le C m\)，统一有
\[
 \lim_{k\to\infty}\limsup_{\text{同史}}
            \Pr_\pi\{|I(x_1)-I(x_0)|>4k\}=0 .
 \tag{DP40}
\]
相反，若 DP39 失败，可造一列保边缘、可逆、半正定、同样满足 \({\cal C}\le Cm\) 的表，连箱号 DE11 都不成立。因此 DP39 精确检验了这一种穿越费用能否单独强制有界去向。反向构造的表没有声称是原扩散。

**充分性。** 设存在固定 \(\epsilon>0\) 及任意大的固定 \(k\)，在充分晚子列上 DP40 的事件概率至少 \(\epsilon\)。取从左向右或反方向中质量至少 \(\epsilon/2\) 的一向。丢掉末尾不足一组的起点只花 \(k/M=o(1)\)。按其起点所在组 \(B_i\) 统计走出 \(4k\) 以上的质量 \(t_i\)。每组 \(t_i\le k/M\)，故至少 \(c_\epsilon M/k\) 组有 \(t_i\ge c_\epsilon k/M\)。在去向的一侧紧邻 \(B_i\) 的完整下一组上，处处 \(\Theta^\pi\ge t_i\)，不同起组给出的下一组不同。因此
\[
       \sum_{i\ {\rm 所选}} (c_\epsilon k/M)^2
                        \int_{B_{\rm next}(i)}\frac{dy}{\sigma(y)}
             \le Cm .
 \tag{DP41}
\]
至少一半下一组的 DP39 比值至多 \(C_\epsilon\)，矛盾。按绝对距离留 \(8k+1\) 箱即得箱号 DE11。用静态名单把两端接回原号时，每箱最多 \(d\) 个原号。给原号反查箱号，超过 \(d'\) 箱的原号数至多 \(Md/d'\)，丢弃质量 \(\le5d/(4d')\)。在两个端点各付一次漏量，取关系的复合并补自身。每行每列宽度 \(\le1+d'd(8k+1)\)，可取对称。这里的两次漏量只取平衡边缘。

**反查。** 在 DP39 失败给出的一列格上取 \(k\to\infty\) 及合计固定正质量的合格组。在每个这样的 \(B\) 内按给 \(B\) 的原密度独立重抽，其余点保持。核是条件期望。每个选区有 \(\Theta\le k/M\)，故
\[
          {\cal C}\le\sum_{B\ {\rm 所选}}(k/M)^2
                    \int_B\frac{dy}{\sigma(y)}\le C_1m .
 \tag{DP42}
\]
在该处任给初箱，终箱在 \(k\) 箱上均匀，固定 \(d\) 项至多收取 \(d/k\)。还可将该核与恒等按任意固定正份额混合，仍有相同困难。这说明只查固定少量低费用间隙或只查 \(\sum_j\pi_{jj}\) 不够。若换为另一个有绝对连续边缘、具平方型链式律的光滑单份标量，则 DP38–42 的参考律证明原样成立，需为它重算 \(\sigma\) 和静态名单，不能把不同标量的估计相乘。

一旦 DP39 和名单成立，取 \(m=m_A\) 时 [DE11–35](../physical-entire177/README.md) 的同刻多段**单向**比较可以直接用。没有反转 DE12。即使 DP39 不成立，也只表示 DP38 本身没有足够力量。

### 2　原作用的分带情形

按 [DE57](../physical-entire177/README.md) 在 \(x=Y/\sqrt V\) 的单位给各原号一个中心 \(a_i\)，按中心递增重排，记
\[
 B_i=[a_i-r,a_i+r],\quad {\cal B}=\bigcup_i B_i,\quad
 D\le\min_i(a_{i+1}-a_i),\quad 0\le r\le D/16,\quad
 \epsilon=\Pr(x\notin B_A),\quad \eta=\Pr(x\notin{\cal B}) .
 \tag{DP43}
\]
若 \(\epsilon=o(1)\)，DP39 所用的静态名单自动成立。确实各 \(B_i\) 至多交 \(Mp(B_i)+2\) 个等概率箱，总关联数至多 \(3M\)。超过 \(d\) 项的箱合计质量至多 \(3/d\)。同理若一个 \(x\) 读数只缩小到固定多个候选号，可先合并这些名单再核对总关联数。

还有更容易检查的间隙版。对各相邻中心间的任意可测子集 \(E_i\subset(a_i+r,a_{i+1}-r)\) 定
\[
       c_i=\left(\int_{E_i}dy/\sigma(y)\right)^{-1} .
\]
当 \(E_i\) 为空时取 \(+\infty\)。若
\[
  \lim_{K_0\to\infty}\limsup_{\text{同史}}
        \frac1M\#\{i: M m c_i>K_0\}=0,\qquad \epsilon=o(1),
 \tag{DP44}
\]
则 DE11 对 \(A\) 成立。不要求 \(m\sum_i c_i\) 有界。在两端都命中本号带的部分，写 \(t_i\) 为端号在第 \(i\) 隙两侧的总概率。由 DP38 逐隙相加，
\[
          \sum_i t_i^2/c_i\le2m,\qquad
          \sum_{Mmc_i\le K_0}t_i\le\sqrt{2K_0}.
 \tag{DP45}
\]
右边按 Cauchy。把高费用系数 \(Mmc_i>K_0\) 的隙右端那个号删掉，其余号按原次序压紧。两保留号之间的压紧距离不超过它们之间未删的隙数，因每个后继保留号都自带一个未删的左隙。丢掉删号端点及两端失配后，由第二式的 Markov 上界得有界项名单。原号始终未改，只用压紧次序选表。也可用 \(m\sum_i c_i=O(1)\) 作为更强的充分条件。

### 3　涨落给离带质量的另一端

只要 \(D\ge16r,\ r\ge1,\ r\le c_0\sqrt V\)，就有
\[
                   \boxed{\quad\eta\ge c_* e^{-C(1+r^2)}.\quad}
 \tag{DP46}
\]
与 [DE77](../physical-entire177/README.md) 只限制预测失败 \(\epsilon\) 不同，这里即使允许落入**任意其它带**也必须失败。用 DP10–12 的独立余量，给定其余原场后在好外部上，\(x\) 密度于条件均值 \(\mu\) 两侧 \(|y-\mu|\le c_1\sqrt V\) 均满足
\[
              p_{\rm cond}(y)\ge c_*\exp(-C|y-\mu|^2).
 \tag{DP47}
\]
将 DP12 的倾斜参数改取 \(|\lambda|\le C|y-\mu|/\sqrt V\le1/4\)，中心密度下端同证，退回时用对数矩母函数二阶导数至多 \(CV\) 的 Taylor 界。取 \(c_0\) 足够小。在 \([\mu-4r,\mu+4r]\) 至多一条带相交，带外长度至少 \(6r\)，积分即可。对 \(0\le r<1\) 若 \(D\ge16r\)，在固定长区间内总覆盖长度仍小于其固定比例，可得固定下端。\(r=0\) 由密度直接成立。于是 \(\epsilon\to0\) 必有 \(r\to\infty\)。若想用 DE60 的 \(m\eta^2/D^2\to0\) 且 \(m/D^2\to\infty\)，还须
\[
                 r^2\gtrsim\log(m/D^2).
 \tag{DP48}
\]
这里 \(r>c_0\sqrt V\) 时由 DP25 直接成立。DP46 不提供任意宽带的统一正下端，下文的反查保留了同阶条件涨落。

## 七　还要计入伙伴所在的同一总作用层

### 1　按每隙的实际可用部分计费

对 DP43 令
\[
 E_i=(a_i+r,a_{i+1}-r)\setminus({\cal B}+{\cal B}-{\cal B}),\qquad
 g_i=\left(\int_{E_i}dy/p(y)\right)^{-1}.
 \tag{DP49}
\]
若 \(E_i\) 空或 \(g_i=\infty\) 可退回 DE59。这里得到
\[
                 \mathcal L_n\le C\left(\epsilon+n\eta\sum_i g_i\right)
                                  + C n e^{-c_* V/\beta^4} .
 \tag{DP50}
\]
固定 \(s\in{\cal B}+{\cal B}\) 时，在 \(E_i\) 必有 \(s-y\notin{\cal B}\)。令 \(f(y)=e_i\) 于第 \(i\) 带，每个间隙只在 \(E_i\) 以非负速度正比 \(1/p\) 线性连接相邻向量，两端常延。在 \(s\notin{\cal B}+{\cal B}\) 令整个测试为零，其余用 \(f(x)-f(z)\)。真实两份均命中各自带时精确返回 \(Jh\)。在 DE56 把原变量换到 \(\sqrt V\) 单位，梯度费用上端为
\[
    C n\sum_i\int_{E_i} p(y)|f'(y)|^2\,dy
             \int_{z\notin{\cal B}}p(z)\,dz
        =C' n\eta\sum_i g_i .
\]
\(1/p\) 无界及零密度情形先截到 \(K_0\)，按 DE59 的截断极限证明。超出物理支撑的间隙亦按这个约定。若保留 DP23 的原 \(V^{-1}\sum t_e^2\) 条件均值作为被积权，可直接计算有权版而不另加指数尾。原 \(m_A\) 及其固定幂满足 \(\log(1+m_A)=o(V/\beta^4)\)。

例如中心等距，\(E_i\) 至少含
\([a_i+3r,a_{i+1}-3r]\) 的内部。若 \(m_A\sum_i g_i=O(1)\)，\(\epsilon=o(1)\)，则 \(\mathcal L_{m_A}\to0\)。若这些间隙均在 \(x\le A_0\sqrt V\)，则 \(\sigma\le C p\)，DP44 还给原号 DE11。允许间隙内的主电阻集中在很小的一段，DP50 此时可比仅用 \(m\eta^2/D^2\) 强。相反若有固定下降，则 \(m_A\sum_i g_i\gtrsim1/\eta\)。没有从单份首次换号倒推出该式。

### 2　中心等距时的真实量阶判据

为免与 DP10 的参数混淆，重标号 \(i=0,\dots,M-1\)，\(a_i=a_0+iD,\ D\to\infty\)。记 \(\operatorname{dist}_D\) 为模 \(D\) 的距离。以下 \(\delta>0\) 是中间区的质量尺度。先假设
\[
 \begin{split}
 &e_B=\Pr\{|x-a_A|>B\},\qquad
             \lim_{B\to\infty}\limsup_{\text{同史}} e_B=0,\\
 &p_{\rm mod}(t)=\sum_{i\in\mathbb Z}p(a_0+iD+t)
         \le C\delta/D\qquad (D/8\le t\le7D/8).
 \end{split} \tag{DP51}
\]
不用 DE11。每个固定 \(B\ge1\)，充分晚时
\[
 \boxed{\quad
 \mathcal L_n\le C\left(e_B+n B\delta^2/D^3+n e^{-c_* V/\beta^4}\right).
 \quad} \tag{DP52}
\]
保留 \(\operatorname{dist}_D(s,2a_0)\le 2B\) 的层，在每条带中心左右 \(D/4\) 取原向量，余部按间隙线性插值。梯度非零时一份余数在 \([D/4,3D/4]\)，另一份余数必在 \([D/8,7D/8]\)，给定前者，后者还限于总长 \(4B\)。故原两份边缘在该处总质量至多 \(CB\delta^2/D\)。按 DE56 付 \(C n/D^2\) 倍即可。\(e_B\) 只付两端。也可直接代入这一区域的真实质量，不必给 DP51 的密度上端。特别 \(n=o(D^3/\delta^2)\) 时，若指数余项消失，先固定 \(B\) 再增大可得 \(\mathcal L_n\to0\)。

再给另一侧可以检查的量。设 \(\epsilon=\Pr\{|x-a_A|>D/16\}=o(1)\)，固定 \(b_0>0\)，
\(I=[a_0-b_0,a_{M-1}+b_0]\subset O\)，并且
\[
 p(y)\ge c_*/M\quad(|y-a_i|\le b_0),\qquad
 p(y)\ge\max(2\alpha_V,c_*\delta/(MD))\quad (y\in I).
 \tag{DP53}
\]
若
\[
       \frac{D^3}{n\delta^2}
            \left(1+\frac1{MD}\int_I\kappa_n(y)\,dy\right)=O(1),
 \qquad\text{则}\qquad \liminf \mathcal L_n>0 .
 \tag{DP54}
\]
确实，取 \(i<M-1,\ j\ge1,\ |u|,|v|\le b_0\)，按 \(c_*^2 M^{-2}du\,dv\) 的小常数倍配
\[
    (a_i+u,a_j+v)\ \longmapsto\
           (a_{i+1}+u,a_{j-1}+v).
 \tag{DP55}
\]
两边缘由 DP53 同时支付，各自无重合，质量有正下端。固定 \(s\) 只可能有一个 \(i+j\)，再固定穿越点 \(y\) 至多两个 \(i\)，故 \(\Theta_s(y)\le C/M^2\)。其非零区域在 \((y,z)\in I^2\) 且 \(\operatorname{dist}_D(y+z,2a_0)\le2b_0\)，每行每列长度至多 \(C M\)。因而
\[
 {\cal R}_{\Lambda_n}(\gamma)\le
          C\frac{D^3}{\delta^2}
           \left(1+\frac1{MD}\int_I\kappa_n(y)\,dy\right).
 \tag{DP56}
\]
将 \(x,z\) 译为最近中心的号，\(F_s(x)\) 取两号基向量的差。其与 \(Jh\) 的平方误差 \(\le C\epsilon\)。DP55 中除两端皆同号的可能外，两个向量都不同，而 \(i=j,\ i+1=j-1\) 不可同时成立。故信号一致有正下端，DP36 即证 DP54。这里是固定下降的充分条件，未声称下降一定达到一半。

DP51、53 下，若 \(n\asymp D^3/\delta^2\) 仍有 \(\mathcal L_n\to0\)，则由 DP37、56，\(\epsilon\to0\) 时
\[
 \frac1{MD}\int_I\kappa_n(y)\,dy
     \gtrsim(\mathcal L_n+\epsilon+e^{-c_*V})^{-1}.
 \tag{DP57}
\]
这是一份不读号的角向表上必须出现的低速响应。若还有
\(\int_I\operatorname{Var}(d\mid y)\,dy=O(MD)\)，可只保留 DP37 的正低谱窗。更具体地，由 DP7、13
\[
       \int_{l}^{r}\operatorname{Var}(d\mid y)\,dy
            \le C(r-l)+(\log p)'(r)-(\log p)'(l)\qquad([l,r]\subset O).
 \tag{DP58}
\]
在 DP53 的两端小区间内，各有一点满足
\(|(\log p)'|\le C_{b_0}\log(2M)\)。
因在靠外侧和靠内侧的固定长度子区间上都介于 \(c_*/M\) 与 \(C\) 之间，可直接用中值定理。把 DP55 的 \(b_0\) 缩到一半，取左右外侧的这两点作 \(I\) 新端，DP58 就给所需上端，**无需另加方差条件**。因此 DP57 在原 \(I\) 上直接成立，且 \(\kappa_n\) 只取 DP37 所列的正低谱窗也成立。端点选择只用于估计，不切去动力学中的任何边。


## 八　整批三球的反查

目的在检验 DE75–79 的大量单份涨落和中央逐对条件是否已经排除 DP52。沿 [DE64–74](../physical-entire177/README.md) 的连续反查，改为 \(V\) 对，每个球与每个条件均值都保留。外部仍离散，角向改为给本份作用的完全条件重抽。以下模型**不具有** DP14 的跨根共面推进，不是 Wilson 场。

### 1　尺度和条件核

取 \(4\mid M\to\infty,\ L\ge M^4,\ V=L^4\)，\(a=4\log L\)。取奇整数 \(D=2J+1\sim C_0\sqrt{\log L}\)，\(C_0\) 为充分大的固定常数，置
\[
 \delta=\frac{D^2}{M L^2\log M},\qquad
 r_i=J+i D,\qquad
 \Pr(R=r_i)=\frac{1-\delta}{M},\qquad
 \Pr(R=r_i+l)=\frac{\delta}{M(D-1)}\quad(0<|l|\le J).
 \tag{DP59}
\]
\(0\le i<M\)，位置 \(R\in\{0,\ldots,MD-1\}\)。独立附上 \(V\) 只倾斜单位三球，密度正比 \(e^{a u_0}\) 对概率 Haar，\(w=a(1-u_0)\) 的密度即 DP10。记
\[
 b=\frac{\sum_{e=1}^V(w_e-Ew_e)}{\sqrt V},\qquad
 x=R+b,\qquad A=i\quad (|R-r_i|\le J).
 \tag{DP60}
\]
对 \(Y=\sqrt V R+\sum w_e\)，\(x\) 只比 \(Y/\sqrt V\) 少一个固定常数。\(P\) 给 \(R\) 重抽全部球，\(K\) 给 \(x\) 重抽全部场。设
\[
 H=2-K-P,\qquad T=(K\otimes K)P_{\diamond,C}(K\otimes K).
 \tag{DP61}
\]
\(P_{\diamond,C}\) 给两只 \(R\) 及**每一对** \(t_e=w_e+w'_e\) 后独立重抽，条件密度为 DE54 中 \(a=a'\) 的情形。\(m_A\) 用平稳 \(e^{-vH}\) 计，\(\Gamma_n\) 用 DP3 的原序减换序计。模型选 DP59 只为让 \(m_A\) 与 \(M L^2\log M\) 同阶，没有给它配造物理热迹。

由 [DK28–33](../physical-dirac170/STEP.md) 对固定 \(a\ge4\) 的单对和整批论证，对**一切单份函数**都有
\[
 \begin{split}
 \|(1-P_{\diamond,C})Jf\|^2&\asymp\|(1-P)f\|^2,\\
 \langle Jf,(1-T)Jf\rangle
   &=2\|(1-K)f\|^2+\|(1-P_{\diamond,C})JKf\|^2
                         \asymp \langle f,H f\rangle .
 \end{split} \tag{DP62}
\]
第一式只需给两份其余变量后两根独立、密度 DP10 且 \(a\ge4\)。同批正交分解中每个非空子集任取一根，不付 \(V\) 倍。第二式两向均用 \((1-P)f=(1-P)Kf+(1-P)(1-K)f\)。对一般双份读数 \(1-T\preceq C(H\otimes1+1\otimes H)\)，直接用 \(P_{\diamond,C}\succeq P\otimes P\) 和三步平方三角。

若 \(T f=f\)，则 \(f=F(x,x')\) 且被 \(P_{\diamond,C}\) 固定。给 \(R=r,R'=p\) 和 \(s=x+x'\) 后，设 \((l_0,l_1)\) 为 \(b\) 的开支撑。可达的 \(x\) 为
\[
                (r+l_0,r+l_1)\cap(s-p-l_1,s-p-l_0).
 \tag{DP63}
\]
给各 \(t_e\) 后各对第一只的 \(w_e\) 在
\((\max(0,t_e-2a),\min(2a,t_e))\)
密度严格正。把 \(t_e\) 全取成共同平均值时，这些开区间的和经平移缩放恰好给 DP63。对于其内任一紧子区间，所有充分接近共同平均值且有该和的 \(t_e\) 仍覆盖它，这批向量在给和条件下有正概率。故 \(F(y,s-y)\) 在该紧子区间几乎处处为常数。按可数穷竭再并所有 \(r,p\)，DP63 覆盖一个连通开区间，因相邻整数位置的单份开支撑有重叠。几乎每层只固定常数，反对称扇区无固定方向。

### 2　大批涨落及离带尺度

\(Q_V\) 记 \(b\) 的密度。对任意固定 \(B\) 有
\[
 \inf_{|u|\le B}Q_V(u)\ge c_B,\qquad
 Q_V(u)\le C e^{-c_*\min(u^2,\sqrt V |u|)} .
 \tag{DP64}
\]
下端由 DP12 的倾斜或中心反演。上端将和分两半，每半密度一致有界且由统一指数矩有相应尾界，卷积时至少一半偏离 \(|u|/2\)。\(C_0\) 可取到使以下用到的所有 \(C e^{-c_* D^2}\) 均小于 \(\delta^3/D^3\)。保留 \(cV\) 只球未读时仍有同一单位的条件涨落。更具体地，每只可从 DP10 拆出固定质量的 \([1,3]\) 均匀量，故 [DE75–78](../physical-entire177/README.md) 的二项加均匀量、给两份精确和后的超几何波动、平移密度估计均照用。未缩放作用的余量为 \(\sqrt V\) 阶。

对 \(r=D/16\) 的 DP43，
\[
 \eta\asymp\delta,\qquad \epsilon\le C\delta,\qquad
 p_{\rm mod}(t)\le C\delta/D\quad (D/8\le t\le 7D/8).
 \tag{DP65}
\]
第一式下端看 \(R\) 偏离至少 \(D/4\) 且 \(|b|\le1\)。上端及第二式用 DP64 的尾。模密度中中心项在所列范围指数小，偏位项受
\(\delta(D-1)^{-1}\sum_{l\in\mathbb Z} Q_V(t+l)\le C\delta/D\)
控制。DP51 的紧性由 \(e_B\le\delta+\Pr(|b|>B)\) 给出。DP53 的平台和间隙密度下端由取最近的整位置及 DP64 得到。没有据此在该模型里调用需要 Wilson 括号的 DP16。

### 3　单份首达和稀疏去向

取 \(G(y)=i\) 于 \(|y-r_i|\le D/4\)，中间线性，外侧常延，斜率至多 \(2/D\)。它被 \(K\) 固定。给 \(R=r_i\) 后只在 \(|b|>D/4\) 可能有误差，给其余 \(R\) 后 \(|G(R)-i|\le1\)。由 DP64 及 \(E b^2\le C\)，
\[
 E|A-G(x)|^2\le C\delta,\qquad
 \langle G,H G\rangle\le C\delta/D^2,\qquad
 E_{\rm ref}|A_t-A_0|^2\le C(\delta+t\delta/D^2).
 \tag{DP66}
\]
最后一式用两端三角与单份谱序。给出 \(m_A\gtrsim D^2/\delta,\ p_A(1)=O(\delta)\)。

反向，若 \(F=PF\)，则是位置 \(R\) 的函数。对 \(y\in[r+1/4,r+3/4]\)，给 \(y\) 的条件方差乘 \(y\) 的密度，至少为
\(c_*\delta |F(r+1)-F(r)|^2/(MD)\)。
因为两项的未归一密度均有此量级下端，给 \(y\) 的最优均值相同。区间不交，故
\[
 \|(1-K)F\|^2\ge\frac{c_*\delta}{MD}
             \sum_{r=0}^{MD-2}|F(r+1)-F(r)|^2 .
 \tag{DP67}
\]
把每四个连续号合为一组，\(\Pi_4\) 给组取条件均值。各组位置至多 \(4D\)，质量 \(4/M\)。用组内任两点望远镜再 Cauchy，先对 \(Pf\) 用 DP67 再付 \(\|(1-P)f\|^2\)，得
\[
 \|(1-\Pi_4)f\|^2\le C (D^2/\delta)\langle f,H f\rangle,\qquad
 \langle h,e^{-tH}h\rangle\le 1/2+C\sqrt{D^2/(\delta t)} .
 \tag{DP68}
\]
右式取 \(f=e^{-tH}h\)，用 \(\|\Pi_4 h\|=1/2\) 及 \(\langle f,H f\rangle\le C/t\)。所以 \(m_A\asymp D^2/\delta\)。在该时刻 DP66 给一致有界二阶去向矩，直接有 DE11。

### 4　真实保和的降半时间

DP52 的证明仍成立。这里 \(E t_e^2\le C,\ t_e\le4a\)，给各位置后 \(t_e\) 独立，\(\sum_e t_e^2>C V\) 的上界是 \(C e^{-c_*V/a^4}\)。例如对独立中心化 \(t_e^2\) 的指数矩用 \(\lambda=c_1/a^4\)，每项对数至多 \(C\lambda^2 a^4\)，取小 \(c_1\) 即得。坏事件为中央条件可读，方差直接用有界振幅。其余用 DE55。于是
\[
  \mathcal L_n\le C(e_B+nB\delta^2/D^3+n e^{-c_*V/a^4}),
 \quad
  \mathcal L_{m_A}\longrightarrow0,\qquad
   \min\{n:\Gamma_n\le 1/2\}\gtrsim D^3/\delta^2 .
 \tag{DP69}
\]
在 \(m_A\) 处先固定 \(B\)，再增大。降半时长下端先取大常数 \(B\)，再取 \(D^3/\delta^2\) 的小常数倍。

反向需要保证逐对条件化后能接起来。写 \(v=e_{(A,A')}\)，\(f=T^n v=F(x,x')\) 于 \(n\ge1\)，则 \(|f|\le1\)，\(\|f\|\le1\)。记 \(\omega_r=\Pr(R=r)\)，令
\[
 E_{r,p}=E\left|F(r+b,p+b')-
     E[F(r+b,p+b')\mid(t_e)_{e=1}^V]\right|^2,\qquad
 \sum_{r,p}\omega_r\omega_p E_{r,p}
             =\langle f,(1-T)f\rangle\le C/n .
 \tag{DP70}
\]
\(K\otimes K\) 固定 \(f\)，最后一步为谱序。对任意固定 \(B>1\)，有
\[
 \boxed{\quad E{\bf1}_{|b|,|b'|\le B}
       |F(r+b,p+1+b')-F(r+1+b,p+b')|^2\le C_B E_{r,p} .\quad}
 \tag{DP71}
\]
这一步必须保留所有逐对条件。只给一个总和会令条件方差增大，所得不等式不足以推出 DP71。

**DP71 的证明。** 记 \(v_*=(\sum_e t_e-2V E w)/\sqrt V=b+b'\)。称向量 \(t\) 良好，当每一半根中至少 \(c_* V\) 项 \(3\le t_e\le4\)，且该半 \(\sum t_e^2\le C V\)。由 DP10 的统一密度下端和四阶矩，各半失败概率 \(o(1)\)。\(v_*\) 在任意固定紧段上的密度有一致正下端，由 DP64 的卷积。扣去任一半失败的部分至多是其概率乘另一半归一和的密度上端，后者由同一反演有界。所以**仅留良好 \(t\)** 后的 \(v_*\) 次概率密度在 \(|v_*|\le 2B+1\) 上仍有 \(c_B>0\) 的下端。

固定良好 \(t\)。每个 \(w_e-t_e/2\) 条件独立且对称。\(3\le t_e\le4\) 的分量依 DE54 含固定质量的中心均匀区间，例如 \([-1/4,1/4]\)。拆出独立选择位，固定所有位后以至少一半概率留下 \(c_*V\) 只均匀量。剩余中心化和除以 \(\sqrt V\) 后，给位的方差仍由 \(C\sum_e t_e^2/V\le C'\) 支付，故以至少一半概率落入固定紧段。均匀和的归一密度在任意固定紧段有正下端，按 DP12 的同一特征函数证明即可。由独立性积分，给这个**完整的 \(t\)** 后，\(b\) 在 \(|b-v_*/2|\le 3B+3\) 上密度至少 \(c_B\)。

给 \(t\) 的均值记为 \(c_t\)。对 \(v_*=u+v+1,\ |u|,|v|\le B\)，将
\(F(r+u,p+1+v)\)、\(F(r+1+u,p+v)\)
各减同一 \(c_t\) 再用平方三角。在 \(u\) 上的两项积分分别由上述条件密度下端支付，第二项将 \(u\) 平移一格。给定 \(v_*\) 后只在良好 \(t\) 上积分，用良好部分的次概率密度下端收回 \(du\,dv=du\,dv_*\)。最后用 DP64 上端乘入 \(Q_V(u)Q_V(v)\) 即得 DP71。这里未在路径中重新生成一批 \(t_e\) 来替代本批条件。

沿 \(0\le l<jD\) 依次用
\((r,p)=(r_i+l,r_k-l-1)\) 的 DP71，写 \(F_{ik}=F(r_i+b,r_k+b')\)。固定 \(j\ge1\) 只计 \(i+j<M,\ k\ge j\) 的项。每条路径长 \(jD\)，而给 \(r,p\) 后 \(l\bmod D\) 已定，至多重用 \(j\) 次。由 \(\omega_r\ge\delta/(MD)\) 得
\[
 \frac1{M^2}\sum_{i,k\ {\rm 有效}} E{\bf1}_{|b|,|b'|\le B}
                |F_{ik}-F_{i+j,k-j}|^2
              \le C_B j^2\,\frac{D^3}{\delta^2 n}.
 \tag{DP72}
\]
先限制 \(R,R'\) 为中心，\(|b|,|b'|\le B\)，再把 \(F_{ik}\) 换成 \(j=0,\ldots,J_0-1\) 各平移值的平均，边界外直接丢弃。按 DP72 付误差。换下标后每个新位置最多配到 \(J_0\) 个正交的 \(e_{(i,k)}\)，平均向量范数至多 \(J_0^{-1/2}\)。按 DE8 的有序计数去掉对调负票并补同号对角，得到
\[
 \Gamma_n\le\frac M{M-1}\langle v,T^n v\rangle
 \le\frac M{M-1}\left[
 J_0^{-1/2}+C\left(\delta+e^{-c_*B^2}+\frac{J_0}M\right)
                  +C_B J_0\sqrt{\frac{D^3}{n\delta^2}}\right].
 \tag{DP73}
\]
先取 \(J_0=16\)，再取 \(B\) 大，最后取时长足够大常数倍。合并有
\[
 \boxed{\quad m_A\asymp M L^2\log M,\qquad
 \mathcal L_{m_A}\to0,\qquad
 \min\{n:\Gamma_n\le1/2\}\asymp D^3/\delta^2 .\quad}
 \tag{DP74}
\]
即使整批中央对数随四体积同比，作用刻度已有 \(\sqrt V\) 的余量，单份与保和两份的时长比仍可达 \(D/\delta\)。此反查不具备原作用的局部混合 Hessian、原七批 \(K\)、真实两片号及 DP1 物理史，不能单独排除原模型存在更强结论。


## 九　回到原场，逐个定位慢角向方向

DP57 的平均可能被一条坏隙占满。下面用一组**不共用端点的内部位移**排除这种解释。仍在 DP1–4 的原格，以下结果也允许已知的中心间距有微小不齐。

### 1　在每个间隙的内部起步、内部落地

设 \(a_0<\cdots<a_{M-1}\)，\(I_i=[a_i,a_{i+1}],\ D_i=a_{i+1}-a_i\)。此节 \(D_i\) 指数值间距，与 DP2 的右架微分分开使用。保留 DP53 的峰下端，并在总区间上有
\(p\ge\max(2\alpha_V,c_*\delta/(MD))\)，
\(D\le D_i\le2D,\ D\to\infty\)，\(\epsilon=\Pr(|x-a_A|>D/16)=o(1)\)。不需 DP51。定义
\[
 s_i(n)=\frac1D\int_{I_i}\kappa_n(y)\,dy,\qquad
 \tau_n=\frac{D^3}{n\delta^2},\qquad
 l_n=\mathcal L_n+\epsilon+e^{-c_*V}.
 \tag{DP75}
\]
在相邻间隙中取任意非空子集 \(E\)，要求 \(\max_{i,j\in E}|D_i-D_j|\le b_0/4\)，置 \(\rho_E=|E|/M\)。有
\[
 \boxed{\qquad
 l_n\ \ge\ \frac{c_*\,\rho_E^2}
           {1+\tau_n\big(1+|E|^{-1}\sum_{i\in E}s_i(n)\big)} .
 \qquad} \tag{DP76}
\]
这条式子允许根据 \(\kappa_n\) 选 \(E\)。

**证明。** 对 \(i,j\in E\)，\(b_0/3\le u,v\le b_0/2\)，记 \(t=(D_i-D_j)/2\)。给每个小方块 \(c_*' M^{-2}du\,dv\) 质量，取
\[
       (a_i+u,a_{j+1}-v)
         \longmapsto
       (a_{i+1}-v-t,\ a_j+u-t).
 \tag{DP77}
\]
总和不动，面积 Jacobian 绝对值一。因 \(|t|\le b_0/8\)，两端都在对应峰内，整条线开段严格在 \(I_i\times I_j\) 内。首末边缘分别不重叠，\(c_*'\) 固定足够小即获 DP21 支配，总质量 \(m_\gamma\asymp\rho_E^2\)。即使 \(i=j\)，两个端号仍然按原序和换序给出相反向量。一般地 \((i,j+1)\) 与 \((i+1,j)\) 不同且不可能都同号。

每个矩形只有一个 \(i,j\) 负责穿越。在固定 \(s\) 上 \(v\) 由 \(u\) 确定，故 \(\Theta_s(y)\le C/M^2\)。矩形中有穿越的部分只在 \(s\) 长 \(O(1)\) 的内带，由此
\[
 {\cal R}_{\Lambda_n}(\gamma)
    \le C\,\frac{D^3}{M^2\delta^2}
            \sum_{i,j\in E}\big(1+s_i(n)+s_j(n)\big).
 \tag{DP78}
\]
再看 DP29 的证明。DP30 的 \(j\) 满足 \(\int q_s |j|\le2m_\gamma\)，所以 \(\int q_s|j|^2\le4m_\gamma\)。DP31 右端的 \(1/V\) 随之改成 \(m_\gamma/V\)。因 \(\rho_E\ge1/M,\ M\le C L^{1/4}\)，固定项指数尾可缩小指数后吸收 \(m_\gamma\)。故 DP29 右端的 \(1\) 可换成 \(m_\gamma\)。取最近中心读数的差作 \(F\)，按 DP36 前的三角，得
\[
      c_*m_\gamma^2
       \le C l_n\big(m_\gamma+{\cal R}_{\Lambda_n}(\gamma)/n\big).
 \tag{DP79}
\]
代入 DP78 证明 DP76。全程只用 \(E\) 筛选测试电流，未给实际核附加任何空间移位。

### 2　固定比例的任意坏隙集合都得付费

先取全部间距相同，或总振幅 \(\max D_i-\min D_i\le b_0/4\)。令 \(\tau_n=O(1),\ l_n\to0\)。每个固定 \(0<\zeta<1\)，存在 \(c_\zeta,C_\zeta>0\)，使至少 \(M-1-\zeta M\) 个**不同相邻隙**分别满足
\[
 \boxed{\quad
 \frac1D\int_{I_i}
 \left\langle d,\frac{\mathbf1_{\{0<{\sf A}\le C_\zeta\tau_n l_n\}}}
                         {{\sf A}+n^{-1}}d\right\rangle_y\,dy
             \ \ge\ \frac{c_\zeta}{\tau_n l_n}.
 \quad} \tag{DP80}
\]
确实取 \(\lfloor\zeta M/2\rfloor\) 个 \(s_i\) 最小者作 \(E\)，DP76 给出其平均至少 \(c_\zeta/(\tau_n l_n)\)。相应阶统计量也不少于该平均，故除这一小批外逐项有同阶下端。另一方面 DP58 在包含全部 \(I_i\) 的两端峰内选外侧端点，给
\[
         \sum_i D^{-1}\int_{I_i}\operatorname{Var}(d\mid y)\,dy\le C M .
\]
再删去至多 \(\zeta M/2\) 项，可使每个余项的方差平均 \(\le C'/\zeta\)。于是大于 \(C_\zeta\tau_n l_n\) 的角向谱至多支付
\(C'/(\zeta C_\zeta\tau_n l_n)\)，取 \(C_\zeta\) 足够大即可。若只有若干密集的近等距组，分别对每个固定正比例的组使用同一证明，仍可在该组内按任意小的固定比例删隙。无此条件时 DP76 只对所列的 \(E\) 使用。

**真方向。** 沿用 DP5 中时间边网的全部 \(4^4\) 个平移版本取平均定义 \(R\)。此时 \(R x=1,\ Rh=0\) 仍成立，每一项 DP17 各用两份同一平移，DP6–32 不变。\(d\) 点规不变且对全部格平移不变，因为点规仅在每根的三向力和右架上作同一正交换基。每个 \(Q_e\) 对点规等变，全体之和与平移对易。由此在 DP80 的每个间隙内有实际向量
\[
 \begin{split}
 u_i&=\mathbf1_{\{x\in I_i\}}
          \mathbf1_{\{0<{\sf A}\le C_\zeta\tau_n l_n\}}d,\\
 \|u_i\|_2^2
   &\ge \frac{c_\zeta\delta}{M n\tau_n l_n},\qquad
 u_i\perp\ker{\sf A},\qquad u_i\perp u_j\quad (i\ne j).
 \end{split} \tag{DP81}
\]
第一行两个投影对易，范数下端由 \(p\) 的 DP53 下端及逆乘子至多 \(n\)。非零保证并未用稀有壳上的抽象无穷重数。因 \(K\) 和 \({\sf A}\) 的固定空间相同，按 [SC17](../physical-scales159/README.md) 在它们的整个张成空间上还有
\[
       \langle u,(1-K)u\rangle
               \le C\langle u,{\sf A}u\rangle
               \le C C_\zeta\tau_n l_n\,\|u\|^2 .
 \tag{DP82}
\]
也可将它们一起投到 \(1-K\) 的正窗 \((0,2C C_\zeta\tau_n l_n]\)，Gram 留下至少一半。先固定 \(\zeta\) 后走同史，最后送 \(\zeta\downarrow0\)，或作充分慢的对角选择。这里得到的是单份角向钟的实际非固定方向，并非物理热谱上的 \(M-o(M)\) 个粒子。DP4 的下降与 DP19、80 的扣固定分别在双份和单份完成。

DP80 是对 DP54 反向失败的定量定位。若一批正比例的相邻隙没有这种角向响应，即使其余作用位置任意慢，也不能沿这批历史保持 \(l_n\to0\)。它没有声称原史已经具有 DP53 的密度下端，也没有把 \(n\asymp D^3/\delta^2\) 换成未经检验的 \(m_A\)。


## 十　不设带形时，稠密去向必须在哪里付费

还有一个独立用法。它回到 DE11 的原号，不要求 DP43 的中心甚至不要求各号的作用支撑连通。对给定时长 \(m\) 取 DP38–42 的等概率箱和任意 \(k\) 连箱组 \(B\)。记
\[
 \begin{split}
 P_A(v)&=\Pr_{\rm ref}(A_v\ne A_0),\\
 R_0(B)&=\int_B dy/\sigma(y),\qquad
 R_m(B)=\int_B (1+\kappa_m(y))\,dy/p(y).
 \end{split}\tag{DP83}
\]
这里给定 \(x\) 后的单份 \(\kappa_m\) 与 DP20 同一张表。假设
\[
 \log(1+m)=o(V/\beta^2),\qquad m/\log V\to\infty,\qquad
 \lim_{\lambda\downarrow0}\limsup_{\text{同史}} P_A(\lambda m)=0 .
 \tag{DP84}
\]
取 \(m=m_A\) 时前两条已知。若 \(m=O(v_0)\)，最后一条由 [EX97](../physical-press169/TRIPLE.md) 及单调性直接成立。其余 \(m_A/v_0\) 无界的情形需要另核对。

**结论。** 假定给 DP38 的箱号 \(I\) 后，原号具任意给定精度的有界项静态名单，即 DP39 下的同一个条件。若 DE11 失败，则有固定 \(\epsilon_0,c_0,C_0>0\)，对任意大的固定 \(k\) 在充分晚子列上，至少 \(\epsilon_0 M/k\) 组各自同时满足
\[
 \boxed{\qquad
   R_0(B)\le C_0 m M/k,\qquad
   \int_B\frac{\kappa_m(y)}{p(y)}\,dy\ge c_0\, k m M .
 \qquad} \tag{DP85}
\]
因此在造成稠密去向的组里，两种费用之比至少是 \(k^2\) 阶。特别在每个固定 \(C_0\) 的低费用组中，若
\[
 \limsup_{k\to\infty}\limsup_{\text{同史}}
       \frac{k}{M}\#\{B:R_0(B)\le C_0m M/k,\quad
                         R_m(B)\ge c_0 k m M\}=0
                \qquad (\text{每个固定 }c_0>0),
 \tag{DP86}
\]
则有原号 DE11。在 \(m=m_A=O(v_0)\) 的分带支，只须核对这条没有端点转移概率的单份条件。比值 \(R_m/R_0\) 在低费用组上按组数紧已足够。也允许该比值发散，只要不在正比例的低费用组上达到 \(k^2\) 阶。DP86 在没有任何低费用组时回到 DP39。

### 1　沿作用轴的条件导数

设 \(t=\lambda m\)，先固定 \(0<\lambda<1\)。取
\[
 g=e^{-tH}h,\qquad \mu(y)=E[g\mid x=y],\quad
 E_t(y)=E[|D g|^2\mid y]+\langle g,({\sf A}+1/m)g\rangle_y .
\]
两向量均在概率单纯形，\(\int p\mu_i=p_i\)。由谱序，
\[
 E|g-h|^2\le P_A(t),\qquad \int p(y) E_t(y)\,dy\le C/(\lambda m) .
 \tag{DP87}
\]
对角向项，先分到 \(H\le\tau\) 及其补。前者由每根角向亏投影小于等于该根完整热浴亏投影及 [OD51](../physical-order166/README.md) 的小谱上端支付，后者由 \(\|{\sf A}\|\le4V\) 和 \(V e^{-2t\tau}=o(1/m)\) 支付。两部分用平方三角。这里未把任意函数的角向型都比较到常数倍 \(H\)。

由 DP7 的分部，对 \(O\) 内任一紧区间
\[
 \mu'(y)=E[Rg\mid y]-E[g(d-\bar d)\mid y],\qquad
 |\mu'(y)|\le C\sqrt{(1+\kappa_m(y)) E_t(y)}
                            + E[|r|\mid y] .
 \tag{DP88}
\]
在 DP19 的 \(r\) 以外，后一项按 \({\sf A}+1/m\) 与其逆作 Cauchy。前一项用 \(R\) 的系数向量给定 \(y\) 的二阶矩上端。确实 DP5 各时间边只出现固定次，系数平方和至多 \(C V^{-1}\sum_a u_a^{-2}\)，用 DP9、13。同时 \(Rx=1\) 给出 \(1\le C E[|Dx|^2\mid y]\)，故在 \(O\) 上甚至有 \(\sigma\asymp p\)。导数先按分布，\(g\) 可由光滑函数在型范下逼近，在各紧区间上右端可积，故 \(\mu\) 有局部绝对连续版本。所有不交的此类区间上，末项积分相加不超过 \(C\alpha_V^{-1}e^{-c_*V}\)。

在 \(R_0(B)\le C_0m M/k\) 的组内，整个闭区间都在 \(O\)。因为其质量 \(k/M\) 要求有一点 \(p\ge\sqrt{\alpha_V}\)。若同组有一点 \(p\le\alpha_V\)，按 DP26 证明中的密度对数导数，区间内 \(2\alpha_V\le p\le\sqrt{\alpha_V}\) 的长度至少一，而在该处 \(\sigma\le C p\)，与 DP84 第一条矛盾。若改用 \(\int_B 1/p\le C_0m M/k\) 筛组，同一证明也把组限制在 \(O\) 内。于是两种筛法只差固定倍门槛。

**只查边缘的版本。** 特别在 \(m=m_A\) 处，DP39 可将 \(\sigma\) 换成 \(p\) 而不改结论，这一步既不需 DP84 末条也不需 \(m_A=O(v_0)\)。除静态名单之外，检验只要一份场的作用边缘密度。若另用 DP85–86，仍须读角向表。对任意 \(B\subset O\) 的紧区间，DP88 积分给
\[
  \operatorname{Var}_{B}^{\rm path}(\mu)
  :=\int_B|\mu'(y)|dy
  \le C\sqrt{R_m(B)\int_B p E_t}
                      +C e^{-c_*V}.
 \tag{DP89}
\]
这里的变差是沿区间的弧长，不是条件方差。

### 2　有界名单迫使长区间内反复改号

DE11 失败时，由 DP39–42 的静态名单转接及逆否，存在 \(C_0,\epsilon_1>0\) 和任意大的 \(k\)，使相应 \(R_0(B)\le C_0m M/k\) 的组至少 \(\epsilon_1 M/k\) 个。取固定 \(d\) 项的名单 \(J(I)\)，边缘漏量至多 \(\epsilon_1/100\)。由 DP84 先选定充分小的固定 \(\lambda\)，使 \(P_A(\lambda m)\le\epsilon_1/100\)。于是
\[
 \int p(y)\sum_{i\notin J(I(y))}\mu_i(y)\,dy\le\epsilon_1/50 .
 \tag{DP90}
\]
确实左边正是从初箱的名单未命中时刻 \(t\) 的原号的概率。这样在丢掉至多 \(\epsilon_1 M/(4k)\) 组后，每一余组在至少一半质量处有某个 \(\mu_i(y)\ge1/(2d)\)。

把每个余组按 \(\mu\) 的弧长切成每段变差至多 \(1/(4d)\) 的小段。若小段有一点上述性质，整段同一坐标 \(\mu_i\ge1/(4d)\)，该段的平衡质量至多 \(4d p_i\le5d/M\)。用小段数的上端得
\[
       k/(2M)\le(1+4d\operatorname{Var}^{\rm path}_{B}(\mu))\,5d/M,
 \qquad
       \operatorname{Var}^{\rm path}_{B}(\mu)\ge c_d k\quad(k\ge20d).
 \tag{DP91}
\]
再由 DP87 删掉至多 \(\epsilon_1 M/(4k)\) 组，使每一余组 \(\int_B p E_t\le C_{\epsilon_1,\lambda}k/(Mm)\)。DP89 逐组给 \(R_m(B)\ge c_0' k m M\)。扣去已知的 \(\int_B 1/p\le C C_0 m M/k\) 即得 DP85。所有删组只在证明中使用。全程没有用角向条件律代替真实扩散的首末表。

进一步，若在上述余组里 \(\int_B\operatorname{Var}(d\mid y)\,dy/p(y)\le C_2 m M/k\)，则 DP85 中的 \(\kappa_m\) 可以只取
\(0<{\sf A}\le C_3/k^2\)，取 \(C_3>2C_2/c_0\) 即可。相应不同组的向量 \(\mathbf1_{\{x\in B\}}\mathbf1_{\{0<{\sf A}\le C_3/k^2\}}d\) 仍按 DP81 互相正交、点规和平移不变。这个加权方差条件并非 DP58 自动给出，因这里有 \(1/p\) 权。


### 3　分带很密时，既不预设密度平台，也不预设双份慢

仍是同史原号。仅取 DP43 的 \(\epsilon=o(1)\)，实际相邻间距在 \([D,2D]\)。**不设** DP51、53、84，不设 \(\mathcal L_n\to0\)，中心可以不等距。DP46 已给 \(D\to\infty\)。存在固定 \(C_4\)，置
\[
        F_D=D\exp(C_4D^2),\qquad F_D=o(v_0).
 \tag{DP92}
\]
后一条件例如 \(D^2=o(\log v_0)\)。则每个固定 \(\zeta>0\)，除至多 \(\zeta M\) 个相邻隙以外，每一隙都有位于两相邻带内的左右端点，给出区间 \(J_i\)。这些区间的内部彼此不交，且
\[
 \boxed{\begin{split}
 &\frac1D\int_{J_i}
 \left\langle d,
   \frac{\mathbf1_{\{0<{\sf A}\le C_\zeta F_D/v_0\}}}{{\sf A}+1/v_0}
       d\right\rangle_y\,dy\ge c_\zeta \frac{v_0}{F_D},\\
 &\left\|\mathbf1_{\{x\in J_i\}}
         \mathbf1_{\{0<{\sf A}\le C_\zeta F_D/v_0\}}d\right\|_2^2
           \ge \frac{c_\zeta}{M}\,e^{-2C_4D^2}.
 \end{split}} \tag{DP93}
\]
在 \(D^2=o(\log v_0)\) 时窗上端为 \(v_0^{-1+o(1)}\)。这是给同一个明确的作用速度散度 \(d\) 的结论，允许其在这些窗内的总质量趋零。它没有借用双份降半或单份首达的附加上端。

**从峰质量取得下端。** 在 DP47 的独立余量分解中，令 \(\nu\) 为给其余场后的条件均值，令 \({\cal G}\) 为好外部。取定 \(\zeta\) 后，除固定任意小的一部分号，每个余号都满足
\[
 \Pr({\cal G},|\nu-a_i|\le r+B_\zeta)\ge c_*/M,\qquad
 p(y)\ge \frac{c_\zeta}{M}e^{-C_4D^2}
             \quad (|y-a_i|\le 4D).
 \tag{DP94}
\]
第一式因 \(E|x-\nu|^2\le C\)，先取固定 \(B_\zeta\) 足够大，再用 \(\epsilon=o(1)\) 和 \(p_i\ge3/(4M)\)。第二式在这些外部上直接积分 DP47，\(r\le D/16\)，指数系数 \(C_4\) 可独立于 \(\zeta\)。事实上只从第一只余号的外部出发，在所有中心的凸包向外各加 \(3D\) 的整个区间都有 \(p\ge(c_\zeta/M)\exp(-C M^2D^2)>2\alpha_V\)。因为 DP1 和 DP92 给 \(M^2D^2=O(L^{1/2}\log L)=o(V/\beta^2)\)。这一较弱下端只用于允许整段分部。没有将“给定其余场”偷换为“给定精确总作用”。

**用短时稳定代替首达。** 在 DP87 中改用 \(m=v_0\) 及 \(t=XL^2\)，实数时长直接代 DP20。按 EX97，
\[
 E|g-h|^2=O(1/\log X),\qquad
 \int p E_t\le C/v_0 .
 \tag{DP95}
\]
确实 \(t\langle g,Hg\rangle\le C P_A(t)\)，角向用 DP87 同一截谱，\(V e^{-2t\tau}=o(1/v_0)\)。给 \(x\) 用最近中心的基向量估计 \(h\)，均方误差至多 \(2\epsilon\)。故 \(E|\mu(x)-h|^2=o(1)\)。除 \(o(M)\) 个号外，都能在自己的 \(B_i\) 内选一点 \(y_i\) 使 \(\mu_i(y_i)>7/8\)。同一号左右共用该点。

保留相邻两端都已选点、且 DP94 成立的间隙，令 \(J_i=[y_i,y_{i+1}]\)。再删去任意小固定比例，按 DP95 有 \(\int_{J_i}p E_t\le C_\zeta/(M v_0)\)。区间两端 \(\mu\) 的变化至少 \(3/4\)。DP89 只需要区间在 \(O\) 中，故
\[
 c_\zeta M v_0
       \le\int_{J_i}(1+\kappa_{v_0})\,dy/p(y)
       \le C_\zeta M e^{C_4D^2}\int_{J_i}(1+\kappa_{v_0})\,dy .
 \tag{DP96}
\]
由 DP92 和 \(|J_i|\le3D\) 可删去常数一。最后取第一、末只余号外侧距离 \(D\) 至 \(2D\) 的两段。DP94 和 \(p\le C\) 允许各取一点使
\(|(\log p)'|\le C_\zeta(D+\log(2M)/D)\)。
DP58 在这两点之间给 \(\sum_i\int_{J_i}\operatorname{Var}(d\mid y)\le C_\zeta M D\)。再删去任意小固定比例后，每个余项方差积分至多 \(C_\zeta' D\)。按 DP80 的截谱论证得到 DP93 第一行，按 DP94 与逆乘子上端 \(v_0\) 得第二行。预先分配各次删去的固定比例，合计不超过 \(\zeta\)。DP81、82 的不变性、正交性和扣固定仍成立。

DP93 表明，在此档中心距上，若要只靠作用带解释原号稳定，就还须让单份角向的这个平移不变局部和在几乎每个间隙上都具有相应低频响应。当 \(D^2\) 达到充分大常数倍的 \(\log v_0\) 时，DP94 的下端已不足以推出 DP93，仍需 DP53 或另一个有效估计。第八节反查恰可落在这种间距。


## 十一　原史的不分带结论

DP93 的方法还能在**没有任何中心、名单、间距和双份下降假设**时使用。以下 \(D\ge1\) 只是任选的实长度，可以固定，也可随格变。取一个绝对常数 \(C_5\)，\(F=D\exp(C_5D^2)=o(v_0)\)。对每个固定 \(0<a<1\) 有常数 \(c_a,C_a>0\)。在同史每个充分晚的格上，至少有下列一项成立。

1. 作用分布宽。任意长 \(c_a M D\) 的实区间最多装下质量 \(a\)，即
\[
          \sup_b\Pr\{b\le x\le b+c_a M D\}\le a .
 \tag{DP97}
\]
2. 原号直接检出角向慢分量。扣掉全部角向固定方向后仍有
\[
     \big\|\mathbf1_{\{0<{\sf A}\le C_a/v_0\}}h\big\|_2^2\ge c_a .
 \tag{DP98}
\]
3. 指定的标量 \(d\) 检出角向慢分量。存在至少 \(c_a M\) 个内部两两不交、长至多 \(D\) 的区间 \(J\)，分别有
\[
 \boxed{\quad
  \big\|\mathbf1_{\{x\in J\}}\,
           \mathbf1_{\{0<{\sf A}\le C_a F/v_0\}}d\big\|_2^2
               \ge \frac{c_a}{M}e^{-2C_5D^2}.
 \quad} \tag{DP99}
\]
   它们全在违反 DP97 的那一段内，且可得 DP93 第一行相应的积分下端。

常数一次选定，可把各项的 \(c_a\) 同时减小。三项不必互斥。若 DP98 或 DP99 成立，则
\[
 \boxed{\quad
 \dim\mathbf1_{\{0<{\sf A}\le C_a F/v_0\}}\ge c_a M,\qquad
 \dim\mathbf1_{\{0<1-K\le C'_a F/v_0\}}\ge c_a M .
 \quad} \tag{DP100}
\]
尤其 \(\operatorname{Var}(Y)/V\le C M^2\) 对任意固定 \(C\) 成立时，取 \(a=1/2\)，再取依赖 \(C\) 的充分大**固定** \(D\)，即得固定倍 \(1/v_0\) 的窗。对任意固定 \(0<\eta<1\)，取 \(D^2=\eta\log v_0/(4C_5)\) 则有只含原作用和扣固定角向谱的无条件二选一
\[
 \boxed{\begin{gathered}
  \displaystyle \frac{\operatorname{Var}(Y)}{V}
                          \ge c_\eta X^2\log v_0
   \qquad\text{或}\qquad
  \displaystyle \dim\mathbf1_{\{0<1-K\le v_0^{-1+\eta}\}}\ge c_\eta X .
 \end{gathered}} \tag{DP101}
\]
第二项还可同时取 \({\sf A}\) 的相应窗。若走的是 DP99，总检出平方至少 \(c_a v_0^{-\eta/2}\)，并且在 \({\sf A}\) 一侧可在完整点规、格平移不变空间内取这些方向。与 [SC6](../physical-scales159/README.md) 比较，固定比热系数的情形有 \(1/v_0\) 窗和具体检出量。DP101 另将比热门槛提高一项对数，代价是允许角向窗按 \(v_0^\eta\) 放宽。这里比热沿用格归一 \(\operatorname{Var}(Y)/V\)，不声称它有物理极限。

### 1　用单份热平滑分两种情形

仍取 DP95 的 \(g,\mu\)。记 \(Q_x=\|(1-\Pi_x)h\|^2\)。若 \(Q_x\ge a/4096\)，由 [DK20](../physical-dirac170/SHELL.md)，
\(\|(1-\Pi)h\|^2\ge a/4096-o(1)\)。同时
\[
 \|\mathbf1_{\{{\sf A}>C_a/v_0\}}h\|^2
        \le 2\|g-h\|^2+2(v_0/C_a)\langle g,{\sf A}g\rangle
        \le o(1)+C/C_a .
 \tag{DP102}
\]
取大 \(C_a\) 即得 DP98。将第 \(i\) 列 \(h_i\) 除以 \(\sqrt{p_i}\)，得到正交单位族。DP98 令该族在所列谱投影上的压缩迹至少 \(c_a M\)，故其秩也至少这么大。

否则
\[
  E|\mu(x)-h|^2
      =Q_x+\|\Pi_x(g-h)\|^2\le a/4096+o(1),\qquad
  \Pr\{\max_i\mu_i(x)<7/8\}\le a/32
 \tag{DP103}
\]
对充分晚的格成立。第一式为正交分解，第二式用 \(h\) 每点是某只坐标的单位向量。这里没有先把 \(h\) 改成作用号。

### 2　从一段高质量区间取出许多不相交的短区间

若 DP97 不成立，取质量至少 \(a\)、长 \(c_a M D\) 的一段 \(U\)。令 \(c_a\le a/64\)，将它从左到右分成至多 \(aM/32\) 个长不超过 \(D\) 的格段 \(B\)。用 DP94 中的好外部 \({\cal G}\) 和条件均值 \(\nu\)。仍选一批互不共面的时间边，给其余场后，保留的这批中至少固定比例有六钉长度不低于三。先取 \(B_a\) 足够大使 \(\Pr(|x-\nu|>B_a)+\Pr({\cal G}^c)\le a/16\)。只留满足
\[
   \Pr\{{\cal G},\ \operatorname{dist}(\nu,B)\le B_a\}\ge 1/M
 \tag{DP104}
\]
的格段。被删总质量至多 \(a/32+a/16\)，因为在其余事件上，\(x\) 落进某段必有 \(\nu\) 落进该段的扩大区间。DP47 逐段给
\[
 p(y)\ge (c_a'/M)\exp(-C_5D^2)\quad(y\in B,\ B\ {\rm 保留}).
 \tag{DP105}
\]
这里 \(B_a\) 只影响前面的常数，可由 \((D+B_a)^2\le2D^2+2B_a^2\) 取绝对的 \(C_5\)。从任一保留段出发，按同一证明在 \(U\) 左右各扩 \(2MD\) 的整个区间都有 \(p\ge(c_a'/M)\exp(-C M^2D^2)>2\alpha_V\)。DP1 给 \(M^2D^2=o(V/\beta^2)\)。所以 \(\mu\) 在此处有连续版本，且 DP58 可在全段用。两端在离 \(U\) 为 \(MD\) 至 \(2MD\) 的段上各选一点，用 \(\|p\|_\infty\le C\) 和上述下端对 \(\log p\) 作中值估计，得两点的对数导数各至多 \(C_a M D\) 的绝对值。因此
\[
          \int_U\operatorname{Var}(d\mid y)\,dy\le C_a M D .
 \tag{DP106}
\]

在保留格段里，\(\max_i\mu_i(y)\ge7/8\) 的点合计质量至少 \(a/2\)。每个坐标 \(i\) 满足 \(\mu_i\ge7/8\) 的点合计质量至多 \(8p_i/7\le10/(7M)\)。所以各格段内能达到此值的不同坐标数相加至少 \(7aM/20\)。每格段每个这样的坐标在段内选一个代表点，按作用值排序。零质量端点可先去掉。一个点不可能担当两个坐标。把相邻代表点之间各取一段 \(J\)，两端条件均值的欧氏距离至少 \(3/4\)。扣去每个格段一次，仍有至少 \(aM/4\) 个这样的 \(J\)，内部不交。没有假定给定坐标在作用轴上只出现一次。

由 DP95、106 可同时保留其中至少 \(aM/8\) 个，使
\[
       \int_J p E_t\le C_a/(M v_0),\qquad
       \int_J\operatorname{Var}(d\mid y)\,dy\le C_a D .
 \tag{DP107}
\]
对这些 \(J\)，以 DP105 代替 DP94 作 DP96，继而作同一个正低谱截断就给 DP99。DP98 的秩证明和 DP99 的正交性分别给 DP100 第一式，DP82 的全子空间论证给第二式。若 DP97 成立，将区间取在均值两边，各长 \(c_a M D/2\)，直接得 \(\operatorname{Var}(x)\ge(1-a)c_a^2M^2D^2/4\)。这证明 DP101 及其之前的固定 \(D\) 断言。

这条三分法不要求任何时钟达到降半，因而可以与实际 \(m_A\) 处的 DP29、DP85 分开检验。它只给角向钟的必要慢化或原作用的分散，没有排除任何一项，特别未把双份核的层内电阻当成角向慢方向的充分原因。


### 3　直接在七批扫描和有界读数上验，排除稀有壳误读

[AG1–4](../physical-angle160/README.md) 已经证明固定格的七批扫描在每个正小窗内都有无穷维。**DP100 的裸维数不能单独作证据。** 所以还要检验 DP98、99 对实际 \(1-K\) 的投影大小，并使读数有界。令
\[
    B_\angle\in\{{\sf A},1-K\},\qquad
    {\cal P}_{B_\angle}(u)=\mathbf1_{\{0<B_\angle\le u\}} .
\]
两者的核完全相同，与作用乘法都对易。对后者，由 DP82 用到的全空间型上端和预解式逆序，在每层上有
\[
 \left\langle d^\perp,(1-K+t^{-1})^{-1}d^\perp\right\rangle_y
              \ge c_* \kappa_t(y) .
 \tag{DP108}
\]
不要求两个算子彼此对易。DP107 的方差控制对同一 \(d\) 有效，故在截谱前用 DP108，截谱时仍付同一份方差上端，DP99 对两只 \(B_\angle\) 同时成立，调整固定常数即可。DP98 直接在 DP102 对 \(g\) 用 \(1-K\preceq C{\sf A}\)。同一理由也把 DP80、93 的**检出量**传给七批扫描。点规和格平移下不变的是 \(d\)、作用区间及 \({\sf A}\) 的相应输出。七批次序可能随平移而变，不断言 \(K\) 的输出仍对每个平移不变。

还有一个比 DP6 更强的矩界。\(Rd\) 是有限重叠局部量的平均，按 DP6 的同一证明将每项取二范有 \(E|Rd|^2\le C\)。于是
\[
       E d^4=E R(d^3)=3E[d^2 Rd]\le C(E d^4)^{1/2},
       \qquad E d^4\le C .
 \tag{DP109}
\]
可先对正则化的 \(R_\varepsilon,d_\varepsilon\) 作相同分部，逐项导数由 DP6 后的逆矩支配，再在固定格上送 \(\varepsilon\downarrow0\)。这里 \(Rd\) 的有限重叠也适用于 DP5 的不同平移版本之间。

对 DP99 的那些 \(J\)，只删去固定小部分便可取 \(E[\mathbf1_{\{x\in J\}}d^4]\le C_a/M\)。令
\[
       Q_D=C_a' e^{C_5D^2},\qquad
       b_D=\max(-1,\min(1,d/Q_D)).
\]
则各余段按 \(L^2\) 范
\(\|\mathbf1_{\{x\in J\}}(d-Q_D b_D)\|^2\le C_a/(M Q_D^2)\)。
先取 \(C_a'\) 足够大，再对 DP99 用平方根三角，得到两只 \(B_\angle\) 同时满足
\[
 \boxed{\quad
 \big\|\mathbf1_{\{x\in J\}}\,
        {\cal P}_{B_\angle}(C_a F/v_0)b_D\big\|_2^2
           \ge \frac{c_a}{M}e^{-4C_5D^2}
        \quad\text{各自成立于至少 }c_a M\text{ 个 }J .
 \quad} \tag{DP110}
\]
所以 DP101 后一项的实质可写为
\[
 \boxed{\begin{gathered}
 \displaystyle \frac{\operatorname{Var}(Y)}{V}\ge c_\eta X^2\log v_0
 \quad\text{或}\\
 \displaystyle
 \big\|{\cal P}_{B_\angle}(v_0^{-1+\eta})h\big\|^2
     +\big\|{\cal P}_{B_\angle}(v_0^{-1+\eta})b_D\big\|^2
        \ge c_\eta v_0^{-\eta}
 \qquad\text{对两只 }B_\angle\text{ 同时成立}.
 \end{gathered}} \tag{DP111}
\]
仍取 \(D^2=\eta\log v_0/(4C_5)\)，故 \(C_a F/v_0\le v_0^{-1+\eta}\) 充分晚成立。DP98 的分支甚至在 \(C_a/v_0\) 内有固定下端。取固定 \(D\) 时，DP110 的总量也有固定下端。作用区间的指示可与谱投影交换，故概率 \(o(v_0^{-\eta})\) 的壳集不能单独支付 DP111。有界截断保留在读数定义里，未截断的 \(d\) 满足更强的 DP99。

[AG24–32](../physical-angle160/README.md) 已给任意固定倍 \(X^2\) 的单层比热条件和允许退层的多项式条件，[DK22–25](../physical-dirac170/SHELL.md) 还从作用区间控制首末差的可预测性。这里 DP111 全在**当前同一层**上，明确给出比热多一项 \(\log v_0\) 时仍留下的有界读数和正窗尺度，付出的代价是允许检出质量按给定小幂衰减。这项结论仅对当层的辅助角向钟成立。


### 4　回到 (29)，两张单份自相关表的固定下降判据

三分法还能把一个下降检验压到原七批扫描的两个时刻。仍用 DP97 的 \(a,D\)，假设至少一段长 \(c_a M D\) 的区间装下质量大于 \(a\)。对任意读数 \(w\) 和正整数 \(j\) 只取单份
\[
       C_w(j)=\langle w,K^j w\rangle-\|\Pi_x w\|_2^2\ge0,
 \qquad
       j_D=\left\lfloor v_0/(C_a F)\right\rfloor .
 \tag{DP112}
\]
\(C_a\) 取 DP110 的窗常数，必要时增大。这里减去给定作用的部分，保留罕见壳其余固定根，使 \(C_w\) 可直接给所需上端。对所有 \(n\ge1\)，有
\[
 \boxed{\qquad
     c_a\ \le\ C\mathcal L_n+C_h(n)
                         + C_a e^{4C_5D^2}\, C_{b_D}(j_D).
 \qquad} \tag{DP113}
\]
**证明。** 对 \(Q_x\ge a/4096\) 的情形，直接用
\[
       Q_x-C_h(n)=\langle h,(1-K^n)h\rangle\le C\mathcal L_n .
 \tag{DP114}
\]
为核实末式，对 \(0\le B=1-K\le1\)，有 \(1-(1-B)^n\preceq 2n B(1+n B)^{-1}\)。由 \(B\preceq C{\sf A}\) 和预解式逆序，右边至多 \(C' n{\sf A}(1+n{\sf A})^{-1}\)。后者的 \(h\) 二次型乘二，正是 \({\sf A}_2\) 的同一预解式在 \(Jh\) 上的值，因为两个加性空间在去均值后正交。再由 \({\sf A}_2\preceq G\) 及 DP4 即证。这里没有把 \(K^n\) 说成双份运动的边缘核。

对 \(Q_x<a/4096\) 的情形，按 DP103–110 走到 \(1-K\) 的有界标量分支。对 \(0<u\le1/2,\ j=\lfloor1/u\rfloor\)，\((1-u)^j\ge e^{-2}\)。故 \(C_{b_D}(j_D)\) 至少是 DP110 合计下端的 \(e^{-2}\) 倍，得 DP113。额外的固定项至多 \(C e^{-c_*V}\)，由 DK20 对这两只有界读数直接适用。

例如取任意固定 \(0<\eta<1\)，\(a=1/2\)，DP111 的 \(D\)，读 \(n=m_A\)。由于 \(j_D\ge\lfloor v_0^{1-\eta}\rfloor\)，单份正收缩给出
\[
 \boxed{\begin{gathered}
   \operatorname{Var}(Y)/V=o(X^2\log v_0),\quad
   C_h(m_A)=o(1),\quad
   C_{b_D}(\lfloor v_0^{1-\eta}\rfloor)=o(v_0^{-\eta})\\
    \Longrightarrow\quad \liminf(1-\Gamma_{m_A})>0 .
 \end{gathered}} \tag{DP115}
\]
若 \(\operatorname{Var}(Y)/V=O(X^2)\)，DP113 可用固定 \(D\)。此时还能单独用 \(C_h(m_A)=o(1)\)。确实 [DK16、25](../physical-dirac170/SHELL.md) 给 \(d_{m_A}\ge c>0\)，在 DK16 取 \(b=\Pi_x h\) 立即得 \(Q_x\ge d_{m_A}\)，代入 DP114 即可。这说明第二张表的用处主要在超出固定倍 \(X^2\) 的比热档。DP113 也允许两项足够小的固定上端。所有读数均在同一个裸层上。DP115 给出无 \(R_c\) 的充分条件，尚未核定原史满足它。特别当 \(m_A/v_0\) 很大时，标量表仍须在所写较早的时刻核对，不能只看角向钟已走到 \(m_A\) 以后的读数。


## 十二　物理排错和限序

沿 [双片](../physical-noether168/CHECKS.md)、[热边界](../physical-current174/EARLY.md) 和 [TD 反查](../physical-twins176/CONTROLS.md)。以下用 \(Y_{\rm th}\) 表物理热厚，\(x_{\rm box}\) 表横宽，勿与 DP2 的格作用 \(Y\) 和标量 \(x\) 混用。

**紧圆与自由场。** \(U(1)\) 的一个共面混合块只有 \(|\cos\theta_p|\) 一只奇异值，在 \(\pi/2\) 消失，DP14 的 Gram 恒为零。某一方向全体边同加一角，所有面和 \(x\) 不动，绕圈相位却可改变。故不能用其作用投影证明谐和自由度混合。

再取去纵向和谐和的自由 Maxwell 一份或三色。四维非紧高斯的每个非零欧氏格动量在每色有三只实自由度，复共轭对按实维计。故有 \(3 n_c(V-1)\) 个标准实高斯的平方和除二作为总作用，\(n_c=1,3\)。直接得
\[
 \operatorname{Var}(Y/\sqrt V)=\frac{3 n_c(V-1)}{2 V}.
\]
DP46 由同尺度涨落可类比得到，DP43 的许多分离带却不可能。若 \(r\) 有界，平动后高斯平方和的密度在任何固定紧段有一致正下端，按 DP46 同样的覆盖论证。若 \(r\to\infty\)，由方差紧性一个定长区间可收取九成质量，它至多交一带，与各号质量上端及 \(\epsilon\to0\) 相抵触。此排除只涉及作用分带这一种机制，物理横模仍无质量。

具体地取 \(n_t=Y_{\rm th}/a_{\rm lat},\ N=x_{\rm box}/a_{\rm lat},\ 8\mid n_t\)，写 \(d_0^*=4\sin^2(\pi/N)\)，\(d_j=4\sin^2(\pi j/n_t)\)。横模的辅助二次根与物理读数，还有间距 \(n_t/4\) 双片对时间零模的线性可见方差比例，依次为
\[
 2d_0^*,\qquad
 Y_{\rm th}E=2n_t\operatorname{arsinh}\sin(\pi/N),\quad 2Y_{\rm th}E,\qquad
 r_0=\frac{2/d_0^*}{\sum_{j=0}^{n_t-1}(1+\cos(\pi j/2))/(d_0^*+d_j)} .
\]
第三项为反动量的零总动量对。按高斯双片条件，中心二次式的比例为 \(r_0^2\)。方盒先加细，\(2n_t^2 d_0^*\to8\pi^2\)，物理两项趋 \(2\pi,4\pi\)，均低于 32。分母留 \(j=0,\pm1\) 即 \(r_0\le2/3\)。每一有限形状先加细，再固定热厚放宽横向，乘过 \(n_t^2\) 的辅助根按 \((Y_{\rm th}/x_{\rm box})^2\) 消失，后两者按一次方消失，\(1-r_0^2=O((Y_{\rm th}/x_{\rm box})^2)\)。固定横宽先延柱读 \(E=2\pi/x_{\rm box}\)，再放宽仍消失。三色只改重数。方盒辅助门槛不能替代真实的横长极限。

**共形与热临界。** 两味伴随 Dirac 的形式两圈多项式 \(2-40z\) 在 \(1/20\) 的零点不能判相。等比热迹有限和严格对数凸与能量按盒长倒数下降可并存，取 \(J(t)=1+3e^{-t/2}\)，即有 \(J(1)J(3)>J(2)^2\)。物质改变六钉条件与 DP14。换轴时须搬运反周期热自旋结构，不能换周期超迹。另一方面固定真实热临界厚 \(Z_c=1/T_c\)，其余三轴增大，\(Z_c/u_j\to0\)，可有三维 Ising 型慢化。若固定裸 \(N_\tau\) 先加细，\(N_\tau a_{\rm lat}\to0\)。两者都不在 DP1 的四轴同史同比上。

**紫外双模。** 正弦、余弦归一实模逐点平方和为 \(2/V\)，中心化后低频和 \(k=\pi/2\) 的对角项同时抵消。总动量均可为零，后者辅助二次根 \(8\sin^2(k/2)=4\)，物理能量却是格距倒数阶。裸 \(1/\beta\gg L^{-2}\)，单根 Haar 的 \(3/\beta\) 不能充当点规不变的物理激发。DP81 的向量虽已点规和平移不变，仍在单份角向钟上。DP4 的双份保和钟、参考扩散和该角向钟都没有给出物理热谱的能量识别或[原式 (58)](../physical-stride168/INPUT.md)。

## 十三　独立复算

在本目录执行

~~~sh
python3 -IB check.py --lean
~~~

[check.py](check.py) 使用 Python 3、NumPy 与已有 Lean 4.32.0，只读 Mathlib 缓存，不下载依赖，不生成证明对象。没有调用采样器或启动 Wilson 链。所有几何、矩阵、有限穷举与卷积输入均由程序确定性构造。

| 范围 | 实际核对 |
|---|---|
| DP2–18 | \(8^4\) 上 24,576 张非交换基本面，正格四色、内点曲线、全部共面混合块的奇异值和光滑左逆。另以复步长在两个相邻方向分别微分，核 432 个跨份括号。点规变换前后核实归一时间边速度及其散度。 |
| DP3–4、19–33 | 完整 256 态双份控制，11 个总作用层，直接构造两个标记分别保和的条件投影、所有单份列的二次型及固定投影。把两个约束换成一个总和，最大条目误差 \(0.123794\)。把 DP33 的伙伴校正错写成减号，最大读数偏差 \(0.179309\)。 |
| DP21–50 | 七点全部 5,040 种端点排列。逐点重建非负穿越和带标记的有向流，独立核边界、单调原函数与分部符号。另核 261 组精确有理数费用和 23,151 项压紧距离。按实际伙伴总和筛得 189 个可用位置，另有 93 个若只看本隙会误收。 |
| DP9–13、46、64、71 | 48 组三球边缘倾斜卷积，正负两侧分别倾斜再还原，避免 FFT 尾部的舍入误差被二阶矩放大。81 组给定整批逐对和后的内部平移平方比较。此处有限网格求积只核公式。 |
| DP59–74 | 独立离散对照用三只公平位代替连续三球，每一位仍给定自己那一对的和。在小例完整列举有序状态，逐对条件重抽再作单份作用压缩，前三次与总作用分层的矩阵幂吻合。在 \(M=8,D=11,\delta=0.01\) 的离散例，单份首次为 4,121，\(\Gamma_{m_A}=0.99291772\)，降半为 1,897,494。另核 3,920,700 个路径单位步及其重用次数。连续模型 DP74 的量阶由文字证明。 |
| DP53–58、75–82 | 11,664 个不同起点和终点的近等距匹配，4,012,416 个线段内部位置，4,095 组非空选隙。核总作用、边缘不重、矩形内界及带角向费用的合计式。 |
| DP83–96 | 36 个高斯混合条件均值剖面。用复步长独立检验作用密度、条件均值和对数密度二阶导数，核 558 次区间弧长上界。 |
| DP97–115 | 16 组四种条件投影的七批扫描，角向和与扫描亏的最大交换子范数约 \(1.13563\)。在不对易矩阵上核 64 个预解式逆序、128 个有界标量投影、80 个正窗到单时刻自相关的界。另核 24,129 个不同报告的相邻区间及 DP114 的单份恒等式。 |
| 物理排错 | 30 个 Maxwell 形状，线性比例用双片协方差逆独立计算，另核紧圆绕圈、共形热迹凸性、临界热厚次序和高低双模。细格到连续公式最大相对差约 \(4.90\times10^{-8}\)，与恒等式残差分开。 |

[Audit.lean](Audit.lean) 有 118 个实标量及有限和命题。逐条检查公理名单只含 \(\texttt{propext}\)、\(\texttt{Quot.sound}\)、\(\texttt{Classical.choice}\) 的子集。覆盖速度归一、混合块、带符号条件导数、穿越费用、量阶、投影截断、名单计数、弧长、四次矩和读数判据的有限代数。没有形式化 Wilson 层的分部闭包、条件密度反演、谱定理或同史极限。

2026-12-17 两次复算均通过，包括加 \(\texttt{-Werror}\) 的运行。52 组数值等式的最大缩放残差约 \(3.49\times10^{-14}\)，来自归一三球和的均值。检查不替代连续证明，不说明原史具有 DP43、DP53、DP84 或 DP115 的附加输入。

