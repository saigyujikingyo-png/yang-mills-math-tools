# 第 100 轮原格奇数步审计

核查范围为 [ODD](../physical-seam100/ODD.md)、[SHORT](../physical-seam100/SHORT.md) 和 [第 98 轮原格输入](../../2026-12-13/physical-source98/README.md)。以下推导独立于多尺度推前。

**结论。** 取切向单层侧壁、同一嵌套网格和逐面独立种子，连续壁重生及高斯余分解成立。固定奇数 \(b\) 也有
\[
 \boxed{\ I_b=D(P_b\Vert Q_b)+o(\mathcal N)
               =a_{D,b}\mathcal N+o(\mathcal N),\qquad
 S_{2b}=2a_{D,b}\mathcal N+o(\mathcal N).\ }                         \tag{A}
\]
\(b=1\) 需要另验时间周期二，第 98 轮的热迹定理原文从四开始。第 4 节补上这一步。固定奇数 \(b\ge3\) 时，两条弧取最近的整数中片会多付严格正的首项，见第 5 节。第 3 节给一般 KL 改权下比 SHORT (48) 略强的原格下界。

## 1　参数与几何

采用 [LAW](../../2026-12-13/physical-source98/LAW.md) 的群、忠实表示、Wilson 面权和保留规范投影的首根归一转移，写 \(D=\dim G>0\)，\(R\) 为归一转移，\(K_t=\operatorname{Tr}R^t,\ S_t=\log K_t\)。以下给一组足够条件，便于脱离其它轮的记号核算。取
\[
 y=\log(2+\beta)\to\infty,\quad 1\le b\le y^\kappa,\quad
 q=\lceil 2b y^2\rceil,\quad T=2q+b,\quad
 h=\lceil y^H\rceil,\quad H>4\kappa+9,
 \quad \min_i n_i\ge2h,\quad L\ge 3q+b .
\]
\(\kappa\ge0,H\) 固定。空间体积 \(V=\prod n_i,\ \mathcal N=V/b^3\)。SHORT 的固定幂尺度可取 \(\kappa=2P\)，并可把 \(y\) 替换为与此处同阶的量。常数不依赖 \(b\)。令
\[
 \omega(p)=2\operatorname{arsinh}\sqrt{\sum_{i=1}^3\sin^2(p_i/2)},\qquad
 [f]_b=2D b^3\!\!\int_{[-\pi,\pi]^3} f(e^{-b\omega(p)})\frac{d^3p}{(2\pi)^3},
 \quad a_{D,b}=[i]_b,\quad c_{D,b}=[c]_b,
\]
其中 \(i(r)=-\tfrac12\log(1-r^2),\ c(r)=\operatorname{atanh}r\)。 记 \(P_b\) 为长圆间距 \(b\) 的两片律，\(Q_b\) 为周期 \(2b\) 的对径律，\(I_b\) 为 \(P_b\) 的互信息。\(C_\epsilon\) 是所有输出两片律距 \(P_b\) 总变差至多 \(\epsilon\)、给标号后两侧独立的生成器中，标号与两侧联合互信息的下确界。\(r_\epsilon\) 为同一约束下的最少离散标号数。

沿 [BRIDGE §§1–2](../../2026-12-13/physical-source98/BRIDGE.md) 取空间盒边长 \(h_i\in[h,2h]\)，两盖在 \(0,T\)，两片在 \(q,q+b\)。\(W\) 固定盖上的空间边及空间分界面上所有切向边，包含沿壁的时间键。法向边仍归入其所在的胞。两片上的壁边记作 \(A\)，余下两核心的合称为 \(C=(X_c,Y_c)\)。每个含有自由边的面仅触及一个胞的自由边，故给 \(W\) 后精确分胞。以下三点对 \(b=1\) 同样成立。

* 每根 \(A\) 边在相邻时刻的空间平移副本及两端的时间键均在 \(W\)。接触 \(A\) 的电面完全落在 \(W\)。其中可有同时触及两片的面。
* 接触 \(A\) 的磁面只读 \(W\) 和本时刻的核心。若加厚壁，须保持上述时间平移和端点时间键条件。仅固定两片上的空间边不够。
* 每胞用 BRIDGE 的底盖和左右壁树路，边界顶点的树积只读 \(W\)，内顶点的树积在给壁后是独立 Haar。每一片的树规和复原只需本片核心与 \(W\)。切向墙和内部法向边的分法同时保证 BRIDGE (18)、(22) 的边界条件。

有 \(|A|=O(V/h)\)，侧壁边为 \(O(VT/h)\)。由 [TRACE (13)](../../2026-12-13/physical-source98/TRACE.md)，
\(S_q=O(V/q^3)=o(\mathcal N)\)，因为 \(q^4 e(h,\beta)=o(1)\)，其中 \(e\) 是 TRACE (9) 的误差函数。由 LAW (3) 与条件单边密度上界，
\[
 I(C:W)\le 2S_q+O(VTy/h)=o(\mathcal N).
\]
此处信息的左端去掉了与 \(W\) 重叠的 \(A\)。

## 2　逐面标签、正子测度和余费

### 壁边只重生一次

对每张读到 \(A\) 的面 \(f\)，按 ODD §1 取层号 \(l_f\) 和对应格号。同一根链接在各面共用底分割，反向读数也按正向坐标编号。设 \(U\) 为全标签，\(\ell=(l_f)_f\)。给所有场时按面独立抽样。若第 \(l\) 层格径至多 \(\beta^{-2}2^{-l}\)，则
\[
  \Pr(l_f>l\mid\text{场})=1-F_{f,l}/F_f\le C_1\beta^{-1}2^{-l}.
\]
因此层号的熵每面至多 \(O(y/\beta)\)，按是否为零分开再用几何分布作正层的编码参考即可。在固定矩阵嵌入中取直角盒并逐级二分，单根边的第 \(l\) 层格数至多 \((C_1\beta^2 2^l)^{O(1)}\)。**格号也计入时每面上界为 \(O(y)\)**。故 \(H(U)=O(|A|y)\)。ODD 第 29 行的常数熵应限于层号。

给 \(W\) 后，固定标签的抽样概率分解为壁因子、只读 \(X_c\) 的因子、只读 \(Y_c\) 的因子之积。因此任何含 \(W\) 且使两核心独立的标号 \(J_*\)，只要再按上述核抽 \(U\)，给 \(J_*,U\) 后仍使两核心独立。另一方面，先边缘化胞标号，在原真场中每张面权乘报告概率恰为格指示乘 \(F_{f,l_f}-F_{f,l_f-1}\)。固定其它边后，这在各根 \(A\) 边被报的最深格内恒定。于是给 \(U\) 及其余原边时，旧 \(A\) 恰为各格内独立 Haar，零质量标签略去。

按此积核另抽 \(A'\)，只保留 \(C,A'\) 作输出。两片边缘精确，给 \(J_*,U\) 后两片独立。旧 \(A\) 继续留在隐藏的 \(W\)，无需对重生后的场重新计算后验。按熵链
\[
 \begin{aligned}
 I(J_*,U:C,A')&=I(J_*:C)+I(U:C\mid J_*)+I(U:A'\mid C)\\
 &\le I(J_*:C)+H(\ell)+H(U).
 \end{aligned}                                                       \tag{B}
\]
第二行用到给 \(J_*\) 已知旧 \(A\)，格号随层号确定。这比 ODD (52) 的 \(2H(U)\) 还小。把所有面先相乘再作共同下确界一般会破坏第一步的条件独立，第 6 节给出有限反例。

### 高斯密度的比较与余下分支

可独立选 \(M=\exp(\sqrt y)\)，\(\delta=\beta^{-1/5}\)，\(\epsilon_*\) 以下表示比每个固定 \(\beta\) 负幂更小的量。记 \(G_i\) 为 BRIDGE (17) 的整胞仿射高斯和独立树 Haar，\(g_i\) 为两核心边缘，\(p_i\) 为真实条件密度。比较用相同的树坐标、相同固定壁值及相同底测度。高斯先在完整欧氏空间生成，出图点在接受时一律拒绝。不能把图内高斯重新归一后直接沿用高斯共同信息。

1. 由 LAW (6) 和 BRIDGE 的树路填充，单胞内所有固定边及自由边的缩放树规对数以概率 \(1-\epsilon_*\) 不超过 \(M^{1/20}\)，出图计失败。固定胞的面数和每条路的填充面积均为 \(y^{O(1)}\)。对本胞壁做条件 Markov 后，除去概率 \(\epsilon_*\) 的壁，小域的真条件概率至少 \(1-\beta^{-1/3}\)。可直接以此及固定边界限定义好壁。
2. 在所有缩放坐标至多 \(M^{1/3}\) 的域，真密度除以整胞高斯等于壁常数 \(k_i(W)\) 乘 \(\exp(O(\beta^{-1/2+o(1)}))\)。逐面误差为 \(O(M/\sqrt\beta)\)，Haar 图的常数并入 \(k_i\)，总维数为 \(y^{O(1)}\)。在第 1 步小域积分得 \(k_i\ge 1-O(\beta^{-1/3})\)。由 BRIDGE (18) 和局部度数，精度及其逆至多为 \(y^{O(1)}\)。当两核心坐标不超过 \(M^{1/8}\) 时，其余条件高斯的均值范数至多 \(y^{O(1)}M^{1/8}\)，方差至多 \(y^{O(1)}\)，这是对精度主子块求逆的直接结果。把这些坐标积分到 \(M^{1/3}\) 损失 \(\epsilon_*\)。从而在**整个**两核心截止支撑上均有 \(p_i\ge(1-O(\beta^{-1/3}))g_i\)。
3. 令 \(\chi=\chi_x\chi_y\) 为在 \(M^{1/8}/2\) 内为一、到 \(M^{1/8}\) 外为零的光滑截止，树变量不截。高斯下 \(E(1-\chi)\le\epsilon_*\)。保留接受率 \((1-\delta)\chi\) 后，余密度 \(f_i=p_i-(1-\delta)\chi g_i\) 满足
\[
          f_i\ge \tfrac{\delta}{2}p_i,\qquad
          \eta_i=\int f_i\in[\delta,\delta+\epsilon_*].              \tag{C}
\]
   这里用的是第 2 步未乘截止的比较。故余分支甚至有相对于真密度的正下端。原边坐标下 \(|\nabla p_i|\le C_2\beta p_i\) 逐边成立，高斯对数导数及截止导数在支撑上为 \(\beta^{O(1)}\)，含树换元和图 Jacobian。由 (C) 逐边 \(|\nabla\log f_i|\le\beta^{O(1)}\)。用格径 \(\beta^{-C_3}2^{-l}\) 的嵌套直积格，\(C_3\) 吸收维数和导数。紧群上足够近的两点有长度受弦距常数倍控制的短路。于是格内对数振幅至多 \(2^{-l}\)。用递增下确界报层及两栏格号，归一余律严格分解为乘积，费用至多 \(y^{O(1)}\)，乘 \(\eta_i\) 为 \(o(1)\)。坏壁直接给 \(p_i\) 作同一分解，平均费亦为 \(o(1)\)。
4. 高斯按相关根 \(r\) 用 \(\sqrt r J+\sqrt{1-r}\xi_\pm\) 生成，给联合标号 \(J\) 后两端独立。接受位 \(E\) 只由两端和独立种子形成，给 \(J,E=1\) 后两端仍独立。令 \(Z_g\) 为完整高斯端点及独立树变量。由 \(J\to Z_g\to E\)，
\[
 (1-\eta_i) I(J:Z_g\mid E=1)
                  \le I(J:Z_g)=\sum_{\nu}c(r_\nu).
\]
   真正混合保留分支和余分支另付二元熵 \(h_2(\eta_i)=o(1)\)。各胞独立生成再合上 \(W\) 即得 \(J_*\)。由 (B)，总费用至多 \(\sum_{i,\nu}c(r_{i,\nu})+o(\mathcal N)\)。

## 3　原格上直接处理 KL 改权

令 \(P\) 为真圆，\(P_b=P_{XY}\)，\(P'_{JXY}\) 任意且 \(d=D(P'_{XY}\Vert P_b)=O(\mathcal N)\)。设 \(0<s\le1\) 固定，
\[
 f_s(r)=c(r)-c(\min(r,s))+i(\min(r,s))/s,\qquad
 a=a_{D,b}\mathcal N .
\]
则有
\[
 \begin{split}
 I'(X:Y)&\ge a-2\sqrt{ad}-2d-o(\mathcal N),\\
 I'(J:X,Y)+s^{-1}I'(X:Y\mid J)&\ge [f_s]_b\mathcal N
                    -2\sqrt{ad}/s-(1+1/s)d-o_s(\mathcal N).
 \end{split}                                                       \tag{D}
\]
以下只用原转移及同一真场内的估计。

### 壁在改权后的费用

保留 \(P'_{JC}\)，只从 \(C\) 按真后验抽整场，记所得扩张为 \(\widetilde P\)。它在整场上的 KL 为 \(d_C=D(P'_C\Vert P_C)\le d\)。抽到的冻结边可以与 \(P'\) 原有的边不同。后文只在转入核心前使用 \(P'\) 的完整片。

对两盖 \(U_0,U_T\) 取相同参考 \(\mu(du)=R^q(u,u)du/K_q\)，\(du\) 为概率 Haar。给完整 \(X=x,Y=y_0\) 时，真盖条件密度相对 \(\mu^2\) 为
\[
 \frac{K_q^2 R^q(u,x)R^q(y_0,v)R^{L-T}(v,u)}
 {R^q(u,u)R^q(v,v)R^{L-b}(y_0,x)}
 \le B(x,y_0)=
 \frac{K_q^2\sqrt{R^q(x,x)R^q(y_0,y_0)}}{R^{L-b}(y_0,x)} .
\]
这里用了对角 Cauchy 和 \(L-T\ge q\)，故 \(R^{L-T}(u,u)\le R^q(u,u)\)。按 \(P_b\) 积分时分母消去，\(\|R^b\|\le1\) 给 \(E_P B\le K_q^3/K_L\)。只给 \(C\) 后上界改成 \(E_P[B\mid C]\)。侧壁再用不交原边的条件密度上端。以两盖参考及侧壁 Haar 计费，由相对熵变分，
\[
 I_{\widetilde P}(C:W)\le E_{P'_C}\log E_P[B\mid C]+O(VTy/h)
          \le d_C+3S_q+O(VTy/h).
\]
给每胞再加一位 \(\sigma_i\)，标记全部固定及自由树规坐标在 \(M^{1/20}\) 内，出图记零。令 \(Z=(W,\sigma)\)，则
\(I_{\widetilde P}(C:Z)\le d_C+o(\mathcal N)\)，因为位数至多 \(O(V/h^3)\)。

### 整段作用控制被删的胞数

令 \(\lambda\) 为未归一转移首根，\(\mathscr S\) 为两盖间的 \(T\) 步作用，包括两盖各一半的磁权。消去整段面权并积分所有已自由的边得
\[
 E_P e^{\mathscr S}
   =\frac{\lambda^{-T}}{K_L}\langle 1,R^{L-T}1\rangle\le\lambda^{-T}.
\]
在一步转移对常数函数的二次型中，限制两片空间边和时间键到半径 \(\beta^{-1/2}\) 小球，得 \(-\log\lambda\le C_4 V y\)。于是
\(E_{\widetilde P}\mathscr S\le d_C+C_4 VTy\)。
一胞失败必有一根树规边的缩放弦距大于常数乘 \(M^{1/20}\)，由填充及 Cauchy，该胞的面价和至少 \(M^{1/10}/y^{O(1)}\)。每面只在有界多个胞中出现，盖面半权也足够。因此对每个固定 \(m\)，
\[
 y^m E_{\widetilde P}\#\{i:\sigma_i=0\}=o(\mathcal N).
\]
每胞理论模态和至多 \(y^{O(1)}\)，故删去失败胞的首项损失为 \(o_s(\mathcal N)\)。此处无需假设改权后各胞独立。

### 条件高斯的 KL 和撑线

若某胞成功，固定壁的缩放坐标至多 \(M^{1/20}\)。整胞参考高斯以概率 \(1-\epsilon_*\) 落入 \(M^{1/3}\) 的大域。第 2 节的密度比在大域积分，并用真质量至多一，给 \(k_i\le1+o(1)\)。因此在成功域上，**未按成功重归一**的真条件密度相对整胞高斯至多 \(e^{o(1)}\)，对这类壁一致。此处只需上界，无需第 2 节的好壁筛选。

给 \(Z=(W,\sigma)\) 后，取全部成功胞的两核心，分别去掉独立参考树变量、中心化并按 BRIDGE (22) 白化，记为 \(\mathsf X,\mathsf Y\)，参考为 \(G_Z\)。按真场给壁后的乘积结构及 KL 链式法则，
\[
 \begin{aligned}
 e_*&=E_{\widetilde P}D(\widetilde P_{\mathsf X,\mathsf Y\mid Z}\Vert G_Z)\\
 &\le E_{\widetilde P}D(\widetilde P_{\mathrm{场}\mid Z}\Vert P_{\mathrm{场}\mid Z})
    +E_{\widetilde P}[-\log P(\sigma\mid W)]+o(\mathcal N)\\
 &\le d_C+H_{\widetilde P}(\sigma\mid W)+o(\mathcal N)
       \le d_C+o(\mathcal N).
 \end{aligned}
\]
首个不等式先在成功胞的全坐标上比较再投影。成功胞的真条件归一因子之逆的乘积至多 \(1/P(\sigma\mid W)\)，失败胞概率因子只会减小分母。第二行最后的交叉熵分解为条件 KL 与条件熵，前者已含在 \(d_C\)。

对一份确定的独立高斯对参考，记 \(I_G=\sum i(r_\nu)\)，\(F_s=\sum f_s(r_\nu)\)，\(e\) 为两端 KL。由 [TRADE §1](../../2026-12-13/physical-source98/TRADE.md) 在 (25) 之前的精确矩母函数和撑线展开，随机余项 \(Z_w\) 的权为 \(w_\nu=\min(1,r_\nu/s)\)，故
\[
 \log E_G e^{-u Z_w}
   =-\tfrac12\sum_\nu\log(1-u^2 w_\nu^2)
   \le (u/s)^2 I_G,\qquad 0\le u\le s
\]
（端点由极限理解，\(u=s<1\) 或 \(s=1,\ w_\nu<1\)）。这里用 \(uw_\nu\le (u/s)r_\nu\) 及凸性。若 \(0<e\le I_G\)，取 \(u=s\sqrt{e/I_G}\)。若 \(e>I_G\)，用 \(F_s\le I_G/s\) 及费用非负。零值按连续性处理。得到
\[
 I(J:\mathsf X,\mathsf Y)+s^{-1}I(\mathsf X:\mathsf Y\mid J)
                \ge F_s-2\sqrt{I_G e}/s-e.
\]
\(s=1\) 可令 \(s\uparrow1\) 取极限，取常数标号也可直接从高斯信息密度展开得到第一项的相同界。按 \(Z\) 平均并用 Cauchy。由 \(J\to C\to Z\) 及两侧分别投影，
\[
 \begin{split}
 I_{\widetilde P}(J:\mathsf X,\mathsf Y\mid Z)&\le I'(J:X,Y),\\
 I_{\widetilde P}(\mathsf X:\mathsf Y\mid J,Z)
             &\le I'(X:Y\mid J)+I_{\widetilde P}(C:Z).
 \end{split}
\]
连同下一段模态和得到 (D)。

### 三种模态和

每个横向频率有精确恒等式
\[
 c\!\left(\frac{\sinh(q\omega)}{\sinh((q+b)\omega)}\right)
       =c(e^{-b\omega})-c(e^{-T\omega}).
\]
\(i\) 和 \(f_s\) 对 \(c\) 的导数分别是 \(r\) 与 \(\min(1,r/s)\)。因此三种函数因有限盖距产生的总差均至多 \(\sum_{i,\nu}c(e^{-T\omega_\nu})=O(V/T^3)\)。该界由 \(k=Tp\) 的二分壳求和得到，\(T\omega\ge c_0|k|\)，零点只有对数奇性，尾部指数衰减。对主项按 \(k=bp\) 作同样的壳估计，网距 \(O(b/h)\to0\)。有界 \(b\) 分固定整数子列，发散 \(b\) 在离零紧集用 \(b\omega(k/b)\to|k|\)。坐标面贡献为 \(o(\mathcal N)\)，余下重数二。故各全胞和为 \([i]_b\mathcal N,[c]_b\mathcal N,[f_s]_b\mathcal N\) 加 \(o_s(\mathcal N)\)。

### 互信息的另一侧也可允许改权

定义 \(\Psi(a,d)=\inf_{0<u\le1}(d/u+ua)\)，当 \(d\le a\) 时为 \(2\sqrt{ad}\)，否则为 \(d+a\)。有
\[
                 I'(X:Y)\le a+2d+\Psi(a,d)+o(\mathcal N).          \tag{E}
\]
证明时给成功胞补回其树变量，给失败胞保留两侧原核心，记所得变量为 \(\widehat C\)。这是给定 \(Z\) 后对两侧各自的可逆变换。给 \(G_Z\) 补上这些坐标的独立 Haar 作为参考 \(\widehat G_Z\)。

在给 \(W\) 的真场下，失败胞的两核心连同失败事件的未归一密度相对 Haar 至多 \(e^{y^{O(1)}}\)，因为删掉失败约束后，逐边条件密度对数由 LAW §3 控制。成功胞则先在整胞用前面的未归一高斯上界再投影。故前面的 \(e_*\) 推导对 \(\widehat C\) 只多出每个失败胞 \(y^{O(1)}\) 的代价，已由整段作用估计吸收。于是
\[
 \widehat e=E_{\widetilde P}D(\widetilde P_{\widehat C\mid Z}\Vert\widehat G_Z)
           \le d_C+o(\mathcal N).
\]
以参考两边缘的积计条件互信息。参考信息密度为 \(I_G+Z_r\)，补入的 Haar 因子严格抵消。对 \(Z_r\) 的正向矩母函数应用上面的 \(s=1\) 界，在每个 \(Z\) 取相同的 \(u\) 后平均，再对 \(u\) 优化。记 \(\bar I=E_{\widetilde P}I_G=a+o(\mathcal N)\)，则
\[
   I_{\widetilde P}(X_c:Y_c\mid Z)\le\bar I+\widehat e+\Psi(\bar I,\widehat e).
\]
去掉 \(Z\) 最多加 \(I_{\widetilde P}(C:Z)\le d_C+o(\mathcal N)\)。回到 \(P'\) 的完整片，写 \(A=(A_X,A_Y)\)。增加的两项为 \(I'(X_c:A_Y\mid Y_c)\) 和 \(I'(A_X:Y\mid X_c)\)。分别以 \(A_Y,A_X\) 的 Haar 计费，按 \(C,A_Y,A_X\) 的 KL 链和真单边上界，两项之和至多 \(d-d_C+O(|A|y)\)。合并即得 (E)。取 \(d=0\) 与 (D) 合用，得到 \(I_b=a+o(\mathcal N)\)。此证法无需全场正态近似。

固定支配常数下 \(d=O(1)\)。在 (D) 中先固定 \(s\) 再取 \(s\downarrow0\) 即得精确条件独立的下端。事实上 \(0\le c-f_s\le c(\min(r,s))\)，缩放后受 \(c(e^{-c_0|k|})\) 支配，故收敛对 \(b\) 一致。由第 2 节的真标号和 [LIMIT §§2–3](../../2026-12-13/physical-source98/LIMIT.md) 的低尾条件化及抽字典法，
\[
 C_0=c_{D,b}\mathcal N+o(\mathcal N),\quad
 C_\epsilon=(1-\epsilon)c_{D,b}\mathcal N+o(\mathcal N),\quad
 \log r_\epsilon=c_{D,b}\mathcal N+o(\mathcal N)
 \quad(0<\epsilon<1\ \text{固定}).
\]
低尾事件质量若有正下界，条件化后两端 KL 及给标号的条件互信息均为 \(O(1)\)，与 (D) 矛盾。均值上界和负部一阶矩至多 \(1/\exp(1)\) 再排除上尾。有限字典结论仅涉及正容限。

## 4　固定步热迹与两笔 KL

### 时间周期二的核对

[TRACE (9)–(12)](../../2026-12-13/physical-source98/TRACE.md) 原文取 \(t\ge4\)。只须把起始周期二补入。此时把 \(\operatorname{Tr}R^2\) 的两个一步因子各自展开，保留两套独立时间键 \(0\to1\) 与 \(1\to0\)。两者在格图中是平行的两条边。若把后一条识别为前一条的逆，所得积分已改变。

* 单面仍含四条不同的原边。对电面按时间方向删面插入不可约字符，修改后的转移由正的等型投影及其余正卷积、规范投影和两边磁权组成。与另一步正转移的乘积取迹非负。对磁面选一条空间方向作时间，此时旧的两根时间键成为横向的不同边，逐边卷积和规范投影的交换仍逐边成立。故 LAW (6) 的删面证明保留。
* 空间树及根柱只固定第一条根时间键，第二条保留 \(\Omega\)。两套时间条带各自只跨一步，第二步仍右除 \(\Omega\)。TRACE (8) 的条带界、局部度数、切边数和 Haar 换元维数保持。TRACE §§3–4 的好域换元及下端限制只需这些界、单面尾和线性积分。
* 对相位 \(e^{i\theta}\) 的横向模，电价来自 \(u_1-u_0,\ e^{i\theta}u_0-u_1\)。加磁价后两条非对角贡献必须相加。行列式为
\[
 (2\cosh\omega)^2-|1+e^{i\theta}|^2
          =e^{2\omega}|1-e^{-2\omega+i\theta}|^2 .
\]
   因而 TRACE (10) 在 \(t=2\) 仍成立，维数系数仍与时间长度成正比。配对周期四后 (12) 可从二起用。

### 消去真空首根

在同一份 TRACE 自由空间盒分割上记
\[
 G_t=D\sum_{B,p}m_p[-\log(1-e^{-t\omega(p)})],
 \qquad m_p=(\#\{i:p_i>0\}-1)_+ .
\]
只取 \(m_p>0\) 的点。TRACE (12) 等价于
\[
       |2(S_t-G_t)-(S_{2t}-G_{2t})|\le C_5 Vt e(h,\beta).
\]
从 \(t=2b\) 起逐次加倍，令 \(t_J=2^Jt\in(q/2,q]\)，\(J=O(\log y)\)。由 TRACE (13) 和第 3 节的壳界，
\(S_{t_J}+G_{t_J}=O(V/q^3)\)。递推得
\[
 |S_{2b}-G_{2b}|
 \le C_6 VbJ e(h,\beta)+O(2^{-J}V/q^3)=o(\mathcal N).
\]
其中 \(b^4J e(h,\beta)=o(1)\)。对 \(G_{2b}\) 的同格 Riemann 和，单模态恰为 \(2i(e^{-b\omega})\)，从而 \(G_{2b}=2a_{D,b}\mathcal N+o(\mathcal N)\)。由 LAW (1)，
\[
 0\le I_b+D(P_b\Vert Q_b)-S_{2b}\le2 S_q=o(\mathcal N).
\]
代入已独立求出的 \(I_b\) 即为 (A)。同样，交换两弧有
\(D(P_b\Vert Q_{L-b})-I_b=S_{2(L-b)}-2h_{L-b}=o(\mathcal N)\)，此处 \(h_t\) 沿 LAW 定义。这些是同一裸格短距的首项，不给出物理长距估计。

### 改权后两笔首项同时稳定

令 \(d_X=D(P'_X\Vert\pi)\)，\(d_Y=D(P'_Y\Vert\pi)\)，\(\pi\) 为长圆单片边缘，设 \(h'_{L-b}=E_{P'}\log(R^{L-b}(Y,X)/\sqrt{\pi(X)\pi(Y)})\)。展开两个散度，
\[
  I'(X:Y)+D(P'_{XY}\Vert Q_b)
    = S_{2b}+2d-d_X-d_Y+2(h'_{L-b}-S_L).
\]
对角 Cauchy 后分别用边缘 KL 变分，得到 \(2h'_{L-b}\le2S_{L-b}+d_X+d_Y\)。反向用 LAW (2)，于是
\[
 S_{2b}\le I'(X:Y)+D(P'_{XY}\Vert Q_b)
           \le S_{2b}+2d+2(S_{L-b}-S_L).
\]
由 (D)、(E)，
\[
 a-2d-\Psi(a,d)-o(\mathcal N)\le D(P'_{XY}\Vert Q_b)
       \le a+2\sqrt{ad}+4d+o(\mathcal N).
\]
特别地任意 \(d=o(\mathcal N)\) 的改权同时保留两笔首项。

## 5　最接近的整数中片所多付的费用

设 \(b\ge3\) 固定且奇，\(u=(b-1)/2,\ v=(b+1)/2\)。长弧在中部另切一次。LAW (5) 及第 3 节给双中片标号 \(J_{\rm mid}\) 的费用 \(I_u+I_v-I_b+o(\mathcal N)\)。利用 \(2i(\sqrt r)-i(r)=c(r)\)，
\[
 \frac{I(J_{\rm mid}:X,Y)-C_0}{\mathcal N}
   =D b^3\int_{[-\pi,\pi]^3}
       \log\frac{(1-e^{-b\omega})^2}
                 {(1-e^{-2u\omega})(1-e^{-2v\omega})}
           \frac{d^3p}{(2\pi)^3}+o(1).
\]
分子减分母恰为 \((e^{-u\omega}-e^{-v\omega})^2\)，故首项严格正。零点有有限极限 \( \log(b^2/(4uv))\)。偶数步 \(u=v\) 时该差为零。\(b=1\) 没有短弧内部的整数中片，以一端充当标号会泄露完整的非原子连续读数，互信息无穷。

## 6　有限维核例与离线复算

### 同一高斯模态的两个费用

令 \(\pi=N(0,1)\)，\(p_r\) 为方差一、相关 \(0<r<1\) 的二维正态密度。核 \(p_\rho(x,y)/\sqrt{\pi(x)\pi(y)}\) 的 \(b\) 次幂对应 \(r=\rho^b\)，可直接积分独立高斯噪声验证。长弧取首向量极限，\(P=p_r\)，\(Q\propto p_r^2/(\pi\otimes\pi)\)。若 \(\Sigma\) 是 \(P\) 的协方差，\(Q\) 的精度 \(B=2\Sigma^{-1}-I\) 满足 \(\det B=1,\ \operatorname{tr}(B\Sigma)=2\)。高斯积分给归一常数 \(1/(1-r^2)\) 和 \(D(P\Vert Q)=i(r)=I(P)\)。这个例子仅核对单模态。

### 二维严格正矩阵及其最优共同变量

在 \(\{\pm1\}\) 上取 \(R_\rho(x,y)=(1+\rho xy)/2\)，\(0<\rho<1\)。矩阵逐项严格正，谱为 \(1,\rho\)。记 \(r=\rho^b,\ z=\rho^{L-b}\)。长圆两端 \(P_b\) 和对径 \(Q_b\) 都是无偏二元对，相关分别为
\[
 m=(r+z)/(1+rz),\qquad n=2r/(1+r^2).
\]
取 \(\rho=1/2,b=1,L=8\)，得 \(m=130/257,\ n=4/5\)，
\[
 514(I_b-D_b)=387\log 9-514\log 5>0
\]
由整数 \(9^{387}>5^{514}\) 判定。甚至固定 \(b\) 让 \(L\to\infty\)，有 \(2I_b-\log(1+r^2)>0\) 的极限，因为该差在零为零，导数为 \(2\operatorname{atanh}r-2r/(1+r^2)>0\)。可见单凭正转移恒等式无法推出均分。

取无偏符号 \(J\)，给它后两端独立，均值均为 \(\sqrt m J\)，精确得到 \(P_b\)。记 \(h_2\) 为二元熵，则
\[
 C_0=\log2+h_2((1+m)/2)-2h_2((1+\sqrt m)/2).
\]
证明是令任意乘积标号的两端条件均值为 \(\alpha,\gamma\)。有 \(E\alpha\gamma=m\)，故 \(E(\alpha^2+\gamma^2)/2\ge m\)。函数 \(h_2((1+\sqrt x)/2)=\log2-\sum_{k\ge1}x^k/[2k(2k-1)]\) 严格递减且凹。Jensen 给公式下端，所述符号达到等号。取 \(b=3,L=9\)，长弧各三步，短弧一步和两步。两中片同为正号时，条件均值为 \((\rho^u+\rho^3)/(1+\rho^{u+3})\)，分别取 \(u=1,2\)，严格不同。该事件有正概率，故真整数双中片严格贵于 \(C_0\)。

### 壁面标签反例和执行方法

[check.py](check.py) 取壁边 \(a,b'\in\{0,1,2,3\}\)，核心 \(x,y\in\{0,1\}\)，磁面 \(1+\mathbf1_{x=a\bmod 2},1+\mathbf1_{y=b'\bmod 2}\)，电面 \(1+\mathbf1_{a\bmod 2=b'\bmod 2}\)。共同位 \(j\) 的核心权为 \((1+\mathbf1_{x=j})(1+\mathbf1_{y=j})\)。用相邻两值一格及单点格两层。逐面抽标签，精确枚举旧壁、共同位、标签和新壁，192 个标签的 944 条秩一等式及输出边缘均通过。若把三张面合在一起取粗层下确界，则在旧壁全零、\(j=0\) 时下确界表为 \(\left(\begin{smallmatrix}2&1\\1&2\end{smallmatrix}\right)\)，乘核心权后行列式为 12，故失去独立。几何枚举另覆盖 \(b=1,3,5\) 的 8640 张开段面和周期二的 768 张面。

此外取 \(v=(3/5,4/5)^\top\)，\(R=vv^\top+(I-vv^\top)/2\)。在 \((b,L)=(1,8),(3,9),(5,14)\) 上分别枚举四个权均在 \(\{0,1,2,3\}\)、不全为零的改权，归一后取作 \(P'\)。将第 4 节的双侧 KL 界乘上整数总权再指数化，765 组有理数不等式均通过。

项目根执行

~~~sh
python3 -B math_tools/handoffs/2026-12-14/physical-oddaudit100/check.py
~~~

只用 Python 标准库及整数、有理数，运行中不读外部数据，不写文件。有限例只查恒等式、反例和边的归属，渐近误差由正文证明。
