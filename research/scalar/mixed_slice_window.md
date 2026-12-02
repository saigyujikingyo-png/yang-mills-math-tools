# 两张 Wilson 切片配准的临界体积与一步信息损失

取原四维各向同性 \(SU(2)\) Wilson 格点作用，空间为周期立方 \(L^3\)，时间为 \(N\ge6\) 格的圆。令 \(V=L^3,\ L\ge5,\ r=I_2(\beta)/I_1(\beta)\)。在下列联合极限，四种空间移位留在一步时间弧上的信息有一个非退化的高斯极限。走到第二步，这部分信息趋于零。记
\[
                 \beta\downarrow0,\qquad Vr^8\longrightarrow\lambda\in(0,\infty),
                 \qquad a=3\lambda.                                      \tag{1}
\]
时间圆长可以随 \(L\) 变化。取四个空间平移位置 \(d\in{\cal D}=\{0,se_1,se_2,s(e_1+e_2)\}\)，其中 \(s\ne0\bmod L\) 也可变化。给 \(d=s(d_1e_1+d_2e_2)\) 赋符号 \(\sigma_d=(-1)^{d_1+d_2}\)。移位后的两张切片都保留所有链接及 Gauss 约束。本文采用每张正向基本面一次、半迹耦合 \(\exp(\beta\,\mathrm{Tr}\,U_p/2)\) 的约定。[原 Wilson 积分源码](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L24-L87) · [固定体积先取小裸耦合的计算](mixed_plaquette_witness.md)

## 四种相对位置的极限试验

写 \(K_b=T^b\) 为完整的正 Wilson 转移核，\(S_b(x,z)=\frac14\sum_d K_b(x,U_dz)\)。按 \(S_b(x,z)S_{N-b}(x,z)\,dx\,dz\) 归一化抽取两片，再按 \(\pi_{b,d}=K_b(x,U_dz)/(4S_b(x,z))\) 抽过去标签 \(I\)。两个轴上的空间反射使四种标签各占 \(1/4\)。令 \(g_b=\sum_d\sigma_d\pi_{b,d}\)，\(V_b=\mathbb E g_b^2\)。这是同一正圆在不同切片的后验，\(V_1-V_2\) 等于中点条件方差的平均。[四角长圆及双中点恒等式](mixed_fixed_circle.md#固定物理移距时四种相对位置就够)

**定理。** 在 (1) 下，一步切片后验 \((I,(\pi_{1,d})_d)\) 依分布趋于下列试验中同一对变量。先均匀抽 \(I\)，取与它独立的四个标准正态 \(Z_d\)，观察
\[
        Y=\sqrt a\,e_I+Z,\qquad
        \pi_d(Y)=\frac{\exp(\sqrt a\,Y_d)}{\sum_e\exp(\sqrt a\,Y_e)}.
                                                                        \tag{2}
\]
更精确地，在每个真标签 \(I=i\) 下，真实一步核的全部对数似然比 \(\log(K_1(x,U_dz)/K_1(x,U_iz))\) 联合收敛到 \(\sqrt a(Z_d-Z_i)+a(\mathbf1_{d=i}-1)\)。特别有
\[
 \begin{split}
        V_1&\longrightarrow\Psi(a)
          :=\mathbb E\bigl(\textstyle\sum_d\sigma_d\pi_d(Y)\bigr)^2,\\
        V_2&=\tfrac34 Vr^{16}[1+O_\lambda(\beta)]=\Theta_\lambda(\beta^8),\\
        V_1-V_2&\longrightarrow\Psi(a),\qquad (V_1-V_2)/V_1\longrightarrow1 .
 \end{split}                                                            \tag{3}
\]
这里的 \(\mathbb E\) 对 (2) 的混合分布取值。初始符号平方恰为一，故前两步丢失的方差在极限中依次为 \(1-\Psi(a)\) 与 \(\Psi(a)\)。每个有限 \(a>0\) 有 \(a/(4+a)\le\Psi(a)<1\)。下界来自将 \(\sigma_I\) 对 \(\sum_d\sigma_dY_d\) 作一维线性回归，上界来自四个条件概率皆正。展开 (2) 得 \(\Psi(a)=a/4+O(a^2)\) 当 \(a\downarrow0\)；例如可先在未平移高斯下把似然写为 \(\exp(\sqrt aZ_d-a/2)\)，对 \(\sqrt a\) 作 Taylor，奇次项由对称性消去，导数由带多项式的高斯指数矩支配。\(a\to\infty\) 时上述下界给 \(\Psi(a)\to1\)。这两个关于 \(a\) 的极限都在 (1) 之后。

## 先保留真实的长补弧

把 \(T\) 的正 Perron 函数和本征值记为 \(\Omega,\lambda_0\)，取 \(\int\Omega^2=1\)，\(\Omega\) 在所有空间平移下不变。写 \(\widehat T=T/\lambda_0,\ l(n)=\mathrm{Tr}\,\widehat T^n,\ P(x,z)=\Omega(x)\Omega(z)\)。含真实标签的圆由十六项 \(\widehat T^b(x,U_dz)\widehat T^{N-b}(x,U_ez)\) 等权相加后整体归一化。将其中第二个核换成 \(P\)，每项未归一质量恰为一，短标签此时已均匀。由 Hilbert–Schmidt Cauchy–Schwarz，逐项 \(L^1(dx\,dz)\) 差至多
\[
             \epsilon_b=\sqrt{l(2b)\{l(2(N-b))-1\}} .                   \tag{4}
\]
因此原归一联合标签律与替换后联合律的全变差为 \(O(\epsilon_b)\) 当 \(\epsilon_b<1/2\)。此步处理了对两端的磁面权与扭转补弧的实际权重。

对足够小的 \(\beta>0\)，存在绝对 \(c,C\) 使
\[
                    1\le l(n)\le\exp[CnV(c\beta)^{4n}],\qquad n\ge2.   \tag{5}
\]
对 \(n\ge3\)，用同一空间时间圆加倍的绕时簇界及
\(l(n)\le(\mathrm{Tr}\,T^n)^2/\mathrm{Tr}\,T^{2n}\) 即得。\(n=2\) 按 Wilson 转移的两个独立正向时间界面计数。两界面上对应同一条空间边的两张面虽共用两条空间链接，但各自读取所属界面的独立时间链接。去掉模二的一个空界面，二层格与四层双盖的一条开条带在带内完全同构。故未激活每个界面的对数簇仍消去。积分单个时间链接可知，有激活面的每个界面，其非零聚合物在该界面投影出的空间边图没有度一顶点。空间围长四迫使每个界面至少有四张面，存留项次数至少八。共边邻接度仍有绝对上界，带临时面权 \((c\beta)^{-1}\) 的有根簇和给同一尾界。此论证采用 \(\mathrm{Tr}\,T^2\) 的两层前向链接约定，保持区别两个方向相反、位于两个界面的时间边。[逐层面计数与绝对收敛界](thermal_tube_cost.md#哪些簇在时间圆加倍时留下来) · [有限温强耦合中四面绕时管的原始计算](https://arxiv.org/abs/0805.1163)

在 (1) 窗内 \(l(2)=O_\lambda(1)\)，\(l(4)-1=O_\lambda(V\beta^{16})\)。利用 \(N-b\ge5,4\) 分别代入 (4)，有 \(\epsilon_1=O_\lambda(\sqrt V\,\beta^{20})=O_\lambda(\beta^{16})\)，\(\epsilon_2=O_\lambda(\sqrt V\,\beta^{16})=O_\lambda(\beta^{12})\)。这些常数与 \(N,s\) 无关。以下先在替换过的两端证明极限。

## 整数次独立复制与配准分数

用 \(T=MDM\)，其中 \(M(x)=\exp[(\beta/4)\sum_p\chi_p(x)]\)，\(\chi_p=\mathrm{Tr}\,U_p\) 为基本表示全迹，纯电 Gauss 核取 \(D1=1\)。在一步弧的两个端点分别取密度 \(M\Omega/\int M\Omega\)，彼此独立，记其乘积为 \(\nu\)。它与 \(\beta,L\) 有关。相对于 \(\nu\)，给定 \(I=d\) 的真实真空端点似然和配准分数为
\[
 L_d=\frac{D_d}{\mathbb E_\nu D_d},\qquad D_d=D(x,U_dz),\qquad
 H_d(x,z)=\sum_{p}\chi_p(x)\chi_p(U_dz),\qquad
 B_d=\exp(r^4H_d).                                                      \tag{6}
\]
由平移不变性，所有 \(D_d\) 的分母相同，等于 \(\lambda_0/(\int M\Omega)^2\)。各 \(H_d\) 均有同一均值，磁权允许此均值随体积增长，须在取极限前将它消掉。

在每个固定空间，\(D_d=1+(\beta/4)^4H_d+O_V(\beta^5)\)，\(B_d\) 也有相同展开。可由电核对每边最高权 \(j\) 的乘子 \(I_{j+1}/I_1\) 逐边计算。Gauss 不变量使非平凡网络无度一顶点。总最高权四时，只能有边均取基本表示的简单空间方环，二价顶点不变量的一维性给出单位归一角色投影。三个取向合计 \(3V\) 张面。在 \(\beta=0\) 下两片都是独立的链路 Haar，两个不同基本面至少有一条未配对边，故
\[
               \mathbb E_0 H_d=0,\qquad
               \mathbb E_0 H_dH_e=3V\,\mathbf1_{d=e}.                  \tag{7}
\]
后一式也覆盖半周移位。先在第一片积分强迫两个被选面相等，再在第二片积分强迫 \(d=e\)。具有正维稳定子的规范变换不影响这些不变函数的积分。

下列压力估计将固定空间的系数升级到 (1) 的体积。对每个固定实四向量 \(t\)，设 \(Y_d^{(L)}=r^4(H_d-\mathbb E_\nu H_d)\)。对 \(X_d\in\{D_d,B_d\},\,X'_e\in\{D_e,B_e\}\) 均有
\[
 \begin{split}
 \log\mathbb E_\nu \exp\bigl(\textstyle\sum_d t_dY_d^{(L)}\bigr)
   &=\tfrac32 V r^8\textstyle\sum_dt_d^2+O_t(V\beta^9),\\
 \log\frac{\mathbb E_\nu X_dX'_e}{\mathbb E_\nu X_d\,\mathbb E_\nu X'_e}
   &=3Vr^8\,\mathbf1_{d=e}+O(V\beta^9).
 \end{split}                                                            \tag{8}
\]
为说明余项与空间和制备真空的时间长度都无关，先分别以有限开边界柱 \(M(T^h1)/\int M(T^h1)\) 代替两个单端密度。对固定空间和实 \(\beta\)，正紧转移的 Perron 投影给 \(h\to\infty\) 时端密度在 \(L^1\) 中趋于 \(M\Omega/\int M\Omega\)。实际估计全部在有限柱上作，最后取这个极限。

每乘一份 \(D_d\)，增加一个独立顶点 Haar 变量层和 \(3V\) 张普通跨时面，再除以每面公共 Haar 归一因子。即便 \(d=e\)，第二份 \(D\) 也各自积分其独立变量。乘 \(\exp(t_dr^4H_d)\) 只需增加 \(3V\) 个分别依赖八条边的因子，各次系数 \(t_dr^4\)，每个全迹乘积至多四。在有界 \(t\) 集合上选定复 \(\beta\) 的小圆盘，使一切局部因子减一的绝对值充分小；Bessel 比在原点作可去延拓。加上两电层及四组配准源后，每个因子读至多八个 Haar 变量，每条边涉及的因子个数有与 \(V,h,s\) 无关的上界，远移位也保持这一性质。

明确地，设因子共享链接图的最大度数为 \(\Delta\ge2\)，因子减一的上界为 \(\delta\)。把激活因子分解成共享变量连通集，相应聚合物 \(\gamma\) 的活动绝对值至多 \(\delta^{|\gamma|}\)。含给定因子的 \(k\) 元连通集至多 \(\Delta^{2(k-1)}\)，可将其固定次序生成树的深度优先闭游编码。因此当 \((\Delta+1)\sum_{k\ge1}\Delta^{2(k-1)}(e\delta)^k<1\) 时，有根簇界给包含任一指定因子的绝对对数簇和 \(O(1)\)。做相对无新增因子的对数配分时，每个留下的簇都遇到至少一个新增因子，总数 \(O(V)\) 个根。每份 \(D\) 的单面归一化另加 \(O(V)\) 的解析标量。用一个独立小复源 \(zH_d\) 求导也给 \(|\mathbb E_{\nu_h}H_d|\le CV\)。故 (8) 左边各对数组合在小盘解析且绝对值 \(O_t(V)\)。[Kotecký–Preiss 有根簇定理原文](https://www.math.ucla.edu/~biskup/290k.1.24w/PDFs/Kotecky-Preiss.pdf)

在固定的 \(V,h\) 可逐次求导。第一式的中心化恰消去一阶累积量，二阶项到八次只用 (7)，三阶以上至少十二次。第二式的对数自变量为 \(1+\mathrm{Cov}(X_d,X'_e)/(\mathbb E X_d\,\mathbb E X'_e)\)。计算到八次时只须将两个因子分别取四次，背景测度取零次。故它们的系数都是 (8) 所列的 Haar 项，先独立抵消了大体积的一体均值。小盘上的 \(O_t(V)\) 界与 Cauchy 余项给出 \(O_t(V\beta^9)\)。先固定 \(V,\beta\) 送 \(h\to\infty\)，再沿 (1) 送 \(\beta\downarrow0\)，余项趋零。此法只使用整数个实际 Gauss 电层。

由 (8) 第一式，\((Y_d^{(L)})_d\) 在 \(\nu\) 下趋于 \(N(0,aI_4)\)。置 \(w_d=B_d/\mathbb E_\nu B_d\)；第二式中分别取 \(DD,BB,DB\)，它们的归一二阶矩均为 \(\exp[3Vr^8+O(V\beta^9)]\)，于是
\[
           \mathbb E_\nu|L_d-w_d|^2=O_\lambda(V\beta^9)\longrightarrow0.
                                                                         \tag{9}
\]
因此四个似然在 \(\nu\) 下联合趋于 \(\exp(\sqrt a Z_d-a/2)\)。二次矩一致有界，可对有界连续函数乘单个 \(L_i\) 作换测度。高斯指数倾斜恰将第 \(i\) 个坐标提高 \(\sqrt a\)，得到 (2)。极限似然严格为正，取比和取对数皆连续。最后 (4) 将联合分布转回真实有磁作用的圆；给定端点的标签概率仍是原来的 \(\pi_{1,d}\)。此处由显式配准分数的矩母函数识别高斯分布，避免了仅以整数矩确定对数正态分布的问题。

## 第二步后验的剩余强度

对二步弧改用参考乘积测度 \(\nu_0(dx\,dz)=\Omega(x)^2\Omega(z)^2dx\,dz\)。设 \(F_d=\widehat T^2(x,U_dz)/(\Omega(x)\Omega(z))\)。它各自均值一，且 \(\mathbb E_{\nu_0}(F_d-1)^2=l(4)-1\)。写 \(\bar F=\sum_d F_d/4,\ C=\sum_d\sigma_d F_d/4\)，则真空端点的 \(V_2\) 等于 \(\mathbb E_{\nu_0}(C^2/\bar F)\)。在 \(\bar F\ge1/2\) 上其积分至多 \(2\mathbb E C^2\)；余区用 \(|C|\le\bar F\) 及 \(\Pr(\bar F<1/2)\le4\mathbb E(\bar F-1)^2\)。合计至多 \(6[l(4)-1]\)。加回 (4) 的 \(\epsilon_2\) 已给 \(O_\lambda(Vr^{16})\) 的粗上界。

二步余量也有同阶的下界。取 \(H_\sigma=\frac14\sum_d\sigma_dH_d\)。二步的真空端点给定标签 \(i\) 时，有
\[
    \mathbb E_i H_\sigma=(3V/4)\sigma_i r^8+O(V\beta^9),\qquad
    \mathrm{Var}_i H_\sigma=3V/4+O(V\beta).                            \tag{10}
\]
取有限开柱端权 \(f=T^h1\) 可直接计算系数。用 \(U_j\) 表示作用在函数上的同名平移，取符号符合 (6) 的约定，写 \(A_i=\sum_d\sigma_dU_{d-i}/4\)。均值是
\(\sum_p\langle f\chi_p,T^2 A_i(f\chi_p)\rangle/\langle f,T^2 f\rangle\)；改用反向平移给相同首项。\(A_i\) 的像落在两指定平移的本征值均非一的扇区和中。\(M,D\) 保持这些扇区，电核的常量投影在此为零。固定空间将 \(D\) 展开到基本面投影 \(\Pi_4\)，得到 \(T^2=r^8\Pi_4+O_V(\beta^9)\) 在这些扇区成立。再用 \(f|_{\beta=0}=1\)，得均值八阶项；方差零阶由 (7) 即得。为取得一致余项，在两份真实自由端制备柱之间插入两步真 Wilson 弧，并加入源 \(zH_\sigma\)。每个标签定义的正柱中都可如上作归一的有根对数压力，原层数和移位不改变度数。对独立的小复源 \(z\) 求一、二阶导数，再对复 \(\beta\) 作 Cauchy 估计，分别给出 (10) 的体积一次余项；最后取 \(h\to\infty\)。

真实长圆中 \(|H_\sigma|\le12V\)。回填长弧的均值误差至多 \(O(V\epsilon_2)\)，二阶矩误差至多 \(O(V^2\epsilon_2)\)，分别是 \(o(V\beta^9)\) 和 \(o(V\beta)\)。在窗口 (1) 中，(10) 的条件均值平方为 \(O_\lambda(1)\)。故 \(\mathbb E\sigma_I H_\sigma=(3V/4)r^8[1+O_\lambda(\beta)]\)，\(\mathbb E H_\sigma^2=(3V/4)[1+O_\lambda(\beta)]\)。将 \(\mathbb E\sigma_I H_\sigma=\mathbb E g_2 H_\sigma\) 代入 Cauchy–Schwarz，已得 \((3/4-O_\lambda(\beta))Vr^{16}\) 的下界。

为得到准确系数，固定两端的空间链接，记 \(\ell_d=\log K_2(x,U_dz)-\frac14\sum_e\log K_2(x,U_ez)\)，\(J_d=H_d-\frac14\sum_eH_e\)，\(R_d=\ell_d-r^8J_d\)。若 \(\delta_j f\) 表示只换第 \(j\) 条端边时函数值之差的绝对值上确界，则
\[
                       \delta_j R_d\le C\beta^9 .                       \tag{11}
\]
先在固定空间求 Taylor 系数。令 \(P_1\) 为常量核，\(E=D-P_1\)，\(E1=0\)。二步磁端因子对 \(d\) 相同。余核展开为
\[
 D M^2D=P_1M^2P_1+E M^2P_1+P_1M^2E+E M^2 E .
\]
前三项或为常数，或只读一个端点且对该端的整体平移不变。最后一项在固定空间的核一致范数下为 \(r^8\sum_p\chi_p(x)\chi_p(z)+O_V(\beta^9)\)，由 (6) 的电核展开及 Haar 正交得到。前三项之和在 \(\beta=0\) 为一，因此各 \(\ell_d\) 的 Taylor 系数到八阶恰为 \(r^8J_d\) 的对应系数。再固定一条端边的两种取值，在小复 \(\beta\) 盘上做这两个固定边界二步柱的对数配分之差。两份积分只对内部空间链接和两层时间链接作 Haar 积分，外部固定值是局部因子的有界参数。仍可按上述有界度聚合物法展开。只有遇到读取该边的有限个面的簇留下，故这份差的复绝对值一致 \(O(1)\)。同一局部源界也显然适于 \(J_d\) 的逐边差。比较已消去的八阶系数并用 Cauchy 余项，即得 (11)。

在 \(\nu_0\) 下，\(\ell_d,J_d,R_d\) 都精确中心化，这是两个真空端点独立且可单独平移的结果。对每个固定 \(1\le p<\infty\)，真空端点有
\[
   \|R_d\|_{L^p(\nu_0)}\le C_p\sqrt V\,\beta^9,\qquad
   \|\ell_d\|_{L^p(\nu_0)}\le C_p\sqrt V\,\beta^8 .                   \tag{12}
\]
具体可在两个独立的有限长 Wilson 时间圆上各读取一片。单链条件密度只受共面的有限邻链影响；改变其中一条，归一化后的单链密度比介于 \(e^{-c\beta},e^{c\beta}\) 之间。取 Dobrushin 影响矩阵 \({\cal C}_{ij}=(e^{c\beta}-1)\mathbf1_{i,j\text{共面且不同}}\)，对小 \(\beta\) 其行和、列和均小于某个固定 \(\eta<1\)。逐边揭示的条件期望鞅的第 \(j\) 个振幅由 \([ (I-{\cal C})^{-\mathsf T}\delta f]_j\) 界住。此式可从固定前缀、只改一条边的条件律作最大耦合得到：其余边各自不一致的概率受原改变传播的 \(\mathcal C+\mathcal C^2+\cdots\) 控制。故振幅向量的二范数至多 \(\|\delta f\|_2/(1-\eta)\)。有界差鞅估计给中心化 \(L^p\) 范数至多 \(C_p\|\delta f\|_2\)。函数只读两片合计 \(6V\) 条边，且 \(\delta_jJ_d=O(1)\)。先将两圆长在固定空间送至无穷，得到 \(\nu_0\)，再代入 (11) 就得 (12)。[Chazottes、Collet、Külske 与 Redig 的条件耦合浓缩方法](https://arxiv.org/abs/math/0503483)

实函数 \(q(u)=\sum_d\sigma_d e^{u_d}/\sum_de^{u_d}\) 在全空间 Hessian 有界，因为其导数是四个有界概率的多项式。在 \(u=0\) 的线性项为 \(\frac14\sum_d\sigma_du_d\)。由 (12) 的四阶、八阶矩，
\[
       \|g_2-r^8H_\sigma\|_{L^4(\nu_0)}
            \le C(\sqrt V\,\beta^9+V\beta^{16}).
\]
真空端点的正混合密度是 \(\bar F\)，有 \(\|\bar F\|_{L^2(\nu_0)}\le\sqrt{l(4)}\)。Cauchy–Schwarz 将右式转成该混合律下的二范数界，只需乘 \(l(4)^{1/4}\)。在 (1) 下 \(|g_2-r^8H_\sigma|\le1+12Vr^8=O_\lambda(1)\)，故回填补弧对二范数仅增加 \(O_\lambda(\sqrt{\epsilon_2})=O_\lambda(\beta^6)\)。综上，真实 \(\mu_2\) 上的范数误差是 \(O_\lambda(\sqrt V\,\beta^9)\)，比 \(r^8\|H_\sigma\|_{L^2(\mu_2)}\) 小一个 \(\beta\) 因子。平方后即给 (3) 的二步精确前因子 \(3/4\)。

## 一步损失可以从两张切片直接读取

在一步到二步的真实双中点桥上，仍只用一份实值试函数
\[
                 W=(r^4/4)\sum_d\sigma_d H_d.
\]
在 (2) 的极限中，它等于 \((\sqrt a/4)\sum_d\sigma_dY_d\)。因而 \(\mathbb E\sigma_I W\to a/4,\ \mathbb EW^2\to a/4+a^2/16\)。矩收敛来自 (8) 的固定实源指数矩与 (9) 的 Cauchy–Schwarz。恢复长补弧时，\(|W|\le12Vr^4\)，故二阶矩的额外误差至多 \(O_\lambda((Vr^4)^2\epsilon_1)=o(1)\)。

记 \(Y_2,z\) 为二步共同端点，\((W,\sigma),(W',\sigma')\) 取自条件独立双桥。一半的交叉差分均值为
\(\mathbb E\sigma W-\mathbb E[g_2\,\mathbb E(W\mid Y_2,z)]\)，第二项的绝对值至多 \(\sqrt{V_2\,\mathbb E W^2}=o(1)\)。一半的平方差分 \(\frac12\mathbb E(W-W')^2\le\mathbb EW^2\)。代入一维最优系数的二次变分式，得到真实单试函数所证绝对损失的下极限至少为 \(a/(4+a)\)。占总损失的份额至少 \(a/[(4+a)\Psi(a)]\)，在 \(a\downarrow0\) 和 \(a\to\infty\) 的两端均趋一。有限 \(a\) 的完整最优后验由式 (2) 给出。

在每个真实格上，允许对四份配准分数作一个显式非线性组合，就能捕获该窗口的全部极限损失。取
\[
                 h(x,z)=\frac{\sum_d\sigma_d\exp(r^4H_d)}
                                   {\sum_d\exp(r^4H_d)} .
\]
写 \(\bar L=\sum_dL_d/4,\ \bar w=\sum_dw_d/4\)。由参考端点平移不变，四个 \(B_d\) 的分母相同，故以 \(w_d\) 写出的后验符号均值恰为 \(h\)。逐点有
\(\bar L|g_1-h|\le\frac14\sum_d|L_d-w_d|+|\bar L-\bar w|\)，且 \(|g_1-h|\le2\)。式 (9) 与真圆替换给
\(\mathbb E_{\mu_1}|g_1-h|^2=O_\lambda(\sqrt{V\beta^9}+\epsilon_1)\)。
双中点二次变分式用这个 \(h\) 时，和完整损失相差 \(\mathbb E_{Y_2,z}\mathrm{Var}(g_1-h\mid Y_2,z)\)，至多为前式。该试函数只需读取两个切片上的基本面以及已知裸耦合。

## 数值复核及适用范围

下表是极限高斯积分的确定性求积。对称性允许固定真标签为 \(00\)，再取四个正态的三个相对坐标。令 \(D=\log[(e^{\sqrt aY_{00}}+e^{\sqrt aY_{11}})/(e^{\sqrt aY_{10}}+e^{\sqrt aY_{01}})]\)。在 \(I=00\) 下有
\[
 D=a/2+\sqrt a\,Z_0+\log\cosh(a/2+\sqrt{a/2}\,Z_1)-\log\cosh(\sqrt{a/2}\,Z_2)
\]
且三个 \(Z\) 独立标准正态。分别求积 \(\mathbb E\tanh(D/2)\) 和 \(\mathbb E\tanh^2(D/2)\)，按贝叶斯恒等式及标签置换二者同为 \(\Psi(a)\)。128、180 节点的 Gauss–Hermite 两阶互相比对，所列点最大差 \(3.8\times10^{-10}\)；此为数值交叉检验。脚本还逐边构造 \(L=5,6,7,8\) 的基本面，验证 (7) 的四标签 Gram 分别为 \(375,648,1029,1536\) 倍单位阵，并核对二层圆上的方管有八张不同的正向面。[确定性复算程序](mixed_slice_window.py)

| \(Vr^8\) 的极限 \(\lambda\) | 总损失 \(\Psi(3\lambda)\) | 单试函数绝对下界 |
|---:|---:|---:|
| 0.01 | 0.00749904 | 0.00744417 |
| 0.10 | 0.07424766 | 0.06976744 |
| 1 | 0.55620036 | 0.42857143 |
| 3 | 0.91306371 | 0.69230769 |
| 10 | 0.99967323 | 0.88235294 |

真实联合极限使用 \(\beta\downarrow0\) 且 \(L^3(I_2/I_1)^8\to\lambda\)。压力余项随这一窗口可控，但常数可依赖有界的 \(\lambda\) 范围。原连续构造沿弱裸耦合 \(\beta\to\infty\) 加细格距，物理固定时间厚度所需的格步数也随之增长。上面的定理给出了相反端的离散 Wilson 动力学，以及四标签切片在体积起伏下的解析校准。
