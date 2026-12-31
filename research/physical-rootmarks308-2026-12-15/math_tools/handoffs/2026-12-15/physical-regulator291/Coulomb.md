# 局部库仑规给整盒 \(1/4\) 以下的幂次

本稿加强原盒与真实外部的互信息，末节另给全盒群参考律的条件正向熵。使用 [Regulator 的 G2–10](Regulator.md) 与 [Stretch 的 S5、S7](Stretch.md) 中的工具，重新给出本稿尺度下所用的估计。保留 [原物理对照和限序](Open.md)。只在一个截断事件上求局部光滑库仑规，在补集另用同一参考律相对 Haar 的下端。

## 1　结论

同一四维普通周期纯 \(SU(2)\) Wilson 概率，作用 \(\beta\sum_p(1-\Re U_p)\)，实部为半迹，每正面一次。\(B=[-b,b]^4,\ b\ge1\)，\(U_B\) 为盒内所有原边。给 \(\Lambda=[-4R,4R]^4\) 以外全部原边（包括越界边）或其任一子记录 \(\mathcal E\)。\(R\) 是充分大的二幂，设
\[
       4(b+3)\le R,\qquad 32R\le N_{\min},\qquad R^4\le\beta,
       \qquad L=\log(2\beta).
\]
则有数值常数
\[
 \boxed{\qquad I(U_B;\mathcal E)
       \le C b^4\left(R^{-4}+\frac{L^{10}}{\beta}\right).\qquad}      \tag{C1}
\]
\(L^{10}\) 只作统一上端。若给距盒至少 \(D\) 的原边记录，并且 \(\min(D,N_{\min},\beta^{1/4})\ge C_0(b+3)\)，可取不超过 \(\min(D/8,N_{\min}/32,\beta^{1/4})\) 的最大二幂。上端成为
\[
             C b^4(D^{-4}+N_{\min}^{-4}+L^{10}/\beta).
\]
当 \(b=o(\min(D,N_{\min},\beta^{1/4}L^{-5/2}))\) 时趋零。特别允许 \(D,N_{\min}\gtrsim\beta^{1/4}\) 下的 \(b=\lfloor\beta^\epsilon\rfloor,\ 0<\epsilon<1/4\)。此处是充分界，未判定最佳幂次。没有把 C1 当成任一固定树的主对数高斯比较。

## 2　点规不变的截断和初始框架

对 \(\Lambda\) 内所有非退化坐标矩形，最大边长记 \(\ell\)。令
\[
  \mathcal M=\max_\square\sqrt{\beta/\ell}\,|1-U_\square|,\qquad
  h=\zeta(\mathcal M/L),
\]
其中 \(0\le\zeta\le1\)，在 \([0,1]\) 恒一，在 \([2,\infty)\) 恒零，Lipschitz 常数固定。按 [Regulator §1](Regulator.md) 的单只矩形估计，\(q\) 范的常数可取 \(C\sqrt q\)，因为 CP1 对单项检验只有两个端点，P8 的各档三角不依赖 \(q\)。由矩法和 \(O(R^6)\) 只矩形的并界，对任何固定 \(a>0\)
\[
 \Pr\{h\ne1\}\le C_a\beta^{-a},\qquad
     |\nabla h|\le C\sqrt\beta\,\mathbf1_{\{L\le\mathcal M\le 2L\}}
                         \quad\text{几乎处处}.                    \tag{C2}
\]
后一式因每只矩形的路径梯度至多 \(C\sqrt\ell\)，有限最大保持 Lipschitz 常数。所有导数用原边乘积圆球度量。截断对原点规不变。

以下框架在开集 \(\Omega=\{\mathcal M<3L\}\) 定义，\(h\) 的支撑紧含于其中。取原坐标树 \(T_x^0\) 和 G6 的平均 \(\Theta_x\)，令 \(H_x=\Theta_x/|\Theta_x|\)。记
\[
        \alpha=L/\sqrt\beta,\qquad \mu=L^2/\sqrt\beta,\qquad
        \rho=R\mu,\qquad \rho_1=L\rho .
\]
所有下文小量条件由充分大的 \(\beta\) 及 \(R^4\le\beta\) 保证。在 \(\Omega\) 上确定地有
\[
 \begin{split}
 |H_x-T_x^0|+|\Theta_x-T_x^0|&\le C\sqrt R\,\alpha,\quad
       |H_xU_e-H_y|\le C\alpha,\\
 |\nabla H_x|&\le C\sqrt R,\qquad
       |\nabla (H_xU_e-H_y)|\le C .                                \tag{C3}
 \end{split}
\]
确实 G6 和 S5 的迭代在本事件上逐点使用。任一平均路及其前缀由初层固定段和每个几何递减档至多四段构成。从末端按档化为同端点坐标路，最长边 \(O(s)\) 的常数只换序给每档费用 \(C\sqrt s\,\alpha\)，故所有前缀到相应 \(T^0\) 的差均至多 \(C\sqrt R\,\alpha\)。从而 \(|\Theta_x|\ge1/2\)。相邻粗边误差从步长 \(s\) 细分至 \(s/2\) 只留一半加 \(C\sqrt s\,\alpha\)，给细边界。对差的导数，同一半加 \(C\sqrt s+C\sqrt R\sqrt s\,\alpha\)，见 S5。归一化额外付 \(C\sqrt R\,\alpha\)。\(H_0=1\)，邻边对应的左 Maurer 微分之差也有 Hilbert–Schmidt 范数 \(O(1)\)。最后一点由对 \(H_x U_e H_y^{-1}\) 求导得出，共轭与恒等之差 \(O(\alpha)\) 乘 \(O(\sqrt R)\) 有界。

## 3　有限盒上的库仑方程

在 \(B\) 取 \(d r(e)=r_y-r_x\)，\(d^*\) 是计数伴随，本节仅用盒内边。令
\[
 N=(d^*d)^+d^*,\quad (N_0 w)_x=(Nw)_x-(Nw)_0,\quad
                         \Pi=I-dN .
\]
这里 \(+\) 是去常数的逆，\(\Pi\) 正交投影到 \(\mathcal H=\ker d^*\)。有
\[
 |N(x,e)|\le C(1+|x-x_e|)^{-3},\qquad
 |dN(g,e)|\le C(1+|x_g-x_e|)^{-4}.                                \tag{C4}
\]
特别 \(N_0\) 每行的二范为 \(O(1)\)，绝对和 \(O(b)\)，\(dN\) 每行绝对和 \(O(\log(2b))\)。

为核对边界条件，把各轴 \(n=2b+1\) 个顶点从 \(0\) 起编号，在两端外半格作偶反射，得到周期 \(2n\)。周期热核对源的 \(2^4\) 个镜像求和解盒内初值及单侧邻居方程。对源差分或观测差分分别在每个镜像用相应正逆单位差分，镜像的周期距离不小于原两点距离，差分只需常数格余量。周期去零模格林核的 \(j=1,2\) 阶差分在周期距离 \(r\) 上至多 \(C(1+r)^{-2-j}\)。确实，无限格热核由乘子 \(\exp[-2t\sum_i(1-\cos p_i)]\) 乘 \(j\) 个单位差分因子作积分，并在最大位移方向分部八次，得
\[
 C(1+t)^{-2-j/2}(1+r/\sqrt{1+t})^{-8}.
\]
\(t\ge1\) 时一个 \(m\) 阶导数的积分上端为 \(C_m t^{-2-j/2+m/2}\)，由 \(|\sin p_i|\le |p_i|\)、\(1-\cos p_i\ge c p_i^2\) 及差分因子的一次零点逐项得出，\(t\le1\) 用有界导数。至 \(t=n^2\) 求周期像和并积分，近像给所需上端，其余至多 \(C n^{-2-j}\)。更长时间按离散频率求和，差分去零模，热核至多 \(C n^{-4-j}e^{-ct/n^2}\)，积分亦足。由此得 C4。

取 \(a_e=\log(H_xU_eH_y^{-1})\)，纯虚四元数坐标，\(\|a\|_\infty\le C\alpha\)。在 \(B\) 内解
\[
 r_0=0,\qquad z_e=\log(e^{r_x}e^{a_e}e^{-r_y}),\qquad d^*z=0.
\]
写 \(z=a-dr+E(a,r)\)，则方程为 \(r=N_0(a+E(a,r))\)。在小球内
\[
 \begin{split}
 \|E(a,r)\|_\infty&\le C(\|r\|_\infty+\|a\|_\infty)
                            (\|a\|_\infty+\|dr\|_\infty),\\
 \|\partial_r E[v]\|_\infty
   &\le C[(\|a\|_\infty+\|r\|_\infty)\|dv\|_\infty+
                    (\|a\|_\infty+\|dr\|_\infty)\|v\|_\infty].
 \end{split}
\]
把单边表达看作 \(a_e,r_x,(dr)_e\) 的光滑函数，线性余项的一阶导数在零点为零，且 \(a_e=(dr)_e=0\) 时对所有 \(r_x\) 恒零，故由中值定理得上式。取范数
\(\max(\|r\|_\infty/b,\|dr\|_\infty/\log(2b))\)，C4 给出在半径 \(C_0\alpha\) 的球中自映和收缩，收缩因子至多 \(C b\log(2b)\alpha\)。先取 \(C_0\) 充分大再取 \(\beta\) 充分大。故有唯一此球内的光滑解，未用整个群上的规选唯一性。

将 \(r\) 从 \(B\) 逐轴以顶点镜面反射延至 \(\Lambda\)，令 \(\pi x\) 表折回点，邻点折回仍相邻。以下
\[
 C_x=e^{r_{\pi x}}H_x,\qquad V_e=C_x U_e C_y^{-1},\qquad
 z_e=\log V_e,\qquad A'_e=\sqrt\beta\,\Im V_e,\qquad
 F'_f=\sqrt\beta\,\Im V_{\partial f}.
\]
故 \(C_0=1\)，在 \(\Lambda\) 上
\[
        |C_x-T_x^0|\le C\rho,\quad |z_e|\le C\mu,\quad
               |A'_e|\le C L^2,\qquad |F'_f|\le C L.              \tag{C5}
\]
对方向 \(\dot U_e U_e^{-1}=\operatorname{Ad}_{C_x^{-1}}w_e\) 写 \(\zeta_x=\dot C_x C_x^{-1}\)。令 \(P_e=P(z_e)\) 为 G1 主图中沿左乘的指数微分，则
\[
 \dot z_e=P_e^{-1}(w_e+\zeta_x-\operatorname{Ad}_{V_e}\zeta_y).
\]
在 \(B\) 内，\(\zeta_0=0,\ d^*\dot z=0\)，故
\[
   \zeta=N_0(w+E_1),\qquad
      |E_1(e)|\le C\mu(|w_e|+|\zeta_x|+|\zeta_y|).                 \tag{C6}
\]
这是对 \(\zeta\) 的线性方程。\(C b\mu<1/2\) 保证根固定后的唯一解。因此即使 \(H\) 读取了盒外原边，\(C\) 在盒内的这一阶微分也完全由 \(w|_B\) 确定。

把输入取为全部原边的标准正交切架，\(w_e\) 的每行范数有界且各边正交。C4 先以二范估计 \(N_0 w\) 的每行，再以绝对和估计 \(N_0E_1\)，吸收 \(C b\mu\) 项。由此
\[
 |\nabla C_x|\le C\quad(x\in B),\qquad
 |\nabla C_x|\le C\sqrt R\quad(x\in\Lambda),\qquad
 |\nabla z_e|+\beta^{-1/2}|\nabla A'_e|\le C\quad(e\subset\Lambda). \tag{C7}
\]
对后两式，记 \(\eta_x=\dot H_xH_x^{-1}\)，在整个延拓区域有
\[
     \zeta_x=\zeta_{\pi x}+\operatorname{Ad}_{e^{r_{\pi x}}}
                                      (\eta_x-\eta_{\pi x}).
\]
由 C3，相邻 \(\eta\) 差的行范数 \(O(1)\)，故相邻 \(\zeta\) 差的行范数 \(O(1+\mu\sqrt R)=O(1)\)。代回 \(\dot z_e\) 即得 C7。

## 4　颜色方向及散度

取实权 \(u\) 为一根边的单位向量，或满足
\(|u_e|\le C(1+|x_e-x_f|)^{-3}\) 的单源权。沿所有正边令 \(Z_D(u,E)\) 是左乘 \(\operatorname{Ad}_{D_x^{-1}}u_e E\) 的场，其中 \(E\) 为固定单位纯虚色，\(D=C\) 或 \(T^0\)。在给定位置有
\[
 \begin{split}
 \zeta_x[Z_D]&=\lambda_x E+O(\rho_1),\qquad |\lambda_x|\le C L,\\
 \beta^{-1/2} Z_D A'_e&=\lambda'_e E+O(\rho_1),\\
 |\operatorname{div}Z_C(u,E)|&\le C\rho_1\sum_e|u_e|,\qquad
                         \operatorname{div}Z_{T^0}(u,E)=0 .        \tag{C8}
 \end{split}
\]
实数 \(\lambda_x,\lambda'_e\) 不需预先给定。证明第一式。在盒内，\(w_e=u_e(E+O(\rho))\)，\(\|u\|_{\ell^2}\le C\)。由 C6 和 C4 的行二范，\(\sup|\zeta_x|\le C\)，主项为 \((N_0u)_x E\)，误差 \(O(\rho+b\mu)\)。在盒外用 C7 前后的延拓式。任一 \(H\) 平均路有 \(O(L)\) 条直段，每段的 \(\sum |u_e|\) 有数值上端。微分路积时每次的颜色由相应前缀从该边起点的 \(D\) 框架搬来。该前缀与 \(D\) 的差至多 \(C\rho\)，由 C3 和 C5。末路积也可换为 \(T^0_x\)，因此 \(\dot\Theta_x\) 的主项为某个大小 \(O(L)\) 的实数乘 \(E T_x^0\)，余项 \(O(L\rho)\)。归一化微分移至 \(T_x^0\) 在该切向恒等，仍只付 \(O(L\rho)\)。\(e^{r_{\pi x}}\) 离一 \(O(\rho)\)，这给第一式。再用 \(\dot V_e=(w_e+\zeta_x-\operatorname{Ad}_{V_e}\zeta_y)V_e\) 得第二式。

对第 \(g=(x,y)\) 根边取当前的正交切架 \(\operatorname{Ad}_{C_x^{-1}}E_j\)，以其当前常值左乘求散度，常值左乘自身散度为零。此时第 \(j\) 项中只需将 \(\zeta_x\) 取 \(u=\mathbf1_g,\ D=C,\ E=E_j\)。主项与 \(E_j\) 成比例，故微分 \(\operatorname{Ad}_{C_x^{-1}}E\) 时出现的括号与 \(E_j\) 内积为零。余项付 \(C\rho_1\)。原坐标树的零散度见 G7。于是得 C8。

## 5　切换带和双线性项

以下把全格外差记为 \(d\)，盒内外差需要时写 \(d_B\)。对每个 \(p\subset B\) 取 G9 的 \(u_p,\psi_p\)，有
\(\|u_p\|_2\le C,\ \|u_p\|_1\le CR,\ \|du_p\|_1\le C\log(2R)\)，此行只指确定系数范数。微分颜色 \(E\) 固定。以下 \(\|\cdot\|_2\) 对随机量表示真实普通圆二范。目标是
\[
 \left\|h\left(\sqrt\beta Z_C(u_p,E)S
               -\sqrt\beta(d_B z)^E_p\right)\right\|_2
                   \le C(R^{-2}+L^5/\sqrt\beta).                  \tag{C9}
\]
为处理两个误差，先记录一个较粗的原场估计和带截断分部。

### 5.1　粗估计与带截断分部

对 \(|x_f|_\infty\le2R+4\) 的每张面，用 S9 的新切函数作 \(\widetilde u_f\)，其支撑留在 \([-3R,3R]^4\)。令
\[
 s_{f,j}=\sqrt\beta Z_{T^0}(\widetilde u_f,E_j)S,\qquad
 F_f^0=\sqrt\beta\Im\big(T^0_{x_f}U_{\partial f}(T_{x_f}^0)^{-1}\big).
\]
在本稿的 \(R^4\le\beta\) 范围仍有
\[
                       \|s_f-F_f^0\|_2\le C(R^{-2}+R/\sqrt\beta).
                                                                    \tag{C10}
\]
说明所用粗界无需 S1 的 \(R^5\le\beta\)。在全概率空间用 G6 的光滑归一化框架，常矩下的前缀差由 S4 的几何档求和为 \(O_q(\sqrt{R/\beta})\)，非单位例外仍有任意固定负幂上端。梯度 \(O(\sqrt R)\)，散度按 G7 逐边 \(O_{L^2}(R\sqrt{R/\beta})\)。故 G8 换场至多支付
\(C(\sqrt{R/\beta}+R^{5/2}/\beta)\le C R/\sqrt\beta\)。
每面冻结此框架，用单位边差四范 \(C/\sqrt\beta\) 作 G11 的一阶比较，总费用 \(CR/\sqrt\beta\)。照 G9–10 换回旋度，用 G4 处理切换带，最后在源处换回 \(F^0\)，即得 C10。未用 C9 或任何条件后的矩。

对支撑在 \(\Omega\) 内的 \(hY\)，G8 的带权散度恒等式给
\[
 \|\sqrt\beta\,h YS\|_2\le C\big(\|hY\|_2+
       \beta^{-1/2}\|\nabla(hY)\|_2\big)
                     +\beta^{-1/2}\|\operatorname{div}(hY)\|_2.    \tag{C11}
\]
场在 \(h=0\) 区域延零。紧支撑 Lipschitz 场可在每个有限格上用光滑场于 \(H^1\) 逼近，乘积 Haar 与 Wilson 密度光滑正，故分部仍适用。若先保留 \(\sqrt\beta h YS-\beta^{-1/2}\operatorname{div}(hY)\) 的组合，右端只需前两项。C2 给梯度落在 \(h\) 上的费用至多 \(C\|Y\mathbf1_{\operatorname{supp}(\nabla h)}\|_2\)。

### 5.2　切换带的颜色

先沿 G4 的时间轴 \(\mu\) 读每张 \(\mu\nu\) 面，取相邻两层对称空间搬运得 \(F_f^a\)。具体是从根沿时间轴到标定层，再走该层空间坐标路到 \(x_f\)，或者先到下一层，按同样空间路走完，再逆读一根时间键回 \(x_f\)。沿这两条路分别共轭原面虚部，取平均并乘 \(\sqrt\beta\)。故在开弧时间规中其读数恰为 G4 的 \(h_c\) 单面项。G4 在加回最后的框架差**之前**已得
\[
                    \|F^a(\psi_p)\|_2\le C(R^{-2}+\beta^{-1/2}).
\]
本步不能直接把 \(F^a\) 换成 \(F^0\)，否则会留下 \(\sqrt{R/\beta}\)。

逐颜色写 \((F'_f-F^a_f)^E=F^0_f\cdot D_f\)。\(D_f\) 是 \(C\) 与上述两条路相对 \(T^0\) 的伴随矩阵差转置作用于 \(E\)。在 \(\Omega\) 上
\[
 |D_f|\le C\rho,\qquad |\nabla D_f|\le C\sqrt R,\qquad
             |Z_{T^0}(\widetilde u_f,E_j)D_f|\le C L .             \tag{C12}
\]
用 C5、C7、C8 即得，另两条时间路和坐标树路各只有常数直段，段上 \(\widetilde u_f\) 绝对和有数值上界。将
\(h\sum_f\psi_p(f)F^0_f\cdot D_f\) 中的 \(F^0_f\) 换为 \(s_f\)，由 C10 支付 \(C\rho(R^{-2}+R/\sqrt\beta)\le C L^2/\sqrt\beta\)。

为控制换后余项，构造
\[
     Y_g=\sum_f c_f\widetilde u_f(g)\operatorname{Ad}_{(T^0_{x_g})^{-1}}D_f,
          \qquad c_f=\psi_p(f).
\]
于是 \(\sum_f c_f s_f\cdot D_f=\sqrt\beta YS\)。记
\(K_g=\sum_f |c_f\widetilde u_f(g)|\)。此处 \(\|K\|_{\ell^2}\le C/R\)，因为 \(\|c\|_{\ell^2}\le CR^{-2}\)，而半径 \(O(R)\) 内的三次衰减核的 \(\ell^1\) 范数至多 \(CR\)。故
\[
 |Y|\le C\rho/R,\quad |\nabla Y|\le C\sqrt R/R,\quad
 |\operatorname{div}Y|
   =\left|\sum_{f,j} c_f Z_{T^0}(\widetilde u_f,E_j)(D_f)_j\right|
      \le C L .
\]
C11 和 C2 给 \(\|\sqrt\beta\,hYS\|_2\le CL^2/\sqrt\beta\)。这就证明
\[
                 \|h F'(\psi_p)\|_2\le C(R^{-2}+L^2/\sqrt\beta).
                                                                    \tag{C13}
\]

### 5.3　作用微分中的双线性项

用 S7 的准确面微分恒等式，辅助场改成 \(C\)。在每个色方向展开一次伴随矩阵。由 C5，角的二阶余项在所有插入上合计至多 \(C R\mu^2 L\le C L^5/\sqrt\beta\)。余下是 \((F')^E(du_p)\) 和常数份 \(2/\sqrt\beta\) 倍的
\[
                \sum_f c_f F'_f\cdot D_f,\qquad
              D_f=A'_{e(f)}\times E,\quad
                |c_f|\le C(1+|x_f-x_p|)^{-3},
\]
其中 \(e(f)\) 是相邻边。现在 \(\|c\|_{\ell^1}\le CR\)。在乘 \(h\) 后，先在这份和中将 \(F'_f\) 换为 \(s_f\)。由 C10、C5 及 \(|F'_f-F_f^0|\le C\rho L\)，未乘 \(2/\sqrt\beta\) 前的二范费用至多
\[
             C R L^2(R^{-2}+R/\sqrt\beta+\rho L)
                            \le C L^5
\]
因为 \(R^2\le\sqrt\beta\)。

对换后的和仍用上一节的 \(Y,K\) 定义，改用本节的 \(c_f,D_f\)。由 S10 的卷积
\(\|K\|_{\ell^2}\le C\sqrt{\log(2R)}\)。C5 和 C7 给
\[
       |Y|\le C L^2\sqrt{\log(2R)},\qquad
       |\nabla Y|\le C(\sqrt\beta+\sqrt R L^2)\sqrt{\log(2R)} .
\]
散度用 C8 第二式，\( (E_j\times E)_j=0\)，主项逐项消失。因此
\[
 \beta^{-1/2}|\operatorname{div}Y|
 \le C\sum_f |c_f|\rho_1\le C R^2 L^3/\sqrt\beta\le C L^3 .
\]
代 C11 可知换后的和乘 \(h\) 的二范至多 \(C L^3\)。合并上述误差，作用导数换为 \((F')^E(du_p)\) 总费用至多 \(C L^5/\sqrt\beta\)。

最后由四元数乘积余项，
\[
 |F'_f-(dA')_f|\le C\sqrt\beta\,\mu^2,\qquad
                  |A'_e-\sqrt\beta z_e|\le C\sqrt\beta\,\mu^3.
\]
第一式乘 \(\|du_p\|_{\ell^1}+\|\psi_p\|_{\ell^1}\) 至多 \(C L^5/\sqrt\beta\)。用 G9 的
\((dA')_p=(dA')(du_p)+(dA')(\psi_p)\)
及 C13，再在源处用第二式，得到 C9。这里没有对给定外场使用反射正性。

## 6　精确平移所有无散度坐标

取 \(\mathcal H=\ker d_B^*\) 的任意正交归一列基 \(D\)，以下矩阵按颜色张量单位阵。令 \(G\) 为全空间的格林核，对盒内链先延零再作用，输出按需要限制回 \(B\)。定义
\[
       X=D^t(\sqrt\beta z|_B),\qquad M=D^t G D .
\]
由库仑方程 \(DX=\sqrt\beta z|_B\)。对于面源 \(p\subset B\)，在盒内 \(u_p=Gd_B^*\mathbf1_p\)。置
\[
         v=N_0(u_p|_B),\qquad a=u_p|_B-d_Bv=\Pi (u_p|_B).
\]
C4 与三次核卷积给
\[
 |v_x|\le C\{(1+|x-x_p|)^{-2}+(1+|x_p|)^{-2}\},\qquad
 \sum_{p\subset B} W_p\le C b^4\log(2b),
 \quad W_p=\sum_{e=(x,y)\subset B}(|a_e|^2+|v_y|^2).             \tag{C14}
\]
其中 \(\|a\|_{\ell^2}\le\|u_p\|_{\ell^2}\le C\)，根项在对源求和后也只付对数。不可对每个源同时假设 \(v_0=0\) 和均值为零。

在 \(Z_C(u_p,E)\) 上增加一个只作用于 \(B\) 内原边的场 \(Y\)，用 C6 的 \(w\) 标架表示为
\[
       w_e(Y)=(P_e-I)a_e E+(\operatorname{Ad}_{V_e}-I)v_y E.
\]
记总场为 \(\widetilde Z\)。则在 \(B\) 内
\[
 w_e(\widetilde Z)=P_e a_e E-v_x E+\operatorname{Ad}_{V_e}v_y E .
\]
令 \(\zeta_x=v_x E\) 便给 \(\dot z_e=a_e E\)，其根值为零且 \(d_B^*\dot z=0\)。C6 的唯一性说明这就是实际微分。于是
\[
            \beta^{-1/2}\widetilde Z X=D^t a E
                         =M D^t d_B^*\mathbf1_p E .               \tag{C15}
\]
这一等式在整个 \(\Omega\) 上成立。由 C5、C7，\(|Y|\le C\mu\sqrt{W_p},\ |\nabla Y|\le C\sqrt{W_p}\)，后式使用盒内 \(C\) 的梯度为常数上端。在 C11 保留带权散度组合，额外一份 \(\beta^{-1/2}Yh\) 也由 C2 控制，得到
\[
 \|\sqrt\beta hYS-\beta^{-1/2}(h\operatorname{div}Y+2Yh)\|_2
                         \le C\mu\sqrt{W_p}.
\]
主场的散度由 C8 给 \(\beta^{-1/2}|\operatorname{div} Z_C(u_p,E)|\le CR\rho_1/\sqrt\beta\le C L^3/\sqrt\beta\)。\(|Z_C(u_p,E)|\le C\)，故其作用于 \(h\) 的项乘 \(\beta^{-1/2}\) 只在 C2 的稀有过渡带付常数。由 C9，残差
\[
 r_{p,E}=h\left(\sqrt\beta\widetilde ZS
    -\beta^{-1/2}\operatorname{div}\widetilde Z-\sqrt\beta(d_Bz)^E_p\right)
                        -2\beta^{-1/2}\widetilde Z h
\]
满足
\[
           \sum_{p,E} E_{\rm circ}|r_{p,E}|^2
                 \le C b^4(R^{-4}+L^{10}/\beta).                  \tag{C16}
\]
求和中的 \(E\) 遍历三个单位颜色。所有需分部的场乘截断后紧支撑于 \(\Omega\)，原边支撑在盒 \(\Lambda\) 内。

## 7　条件分部和两支熵

另抽一个独立均匀数，定义二值 \(G_*\)，给原场取 \(G_*=1\) 的概率为 \(h^2\)。写 \(p_g=E_{\rm circ}h^2\)，好支概率及期望记 \(\Pr_g,E_g\)。对 \(X\) 的光滑测试乘任意有界 \(\mathcal E\) 函数，在 \(h^2\widetilde Z\) 上分部，外部读数恒定。按 C15–16 得
\[
 E_g[\partial_{M D^t d_B^*\mathbf1_p E} f(X)\mid\mathcal E]
  =E_g[(\langle D^t d_B^*\mathbf1_p E,X\rangle
                              +r_{p,E}/h)f(X)\mid\mathcal E].
\]
仅在好支使用 \(r/h\)。取 G3 对 \(D\) 的各列的最小填面 \(\Sigma\)，
\(d_B^*\Sigma=D,\ \Sigma^t\Sigma\le C M\)。G3 的延拓证明适用于任意实无散度流。线性组合上式并投影至 \((X,\mathcal E)\)，有
\[
 E_g[M\nabla f(X)\mid\mathcal E]=
              E_g[(X+\mathcal R)f(X)\mid\mathcal E],\qquad
 p_g E_g|M^{-1/2}\mathcal R|^2\le C b^4(R^{-4}+L^{10}/\beta),
\]
因为 \(p_g E_g|r/h|^2\le E_{\rm circ}|r|^2\)。不需除以好支在每份外部赋值下的概率下界。

这里无需预设库仑图的 Jacobian。为直接说明熵步骤，令 \(Y=M^{-1/2}X,\ \xi=M^{-1/2}\mathcal R\)。对给定外部的 \(Y\)，取独立标准高斯 \(Z\)，令 \(Y_t=e^{-t}Y+\sqrt{1-e^{-2t}}Z\)。上一式和高斯分部给 \(Y_t\) 相对标准高斯的得分精确等于 \(-e^{-t} E_g[\xi\mid Y_t,\mathcal E]\)。对 \(t>0\) 用高斯对数 Sobolev，令 \(t\downarrow0\)，由熵的下半连续性得
\[
      p_g E_g D(\mathcal L_g(X\mid\mathcal E)\Vert N(0,M))
                     \le C b^4(R^{-4}+L^{10}/\beta).               \tag{C17}
\]
可从熵的有界连续测试变分式直接看下半连续性。每个有限格上好支 \(X\) 有界，平滑后使用标准高斯分部没有尾部问题。

从 \(DX\) 指数化后按任一盒内树读全部基本圈，即得原场同根基本圈，因为 \(C_0=1\)。好支选择点规不变，给 \(\mathcal E\) 后各非根树运输仍为独立 Haar 且与整张基本圈独立。因此 C17 及数据处理给 \(p_g I_g(U_B;\mathcal E)\) 同一上端。这个高斯参考先生成无散度近单位边，再读非交换有序圈。

最后设 \(p_b=1-p_g\)，\(\pi_b(o)=\Pr(G_*=0\mid\mathcal E=o)\)。在原概率下给全部盒外原边后，只需计数 \(O(b^4)\) 张接触面，故 \(U_B\) 的条件 Haar 密度至多 \(e^{C\beta b^4}\)。混回 \(\mathcal E\) 保留此界。坏支给 \(o\) 的密度因而至多 \(e^{C\beta b^4}/\pi_b(o)\)，只在 \(\pi_b>0\) 处使用。相对 Haar 的条件熵给
\[
 p_b I_b(U_B;\mathcal E)\le C\beta b^4 p_b+
                       E_{\rm circ}[\pi_b\log(1/\pi_b)]
                    \le C\beta b^4 p_b+H(G_*).
\]
由互信息链式法则，
\(I(U_B;\mathcal E)\le H(G_*)+p_g I_g+p_b I_b\)。
C2 使所有坏支和二值熵费用小于任意固定负幂，得 C1。整个证明只在好支用局部解，未对坏支删改 Wilson 作用，也未把 C17 误作未截断全盒的主对数熵。

## 8　同一全盒参考律也覆盖坏支

还可给出未截断的条件正向熵。记 \(n=|E_B|\)，\(v=|B|\)，\(D,M\) 如第 6 节。取 \(X_*\sim N(0,M)\)，取独立顶点 Haar \(g_x\)，固定 \(g_0=1\)。参考律 \(Q\) 是
\[
           \mathcal U_e=g_x^{-1}\exp((DX_*)_e/\sqrt\beta)g_y
                                      \quad(e=(x,y)\subset B).
\]
由 C17、树运输的条件独立性和数据处理，
\[
       p_g E_g D(\mathcal L_g(U_B\mid\mathcal E)\Vert Q)
                      \le C b^4(R^{-4}+L^{10}/\beta).               \tag{C18}
\]
确实给 \(DX_*\) 后用独立顶点 Haar，所得树运输正是以根为一、其它独立的 Haar，基本圈保持原样。好支 \(DX\) 的推送同理。

下证 \(Q\ge e^{-C\beta n}\,\mathrm{Haar}^{\otimes n}\)。给任一原边表 \(U\)，对 \(g_0=1\) 的顶点值在紧群上极小化
\[
               \sum_e\theta(g_x U_e g_y^{-1})^2 .
\]
极小点无负单位元边。否则在该边的某个非根端点沿任一单位方向作正负两次单点变动。每根相邻负单位元边的角平方从 \(\pi^2\) 变为 \((\pi-|t|)^2\)，其余项在零点光滑，正负平均的变化为 \(O(t^2)\)。故两次变动至少一次使总和下降。无割点时对顶点求导，左右平移在角平方上的梯度均为两倍主对数，故这些主对数 \(z_e^*\) 在非根点散度为零。散度之和为零给根点同样成立。于是 \(z^*\in\mathcal H\)，存在输入 \(X_0=\sqrt\beta D^t z^*\) 生成给定的 \(U\)，且 \(|X_0|\le\pi\sqrt{\beta n}\)。这项极小化只用于覆盖，未要求极小点唯一或可微。

输入和输出流形维数均为 \(3n\)，因 \(\dim X_*=3(n-v+1)\)。按欧氏和圆球乘积二范，生成映射是数值常数 \(K\) 的 Lipschitz 映射。指数微分在全空间范数至多一，\(D\) 等距，每顶点度数至多八。G2 给 \(M\ge I/16\)，\(\log\det M\le\operatorname{Tr}M\le Cn\) 由 \(G(0)<\infty\)。因此上述输入点半径一以内高斯密度至少 \(e^{-C\beta n}\)。对任意 \(0<r<1\)，以该点为心半径 \(r/K\) 的输入球映入 \(U\) 的半径 \(r\) 球。每个 Haar 因子在此半径的指数坐标体积密度均有数值正下和上端。将两个球的 \(3n\) 维欧氏单位球体积约去，得
\[
      Q(B(U,r))\ge e^{-C\beta n}
                       \mathrm{Haar}^{\otimes n}(B(U,r)).
\]
以任意非负连续函数乘此式对 \(U\) 按 Haar 积分，再除以共同的 Haar 球质量并令 \(r\downarrow0\)。连续函数的球平均一致趋于自身，故得所需测度支配。

在第 7 节坏支的相对 Haar 上端中再加 \(C\beta n p_b\)，即可用同一 \(Q\) 比较。按每份外部记录的混合权使用相对熵凸性，结合 C18 得
\[
 \boxed{\quad I(U_B;\mathcal E)+D(\mathcal L(U_B)\Vert Q)
   = E_{\rm circ}D(\mathcal L(U_B\mid\mathcal E)\Vert Q)
   \le C b^4(R^{-4}+L^{10}/\beta).\quad}                            \tag{C19}
\]
这是经指数映射和独立顶点 Haar 后的全盒参考。与指定树主对数直接取高斯是不同的操作。任意有序词表和可测读数可用同一表复用各边。给同一记录独立取 \(m\) 份内部，联合正向熵上端乘 \(m\)。对于事前指定、各自 \(\Lambda\) 互不交且放开边无共面作用的盒族，给共同剩余记录后也可相加。没有反向相同速率的声称。
