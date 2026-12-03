# 任意时间点表的空间带宽，强耦合下的充分性与最坏阶

[上轮覆盖反例](../mirror-prefix/COVERAGE.md)给出一个必要尺度。这里在同一个普通四维各向同性 \(SU(2)\) Wilson 模型里补上充分性，还允许时间点在原格上逐步合拢。全文依赖[小正耦合的局域转移、色散及热圆估计](seed13-explore.md)。格距固定为 1，\(0<\beta<\beta_0\) 固定且充分小。没有延拓到生产耦合或连续格族。

## 1　结论与几何

设 \(T=2n\to\infty\)，偶周期 \(N\ge64T\)，空间与时间同长。取**任意**整数表
\[
 n\le l_1<\cdots<l_K\le2n,\qquad
 F_j=F(l_j),\qquad F=(I-\tau_y^2)\chi_{yz}/2 .
\]
各列只换正臂时间，使用同一个空间基点和同一对时间固定片 \(0,N/2\)。令 \(m_j=E[F_j\mid\zeta]\)，\(\zeta\) 为两片全部切向链接。令 \(P,Q\) 分别表示给定负 x 半侧的旧信息、再加入正 x 新带的条件投影。沿用[镜面前缀定义](../mirror-prefix/MIRROR.md)，
\[
 D_{ij}=E[(\Theta_t F_i)F_j]=E[m_i m_j],\qquad
 V_{ij}=E[((Q-P)m_i)((Q-P)m_j)] .
\]
记 \(v\) 为全部非零系数方向的 \(V/D\) 最小值，始终用完整 D，包括 \(i\ne j\) 的热圆交乘。下面的证明同时给出相应范围内充分晚时 D 正定。实列允许复系数，拆实虚后只需证明实方向。

取 \(L=\sqrt{KT}\)，新带为 x 层 \(1,\ldots,h\)。把源放在带心的最近格点，以下空间坐标 z 均相对源。旧信息可以是截至 0 的任意负半侧前缀，包括墙上的切向边，不包含进入正半侧的 x 边。给定的试验只读第 0 片的 yz 面。令 \(\kappa>0,\ r=r_\beta>0\) 为[上轮色散和近片相关常数](seed13-explore.md)，其中
\(\kappa=\frac73(\beta/4)^4+O(\beta^5)\)，\(r=1/\sqrt3+O(\beta)\)。记
\[
 R=\sqrt{40\kappa},\qquad
 \mu(w)=\tfrac12\min\{1,w/(4R)\}.
\]

**联合增长。** 只要 \(K=o(T)\) 且 \(h/L\to s>0\)，对任意上述空间盒、整数表、全部方向和允许的旧前缀，
\[
                \boxed{\ \liminf v\ \ge r^2\mu(s)>0.\ }            \tag{1}
\]
特别地，存在 \(c_{\beta,s}>0,T_0\)，使 \(h=\lfloor sL\rfloor\)、\(T\ge T_0\)、\(K\le c_{\beta,s}T\) 时统一有 \(v\ge r^2\mu(s)/2\)。否则对每个 j 都可取 \(T\ge j,\ K/T\le1/j\) 的反例，违反 (1)。没有给出 \(c_{\beta,s}\) 的实用数值。

**固定 K 的薄带。** 若 \(h/\sqrt T\to s>0\)，先固定 K 送 T，但允许整数表随 T 任意变化，则
\[
    \boxed{\quad \liminf v\ \ge r^2\mu(s/\sqrt K).\quad}           \tag{2}
\]
同一结论当然适用于先固定实时间表、后取整。结合[原上端式 (4)](../mirror-prefix/COVERAGE.md)，固定 s 时，对时间表和方向取最坏值后，负半侧前缀的平均或最坏下界均为 \(K^{-1/2}\) 阶。这里薄的是 x 带，横向支撑可达 \(O(\sqrt{KT})\)。若把三个方向全压到 \(O(\sqrt T)\) 的小方盒，就不能用本稿的角面积下端。

**可读试验。** 对 (1)，只用 \(O_{\beta,s}(K^3)\) 个实际空间小盒的面迹和，完全不需要谱滤波。另一种选择是 \(O_{\beta,s}(K)\) 把只依赖固定色散的空间权。两者均可给 (1) 右端的一半，整个字典独立于时间表。对 (2) 还可用 \(O_{\beta,s}(K)\) 把截带高斯乘径向幂，不需要完整色散。这些结论针对总体矩阵，不主张可在有限样本中稳定求逆。

## 2　不受时间点间距影响的径向估计

设 \(f(x)=\sum_{j=1}^K c_j e^{-q_j x}\)，\(q_j>0\) 互异，允许任意复系数。令
\[
 H(\omega)=\sum_j\frac{c_j}{q_j+i\omega},\qquad
 B(\omega)=\prod_j\frac{q_j-i\omega}{q_j+i\omega}.
\]
\(H\) 是 f 在负半轴补零后的 Fourier 变换。\(G=B\overline H\) 消掉所有反向极点，部分分式展开只含 \(1/(q_j+i\omega)\)，故是同一正半轴指数空间中另一函数 g 的变换。由 \(|B|=1\)，二者范数相同。用 \(\widehat{xf}=iH'\)，取实部，H 自身的导数与共轭导数相消，给出
\[
 \int_0^\infty x(|f|^2+|g|^2)\,dx
 =\int_{\mathbb R}\sum_j\frac{2q_j}{q_j^2+\omega^2}
                            |H(\omega)|^2\,\frac{d\omega}{2\pi}.
\]
因此 \(\int x|f|^2\le 2\sum q_j^{-1}\int |f|^2\)。对每个 y 用于 \(f(x+y)\)，乘 \(y^{\alpha-1}\) 后积分。左边内层积分为 \(z^{\alpha+1}/[\alpha(\alpha+1)]\)，右边为 \(z^\alpha/\alpha\)。得
\[
 \boxed{\int_0^\infty x^{\alpha+1}|f|^2dx
 \ \le\ 2(\alpha+1)\sum_{j=1}^K q_j^{-1}
                   \int_0^\infty x^\alpha |f|^2dx\quad(\alpha>0).}  \tag{3}
\]
以下固定 \(\alpha=3/2\)，\(q_j=l_j/T\in[1/2,1]\)。记 \(\|f\|_\alpha^2=\int x^\alpha |f|^2=1\)，则
\[
 \int x^{5/2}|f|^2\le10K,\qquad
 \int x^{5/2}|f'|^2\le5K,\qquad
 \int x^{1/2}|f|^2\le80K/9 .                                      \tag{4}
\]
第二式取三维函数 \(p_2 f(|p|^2)\)。其 Fourier 像为 \(y_2\) 乘指数率 \(1/(4q_j)\) 的径向指数和。用 (3) 得像的平方半径均值至多 \(20K\)。由 Parseval，原函数梯度平方与原平方的比为 \(4\int x^{5/2}|f'|^2\)。展开时 \(\partial_2 p_2\) 的平方及交乘经分部积分正好抵消。第三式来自 \(\int x^{1/2}|f|^2=-(4/3)\operatorname{Re}\int x^{3/2} f'\overline f\) 与 Cauchy。

### 2.1　径向对照中任意窄正带的质量

实线三维动量上的函数
\[
                 i p_2 f(\kappa |p|^2)
\]
逆变换后为 \(u_2\) 乘径向指数和，指数率 \(1/(4\kappa q_j)\)。式 (3) 给其平方半径均值至多 \(20\kappa K\)。故 \(|u|\le R\sqrt K\) 至少保留一半质量。在任何半径上方向的概率密度正比于球面上的 \(\theta_2^2\)，所以第一坐标的边缘密度为 \(3(1-z^2)/4\)，\(-1\le z\le1\)。对 \(0\le a\le1\) 有
\[
          \Pr(|\theta_1|\le a)=3a/2-a^3/2\ge a .
\]
在这半个球质量中再取 \(|u_1|\le w\sqrt K/4\)，总保留份额至少 \(\mu(w)\)。这也解释了 x 宽度变小时为何损失一次幂。

### 2.2　原时间表的系数成本

前两项只看整个函数。对指数小的真实转移余项，还要控制单项系数。对 \(f(x+1)\) 的普通二范数有 \(\|f(\cdot+1)\|_2\le1\)。其系数为 \(c_j e^{-q_j}\)，Gram 是 \(A_{ij}=1/(q_i+q_j)\)。Cauchy 行列式的主子式比给
\[
  (A^{-1})_{jj}=2q_j\prod_{i\ne j}
                        \left(\frac{q_j+q_i}{q_j-q_i}\right)^2 .
\]
这个公式也可将 \(\sum_i b_i/(z+q_i)\) 在 \(z=q_l\) 处插值为 \(\delta_{jl}\)，再取 \(z=-q_j\) 的留数得到。格上间距至少 \(1/T\)，于是
\[
 \sum_j |c_j|\ \le\ e\sqrt2\,\frac{(4T)^{K-1}}{(K-1)!}
                         =\exp(o(T))\quad(K=o(T)).                  \tag{5}
\]
具体地每项分母至少有 \((j-1)!(K-j)!/T^{K-1}\)。这个成本只乘指数小误差，不得乘普通的 \(O(T^{-1})\) 型余项。

## 3　按同一热圆的原分母重组任意方向

以下列明从[上轮低带证明](seed13-explore.md)使用的输入。S 是最高本征值归一到 1 的真空转移，\(\psi\) 是最高向量，\(\pi=\psi^2dX\)，\(P_{\rm vac}\) 为真空条件转移。保留三类基本面坐标，记 \(J\) 为低带嵌入，\(\mathcal M(p)=u^4 L(p)\) 为上一稿符号中的真空低带矩阵，\(C_0(p)\) 为初值投影坐标。此处 u 是单边电因子。用面起点作 Fourier 坐标。最高根 \(\lambda(p)\) 在零点附近简单，\(\lambda_*=\lambda(0)>0\)，
\[
 \omega(p)=-\log(\lambda(p)/\lambda_*)
              =\kappa |p|^2+O_\beta(|p|^4).
\]
它对每个坐标反射为偶。最高投影作用在 \(C_0(p)e_1\) 上给 \(b_\beta e+O_\beta(|p|)\)，其中 \(e=(1,1,1)^{\mathsf T}/\sqrt3\)，\(b_\beta=1/\sqrt3+O(\beta)>0\)。最高根以外及离开零点固定邻域的全部谱都比 \(\lambda_*\) 小固定比例。有限盒符号在允许动量上只差 \(O_\beta(e^{-c_\beta N})\)。低带坐标的片协方差在所有动量一致有界且一致正定。

对任意方向，按共同标量缩放写成
\[
 \mathcal F=T^{5/4}\sum_{j=1}^K c_j\lambda_*^{-l_j} F_j,\qquad
 f(x)=\sum_j c_j e^{-l_jx/T},\qquad \|f\|_\alpha=1 .
 \tag{6}
\]
指数函数线性独立，故覆盖全部非零方向。记
\(v_f=T^{5/4}\sum c_j\lambda_*^{-l_j}P_{\rm vac}^{l_j} F\)。
令 \(\mathcal K=S^{N/2}\)，有源臂
\(\mathcal A_j=S^{l_j}M_F S^{N/2-l_j}\)，\(\mathcal A_f\) 按 (6) 同样组合。由[两时间稿式 (5)](seed13-innovation.md)对任意列数直接展开，
\[
 D_f=\|\mathcal A_f\|_{\rm HS}^2/\operatorname{Tr}S^N,\qquad
 E[g\mathcal F]=\langle M_g\mathcal K,\mathcal A_f\rangle_{\rm HS}/
                          \operatorname{Tr}S^N                      \tag{7}
\]
对实近片探针 g 成立。所有交叉仍在。上轮第 5.2 节对每列 \(T_j=2l_j\le2T\) 给归一后指数小的臂误差。用 (5) 可得
\[
 \|\mathcal A_f-(\psi v_f)\otimes\psi\|_{\rm HS}
     +\|\mathcal K-\psi\otimes\psi\|_{\rm HS}
     +|\operatorname{Tr}S^N-1|=O_\beta(e^{-c_\beta T}).
\]
对下面只含多项式数目个面且权二范数有界的 g，其一致范数只付 T 的幂。只要 \(\|v_f\|_2\) 有界，(7) 的分母、线性响应及 \(E g^2\) 便可以分别用 \(\|v_f\|_\pi^2,\langle g,v_f\rangle_\pi,\|g\|_\pi^2\) 计算，仍只有指数小误差。

### 3.1　保留真实色散

取零点充分小邻域内实光滑偶截断 \(\chi\)，核心区为 1，\(0\le\chi\le1\)。定义标量格上系数 \(W_f(z)\) 为下列符号的 Fourier 系数，逆变换采用 \(e^{ipz}\)，动量积分采用 \(dp/(2\pi)^3\)。
\[
      \widehat W_f(p)=T^{5/4} i p_2 \chi(p)\,f(T\omega(p)).
 \tag{8}
\]
截断可取径向，故实 f 给实系数，关于 y 为奇。下列估计均在无限格上，常数独立于表和方向。记
\(d_\kappa=1/(12\pi^2\kappa^{5/2})\)，有
\[
 \|W_f\|_2^2=d_\kappa+O_\beta(K/T),\qquad
 \int |p|^2|\widehat W_f|^2\frac{dp}{(2\pi)^3}=O_\beta(K/T),\qquad
 \sum_z |z|^2|W_f(z)|^2=O_\beta(KT).
 \tag{9}
\]
沿每个方向写 \(p=r_0\theta,\ x=T\omega(r_0\theta)\)。由二次项及其导数，
\[
 T^{5/2}r_0^4\,dr_0=
       \frac{x^{3/2}}{2\kappa^{5/2}}(1+O_\beta(x/T))\,dx .
\]
乘 \(\theta_2^2\) 后角积分给第一式。被截去的 \(x\gtrsim_\beta T\) 尾由 (4) 至多 \(O_\beta(K/T)\)，第二式同理。第三式对 (8) 求一次动量导数再用 Parseval，费用至多
\[
       C_\beta T\int (x^{1/2}|f|^2+x^{5/2}|f'|^2)\,dx .
\]
以上对未归一函数按齐次改写。映射 \(f\mapsto W_f\) 在整个加权二范数空间也有一致上界，因为只用局部单调换元就能上控。

### 3.2　为何有限格取样不会漏掉尖峰

先保留整个三维矩阵幂的无限盒符号
\[
 \widehat{\mathbf v}(p)=T^{5/4}\frac{1-e^{-2ip_2}}2
       \sum_j c_j[\mathcal M(p)/\lambda_*]^{l_j} C_0(p)e_1 .
 \tag{10}
\]
当 \(K\) 增长时不能只用逐点 Riemann 和的定性收敛。第十三轮第 3 节中每阶位置范围为 \(O(j+1)\)，系数为 \(O(C^{j+1})\) 乘 \(\beta^j\)。故 (10) 所用的基本矩阵符号在固定复条带内解析。对充分小固定 \(\delta>0,\ |\eta|_\infty\le\delta\)，有
\[
 \|[\mathcal M(p+i\eta)/\lambda_*]^l\|
                       \le C_\beta\exp(C_\beta l\delta^2).
\]
确实，在零点附近最高投影解析有界，实 p 上最高根为实正且不超过 \(\lambda_*\)。其对数沿虚方向的一阶项纯虚，余项为 \(O_\beta(\delta^2)\)。其他根以及远离零点的完整矩阵由固定小于 1 的圆上预解式积分控制其幂，缩小条带即可。用面起点相位后矩阵为真正周期函数。

对每个坐标按系数位置的符号移动积分线，(10) 的格上系数绝对值至多
\[
 C_\beta T^{5/4}\Big(\sum_j |c_j|\Big)
                \exp(C_\beta T\delta^2-\delta|z|_1).
\]
先固定足够小的 \(\delta\)，再用 \(N\ge64T\) 及 (5)。中心 N 盒外的绝对和指数小。因格频点取样恰把 Fourier 系数周期求和，所以 (10) 的离散逆变换与其无限格系数限制在中心盒只差指数小量。原有限盒的矩阵与无限盒的指数小差对各幂用望远镜展开。再用原余带的谱隙和 (5)，总误差也指数小。

现在只在连续动量积分中比较 (10) 和 (8)。离开截断核心的部分按 (5) 和谱隙指数小。核心最高投影和垂差的线性化误差是有界常数乘 \(|p|\) 再乘 (8) 的模。由 (9)，
\[
       \|\mathbf v-b_\beta e W_f\|_{\ell^2}
                    =O_\beta(\sqrt{K/T})+O_\beta(e^{-c_\beta T}).
 \tag{11}
\]
因此 \(v_f\) 在真实片空间中是 \(b_\beta\sum_z W_f(z) Z_z\) 加 \(o(1)\) 的二范数误差。这里 \(Z_z\) 是[原稿第 5.1 节](seed13-explore.md)中低带嵌入后的中心化等权方向，系数限于中心盒。由 (9) 盒外的平方和 \(O_\beta(KT/N^2)=o(1)\)。有限盒的相邻差二范数也为 \(o(1)\)，内部用 (9) 第二式，周期边界只多付盒边两层的尾量。

写 \(Y_z=\chi_{yz,z}-E_\pi\chi_{yz,z}\)，沿用原稿零动量值 \(\sigma_Z^2,\sigma_Y^2,\sigma_{ZY}\) 及 \(r=\sigma_{ZY}/(\sigma_Z\sigma_Y)\)。对系数向量 a 的二范数有界且和为零，试词 \(g(a)=\sum_z a_z\chi_{yz,z}(0)\)。只要支撑大小至多 T 的固定幂，(7)、(9)、(11) 和片协方差符号的连续性给
\[
 \begin{split}
 D_f&=b_\beta^2\sigma_Z^2 d_\kappa+o(1),\\
 E[g(a)\mathcal F]&=b_\beta\sigma_{ZY}\langle a,W_f\rangle+o(1),\\
 E[g(a)^2]&\le C_\beta\|a\|_2^2 .
 \end{split}                                                       \tag{12}
\]
当 a 的格相邻差二范数为 \(o(1)\) 时，末式可换成等式 \(\sigma_Y^2\|a\|_2^2+o(1)\)。理由是 Parseval 把小差转为零动量邻域外的平方质量趋零，线性响应只需其中 W 一侧集中。估计中的 \(o(1)\) 对 \(K=o(T)\) 的任意序列和全部归一方向成立。

## 4　只比较位置分布，不要求两条波形接近

当 K 增长很快时，直接将 \(f(T\omega(p))\) 换成 \(f(T\kappa |p|^2)\) 会放大径向振荡。只需比较 L 尺度上两份位置分布。记
\[
    A_f(p)=T^{5/4}i p_2 f(T\kappa |p|^2),\qquad p\in\mathbb R^3 .
\]
其逆变换记为 \(\check A_f\)。对每个固定光滑紧支撑函数 \(\rho\)，
\[
 \sum_{z\in\mathbb Z^3}\rho(z/L)|W_f(z)|^2
      -\int_{\mathbb R^3}\rho(y/L)|\check A_f(y)|^2\,dy
                  \ \longrightarrow\ 0                            \tag{13}
\]
对 \(K=o(T)\) 的全部表及方向一致。

**证明。** 将 (8) 在主区外补零。取
\(\Gamma(p)=p\sqrt{\omega(p)/(\kappa|p|^2)}\) 于零点附近，补 \(\Gamma(0)=0\)。这里 \(\Gamma(p)-p=O_\beta(|p|^3)\)，\(D\Gamma-I=O_\beta(|p|^2)\)。用小球光滑截断 \(\Gamma-I\) 使其在外部为零，导数与 I 的距离可全局小于 \(1/4\)。由此得全局可逆的 \(C^1\) 变量变换，记正 Jacobian 为 J。取球内的 (8) 截断。酉变换 \((\mathcal U A)(p)=\sqrt{J(p)}\,A(\Gamma(p))\) 满足
\[
    \|\widehat W_f-\mathcal U A_f\|_2=O_\beta(\sqrt{K/T}).
\]
在核心区两边 f 的自变量完全相同，只差 \(1+O_\beta(|p|^2)\) 的因子。外部用 (4)、(9) 对零点固定邻域以外的二范数尾估计。对 \(A_f\) 同样有
\[
 \|A_f\|_2^2=d_\kappa,\quad
 \||p|A_f\|_2\le C_\beta\sqrt{K/T},\quad
 \|\nabla A_f\|_2\le C_\beta L ,
\]
动量范数均带 \((2\pi)^{-3}\) 的积分权。

先取位置乘子 \(e^{i\xi\cdot z/L}\)，固定 \(\xi\)。Parseval 将两边读成动量平移 \(\delta=\pm\xi/L\) 的内积。(8) 支撑远离主区边界，故充分大的 T 上与实线平移相同。将平移从 \(\mathcal U A_f\) 拉回，所得自变量与乘子分别为
\[
  F_\delta(q)=\Gamma(\Gamma^{-1}(q)+\delta),\qquad
  \left[J(\Gamma^{-1}(q)+\delta)/J(\Gamma^{-1}(q))\right]^{1/2}.
\]
在 \(|q|\le\varepsilon\)、\(|\delta|\le\varepsilon\) 时，自变量与 \(q+\delta\) 的差至多 \(C_\beta\varepsilon^2|\delta|\)，乘子与 1 的差至多 \(C_\beta\varepsilon^2\)。两自变量间的直线插值导数为 \(I+O_\beta(\varepsilon^2)\)，在该球内单射且 Jacobian 有统一正下界。沿插值积分梯度，得到两种平移的局部二范数差至多
\[
 C_\beta\varepsilon^2(\|A_f\|_2+|\delta|\|\nabla A_f\|_2)
             \le C_\beta\varepsilon^2(1+|\xi|).
\]
球外作内积时只需未移动的那份 A 的尾，代价 \(C_\beta\sqrt{K/T}/\varepsilon\)。先令 T 增大，再送 \(\varepsilon\downarrow0\)，即得每个 \(\xi\) 的结论。两内积一致有界，按 \(\widehat\rho\) 积分得 (13)。整个证明没有在 \(K^2/T\) 大时把真实振荡相位作 Taylor 截断。

## 5　近片匹配与真正新增份额

同时证明 (1)、(2)。记 \(w=\lim h/L>0\)，分别为 s 和 \(s/\sqrt K\)。取关于 y 偶的光滑 \(0\le\rho\le1\)，在
\(\{|u|\le R,\ |u_1|\le w/4\}\) 上为 1，支撑在
\(\{|u|<R+1,\ |u_1|<3w/8\}\) 内。取
\[
 a_z=\rho(z/L)W_f(z),\qquad
 M_f=\sum_z\rho(z/L)|W_f(z)|^2 .
\]
原点是带心。支撑距 x 两边至少 \(h/9\) 对充分晚时成立，且横向只需半宽 \((R+1)L\)。a 的和为零，\(\|a\|_2^2\le M_f\)，相邻差二范数由 (9) 至多
\(C_{\beta,w}(\sqrt{K/T}+1/L)\)。由 (13)、2.1 节及 \(\check A_f(y)=T^{-3/4}\phi_f(y/\sqrt T)\)，其中
\(\widehat\phi_f(p)=ip_2 f(\kappa |p|^2)\)，有
\[
          M_f\ge d_\kappa\mu(w)-o(1),\qquad
          \|a\|_2\ge M_f/\|W_f\|_2 .
 \tag{14}
\]

在同一原圆取 \(g=g(a)\)。由[空间镜面式 (1)](../mirror-prefix/MIRROR.md)，对全部旧前缀，
\[
  \|Pg\|^2\ \le\ H_g=E[(\Theta_xg)g]
         \ \le\ C_{\beta,w}L^3 e^{-c_\beta h}\|a\|_2^2=o(1).
 \tag{15}
\]
最后一步用[上一轮第 2.2 节](seed13-explore.md)在无固定片的有限热圆上的协方差界。用权和为零消掉单面均值的乘积。两块距正反墙都足够远，且所有支撑均在相同的正半侧。实际读片的是 g，\(\Theta_x g\) 只为给旧预测上端。

因为 \(Qg=g\)，令 \(V_f=\|(Q-P)\mathcal F\|^2\)，正交分解即给
\[
 \frac{V_f}{D_f}\ \ge\
 \frac{\big(|E[g\mathcal F]|/\sqrt{D_f}-\sqrt{H_g}\big)_+^2}{E[g^2]} .
 \tag{16}
\]
代入 (12)、(14)、(15)，右端至少
\[
             \frac{r^2 M_f^2}{d_\kappa\|a\|_2^2}-o(1)
                   \ \ge\ r^2\mu(w)-o(1).
\]
这是同一 D 的每方向估计，试词可按方向改变。所有误差的控制量均独立于方向、表和旧信息，故可取每个有限格上的最坏方向，得到 (1)、(2)。按负半侧前缀取平均无需额外损失。若改为全周期均匀起点，只计这些前缀仍保留至少一半的下极限。

## 6　用与时间表无关的空间试词

以下说明如何用有限线性空间替换 (14) 的匹配权。只需字典的张成空间中有总和为零的 \(\tilde a\)，满足 \(\|\tilde a-a\|_2\le\epsilon_0\)，支撑仍有固定比例的墙距且至多 \(C_{\beta,w}L^3\) 个点。由 (12)，响应及二范数变化至多 \(C_\beta\epsilon_0+o(1)\)，(15) 仍成立。式 (14) 的正下端保证对足够小但固定的 \(\epsilon_0=\epsilon_0(\beta,w)>0\)，(16) 仍给 \(r^2\mu(w)/2\) 的下极限。允许对预定字典作总体二次型优化即可，不需预知最坏方向。

### 6.1　只用格点小盒的和

对 (1) 取边长 \(d=\max(1,\lfloor\delta\sqrt{T/K}\rfloor)\) 的格点小盒分割，保留所有和上述支撑相交的盒。取 \(\delta\) 足够小，扩大后的支撑仍距墙至少 \(h/12\)。每盒用 a 的平均值代替原权，保持总和为零。逐坐标用
\(\sum |v_i-\bar v|^2=(2d)^{-1}\sum_{i,j}|v_i-v_j|^2\)
及望远镜 Cauchy，三维张量化得
\[
 \sum_{\rm cells}\sum_{z\in{\rm cell}}|a_z-\bar a_{\rm cell}|^2
       \le C d^2\sum_{z,i}|a_{z+e_i}-a_z|^2
       \le C_{\beta,s}\delta^2+o(1).
\]
这里 \(L/d=O_\delta(K)\)。故只需 \(O_{\beta,s}(K^3)\) 个盒的 yz 面迹和，使用时取总系数为零的对比。这个方案不用场的色散符号或热谱。若只要求最终某个正下端，可让网格精度依次增加再固定。

### 6.2　预先取线性数量的权

权 \(x^{3/2}\,dx\) 上以归一的
\(\psi_j(x)\propto e^{-x/2}L_j^{3/2}(x)\) 作正交基。由 Rodrigues 式可验证
\[
 \mathcal H=-x^{-3/2}\partial_x x^{5/2}\partial_x+x/4,\qquad
 \mathcal H\psi_j=(j+5/4)\psi_j .
\]
完备性也可直接看出。若某函数与全部 \(e^{-x/2}x^j\) 正交，带权 Laplace 变换在 \(1/2\) 处的所有导数为零，解析延拓及 Fourier 唯一性给该函数为零。对截到前 J 项的 \(f_J\)，由 (4) 和分部积分，
\[
 \|f-f_J\|_\alpha^2
  \le\frac{\int x^{5/2}(|f'|^2+|f|^2/4)\,dx}{J+5/4}
  \le\frac{15K/2}{J+5/4}.
 \tag{17}
\]
可先对有限正交和作二次型 Bessel 不等式，再令项数增大。由 (9) 前的单调换元，\(\rho(z/L)W_{f_J}(z)\) 与匹配权的距离至多 \(C_\beta\sqrt{K/J}\)。取 \(J=C_{\beta,s}K\) 即得 (1) 的半数。每把权用同一固定真实色散在 (8) 中代入 \(\psi_j\)，空间支撑由 \(\rho\) 明确限制。该办法需要确定低带符号，6.1 节没有这项依赖。

### 6.3　固定 K 的薄带也只需线性数量的权

先证明一个与指数节点间距无关的几何尾界。设
\(u(x)=\sum_{i\le K}d_i e^{-b_i x}\)，\(1/2\le b_i\le1\)，\(\|u\|_\alpha=1\)。令
\[
        R(z)=\sum_i\frac{d_i e^{-b_i}}{z-b_i},\qquad
        B_+(z)=\prod_i\frac{z-b_i}{z+b_i}.
\]
在右半平面 \(R B_+\) 无极点，是严格真分式。其虚轴模平方积分按 \(d\omega/(2\pi)\) 至多 1，因为等于 \(\|u(\cdot+1)\|_2^2\)。展开成 \(1/(z+b_i)\) 的线性组合，再对其正时 Laplace 表示作 Cauchy，得
\(|R(z)B_+(z)|\le(2\operatorname{Re}z)^{-1/2}\)。
在圆 \(|z-3/4|=3/8\) 上 \(|B_+|\ge17^{-K}\)。

Laguerre 生成式逐项积分给
\[
 \sum_{j\ge0} w^j\langle e^{-x/2}L_j^\alpha,u\rangle_\alpha
 =\Gamma(\alpha+1)\sum_i
     \frac{d_i}{(b_i+1/2+(1/2-b_i)w)^{\alpha+1}} .
\]
右边可将 \(b_i\) 换成 z，乘 \(e^z R(z)\) 后沿上述圆取 Cauchy 积分。对 \(|w|\le5/4\)，分母括号在整盘的实部至少 \(7/8-(5/4)(5/8)=3/32\)。故模至多 \(C17^K\)。Cauchy 系数界及 \(\|e^{-x/2}L_j^\alpha\|_\alpha^2=\Gamma(j+\alpha+1)/j!\) 给
\[
           \|u-u_J\|_\alpha\le C17^K(4/5)^J .                      \tag{18}
\]
该界不要求节点互离。若重复，先合并同率项。

对 (2) 每个固定 K，所有归一 f 在加权二范数下预紧，这已由 (17) 得到。将 (8) 的格上系数换成下式，误差在 \(\ell^2\) 中统一为 \(o(1)\)，
\[
   (\mathcal C_T\phi_f)(z)=T^{3/4}
          \int_{(z+[-1/2,1/2]^3)/\sqrt T}\phi_f(u)\,du .
\]
确实 \(\mathcal C_T\) 是收缩，\(f\mapsto\phi_f\) 和 \(f\mapsto W_f\) 一致有界。先在任一有限 Laguerre 子空间证明即可。对每个基函数，在 \(p=v/\sqrt T\) 上有 \(T\omega(p)\to\kappa|v|^2\)，高斯乘多项式支配。主区的格胞平均在频域多乘 \(\prod_i\sin(p_i/2)/(p_i/2)\)，其他周期像由高斯尾消失。Parseval 给结论，再用 (17) 去截断。这里 K 先固定，不能把此处的波形替换直接用于全部 \(K=o(T)\)。

写 \(x=|u|^2/(2\kappa)\)。位置形状 \(\phi_f(u)\) 是 \(u_2\) 乘 x 的指数和，其指数率是 \(1/(2q_i)\in[1/2,1]\)，平方积分恰带权 \(x^{3/2}\) 及共同常数。用 (18) 逼近后，只需 J 把空间权
\[
      \rho(z/L)\,\mathcal C_T\!\left[u_2 e^{-x/2}x^j\right](z),
                       \qquad 0\le j<J .
\]
为使 (16) 保留至少一半，只需 \(\ell^2\) 误差小于 \(c_\beta\mu(w)\)。响应误差为误差的一次量，二范数变化也至多为该量的固定倍数，而 (14) 两个下端均不小于 \(c_\beta'\mu(w)\)。当 \(w=s/\sqrt K\) 时 \(\mu(w)\ge c_{\beta,s}/\sqrt K\)。故 \(J=\lceil C_{\beta,s}K\rceil\) 足够压过 (18)，常数独立于 K 和时间表。全部试词都在同一张近片。

## 7　固定宽度 \(s\sqrt T\) 的聚合读法

现在允许整张表有任意多个时间，直至全部 \(n+1\) 个整数位置。这里无需 \(K=o(T)\)。令 \(C=\sum_a u_a u_a^*\succeq0\) 为给定的时间权，\(\operatorname{Tr}(CD)>0\)，定义
\[
 B_C=\frac{\sum_a(\sum_i |u_{a,i}|\sqrt{D_{ii}})^2}
              {\operatorname{Tr}(CD)}\ge1 .
\]
可选任意一个分解，甚至对分解取下确界。分母含全部有符号交叉。特别是对角非负权用逐列分解有 \(B_C=1\)。

先固定任意整数 \(m\ge2\)，仍取 \(h/\sqrt T\to s>0\)。按 6.3 节以 m 代替 K 选同一套 \(O_{\beta,s}(m)\) 个近片探针。记
\[
 \mathcal L=E[g F^*],\quad G=E[gg^*],\quad H=E[(\Theta_xg)g^*],
 \quad W=\mathcal L^*[G+(\tau^{-1}-1)H]^\dagger\mathcal L,\quad
 \tau=1/T .
\]
这里 g、F 为实列，复时按实虚拆分，\(\dagger\) 是 Moore–Penrose 逆。由交乘是 \(E[g m_{\rm pred}^*]\) 及镜面不等式，有
\[
  0\preceq W\preceq D,\qquad (1-\tau)V\succeq W-\tau D .             \tag{19}
\]
其中 \(m_{\rm pred}=E[F\mid\zeta]\)。在任何支撑大小不超过 m 的方向上，有
\[
    u^*Wu\ \ge\ \left(\lambda_s/\sqrt m-o(1)\right)u^*Du,\qquad
       \lambda_s=\frac{r^2}{4}\min\{1,s/(4R)\}.
\]
确实，可把该方向补零至任意 m 个位置。对应探针在这张字典内，前面的响应和二范数估计适用，(15) 使额外 \(H/\tau\) 也趋零。其上确界是 W 的二次型，误差对所有 m 元子表一致。无需把大量子表的误差逐个相加。

对每个非零 \(u=u_a\) 置 \(A=\sum_i|u_i|\sqrt{D_{ii}}\)。以概率 \(|u_i|\sqrt{D_{ii}}/A\) 选 i，取随机列
\(Y=A(u_i/|u_i|)e_i/\sqrt{D_{ii}}\)。这是一个仅为证明所用的抽样，\(EY=u\)，且 \(Y^*DY=A^2\)。令 \(\bar Y\) 为 m 次独立平均。则对于任意矩阵 M 都有
\[
 E[\bar Y^*M\bar Y]=(1-1/m)u^*Mu+(1/m)E[Y^*MY].
\]
应用于 W 和 D，用 \(\bar Y\) 的稀疏下端及 \(Y^*WY\le A^2\) 后求和，得
\[
 \boxed{\quad
 \frac{\operatorname{Tr}(CW)}{\operatorname{Tr}(CD)}
      \ \ge\ \frac{\lambda_s}{\sqrt m}-\frac{B_C}{m-1}-o(1).
 \quad}                                                         \tag{20}
\]
若 \(B_C\le B_0\) 一致，预先取 \(m\ge(4B_0/\lambda_s)^2\) 的固定整数即可使下极限至少 \(\lambda_s/(2\sqrt m)>0\)。由 (19)，实际新增预测的聚合比也有这个下端。字典大小可以依赖 \(B_0,\beta,s\)，不随时间表总长度增大。

**同号组合只需一把。** 对所有系数同相的方向，直接取
\(g=T^{-3/4}\sum_{|z|_\infty\le s\sqrt T/4}(z_2/\sqrt T)\chi_{yz,z}\)。
每个时间 \(l_i/T\in[1/2,1]\)，归一交乘 \(E[gF_i]/\sqrt{G D_{ii}}\) 都趋向同号、模有共同正下端的量。由上轮低带形状，这是 \(r\) 乘一个归一截盒一阶矩与
\(u_2 e^{-|u|^2/(4\kappa q)}\) 的归一内积，连续正函数在 \(q\in[1/2,1]\) 有正最小值。若不一致，取一列坏时点并对子列的 q 取极限，仍由同一单列估计导出矛盾。用
\(\sqrt{u^*Du}\le\sum_i |u_i|\sqrt{D_{ii}}\)，同相时响应无抵消，故这一把探针对所有这些方向及其正权聚合同时有效。这没有要求对任意带正负号的稠密方向也用同一把。

## 8　复算和失效边界

从项目根目录执行，依赖 Python、NumPy、SciPy、mpmath，不需原始场和网络。

    OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/corner-team/seed14-explore.py

[离线程序](seed14-explore.py)对 (3) 前的相位恒等式，范数误差与一阶矩误差均低于 \(3\,10^{-59}\)。用 400 位十进制运算检查五张时间表，最小节点距离 \(10^{-12}\)。按广义特征值取最坏方向，表内 \(\langle x\rangle/K\) 最大约 3.3141，导数能量除 K 最大约 1.1016，均在 (4) 的 10、5 之内。只取 \(3K\) 项的最大 Laguerre 尾份额约 \(6.18\,10^{-9}\)，没有把这些有限例子的精度当作统一界。

空间例子 \(u_2|u|^{2K-2}e^{-|u|^2/2}\) 可由合拢节点的有限差逼近。平方半径服从形状 \(2K+1/2\) 的单位率 Gamma 律。取 x 半宽 \(1/2\) 和 \(\sqrt K/2\)，\(K=1024\) 时保留的份额分别约 .01657315、.50825322。前者乘 \(\sqrt K\) 约 .530341，趋于 \(3/(4\sqrt2)\)。这是单个径向例子的空间质量，只验证了薄带损失的阶数。

最后的单维压力测试取 \(\Gamma(p)=p+p^3\)，叠加 L 级相位。\(K=1800,T=45000\) 时原波和变形波的内积模约 .000930，固定缩放频移的内积差约 .05818。它只说明 (13) 为何比较位置窗，不参与四维证明。

主要限制有三项。格上统一余量使用小正 \(\beta\) 下真实的孤立低带，未推广至任意耦合。第 6.3 节的薄带裸面字典按每个 K 先做长时极限，第 1 节中允许 \(K=o(T)\) 联合增长的是宽带下界。固定窄带跨任意表长的聚合结论额外使用 \(B_C\) 上界或同相性，不能把它升级为全部方向的共同常数。
