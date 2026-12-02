# 四维 Wilson 全格中，共边四面磁星的外侧能预测多少

取四维各向同性基本表示 \(SU(2)\) Wilson 周期格，\(\beta\to\infty\)，各周期 \(N_i\ge\beta^{1/20}\)。在一张空间切片内，取围绕同一条空间边的四个空间面，记 \(S=\sum_{i=1}^4Y_i\)，\(Y_i=\beta(1-\mathrm{ReTr}\,U_{p_i}/2)\)。固定星十个顶点所接全部 67 条时空链接以外的**真实全格**。记此外部为 \(\mathcal E_*\)。结果是
\[
 \frac{\operatorname{Var}\mathbb E[S\mid\mathcal E_*]}{\operatorname{Var} S}
 \ \longrightarrow\ 0.00349178\ldots,\qquad
  0.00349095 < \lim \frac{\operatorname{Var}\mathbb E[S\mid\mathcal E_*]}
                                {\operatorname{Var}S}<0.00349206.              \tag{1}
\]
小数区间用有理随机游走矩及显式余项认证。十个顶点的 Gauss 积分都保留。当两个星相距至少两个时间格步且绕回也至少两步，将两颗星各换为自己的外侧条件均值，原两点关联在每个有限 \(\beta\) 都精确保持。这项约 99.65% 的均方损失发生在等时归一上。单个四面星在中心边的立方稳定子下不变，完整零动量立方标量见下文。[确定性复算](star_exterior_transfer.py) · [完整平衡 Wilson 场的局域曲率输入](equilibrium_curvature.md)

## 细边界究竟留下哪些顶点色

令中心边为 \(+x\) 方向，十个空间顶点是 \(x=0,1\) 乘横截面 \(\{(0,0),(\pm1,0),(0,\pm1)\}\)。它们的诱导图有 13 边，正是长度 \((1,3,3,3,3)\) 的五路图。跨出这个顶点集的空间边还有 34 条，两主顶点各出一条，八个中间点各出四条。若把 13 边以外的空间链接逐个冻结、保留这十处的时间链接 \(g_v\) 积分，一步电核含有
\[
 \int\prod_v e^{\beta_t H_v\cdot g_v}\,dg_v
 \prod_{e=(v,w)\ {\rm 内部}}e^{\beta_t\mathrm{ReTr}(a_e g_w b_e^{-1}g_v^{-1})/2},
 \qquad H_v=\sum_{c=(v,w)\ {\rm 外出}}a_c g_w b_c^{-1}.                \tag{2}
\]
这里 \(a,b\) 是相邻两片，外出边一律从内点定向，点积是单位四元数内积。混合空间面也全部保留，成为依赖各自时间片和其外部的正乘子。原来的中间点不再只有两项进入 Haar 积分。[孤立星的角色卷积及条件](parallel_loop_pinned.md) · [Wilson 原始作用](https://doi.org/10.1103/PhysRevD.10.2445) · [Donnelly 对边界颜色表示的分解](https://arxiv.org/abs/1109.0036)

这里的端点色即使对真实外侧取平均也很明显。设 \(d_v\) 是上述出边数。对每个完整配置，\(d_v-|H_v|\le d_v-g_v\cdot H_v\)，右端恰为对应 \(d_v\) 个时间面缺额的和。全格单面指数矩遂给 \(d_v-|H_v|=O_{L^p}(1/\beta)\)，任意固定 \(p<\infty\) 均可。将 (2) 的**外部来源因子本身**归一化，其基本表示均值的算子范数为 \(I_2(\beta|H_v|)/I_1(\beta|H_v|)\)，期望为 \(1-3/(2d_v\beta)+O(\beta^{-2})\)。两主顶点的 \(|H_v|\) 恒等于 1。外部源的方向随规范变换，两两固定的相邻片框架之间仍传递颜色。若只给定外部配置的规范轨道，对任意规范不变量，条件均值沿完整外部的轨道已为常数，这是由换元直接得到的。故只把冻结条件改写成轨道不会抹掉上述模长。[全格单面尾界](plaquette_spreading.md) · [Bessel 大参数展开](https://dlmf.nist.gov/10.40) · [公开构造的归一化 Wilson 律](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L24-L74)

将这些 34 条空间边一并解冻，即有 47 条空间动态边。若沿时间保留它们的所有副本，同时解冻锚在这十处的所有时间边，则再无单独钉住 \(g_v\) 的时间面。内部独立顶点群的平均是正规的 Gauss 投影，包含原图之外的端点色载体，混合磁面仍按真实耦合计入。用于 (1) 的有限时空块取十顶点都在时刻 \(t\)，解冻全部 47 条空间边及各点的入、出时间边，共 67 条。时刻 \(t\) 的十个顶点规范变换逐点保持冻结的外部。这个块共有 166 个接触的基本面。沿时间解冻的长管与这个单时刻块有不同的外部。

## 先单独积分中心边

在固定时刻给定全格中除中心空间边 \(q\) 以外的所有链接。将六个相邻面都定向为先走 \(q\)，余下三边决定四元数 \(s_i\)，使 \(P_i=\mathrm{ReTr}(q s_i^{-1})/2=q\cdot s_i\)。其中四个为空间面，两个为时间面。令 \(H=\sum_{i=1}^6 s_i,\ n=H/|H|,\ r=\beta |H|\)，\(A(r)=I_2(r)/I_1(r)\)。这个真实单边条件律正比于 \(e^{r n\cdot q}dq\)。给权重 \(h_i\) 记 \(s(h)=\sum_i h_i s_i\)、\(h_0=\sum_i h_i\)、\(Y_h=\sum_i h_iY_i\)，有精确公式
\[
 \mathbb E[Y_h\mid\bar q]=\beta[h_0-A(r)n\cdot s(h)],\qquad
 \operatorname{Var}(Y_h\mid\bar q)=
 \beta^2\!\left[A'(r)(n\cdot s(h))^2+
     \frac{A(r)}r\bigl(|s(h)|^2-(n\cdot s(h))^2\bigr)\right].            \tag{3}
\]
当 \(H=0\) 时，均值中的四元数取零，协方差取 \(I_4/4\)。两种系数来自归一常数 \(2I_1(r)/r\) 的对数 Hessian。数值格点的单边积分已有经典应用。[Parisi、Petronzio 与 Rapuano 的原始方法](https://www.sciencedirect.com/science/article/pii/0370269383909309) · [Karsch 与 Lang 的 SU(2) Wilson 环计算](https://www.sciencedirect.com/science/article/abs/pii/0370269384918951) · [本项目热浴采用的同一四元数约定](../slabs/heatbath.cpp)

令 \(P\) 为全 \(\mathbb Z^4\) 格 Maxwell 旋度像的正交投影限制于这六个有向面的小矩阵。全格弱耦合给
\[
 \operatorname{Var}Y_h\longrightarrow \tfrac32\sum_{ij}h_i h_jP_{ij}^2,\qquad
 \mathbb E\,\operatorname{Var}(Y_h\mid\bar q)\longrightarrow
              3\left[\frac{h^\top P h}{6}-\frac{h_0^2}{72}\right].       \tag{4}
\]
一种推导是下节的一边投影 \(N_{ij}=1/6\)。也可直接展开 (3)。写 \(X_i=\sqrt\beta\,\mathrm{Im}(q s_i^{-1})\)，则 \(|X_i|^2\le2Y_i\)，\(|H|\to6\)，\(n\cdot s(h)\to h_0\)。右乘 \(q^{-1}\) 后，各 \(s_i\) 变为 \((1-Y_i/\beta,-X_i/\sqrt\beta)\)。因此 \(\beta|\operatorname{proj}_{n^\perp}s(h)|^2=|\sum_i(h_i-h_0/6)X_i|^2+o_{L^1}(1)\)。展开可先限在 \(\sum Y_i\le C\log\beta\)，再用单面指数矩，坏集贡献小于指定逆幂。由 \(r^2A'(r)\to3/2,\ r(A(r)/r)\to1\)，及 \(\mathbb E X_i\cdot X_j\to3P_{ij}\)，得到 (4)。关系 \(P\mathbf1=\mathbf1\) 来自六面上的全一向量正是单位中心边的旋度在其完整支撑上的系数。单面取 \(h_i=\mathbf1_{i=1}\)，其总极限方差为 \(3/8\)，只积分一边便消去 \(5/24\)，占 \(5/9\)。

这里的共同颜色框架可以从已有全格局域比较中核对。所有环以同一顶点为根，点积在该点规范作用下不变。取半宽 \(R=\lfloor\beta^{1/200}\rfloor\) 的树规范盒，在已有的好外壳和主坐标截断 \(\max|A|\le H_R=O(\beta^{0.05})\) 下，每个 \(X_i\) 是带上述取向的 \(dA+b\) 加 \(O(H_R^2/\sqrt\beta)\)，包括将反向面改为由 \(q\) 开始所需的有限平行移动。盒内概率与仿射 Gaussian 的总变差乘 \(H_R^2\) 仍趋零。好外壳的确定性 Gaussian 曲率均值在各中央面上的平方期望趋零，协方差趋 \(P\)。坏集上利用 \(|X_i|^2\le2Y_i\) 和一致指数矩。于是点积矩趋 \(3P_{ij}\)，能量乘积趋同一 Gaussian 的四阶矩。该步骤使用工作区中的局域比较推导。Chatterjee 的自由能原文提供相关背景。[局域比较及式 (2)](equilibrium_curvature.md) · [平衡能量输入](equilibrium_energy.md) · [Chatterjee 的自由能研究](https://arxiv.org/abs/1602.01222)

## 67 边条件积分及真实外壳平均

更一般地，对一个固定有限边集 \(B\)，保留与它相接的全部基本面。对内部顶点作相对树定规，记 \(D\) 为这些面到剩余自由边坐标的有向关联矩阵，\(Q_B=D(D^\top D)^{-1}D^\top\)。以下用 \(N\) 表示 \(Q_B\) 限制到探针面的矩阵，并以 \(H_h=\operatorname{diag}(h)\) 记实权。对于本节的 \(B\)，全格平衡律给
\[
 \boxed{\displaystyle
 \operatorname{Var}\mathbb E[Y_h\mid\mathcal E_B]\ \longrightarrow\
 \tfrac32\operatorname{tr}\{H_h(P-N)H_h(P-N)\}.}                      \tag{5}
\]
对本任务的 67 边，选十条分别进入该时刻顶点的时间边作相对树，留下 57 个自由链接。冻结的外图删去这十个孤立顶点后仍连通。树规下如 \(DA=0\)，把边上链在 \(B\) 外延零，由全格闭合得它是梯度。外部连通及十条树边迫使这个梯度为零。相同的路径论证对非 Abelian 平坦场也成立，所以在全单位外部，树规 57 维群坐标的作用只有一个最低点，Hessian 在每个颜色上为 \(D^\top D>0\)。

为说明 (5) 适用于真实外壳，在包住全部接触面的固定较大盒中，选只走冻结链接的树，将所有需要的外部顶点连起。时间层 \(t\) 上的有限缺口可绕至外侧，经 \(t\pm1\) 绕行。每个固定链接的树回路都由固定有限个全格基本面填充。若这些面的 \(Y_i\le C_M\log\beta\)，树规后参与条件积分的全部冻结链接的缩放对数至多 \(C'_M\sqrt{\log\beta}\)。实际规范选择只使用冻结树边。坏外壳概率为 \(O_M(\beta^{-M})\)，可由全格样本证明这个事件的概率。

在这种固定外壳下，局部作用的线性化是 \(\|DA+b\|^2/2\)，其中 \(b\) 来自冻结链接。归一仿射 Gaussian 的曲率均值为 \(m=(I-Q_B)b\)，协方差每色为 \(Q_B\)。全单位外部的原作用在紧树片上全局大于等于到单位配置的距离平方乘某个正常数，来自最低点的唯一性和非退化 Hessian。改变有限外部后，用群乘积的三角不等式逐面对比缺额的平方根，可把此下界改成原下界的一半减 \(C_M\log\beta/\beta\)。每个自由链接限在 \(\beta^{-1/2}\) 球中给条件配分函数的逆多项式下界。因此真实律与仿射 Gaussian 在 \(\max|A|\le C'_M\log\beta\) 外的质量均比任意固定逆幂小。截断内 Wilson 指数的 Taylor 误差为 \(O_M((\log\beta)^3/\sqrt\beta)\)，Haar 对数 Jacobian 为 \(O_M((\log\beta)^2/\beta)\)。这些误差在乘任何固定次的 \(\log\beta\) 后仍趋零。于是对能量的一、二阶矩和颜色点积矩都可在好外壳上一致使用这一条件 Gaussian。坏集则以 \(O(\beta^2)\) 乘其概率控制。[有限图条件 Laplace 的相对树步骤](shell_flux.md)

特别地，给定外部时的 Gaussian 能量方差为
\[
 \tfrac32\operatorname{tr}(H_h N H_h N)
              +\sum_{c=1}^3(m^c)^\top H_hNH_h\,m^c .
\]
再对真实外壳积分时，上一节的全格颜色点积矩及此条件 Gaussian 的点积矩给
\(\mathbb E[\mathbf1_{\rm good}\sum_cm_i^c m_j^c]\to3(P_{ij}-N_{ij})\)。
这个等式确定混合来源的二矩，无需把外壳磁通设为零。以全方差减掉平均条件方差，得到 (5)。

## 四面等权的常数

按三个横轴各列正、负邻面。六面矩阵 \(P\) 对角为 \(1/2\)，同一轴的两侧为 \((4\tau-1)/6\)，不同轴为 \((1-\tau)/6\)。这些形式来自超立方反射、轴置换、\(P\mathbf1=\mathbf1\)，以及两横轴的成对和之差的本征值 \(\tau\)。写 \(s_i=2-2\cos k_i,\ s=\sum_{i=1}^4s_i\)，以归一化 Brillouin 测度取期望，有
\[
 \tau=\tfrac12\mathbb E [s_y^2/s],\qquad
 \frac{19}{64}\le\tau\le\frac12,\qquad \tau=0.35331211876\ldots .       \tag{6}
\]
具体地，取平面 \(xy\) 的正负两面之和减 \(xz\) 的两面之和，系数向量平方范数为 4。旋度投影给 \(4\tau=\mathbb E[((s_y-s_z)^2+s_x(s_y+s_z))/s]\)，靠轴交换即得 (6)。\(\mathbb E[s_y^2/s]=1/2+\mathbb E[(s_y-s/4)^2/s]\)，且 \(s\le16,\ \mathbb E[(s_y-s/4)^2]=3/2\)。上界用 \(s_y^2\le4s_y\) 及 \(\mathbb E(s_y/s)=1/4\)。

等权取四空间面时，总方差及只积分中心边所消去的方差分别趋于
\[
 V=2-2\tau+3\tau^2=1.66786412\ldots,\qquad
 R=\tfrac23(1+\tau)=0.90220808\ldots .
\]
用 (6) 的粗区间即得 \(R/V\ge10624/20529>0.5175\)，直接积分给约 0.54094。对完整 67 边，精确求解 57 维有理线性方程，得 \(N\) 在四个空间核心面上的对角、同横轴反侧、异横轴系数
\[
 n_d=17033365/36235584,\quad
 n_o=8343647/108706752,\quad n_t=602117/5721408.
\]
代入 (5)，外部方差的极限为
\[
 V_*=\tfrac32\!\left[4(1/2-n_d)^2+
 4((4\tau-1)/6-n_o)^2+8((1-\tau)/6-n_t)^2\right]
 =0.00582381\ldots .
\]
为使 (1) 的比例可认证，令 \(C=\sum_i\cos(k_i)/4,\ s=8(1-C)\)。用 \(1/(1-C)=\sum_{n=0}^{179}C^n+C^{180}/(1-C)\)。代入 \(\tfrac12\mathbb E[s_y^2/s]\)，余项非负，利用 \(s_y^2/s\le s_y\)，其上界为 \(\mathbb E C^{180}\)。这里 \(\mathbb E[\cos(k_y)C^{180}]=0\)。所有矩均可用 \(\mathbb E[(2\cos k)^{2j}]=\binom{2j}{j}\) 逐个坐标作整数卷积，得 \(0.35330586<\tau<0.35333075\)。在该区间分别求两个二次多项式 \(V_*,V\) 的极值并向外舍入，给出 (1)。另以一维 Bessel 热核积分、\(8^4,16^4,24^4\) 离散 Fourier 直接投影和 Gauss–Hermite 条件方差求积作数值交叉核验。[复算代码](star_exterior_transfer.py)

## 哪些记忆传到了另一层

两个同形块在两个时间方向上都相距至少 2 格时，无基本面同时包含一条来自各块的动态边。给定两个块的共同外部，两块独立，且各自的条件积分只看自己的邻接冻结边。故将两个 \(S\) 各换成自己的局部 \(\widehat S=\mathbb E[S\mid\mathcal E_*]\) 后，二点均值及协方差严格原样保留。写 \(S-\widehat S\) 的条件均值为零，也直接给它与任意不读取块内链接的函数正交。这样在原四维平衡场上有 \(|\operatorname{Cov}(S_t,S_s)|/\operatorname{Var}S\le0.00349206+o(1)\)，对上述所有非接触时距同时成立。右端并不随时距增长而继续变小。对任意更远的外部 \(\mathcal A\subset\mathcal E_*\)，塔式等式为 \(\mathbb E[S\mid\mathcal A]=\mathbb E[\widehat S\mid\mathcal A]\)，明确了下一层需要控制的可见输入。

对真正零总动量的几何标量，偶空间周期上每个时刻可选四分之一的空间边为中心，使每张空间面正好含一个被选中心，各中心的四面星给空间全部面分组。在单张切片同时条件积分这些中心边，不同中心没有共面，条件涨落相互独立。于是对 \(F_0=(3L^3)^{-1/2}\sum_{p\ {\rm spatial}}Y_p\)，真实平衡测度中被消去的等时方差趋于 \(R/4=(1+\tau)/6=0.22555202\ldots\)。任意允许格动量 \(k\to0\) 时，用几何面中心权 \(e^{ik\cdot x_p}\) 得相同极限，因为每个星内的相对权只差 \(O(|k|)\)，局域二阶矩一致有界。两个非相邻切片分别作这种替换后也保留原协方差。这是每个模式的绝对方差，整片标量的总方差还含跨星关联。[精确四颜色几何](column_elimination.md)

对固定物理宽度亦有一次外侧比较。取外部为距中心星至少 \(\xi/a\) 格的空间管外全部时刻的链接，或物理半宽 \(\xi>0\) 的四维盒以外链接，要求几何能嵌入周期盒。选任意 \(0<\alpha<1/640\) 和 \(w=\lfloor\beta^\alpha\rfloor\)。沿十月基本表示的 \(SU(2)\) 路径，\(aw\to0\)，该外部包含于绕每个核心面单独取的半宽 \(w\) 四维盒外部。用原平衡壳的裸面条件方差式 (9)，其 \(k=0\) 结论给每面 \(O_\alpha(w^{-8})\)，四面求和用 \(L^2\) 三角不等式。因此对以上远壳
\[
 \frac{\operatorname{Var}\mathbb E[S\mid\mathcal E_{\rm far}]}
      {\operatorname{Var}\mathbb E[S\mid\mathcal E_*]}
                 \ \le\ C_\alpha\beta^{-8\alpha}.
\]
这里保留了 (5) 所给的严格正分母。这个比值的一端是格距级星外侧。对两个宽度都固定在物理尺度上的壳，还须分别控制它们的相对方差。带有 \(a^{-d}\) 重整化因子的实际场也不能直接借用裸面能的绝对误差。[原平衡壳公式 (9) 及尺度范围](equilibrium_upper.md) · [十月运行轨迹](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Pert/Asymptotics/RawAxis.lean#L15)

沿时间的 47 边长管还可在同一个真实外侧上比较不同时间。其空间平坦集恰为十个内部顶点的纯规范轨道，外部空间图连通，模掉规范后零点非退化。故固定有限列簇的平衡好窗论证适用。冻结管外及外围顶点时间链接后，给定外侧的两条物理时间空弧上的最坏端点影响，其平衡期望比任意固定 \(a\) 次幂小。具体地，单位墙下端点最小作用的可加误差为 \(O(1/n)\)，固定 \(n\) 后，Haar 积分的误差为 \(O(n\log\beta/\beta)\)。在有限星外领的好窗，墙可规范为靠近单位元，外边扰动再贡献 \(O(n\sqrt{s})\)，\(s\) 为窗内最大面缺额。对真实偶周期盒以棋盘估计控制沿时间的坏窗数，即得既有条件弧界。这个长管的外部比单时刻 67 边块的外部更小，其对 \(S_t\) 的可预测均方也受 (1) 上界。拆开全协方差后，两处长管外侧均值之间的协方差仍保留。因此 (1) 量出了可消去的等时标量和一次跨尺度方差，继续迭代需要这些剩余条件均值的动力学。[有限列簇的物理时距估计及式 (5)–(6)](finite_column_patches.md) · [真实时间分层积分的原文](https://arxiv.org/abs/hep-lat/0108014)

在项目根目录执行 \(\texttt{python3 -B scalar/star_exterior_transfer.py}\) 即可复算。以上数值未使用蒙特卡洛样本。
