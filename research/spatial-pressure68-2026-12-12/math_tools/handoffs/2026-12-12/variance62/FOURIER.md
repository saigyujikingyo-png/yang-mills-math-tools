# 固定平坦图上的高模与局部核

沿用 [RECT](RECT.md) 的 \(a_i,A_i,\mathfrak h\)，写 \(k=\dim\mathfrak h\)。以下的 \(a\) 仅指一张平坦图，物理格距另在热迹稿中标明。将周期连接跨缝的右因子 \(a_i\) 提出，得到扭曲表示。在整格提升中，Lie 代数数组满足 \(v(x+l_j\hat j)=A_j v(x)\)，群数组满足相应的共轭条件。在基本盒内的边值按该约定取，末边乘回 \(a_i\) 即得原周期边。路径乘积、作用、顶点规范变换及各边 Haar 均与原模型相同。特别 \(U^b\) 变成每边 \(e^{b_i}\) 的常值连接。

## 1　高低分解

正向移位记为 \(T_i v(x)=v(x+\hat i)\)。取内积及左乘速度与[第 61 轮 (1)–(3)](../variance61/HODGE.md) 相同。记 \(W\) 为全部顶点数组扣去常值 \(\mathfrak h\) 的正交补空间，正边的常值低模为 \(E_0=\mathfrak h^4\)，其正交补为 \(\mathcal E_+\)。将常值低模的数组二范数记为 \(\sqrt N |b|\)。写
\[
  G_b=(I-e^{\operatorname{ad} b_i}T_i)_{i=1}^4\big|_W,\qquad
  E=\mathcal E_+\cap(\operatorname{im}G_0)^\perp,\qquad
                    r=\dim E=3gN-3k .                             \tag{8}
\]
对 \(v\in E\)，用
\(\|v\|_{\rm h}^2=\sum_{i,j}\|(I-T_i)v_j\|_2^2\)。顶点或其他高模的同类范数同记 \(\|\cdot\|_{\rm h}\)。

同时对角化 \(A_i\) 后，每个联合本征空间的各动量为
\(p_i=(2\pi d_i+\theta_i)/l_i\)，其中 \(e^{\mathrm i\theta_i}\) 为该颜色上的 \(A_i\) 本征值，\(d_i\) 按周期取整数，\(p_i\) 归入 \([-\pi,\pi)\)。动量零恰给上述常值低模。令
\[
     \kappa(p)^2=\sum_i|1-e^{\mathrm ip_i}|^2,\qquad
              \kappa(p)\ge c_a/m\quad(p\ne0).
\]
它是各方向普通差平方和的符号。对于 \(p\ne0\)，\(E\) 的正交投影符号为
\(\mathsf P(p)=I-d(p)d(p)^*/\kappa(p)^2\)，其中 \(d_i(p)=1-e^{\mathrm i p_i}\)，另在颜色上取恒等。特别
\[
  m^{-1}\|v\|_2+\|v\|_4\le C_a\|v\|_{\rm h},\qquad
              \|v\|_{\rm h}=\|C_0 v\|_2\quad(v\in E).             \tag{9}
\]
第一式也适用于其他高模，由标量带质量 Sobolev [第 61 轮 (9)](../variance61/HODGE.md) 对模长应用和非零频率下端得到。\(C_b\) 表在 \(U^b\) 上各面左乘速度微分。第二式由平坦 Hodge 等式。

## 2　常值背景上的三个核

写 \(\mathscr S(U)=\sum_p s(P_p(U))\)，在 \(e^y e^b\) 处按边作左乘指数扰动。令
\[
   D_b=\left.\operatorname{Hess}_{y=0}\mathscr S(e^y e^b)
                                      \right|_E,\qquad
   H_b=(G_0^*G_b)^{-1}G_0^*,\qquad
   K_b=\iota_E D_b^{-1}\iota_E^* .                                 \tag{10}
\]
其中 \(\iota_E\) 是包含映射，\(H_b\) 将全边投到高模顶点，低模部分输出零。\(K_b\) 是高模边高斯协方差。另记 \(P_b=G_b H_b\)，这是沿 \(E\oplus E_0\) 到 \(G_b W\) 的投影。由于每个 \(b_i\in\mathfrak h\)，这些算子都和所有扭曲平移对易，按动量和联合本征空间分块。取 \(\max_i |b_i|\le d_a/m\)，其中 \(d_a\) 充分小，以下结论一致成立。
\[
 \begin{gathered}
    c_a\kappa^2 I_E\preceq D_b(p)\preceq C_a\kappa^2 I_E,\qquad
        c_a\kappa^2 I\preceq(G_b^*G_b)(p)\preceq C_a\kappa^2 I,\\
   \|(G_0^*G_b)^{-1}(p)\|\le C_a\kappa^{-2},\quad
   \|K_b(p)\|\le C_a\kappa^{-2},\quad
   \|H_b(p)\|\le C_a\kappa^{-1},\quad
                              \|P_b(p)\|\le C_a .                  \tag{11}
 \end{gathered}
\]
\(I_E\) 按该动量横向子空间读取。确实 \(G_b-G_0,\ C_b-C_0\) 的符号均为 \(O_a(m^{-1}d_a)\)。在常值背景，记
\[
      f_b=\left(\sum_{i<j}|I-P_{ij}(U^b)|^2\right)^{1/2}
                   \le C |b|^2,\qquad \mathscr S(U^b)=N f_b^2/2 .
\]
这里 \(f_b\) 每个方向只在一个点计一次。由酉矩阵嵌入的实范数平方，
\[
  \operatorname{Hess}_{y=0}\mathscr S(e^y e^b)
                = C_b^* C_b+R_b,\qquad
             R_b[v,w]=\sum_p
                  \left\langle P_p-I,\partial_y^2 P_p[v,w]\right\rangle .
                                                                    \tag{12}
\]
因每面只用固定数目的边，\(R_b\) 的符号及所有固定阶动量导数均为 \(O(f_b)\)。由 (9) 及 \(d_a/m\ll_a\kappa\) 得 (11)。一次微分在 \(E\) 上为零，因为它平移不变，而 \(E\) 无常值方向。

## 3　核的衰减和误差

对 \(K_b,H_b,P_b\) 分别赋阶 \(s=2,1,0\)。对任一这类核 \(M_b\)，把两端放到同一提升中，以坐标差 \(x\) 满足 \(|x_i|\le l_i/2\)，写 \(u=1+|x|\)。有
\[
 \|M_b(x)\|\le C_a u^{s-4},\qquad
           \|M_b(x)-M_\infty(x)\|\le C_a m^{-1}u^{s-3}.            \tag{13}
\]
\(M_\infty\) 由 \(b=0\) 的相应连续动量符号对普通四维 Brillouin 区积分给出，颜色上取恒等。以 \(K_\infty\) 为例，符号为 \(\kappa^{-2}\mathsf P\)。在 (13) 中若一条局部路径基点已选定，端点再各偏移固定步数，仍可保持同一提升，允许 \(|x_i|\le l_i/2+C\)，只改变常数。

证明在 \(\kappa\ge c_a/(2m)\) 将符号作连续动量函数处理。对任一固定阶动量微分 \(\partial^\gamma\)，有
\[
  \|\partial^\gamma M_b(p)\|\le C_{\gamma,a}\kappa^{-s-|\gamma|},\qquad
  \|\partial^\gamma(M_b-M_0)(p)\|
                        \le C_{\gamma,a}m^{-1}\kappa^{-s-1-|\gamma|}.
\]
为验证这些式子，\(G_0,C_0\) 的零阶符号为 \(O(\kappa)\)，每一次动量微分至多损失一个 \(\kappa^{-1}\)，\(b\) 所致系数变化为 \(O(|b|)\)。投影 \(\mathsf P\) 以同一规则计为零阶。处理 \(D_b\) 时可先在全方向空间将压缩写成
\(\mathsf P(C_b^*C_b+R_b)\mathsf P+\kappa^2(I-\mathsf P)\)，取逆再双侧投影。此矩阵和 \(G_0^*G_b\) 的符号均为 \(O(\kappa^2)\)，与零背景之差为 \(O_a(m^{-1}\kappa)\)，导数依旧每次损失一幂。由 (11)、逆微分和两逆相减公式得到所列界。取 \(d_a\) 时已令 (11) 在这个稍宽的连续动量范围内也成立。

用在 \(\kappa\le c_a/(2m)\) 为零、在 \(\kappa\ge c_a/m\) 为一的光滑截断，依 \(\kappa\asymp h\) 作二进分解，\(c'_a/m\le h\le C\)。每一壳上的 \(s\) 阶符号的连续 Fourier 系数在 \(x\) 处至多
\(C_{D,a} h^{4-s}(1+h|x|)^{-D}\)，由反复分部积分得出。扭曲周期和等于这些系数在全部周期像之和，每个像只乘模一相位。可将该壳的绝对收敛 Fourier 级数代入有限和直接验证。非零周期像总和至多 \(C_{D,a} h^{4-s}(1+h m)^{-D}\)，这里 \(D>4\) 并可任意增大。对全部壳求和，这项总计 \(O_a(m^{s-4})\)。零背景切除的最小频区有同一上端。原点像上差符号多出 \(C/(mh)\)，故求和至多 \(C_a m^{-1}u^{s-3}\)，证明 (13)。联合本征空间的个数固定，零背景乘上各自颜色投影后求和就是完整颜色恒等。

在跨缝的乘积里用 (13) 时，每个实矩阵块的输入输出都在选定提升中计算。若一个局部因子整体移过整周期，其所有颜色变元同时按 \(A_j\) 变换。局部实迹、Lie 括号、内积及所有 \(b_i\) 与之相容。因此下文比较两个局部因子的缩并时可以把它们放在最近的提升副本上，必须对同一因子的全部变量一起移动。

## 4　投影与行估计

由 (13) 的绝对行列和及 Hölder，
\[
 \|P_b\|_{4\to4}\le C_a\ell,\qquad
 \|H_b\|_{4\to\infty}\le C_a\ell^{3/4},\qquad
                       \|H_b\|_{4\to4}\le C_a m .                \tag{14}
\]
例如 \(H_b\) 的每行 \(4/3\) 次幂和至多 \(C\ell\)。设 \(\Lambda=(G_0^*G_0)^{1/2}\) 作用于 \(W\)，则
\[
 \|\Lambda H_b\|_{2\to2}\le C_a,\qquad
       \|\Lambda^{-1}\|_{2\to\infty}\le C_a,\qquad
        \|\Lambda^{-1}\|_{2\to4}\le C_a .                          \tag{15}
\]
第一式由 (11)，第二式由每个颜色上 \(N^{-1}\sum_{p\ne0}\kappa^{-2}\le C_a\)，第三式由 (9)。以下还用
\[
 \frac1N\sum_{p\ne0}\kappa^{-j}
     \le C_a
       \begin{cases}
         1 & 0\le j<4,\\
         \ell & j=4,\\
         m^{j-4} & j>4 .
       \end{cases}                                                 \tag{16}
\]
这里只需有限个固定的 \(j\)，可依其取常数。每个颜色的一壳 \(\kappa\le h\) 在 \(h\gtrsim_a 1/m\) 时至多 \(C_a N h^4\) 个点，故由二进求和即得。

