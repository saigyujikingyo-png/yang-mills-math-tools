# 电项、快模回返与能级差

采用 [KERNEL (E1)–(E8)](KERNEL.md) 的真实酉电核展开，以及第 72 轮 [SERIES](../spatial-shape72/SERIES.md)、[REDUCE](../spatial-shape72/REDUCE.md)、[SECOND](../spatial-shape72/SECOND.md) 的快慢消元。式中 \(\kappa=u^2\)。以下各系数在有限个慢 Schwartz 函数乘快 Hermite 多项式的共同定义域计算。慢空间上保留同时共轭不变性。快空间用乘回 \(\psi\) 之后的 Lebesgue 表示。

## 1　如何划分电、磁贡献

用同一根切片和同一磁半权，先在局部展开中把 (E2) 换为 \(G_1\)，再恢复全部真实电项。写 \(\delta\) 表两套有限阶**系数**的差，取真实值减平直值。这是对来自电核的项作分类，不假设平直局部核能独立定义一套全局格谱。定义
\[
 \begin{gathered}
 H=-\tfrac12\Delta_x+Q(x),\qquad Q(x)=\tfrac12\sum_{i<j}|[x_i,x_j]|^2,\\
 \Omega=\omega(D_h),\qquad U_h=D_h\omega'(D_h)=\tanh(\Omega/2),\\
 M_0(x)=I_0^*M(\widehat x)I_0
       =\tfrac1{12}\bigoplus_{i=1}^3(\operatorname{ad}x_i)^*
                                                 (\operatorname{ad}x_i),\\
 M_{hh}(w)=P_{E'} M(w)|_{E'},\qquad
 V_e(x)=\tfrac12\operatorname{Tr}_{E'}[U_h M_{hh}(\widehat x)] .
 \end{gathered}                                                       \tag{E9}
\]
\(D_h\) 是非零动量上的零背景磁 Hessian，\(\omega(s)=\operatorname{arcosh}(1+s/2)\)。\(V_e\) 与 [COVARIANT (C16)](../small-coulomb72/COVARIANT.md) 的快电能量相同。\(M(w)\) 对一般边表用 (E4)。

设消去快激发的慢块为
\[
 \mathcal B=I-\kappa H+\kappa^2 F_2+\kappa^3 F_3+\cdots,\qquad
 \mathcal D=-\kappa^{-1}\log\mathcal B
              =H+\kappa D_1+\kappa^2 D_2+\cdots .
\]
在 [REDUCE §1](../spatial-shape72/REDUCE.md) 所用逐阶酉消元下，有
\[
 \boxed{\begin{split}
   \delta F_2&=-V_e,\qquad
   \delta F_3=\tfrac12\operatorname{div}_x(M_0\nabla_x)
                       +\tfrac12\{H,V_e\}+c_F I,\\
   \delta D_1&=V_e,\qquad
   \delta D_2=-\tfrac12\operatorname{div}_x(M_0\nabla_x)-c_F I .
 \end{split}}                                                        \tag{E10}
\]
\(\{A,B\}=AB+BA\)。显式常数 \(c_F\) 见 (E15)。这里 \(D_2\) 是慢块尚未消去其他慢能级时的系数。它在一步负对数中乘 \(\kappa^3\)。真正限制到某个慢能级及相减时还要用第 5 节。

## 2　基态端点对

写 \(B=\Lambda^{-1} e^{-z^*D_h z/4} g_h^{(1)}
 e^{-z^*D_h z/4}\)，其首值为 1，\(\Lambda=e^{-\operatorname{Tr}\Omega/2}\)，\(\psi\) 是归一正首态。快首态投影为 \(P\)。令 \(\mathbf E\) 按快端点对
\(\psi(z)B(z,z')\psi(z')\,dz\,dz'\) 和独立标准 \(\xi\) 取期望。由 Mehler 公式，
\[
  d_z\sim N(0,\,I-U_h),\qquad
  \bar z\sim N\!\left(0,\tfrac12(e^\Omega-I)^{-1}\right),
         \qquad d_z,\ \bar z,\ \xi\text{ 相互独立}.                 \tag{E11}
\]
确实每个快方向的端点精度矩阵是
\(\left(\begin{smallmatrix}e^\omega&-1\\-1&e^\omega\end{smallmatrix}\right)\)，和、差正交对角化即得。写 \(v=I_0\xi+d_z\)，因而
\[
    \mathbf E{\cal H}(A,v)=-\tfrac12\mathbf E
                       \operatorname{Tr}_{E'}(U_h A_{hh})
\]
对任意常矩阵 \(A\) 成立，也可用于只依赖 \(\bar z\) 的矩阵。

设 \(\mathcal T_j\) 是 \(\Lambda^{-1}T_\beta\) 按 \(u^j\) 的系数。在 0 至 3 阶没有电差。第 4 阶只需将 \(e_4\) 按标准 \(\xi\) 积分，因 \(M(X)\) 的快慢分块严格分开，慢 Hermite 的均值为零。于是 \(\delta\mathcal T_4\) 是下列快核及慢坐标乘法，
\[
             B(z,z')\,{\cal H}(M_{hh}(\widehat x),d_z).
                                                                    \tag{E12}
\]
因此 \(P\delta\mathcal T_4P=-V_e\)。到第 6 阶，快块消元中还要保留 (E12) 的非对角输出。

为说明阶数，原磁作用两端除去参考的快二次权后，两个半权的乘积为
\(1+u^2 m_2+O(u^3)\)，其中
\[
 m_2=-Q(x)-\tfrac14[z^*H_1(x)z+(z')^* H_1(x) z'] .
\]
\(H_1\) 是原高模磁 Hessian 对常值背景的一阶项，见 [COVARIANT (C19)、(C23)](../small-coulomb72/COVARIANT.md)。这里格平移使任一常值背景对快变量的一阶导数为零。将 \(x'=x+u\xi\) 代入，变动 \(m_2\) 只从 \(u^3\) 开始。六阶电差压到快首态后，对慢函数 \(f\) 正好是
\[
 P\delta\mathcal T_6P f
  =\mathbf E\left[
    (e_6+e_4 m_2) f+
          e_5\,\xi\cdot\nabla f+\tfrac12 e_4\,\xi^*\nabla^2 f\,\xi
                      \right].                                     \tag{E13}
\]
这含 \(e_5\) 与慢平移的一次交叉。式子按固定 \(x\) 作微分，所有 \(\mathbf E\) 只对快变量和位移积分。

为验证这些矩计算用于**真实**系数，先取任意固定格。将 \(x,z,x',z'\) 截于 (E3) 的窗口，按 [SERIES §3](../spatial-shape72/SERIES.md) 用原范数和测试族任意高矩去掉输入、输出截尾。对保留的矩阵元，(E3) 的余项乘两份 Schwartz 测试及快多项式乘 \(\psi\) 后绝对积分为 \(O_L(u^7)\)。这里可直接用 \(\Lambda^{-1}<\infty\)、磁半权至多 1、增宽 Gaussian 的固定次矩。其余有限项按 (6) 的磁展开和慢 Taylor 逐项积分。由于系数在固定格唯一，这就识别了该格的电差。对 \(L=\beta^{o(1)}\) 的系数沿用逐格恒等式，真实余项由 SERIES 的统一估计处理，不能把刚用的固定格 \(\Lambda^{-1}\) 当成一致常数。

## 3　逐项积分与纯标量

在 (E13) 及以下计算中，用格的三个方向同时反射，记其在 \(E'\) 上的作用为 \(\mathcal I\)。这将三个常值背景同时反号。由 [COVARIANT §3](../small-coulomb72/COVARIANT.md)，\(B,P,U_h\) 保持不变，\(M(\widehat x)\) 在这种变换下为偶，\(N(\widehat x)\) 和 \(H_1(x)\) 为奇。因此 \(e_6\) 的 \(N(X)\) 项均值为零，\(e_4 m_2\) 中关于 \(H_1\) 的立方交叉也为零。此处慢位移可同时取 \(\xi\mapsto-\xi\)，保持整个参考概率。故
\(\mathbf E(e_4m_2)=Q V_e\)。

令
\(h(x,\xi)=\tfrac12(\xi^* M_0(x)\xi-\operatorname{Tr}M_0(x))\)。
先对快端点取期望，常值背景的 \(e_4\) 变成 \(h(x,\xi)-V_e(x)\)。\(e_5\) 中含 \(\bar z\) 的一次项因 (E11) 均值为零，余项成为
\(\frac12\xi\cdot\nabla_x(h(x,\xi)-V_e(x))\)。
利用 Gaussian 二、四阶矩，
\(\mathbf E_\xi h=0,\ \mathbf E_\xi(\xi_i\xi_j h)=(M_0)_{ij}\)，得到
\[
 \begin{split}
 \mathbf E\!\left[e_5\,\xi\cdot\nabla f+
          \tfrac12e_4\,\xi^*\nabla^2 f\,\xi\right]
       &=\tfrac12\operatorname{div}(M_0\nabla f)
           -\tfrac12\nabla V_e\cdot\nabla f-\tfrac12 V_e\Delta f,\\
 \mathbf E e_6
       &=\tfrac18\operatorname{divdiv}M_0-\tfrac18\Delta V_e
           + V\,\mathbf E\left[
                C_0(v)-\tfrac12\operatorname{Tr}_{E'}
                                     (U_h M_{hh}(\bar z))\right].
 \end{split}                                                        \tag{E14}
\]
这里 \(\operatorname{divdiv}M_0=\sum_{ij}\partial_i\partial_j(M_0)_{ij}\)，指标是 \(3d\) 个实坐标。对第二行，把 \(Y=\widehat \xi/2+\sqrt V\,\bar z\) 代入 \(M(Y)\)。交叉含一份独立中心 \(\bar z\)，其余两项中，前者按
\(\frac18\sum_{ij}\xi_i\xi_j\partial_i\partial_j(h(x,\xi)-V_e(x))\)
取平均，后者直接用 (E11)。这一分解不假设一般的 \(M(\bar z)\) 只作用在快块上，慢块的协方差等于一才使它消失。

将 \(Q V_e\) 与 (E14) 相加。由于
\[
 \tfrac12\{H,V_e\}f
  = Q V_e f-\tfrac12 V_e\Delta f-\tfrac12\nabla V_e\cdot\nabla f
                                      -\tfrac14(\Delta V_e)f ,
\]
得到 (E10) 中 \(\delta F_3\) 的表达式，暂以 \(P\delta\mathcal T_6P\) 代左侧。其中
\[
 \boxed{\quad
 c_F=\tfrac18\big(\operatorname{divdiv} M_0+\Delta V_e\big)
          + V\,\mathbf E\left[C_0(v)
                 -\tfrac12\operatorname{Tr}_{E'}(U_h M_{hh}(\bar z))\right].
 \quad}                                                             \tag{E15}
\]
\(c_F\) 确为标量，因为 \(M_0,V_e\) 都是齐二次。对每个方向，\(\operatorname{div} M_0=-c_{\rm ad} x_i/12\)，由 (E9) 对正交基 \(e_b\) 写
\(\sum_b\langle[x_i,e_b],[e_b,e_c]\rangle=-c_{\rm ad}\langle x_i,e_c\rangle\)。
故 \(\operatorname{divdiv}M_0=-3d c_{\rm ad}/12\)。在 (E15) 的末项，快位移的协方差为 \(I-U_h\)，不能直接把整个 \(C_0\) 用无磁 Markov 行积分替换。

## 4　快回返、形式对数与角向算子

令 \(\mathscr R=(I-P)(1-B)^{-1}(I-P)\)，只在补空间取逆。由 [REDUCE §1](../spatial-shape72/REDUCE.md) 的逐阶酉消元，\(\delta F_2=P\delta\mathcal T_4P\)，而
\[
 \delta F_3=P\delta\mathcal T_6P+
    P\big(\delta\mathcal T_4\mathscr R\mathcal T_2
            +\mathcal T_2\mathscr R\delta\mathcal T_4\big)P .         \tag{E16}
\]
确实 \(S_2=\mathscr R\mathcal T_2P-P\mathcal T_2\mathscr R\) 与电差无关。第一次共轭至六阶的改变为
\(\delta\mathcal T_6+[\delta\mathcal T_4,S_2]\)。
第三阶的消元只见未改变的 \(\mathcal T_3\)。第四阶生成元虽会改变，但与已对角的二阶块作交换子后，\(P,P\) 块为零。第五、六阶生成元分别只遇到零一次项及对角的 \(B\)。这证明 (E16)。特别是原来的 \(\mathcal T_3\mathscr R\mathcal T_3\) 不属于电差。

由 [SECOND (14)](../spatial-shape72/SECOND.md)，\(\mathcal T_2=-H B+B_1(x)\)。第一项不连接 \(P\) 和其正交补。第二项在 \(\mathcal I\) 下为奇，(E12) 为偶，\(\mathscr R\) 与 \(\mathcal I\) 对易。故 (E16) 的两个快回返交叉分别为零。对数的非交换乘法给
\[
     D_1=\tfrac12 H^2-F_2,\qquad
     D_2=-F_3-\tfrac12\{H,F_2\}+\tfrac13 H^3 .
\]
代入即证 (E10)。特别地 \(V_e\Delta f\) 及 \(\nabla V_e\cdot\nabla f\) 在对数中同时消去。

定义
\[
 {\cal L}_{i,b}=\langle[e_b,x_i],\nabla_i\rangle,\qquad
 {\cal A}_{\rm ang}=-\tfrac12\operatorname{div}(M_0\nabla).
\]
由 (E9) 及反对称生成元的零散度，
\[
 \boxed{\quad
 \langle f,{\cal A}_{\rm ang} f\rangle
        =\tfrac1{24}\sum_{i,b}\|{\cal L}_{i,b} f\|^2
        =\tfrac1{24}\sum_i\|[x_i,\nabla_i] f\|^2 .
 \quad}                                                             \tag{E17}
\]
这是电差在 \(D_2\) 中唯一非标量的局部算子。每个同时共轭不变 \(f\) 满足 \(\sum_i{\cal L}_{i,b}f=0\)，但三项不必分别为零。例如 \(f=\langle x_1,x_2\rangle e^{-|x|^2}\) 给出两份相反的非零导数。由此约束把平方和写成跨轴配对时，所得交叉只是 (E17) 的另一种表达。

## 5　从慢块到真正能级

设 \(E_*\) 是 \(H\) 的一个固定能级，\(\Pi\) 为整个慢能级的投影，\(R_*=(1-\Pi)(H-E_*)^{-1}(1-\Pi)\) 在补空间定义。写 \(V_L=D_1=V_m+V_e\)，其中 \(V_L\) 为 [SECOND (16)](../spatial-shape72/SECOND.md) 的完整形状二次项。按 [REDUCE (11)–(12)](../spatial-shape72/REDUCE.md)，在一步负对数的 \(\kappa^3\) 次矩阵中要计入
\(\Pi(D_2-V_L R_* V_L)\Pi\)。
因而，若与最初的平直电核分类比较，该矩阵的电差精确是
\[
 \boxed{\quad
 \Pi\big[{\cal A}_{\rm ang}-c_F I
        -V_e R_* V_m-V_m R_* V_e-V_e R_* V_e\big]\Pi .
 \quad}                                                             \tag{E18}
\]
若已经按完整 \(V_L R_* V_L\) 计入慢回返，就只再加
\(\Pi({\cal A}_{\rm ang}-c_F I)\Pi\)。
不同能级相减时常数 \(-c_F\) 消失。对简单慢能级，用归一慢本征函数取上述矩阵元。固定格有重谱时，先在 \(\Pi\) 上按完整的 \(\Pi V_L\Pi\) 分簇，再把**全部**三阶矩阵压入相应子簇后取本征值。这里的电差是系数矩阵的加法分解，不能把两套不同矩阵各自排序后的本征值逐项相加。
