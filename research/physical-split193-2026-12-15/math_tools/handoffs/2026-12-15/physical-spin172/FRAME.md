# 稀疏壁上的点规与盒内散度坐标

2026-12-17，爱因斯坦路 ES1–16。两份原场记为 \(X_0=(U_1,U_2)\)，\(\mu=\rho^{\otimes 2}\)，保留 \(X\) 表示 [原历史](../physical-stride168/INPUT.md) 的热秩。\(V=L^4,\ 8\mid L,\ \beta\to\infty,\ \beta=O(\log L)\)。给定点规 \(g=(a,b)\)，用 \(X_0^g=(a\cdot U_1,b\cdot U_2)\)，其中 \((a\cdot U)_{xy}=a_xU_{xy}a_y^{-1}\)。点规用积概率 Haar，球面一律取单位四元数。以下辅助选规只用于积分。

取空间半周期 \(\iota x=x+(L/2)\hat 1\)，在商格 \(\Lambda\)（边长 \(L/2,L,L,L\)）上，每个对象代表两处、两份共四个原对象。正边与对面正边方向相同。用
\[
 r=\lceil\beta^{1/80}\rceil,\quad d=\lceil\beta^{1/160}\rceil,\quad
 \epsilon=\beta^{-1/80},\quad K=\beta^{1/800},\quad p=27/20,
 \qquad D_0=\beta^{-1/200}L^3 .                                   \tag{ES1}
\]
\(r\) 是小盒的边长量级，\(d\) 是切换的格宽。\(K\) 只在估计中表示容许损失。

## 1　原场所需的唯一标架输入

每份单独要求
\[
 \Pr_\rho\left\{\min_{h}\sum_e(1+\beta|(h\cdot U)_e-1|^2)^{3/2}
                                         \le C V\right\}=1-o(1). \tag{ES2}
\]
这里是到**恒等场**的距离。[BT31–36](../physical-bath171/AREA.md) 已提供这个版本的证明。具体说，接受的单盒代表及中心边用 BT31–33，条件高斯点协方差上界和算子范数平方 \(C\beta\) 给三次矩超额趋零。中心面平方平均 \(O((1+\log\beta)^C\beta^{-3})\) 再按 BT34 在 \(\asymp\sqrt\beta\) 的帽上树规，得 BT35 中单独一份的估计。高斯拼接 [RT52](../physical-return171/CUT.md) 取第二组帽标架全为一，第二份场也恒为一。对 \(Z_x/|Z_x|\) 的差用 \(E|Z_x|^{-3}<\infty\) 和 BT36，得到 \(\sum_e\beta^{3/2}|g_x-U_e g_y|^3\le CV\) 的一次实现。取 \(h_x=g_x^{-1}\) 得 ES2。也可按 [A5 及其后](../physical-return171/AREA-AUDIT.md) 在各四开工作盒内依此拼接，盒间边只占 \(O(\beta^{-3})\)。使用的上游是 [DA §8.3、DA8、33–38](../physical-audit149/README.md) 的无源四开工作盒估计。单知两份场间的 BT24 不直接给 ES2。

在商格各轴取长度在 \([r,2r]\) 内的整段划分，随机均匀平移整张网一次，再提升到原格。令 \(W\) 为至少有一个坐标落在分点的顶点，\(E_W\) 为两端都在 \(W\) 的正边。每个小盒取闭盒，包含壁。每根非壁边恰有一个所属盒，壁边也选一个含它的盒作归属，选择与 \(\iota\) 对易。记 \(C\) 为商格的一只小盒，使用其两个开提升而非把两个提升的边界识别。下文求盒内和时，除非另说，包括两处两份和全部闭盒边。

先只选壁上的两份点规，密度
\[
 \kappa_{X_0}(g_W)=\frac{\exp[-H_W(X_0,g_W)]}{Z_W(X_0)},\qquad
 H_W=\sum_{e\in E_W,\ j=1,2}(1+\beta|(X_0^g)_{j,e}-1|^2)^{3/2}.     \tag{ES3}
\]
它只读壁边。对任意 \(B\subset W\)，只改 \(B\) 上规值，指数一阶变化每点至多 \(C\beta^{3/2}\)。半径 \(c\beta^{-3/2}\) 的球给
\[
 \sup \kappa_{X_0}(g_B\mid g_{W\setminus B})
                       \le (C\beta^9)^{|B|}                         \tag{ES4}
\]
（每点两份）。固定任意有限阶，关于原场的导数由 \({\rm poly}(V,\beta)\kappa_{X_0}\) 控制，分母求导是同一概率律上的平均。

令 \(g_*\) 为 ES2 的两份试验，只用于证明存在上端。可用可数稠密网第一个满足放宽一倍上端的点保证可测。每根边在 \(E_W\) 的概率至多 \(C/r\)，故除 \(o(1)+O(K^{-1})\) 外，
\[
 H_W(X_0,g_*)+H_W(X_0,g_W)\le C K V/r .                            \tag{ES5}
\]
第一项由 Markov。给第一项的好事件，在试验每点的 \(1/\sqrt\beta\) 帽内，第二项的指数上端仍为 \(CKV/r\)。对上尾分子留半指数，每份只留壁图一棵生成树，逐叶积分至多 \((C\beta^{-3/2})^{|W|-1}\)。壁图因异轴整壁相交而连通，且 \(|W|\asymp V/r\)。与帽的体积相除，阈值扩大固定倍后条件尾至多 \(e^{-cKV/r}\)。

## 2　固定壁下的真正坐标

先在一只提升盒的一份内工作。沿 [EF1–7](../physical-fibre171/CHART.md)，\(D(C)\) 收至少一端为严格内点的边，\(\partial\) 是对壁上为零的点量取末减首，\(\delta=\partial^*\)，\(\Delta=\delta\partial\)，三色逐分量。下文 \(N_I\) 指严格内点数。\(Z_e=\log(X_0^g)_e\) 是小角主值，只在 \(D(C)\) 上取散度。沿严格内点左规变的导数记为 \(B(Z)\)，令
\[
       M(Z)=-\delta B(Z),\qquad u=\delta Z .
\]
\(M\) 在 \(u\ne0\) 时无需对称。存在固定 \(c_0>0\)，在 \(\|Z\|_4<c_0\) 时
\[
 \begin{split}
 \|\Delta^{-1/2}(M-\Delta)\Delta^{-1/2}\|&\le C\|Z\|_4<1/2,\\
 \det M>0,\qquad
 |\log\det M(Z)-\log\det M(Y)|&\le C\sum_{e\in D(C)}|Z_e-Y_e|
                    \quad(\|Y\|_4<c_0).
 \end{split}\tag{ES6}
\]
确实 \((B(Z)f)_e=-(\partial f)_e+O(|Z_e|)(|f_x|+|f_y|)\) 中余项为范数界，用 \(\|f\|_4\le C\|\partial f\|_2\) 即得首式。\((\Delta^{-1})_{xx}\le C\) 也由此不等式给出，故 \(M^{-1}\) 每一项有绝对上端。沿线段求 \(\log\det\) 导数时每边只影响两端块，得次式。

在这同一小域内，给壁规后，**\(g_I\mapsto u\) 单射**。设两组小对数 \(Z,Y\) 满足 \(\delta Z=\delta Y\)，以严格内点规 \(h\) 相连。由 EF5
\[
 h_y-h_x= Z_e-Y_e+(h_x-1)Z_e-Y_e(h_y-1)+R_e,\qquad
 |R_e|\le C(|Z_e|+|Y_e|)|h_y-h_x|.
\]
取与 \(\partial(h-1)\) 的实四元数内积求和，首项因散度相同消去，另两项以 \(\|h-1\|_4\le C\|\partial h\|_2\) 吸收，故 \(h=1\)。

若已有同壁的小代表 \(Z^0\)，则
\[
 \|Z^0\|_2+\|\Delta^{-1/2}u\|_2\le c_1
 \quad\Longrightarrow\quad
 \exists\, Z:\quad\delta Z=u,\qquad
 \|Z\|_2\le C(\|Z^0\|_2+\|\Delta^{-1/2}u\|_2).                    \tag{ES7}
\]
从 \(\delta Z^0\) 沿直线到 \(u\)，以 \(-M^{-1}(u-\delta Z^0)\) 为规速度。ES6 和上式 \(B\) 的估计给 \(\|\dot Z\|_2\le C\|\Delta^{-1/2}(u-\delta Z^0)\|_2\)。又 \(\|\Delta^{-1/2}\delta\|\le1\)。取 \(c_1\) 充分小，沿途 \(\|Z\|_4\le\|Z\|_2<c_0/2\)，在紧群上延拓到底。此步不需先作 Coulomb 解。

## 3　不引入未知归一常数

把四个块（两处、两份）的上述矩阵作直和，沿用 \(M,\Delta,u,N_I\) 表示合并量，点数为四块之和。\(Z_C\) 在范数中还收本闭盒的所有壁边。令 \(\zeta\) 为非负光滑截断，在 \([0,1/4]\) 为一，在 \([1,\infty)\) 为零，至多一。定义相对于严格内点归一 Haar 的两条密度
\[
 \begin{split}
 q_C^1(X_0,g)&=\zeta(\|Z_C\|_2^2/\epsilon^2)\,
  h_0^{-N_I}\det M(Z)\left(\frac{\beta}{2\pi}\right)^{3N_I/2}
                        e^{-\beta\|u\|_2^2/2},\qquad h_0=(2\pi^2)^{-1},\\
 q_C^0(X_0,g)&=1-\int q_C^1(X_0,g)\,dg_{I(C)} .
 \end{split}\tag{ES8}
\]
第一行在小域外延零，第二行常数密度对应独立 Haar。每个闭盒给一个二值分支 \(l_C\)。用 \(q_C^{l_C}dg_{I(C)}\) 对分支求和并积分。由于在任一规值附近的左增量 Haar 密度在零为 \(h_0\)，ES6–7 的单射和坐标雅可比给 \(0\le\int q_C^1\le1\)。故 ES8 是精确概率拆分。各盒给壁后独立，真实 \(X_0\) 的边缘完全保留。两行及每个预定有限阶导数都有 \(\exp[C_j r^4\log\beta]\) 的粗上端，由局部矩阵行界、截断及 ES6 即得。沿第二行可直接在紧群积分中求导。没有用 \(q_C^0\) 的对数导数。

等价的取样是每盒先取独立
\[
       u\sim N(0,\beta^{-1}I_{3N_I}),\qquad
                    A_C=\beta\|\Delta^{-1/2}u\|_2^2 .
\]
若存在支持域内的逆，用 \(\zeta\) 接受，接受取第一分支。余下质量取第零分支，重新取该盒的内点 Haar。\(\operatorname{tr}\Delta^{-1}\le Cr^4\) 给
\[
                      E A_C^{3/2}\le C r^6                        \tag{ES9}
\]
（对特征值归一作 Jensen）。这是辅助坐标的高斯，原 Wilson 边没有作高斯替代。

## 4　壁规延到内点的二次价

以 \(v_e^*=|(X_0^{g_*})_e-1|\)，\(v_e=|(X_0^g)_e-1|\) 记弦长，定义
\[
 T_C=\sum_{e\in C}\beta(v_e^*)^2+
             r\sum_{e\in C\cap E_W}\beta[(v_e^*)^2+v_e^2].
                                                                        \tag{ES10}
\]
若 \(T_C\le c\beta\epsilon^2\)，则存在同壁规代表 \(Z^0\) 满足
\[
                          \beta\|Z_C^0\|_2^2\le C T_C .            \tag{ES11}
\]
证明逐提升逐份进行。相对壁规 \(h=g g_*^{-1}\) 在每条壁边上有 \(|h_x-h_y|\le v_e^*+v_e\)。壁上两点可用 \(Cr\) 步相连，故振幅 \(\le C\sqrt{T_C/\beta}\)。先在 \(\mathbb R^4\) 把 \(h\) 延到盒内，满足
\[
 \sum_{e\subset C}|h_x-h_y|^2
                     \le Cr\sum_{e\subset\partial C}|h_x-h_y|^2 . \tag{ES12}
\]
这里和下一段 \(\partial C\) 表示几何壁。具体在各轴归一到 \([-1,1]\)，取最大半径 \(s\)。在 \(s\ge1/2\) 用径向投影到壁，按各轴原格取最近格点。将投影值减壁平均后乘 \((2s-1)_+\)，再加回壁平均。内半盒取平均。相邻投影可在壁上 \(O(1)\) 步连接，每个投影点被使用 \(O(r)\) 次，因每一轴作为取极大轴时给定该轴坐标，其余坐标至多有固定多个取整可能。于是两项上端为 \(Cr\sum_{\partial C}|\partial h|^2\) 和 \(Cr^{-1}\sum_{\partial C}|h-\bar h|^2\)。后一项用壁 Poincaré，常数 \(Cr^2\)。逐三维面按坐标串分解即得面内方差界。相交两面的均值分别与交面均值比较，沿垂直交面的轴逐串 Cauchy，差平方至多 \(Cr^{-1}\) 乘该面所有边的差平方和。八个面用有限条这样的邻接即可。延拓值全在原壁值的凸包内，逐点归一到单位球只改固定常数，证 ES12。将它作用于试验场，利用弦长三角和小角弦弧等价得 ES11。

由 ES7、ES11 及接受规则，取 \(c>0\) 充分小，在刚才的取样中
\[
 \begin{split}
 l_C=0&\quad\Longrightarrow\quad T_C+A_C\ge c\beta\epsilon^2 ,\\
 l_C=1&\quad\Longrightarrow\quad \beta\|Z_C\|_2^2\le C(T_C+A_C).
 \end{split}                                                       \tag{ES13}
\]
确实 \(T_C+A_C<c\beta\epsilon^2\) 就有唯一小逆且截断为一。超过阈值时，第二式直接用第一分支的支持。

## 5　供选刀的总量

在商格各点定义光滑权（固定网格及分支）
\[
 w_x=1+\sum_{\text{起点距 }x\le 4}\beta v_e^2
      +\beta d^2\sum_{\operatorname{dist}(C,x)\le4}{\bf1}_{l_C=0}.
 \qquad \bar w_C=|C|^{-1}\sum_{x\in C}w_x .                       \tag{ES14}
\]
距离用最大格距，第一和包括两处两份。\(|C|\asymp r^4\) 用商格点数。则
\[
    \Pr\left\{\sum_C |C|\bar w_C^{p}\le C K V\right\}=1-o(1).      \tag{ES15}
\]
由 Hölder，每盒第一项 \((\sum\beta(v_e^*)^2)^{3/2}\) 至多 \(Cr^2\) 乘三次和。壁项因边数 \(O(r^3)\) 且有前因子 \(r\)，同样计算给 \(Cr^3\) 乘壁三次和。用 ES2、5、9 及一次 Markov，除 \(o(1)\) 外，
\[
             \sum_C (T_C+A_C+r^4)^{3/2}\le C r^2 K V.
\]
第一个分支的贡献由 ES13 和有界邻接给 ES15。第零分支及其邻盒粗收 \(C\beta d^2\)，对 ES15 的贡献至多
\[
 C(\beta d^2)^p r^4 (\beta\epsilon^2)^{-3/2} r^2 K V
        \le C K V\,\beta^{-33/1600}.                               \tag{ES16}
\]
指数由 \(p(1+2/160)+6/80+3/80-3/2=-33/1600\) 给出。这里三次矩只用于盒均值，未要求单根高矩在选规后保持。ES15 取光滑截断，阈值扩大一倍，其任意预定有限阶导数为 \({\rm poly}(V,\beta)\)。证明用的 \(g_*,u\) 均不出现在截断里。

下一页见 [正负切换与总作用](SPIN.md)。
