# 真实前缀后的原场分部

证明 [主稿 (5)](Sequence.md)。以下把所测步平移到原点，\(\varepsilon=\beta^{-1/2}\)，\(R\le\beta^{1/7}\)，\(64R\le N_*\)。\(O_p\) 代表在原 Wilson 积分下的 \(L^p\) 界，对每个固定 \(1\le p<\infty\) 适用。所有条件范数指条件投影在原概率下的范数。常数可依固定横距与矩阶，不依赖周期比。只使用原场和分部，未对任一条件场作小角假定。

## 1　平滑电面的全部固定阶矩

以下加强 [Regulator G4–5](../physical-regulator291/Regulator.md) 到固定高阶矩。取仅在 \(xy\) 方向的实系数 \(a_p\)，支撑在 \([-3R,3R]^4\)，\(|a_p|\le C R^{-4}\)，无需差分条件。坐标树先走 \(x\)。令
\(F_p=\varepsilon^{-1}\Im V_{\partial p}\)，在标定的时空起点读。则
\[
                     \|F(a)\|_p\le C_p R^{-2}.                     \tag{P1}
\]
在本节证明中，面下标和矩阶由上下文区分。

把 \(x\) 当时间，在支撑区前开时间规，完整点规投影留在总圆。相邻两片空间原边为 \(X,Y\)。设 \(S_e(X)\) 为从该片轴点到正横边 \(e\) 起点的坐标路，\(O_e(X)=\operatorname{Ad}S_e(X)\)，\(D_e=\sqrt\beta\Im(Y_eX_e^{-1})\)。在某个时间的权记为 \(c=(c_e)\)，\(u\) 为固定颜色单位向量。令
\[
 h_c(X,Y)=\frac12\sum_e c_e
       u\cdot (O_e(X)+O_e(Y))D_e .
\]
在开规中根点沿时间延伸的框架相同。若面取向相反则改 \(c_e\) 号。所测 \(F(a)\) 的一个实坐标与 \(\sum_j h_{c_j}\) 的 \(L^p\) 差为 \(O_p(\varepsilon\sqrt R)\)，由 A4 的单位宽矩形界及 \(\sum_{j,e}|c_{j,e}|\le C\) 得出。

用 [Twist §1](../physical-tube288/Twist.md) 的未投影一步 \(T\)、两端磁半权和高斯 Gram 特征 \(v_X\)。对 \(v_Xv_Y\) 改权，特征坐标为 \(z=X+Y+\xi/\sqrt\beta\)，其中 \(\xi\) 是标准独立实高斯。取
\[
 l(X,z)=\sqrt\beta\sum_e c_e\,u\cdot O_e(X)
                         \Im((z_e-X_e)X_e^{-1}).
\]
条件于 \(X,Y\)，\(l(X,z)-l(Y,z)\) 的均值为 \(2h_c\)。因此 \(T e^{t h_c}\) 被特征 \(v_Xe^{t l(X,z)/2}\) 与 \(v_Ye^{-t l(Y,z)/2}\) 的交叉核逐点支配。两种同侧核均非负，且逐点至多
\[
 T(X,Y)\exp[C t^2\|c\|_2^2+g_c(X,Y)],\quad
 g_c=C|t|\,\varepsilon\sqrt R\sum_e|c_e|
       \left(\frac\beta R|S_e(X)-S_e(Y)|^2+\beta|X_e-Y_e|^2\right).
                                                               \tag{P2}
\]
确实同侧的条件均值含 \(O_e(X)-O_e(Y)\)，用两项平方控制，噪声方差按不同 \(e\) 相加。\(g_c\) 对同时施于两片的空间点规不变。

为核对同时倾斜的迹费用，先固定一份 \(c\) 和 \(|t|\le R^2\)。由 Twist S5 在整圆上用于每个固定空间路 \(S_e\) 及单边 \(e\)，
\[
 \log E\exp\sum_{j=0}^{N-1}g_c(X_j,Y_j)
                         \le C N |t|\varepsilon\sqrt R\|c\|_1 .   \tag{P3}
\]
这里每条路在每一步读相邻片之差，按原时间键对齐。固定空间路长 \(O(R)\)，无重边，单步测试列在不同时间正交。故各路括号内整圆和的某一固定正参数指数矩至多 \(e^{CN}\)。先对括号两项用 Cauchy，再按 \(|c_e|/\|c\|_1\) 用 Jensen，最后由对数凸性缩小参数即可。确实 \(\|c\|_1\le C/R\)，\(|t|\varepsilon\sqrt R\|c\|_1\le C\varepsilon R^{3/2}=o(1)\)。零权直接略过。

在 Twist S1 的每个内缝放中心 Poisson 平均 \(D_b\)，只在轴点取 \(s=1\)，其余点 Haar，两端取点规投影 \(P\)。把上述特征当作从片空间到高斯空间的算子 \(A\) 和 \(B\)。对两者，由 (P2) 的非负核比较
\[
 \begin{split}
 \|A D_b\|_{2N}^{2N}
 &\le e^{C N t^2\|c\|_2^2}
       \operatorname{Tr}\left((T e^{g_c})^N D_b^{2N}\right)\\
 &\le Z\exp\{C N(t^2\|c\|_2^2+
                         |t|\varepsilon\sqrt R\|c\|_1)+H_b\}.
 \end{split}                                                       \tag{P4}
\]
\(T e^{g_c}\) 指核逐点相乘，\(Z=\operatorname{Tr}(PT^N)\)。首行用同侧 Gram 的 \(N\) 次迹、点规对易和真实卷积的非负性。第二行用 \(D_b^{2N}\) 的群密度上限 \(e^{H_b}\) 改为 Haar，再用 (P3)。\(H_b\) 是 Twist §1 的单个轴点常数。这里对重复的同侧核只取同一份 \(c\)，无需各时位的倾斜相同。

对 \(j\) 步的权用 \(\widetilde c_j=e^{4j/N}c_j\)，\(0\le j<N\) 是从开口起的下标。交叉迹中把缝旋转推到终端 \(P\)，由 Twist S2，\(h_{\widetilde c_j}\) 在独立缝旋转均值后恰为 \(h_{c_j}\)，因为整项只随片上轴点的伴随表示变换，乘子为 \(e^{-4j/N}\)。Jensen 及 \(2N\) 个特征算子的 Schatten Hölder 给
\[
 \log E e^{t\sum_j h_{c_j}}
 \le C+C\sum_j(t^2\|\widetilde c_j\|_2^2+
                        |t|\varepsilon\sqrt R\|\widetilde c_j\|_1).
\]
非零时间至多 \(CR\) 个，每层平方和 \(O(R^{-5})\)、绝对和 \(O(R^{-1})\)。取 \(t=\pm R^2\) 得上端 \(C(1+\varepsilon R^{5/2})\le C'\)。由指数双尾得 (P1)，因为此前的框架差 \(\varepsilon\sqrt R\le R^{-2}\)。

回到 (4)，记 \(r=1+|z|_\infty\) 是格胞到原点的尺度。[Joint A6](../physical-tube288/Joint.md) 的二幂分解对任意固定阶差分成立，\(\rho_1\) 的零和给额外一阶衰减。故
\[
 \begin{split}
 |u_j(e)|&\le C r^{-3-j},\qquad |du_j(p)|\le C r^{-4-j},\\
 |\nabla^m\psi_j|&\le C_m R^{-4-j-m},\quad
             \operatorname{supp}\psi_j\subset\{R-2\le|z|_\infty\le2R+2\}.
 \end{split}                                                       \tag{P5}
\]
取任意固定 \(m\)，差分后的支撑相应放大常数步。由 A4，\(\|V_e-1\|_p\le C_p\varepsilon\sqrt r\)，故 \(\|d\xi-F\|_p\le C_p\varepsilon r\) 逐面成立。于是 (P1) 用于 \(R^{j+m}\nabla^m\psi_j\)，得到
\[
       \|\xi(d^*\nabla^m\psi_j)\|_p
            \le C_p R^{-j-m}(R^{-2}+\varepsilon R)
            \le C_p R^{-2-j-m},\qquad m=0,1,2.                   \tag{P6}
\]
这就给出主稿所用的边界场及其差分。

## 2　一次原边分部的精度

简记 \(b_j=b_{0,j}\)，\(H=H_0\)，\(\mathcal E=\mathcal E_0\)，
\[
 X_j=\xi(d^*\rho_j),\quad X_0=\varepsilon^{-1}\Im A,\quad
 X_1=\varepsilon^{-1}(\Im B+(h'/h)\Im A).
\]
这里的 \(X_j\) 仅在本页表示缩放圈向量。因 \(A,B\) 各只有一根非平凡树外纵键，等式精确。

以下对坐标色 \(\alpha\) 取单位向量 \(e_\alpha\)。原边向量场 \(Z_j^\alpha\) 在 \(g=(z,z')\) 作左乘，系数为
\(u_j(g)\operatorname{Ad}_{T_z^{-1}}e_\alpha\)。
它相对积 Haar 的散度为零，因树路若读 \(g\) 只能在末步逆读，此时成为右乘。支撑不读外部，故
\[
 E[ (\varepsilon^{-1} Z_j^\alpha S) U\mid\mathcal E]
       =E[\varepsilon Z_j^\alpha U\mid\mathcal E].                \tag{P7}
\]
可先乘任意有界外部函数分部。下文用原测度的固定高阶矩估计各项，再按条件投影收缩。

涉及 \(H\) 求导时，把每个位点的 \(\operatorname{Ad}W\) 在 \(|M|<1/2\) 光滑延至收缩，\(|M|\le1/4\) 处为零。由 S1 和 A4，任一所用位置改动的联合概率至多 \(C_L\beta^{-L}\)，任意固定 \(L\) 成立。平滑版有统一的一、二阶单边导数界，计算后恢复原值，任意固定次矩上的误差为任意负幂。求导期间 \(H\) 记作这一平滑版。

写 \(j=0,1\)。有以下展开
\[
 \varepsilon^{-1} Z_j^\alpha S
       =X_j^\alpha-b_j^\alpha+\varepsilon Q_j^\alpha
                    +O_p(\varepsilon^2 R^{5/2-j}),\qquad
            \|Q_j^\alpha\|_p\le C_p R^{3/2-j}.                    \tag{P8}
\]
为便于复查导数，给出 \(Q\) 的具体构造。对一张正面，令 \(t_1,\ldots,t_4\) 为有向读到的四根 \(\xi\)（逆读取负）。取
\[
 q_p=\sum_{l<m}t_l\times t_m,\qquad
 L_{p,g}=\sum_{l\ \text{在插入之前}}t_l .
\]
正读 \(g\) 在它之前插色，逆读在其后插色并取负。以 \(\eta_{p,g}=\pm1\) 表有向符号。则
\[
 Q_j^\alpha=\sum_p (du_j)(p) (q_p)^\alpha
      +2\sum_{p,g\subset\partial p}\eta_{p,g}u_j(g)
                  (d\xi)_p\cdot (L_{p,g}\times e_\alpha).         \tag{P9}
\]
确实，在当前树框架冻结后微分原面，得到 \(F_p\) 与经插入前缀共轭后的颜色之内积，乘有向权。四元数积给
\(F_p=(d\xi)_p+\varepsilon q_p+O_p(\varepsilon^2 r^{3/2})\)，
前缀共轭为 \(e_\alpha+2\varepsilon L_{p,g}\times e_\alpha+O_p(\varepsilon^2r)\)。因 \(1-\Re V=|1-V|^2/2\)，这些估计不需主图截断。又 \(\|(d\xi)_p\|_p\le C_p\)。按 (P5) 在四维壳逐项求和给 (P8) 的余项与 \(Q\) 上界。首项由 \(d^*du_j=d^*\rho_j-d^*\psi_j\) 精确得到。

还需要三条微分事实。

1. 对任一盒内正边 \(g=(z,z')\)，令
\(\lambda_{j,g}=u_j(g)+\langle T_z,u_j\rangle-\langle T_{z'},u_j\rangle\)，
这里树路与边权的配对按有向计数。则
\[
 \varepsilon Z_j^\alpha\xi_g=\lambda_{j,g}e_\alpha+
                        O_p(\varepsilon\sqrt r),\quad
 |\lambda_{j,g}|\le C,\qquad d\lambda_j=du_j .                  \tag{P10}
\]
实际导数是在 \(V_g\) 左右分别乘 \(e_\alpha V_g,V_g e_\alpha\) 的线性组合后取虚部，两个系数分别为 \(u_j(g)+\langle T_z,u_j\rangle,-\langle T_{z'},u_j\rangle\)。这是沿原树词直接求导，所有树段在该树规都为一。沿一条坐标直线的 \(|u_j|\) 和一致有界。若 \(g\) 距原点有固定上界，则余项还可精写为 \(\varepsilon\) 乘 \(\xi_g\) 的确定线性函数再加 \(O_p(\varepsilon^2)\)。

2. 对 \(H\) 有
\[
       Z_j^\alpha H=H D_{j,\alpha}+O_p(\varepsilon R),\qquad
                   |Z_j^\alpha H|+|D_{j,\alpha}|\le C,           \tag{P11}
\]
其中 \(D_{j,\alpha}\) 是确定矩阵，可依 \(R\)。把前缀的每步用**当前** \(T\) 变到树规，求导时这次换框固定。在该规下 \(W_t\) 距一的 \(p\) 范为 \(O_p(\varepsilon)\)，因为轴键为一且两圈是固定路。导数由每根读到的原边插入 \(u_j(g)e_\alpha\)，逆读带负号。整个前缀上 \(\sum |u_j(g)|\le C\)，单边重数有界。把每个未求导因子换为一，误差至多 \(C_p\varepsilon R\) 乘相应插入的绝对权。求导因子用平滑映射在全一的导数，误差至多 \(C_p\varepsilon\) 乘权。回原框架时左端的共同正交矩阵距 \(H\) 的 \(p\) 范为 \(O_p(\varepsilon R)\)。这给出 (P11)，全一处的导数之和即 \(D_{j,\alpha}\)。不需要假设 \(H\) 在原框架接近恒等。

3. 对 \(|z_p|_\infty\le2R+4\) 的每张面，各分量有
\[
          \|E[H_{\ell m}(d\xi)_p^\alpha\mid\mathcal E]\|_q
                                 \le C_q(R^{-2}+\varepsilon R^{3/2}).
                                                                    \tag{P12}
\]
先由 A4 将 \(d\xi\) 换为 \(F\)，费用 \(O_q(\varepsilon R)\)。在该面起点另取树，以该单面为源，在半径 \(\lfloor R/8\rfloor\) 上用 (P8) 的 \(j=0\) 式。只需把该面方向置为局部时间和第一空间方向。此处局部源可沿任意两轴，(P1) 的缝计算只需原周期足够长，不要求该轴为偶。新树根的面用旧树路 \(T_{z_p}\) 搬回，故分部测试系数是 \(H_{\ell m}\) 乘该伴随运输的矩阵元。各原边单导数一致有界，沿新场求导付至多 \(C\|u\|_1\le CR\)。新支撑与 \(\mathcal E\) 不交。于是 (P7)、(P6)、(P8) 给 (P12)。最后的 \(\varepsilon^2 R^{5/2}\) 已被吸收。有限个小 \(R\) 只需调常数。

相同的 (P7)–(P11) 给出
\[
 E[H_{\ell m}P_1(\xi)\mid\mathcal E]=o_{L^q}(1),\qquad
 E[H_{\ell m}P_3(X_0,X_1)\mid\mathcal E]=o_{L^q}(1),              \tag{P13}
\]
其中 \(P_1\) 为任意固定邻域内边的齐次线性式，\(P_3\) 为齐次三次式，系数一致有界。第一式亦可由 (P12) 得到，因为每个 \(\xi_g\) 是其固定树圈的 \(\xi\) 有向和，填面后是 \(d\xi\) 的有限和。第二式对一因子 \(X_j^\alpha\) 用 (P8)、(P7) 分部，其它二次因子用 (P10)。导数落在 \(H\) 时有 \(\varepsilon\)，落在二次式时主项是线性式。未分部余项为 \(O_q(R^{-2}+\varepsilon R^{3/2})=o(1)\)。因此两式都成立。

## 3　消去一阶非中心项

先证
\[
                E[H_{\ell m} X_0^\alpha Q_1^\gamma\mid\mathcal E]
                                           =o_{L^q}(1).            \tag{P14}
\]
对 \(X_0^\alpha\) 用 (P8) 分部。乘 \(Q_1^\gamma\) 的边界、二次、余项之和由 (P6)、(P8) 给
\(O_q(R^{-3/2}+\varepsilon R^2+\varepsilon^2R^3)=o(1)\)。
导数落在 \(H\) 时付 \(O_q(\varepsilon R^{1/2})\)。所余为 \(H_{\ell m}\varepsilon Z_0^\alpha Q_1^\gamma\) 的投影。

在 (P9) 中用 (P10) 将 \(\varepsilon Z_0^\alpha\xi_g\) 换为 \(\lambda_{0,g}e_\alpha\)，将 \(\varepsilon Z_0^\alpha(d\xi)_p\) 换为 \((du_0)(p)e_\alpha\)。每项误差至多 \(C_q\varepsilon r\) 乘 \(|du_1|\) 或 \(|u_1|\)，合计 \(O_q(\varepsilon R)\)。余下三类线性项如下。

* \(q_p\) 的导数至多 \(C|du_1(p)|\) 乘邻边 \(|\xi_g|\) 之和。第 \(r\) 壳的 \(q\) 范上端 \(C_q r^3 r^{-5}\sqrt r\) 可求和。
* 导数落在 \(d\xi\) 上时，每壳至多 \(C_q r^3 r^{-4}r^{-4}\sqrt r\)，也可求和。
* 导数落在 \(L_{p,g}\) 上时，余下 \(d\xi\) 的系数绝对和至多 \(C\log(2R)\)。

前两类先截固定壳，再用 (P13)，最后放开壳。末类用 (P12) 乘对数仍趋零。这证明 (P14)。此处先对零和的面带分部，再对另一条分部，次序使不可直接求和的权只剩对数。

现在把 \(X_0\times X_1\) 写为 \(\sum_{\alpha,\gamma}X_0^\alpha X_1^\gamma(e_\alpha\times e_\gamma)\)。对 \(X_1^\gamma\) 用 (P8) 分部。二次项由 (P14) 只付 \(o_{L^q}(\varepsilon)\)，余项 \(\varepsilon^2 R^{3/2}=o(\varepsilon)\)。导数落在 \(H\) 时，由 (P11)、(P13) 得 \(o_{L^q}(\varepsilon)\)。导数落在 \(X_0^\alpha\) 时，(P10) 的主项正比于 \(\mathbf1_{\alpha=\gamma}\)，被叉积精确消去。次项是固定邻域内的线性式乘 \(\varepsilon\)，投影用 (P13) 得 \(o_{L^q}(\varepsilon)\)。所以
\[
 E[H(X_0\times X_1)\mid\mathcal E]
      =E[H(X_0\times b_1)\mid\mathcal E]+o_{L^q}(\varepsilon).
\]
再对 \(X_0^\alpha\) 用 (P8) 分部。由 (P6)，\(b_1\) 乘 \(Q_0\) 的 \(q\) 范至多 \(C_q R^{-3}R^{3/2}=o(1)\)。导数落在 \(H\) 时同样有 \(b_1\) 的小因子。对 \(b_1\) 求导时，(P10) 的主项仍被叉积消去，余项至多
\[
 C_q\varepsilon\sqrt R\,\|d^*\psi_1\|_1\le C'_q\varepsilon R^{-3/2}.
\]
于是右侧的 \(X_0\) 可以换为 \(b_0\)，只付 \(o_{L^q}(\varepsilon)\)。

最后，真实中点的右因子也须保留。四元数恒等式给
\[
 \beta v_0=(X_0\times X_1)
      \left(\frac{AB+BA}{|AB+BA|}\right)^{-1}.
\]
右乘的单位四元数等于 \(1-\varepsilon(X_0+X_1-(h'/h)X_0)+O_q(\varepsilon^2)\)。在两圈离一固定小邻域外用 A4 的任意高阶尾即可。一次修正为齐次三次式，用 (P13) 又只付 \(o_{L^q}(\varepsilon)\)。这就证明了 (5)。以上每个 \(o(1)\) 对全部允许的 \(R\to\infty\) 和周期一致。若仅求 \(O(1)\)，可从可求和壳及 \((R^{-2}+\varepsilon R^{3/2})\log(2R)\le C\) 直接读出，故也有 (6) 所需的统一粗界。
