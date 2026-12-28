# 四维原 Wilson 场的伴随协变拉普拉斯在过渡尺度上的谱

本卷主结果。采用 [CROSS](CROSS.md) 的原场及群。
\(\beta\to\infty\)，\(\epsilon=\beta^{-1/2}\)。
\(\epsilon\) **不是**十月构造的物理格距 \(a\)。
取任意固定开轴矩形 \(\mathcal O\subset\mathbb R^4\)，只要其各边正且有限，
在 \(\Lambda_\beta=\{x\in\mathbb Z^4:\epsilon x\in\mathcal O\}\)
取零外延。原 Wilson 圆的各周期为偶数且除以 \(\sqrt\beta\) 后趋无穷。
所有矩阵仍由原 Wilson 变量计算，零外延只作用于被测向量。
\(R\) 为任一固定光滑正交表示，可有不动子空间。
取李基与 [WEYL](../../2026-12-13/physical-orbit98/WEYL.md) 相同，记
\[
 C_R=-\sum_j dR(e_j)^2,\qquad
 g_4=\int_{[-\pi,\pi]^4}{dp\over (2\pi)^4\lambda(p)},\qquad
 \lambda(p)=\sum_{i=1}^4(2-2\cos p_i).
\]
\(H_U\) 取使用这个表示的协变格拉普拉斯。

**定理。** 按重数和升序，对任一固定 \(j\ge1\)，
\[
 \boxed{\qquad
      \lambda_j(\beta H_U|_{\Lambda_\beta})
          \ \longrightarrow\ 
      \lambda_j(-\Delta_{\mathcal O}^{\rm Dir} I+3g_4 C_R)
                    \qquad\text{依概率}. \qquad}                  \tag{20}
\]
更强的有界热时间核结论见[核极限](KERNEL.md)。
对基本 \(SU(2)\) 的伴随矩阵，势为 \(24g_4 I_3\)。
对 \(U(1)^3\) 的真实伴随矩阵，势逐场严格为零。
对于带非零电荷的圆群字符这项为正，不能因而把它也看作伴随探针。
证明采用[固定模板的曲率极限](../../2026-12-12/variance69/CASIMIR.md)
以及本卷 (9)–(18)。没有沿未钉四维场的全部格点选定光滑规范。

## 1　记号及证明中的极限次序

在 \(\epsilon\) 网格上使用测度 \(\epsilon^4\) 乘计数。
记
\[
 \tau_i v(x)=R(U_{x,i})v(x+i),\quad d_i=\tau_i-I,\quad
 d=(d_i),\quad (Dv)_{ij}=d_i v_j-d_j v_i\ (i<j),\qquad H=d^*d .
\]
\(H\) 在零形式、一形式和二形式上都按单个系数作用。
此页算子以格步计，只有显式写出的 \(\epsilon^{-1}\) 才作尺度变换。
取
\[
 P=I-H/16,\qquad G_n=\tfrac1{16}\sum_{k=0}^{n-1}P^k,\qquad
                     H G_n=1-P^n .
\]
局部计算在包含 \(\overline{\mathcal O}\) 且留有正宽余量的更大方盒内进行，
\(P,G_n\) 可在原周期格上取。所有测试先把 \(n\) 或下文的路径长固定后取
\(\beta\to\infty\)，再令这些固定数增长。最后可取任意充分慢的对角列，
不使用 \(n\) 与物理时距之间未经证明的一致误差。

## 2　矩阵标架及其离散低频

取 [FRAME §2](FRAME.md) 的二进盒，边长 \(H_{\rm box}\asymp\sqrt\beta\)，
包含计算区域及其固定宽的余量。放大系数允许依赖 \(\mathcal O\)。
用 \(m_0=\lceil(1+\log(2+\beta))^4\rceil\)
替代 (14) 的二次对数。该证明对任意**固定**对数幂成立，
所用辅助支持及全部误差都只按 \(m_0\) 的多项式计。
(14) 对任意两边不超过 \(m_0\) 的矩形给
\(C(a+b)/\beta\)，证明中 (16) 改为按各边长度相加，
其余误差仍是 \(o(1)/\beta\)。

记所得收缩矩阵标架为 \(F_\beta\)，直达折线矩阵为 \(R_x\)，
\(v=\epsilon^{-1}dF_\beta\)。
对内区各点和边一致有
\[
 \begin{split}
   \sup_x E\|F_\beta(x)-R_x\|^2 &=o(1),\qquad \sup_e E|v_e|^2\le C,\\
   \limsup_{\beta\to\infty}\sup_x
       \Big(E\Big|m^{-1}\sum_{k=0}^{m-1}\tau_i^k v_i(x)\Big|^2\Big)^{1/2}
      &\le C(1+\log m)/\sqrt m\qquad(m=2^j\text{ 固定}).            \tag{21}
 \end{split}
\]
而且 \(|v|^2\) 在阶数固定的任一局部平移下统一可积。
下面给细节。

在从 \(h\) 到根合并直达路径时，所有长度均为 \(h\) 的整数倍，
最多交换固定次数。由 (17)，每层的 \(L^2\) 误差至多
\(C\epsilon\sqrt{h H_{\rm box}/\min(h,M)}\)，其中 \(M\) 为不超过 \(m_0\)
的最大二幂。求和得
\(C\epsilon(\sqrt{H_{\rm box}}\log(2M)+H_{\rm box}/\sqrt M)=o(1)\)。
(18) 给第二项。更一般地其递推给任意固定二幂 \(q\)
\[
           \limsup_\beta b_q/(\epsilon q)\le C/\sqrt q.
\]
现在比较相隔 \(m\) 的任意两点，对每层 \(h<m\) 将两端父点按平移 \(m\) 耦合。
两个短路径与两段长 \(m\) 的直线之间只需交换固定个矩形，边长至多 \(2m\)，
故每层均方根误差至多 \(C\epsilon\sqrt m\)，取极限时 \(m\) 已固定。
一直上溯到两个 \(m\) 网格点，再用 \(b_m\)。
左侧和恰为两点之差沿直线搬回后除以 \(m\epsilon\)，得 (21)。

为证统一可积，用 [FRAME §2](FRAME.md) 的**邻边**递推一直展开到固定
\(q\) 网格。到该处两端仍相异的父点权恰为 \(1/q\)，故最后误差的
\(L^2\) 范数上极限至多 \(C/\sqrt q\)（已除 \(\epsilon\)）。
此前各项由固定多根短面弦距除以 \(\epsilon\) 控制，
在任一固定 \(L^p\) 中一致有界，允许常数依赖 \(q\)。
先取大 \(q\)，再取尾阈值，给结论。

对 \(v\) 还有强一些的低频消失：
\[
      \lim_{n\to\infty}\limsup_{\beta\to\infty}
         \sup_{x} E|(P^n v)(x)|^2 =0 .                              \tag{22}
\]
先把 \(v_i\) 换成 (21) 的均值。\(P\) 是以惰性步权重搬运的凸平均，
这份贡献由 (21) 控。比较 \(P^n\tau_i^k v_i\) 和 \(P^n v_i\) 时，
对每个固定 \(m,n\)，各条运输路可换成同端点的固定坐标路。
误差 \(L^2\) 趋零，因固定闭路趋于单位、矩阵有界且 \(|v|^2\) 一致可积。
两种终点权重的一范数差至多 \(C m/\sqrt n\)，见 (16) 后的惰性步核估计。
故平方根上极限至多 \(C[(1+\log m)/\sqrt m+m/\sqrt n]\)，按次序得 (22)。

## 3　只取局部曲率生成的校正

记 \(J=\epsilon^{-1} Dd\)，从零形式映到二形式。
\[
 (J u)_{ij}(x)=\epsilon^{-1}[\tau_i,\tau_j]u(x)
        =C_{ij}(x)\,\tau_j\tau_i u(x),\qquad
 C_{ij}(x)=\epsilon^{-1}(R(U_{p_{ij}(x)})-I).                       \tag{23}
\]
\(C\) 在任何固定矩下有界。以下 \(C_{ij}\) 是场矩阵，和 Casimir \(C_R\) 区分。
令
\[
       W_n=P^n F_\beta,\quad Z_n=G_n J F_\beta,\qquad
       \epsilon^{-1}dW_n=D^* Z_n+e_n .
\]
有
\[
 \lim_{n\to\infty}\limsup_{\beta\to\infty}
          E\|e_n\|_{2,\mathcal O'}^2=0,\qquad
 \lim_{\beta\to\infty} E\|W_n-R_\cdot\|_{2,\mathcal O'}^2=0
                     \text{ 对每个固定 }n .                        \tag{24}
\]
\(\mathcal O'\) 取略大的内区，范数使用重标后的格测度。
\(W_n\) 为收缩，第二式由 (21) 及固定路上 \(dF=O_{L^2}(\epsilon)\) 得到。
第一式由
\[
 \epsilon^{-1}dW_n=v-dG_n d^*v,\qquad Dv=J F_\beta
\]
可直接验证。在平移可交换时
\(v-dG_n d^*v-D^*G_n Dv=P^n v\)，由格上 Hodge 恒等式。
对真实场，差是一份有限平移多项式在交换情况下恰为零。
把同一终点的路径合并，其误差由固定环趋平和 (21) 的统一可积性给
\(o_{n;\beta}(1)\) 的 \(L^2\) 范数，即固定 \(n\) 先取 \(\beta\) 极限。
最后用 (22)。这里不把 \(G_n\) 当作全无限体积协变逆算子。

## 4　曲率乘积在标架内的弱极限

定义矩阵值场
\[
        Q_n(x)=\sum_{i<j}(Z_n)_{ij}(x)^* C_{ij}(x) F_\beta(x).
\]
对固定 \(n\)，在 \(\mathcal O'\) 上它对任何光滑紧支测试依概率弱收敛到
\[
             3 g_{4,n} C_R,\qquad
 g_{4,n}=\int {1-(1-\lambda(p)/16)^n\over \lambda(p)}
                                   {dp\over(2\pi)^4}.               \tag{25}
\]
其局部 \(L^2\) 范数在每个固定 \(n\) 下对格极限在概率中有界。以下说明这两点，
特别要处理依场而定的标架。

先取一组边长 \(q\) 的小方块，\(q,n\) 均为固定格步。
每个块都用自身一个点作根，可向外多读 \(n+2\) 层。
把所有相对平移按固定坐标路搬回该根。
\(F_\beta\) 在该框中与块根的 \(R_x\) 在任意固定矩下相差 \(o(1)\)，
由 (21)、沿固定路累积和有界性得到。运输选择的差也是 \(o(1)\)。
由 [固定模板极限 (37)](../../2026-12-12/variance69/CASIMIR.md)，
根框中的 \(C\) 以全部有限矩趋向 \(dR(B)\)，
其中 \(B\) 是颜色独立、协方差为二形式恰当投影 \(\Pi\) 的平稳格高斯。
在固定模板上只用到四阶矩。矩阵指数的一次项误差在固定 \(L^p\) 为 \(O(\epsilon)\)。
展开 \(G_n\) 的各条路，在根框内的极限为自由同系数卷积 \(G_n^0\)。

于是块均值扣目标后的矩阵范数，其上极限的期望由
\[
 E\left\|q^{-4}\sum_{x\ {\rm 在块内}}\sum_{i<j}
    dR((G_n^0 B)_{ij}(x))^* dR(B_{ij}(x))-3 g_{4,n}C_R\right\|
\]
控制。确实块根的 \(R_x\) 可以依赖整个场，但它共轭不变 \(C_R\)，
且保持误差范数，不需要任何条件独立。逐点均值就是 (25)，
因为 \(\operatorname{tr}_{\rm forms}\widehat\Pi(p)=3\) 几乎处处，
颜色和给 \(C_R\)。矩阵均值的方差在 \(q\to\infty\) 时趋零，
因协方差的 Fourier 密度有界，平移到无穷交叉趋零，用 Wick 展开两份乘积即可。
以格块平移不变性对各块总误差取期望，再放大 \(q\)；
对未满小块及光滑权变化用固定矩。得到弱收敛，无需原格独立块。

对固定 \(n\)，局部 \(E|Q_n|^2\) 的上极限由同一高斯乘积的二矩控制。
其上端至多 \(C_R'(1+\log(1+n))\)，**不在 \(n\) 上取统一二矩**。
原因是 \(\|G_n^0\Pi\|_2^2\) 涉及四维的 \(\lambda^{-2}\)。
下一节只在固定 \(n\) 时用此界来配 \(L^2\) 强收敛的向量。

## 5　用真实能量测试，识别有限能级

写 \(\nabla_\epsilon=d/\epsilon\)，\(L_\epsilon=\epsilon^{-2}H_U\)
取原开盒的 Dirichlet 实现。光滑实颜色试函数 \(\phi\) 紧支于
\(\mathcal O\)。设 \(u_\epsilon\) 在格上满足
\[
 \|u_\epsilon\|_\infty+\|\nabla_\epsilon u_\epsilon\|_2\le C,\qquad
 R_\cdot^* u_\epsilon\to u\quad\hbox{强 }L^2 .
\]
格上向量以半开小立方作常值延拓。对以下计算中的良好场列，有
\[
 \langle\nabla_\epsilon(W_n\phi),\nabla_\epsilon u_\epsilon\rangle
   = \langle-\Delta\phi+3g_{4,n} C_R\phi,u\rangle
         +o_{n;\beta}(1)+O_\phi(C\|e_n\|_2).                        \tag{26}
\]
这里 \(\Delta\phi\) 是欧氏拉普拉斯。
先固定 \(n\) 对格乘积法则逐项验证。

1. \(d(W_n\phi)=dW_n\,\phi(\cdot+i)+W_n d^0_i\phi\)，其中
   \(d^0\) 为普通格差。第一项中可把标量测试从边头移回边尾，
   只付 \(O(\epsilon)\|\nabla_\epsilon W_n\|_2\)，
   后者在固定 \(n\) 时有界。代 (24) 的第一式，误差已计入 (26)。
   对 \(D^*Z_n\) 一项，先将 \(\phi\) 搬进 \(D^*\)。
   错项至多 \(O_\phi(\epsilon)\|Z_n\|_2\|\nabla_\epsilon u_\epsilon\|_2\)，
   因 \(D^*\) 是**未重标**的短差分。求和分部后精确得
   \(\langle Z_n\phi,J u_\epsilon\rangle\)。
   (23) 中 \(\tau_j\tau_i u_\epsilon-u_\epsilon\) 在 \(L^2\) 为 \(O(\epsilon)\)，
   逐列乘积 \(|Z_n||C|\) 的 \(L^2\) 有界，所以平移可去。
   再写
   \[
     u_\epsilon= F_\beta (R_\cdot^*u_\epsilon)
             +(R_\cdot-F_\beta)(R_\cdot^*u_\epsilon).
   \]
   后项的 \(L^2\) 趋零，(25) 的弱收敛与前项的标量强收敛
   给出 \(3g_{4,n}C_R\) 项。
2. 对 \(W_n\nabla^0_\epsilon\phi\) 一项，先与普通差分
   \(\nabla^0_\epsilon(W_n^*u_\epsilon)\) 配对。
   由乘积法则，相差各边之和
   \(\langle(\nabla_\epsilon W_n)_i\nabla^0_{\epsilon,i}\phi,
              \tau_i u_\epsilon\rangle\) 的负号项。
   把 \(\nabla_\epsilon W_n\) 换成 \(D^* Z_n+e_n\)。
   因 \(\nabla^0_\epsilon\phi\) 是有界且格步差为 \(O(\epsilon)\) 的标量表，
   其与 \(\tau_i u_\epsilon\) 的乘积在 \(D\) 下二范数为 \(O(\epsilon)\)。
   这里用 \(d_j\tau_i u_\epsilon=d_j u_\epsilon+
       (\tau_j-I)(\tau_i u_\epsilon-u_\epsilon)\)。
   所以 \(Z_n\) 一项分部后消失，\(e_n\) 项如前。
   普通差分的配对再分部即得 \(-\Delta\phi\)，
   因 \(W_n^*u_\epsilon-R_\cdot^*u_\epsilon\to0\) 于 \(L^2\)。

给出从依概率到可同时检验所有向量的确切步骤。
若某一结论失败概率沿一列不小于 \(\delta>0\)，
则对 (24) 选定递增的固定 \(n_j\)，使
\(\limsup E\|e_{n_j}\|^2\le\delta\,2^{-4j-8}\)。
要求 \(\|e_{n_j}\|\le2^{-j}\)。
对 \(\|v\|_2\) 以足够大固定上端截掉概率少于 \(\delta/8\)，
每个固定 \(n_j\) 的 \(\|Z_n\|_2,\||Z_n||C|\|_2,\|Q_n\|_2\)
各用单独有限上端，使总失败概率上极限的和少于 \(\delta/8\)。
后者存在由有限矩和收缩性。每次只要求前 \(k\) 个 \(n_j\)，
再令原格足够细，(21)、(24) 的标架逼近和 (25) 对前 \(k\) 个稠密测试的
误差均小于 \(1/k\)，这些条件的总失败概率可以取得小于 \(\delta\)。
从失败集合选场，令 \(k\to\infty\)。这给一列确定场，
每个固定 \(n_j\) 都有 (26) 的全部条件，且 \(\|e_{n_j}\|\) 的上极限不超过
\(2^{-j}\)。以下沿这列取极限，再令 \(j\to\infty\)。
没有假定在所有 \(n\) 上同时有共同的 \(L^2\) 上端。

**紧性。** 若 \(u_\epsilon\) 还未有强极限，
\(\nabla^0_\epsilon(F_\beta^*u_\epsilon)\) 由
\(\|\nabla_\epsilon u_\epsilon\|_2+\|u_\epsilon\|_\infty\|v\|_2\)
控制。零外延后平移估计或多重线性插值的 Rellich 紧性给
\(L^2\) 强收敛子列，极限属于 \(H^1_0(\mathcal O)\)。
\(R_\cdot^*u_\epsilon\) 有同一极限。任何单位二范数、特征值有固定上端的
\(L_\epsilon\) 本征向量满足所需的一致无穷范数上端。
事实上把热时间一作用于它，按路径支配，
\(\|e^{-L_\epsilon}\|_{2\to\infty}\le
 \epsilon^{-2}\sqrt{p_{2/\epsilon^2}(0)}\le C\)。
有限个这类本征向量同时抽取时内积保持。

**上下两端。** 极小极大上端对任何固定维光滑紧支测试子空间
使用 \(W_{n_j}\phi\)。
其重标能量在先取格极限时有与 \(j\) 无关的上极限界。
为看清这一点，用 \(u_\epsilon=W_{n_j}\phi\) 代 (26)，
此时固定 \(j\) 的能量有界，故此式可用，
右端的误差上极限至多
\(C_\phi 2^{-j}(1+\limsup\|\nabla_\epsilon(W_{n_j}\phi)\|_2)\)。
吸收一次项即得共同上端。随 \(j\to\infty\) 余量消失，
用极化并以光滑测试逼近连续 Dirichlet 子空间，得第 \(k\) 特征值的
上极限不超过 (20) 右端。下端取前 \(k\) 个真实本征向量，
由前述紧性取强极限，所得 \(k\) 个欧氏向量正交归一。
以 \(W_{n_j}\phi\) 测弱本征方程，先原格后 \(j\) 取限，
(26) 以及 \(g_{4,n}\to g_4\) 给出目标算子的弱本征方程。
第 \(k\) 个极限至少为连续第 \(k\) 根，证明 (20)。
重复特征值不需选定特征基的唯一极限。
