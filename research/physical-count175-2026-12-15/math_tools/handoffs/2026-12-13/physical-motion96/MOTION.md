# 十月真场的反向检验，成功换接必须移动多少空间边

## 1　结论

取基本 \(SU(2)\)，时间格数 \(mh,h\) 与 \(n=L/a=mh\) 都为偶数。令 \(\beta\to\infty,\ \beta=O(\log n)\)，固定物理形状先细化，所以 \(h\asymp n\)。这页不使用质量隙、更新谱隙或粗化。结论在 \(\min(n,h)\) 足够容纳下述局部盒且 \(\log\beta=O(\min(n,h))\) 时同样成立。

直键、交叉键的增广几何见 [TRANSPORT 第 1 节](TRANSPORT.md)。记 \(A_{-j}\) 为长圆被切口前的空间片，\(B_{1+j}\) 为小圆被切口后的空间片，最靠近切口取 \(j=0\)。两片在正票来自独立圆，在负票沿交叉键相距 \(b=2j+1\) 步。切口都放在有足够余量的内部。对同一张空间片变换前后的两份场，记
\[
 d(X,X')=\frac1{n^3}\min_{g,\zeta}
    \sum_{e=(z,w)}|U_e-g_z\zeta_e U'_e g_w^{-1}| .                  \tag{24}
\]
求和含三个正向空间方向，模长为单位四元数弦距。\(g\) 可任意逐点选，\(\zeta\) 是每个基本面乘积为一的中心符号，允许三个空间周期。各片可独立优化。记两片的距离和为 \(D_j\)。

允许任何随机或确定性运输，只要求接受流的两侧边缘分别由 \(P_+\) 与 \(\lambda K_{L+s}P_-/(K_L K_s)\) 支配。\(P_\pm\) 指**全场**两种实际归一律。此条件包含带辅助种子的双向换元，保留的端片再多也可以。记接受流为 \(J\)，总质量为 \(t\)。存在常数 \(c,c_1,c_2>0,\ R_0<\infty\)，使
\[
 \boxed{\begin{split}
 J\{\exists\,0\le j,\ 2j+1\le c_1\beta^{1/8}:\
       D_j\le c_2/[\sqrt\beta\,\max(R_0,2j+1)]\}
 &\le C(1+\lambda)(1+\beta^{1/8})
      \exp\!\left[-\frac{c\,n^3}
           {\beta^{3/8}\log^6(2+\beta)}\right].
 \end{split}}                                                       \tag{25}
\]
这要求两个切口到保留端片均比 \(c_1\beta^{1/8}\) 更远。负票上那两张片仍按**同一顶点命名**比较。若改变负票的坐标约定，先拉回该约定再读 (24)。

对 \(\lambda=m^{7/4}\)，右端趋零。若 \(t\) 有正下端，按接受流归一后，以趋一的概率**同时**有
\[
 \sum_{j\le(c_1\beta^{1/8}-1)/2} D_j\ge c\,\frac{\log\beta}{\sqrt\beta},
 \qquad
 \beta\sum_{\text{上述空间片及各边}}\!\!\!\!\!\!
                       |U_e-U'_e|^2\ \ge c\, n^3                  \tag{26}
\]
第二式也可在各片规变与平坦中心对齐后取最小值。第一式由调和和，第二式只须第一对片的 Cauchy。不动两张相应磁片、只改时间键、只在 \(o(\beta^{1/8})\) 格步的缝内任意重算，都受 (25) 限制。允许移动整段的方案没有被排除。费用 \(C\) 含 Jacobian 及能量之间的相消，不能用位移平方下端代替其下端。

本页借用了 [第 93 轮磁片探针](../physical-gauge93/PROBE.md) 的思路。改成保 Haar 的一阶微分及有权矩估计，未在整个盒上作高斯密度逼近。分离尺度从该页的 \(\beta^{1/16}\) 提到 \(c_1\beta^{1/8}\)，并控制原边的位移。以下给独立推导。

## 2　互不相同的真面有联合指数矩

令 \(B_p=\sqrt\beta\,|U_p-1|\)。对任意互异的 \(j\) 张基本面，存在常数 \(\tau>0,C<\infty\)，使
\[
             E\exp(\tau\sum_p B_p^2)\le C^j .                     \tag{27}
\]
两票各按实际普通圆，正票的两圆独立。对一个方向先用[第 91 轮棋盘不等式](../physical-stein91/OBSTRUCTION.md)给每个面所附四胞的读数 \(e^{uB_p^2}\) 逐轴铺满。说明归一。给定通过顶点的两张平行切片后，两侧条件独立且互为反射。按一个轴把相邻切片间的内部键连同两端半权积分作弧核，闭圈用该轴偶周期次的 Schatten Hölder。每个范数的偶次幂对应正反交替重复该段的全圈积分。其余轴照此做，未插读数的格胞贡献一，插读数的格胞各付铺满概率期望的 \(1/V_4\) 次方，\(V_4\) 为格点四体积。读数在胞的边界也可放进该弧核。每张几何面至多有四个相邻胞使用，故 \(u=1/16\) 时铺满分子至多为 \(Z(\beta/2)\)，分母为 \(Z(\beta)\)。

取树规保留 \(3V_4+1\) 条非树边，在每根的 \(O(1/\sqrt\beta)\) 单位邻域给
\(Z(\beta)\ge e^{-C V_4}\beta^{-3(3V_4+1)/2}\)。上端去掉全部空间面与一层闭合电面，给定所有时间键和首片，逐步用每根新空间边对应的电面作 Haar 积分变量，得 \(Z(\beta/2)\le(C\beta^{-3/2})^{3V_4(1-1/n_t)}\)，\(n_t\) 为该圆格步长。因 \(\log\beta=O(n_t)\)，比值至多 \(e^{C'V_4}\)。六种方向再用 Hölder，可取 \(\tau=1/96\)，得到 (27)。这些恒等式均以 \(e^{-\beta|U_p-1|^2/2}\) 为面价。

特别地，对于互不碰面的若干盒内的
\(E_i=\sum_{p\in i} a_{ip}(1+B_p^2)\)，\(a_{ip}\ge0,\ \sum_p a_{ip}\le\delta\)，有
\[
              E\prod_{i\in I} E_i\le(C_0\delta)^{|I|}.            \tag{28}
\]
逐项展开，每一项的面不同，按 \(1+x\le C_\tau e^{\tau x}\) 用 (27)。这里没有假定不同盒无条件独立。

## 3　两张片上的紧支试探

先在 \(\mathbb Z^4\) 上作标量计算。\(d\) 表有向格微分，\(d^*\) 是计数内积伴随，\(\Delta\) 是逐分量正格 Laplace 算子，下标 \(s\) 表空间三维。给定 \(b\ge1\)，置 \(R=\max(R_0,b)\)，\(L_0=\lceil C_*R\log^2(2R)\rceil\)，先选足够大的常数 \(C_*\)，再选 \(R_0\)。以下的 \(C,C_N\) 独立于 \(b,\beta\)。

取实偶非零光滑函数 \(f(\kappa)\)，支撑在
\(1<|\kappa|<2,\ \kappa_1^2+\kappa_2^2>1/4\)。
可取以 \((3/2,0,0)\) 与其反点为中心、三个方向半宽 \(1/8\) 的两个乘积隆起之和，单变量形状为 \(\exp[-1/(1-x^2)]\mathbf1_{|x|<1}\)。令
\[
 \widehat H_R(k)=R^{5/2}f(Rk),\qquad
 \cosh\omega(k)=1+2\sum_{\nu=1}^3\sin^2(k_\nu/2),\quad
 \widehat a_i(k,t)=\widehat H_R(k)
      \frac{e^{-|t-i|\omega(k)}}{2\sinh\omega(k)},\qquad i=0,b .
\]
帽是空间 Fourier 变换。置 \(w_i^\infty=d_s^*(H_R e_{12})\mathbf1_{t=i}\)，\(v_i^\infty=d_s^*(a_i e_{12})\)。两者只含第 1、2 空间向，\(d^*v_i^\infty=d^*w_i^\infty=0\)，
\(d^*dv_i^\infty=\Delta v_i^\infty=w_i^\infty\)。最后等式直接由时间上的二阶差分。无截断的能量对角
\[
 C_{00}^\infty=\int
 \frac{4(\sin^2(k_1/2)+\sin^2(k_2/2))|\widehat H_R(k)|^2}
      {2\sinh\omega(k)}\frac{dk}{(2\pi)^3}\asymp R .
\]
交叉项只多 \(e^{-b\omega(k)}\ge e^{-2}\)，因为 \(\omega(k)\le |k|\)。

把标量势 \(H_R,a_i\) 各自置零于距本中心最大坐标距离 \(>L_0\) 的点，再取同一 \(d_s^*\)，得到 \(w_i,v_i\)。定义
\[
 C_{il}=\langle dv_i,dv_l\rangle,\qquad
 W_i=w_i/\sqrt{C_{00}},\quad V_i=v_i/\sqrt{C_{00}},\quad
 \Sigma_{il}=C_{il}/C_{00},\qquad r_i=d^*dV_i-W_i .
\]
两对角恰相等，\(\rho=\Sigma_{0b}\ge 1/10\) 对大 \(R_0\) 成立。令 \(u\) 表格点到空间零点、时间 0 的距离加一，面和边取其尾点。所需估计为
\[
 \begin{array}{ll}
 \sum |W_i|u^p\le C_pR^{1+p},&
 \sum |V_i|u^p\le C_pR^{3+p},\\
 \sum |dV_i|u^p\le C_pR^{2+p},&
 \sum |r_i|u\le R^{-8}.
 \end{array}                                                       \tag{29}
\]
只用 \(0\le p\le2\)。此外 \(\|V_i\|_\infty\le C/R\)，\(V_i\) 的绝对值在任一坐标直线上的和至多 \(C\)。

为核实截断，单变量隆起在实点 \(x\) 的半径 \(c(1-|x|)\) 复圆上模至多 \(e^{-c'/(1-|x|)}\)。故第 \(j\) 阶导数至多 \(C^{j+1}(j!)^2\)，先用 Cauchy 再对 \(1-|x|\) 优化。以 \(\kappa=R k\) 换元，\(R\omega(\kappa/R)\) 在支撑的一个固定复邻域解析、有界且实部有正下端。可直接写成 \(2R\operatorname{arsinh}\sqrt{\sum\sin^2(\kappa_\nu/(2R))}\)，在那里一致趋于平方根的正分支。因子 \(1/(R\sinh\omega)\)、\(R(e^{ik_j}-1)\)、\(R(e^{\pm\omega}-1)\) 在同一邻域有界。乘积导数于是有相同的阶乘上端，再乘 \(Ce^{-c|t-i|/R}\)。沿空间最大坐标积分分部 \(j\) 次并取 \(j\) 为小常数乘 \(\sqrt{|x|/R}\) 的整数部，得共同包络
\[
 E_R(x,t)=C e^{-c\sqrt{|x|/R}-c|t-i|/R}.
\]
未截断的 \(H_R,a_i,w_i^\infty,v_i^\infty,dv_i^\infty\) 的大小依次至多 \(R^{-1/2},R^{1/2},R^{-3/2},R^{-1/2},R^{-3/2}\) 乘该包络，纯空间项只取相应时间。差分跨过截断处多出的项由尾部原值控制。取 \(C_*\) 足够大，所有用到的尾部加权和均可小于 \(R^{-12}\)。于是能量比、(29) 和直线估计成立。先截标量势再求余微分，保证 \(d^*W_i=0\) **精确**。


## 4　只读两张磁片

以下把两个中心同时平移到空间点 \(x\)。负票取包含两支撑的一个局部四维盒，沿普通圆的实际时间取坐标 \(0,b\)。正票取彼此独立的两个相同大小的盒，各用一个支撑。所有盒都留出若干格余量，空间半宽与时间半宽可统一取 \(3L_0+10\)。在负票令 \(T_z\) 为从 \((x,0)\) 先走时间再依次走空间 \(1,2,3\) 到 \(z\) 的有向乘积。正票各盒用自己读数时刻作时间原点。定义
\[
 \widehat U_e=T_zU_eT_w^{-1}\quad(e:z\to w),\qquad
 B_e^\circ=\sqrt\beta\,|\widehat U_e-1|,\qquad
 A_e=\sqrt\beta\,\operatorname{Im}\widehat U_e\in\mathbb R^3 ,
\]
\[
 Y_i=\sum_e W_i(e) A_e,\qquad
 F_x=\exp\big[-(|Y_0|^2+|Y_b|^2)/2\big].                            \tag{30}
\]
两票使用同一个观测函数。读一片时，先走的时间路径只给共同共轭，可以去掉。因此 \(F_x\) **只用两张空间片**，对其各自规变不变。每个树回路在片内可缩，也对各片平坦中心不变。

记 \(Z\preceq\delta\) 表 \(|Z|\) 逐构形受一个本盒内的 \(\sum a_p(1+B_p^2)\) 支配，系数非负、确定，和至多 \(C\delta\)。若是正票，允许两盒的并。任一正向边 \(e\) 的树回路由至多 \(C u(e)\) 张面铺成。具体地，把末步从规定路径的尾部逐次越过排在它后面的方向，经一次相邻换序只多一张面及共轭。取四元数模长后
\[
 B_e^\circ\le\sum_{\text{上述条带}} B_p,\qquad
 B_e^\circ\preceq u(e),\quad (B_e^\circ)^2\preceq u(e)^2,\quad
 B_q B_e^\circ\preceq u(e).                                         \tag{31}
\]
最后一项逐张面用 \(2ab\le a^2+b^2\)。同盒内可重复使用同一张面。上述论证无须选取场的小邻域或全局对数。

## 5　保体积的原场导数

用 \(\mathbf i_\alpha\) 记三个虚四元数基。在原变量上定义向量场 \({\cal D}_{i\alpha}\)
\[
 {\cal D}_{i\alpha}U_e=
   \beta^{-1/2} T_z^{-1} V_i(e)\mathbf i_\alpha T_z U_e .             \tag{32}
\]
不在支撑上的导数为零。这个向量场的 Haar 散度恰为零。若 \(T_z\) 不用 \(e\)，固定其余边后该分量给左乘。若 \(T_z\) 用 \(e\)，树路径最后一步为逆向，\(T_z=T_w U_e^{-1}\)，代回即得右乘。两种分量的单边散度均为零。向量场光滑，每条流连同其逆都定义在整个紧乘积群上。基若随根点共轭，流逐样本协变。任取均匀方向作种子可消去基的选择。

固定一支 \({\cal D}_{i\alpha}\)，记 \(a_z=\sqrt\beta({\cal D}T_z)T_z^{-1}\)。沿树逐步求导，得
\(a_z=\sum_{\ell\in\operatorname{tree}(z)}\pm V_i(\ell)\mathbf i_\alpha\)，
绝对值由 (29) 后的直线估计控制。于是
\[
 \sqrt\beta{\cal D}\widehat U_e=
       (a_z+V_i(e)\mathbf i_\alpha)\widehat U_e-\widehat U_e a_w .
\]
求 \({\cal D}Y_l\) 时，以一代替 \(\widehat U_e\) 的主项中 \(a_z-a_w\) 因 \(d^*W_l=0\) 消失。余项由 \(C\beta^{-1/2}\sum_e |W_l(e)| B_e^\circ\) 控制。用
\(\langle W_l,V_i\rangle=\Sigma_{li}-\langle r_l,V_i\rangle\)
及 (29)、(31)，负票取 \(\Sigma_-=\Sigma\)，正票两盒之间无交叉项，取 \(\Sigma_+=I_2\)。得到
\[
 {\cal D}_{i\alpha}Y_{l\nu}-
               \delta_{\alpha\nu}(\Sigma_\sigma)_{il}
        \preceq R^2/\sqrt\beta+R^{-8}.                                \tag{33}
\]

对真实作用 \(S=\frac12\sum_p B_p^2\) 求导时，\(a_z\) 部分只给规变，对每个面价分别为零。故仅须算
\(\partial^\circ\widehat U_e=V_i(e)\mathbf i_\alpha\widehat U_e/\sqrt\beta\)。
记 \(\mathbf i A\) 为相应的纯虚四元数，\(\widehat P_p\) 为树规面乘积。逐项展开四个单位四元数，利用 \(1-\operatorname{Re} q=|q-1|^2/2\) 及乘单位四元数等距，得到全局界
\[
 \begin{split}
 |\sqrt\beta(\widehat P_p-1)-\mathbf i(dA)_p|
   &\le C\beta^{-1/2}\sum_{e\in\partial p}(B_e^\circ)^2,\\
 |\sqrt\beta\partial^\circ\widehat P_p-\mathbf i_\alpha(dV_i)_p|
   &\le C\beta^{-1/2}
          \sum_{e\in\partial p}B_e^\circ\sum_{e\in\partial p}|V_i(e)|.
 \end{split}
\]
第一式可先写四因子乘积的望远和，再将各前缀换成一。第二式对逆向因子用 \(\partial U^{-1}=-U^{-1}(\partial U)U^{-1}\)。在两个因子的实内积中，先换导数因子，再换面增量。于是
\[
 \begin{split}
 |{\cal D}_{i\alpha} S-\langle dA_\alpha,dV_i\rangle|
 &\le \frac C{\sqrt\beta}\sum_p
 \left[ |dV_i(p)|\sum_{e\in\partial p}(B_e^\circ)^2+
        B_p\sum_{e\in\partial p}B_e^\circ\sum_{e\in\partial p}|V_i(e)|\right]\\
 &\preceq \beta^{-1/2}\left(\sum_p |dV_i(p)|u(p)^2+
                                       \sum_e |V_i(e)|u(e)\right)
 \le C R^4/\sqrt\beta .
 \end{split}
\]
又 \(\langle dA_\alpha,dV_i\rangle=Y_{i\alpha}+\langle A_\alpha,r_i\rangle\)。
因此可给 (33) 和下式的全部误差选同一个非负控制量 \(E_x\)
\[
 {\cal D}_{i\alpha} S-Y_{i\alpha}\preceq\delta_R,\qquad
       E_x=\sum_{p}a_{xp}(1+B_p^2),\quad
       \sum_p a_{xp}\le C\delta_R,\quad
       \delta_R=R^4/\sqrt\beta+R^{-8}.                               \tag{34}
\]
这里用的是试探函数的差分和条带长度，整盒体积没有直接乘在每一项上。

## 6　从局部积分分部到空间平均的指数判别

取一组中心 \({\cal J}\)，各盒连同余量互不相交，也无基本面同时碰到两个盒的内边。能取 \(|{\cal J}|\ge c n^3/L_0^3\)。给定盒外全部场 \({\cal O}\)，盒内各组条件独立。对正票一组含两盒。在任一组内记
\(\phi(t)=E[e^{it\cdot Y}\mid{\cal O}]\)，\(Y=(Y_0,Y_b)\)，\(M=\Sigma_\sigma\otimes I_3\)。因 (32) 的支撑严格在内部，对每一分量 \(\ell=(i,\alpha)\) 有
\[
 E[{\cal D}_\ell e^{it\cdot Y}\mid{\cal O}]
      =E[e^{it\cdot Y}{\cal D}_\ell S\mid{\cal O}],
 \qquad
 |\partial_\ell\phi+(Mt)_\ell\phi|
       \le C(1+|t|)E[E_x\mid{\cal O}].
\]
沿直线 \(st,\ 0\le s\le1\) 积分，传播因子
\(e^{-(1-s^2)t^tMt/2}\le1\)。故 \(\phi(t)\) 与 \(e^{-t^tMt/2}\) 的差至多
\(C(|t|+|t|^2)E[E_x\mid{\cal O}]\)。再用标准六维高斯对 \(t\) 积分，得
\[
 |E[F_x\mid{\cal O}]-g_\sigma|\le C E[E_x\mid{\cal O}],
 \quad g_+=1/8,\qquad g_-=(4-\rho^2)^{-3/2}\ge 1/8+\Delta_0,\quad
 \Delta_0=(4-1/100)^{-3/2}-1/8>0 .                                   \tag{35}
\]
此处的高斯只是求特征函数平均的积分变量。

因 \(0\le F_x\le1\)，对 \(t\ge0\) 有 \(e^{tF_x}\le1+(e^t-1)F_x\)。先在盒外条件下乘各组上端，再展开各误差项。对任意 \(I\subset{\cal J}\)，条件独立和 (28) 给
\(E\prod_{x\in I} E[E_x\mid{\cal O}]=E\prod_{x\in I}E_x\le(C\delta_R)^{|I|}\)。
所以
\[
 E\exp(t\sum_{x\in{\cal J}} F_x)
 \le[1+(e^t-1)(g_\sigma+C\delta_R)]^{|{\cal J}|}.
\]
对 \(1-F_x\) 也有相同形式。定义 \(\bar F=n^{-3}\sum_x F_x\)。把一组固定中心沿整个空间平移，以 Jensen 对平移量平均，左端换成 \(E\exp(t|{\cal J}|\bar F)\) 后上端仍成立。先选 \(R_0\) 大，再取 \(c_1\) 小，使所考虑范围内 \(C\delta_R\le\Delta_0/8\)。上下尾各取一个足够小的固定正 \(t\)，得
\[
 P_\sigma\{|\bar F-g_\sigma|>\Delta_0/4\}
                   \le 2e^{-c n^3/L_0^3}.                           \tag{36}
\]
盒外的条件误差可以很大。这里的关键是不同盒的误差乘积能用真实测度估计。

## 7　把观测差变成原边位移

每张读数空间片上的 \(n^{-3}\sum_{\text{空间面}} B_p^2\) 以至少 \(1-e^{-cn^3}\) 的概率小于固定常数，由 (27) 即得。在两份场的两张片均有此上端时，先分别按 (24) 对齐，再仅用空间树算 (30)。以下的横线都对根的空间平移平均。对一张片记 \(d_e=|U'_e-U_e|\)，\(d=n^{-3}\sum_e d_e\)，
\(H_z=T'_zT_z^{-1},\ D_z=|H_z-1|\)。在每个根的固定相对位置上
\[
 D_z\le2,\quad \overline{D_z^2}\le 2\overline{D_z}\le C u(z)d,
       \qquad  \overline{(B_e^\circ)^2}\le C u(e)^2 .
\]
前者沿两棵同路径树逐因子比较，再平移求和。后者对 (31) 中同一组相对面平移求和。新场亦然。

由 \(\widehat U'_e=H_z(\widehat U_e+E_e)H_w^{-1}\)，\(|E_e|=d_e\)，得到
\[
 |\widehat U'_e-\widehat U_e-(H_z-H_w)|
  \le C d_e+C\beta^{-1/2}
              (B_e^\circ+B_e^{\circ\prime})(D_z+D_w).
\]
具体地，先写 \(H_zH_w^{-1}-1=(H_z-H_w)H_w^{-1}\)。
去掉其末因子的误差至多 \(D_w|H_z-H_w|\)，而
\(|H_z-H_w|\le d_e+(B_e^\circ+B_e^{\circ\prime})/\sqrt\beta\)。
由于 \(d_s^*W_i=0\)，\(H_z-H_w\) 的全部贡献恰消失。对余项用 Cauchy 及 (29) 的 \(p=0,3/2\) 两项，结合 (30) 全局 Lipschitz 常数至多一，得
\[
 |\bar F'-\bar F|\le
       C\big(\sqrt\beta R D_j+R^{5/2}\sqrt{D_j}\big).                \tag{37}
\]
若 \(D_j\le c_2/(\sqrt\beta R)\)，上端至多
\(C(c_2+\sqrt{c_2}\,R^2\beta^{-1/4})\)。选择足够小的 \(c_2\) 使之小于 \(\Delta_0/3\)。而 (36) 的两侧好集之间相差至少 \(\Delta_0/2\)。于是这种小位移的接受流全落进两侧坏集之一。用边缘支配、\(K_{L+s}\le K_L,\ K_s\ge1\) 和
\(L_0\le C\beta^{1/8}\log^2(2+\beta)\)，对 \(j\) 取并即得 (25)。

这也说明了局部导数 (32) 的具体用途和限制。它能探测到任意两个相隔 \(b\) 的实际磁片在重接前后的区别，也给出保体积、可逆的规变协变流。要把这组流用于正向换号，还须同时完成所有需要移动的片上的非小变化，并支付真实 \(S_- - S_+\)。此处没有从小导数的积分分部误差推出该全场费用上端。

## 8　沿一个方向保留带荷转移，单对片的尺度还能扩大

若所问是任意给定的片对或接缝必须有多厚，可以换一种估计。在固定 \(\lambda\) 时，任意 \(b=o(\beta^{1/7})\) 的不动片对已经足以使 \(t\to0\)。下面的更强表述也控制允许少量位移的情形，概率误差不再用 (25) 的指数形式。

取一张 \(1\times l\) 的细长矩形，长轴作时间，长轴周期 \(N_t\)，令 \(w_l\) 表闭路的全圆平均半迹。沿该轴给出一条短证明。记一层横向场为 \(X\)。去掉时间键的对称一步核在所有标量场上的形式为
\[
   D(X,Y)=m(X)\,e^{\beta X\cdot Y}\,m(Y)
\]
并可乘共同正标量。这里把横向四元数列看作实向量，\(m\) 给两端磁半权。\(D\) 正且可迹，可按张量幂展开中间因子，每一项正，迹和由对角积分给出。它与层上规变对易。记 \(D_0\) 为限制到不变标量，\(D_{zw}\) 为逐分量限制到
\(F(gX)=g_z F(X)g_w^{-1}\) 的矩阵场，内积用归一 Hilbert–Schmidt。\(z,w\) 为短边两端。令 \(B\) 为把标量乘短边矩阵 \(X_{zw}\) 的等距映射。则
\[
 w_l=\frac{\operatorname{Tr}
             (D_0^{N_t-l} B^* D_{zw}^{\,l} B)}
             {\operatorname{Tr}D_0^{N_t}},\qquad 0\le l\le N_t .       \tag{38}
\]
逐层 Haar 平均在无插入的步上投到不变标量，在两根纵向平行线之间投到上述协变矩阵场。具体地，给定两片 \(X,Y\)，电面项为 \(D(X,gY)\)，带线段再作用 \(M\mapsto g_z M g_w^{-1}\)。将 \(gY\) 换成积分变量即是先投影到协变子空间再施 \(D\)。首尾与 \(X_{zw}\) 作归一内积产生短边及其逆，得到 (38)。在完整矩阵场上使用复迹时，\(SU(2)\) 的原有闭路迹为实。

将 (38) 按两个正谱加和，权为 \(|B_{ji}|^2\)，Cauchy 得 \(w_l^2\le w_{l-1}w_{l+1}\)。\(w_0=1\)，且 (27) 给 \(w_1\ge 1-C/\beta>0\)。故
\[
 E\beta|U_{1\times l}-1|^2=2\beta(1-w_l)
                       \le 2\beta l(1-w_1)\le C l.                   \tag{39}
\]
这一步必须在**未钉外场的普通真圆**上做。每根树规边的条带可以成段越过至多三个后排坐标方向，每一段给一张这样的矩形及共轭。故
\[
 E(B_e^\circ)^2\le C u(e),\qquad E B_p B_e^\circ\le C\sqrt{u(e)} .
\]
和 (31) 相比，第一式在平均后少收一个距离因子。

在 (33)–(35) 中改用逐项误差的实际绝对值。按 (29)，面增量余项的期望至多 \(CR^3/\sqrt\beta\)，导数余项至多 \(CR^{7/2}/\sqrt\beta\)，其余由同一上端及 \(CR^{-8}\) 控制。给定外场，互相分离的读数独立，每个在 \([0,1]\) 中，故其均值和条件均值之差的一阶矩至多 \(1/(2\sqrt{|{\cal J}|})\)。再对空间平移平均，得到
\[
 E_\sigma|\bar F-g_\sigma|
  \le C\left(R^{7/2}/\sqrt\beta+R^{-8}+(L_0/n)^{3/2}\right).         \tag{40}
\]

最后在 (37) 以前，对两个场和两片令 \(M\) 为
\(\sum_e |W_i(e)|\overline{(B_e^\circ)^2}\) 的四项和。按 (39)，每一侧的期望至多 \(CR^2\)。一次加权 Cauchy 得
\[
 |\bar F'-\bar F|\le C\left(\sqrt\beta R D_j+R\sqrt{D_j M}\right).
\]
若 \(D_j\le c_2/(\sqrt\beta R)\) 且读数均值相距至少 \(\Delta_0/2\)，则 \(M\ge c\sqrt\beta/R\)。对这个事件和 (40) 用 Markov。对任意 \(R\ge\max(R_0,2j+1)\) 且盒能嵌入，缩小 \(c_2\) 后有
\[
 \boxed{\quad
 J\{D_j\le c_2/(\sqrt\beta R)\}
 \le C(1+\lambda)
   \left[\frac{R^{7/2}}{\sqrt\beta}+R^{-8}+
                     \left(\frac{L_0}{n}\right)^{3/2}\right].\quad}   \tag{41}
\]
这里 \(R^3/\sqrt\beta\) 已被第一项吸收。若两片的 (30) 完全不变，直接用 (40) 也给同一上端。取 \(R=\max(\lceil\beta^{1/16}\rceil,2j+1)\) 即得本节开头所述。具体地，若仅移动切口两侧各 \(q=o(\beta^{1/7})\) 层，可在外面取 \(j=q+1\)，故换号率趋零。若允许在这些外层作少量改动，(41) 仍直接检验这些改动的大小。这里的 \(1/7\) 只给单对或平均坏比例的控制，(25) 的同时指数控制仍为 \(1/8\)。

