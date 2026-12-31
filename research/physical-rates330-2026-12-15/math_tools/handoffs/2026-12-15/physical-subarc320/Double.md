# 短圆全角的指数下端和旁观热谱的余类

2026-12-31，条件稿。承接 [#320 Subarc §1、§2、式 (13)](Subarc.md)、[#319 Spectrum](../physical-coldgap319/Spectrum.md) 和 [#318 Below B1](../physical-peaklaw318/Below.md) 的同史输入。设
\[
 a=P(\infty,1,1,1)\longrightarrow a_*=1/m>0,\qquad
 b=P(\infty,\infty,1,1),\quad c=P(\infty,\infty,\infty,1),\qquad
 \Delta=a-b,\quad d=b-c .
\]
压强用本层立方单位。固定充分大的 \(m\)，\(T\to\infty\)，
\(0<\tau_0\le Y/T\le M,\ x=1+v/T,\ |v|\le V_0\)。
记 \(e(t)=\exp(2\pi i t)\)，\(k_i\) 为长轴纯周期 \(Y\) 的真整数。对实角定义
\[
 G_\theta(Y)=e^{-aY}\left[\sum_i e^{x\mu_i(Y)}e(k_i\theta)-h\right].
\]
这些读数为实数。本文证明
\[
 \boxed{\quad
 \sup_{\,Y/T\in[\tau_0,M],\ |v|\le V_0,\ \theta\in\mathbb R}
              (-G_\theta(Y))_+\longrightarrow0,\qquad
 J_\tau(u,v)\ge0\quad(\tau>0,\ u,v\in\mathbb R).
 \quad}                                                        \tag{1}
\]
还给出同一标量扣平台的有限层估计
\[
 \boxed{\quad G_\theta(Y)\ge
    -C\exp\!\left[-Y\left(\tfrac{35}{36}\Delta+\tfrac23 d\right)\right].
       \quad}                                                   \tag{2}
\]
(2) 适用于 \(T\Delta\) 有界而 \(Td\to\infty\) 的情形。(1) 包括 \(T(\Delta+d)\) 有界的全部支路。第 4 节只用一个固定半周平移证明 (1)，第 5 节给出任意固定模数的余类分解。第 6 节另证全部支路都有 \(G_\theta(Y)\ge-Ce^{-\epsilon Y}\)，\(\epsilon>0\) 与层无关。无需 [#319 Endpoint EP1](../physical-coldgap319/Endpoint.md) 中的端点重数占比。

沿 [#277 A277.1–9](../physical-peakrelay277/README.md) 的同一条四维各向同性基本表示 \(SU(2)\) Wilson 历史，保留概率 Haar、真实时间键、完整 Gauss 迹、通量、指定支撑相、真平移和整数重数。每一行只按其实际四体积作共同减法，所得 \(h=h_n\) 在同一物理层恒定。每个有限有理清单及其分母、偶步、斜切同奇偶层先在原格对齐，沿原提取加细再扩盒，才在所得相容实表上升物理层。下文的正热谱、角色与复插值均在既有前件下使用。

## 1　同一个 \(x\) 扭角下的三种切法

坐标依次为 \(x\) 轴、长轴、\(y,z\) 两旁观轴。原四列为
\[
 X=(x,\theta Y,0,0),\quad B=(0,Y,0,0),\quad
 C=(0,0,s,0),\quad D=(0,0,0,1).
\]
记 \(Z_p(s)\) 为将 \(C\) 换成 \(C+pB/q\) 后的全迹，\(Z_0(s)\) 为普通旁观列的全迹。固定最简 \(0<p<q\) 及 \(q\ge2\)。主体只需 \(p=1,q=2\)。归一量为
\[
 F_n(s)=e^{-aY}(Z_0(s)-h),\qquad H_n(s)=e^{-aY}(Z_p(s)-h).
\]
\(F_n(1)=G_\theta(Y)\)。下标 \(n\) 包含逐层移动的 \(x,Y,\theta\)。

**沿 \(y\) 读正谱。** 空间只有 \(X,B,D\)，故 \(s\) 移动时空间和群元都不动。\(X\) 中的实角是空间周期的一部分。\(B/q\) 的平移与热核交换，在每个真实热指数 \(\xi_j\) 的空间中同时按角色计重。设
\(\chi_j=\cos(2\pi p l_j/q)\)，只需 \(l_j\bmod q\)。实核将共轭角色配对，得到
\[
 Z_0(s)=\sum_j e^{s\xi_j},\qquad
 Z_p(s)=\sum_j\chi_j e^{s\xi_j},\qquad
 Z_0(s)-Z_p(s)=\sum_j(1-\chi_j)e^{s\xi_j}\ge0.                 \tag{3}
\]
这一步没有把 \(Z_p(s)-h\) 当正迹。共同四体积为 \(xYs\)，原减法在 \(y\) 时间中线性于 \(s\)，已计入 \(\xi_j\)。

**沿 \(x\) 读带缝空间。** 取整数 \(j_0,m_0\) 使 \(m_0q+j_0p=1\)。将 \(B,C+pB/q\) 两列右乘
\(\left(\begin{smallmatrix}m_0&-p\\j_0&q\end{smallmatrix}\right)\)。
所得空间三列在长轴、\(y,z\) 坐标上为
\[
       (S,j_0s,0),\quad(0,qs,0),\quad(0,0,1),\qquad S=Y/q .     \tag{4}
\]
纯长周期 \(B\) 的列系数是 \((q,-j_0,0)\)。\(X\) 完全不动，因此 \(x\) 热时插入的是这一纯周期的 \(\theta\) 倍。沿长轴作时间的读法只在 \(x\) 插入去掉后的辅助迹上用，此时热时是 \(S\)，矩形横截面为 \((x,qs,1)\)，保留 \(j_0s\) 的横缝。对 \(Z_0\) 用 \(q=1,j_0=0\)。

**再在 \(z\) 轴平移。** 取 \(s=1,p/q=1/2\)，将 \(D\) 另换成 \(D+B/3\)，记全迹为 \(Z_{23}\)。第一次按 (3) 支配。第二次以 \(z\) 作时间，空间为 \(X,B,C+B/2\)，故 \(B/3\) 仍为交换的三阶平移，取实部得
\[
              Z_0(1)\ge Z_{1}(1)\big|_{q=2}\ge Z_{23}.           \tag{5}
\]
第二次未将 \(C+B/2\) 改回 \(C\)。以 \(x\) 作时间，令 \(B'=C+B/2,\ D'=D+B/3\)。空间改用 \(B'-D',\,2B'-B,\,3D'-B\)。换基矩阵和新三列分别为
\[
 \begin{pmatrix}0&-1&-1\\1&2&0\\-1&0&3\end{pmatrix},\qquad
 (Y/6,1,-1),\quad(0,2,0),\quad(0,0,3).                          \tag{6}
\]
行列式为一，纯 \(B\) 的系数为 \((6,-3,2)\)。\(x\) 时间插入仍为 \(\theta B\)。去除该插入后辅助长热时为 \(Y/6\)，横截面 \((x,2,3)\)，紧缝 \((0,1,-1)\)。此处四体积是 \(xY\)。

## 2　重切后的上端如何保持常数

这里列明 [Subarc §2](Subarc.md) 对 (4)、(6) 的应用。允许固定 \(q\) 及 \(s\in[3/4,5/4]\)，并令 \(x\) 在一附近。写空间为
\[
 (S,j_1s,j_2),\quad(0,q_1 s,0),\quad(0,0,q_2),\quad S=Y/Q,
 \quad A'=x q_1q_2s\,P(\infty,x,q_1s,q_2).
\]
本页只用 \((Q,q_1,q_2,j_1,j_2)=(1,1,1,0,0),(q,q,1,j_0,0),(6,2,3,1,-1)\)，末组 \(s=1\)。记无 \(x\) 插入的迹为 \(U\)，沿 \(x\) 的指数为 \(\nu_i\)，纯 \(B\) 周期整数为 \(L_i\)。固定 \(a_0=a_*/16\)。有
\[
 |U-h|+\sum_{L_i\ne0} e^{x\nu_i}
       \le C_Q\exp\{S\max(A',a_0)\},\qquad
 |Z_{\rm twist}-h|\le 2C_Q\exp\{S\max(A',a_0)\}.              \tag{7}
\]
常数可依赖固定形状范围和整数换基，不依赖 \(n,Y,\theta\) 或 \(\theta\) 的分母。第二式由第一式及纯周期整数展开。以下说明第一式所需的四步。

1. 三列矩阵等于
\[
 \operatorname{diag}(S,s,1)
 \begin{pmatrix}1&0&0\\ j_1&1&0\\ j_2&0&1\end{pmatrix}
 \operatorname{diag}(1,q_1,q_2).
\]
用 [#308 Transport G4](../physical-rootmarks308/Transport.md) 的转置、逆及普通正伸缩，从右往左构造。由 [Transfer (5)–(6)](../physical-rootmarks308/Transfer.md)，固定层和固定 \(S\) 的每个有限窗都能保有限群角色逆行配到单位截面的有限窗，目标窗与群阶无关。单位窗整数只有有限个，沿整除链在该清单上取单射模数，再用角色投影的细化相容性，得到每份根的真列整数。纯 \(B\) 的列系数为 \((Q,-Qj_1/q_1,-Qj_2/q_2)\)，始终为本原整数向量。此步没有要求全路径的代价对 \(S\) 一致。
2. 沿 \(S\) 时间，真缝只在紧截面。A277.2 的一时非零标记权与 [#313 N12](../physical-plateau313/Angle.md) 给相对矩形的绝对差 \(C_Qe^{(A'-\epsilon_Q)S}\)。矩形实迹扣 \(h\) 后，按 [Spectrum §2](../physical-coldgap319/Spectrum.md) 的截根与两次积分，至多 \(C_Q e^{S\max(A',a_0/2)}\)。[O1](../physical-plateau313/Odd.md) 用 \(r=\lceil S\rceil\)、乘子一和三个 \(x\) 热时 \(x,x+x/(2r),x+x/r\)，平台精确相消。\(A'\) 在紧段一致 Lipschitz，所得非零权粗界只多 \(C(1+S)^4\)。当 \(A'<a_0/2\) 已足够。
3. 当 \(A'\ge a_0/2\)，[CenterAudit (6)](../physical-peaklaw318/CenterAudit.md) 在矩形的固定小实频段给 \(|U_{\rm rec}(x+iu)-h|\le C_Q e^{S A'}\)。在略缩实段，带缝与矩形的差仍节省固定指数。两迹扣 \(h\) 后由实割线、固定步长的正二差、沿竖线积分两次，在稍大的复盘均有 \(e^{C_QS}\) 粗界。上下半盘两常数估计将差的节省保留到较短的实频段。因而 \(|U(x+iu)-h|\le C_Q e^{S A'}\)。以两份 \([-\eta,\eta]\) 均匀律的卷积在该段作平均，从零点的值相减，得到
\[
 \sum_i e^{x\nu_i}\big[1-\operatorname{sinc}^2(\eta\nu_i)\big]\le C_Q e^{SA'},
 \qquad \operatorname{sinc}(t)=\sin(t)/t .
\]
在零点取连续值。此式支付 \(|\nu_i|>1\) 的总权。
4. 余下 \(n_S=\#\{|\nu_i|\le1,\ L_i\ne0\}\)。仅动长轴一行，Transfer (5)–(6) 中 \(g=1\)，两条紧边为 \(q_1s,q_2\)，左界一，线性系数 \(O_Q(1)\)。从 \(S\) 到 \(S-1\) 的倍率为 \((S-1)/(S-2)\)，源比较量 \(O_Q(S)\)，故保同一角色单射进固定宽窗。纯 \(B\) 的列系数不动，取足够大模数使源窗内每个非零整数仍非零，按角色内排序保留重数。由上一步对目标窗中 \(|\nu|>1\) 的估计，
\[
                 n_S\le n_{S-1}+C_Q e^{(S-1)A'} .
\]
迭代至 \(S/2+O(1)\) 后以第二步粗界起算，因 \(A'\ge a_0/2\) 几何求和给 (7)。所有这些迭代中 \(x,s\) 均不改动。

因此 \(F_n\) 的实上端始终来自 \(x\) 轴的 (7)。若直接以 \(y\) 时间全迹取模再加 \(h\)，在短圆上会引入 \(h e^{-aY}\)。

## 3　双平移的指数余量

由 [#85 P3](../../2026-12-12/physical-thermal85/PRESSURE.md) 在一根无限横轴下先把长度三和一比较，再把长度二和一比较，
\[
\begin{split}
 P(\infty,1,2,3)
 &\le \tfrac19 P(\infty,1,2,1)+\tfrac89P(\infty,1,2,\infty)\\
 &\le \tfrac19(b+\Delta/4)+\tfrac89(c+d/4)
  = c+\tfrac13d+\tfrac1{36}\Delta .
\end{split}                                                     \tag{8}
\]
右端至少为 \(a/36\)，充分晚时 \(a\ge a_*/2\)，故 \(a_0/6\) 也受此界控制。紧段 Lipschitz 给 \(xP(\infty,x,2,3)\) 至多比 (8) 多 \(C|x-1|\)。用 (5) 和 (7) 的 (6) 形状，\(Y|x-1|\le MV_0\)，即得 (2)。两次支配都在同一张实际四体积的未减迹上实施，再统一减去 \(h\)。

## 4　只用一个半移的二阶差分

先给出 (1) 的定性证明，同时得到各余类的谱结构。第 6 节另有不经极限的定量证法。

任取一列参数并令 \(Y/T\to\tau>0\)。为使新增的热时全在有理表上，取 \(L=\lceil T\rceil\)，只读整数 \(k\) 的
\[
 s_k=1+k/L,\qquad F_n[k]=F_n(s_k),\quad H_n[k]=H_n(s_k),
 \qquad\kappa=\tau a_*,\quad \rho=e^\kappa>1 .
\]
每个固定 \(k\) 只在充分晚时使用。允许暂取有理 \(x,Y,\theta\)，实数情形在第 7 节处理。对 \(s\in[3/4,5/4]\)，由 (7) 的普通形状、紧段 Lipschitz 性和 \(q s\ge1\) 时的压强单调性，
\[
 \begin{split}
 |F_n(s)|&\le C\exp(CY|s-1|),\\
 |H_n(s)|&\le C_q \exp(aY(s-1)).
 \end{split}                                                     \tag{9}
\]
确实 \(sx P(\infty,x,qs,1)\le s xP(\infty,x,1,1)\le sa+C|x-1|\)，且 \(a_0/q\le sa\)。\(CY|x-1|\) 已付入常数。第二条的常数可以随固定的 \(p,q\) 变动。它对所有 \(k\) 用同一数，允许晚层起点随 \(k\) 变动。

选子列使各整数 \(k\) 上的 \(F_n[k],H_n[k]\) 收敛至 \(F[k],H[k]\)。由 (9)
\[
       |F[k]|\le C e^{C|k|},\qquad |H[k]|\le C_q \rho^k
                       \quad(k\in\mathbb Z).                    \tag{10}
\]
要点是负整数方向也有第二条。以下 \(t_j=e^{\xi_j/L}>0\)，
\(w_j=e^{\xi_j-aY}\)，\(g(t)=t+t^{-1}-2\ge0\)，
\(\nabla^2 f[k]=f[k+1]+f[k-1]-2f[k]\)。取两份正测度
\[
 \mu_n=\sum_j(1-\chi_j)w_j\delta_{t_j},\qquad
 \sigma_n=\sum_j g(t_j)w_j\delta_{t_j}.
\]
由 (3) 逐项得
\[
 \begin{split}
  \int t^k\,d\mu_n&=F_n[k]-H_n[k],\\
  \int t^k\,d\sigma_n&=\nabla^2 F_n[k],\qquad 0\le g\mu_n\le2\sigma_n,\\
  \int t^k\,d(\sigma_n-g\mu_n)&=\nabla^2 H_n[k].
 \end{split}                                                     \tag{11}
\]
第二行的二差精确消掉 \(h\)，第三行的测度为 \(\sum_j\chi_j g(t_j)w_j\delta_{t_j}\)。这并不要求带号测度的各项同号。

两份正测度的零阶与正负一阶矩有界，故在 \((0,\infty)\) 上紧。取共同弱极限 \(\mu,\sigma\)。对每个固定 \(k\)，再用 \(k\pm1\) 两阶的上端删去两端尾部，全部整数矩都传到极限。\(g\mu_n\) 的矩用三个相邻整数矩传递。由 (10)–(11)，两份极限正测度的整数矩至多 \(C_q e^{C_q|k|}\)。对正、负大阶各用一次正性，可知两者都支撑于 \((0,\infty)\) 内的一段紧区间。测度不等式 \(g\mu\le2\sigma\) 也保留。有限层没有统一紧支撑的要求。

**带号整数矩的支撑。** 若实有限带号测度 \(\zeta\) 紧支撑于 \((0,\infty)\)，满足
\(\left|\int t^k\,d\zeta\right|\le K \rho^k\) 对每个 \(k\in\mathbb Z\) 成立，则 \(\zeta\) 支撑于 \(\{\rho\}\)。先推到 \(u=t/\rho\)，记像测度为 \(\zeta'\)。正整数矩与零阶矩 \(m_j\) 有界，故
\[
            \int\frac{d\zeta'(u)}{z-u}
                   =\sum_{j\ge0}\frac{m_j}{z^{j+1}}
\]
在足够大模长成立，右边在 \(|z|>1\) 全纯。由上半平面的唯一性，在 \(z=x+i\varepsilon,\ x>1\) 等式成立，右边的虚部随 \(\varepsilon\downarrow0\) 在 \(x>1\) 的任意紧段一致趋零。将左边虚部乘 \(-1/\pi\) 后对支撑于 \((1,\infty)\) 的连续紧支撑函数积分，Poisson 核近似单位给出该函数对 \(\zeta'\) 的积分为零。对 \(1/u\) 同做，负整数矩排除 \(u<1\)。这一步只对紧支撑的极限测度使用。

对 \(\sigma-g\mu\) 用上段，所需矩界由 (10) 的 \(\nabla^2 H[k]\) 给出。因此某个实数 \(A_p\) 满足
\[
 \sigma-g\mu=A_p g(\rho)\delta_\rho,\qquad
 H[k]=A_p\rho^k,\qquad F[k]=\int t^k\,d(\mu+A_p\delta_\rho).
                                                                    \tag{12}
\]
确实 \(g(\rho)>0\)，第一式给第二式的二差。两者的仿射余项在 \(k\to-\infty\) 趋零，只能恒零。最后一式由第一行 (11) 得到。

**负系数也受控。** 由 \(g\mu\le2\sigma\) 在 \(\{\rho\}\) 上比较，得 \(\mu\{\rho\}+2A_p\ge0\)。于是
\[
               \nu=\mu+A_p\delta_\rho\ge0,\qquad
               \nu\{\rho\}\ge |A_p|,\qquad F[0]\ge |H[0]| .
                                                                    \tag{13}
\]
这里不曾把正核的逐点正性直接传给扣平台的迹。只用 \(q=2\) 即可。若 (1) 第一式失效，选负部有固定正下端的移动参数列，提取到 (13) 得矛盾。代 \(\theta=u/(Y\sqrt T)\) 后，[B1](../physical-peaklaw318/Below.md) 中的标量扣平台读数正是此处的 \(G_\theta\)，从而得到 (1) 第二式。先固定正倍长，未取 \(\tau\to0\) 与物理层的联合极限。

## 5　任意固定模数的旁观热谱

可以在上节同一子列对可数个固定有理平移角一起提取。每个 \(p/q\notin\mathbb Z\) 先约为最简，写 \(A_{p/q}\) 代替 \(A_p\)。\(F[k]\) 的正测度 \(\nu\) 由其整数矩唯一确定，因任意两只候选紧支撑之并仍紧，多项式在那里稠密。它与选取哪个非平凡角色无关。用实变量 \(w\) 替换 \(k\) 后，(12) 的极限在每个实紧段上一致成立。具体地，(11) 左端两只正测度的 \(\int t^w\) 用稍宽正负整数矩控制两端，故对实紧段一致收敛。对 \(H_n(1+w/L)\) 用同样步长一的二差。任一移动 \(w_n\to w\)，可把 \(w_n+\mathbb Z\) 的值再对角取限，(9) 和二差给该格点列唯一的值 \(A_{p/q}\rho^{w+k}\)，仿射项照旧在负端消去。故对原子列局部一致成立。\(L/T\to1\) 容许换成 \(1+w/T\)。

记 \(r=\log t\)，\(\widehat\nu\) 为 \(\nu\) 在此映射下的像。固定 \(q\ge2\) 和余类 \(l\bmod q\)，按 (3) 的真实角色定义
\[
 R_{n,l}(w)=e^{-aY}\left[\sum_{j:l_j\equiv l\ (q)}
                 e^{(1+w/T)\xi_j}-h\,\mathbf1_{l=0}\right].
\]
这里的 \(l_j\) 只给出 \(y\) 热时下的空间平移角色。有限 Fourier 反演给
\[
 \begin{split}
 R_{n,l}(w)&\longrightarrow
 \frac1q\int_{r\ne\kappa}e^{wr}\,d\widehat\nu(r)
                      +m_{q,l}e^{w\kappa},\\
 m_{q,l}&=\frac1q\left(\widehat\nu\{\kappa\}
             +\sum_{p=1}^{q-1}e(-pl/q)A_{p/q}\right)\ge0 .
 \end{split}                                                     \tag{14}
\]
共轭角色配对使系数为实。对每个 \(l\)，\(\nabla^2 R_{n,l}\) 是正测度的整矩，测度受 \(\sigma_n\) 支配（在 \(L\) 代 \(T\) 时）。极限由紧支撑上的矩唯一性确定。在 \(t=\rho\) 取原子得 \(g(\rho)m_{q,l}\ge0\)。细化模数后按投影相加，\(m_{q,l}\) 相容。故旁观轴热斜率 \(r\ne\kappa\) 的部分在每个固定模数上严格均分。\(l\ne0\) 时有真实正测度的弱极限，\(l=0\) 时这里对扣平台只声称变换与二差的结论。

还可沿 \(b\to b_*\) 的子列读出上端。固定层上，任意 \(y\) 热时的无插入迹沿 \(x\) 去缝后由普通矩形支配。令 \(y\) 热时趋无穷取最大指数，再用 P3 得
\[
 \max_j\xi_j\le xY P(\infty,x,Y,1)
       \le xY\big[P(\infty,x,\infty,1)+O(Y^{-2})\big].
\]
括号内首项与 \(b\) 相差 \(o(1)\)，可由固定大边近似与 P3 的一致误差证明。因此 \(\widehat\nu\) 支撑于 \(r\le\tau b_*\)。确实 \(\mu,\sigma\) 均继承该上端，若 \(\tau b_*<\kappa\)，(12) 给 \(A_{p/q}=0\)。这时 (14) 的全部质量都均分。一般情形不把 \(r=\kappa\) 的质量认作某一个真实整数，也不将旁观热轴换作原 \(x\) 热轴。

## 6　有限层的指数下端和旁观热谱筛选

本节加强 (1)。以下常数可依赖 \(m,\tau_0,M,V_0\)。用热时多项式先证明
\[
 \boxed{\qquad G_\theta(Y)\ge -C e^{-\epsilon Y}
                  \qquad(\theta\in\mathbb R).\qquad}            \tag{15}
\]
\(\epsilon>0\) 不要求 \(\Delta+d\) 有正下端。再用另一个多项式在 \(r=\kappa\) 以下给出 (14) 的有限层版本。

**公共热时估计。** 取 \(\beta>0\) 固定，记 \(z_j=e^{-\beta\xi_j/Y}\)，
\(r_0=e^{-\beta a}\)，\(P(z)=\sum_{i=0}^{D_P}p_i z^i\)，
\(\|P\|_r=\sum_i |p_i|r^i\)。此节 \(P(z)\) 仅表示多项式。若
\(D_P\beta/Y\le1/4\)，由 (9) 直接得
\[
 \left|e^{-aY}\left[\sum_j\chi_j e^{\xi_j}P(z_j)-hP(1)\right]\right|
     =\left|\sum_i p_i H_n(1-i\beta/Y)\right|
     \le C_q \|P\|_{r_0}.                                      \tag{16}
\]
每次只移 \(y\) 热时，原 \(x,Y,\theta\) 均不动，重切截面中 \(q(1-i\beta/Y)\ge3/2\)。\(hP(1)\) 使用未加绝对值的系数和。

沿 \(x\) 去缝，时长 \(s=1/2\) 的 \(Z_0\) 至多为普通全迹。由 A277.2 及 \(\log(2+h)=O_m(T)=O(Y)\)，充分晚时 \(\sum_j e^{\xi_j/2}\le e^{K Y}\)，可取 \(K\ge1\)。选 \(R>4(K+3)\)，令 \(B=e^{\beta R}\)。若另有 \(\|P\|_1\le e^Y\)，则
\[
       \sum_{\xi_j<-RY} e^{\xi_j}(1+|P(z_j)|)
       \le (1+\|P\|_1)e^{-RY/4}\sum_j e^{\xi_j/2}
       \le 2e^{-2Y}.                                           \tag{17}
\]
这里按 \(1-i\beta/Y\ge3/4\) 逐项估计。尾部使用全迹，上端已由 \(-RY/4\) 支付。

**固定半周。** 取 \(p/q=1/2\)，\(\beta=3/a_*\)，
\[
 P(z)=(1-(1-z)^2/B^2)^N,\qquad N=\lfloor \gamma Y\rfloor.
\]
选固定小 \(\gamma>0\) 使 \(2\beta\gamma\le1/4\)，
\(\gamma\log(1+2/B^2)\le1\)。对 \(0\le z\le B\) 有 \(0\le P(z)\le1\)，且 \(P(1)=1\)。系数绝对和的乘积界给 \(\|P\|_1\le(1+2/B^2)^N\) 以及
\[
 \|P\|_{r_0}\le
 \left(1-\frac{1-2r_0-r_0^2}{B^2}\right)^N\le C e^{-\epsilon Y},
 \qquad r_0\le e^{-3/2}<\sqrt2-1 .
\]
由 (16)–(17) 得
\[
 F_n(1)
   =e^{-aY}\sum_{\xi_j\ge-RY} e^{\xi_j}
             \Big[(1-P(z_j))+(1-\chi_j)P(z_j)\Big]
                          +O(e^{-\epsilon'Y}).                  \tag{18}
\]
两项均非负，得 (15)。这个证明没有把两个指数分别按 \(h e^{-aY}\) 的代价估计。它也适用于每个固定的非平凡 \(p/q\)。

**任意固定模数的筛选。** 固定 \(0<\delta<a_*/4\)。存在同一实多项式 \(P=P_n\)，满足 (16)–(17) 的条件、\(P(1)=1\) 和 \(0\le P(z)\le1\) 于 \([0,B]\)，另有
\[
 \begin{split}
 \|P\|_{r_0}&\le Ce^{-\epsilon_\delta Y},\\
 1-P(e^{-\beta t})&\le C t^2e^{-\epsilon_\delta Y}
                                      &&(-R\le t\le a-\delta),\\
 P(e^{-\beta t})&\le C e^{-\epsilon_\delta Y}
                                      &&(t\ge a-\delta/3).
 \end{split}                                                     \tag{19}
\]
这里 \(t=\xi/Y\)，对应 (14) 的热斜率是 \((Y/T)t\)。取足够大固定 \(\beta\) 使 \(e^{\beta\delta/3}\ge 128\)，沿用 \(R\)，按此 \(\beta\) 重取 \(B=e^{\beta R}\) 和 \(D=\lceil B\rceil\)。置
\[
 U(z)=1-(1-z)^2(1-z/B)^{2D},\quad
 \lambda=e^{-\beta(a-2\delta/3)},\quad
 N=\lfloor\gamma Y\rfloor,\quad h_0=\lceil N\lambda/4\rceil,
 \qquad
 P(z)=\sum_{i=h_0}^N {N\choose i} U(z)^i(1-U(z))^{N-i}.
\]
\(h_0\) 为整数阈值，与平台 \(h\) 无关。充分晚时 \(0<\lambda\le 1/2\) 且有固定正下端。对 \(0\le z\le1\)，有 \(z\le U(z)\le1\)。对 \(1\le z\le B\)，
\((1-z)^2(1-z/B)^{2D}\le (z-1)^2 e^{-2z}\le e^{-4}\)。
故 \(0\le U\le1\) 且 \(U(1)=1\)。固定 \(D,\beta,B\) 后，取 \(\gamma\) 充分小使
\((2+2D)\beta\gamma\le1/4\) 和
\(\gamma\log(1+2\|U\|_1)\le1\)。后者给 \(\|P\|_1\le e^Y\)。

令 \(r_+=e^{-\beta(a-\delta/3)}\le\lambda/128\)。由常数项消失，
\[
 \|U\|_{r_+}\le(1+r_+)^2(1+r_+/B)^{2D}-1
       \le e^{6r_+}-1\le7 r_+,\qquad
 \|P\|_{r_+}\le 2^{-h_0}(1+3\|U\|_{r_+})^N .
\]
因为 \(21/128<(\log 2)/4\)，右侧指数小，给 (19) 首末两式。若 \(-R\le t\le a-\delta\)，则 \(e^{-\beta t}\ge\lambda\)，有 \(U\ge\lambda\)。在二项分布的下尾至少有一次失败，先对该位置取并，再对其余 \(N-1\) 次试验的成功数 \(J\) 用 \(2^{-J}\) 得
\[
       1-P\le N(1-U)\,2^{h_0}(1-U/2)^{N-1}
              \le C t^2 e^{-\epsilon_\delta Y}.
\]
最后用 \(1-U\le(1-e^{-\beta t})^2\le C_{\beta,R} t^2\)。这给 (19)。其中的 \(t^2\) 使低侧误差能由 (11) 的二差支付，因为
\(g(e^{\xi/L})\ge(\xi/L)^2\) 且 \(Y/L\) 有正下端。

对 \(l\bmod q\) 写
\[
 W_l=e^{-aY}\left[\sum_{\substack{\xi_j\ge-RY\\ l_j\equiv l\ (q)}}
                   e^{\xi_j}P(z_j)-h\,\mathbf1_{l=0}\right].
\]
所有非平凡角色先约为最简后用 (16)、(17)、(19)，由有限 Fourier 反演
\[
     W_l=\frac1q\sum_{l'=0}^{q-1}W_{l'}+O_{q,\delta}(e^{-\epsilon_\delta Y})
         \qquad (l\bmod q).                                    \tag{20}
\]
\(l\ne0\) 时 \(W_l\ge0\)，故每个 \(W_l\) 的负部都指数小。未滤波的对应余类再加回的是非负权，因而也有相同下端。式 (20) 中的误差对固定 \(q\) 使用。过渡段 \(a-\delta<t<a-\delta/3\) 仍保留真实多项式权，没有将该式改成硬截断，也没有给出随 \(q\) 增长的一致前因子。

**再加一根短轴的任意周数。** (9)–(20) 还允许 \(X=(x,\theta Y,0,\omega)\)，\(\omega\in\mathbb R\)。此时 \(G_\theta\) 改成
\[
  e^{-aY}\left[\sum_i e^{x\mu_i(Y)} e(k_i\theta+k_{z,i}\omega)-h\right]
                    \ge -C e^{-\epsilon Y}.                    \tag{21}
\]
沿 \(y\) 读的空间仍为 \(X,B,D\)，与 \(s\) 无关。在 (4) 的 \(x\) 热时读法中，保留纯 \(B\) 和纯 \(D\) 两轴的标记。它们的列系数为 \((q,-j_0,0)\)、\((0,0,1)\)，均不随 \(S\) 移动。把 (7) 的非零权取两者之并，逐轴用 O1 和同一个 Transfer 窗，常数至多增加固定倍数。去掉 \(x\) 的两个插入后，辅助迹与 §2 相同。(17) 的半时总迹也可沿 \(x\) 一起去缝。于是 (18) 的证明给 (21)，与 \(\omega\) 的分母无关。这里未动 \(z\) 时间，双平移的 (2) 仍只用于 \(\omega=0\)。这给 [#319 Sign](../physical-coldgap319/Sign.md) 所用两角的标量扣平台下端，不主张同样精度适用于它的硬窗。

## 7　实表、量词与复算范围

1. 先在每层有限有理清单上证明各个切口的等式。沿 \(y\) 时间的标量谱在正半轴绝对可和，故 (3)、(9)、(16) 的实 \(s\) 可用同一空间的有理热时逼近，\(\beta\) 和 \(Y\) 不必公度。每个物理层使用的多项式次数和新热时个数都有限，先在该层取得实表，才讨论 \(N\asymp Y\)。
2. 对 (1)、(2)、(15)，固定有理角时 \(Y\) 的连续性可在 \(x\) 时间用 Transfer (5)–(6) 的有限角色有序根与半时删尾得到，\(x\) 的连续性直接来自正时可和性。固定实长后对 \(\theta\) 用真实整数 Fourier 级数的绝对可和性。各层可先选相容有理逼近使所读标量误差任意小，允许稍扩 \(Y/T,v\) 的固定范围。旁观频谱 (14)、(20) 若仅在相容有理菜单保留 \(y\) 谱，按其有理实现和进一步提取理解。没有由原角标量的连续性凭空识别另一空间的逐根整数。
3. \(\theta\) 均为原纯周期 \(Y\) 的周数，只有 (21) 的扩展另带 \(\omega D\)。\(q\) 为固定旁观平移分母，\(\theta\) 的分母无须有界。原峰 \(T\) 与 \(Y/q\) 没有交换。\(h\) 在增减热时或重切时不重选。指数精度适用于标量扣平台，不直接转移到 [B4](../physical-peaklaw318/Below.md) 的逐根硬删窗。
4. 以上限制以既有 Wilson 前件为条件。没有重证普通 S1 或排除全零堆积，未推出严格正扩散或指定相质量隙。下端不是对实角绝对值的衰减上端。

从本目录运行 `python3 -IB doublecheck.py`，只用标准库。共 43,598 项检查，其中换基和纯周期 15,606 项，压强系数 1,331 项，二差和带号矩 460 项，角色与约分 24,720 项，热时多项式及平台相消 1,465 项，本地链接 16 项。有限有理例只排查代数符号、分母和索引，极限支撑、解析估计与 Wilson 输入仍由上文证明或所引前件承担。
