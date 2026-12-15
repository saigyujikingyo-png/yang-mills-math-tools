# 原 Wilson 小立方空间的下端可去掉对数损失

设 \(G\) 为允许的紧矩阵群，李代数紧简单且非阿贝尔，允许 \(G\) 非连通。令 \(C=\ker\operatorname{Ad}=C_G(G^\circ),\ \Gamma=G/G^\circ,\ p:G\to\Gamma\)，记
\[
  \mathcal F=\{f\in C^3:[f_i,f_j]=1\}/G,\qquad
  \nu_G=|\mathcal F|,\qquad
  m=\#\operatorname{im}\{\mathcal F\longrightarrow\Gamma^3/\Gamma\}.
\]
商均按同时共轭。未要求所有有限商中的交换三元组都可交换提升。\(C\) 的李代数为零且 \(C\) 紧，所以这两个整数均有限。对充分小的物理立方空间 \(u^3\)，令 \(H=\log(1/u)\)，按重数从真空首根起数，减去首能，缺位取正无穷。沿用 [ALL](../physical-irfork105/ALL.md) 和 [TRANSFER](TRANSFER.md) 所列纸面输入，则有
\[
 \boxed{\quad u E_{m+1}(u)\ge \exp[-C_G'\sqrt H].\quad}            \tag{11}
\]
此外对每个 \(\eta>0\)，充分小的 \(u\) 有
\[
 \boxed{\quad u E_{\nu_G+1}(u)\ge\exp[-\eta\sqrt H].\quad}         \tag{12}
\]
式 (12) 仅使用固定形状及辅助长格角代价。若另采用 [物理多段稿 (24)](../physical-segments105/TRANSFER.md) 和该稿矩阵输入，则有更精确的 \(H^{-1/3}\) 量级，见 [PRODUCTS](PRODUCTS.md)。式 (11) 涵盖 \(m<\nu_G\) 时尚在最低簇内的根。

## 1　起点可以只选空间在 \(C\) 的图

沿用 [TRANSFER §1](TRANSFER.md) 的 \(K,A,B,\Pi,\pi,\xi,\mu_z,r_z,\epsilon,h,\ell,n\)。由 R91 的 [SUFFIX §7](../../2026-12-13/physical-renorm91/SUFFIX.md) 与 [SCALING](../../2026-12-13/physical-renorm91/SCALING.md) 有
\[
        h=a_p+c_G\log(R/u),\qquad \epsilon^{-1}/\sqrt H\to\sqrt{c_G}.
\]
以下先在每个 \(h\) 对充分大的原格 \(N\) 证明，常数对该尾一致。

从一开始把 SLICE 的有限覆盖选为下述形式。所有空间在 \(C^3\) 的交换四元组构成紧集。先用中心在此集内的图及内半径的一半覆盖它。余下的交换四元组构成紧集，能用有限个**闭图也不遇到该集**的内图覆盖。对后一类图，在 \(C(Y)=0\) 的参数上，
\[
    d_s(g,Y)=\max_{i\le3}\|\operatorname{Ad}(\exp Y_i\,g_i)-I\|_{\rm op}
\]
有统一正下端。故选某个固定 \(\sigma_0>0\)，对每个 \(0<\sigma\le\sigma_0\)，若 \(h\) 足够大，起点满足
\[
             d_s<2\sigma,\qquad C(Y)\le\epsilon\sqrt{K_0\ell},      \tag{13}
\]
则必能从第一类图取得。这里起点存在性的上估只在初选的内图上进行，后添的图仅用于下估。第一类图中 \(\operatorname{Ad}g_i=I\) 对 \(i\le3\) 成立，\(\operatorname{ad}\) 在李代数上单射，小球中指数有有界逆微分，故
\[
                         |Y_s|\le C_1\sigma .                     \tag{14}
\]
覆盖和 \(C_1\) 均在选择 \(\sigma\) 之前固定。

取 \(q=m+1\) 或 \(q=\nu_G+1\)。设 \(K\) 第 \(q\) 根为 \(\rho_q\)，\(\Delta=1-\rho_q\)。若缺位或 \(\Delta\ge h^{-10d_0-10}\)，所需估计已有。以下设反面。按 [ALL §1、(65)](../physical-irfork105/ALL.md) 的球帽构造取 \(q\) 个非负单位试函数 \(u_i\)，两两支集不交，且
\[
          \langle u_i,(I-K)u_i\rangle\le C_q\Delta .
\]
令 \(D_i=\{u_i\ge\lambda \sqrt F\}\)，\(\lambda=h^{-d_0-2}\)。在 \(\{F=0\}\) 任意定义，此处有限格 \(F>0\)。则 \(\|1_{D_i^c}u_i\|_2\le\lambda\)。

按 [OPEN (59)](../physical-irfork105/OPEN.md)、[TWIST (62)](../physical-irfork105/TWIST.md) 和 [ALL (66)–(68)](../physical-irfork105/ALL.md)，对每个固定 \(\sigma\) 及充分大的 \(h\)，存在初选图内点 \(z_i=(g,Y)\) 满足 (13) 和
\[
                             \mu_{z_i}(D_i)\ge h^{-d_0-2}.          \tag{15}
\]
复核这一步的原片、粗片联合误差及限序见 [AUDIT §2–3](AUDIT.md)。它只使用每个固定 \(\sigma\) 的严格范数损失，绝未假定该误差对随 \(h\) 变化的 \(\sigma\) 一致。

## 2　近交换李代数元的移动距离

对任一固定紧李代数 \(\mathfrak l\) 及固定元组个数，存在常数 \(C_\mathfrak l\) 使
\[
       \inf_{[Z_i,Z_j]=0}|Y-Z|
                     \le C_\mathfrak l\left(\sum_{i<j}|[Y_i,Y_j]|^2
                                                   \right)^{1/4}. \tag{16}
\]
给出自足证明。对李代数维数归纳。先分掉李中心，把其坐标原样加入答案。若中心非零，正交补为维数更小的理想，可直接归纳。余下设中心为零，用齐次性只看单位球面。对固定交换单位元组 \(L\)，记 \(\mathfrak m\) 为其共同中心化李代数，维数严格小于 \(\dim\mathfrak l\)。取
\[
  \mathscr O=\{([X,L_i])_i:X\in\mathfrak l\},\qquad
  W=(\mathscr O\oplus \mathfrak m^{\,4})^\perp
\]
（以四元组示意）。在共同伴随作用后，邻近点可写成 \(L+v+w\)，其中 \(v\in\mathfrak m^4,\ w\in W\)。这是将 \(X\) 限于 \(\mathfrak m^\perp\) 后在原点应用逆函数定理。

括号映射在 \(L\) 处的微分 \(D_Lw=([L_i,w_j]-[L_j,w_i])_{i<j}\) 在 \(W\) 上单射且像正交于 \(\mathfrak m^6\)。将交换反对称算子 \(\operatorname{ad}L_i\) 同时酉对角化，非零联合频率 \(\theta\) 上该微分等于乘 \(\mathrm i\theta\) 作外积，核恰为该频率的轨道方向。零频率对应 \(\mathfrak m^4\)，故得所述单射。括号展开的纯 \(v\) 项 \([v_i,v_j]\) 留在 \(\mathfrak m\)，其余非线性项至多 \(C(|v|+|w|)|w|\)。在小图中投影到 \(D_LW\) 并吸收误差，得
\[
                   |w|\le C C(Y),\qquad C(v)\le C C(Y).
\]
由归纳将 \(v\) 移到 \(\mathfrak m^4\) 中的交换元组，距离 \(O(\sqrt{C(Y)})\)。加回 \(L\) 后仍然交换。所有交换单位元组由有限个这类邻域覆盖，球面余下的闭集上 \(C(Y)\) 有正下端，此时取零元组即可。证毕。

应用 (16) 于 (13) 的每个 \(\mathfrak k\)，得到严格交换元组 \(Y^*\)，满足
\[
        |Y-Y^*|\le C(\epsilon\sqrt\ell)^{1/2}
                    =O(h^{-1/4}\ell^{1/4}).                        \tag{17}
\]
在从 \(Y\) 到 \(Y^*\) 的直线上，括号向量按端点线性插值后只差
\(-t(1-t)([Y_i-Y_i^*,Y_j-Y_j^*])_{i<j}\)，故整段 \(C\le C'\epsilon\sqrt\ell\)。这是 (16) 的平方根指数发挥作用的地方。单靠最近距离趋零并不能沿直线保证这条上端。已给图半径留余量，故整段在合法图内。

## 3　只有短段使用原逆幂阈值

对一个 \(D_i\) 从 [GAP §2、§4](../physical-irfork105/GAP.md) 的递增链开始。为避免式中下标冲突，写 \(D^{(0)}=D_i\) 并令
\[
  k(x,y)=K(x,y)/\sqrt{F(x)F(y)},\qquad
  D^{(j+1)}=D^{(j)}\cup
     \left\{x:\int k(x,y)1_{D^{(j)}}(y)d\xi(y)\ge \tau\right\}.
\]
取 \(a_0>d_0+6\)，把 (52) 用到 (17) 的整条线段上，允许对该步骤增大 \(K_0\) 再选 \(a_1\)。令 \(\tau=h^{-a_1-d_0-2}\)。由 \(k^2(x,y)\le A k(x,y)\) 得每步真实流量不超过 \(A\tau/B\)。故按 (51)–(54)，每走一段 \(\epsilon n^{-C_2}\) 只需 \(O(n^C\ell)\) 步。由 (15)、(17)，在
\[
          j_i\le C\left(1+\frac{|Y-Y^*|}{\epsilon}\right)n^{C'}
                         \le C h^{1/4}\ell^{C''}                  \tag{18}
\]
步后，\(\mu_{z_i^*}(D^{(j_i)})\ge1-h^{-a_0}\)，其中 \(z_i^*=(g,Y^*)\)。参数球的质量只需 \(h^{-C}\)，无需把剩余误差乘到最终概率中。

在 \(L^2(dx)\) 上令 \(Q=(I+K)/2\)，由上述链的定义逐步得到
\[
           Q^{j_i}u_i\ge\lambda (\tau/2)^{j_i}\sqrt F\,
                                  1_{D^{(j_i)}} .
\]
结合 [TRANSFER (6)](TRANSFER.md) 可取 \(\gamma_i>0\)，满足
\[
  \mu_{z_i^*}\{Q^{j_i}u_i\ge\gamma_i r_{z_i^*}\}\ge3/4,\qquad
  -\log\gamma_i\le C h^{1/4}\ell^C=o(\sqrt h).                     \tag{19}
\]
可直接取 \(\gamma_i=\lambda(\tau/2)^{j_i}/(M_0\sqrt A)\)。各项常数均可先于 \(\sigma\) 固定，充分大的 \(h\) 门槛可依赖 \(\sigma\)。

## 4　沿平坦背景走长段

每个 \(z_i^*\) 先沿 \(tY^*\)，\(1\ge t\ge0\)，走到图中心。四个分量全程严格交换。按 [TRANSFER (7)–(8)](TRANSFER.md)，步长只看**空间**坐标。因此这段至多用
\[
       1+|Y_s^*|/\epsilon\le 1+C_1\sigma/\epsilon
                                    +C h^{1/4}\ell^{1/4}
\]
步，包括 \(|Y_s^*|=0\) 时改变时间参数的一步。由 TRANSFER §4.2 再用一步到 \((f,1)\)，其中 \(f\in C^3\) 是原中心的空间三元组。所需中心选项固定有限。

对 (11)，因为有 \(m+1\) 个 \(i\)，存在 \(i\ne j\) 的空间中心 \(f,f'\) 在 \(\Gamma^3/\Gamma\) 中有同一像。先共轭 \(f'\) 使像逐分量相同，换图用 TRANSFER §4.1。于是 \(f_a^{-1}f'_a\in C\cap G^\circ=Z(G^\circ)\)。可取一个极大交换李子代数 \(\mathfrak t\) 及三个 \(X_a\in\mathfrak t\) 使 \(f_a\exp X_a=f'_a\)，理由见 ALL §3。故
\[
                     (f_a\exp(tX_a))_{a\le3},\quad 0\le t\le1
\]
是严格交换的空间路径，时间元保持一。路径上每个固定中心 \(t_0\) 可用 \(Y_a=(t-t_0)X_a,\ Y_4=0\) 的图坐标，因为 \(X_a\) 与全部中心元交换。用有限张这样的内图覆盖，分点取得相邻内图都包含，按 TRANSFER §4.1 换图。全部可能端点有限，所用图、分点和总长度上端均固定。故中间这段至多 \(C+C/\epsilon\) 步。

对 (12)，因为有 \(\nu_G+1\) 个 \(i\)，能选取 \(i\ne j\) 的空间中心本身在 \(G\) 中同时共轭。前段之后只需换图，无须中间的空间路程。综上，从 \(z_i^*\) 经中心到达 \(z_j^*\) 的长段步数 \(L_*\) 满足
\[
 \begin{array}{ll}
 q=m+1:&L_*\le C/\epsilon,\\
 q=\nu_G+1:&L_*\le C_2\sigma/\epsilon+O(h^{1/4}\ell^{1/4}+1).
 \end{array}                                                       \tag{20}
\]
其中 \(C_2\) 不随 \(\sigma\) 变，因所有图在选 \(\sigma\) 以前固定。

## 5　真实正核相乘并回到有序根

从 (19) 的 \(i\) 端出发，沿 (20) 反复应用 [TRANSFER (5)](TRANSFER.md)，取有限图上共同的 \(0<\theta<1\) 为 \(Q\) 的步进乘子。于是
\[
 \mu_{z_j^*}\{Q^{j_i+L_*}u_i\ge\gamma_i\theta^{L_*}r_{z_j^*}\}\ge3/4 .
\]
与 (19) 的 \(j\) 端取交，至少剩 \(1/2\) 的同一测度质量。令 \(J=j_i+L_*+j_j\)。自伴性和两函数正交给
\[
 \frac12\gamma_i\gamma_j\theta^{L_*}
    \le\langle u_j,Q^J u_i\rangle
    =-\langle u_j,(I-Q^J)u_i\rangle
    \le \frac{J}{2}\, C_q\Delta .                                 \tag{21}
\]
最后用 \(0\preceq I-Q^J\preceq J(I-Q)\) 和二次型 Cauchy。所有指数小量仅来自真实 \(Q\) 上的正传播。中间的高斯估计和条件交换只用于每一步较大事件的判别，故无 \(O_\infty(h)\) 加性尾淹没 (21) 左端的问题。

取对数，用 (19)、(20)，得到第一种情形 \(-\log\Delta\le C\sqrt h\)，第二种情形 \(-\log\Delta\le C_3\sigma\sqrt h+o_\sigma(\sqrt h)\)。若试函数已经满足第 1 节的粗下端，则同样成立。在固定 \(h\) 先送 \(N\to\infty\)，原格有序根满足 \(-2\log\rho_q\to uE_q(u)\)，包含逃逸到无穷的情形。因 \(-\log\rho_q\ge1-\rho_q\)，第一种得到 (11)。第二种在此之后任取小的固定 \(\sigma\)，得到 (12)。没有把 \(\sigma\) 和 \(h\) 绑在同一极限里。

结合 [COUNT (70)](../physical-irfork105/COUNT.md) 可知小立方空间上零能重数恰为 \(m\)。连通时 \(m=1\)，即使某些交换三元组或四元组模空间不连通，也不影响这一步。\(G=SU(2)\) 给 \(m=1,\nu_G=8\)，\(G=SO(3)\) 给 \(m=\nu_G=1\)。两种数对一般群不能交换使用。
