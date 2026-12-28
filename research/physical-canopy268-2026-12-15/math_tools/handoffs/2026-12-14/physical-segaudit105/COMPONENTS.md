# 以分支群区分最低簇的各份热迹

在[两段与四段稿](../physical-segments105/TRANSFER.md) (18)–(24) 及[矩阵稿](../physical-matrixwell105/README.md) (M2) **逐个中心图**的固定正时间证明下，任意固定正有理空间形状 \(\mathbf a\)，对允许的全部紧矩阵群有
\[
 \boxed{\displaystyle u H^{1/3} E_\nu(u\mathbf a)=O_\infty,\qquad
 H=\log(1/u),\qquad
 \nu=\#\left(\{\text{两两交换的有序三元组 }f\in F^3\}/\!\sim_G\right) .}        \tag{A1}
\]
这里 \(\nu\) 指取同时共轭商后的基数，\(F=\ker\operatorname{Ad}\)，按重数从 \(E_1=0\) 起排能级。\(O_\infty\) 表小于 \(H\) 的每个固定负幂。结论包括 \(\operatorname{Ad}K_f\) 随类改变的情形。只对固定正时间调用矩阵极限。与 [CLUSTER (C1)–(C3)](../physical-matrixwell105/CLUSTER.md) 相比，下面特别处理非连通群上 \(K_f\) 的不同投影。

以下为独立纸面推导。所谓中心图均指 \(F\) 上的图，允许 \(F\) 并非全群中心。采用 [BANDS](../physical-segments105/BANDS.md) 的量词，先固定 \(H\)，再对所需各个有限时长令 \(N\) 充分大，所有随 \(H\) 的误差均在这样一个 \(N\) 尾部使用。以下不改原参数、原群和实际真空归一化，也不在原格插入新的规变分支测量。

## 1　用两段空弧控制带核长幂

记 [SEGMENTS (4)–(5)](../physical-segments105/SEGMENTS.md) 的首项为 \(R_y=a_y u_y v_y^*\)。需要一个比固定幂上端强的结论。可以对 \(G\) 作正的逐标签对角校正，取核 \(G_1\) 使
\[
      \|G_1^q\|_2=O(1)\qquad
        (q/H^{1/3}\text{ 位于固定正紧区间}).                         \tag{A2}
\]
下标 2 为 Hilbert–Schmidt 范数。全部闭环权不变。

在 [R91 DIAGONAL (J2)](../../2026-12-13/physical-renorm91/DIAGONAL.md) 证明的真实稳态空间，记 \(D=Q_{1/4}\)，\(X_y=M_y^{1/2}T_0D\)，\(Z_y=M_y^{1/2}T_1D\)。若仍用原 Haar 空间，先在右侧预合成相应等距同构。这里 \(Q_t\) 按单位段计时。则
\[
 C_y=X_y^* Z_y,\qquad \int X_y^*X_y\,dy=\int Z_y^* Z_y\,dy=Q_{1/2},
 \qquad \|Q_{1/2}\|=1,\quad \operatorname{Tr}Q_{1/2}\le H^C .
\]
取统一的严格正 \(\omega=O_\infty\) 使 \(\|C_y-R_y\|\le\omega a_y\) 于保留域 \(Y\)。在 \(Y\) 上令 \(P_y=X_y^*X_y+\omega a_y I\)，\(J_y=Z_y^*Z_y+\omega a_y I\)。原来的块 Gram 阵两非对角改成 \(R_y,R_y^*\) 只损失至多 \(\omega a_y I\)，故
\[
 \begin{pmatrix}P_y&R_y\\R_y^*&J_y\end{pmatrix}\succeq0,\qquad
 a_y^2\langle u_y,P_y^{-1}u_y\rangle\langle v_y,J_y^{-1}v_y\rangle\le1 .
\]
后式由两侧各乘逆平方根得到。置
\[
 \alpha_y^2=\langle u_y,P_y^{-1}u_y\rangle^{-1},\qquad
 \zeta_y=a_y/\alpha_y .
\]
皆可测，可先对逆算子加 \(l^{-1} I\) 正则后取极限。逐点有
\(\alpha_y^2 u_yu_y^*\preceq P_y,\ \zeta_y^2 v_yv_y^*\preceq J_y\)。
取 \(A_1\) 的列为 \(\alpha_yu_y\)，\(B_1\) 的行为 \(\zeta_yv_y^*\)。于是
\[
 \|A_1\|,\|B_1\|\le 1+O_\infty,\qquad
 \|A_1\|_2^2+\|B_1\|_2^2
    =\int_Y(\alpha_y^2+\zeta_y^2)dy\le 2\operatorname{Tr}Q_{1/2}+O_\infty .
\]
第一项积分按二次型作。第二项用 \(\alpha_y^2\le\|X_y\|_2^2+\omega a_y\)，同理估 \(\zeta_y^2\)，绝不对恒等算子取迹。

令 \(r_y=\zeta_y/\sqrt{a_y}\)，置 \(G_1(y,z)=\widetilde G(y,z)r_y/r_z\)。
[SEGMENTS (5)](../physical-segments105/SEGMENTS.md) 之前的**逐点**平方差给
\[
  |G_1(y,z)-(B_1 A_1)(y,z)|^2\le O_\infty\,\zeta_y^2\alpha_z^2 .
\]
因此误差的 Hilbert–Schmidt 范数为 \(O_\infty\)，且
\(A_1 B_1=\int_Y R_y\,dy=Q+O_\infty\) 也按此范数成立。对任意固定幂长度 \(q\)，各因子算子范数至多 \(1+O_\infty\)，逐项相减可得
\[
 \|G_1^q-B_1 Q^{q-1} A_1\|_2=O_\infty .
\]
而所用时长上 \(\|Q^{q-1}\|_2^2=K_N(2q-2)=O(1)\)，由 (22) 后的上端。证 (A2)。该方法没有把可极大的 \(r_y\) 当成有界相似变换。

## 2　把不同中心类写成同一核的群投影

写 \(P=G/G^\circ\) 为有限分支群，\(\pi:G\to P\)。\(G^\circ\) 由指数生成，故逐元交换 \(F\)。于是 \(P\) 在 \(F^3\) 上按共轭作用。取轨道代表 \(f\)，记 \(P_f=K_f/G^\circ\le P\)。平凡三元组记 \(\mathbf 1\)，\(P_{\mathbf 1}=P\)。

在每个单位带反射正中的片，由固定空间根点读三个轴向整圈。若分别距某个 \(f'_i\in F\) 不超过 \(2\beta^{-1/400}\) 且 \(f'\) 属于 \(f\) 的轨道，则将此带归入 \(E_f\subset Y\)。大 \(H\) 时最近元唯一。各集合不交且时间反射不变。用 \(\mathscr I_f(k)\) 表示 (18) 右侧**含** \(e_0^k\)、全部带均在 \(E_f\) 的普通圆积分，保留 \(\chi\) 和完整截断作用。下文只需
\[
     2\le k\le C H^{1/3}(1+\log H)^2 .                            \tag{A3}
\]
在 \(\chi=1\) 时，每个面离单位至多 \(h_1=H^{-1/2}\ell^{P_1}\)。特别
\[
                  k n^2 h_1=o(1).                                \tag{A4}
\]
所有面在 \(G^\circ\)，投影到 \(P\) 的场精确平坦。两个有标记片以固定根点的竖直边积联起后，各根圈的差至多 \(C k n^2 h_1\)，由对应时间矩形逐面填充。加两端到最近元的距离仍趋零。因 \(F\) 有限，搬运后的最近元逐个相同。故同一圆内不同类绝不共存。

对 \(E_{\mathbf 1}\) 上的带核 \(G_1(y,z)\)，在空段积分中再记一个值 \(a\in P\)。它是由前带正中至后带正中在固定空间根处沿时间正向边积的投影，带内两半由 \(y,z\) 决定。按这个值分出非负核 \(G_{1,a}\)，相加为 \(G_1\)。在 \(E_{\mathbf 1}\times P\) 用原带测度乘有限计数测度，定义
\[
 \widehat G((y,s),(z,t))=G_{1,s^{-1}t}(y,z),\qquad
 U_a w(y,s)=w(y,a^{-1}s),\qquad
 \Pi_L=|L|^{-1}\sum_{a\in L} U_a\quad(L\le P).
\]
核与每个 \(U_a\) 交换。以 \(I_a(k)\) 表示所有标记均平凡且从第一带正中固定根出发的时间整圈分支为 \(a\) 的积分，归一化与 \(\mathscr I_f\) 一样。则对 (A3) 有精确等式
\[
 \boxed{\displaystyle
    \mathscr I_f(k)=
    \sum_{f'\in P\cdot f}\ \sum_{a\in P_{f'}} I_a(k)
      =\operatorname{Tr}(\widehat G^k\Pi_{P_f}).}                  \tag{A5}
\]
第二等号直接展开正核。闭合项从 \(s\) 走到 \(a s\)，所以时间圈分支为 \(s^{-1}as\)。在 \(s\in P,a\in P_f\) 上求和并除 \(|P_f|\)，每个 \(s^{-1}f\) 正好计一次。对角校正因子沿时间圈相消。

第一等号的换元如下。

* 将时间原点放在第一带的正中。固定这一片实际最近的有序三元组 \(f'\)，其余片只限定轨道。沿时间绕一圈的矩形和 (A4) 给时间圈分支 \(a\in P_{f'}\)。空间整圈分支分别为 \(\pi(f'_i)\)，由不同连通分支的正距离可见。
* 在每一份平坦的 \(P\) 边赋值上作固定根规变，使所有不跨选定四条周期缝的边分支为一。可先在基本方盒内沿树取规变，绕小面平坦使它与内部路径无关。每根缝上的分支沿横向相同，恰是对应根圈分支。固定四根可交换分支后，原平坦赋值数总是 \(|P|^{\#\mathrm{站点}-1}\)，因为原赋值由各非根点树的规变逐一恢复。每个赋值在乘积 Haar 下的分支权为 \(|P|^{-\#\mathrm{边}}\)。逐点规变取任意提升至 \(G\)，根为一，余下各边仍为对应分支的独立概率 Haar。
* 此时空间缝边写作 \(V_e f'_i\)，\(V_e\in G^\circ\)。时间缝的代表可取任意 \(g\in\pi^{-1}(a)\)，它与全部 \(f'_i\) 交换。其他边都在 \(G^\circ\)。每个被读片的最近三元组都是 \(f'\)，因为沿时间根链至该片不跨缝，搬运属于 \(G^\circ\)。在三根空间缝边分别右删 \(f'_i\)。变换精确保持各分支内 Haar，把各片的最近元条件变成单位三元组条件，时间圈分支不变。逆变换按同一有序三元组右乘，因 \(a\in P_{f'}\) 仍落在原来的域。
* 被删的空间边因子构成取值在 \(\langle f'_1,f'_2,f'_3\rangle\) 内的平坦边场，且逐元交换剩余每一条边，包括时间缝。任一作用项的支集都能在无绕行局部方盒中抬起，在此方盒用这个有限子群的点规变消去全部被删因子。因此局部规变不变项、所有面弦及 \(\chi\) 完全相同。截断的实际三、四次原子与 loop 按十月 RG/PathActions 的 Bounds.invariant，正则项按 RG/Activities 的 RegularFamily.smooth 及 RG/Masks 的 Regular.sites、symmetry。带符号和平移平均保持逐项规变不变性。没有直接在整个环面上消去非平凡的绕行，也没有把 \(o(1)\) 的任意修正当成 \(O_\infty\)。

固定 \(f',a\) 后，所得积分恰是 \(I_a(k)\)。求和即得 (A5)。该计数允许不同的 \(f'\) 有相同的空间分支三元组，原域由实际最近元区分，逐 \(f'\) 单独换元。

## 3　用固定时长的矩排除额外的首根

取 \(m_0\) 为不小于 \((c_G H)^{1/3}\) 的首个偶数，避免依赖 \(N\)。由核非负，
\[
 \|\widehat G^{m_0}\|_2^2
    \le |P|\,\|(1_{E_{\mathbf1}}G_1 1_{E_{\mathbf1}})^{m_0}\|_2^2
    \le |P|\,\|G_1^{m_0}\|_2^2=O(1).
\]
第一式按起始群坐标固定后对终点坐标求和，平方和不超过和的平方。令
\[
        B_f=\widehat G^{m_0}(\Pi_{P_f}-\Pi_P).
\]
两投影之差为正交投影，且与核交换。对每个固定整数 \(j\ge3\)，由 (A5)
\[
 \begin{split}
  \operatorname{Tr} B_f^j
    &=\mathscr I_f(jm_0)-\mathscr I_{\mathbf1}(jm_0)\\
    &\longrightarrow
       \operatorname{Tr}_{\mathscr H_f\ominus \mathscr H_{\mathbf1}}
                        e^{-j({\cal H}-\lambda_0)},\qquad
   \mathscr H_f=L^2(\mathfrak g^3)^{K_f}.                          \tag{A6}
 \end{split}
\]
确实，(21) 的指数误差和 [HEALTH (H3)](../physical-matrixwell105/HEALTH.md) 对分图插入均适用。[FAR (F1)、(F2)](../physical-matrixwell105/FAR.md) 的补集上整条时间圆都在同类，实际波动为 \(\mathcal P\beta^{-1/6}\)，小于标记余量。故 [LIMIT §3](../physical-matrixwell105/LIMIT.md) 每个图的上、下界直接给该图极限。\(jm_0/\beta^{1/3}\to j\)，(23) 给 \(e^{jm_0D_N}\to e^{j\lambda_0}\)。由于 \(\mathscr H_{\mathbf1}=L^2(\mathfrak g^3)^G\subset\mathscr H_f\)，且全欧氏算子的基态简单、对 \(G\) 不变，右侧至多 \(C\rho_0^{j-3}\)，某个固定 \(0<\rho_0<1\)。这里用了正时间迹有限所给的隔离性。

**非正规核的矩论证。** 只用 \(\|B_f\|_2\le C\) 和 (A6)，即可断言对 \(p=\lceil\ell^2\rceil\)
\[
               |\operatorname{Tr} B_f^p|+
               |\operatorname{Tr} B_f^{2p}|=O_\infty .             \tag{A7}
\]
为避免无穷维迹谱替换问题，每个有限格可先取有限秩压缩 \(D\)，使 \(\|D\|_2\le C\)，\(2\le j\le 2p\) 的迹误差全小于 \(e^{-\ell^3}\)。有限秩投影在 Hilbert–Schmidt 范数逼近，有限次幂用两个 Hilbert–Schmidt 因子的望远镜，故可做到。复化后三角化 \(D\)，按模降序补零的特征值满足 \(\sum|\mu_i|^2\le C^2,\ |\mu_i|\le C/\sqrt i\)。若任何固定 \(\rho_0<\rho<1\) 的上端 \(|\mu_1|\le\rho\) 最终不成立，沿违例子列逐项取极限 \(z_i\)。三阶起的幂和一致可和，故 \(|\sum_i z_i^j|\le C'\rho_0^{j-3}\) 对全部 \(j\ge3\) 成立。用 \(r=|z_1|>\rho_0\) 的 \(j\) 次幂相除，非最大模项趋零，剩下有限个单位相位的幂和必须趋零。但其模平方 Cesàro 均值是各不同相位重数的平方和，严格为正，矛盾。故 \(|\operatorname{Tr}D^p|\le C^2\rho^{p-2}\)，二倍亦同，得到 (A7)。此处没有把非正规带核的谱当成实谱，也无需幂次随 \(H\) 增长的 (M2)。

关于限序，可直接在所有充分大的 \(N\) 上用 (A6) 的固定 \(j\) 上端。若这些上端按 \(j\) 分别选取 \(N\) 尾部，在反证序列上选共同尾部使前 \(\lfloor\ell\rfloor\) 个已固定矩的极限误差按对角法趋零即可。最后只在每个固定 \(H\) 取原谱极限，不选择随 \(N\) 移动的 \(H\)。

## 4　把未标记质量压小并返回原谱

令 \(k=m_0p\)。由 (A5)–(A7)，\(\mathscr I_f(k)\) 相对 \(\mathscr I_{\mathbf1}(k)\) 的**绝对差**为 \(O_\infty\)，\(2k\) 也一样。取 \(R_f=Q[1_{E_f}]\) 及 \(R_*=Q[1_{(\cup E_f)^c}]\)。各算子自伴，核非负，按核之和等于 \(Q\)。在 \(2m_0\) 的固定缩放时长，由 (19)、(23) 和 (F1)、(F2) 有
\(\operatorname{Tr}(R_*Q^{2m_0-1})=O_\infty\)。这里域外的加性上端来自 FAR，未将矩阵极限的 \(o(1)\) 误差提升。于是
\[
 \|R_*Q^{m_0-1}\|_2^2
  =\operatorname{Tr}(R_*^2 Q^{2m_0-2})
   \le\operatorname{Tr}(R_* Q^{2m_0-1})=O_\infty .
\]
不等号用 \(0\le R_*^2\le R_* Q\) 的核顺序。对 \(l=k,2k\) 用 Hilbert–Schmidt 不等式及 \(l\ge 2m_0\)，得
\(l\operatorname{Tr}(R_* Q^{l-1})\le l\|R_*Q^{m_0-1}\|_2\|Q^{l-m_0}\|_2=O_\infty\)。
由 (A4) 混合类在显式积分中为零，(19) 给真实混合记录 \(O_\infty\)。所以
\[
       \operatorname{Tr}Q^l=\sum_f\operatorname{Tr}R_f^l+O_\infty,\qquad
       \operatorname{Tr}R_f^l=\mathscr I_f(l)+O_\infty .
\]
各迹有界。因 \(k\) 偶，\((\operatorname{Tr}R_f^k)^2\ge\operatorname{Tr}R_f^{2k}\)。由各份近乎相等得到
\[
               (\operatorname{Tr}Q^k)^2\ge
                   \nu\operatorname{Tr}Q^{2k}-O_\infty .
\]
令 \(x_i=\lambda_i(Q)^k\) 降序，\(x_1=1\)。按 (23) 的所有固定正时长矩及 (24) 的矩方法，\(Q^{m_0}\) 的首 \(\nu\) 根趋一，第 \(\nu+1\) 根一致小于某个 \(\rho'<1\)，且迹有界。于是 \(\sum_{i>\nu}x_i\le C(\rho')^{p-1}=O_\infty\)，从而
\[
    (1-x_\nu)^2\le \sum_{i<j\le\nu}(x_i-x_j)^2
       =\nu\sum_{i\le\nu}x_i^2-\left(\sum_{i\le\nu}x_i\right)^2
       \le O_\infty .
\]
取负对数，在固定 \(H\) 令 \(N\to\infty\)，再乘 \(H^{1/3}/k\)，即证 (A1)。只控制这个小空间上的最低簇，不区分严格简并和更小的劈裂，不推出无限体积的结论。

复算和原件位置见[审计总页](README.md)。改用一组中间层尺度和截断半径的加强见 [RATE](RATE.md)。
