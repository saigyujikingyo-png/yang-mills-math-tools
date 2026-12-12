# 从固定根切片换到零均值规变

取三维空间周期 \(L_i\ge4\)，记 \(L=\max_i L_i\)，允许长宽比随 \(\beta\) 改变。顶点数 \(V=\prod_i L_i\)，正边数 \(m=3V\)。\(G\) 是固定紧连通简单 Lie 群，取忠实酉表示，\(d=\dim G\)。实内积按表示维数归一，群的概率 Haar 在单位元的密度为 \(j_G=1/\operatorname{vol}(G)\)。定义
\[
 s(g)=\tfrac12|I-g|^2,\qquad
 z_\beta=\int_G e^{-\beta s(g)}\,dg,\qquad \tau=\beta^{-1/2}.
\]
每个电边先除 \(z_\beta\)，保留全顶点 Gauss 投影。磁半权在下文电核之外。常数 \(C,c>0\) 只依群及表示，可逐式改变。本文的固定来源见 [SOURCES](SOURCES.md)。

选一个中心平坦井，将其中心缝平移至单位链接。沿用 [第 71 轮 FRAME (S1)–(S9)](../small-frame71/FRAME.md) 的固定根图，所有格上内积均对格点或边作计数求和。设 \(o\) 为根，\(D\phi=(\phi_x-\phi_z)_{e=(x,z)}\)，写
\[
 U=\{\phi:\textstyle\sum_x\phi_x=0\},\quad W_o=\{\phi:\phi_o=0\},
 \quad E=\ker D^*,\quad r=(2V+1)d,\quad s_0=(V-1)d .
\]
\(\dim E=r,\ \dim U=s_0\)。在 \(E\) 的小球中，每个物理态在根切片上对同时共轭不变，原链接取 \(e^y,\ y\in E\)。若 \(J_a\) 作用于一个李代数向量，令
\[
  J_a=\int_0^1 e^{t\operatorname{ad} a}\,dt .
\]
对边表或顶点表 \(J_y\) 表逐坐标算子。以下 \(J_y^E=J_y|_E\)，
\[
  (\mathcal A_y\phi)_e=\phi_x-\operatorname{Ad}(e^{y_e})\phi_z,\quad
      A_y=\mathcal A_y|_U,\quad A_{y,o}=\mathcal A_y|_{W_o} .
\]

## 1　归一体积精确换根

定义
\[
 \begin{split}
  J_o(y)&=|\det[A_{y,o},J_y^E]|,\qquad
  J_\perp(y)=|\det[A_y,J_y^E]|,\qquad b(y)=\sqrt{\det(A_y^*A_y)},\\
  g_y&=(J_y^E)^*P_{(\operatorname{im}A_y)^\perp} J_y^E .
 \end{split}
\]
这里各空间都用正交 Lebesgue 体积。则
\[
       J_o(y)=V^{-d/2}J_\perp(y),\qquad
        J_\perp(y)=b(y)\sqrt{\det g_y},\qquad g_0=I_E .              \tag{C1}
\]
第一式对整个小球严格成立。取常值顶点表 \({\bf1}\xi\)，
\[
       \mathcal A_y({\bf1}\xi)=J_y [\xi,y],\qquad
                   [\xi,y]\in E .
\]
第一条逐边对 \(e^{t\xi}e^{y_e}e^{-t\xi}\) 求导，第二条因 \(D^*y=0\)。故首组列中可删去顶点常值分量，它只使末组列加到前组列。\(P_U:W_o\to U\) 的体积因子为 \(V^{-d/2}\)，由每色的 Gram 矩阵 \(I_{V-1}-{\bf1}{\bf1}^*/V\) 得到。第二式为正交消元。在 0 点 \(D|_U\) 与 \(E\) 正交，所以各矩阵在一个小球内光滑、\(A_y\) 单射，\(g_y\) 正定。下面给出统一的半径。

真实酉映射在根图上仍是
\[
   f\longmapsto a_o(y)^{1/2} f(e^y),\qquad
      a_o(y)=j_G^{m-V+1}J_o(y).
\]
对称电核由 [ELECTRIC (S11)](../small-frame71/ELECTRIC.md) 给出，
\[
 k_o(y,y')=
 \sqrt{a_o(y)a_o(y')}\,z_\beta^{-m}
  \int_{h_o=I}
   \exp\!\left[-\frac1{2\tau^2}\sum_{e=(x,z)}
             |e^{y_e}-h_x e^{y'_e}h_z^{-1}|^2\right]\prod_{x\ne o}dh_x .
                                                                    \tag{C2}
\]
为了在常值背景保留格平移对称，下面只对规变积分换坐标，不改变物理态的酉密度。

## 2　规变小球与 Haar 比

设 \(\mathscr R:U\to G^{V-1}\) 在原点附近为
\[
                \mathscr R(\phi)_x=e^{\phi_x}e^{-\phi_o},\qquad \mathscr R(\phi)_o=I .
\]
它在球 \(\|\phi\|<R=\eta L^{-4}\) 上单射，\(\eta>0\) 为充分小的固定数。精确体积比是
\[
    \mathscr R^*\!\left(\prod_{x\ne o}dh_x\right)
         = j_G^{V-1}V^{d/2}\,j_\perp(\phi)\,d\phi,\qquad
    j_\perp(\phi)=|\det(P_U J_{-\phi}|_U)|.                         \tag{C3}
\]
确实，求导并用酉平移把每个输出移回单位元，得到
\[
 e^{-\phi_x}(d\mathscr R(\phi)v)_x e^{\phi_o}
                     =J_{-\phi_x}v_x-J_{-\phi_o}v_o .
\]
将逐顶点向量减去根值等于先作正交投影 \(P_U\)，再用 \((P_U|_{W_o})^{-1}\)。后一个变换的体积因子为 \(V^{d/2}\)，正好抵消 (C1) 的 \(V^{-d/2}\)。因 \(J_{-\phi}=J_\phi^*\)，有
\(j_\perp(-\phi)=j_\perp(\phi)=1+O(\|\phi\|^2)\)。
为核对后一式的维数依赖，\(P_U(J_{-\phi}-I)|_U\) 的 Hilbert–Schmidt 范数至多 \(C\|\phi\|\)，其反对称线性项无迹。余项的迹范数至多 \(C\sum_x|\phi_x|^2\)，由逐点有限秩和二次界得出。对数行列式从二次起也只需 Hilbert–Schmidt 范数平方。

证明所选半径的单射。记
\(\Phi(\phi)=P_U(\log \mathscr R(\phi))\)，对数逐点取原点附近的分支。微分在 0 为 \(I_U\)，且
\(\|d\Phi(\phi)-I\|\le C\sqrt V\|\phi\|\)。
事实上每点的余微分至多 \(C(|\phi_x|+|\phi_o|)(|v_x|+|v_o|)\)，平方求和即可。故球内微分差至多 \(1/4\)，\(\Phi\) 单射且像含半径 \(R/2\) 的球，由对 \(\phi\mapsto a+\phi-\Phi(\phi)\) 用收缩原理得到。若 \(h_o=I\) 且 \(\|Dh\|\le cR/L\)，则沿格路
\(\|h-I\|_\infty\le C\sqrt L\|Dh\|\)，所以小对数逐点存在。由周期格 Poincaré 及小对数的 Lipschitz 性，
\(\|P_U\log h\|\le CL\|D\log h\|\le CL\|Dh\|\le R/2\)。
这里 \(D^*D\) 的最小正特征值至少 \(16/L^2\)。因 \(P_U|_{W_o}\) 单射，\(\Phi(\phi)=P_U\log h\) 蕴含 \(\mathscr R(\phi)=h\)。于是 \(\mathscr R(\|\phi\|<R)\) 的补集满足 \(\|Dh\|\ge c L^{-5}\)。

将 (C2) 的规变积分限制到 \(\mathscr R(\|\phi\|<R)\) 后，固定 \(\phi\) 对输入端作 \(y'\mapsto\operatorname{Ad}(e^{-\phi_o})y'\) 的换元。这保留球、Lebesgue 测度、乘子 \(J_o(y')\) 和所有同时共轭不变的输入。由此在物理空间上得到另一个核代表
\[
 \begin{split}
 \widetilde k(y,y')&=
 j_G^m z_\beta^{-m}\sqrt{J_\perp(y)J_\perp(y')}
 \int_{\|\phi\|<R,\ \phi\in U}j_\perp(\phi)
             e^{-\mathscr E(y,y',\phi)/\tau^2}\,d\phi,\\
 \mathscr E(y,y',\phi)&=
    \tfrac12\sum_{e=(x,z)}
          |e^{y_e}-e^{\phi_x}e^{y'_e}e^{-\phi_z}|^2 .
 \end{split}                                                        \tag{C4}
\]
\(\mathscr E(y,y',\phi)=\mathscr E(y',y,-\phi)\)，所以 \(\widetilde k\) 对称。这一步依赖输入的共轭不变性，不作 (C2) 与 (C4) 的逐点等同。

设
\[
             \|y\|,\|y'\|\le c_2 L^{-5},\qquad \beta\ge C L^{16}.
\]
\(c_2\) 取决于已定的 \(\eta\)，可再缩小。这些球都包含在 [FRAME (S4)](../small-frame71/FRAME.md) 的根图内。未取的规变积分满足
\[
       \|e^y-h\cdot e^{y'}\|\ge \|Dh\|-\|y\|-\|y'\|
                                         \ge c L^{-5}.
\]
由 [FRAME (S6)–(S7)](../small-frame71/FRAME.md) 或逐列体积上端，\(J_o(y)\le C^V\)，且 \(z_\beta\asymp\tau^d\)。故这部分在 (C2) 中的贡献逐点至多
\(\exp(C V\log(2\beta)-c\beta/L^{10})\le C e^{-c'\beta/L^{10}}\)。
可取余核与其转置的平均，因为完整核和 (C4) 在物理空间都是自伴的，故余核的反对称部分在该空间的双线性型为零。以下 \(k^\circ\) 表 (C4) 加这一对称化余核。它与 (C2) 定义同一个物理算子，任一共轭不变的实磁半权和共轭不变窗口都可放在两端。

## 3　中点的局部 Gaussian 公式

设 \(u=(y+y')/2,\ \delta=y'-y\)，定义对称正定矩阵 \(g\) 给出的核
\[
        h_{\sigma,g}(\delta)=
           \frac{\sqrt{\det g}}{(2\pi\sigma^2)^{r/2}}
                       e^{-\langle\delta,g\delta\rangle/(2\sigma^2)} .
\]
在上述球上，写 \(s_* = 1+1/V\)，有
\[
 \boxed{\qquad
  |k^\circ(y,y')-h_{\tau,g_u}(\delta)|
                \le C L^4 V^2\tau^2\, h_{\tau s_*,I}(\delta).
 \qquad}                                                            \tag{C5}
\]
此式给出了含精确振幅的逆协方差 \(g_u/\tau^2\)。以下的范数若未标明，对矩阵指算子范数。

先记录导数界。令 \(\Delta_U=D_U^*D_U,\ D_U=D|_U\)。用
\(F_y=A_y\Delta_U^{-1/2}\)，则 \(F_0\) 等距，\(\|\Delta_U^{-1/2}\|\le L/4\)。对 \(j=1,2,3\) 有
\[
 \|d^jF_y[v_1,\ldots,v_j]\|
         \le C_j L\prod_i\|v_i\|_\infty,\qquad
 \|d^j J_y^E[v_1,\ldots,v_j]\|
         \le C_j\prod_i\|v_i\|_\infty .
\]
因逐边导数有界，且每个顶点是三条边的终点。故 \([F_y,J_y^E]\) 距正交矩阵至多 \(CL\|y\|_\infty\)，在给定球中逆范数至多 2。由对数行列式求导及总维数 \(md=O(V)\)，
\(\|d^2\log J_\perp(y)\|\le C V L^2\)。
再用 \(P_{\operatorname{im}A_y}=F_y(F_y^*F_y)^{-1}F_y^*\) 求导，
\[
 \begin{split}
 \|d^j g_y[v_1,\ldots,v_j]\|&\le C_j L^j\prod_i\|v_i\|_\infty,\qquad 1\le j\le3,\\
   dg_0&=0,\qquad 0\preceq I-g_y\preceq C L^2\|y\|_\infty^2 I
                                       \preceq (16V)^{-1} I .
 \end{split}                                                        \tag{C6}
\]
这里 \(g_y\preceq I\) 因 \(J_y\) 是正交变换的平均，且投影收缩。零点取到上端，故一阶为零。

在 (C4) 把 \((\delta,\phi)\) 同时乘 \(t\)。真价在 \(t\mapsto-t\) 时不变，二次项为
\[
     Q=\tfrac12\|J_u^E\delta+A_u\phi\|^2
               \ge c(\|\delta\|^2+L^{-2}\|\phi\|^2)
\]
由刚证明的归一矩阵下端。固定小球上逐边四阶 Taylor 并求和给
\[
 |\mathscr E-Q|\le C(\|\delta\|+\|\phi\|)^4
                    \le C L^4 Q^2\le Q/(16V).
\]
最后一步用 \(Q\le C(\|\delta\|^2+\|\phi\|^2)\le C\eta^2 L^{-8}\)，先取小 \(\eta\)，再缩小 \(c_2\)。由指数积分差及 (C3)，在 \(\|\phi\|<R\) 上有
\[
 \begin{split}
 \left|j_\perp(\phi)e^{-\mathscr E/\tau^2}-e^{-Q/\tau^2}\right|
 &\le C(L^2 Q+\tau^{-2}L^4Q^2)e^{-(1-1/(16V))Q/\tau^2}\\
 &\le C L^4 V^2\tau^2 e^{-(1-1/(8V))Q/\tau^2}.
 \end{split}
\]
完整的二次 Gaussian 积分对 \(l>0\) 为
\[
      \int_U e^{-lQ/\tau^2}d\phi
       =\frac{(2\pi\tau^2/l)^{s_0/2}}{b(u)}
             e^{-l\langle\delta,g_u\delta\rangle/(2\tau^2)} .         \tag{C7}
\]
在 \(\|\phi\|\ge R\) 上，\(Q\ge c L^{-10}\)，所以 \(l=1\) 的积分尾至多为 \(l=1-1/(8V)\) 的完整积分乘 \(e^{-c\beta/(VL^{10})}\le C\tau^2\)。最后的比较用 \(\beta\ge C L^{16}\)。对这两个 \(l\)，\(l^{-s_0/2}\le C\) 且 \(l g_u\succeq (1+1/(2V))^{-2}I\)。

利用 \(md=s_0+r\) 和单边 \(z_\beta=j_G(2\pi\tau^2)^{d/2}(1+O_G(\tau^2))\)，(C4) 中 \(l=1\) 的完整积分在提出 \(h_{\tau,g_u}\) 后只剩
\[
   \left(\frac{j_G(2\pi\tau^2)^{d/2}}{z_\beta}\right)^m
    \frac{\sqrt{J_\perp(y)J_\perp(y')}}{J_\perp(u)}
                  =1+O(V\tau^2+V L^2\|\delta\|^2).
\]
最后一个比值对 \(\log J_\perp\) 取中点差，首阶严格为零，二阶用 (C6) 之前的导数界，且 \(V L^2\|\delta\|^2\le C\)。从宽度 \(1+1/(2V)\) 放至 \(s_*\)，可用 \(C V\tau^2\) 吸收 \(\|\delta\|^2\)，两种归一系数之比一致有界。最后，(C4) 外的规变尾 \(e^{-c'\beta/L^{10}}\) 在 \(\|\delta\|\le2c_2 L^{-5}\) 时也可吸收进 (C5) 的右端，再取小 \(c_2\) 即可。这证明 (C5)。特别地，(C5) 没有独立于 \(g_u\) 的二次背景体积势。
