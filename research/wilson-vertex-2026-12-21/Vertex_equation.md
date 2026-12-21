# 附录 VE　构型 Hessian 的二槽方程与定量平坦化

采用 [WS470–490](../wilson-ward-2026-12-21/Wilson_Ward_20261221.md) 的单位三球、乘法标架、短臂源和（470）的尺度。下文仅在任一固定正比例内区及其邻域内使用源外方程。先推导原格上的精确等式，再用（477）将其配对转成普通物理格上的 Poisson 方程。

## VE.1　原格上的曲率和漂移

写 $u=\nabla W$，$H=\operatorname{Hess}W$，$K=-H$，$h=df$，$T=\operatorname{Hess}f$。把 $T$ 视为自伴实矩阵，$T_{ef}=\nabla_f h_e$，这里下标 $f$ 为输入边，与标量势依上下文区分。对所有张量阶数记 $\mathscr L=\nabla^*\nabla-\beta\nabla_u$，星号在此为无权积 Haar 伴随。在标量上即 $L_{\rm sc}$。定义仅有同边对角块的张量
$$
 (\mathcal R T)_{ee}=\operatorname{tr}(T_{ee})I-T_{ee},\qquad
 \mathcal D_{ee}=2\langle u_e,h_e\rangle I-u_e\otimes h_e-h_e\otimes u_e .
$$

凡 $e,f$ 的槽在源外，精确成立

$$
 \boxed{\quad
 (\mathscr L+4+\sigma)T-2\mathcal R T
    +\beta(KT+TK)
 =\beta(\nabla_h H+\mathcal D).
 \quad}\tag{VE1}
$$

取 $R(X,Y)Z=\langle Y,Z\rangle X-\langle X,Z\rangle Y$ 于每一三球因子，异因子混合曲率为零。Ricci 为 $2I$，曲率平行。在一点用正规标架，记 $i,j,k$ 为含颜色的指标。对任意标量 $F$，$B=\operatorname{Hess}F$，有
$$
 \nabla_i B_{jk}-\nabla_k B_{ij}
 =\delta_{ij}F_k-\delta_{kj}F_i
$$
在同一因子上成立，不同因子时右端整体取零。这是作用在 $dF$ 上的协变导数交换式。令 $\Delta=\operatorname{tr}\nabla^2$。在 $\Delta T_{ij}=\sum_k\nabla_k\nabla_k T_{ij}$ 中先把内层 $\nabla_k T_{ij}$ 换为 $\nabla_i T_{kj}$ 加曲率，曲率项求导给 $-(\mathcal R T)_{ij}$。外层交换 $\nabla_k,\nabla_i$ 作用在 $T_{kj}$ 的两个槽上分别给 $2T_{ij}$ 和 $-(\mathcal R T)_{ij}$，而 $\sum_k\nabla_k T_{kj}=\nabla_j\Delta f+2h_j$。所以
$$
 \operatorname{Hess}(-\Delta f)
  =\nabla^*\nabla T+4T-2\mathcal R T .
$$

对漂移应用同一个交换式，
$$
 \operatorname{Hess}\langle u,h\rangle
 =\nabla_u T+\nabla_h H+TH+HT+\mathcal D .
$$
两份交换误差都要计入。以 $W=f=z$ 为单个单位三球上的坐标函数作核对，$H=T=-z I$，后式给出 $2z^2I-2dz\otimes dz$，恰为 $\operatorname{Hess}(1-z^2)$。对 $(\sigma+L_{\rm sc})f=G_b$ 求构型 Hessian，即（VE1）。

## VE.2　补全纵向项

记 $D=D_A$，$(D\xi)_e=\xi_x-\operatorname{Ad}_{U_e}\xi_y$，$(M\xi)_e=(\xi_x+\operatorname{Ad}_{U_e}\xi_y)/2$，外端片处 $\xi=0$。对每条边 $(J_h b)_e=[b_e,h_e]$。由内部规范不变性和乘法标架中协变导数的 $-\tfrac12\operatorname{ad}$ 修正，$TD=J_h M$。转置给 $D^*T=M^*J_h^*$，$J_h^*=-J_h$。置
$$
 \mathcal A=K+DD^*,\qquad
 \mathcal V_U(h)=\nabla_h H+\mathcal D+J_h M D^*+D M^*J_h^*.
$$
于是
$$
 \boxed{\quad
 \mathcal A T+T\mathcal A
   +\beta^{-1}[(\mathscr L+4+\sigma)T-2\mathcal R T]
 =\mathcal V_U(h).
 \quad}\tag{VE2}
$$
补项在右侧同号。$\mathcal V_U(h)_{ef}$ 为有限邻域中 $h$ 的有界光滑线性组合，只有 $e,f$ 同边、共面或共顶点才可能非零。这个补全不需求规范 Laplacian 的逆。

局部全平坦标架中，$\mathcal A_0=d_0^*d_0+DD^*$ 在各边轴上为正的普通格 Laplacian，$d_0$ 表示物理格旋度。故
$$
 (\mathcal A_0 b)_{x,i}
 =\sum_{j=1}^4(2b_{x,i}-b_{x+\hat j,i}-b_{x-\hat j,i}).
$$
对常色四元组 $v=(v_i)_{i=1}^4$，定义 $V_{ij}(d;v)=(\mathcal V_{1}(v))_{(0,i),(d,j)}$。这里 $u=0$，$\mathcal D=0$，仍须保留 $\nabla_v H$ 的连接修正。可用 $\xi_x=-\sum_i x_i v_i$ 在包含所需邻域的盒中检验，因 $D\xi=v$ 且规范变换使 $H$ 两端作共轭，
$$
 (\nabla_v H)_{ef}=C_e H_{ef}-H_{ef} C_f,\qquad
 C_e=\operatorname{ad}_{(M\xi)_e}.
 \tag{VE3}
$$
确实变规时两端的普通系数微分先给 $\operatorname{ad}_{\xi_x}$，再减去 $\operatorname{ad}_{v_e}/2$ 成为 $C_e$。只需在所读有限邻域实现此仿射场，完全不要求全局周期仿射规范。

## VE.3　增长窗口、双门和配对张量

采用（470）、（477）的假设和记号，$N=E\|h\|_{\rm lat}^2\asymp M_m$，$W_0\to\infty$，$\varepsilon=W_0^{-4}$。下文只需
$W_0^6\le C\beta$、$W_0\le Cm$、$\sigma/\beta=O(m^{-2})$，窗口可无自交嵌入。$q_x$ 是（477）的门。取一个略宽的门 $Q_x$，在以 $x$ 为中心的 $W_0$ 盒中，若所有面作用至多 $2\varepsilon$ 则为一，最大面作用达到 $4\varepsilon$ 时为零，中间按最大值线性过渡。$R\ge2$ 取整数，$4R+12\le W_0$。故 $q_z>0$ 时 $|x-z|_\infty\le4R+12$ 的所有 $Q_x$ 均为一。任一更宽且仍有此性质的 $Q$ 也可使用。

令 $\chi_x=\chi(j_x/m)$，$0\le\chi\le1$ 为固定光滑内区时间帽，$a_x=\chi_x^2 q_x^6$。下文 $e=(x,i), f=(y,j)$，$r_{ef}=|y-x|_\infty$ 以两起点计算，时间不折叠。$I'$ 为沿时间在 $\operatorname{supp}\chi$ 外留固定正比例缓冲的较大内区。所需的局部费用仅为
$$
 U=\frac1{M_m}E\sum_{e,f\in E_{I'},\ r_{ef}\le 2R+6}
          Q_x^4 Q_y^4\|T_{ef}\|_{\rm HS}^2 .
 \tag{VE4}
$$
不要求全场费用 $\|T\|^2/M_m$ 有界。

沿固定轴次序的最短坐标路，令 $P_{y\leftarrow x}$ 为把 $x$ 处颜色搬至 $y$ 的伴随运输。按（470）中 $D_A$ 的约定，这相当于沿 $x$ 到 $y$ 的路取有序链路乘积的逆再作用伴随表示。定义完整三色张量及局部二阶矩
$$
 \begin{aligned}
 M_{ij,s}(d)&=\frac1{M_m} E\sum_x a_x
  \left(T_{(x,i),(x+d,j)}P_{x+d\leftarrow x}\right)\otimes h_{x,s},\\
 B_{k,s}&=\frac1{M_m} E\sum_x a_x h_{x,k}\otimes h_{x,s},\\
 V_{ij,s}(d;B)&=\frac1{M_m} E\sum_x a_x
       V_{ij}(d;h_x)\otimes h_{x,s},\qquad h_x=(h_{x,k})_{k=1}^4 .
 \end{aligned}\tag{VE5}
$$
末式对 $B$ 线性，且有限支撑。$M_{ij,s}$ 的三个颜色下标次序是输出、输入、配对。记 $\Delta_0$ 为相对位移 $d$ 的正最近邻 Laplacian。则
$$
 \boxed{\quad
 \left(\sum_{|d|_\infty\le R}\sum_{i,j,s}
       |2\Delta_0 M_{ij,s}(d)-V_{ij,s}(d;B)|^2\right)^{1/2}
 \le C\frac{1+\sqrt U}{W_0}.
 \quad}\tag{VE6}
$$
常数只依赖固定内区、相关费用比和几何常数。特别是 $U=O(\log R)$ 时，上界为 $O(\sqrt{1+\log R}/W_0)$。若未能约束 $U$，下式仍给出一个带费用的判据，即偏差达到 $b$ 时 $\sqrt U\ge bW_0/C-1$。此处不从逐个固定窗口的平坦性推出增长尺度的无误差方程。

## VE.4　局部 Caccioppoli 界和构型导数余项

在（VE2）中，对每对 $r_{ef}\le R$ 以 $\chi_x^2 q_x^6 T_{ef}$ 作测试。对 $\mathscr L$ 分部，用一次 Young 不等式吸收 $\nabla T$ 交叉项。因为 $|dq_x|^2\le C W_0^4$，导数落在 $q_x^3$ 上的平方误差至多 $CW_0^4 M_m U$。$\mathcal A$ 有固定作用距离、有界行列和。在 $q_x>0$ 时，配对和它的邻对两端 $Q$ 都等于一；即使平移一槽后 $q_{x'}=0$ 也可用（VE4）。所以两侧矩阵乘积合计不超过 $C\beta M_m U$。曲率项同样可控，正的质量项可舍。$\mathcal V_U(h)$ 的输出对只有固定相对位移且每个 $h$ 槽的重数有界，故其总平方范数至多 $C N$。得到
$$
 \frac1{\beta M_m}E\sum_{r_{ef}\le R}\chi_x^2 q_x^6
          |\nabla T_{ef}|^2\le C(1+U).
 \tag{VE7}
$$
所有 $\nabla$ 均含构型空间的全部输入方向。这里对 $r_{ef}$ 的硬截断与构型微分交换，故没有半径导数代价。

为验证（VE6），取任意确定性三色测试 $F_{ij,s}(d)$，支撑在 $|d|_\infty\le R$ 且平方和为一。先对 $F$ 的三个自由颜色下标同时作 $SO(3)$ Haar 正交投影。此步不改变左侧所测的张量。确实，内部顶点 $x$ 的规范变换使 $T_{ef}P_{y\leftarrow x}$ 在 $x$ 同时左右共轭，使 $h_{x,s}$ 也按同一伴随旋转变换。门和后验均不变，故 $M_{ij,s}(d)$ 逐项为三阶不变张量。平坦源 $V_{ij}(d;h_x)$ 在常共轭下等变，因此 $V_{ij,s}(d;B)$ 同样不变。投影后的测试范数至多一，并允许在每个配对中把三个自由颜色下标共同作任意依赖场的正交保向换基。以下以（VE5）的配对方式把此测试作用于（VE2）。在构型方向分部 $\mathscr L T$ 后，其测试系数为 $a_x$ 乘 $h_{x,s}$、$P_{y\leftarrow x}$、$F$ 的收缩。该系数的一阶导数可提取 $\chi_x q_x^3$，余下的总平方范数至多
$$
 C\left[\|\nabla(\chi q^3h)\|^2+(W_0^4+R+1)N\right]
 \le C\beta M_m/W_0^2 .
 \tag{VE8}
$$
具体地，先对 $\chi q^3h$ 微分用（477）及其固定幂版本，再对另一份 $\chi q^3$ 微分用门的梯度界。坐标路只有 $O(R)$ 条互异的边，每一条导数的算子范数有界，故全梯度平方至多 $CR$；标架转换额外给固定常数。对每个固定 $x$，按 $d,i,j,s$ 求和由 $\|F\|_2=1$ 支付，未引入 $R^4$ 倍的计数。由（VE7）–（VE8），$\mathscr L/\beta$ 给出的归一化误差为 $C(1+\sqrt U)/W_0$。余下 $(4+\sigma)/\beta$ 和曲率项对同一测试的归一化误差至多 $C(\beta^{-1}+m^{-2})\sqrt U$。

## VE.5　两槽平移和局部源

以下说明为何两侧 $\mathcal A$ 分别给一个 $\Delta_0$。在 $a_x>0$ 时，以 $x$ 为基点在半径 $R+4$ 内用上述坐标路搬运标架。邻接点之间的标架误差至多 $C(1+R)/W_0^2$。事实上将末端的一根边依次穿过已排好序的坐标路，最多交换 $C(1+R)$ 次异轴步，消去逆向回退。每次交换的误差由一张面经共轭后的 $|1-P_p|\le C/W_0^2$ 控制。起点移动一步时也可同样比较，因为坐标次序固定，长段相同，只有一个单位步需要穿过其他轴段。这个估计对邻接路径比较使用线性面积界，不对任意长环作同样断言。

因此在此标架中，把 $\mathcal A$ 的每个局部块换成 $\mathcal A_0$ 的误差至多 $C(1+R)/W_0^2$，由有限个光滑链路系数即得。对第二槽的平移，配对颜色 $h_{x,s}$ 与门不动，运回标架只产生上述误差，故得到 $\Delta_0 M_{ij,s}(d)$。对第一槽的平移，先令 $x'=x\pm\hat k$，然后把 $x$ 的三个自由颜色下标同时搬到 $x'$。投影后的测试在共同换基下逐构型不变。除了同样的路径比较，还要把运回的 $a_x h_{x,s}$ 换成 $a_{x'} h_{x',s}$。由（477）对 $\chi^2 q^6 h$ 的物理差分界，差值按 $x$ 求和的均方根至多 $C\sqrt{M_m}/W_0$。只要两者之一非零，邻对所用的双门仍为一。因而对前一节任意单位测试，Cauchy 不等式给两槽合计误差
$$
 C\sqrt U\left(\frac{1+R}{W_0^2}+\frac1{W_0}\right).
$$
这里每次换元只移动有限个格步，按位移求和用 $\|F\|_2=1$，对 $T$ 用（VE4）。未假设端片或原后验具有平移不变性。

源项 $\mathcal V_U(h)$ 只在固定邻域内读链路和响应。局部运输后的链路改成单位元花 $O(W_0^{-2})$ 的系数误差。对相邻点 $z$，把 $a_x h_{z,k}$ 在同一标架内换为 $a_x h_{x,k}$，先用 $|a_x-a_z|\le C(W_0^{-1}+m^{-1})$，再用（477）对 $a h$ 的差分界，按 $x$ 的均方根误差至多 $C\sqrt{M_m}/W_0$。配对 $h_{x,s}$ 并除以 $M_m$ 得 $O(W_0^{-1})$。平坦源即（VE5）中的 $V_{ij,s}(d;B)$。汇总两节估计，对测试取上确界得到（VE6）。

## VE.6　单轴双槽版

固定任一物理轴 $a$，用 $a$ 作轴标时区别于第 3 节的顶点权 $a_x$ 和臂长极限。定义
$$
 U_a=\frac1{M_m}E\sum_{\substack{e,f\in E_{I'},\ r_{ef}\le2R+6\\
                       e\parallel a\ \text{或}\ f\parallel a}}
                  Q_x^4 Q_y^4 \|T_{ef}\|_{\rm HS}^2.
$$
则有更局部的估计
$$
 \boxed{\quad
 \left(\sum_{|d|_\infty\le R}\sum_s
       |2\Delta_0 M_{aa,s}(d)-V_{aa,s}(d;B)|^2\right)^{1/2}
 \le C\frac{1+\sqrt{U_a}}{W_0}.
 \quad}\tag{VE9}
$$
事实上，只对两个槽都沿 $a$ 的（VE2）测试。粗糙 Laplacian 和曲率项不改变物理边对。$\mathcal A T$ 只改变第一槽，$T\mathcal A$ 只改变第二槽，故（VE7）的 Caccioppoli 估计和 VE.5 的平移误差只读取至少一槽沿 $a$ 的 $T$。测试中 $\nabla h$ 的费用仍用（477）的**全轴**上界，但这部分已计入 $1/W_0$，无需另付全部 $T$ 的未缩放平方和。源项可读全部四个颜色向量。该论证不把一槽沿 $a$、另一槽任意的方程也当作同样封闭。

若只需较简单的版本，令
$$
 U_a^{\rm int}=\frac1{M_m} E\sum_{\substack{e,f\in E_{I'}\\
                       e\parallel a\ \text{或}\ f\parallel a}}
                  \|T_{ef}\|_{\rm HS}^2 .
$$
由 $U_a\le U_a^{\rm int}$，式（VE9）右侧可以直接用 $U_a^{\rm int}$ 替换 $U_a$。还可由转置对称性以 $2M_m^{-1}E\sum_{e\in E_{I'}, e\parallel a}\sum_f\|T_{ef}\|_{\rm HS}^2$ 代替。上述放大只用于费用控制，定义 $M$ 与 $B$ 所用的原时间帽和 $q_x^6$ 不变。

## VE.7　任意物理偏振的双槽估计

固定单位实四向量 $c$，在每个起点 $x$ 的四条正向输出上使用同一个矩阵 $P=cc^\top\otimes I_3$。此节 $P$ 无下标时指这个投影，有箭头的 $P_{y\leftarrow x}$ 仍为颜色运输。投影用乘法标架定义，内部规范变换在同一顶点的四个输出上施加同一伴随旋转，故 $P$ 规范等变。轴的线性组合都按起点对齐。若部分正向槽不存在，只在有缓冲的完整内区使用此投影。令
$$
 U_c=\frac1{M_m}E\sum_{x\in I'}\sum_f
     \left\|\sum_i c_i T_{(x,i),f}\right\|_{\rm HS}^2,
 \qquad
 M_{cc,s}=\sum_{i,j}c_ic_jM_{ij,s},\qquad
 V_{cc,s}=\sum_{i,j}c_ic_jV_{ij,s}.
$$
这里 $x\in I'$ 指按起点的时间坐标选取完整四槽。若先按边号选内区，则向外再留固定正比例缓冲。对所有这样的 $c$ 一致有
$$
 \boxed{\quad
 \left(\sum_{|d|_\infty\le R}\sum_s
 |2\Delta_0 M_{cc,s}(d)-V_{cc,s}(d;B)|^2\right)^{1/2}
 \le C\frac{1+\sqrt{U_c}}{W_0}.
 \quad}\tag{VE10}
$$

**投影与构型微分。** $P$ 在乘法标架内系数虽为常数，$\nabla P$ 一般非零。每个起点的投影只涉及四槽，协变导数非零时输入方向也在这四槽。对任意矩阵场 $L$，有
$$
 \|(\nabla P)L\|+\|L(\nabla P)\|\le C\|L\|,
$$
范数对所有构型方向及边对求和。以下范数均在包含（VE5）及其移位的内区块上取。共使用有限层相互嵌套的内区，每层有固定正比例余量，最宽的一层仍在 $I'$ 内。块限制只按两个物理起点选择，故与 $P$ 及构型导数交换。设 $M_*=M_m$。由源外（HX3）与 $h$ 配对及转置对称性，在各层有
$$
 \|T\|\le C\sqrt{\beta M_*},\qquad
 \|PT\|+\|TP\|\le 2\sqrt{U_c M_*}.
$$

对（VE2）依次在略小的内区块上测试 $T,TP,PTP$。这些测试无需门，物理块指示函数不受构型导数作用。右侧的 $\mathcal V_U(h)$ 在每一步的范数至多 $C\sqrt{M_*}$。行列平移只扩宽常数格数。第一步用 $\mathcal A$ 和 $\mathcal R$ 的有界性得 $\|\nabla T\|^2\le C\beta^2 M_*$。第二步中 $\langle\nabla T,\nabla(TP)\rangle$ 的主项为 $\|(\nabla T)P\|^2$，余项至多 $C\|\nabla T\|\|T\|$。矩阵乘积费用至多 $C\beta\|T\|\|TP\|$，其中第一个范数可在外层计算。转置给另一侧同样的界。第三步中 $\langle\nabla T,\nabla(PTP)\rangle$ 的主项为 $\|P(\nabla T)P\|^2$，两个误差合计至多 $C\|\nabla T\|(\|TP\|+\|PT\|)$。$\mathcal A T$ 与 $PTP$ 配对可在 $T$ 右侧插入 $P$，$T\mathcal A$ 同理在左侧插入，二者只需 $C\beta U_c M_*$。此步没有交换 $\mathcal A$ 与 $P$。Ricci 和 $\mathcal R$ 的费用至多为 $C\|T\|\|PTP\|$，$\sigma$ 项保留正号即可舍去。综上，
$$
 \begin{aligned}
 \|\nabla T\|^2&\le C\beta^2 M_*,\\
 \|P(\nabla T)\|^2+\|(\nabla T)P\|^2
   &\le C\beta^{3/2}(1+\sqrt{U_c})M_*,\\
 \|P(\nabla T)P\|^2&\le C\beta(1+U_c)M_* .
 \end{aligned}\tag{VE11}
$$

**对投影后方程的测试。** 对 $M_{cc,s}$ 仍先作三颜色 Haar 投影。令 $Z$ 为 VE.4 的单位测试与 $a_xh_{x,s}$、$P_{y\leftarrow x}$ 收缩所得的矩阵场，对两个物理指标取系数 $c_i c_j$。有 $Z=PZP$，$\|Z\|\le C\sqrt{M_*}$ 和 $\|\nabla Z\|\le C\sqrt{\beta M_*}/W_0$。对 $\mathscr L T$ 分部，精确写
$$
 \nabla Z=P(\nabla Z)P+(\nabla P)ZP+PZ(\nabla P).
$$
第一项与（VE11）第三行配对，另两项各保留一个投影，用第二行。总归一化误差至多
$$
 C\left[\frac{1+\sqrt{U_c}}{W_0}
       +\frac{(1+\sqrt{U_c})^{1/2}}{\beta^{1/4}}\right].
$$
由于 $W_0^6\le C\beta$，这符合（VE10）。$\mathcal R$ 项直接用全内区粗界 $C\beta^{-1/2}$，$\sigma$ 项只读 $PTP$。在 VE.5 的平移比较中，$\mathcal A T$ 的误差保留右投影，$T\mathcal A$ 的误差保留左投影。因为坐标路只依赖两个起点，在同一端轮换颜色与投影交换，平坦主项的物理轴块为标量。于是这一步只需 $\|TP\|+\|PT\|$，误差至多 $C\sqrt{U_c}/W_0$。源项仍可原样使用全轴一阶响应估计。完成（VE10）。
