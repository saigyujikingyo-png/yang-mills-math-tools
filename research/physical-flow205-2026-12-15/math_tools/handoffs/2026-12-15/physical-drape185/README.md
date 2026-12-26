# 第 185 轮 EX　未钉墙的原带、中心标架和两端小密度

2026-12-17。式号 FD。接 [共同口径](../physical-stride168/INPUT.md)、[FI1–100](../physical-film184/README.md)、[NF1–35](../physical-fuse183/README.md)、[CL1–35](../physical-column184/README.md)。这里给出新推导。使用原稿的无源单盒输入、原热传递与同史必要端。文末复算覆盖有限式，不替代解析证明。

## 结论

正边取单位四元数 \(SU(2)\) 概率 Haar，负向读逆，正面各计一次。真实有限格律
\[
 \rho(dU)=Z^{-1}\exp[-\beta\sum_p(1-\Re U_p)]\,dU,\qquad
 l=1+\log(2+\beta),\quad \beta\longrightarrow\infty,\quad
                      \beta=O(\log L).
\]
\(\Re\) 取基本表示实部半迹。四边各 \(L\) 格。\(\lesssim_l\) 只允许固定 \(C l^C\)。FI6 的 \(D\) 取正配对核积除交换配对核积。共同资料先依原律抽，两份正配对各保留完整原边缘，彼此任意耦合。两套资料间距 \(b\) 按周期最大坐标格距计，可扣掉两格。没有钉侧墙。

**裸面积上端再省一份平方根。** 设 \(l^2\le h\le\sqrt\beta/l^{A_0}\) 是整数，\(b\ge C h l\)，\(A_0,C\) 为充分大固定常数。对两套任意分离的预定原边支撑，分别单侧加工，用独立私种子，在**整圆联合表**上有
\[
 \boxed{\quad
 \sup_{\rm 配对} E\log^+D
 \ \lesssim_l\ \frac{L^4}{b}
    \left(h^{-3}+\beta^{-1/2}h^{-1}+\frac{\beta h}{b}\right).
 \quad}                                                         \tag{FD1}
\]
不用热秩或 S1。固定正物理间隔 \(b\asymp L\) 取最大 \(h\)，得 \(O_l(L^3/\beta)\)。普通、斜向、重接折面都按原支撑算。对一条真时间桥，宽 \(g\le L/2,\ g\ge C h l\)，按 FI3、[LA84–87](../physical-lace183/README.md) 给相容的不重边路径积或报告，支撑共 \(P\) 根原边，包括允许的旧片，得
\[
 \boxed{\quad
 \sup_{\rm 配对} E\log^+D_F
   \ \lesssim_l\ L^3(h^{-3}+\beta^{-1/2}h^{-1})+\beta P/g .
 \quad}                                                         \tag{FD2}
\]
对 [CR1–6](../physical-cross181/ROOT.md) 的两只环区，\(g\) 是内外壳格距，\(g\asymp L\)。同式另加 \(O_l(\beta h L^2)\)。第一只 \(P=0\)，第二只原 \(m\) 用 \(P=O(L^2g)\)，均得 \(O_l(L^3/\beta)\)。所以 CL 中同 \(m\)、换行解释和单列的原对数上端同阶。删到第一只纯中性表也有此上端。没有由此作出 CL 的弱壳判断。

**同一双根表的另一端。** 沿普通 S1 无界支，
\[
 X=K(1)^2/K(2)\to\infty,\qquad X[K(1)K(3)/K(2)^2-1]=O(1),
 \qquad La_{\rm lat}=16u .
\]
\(K\) 在空间 \(u(4,8,32)\)，\(u=2^n u_0\) 量，同史固定相、原尾与参考外盒，先锁定有限物理前缀、几何和精度，按相容加细、扩外盒、最后增物理层，取 \(L\ge X^4\) 和所需固定分母。保留普通 Gauss 全迹、真空首根、整重数、通量标记及共同四体积减法。工作方盒各法向 \(d\) 的首根归零无缝热传递记 \(T_s\)，置 \(c_d=\log(\operatorname{Tr}T_1/\operatorname{Tr}T_2)\ge0,\ W_s=e^{s c_d}T_s\)。NF8 的缝 \(J_d\) 在斜向保留。对 NF3 两张**确实分开的中性短圈表**，用两份独立根，
\[
 \begin{gathered}
 q_d=c_d+1/X,\qquad \Theta(k)=E(1-k/D)_+,\\
 \boxed{\quad 1-\Theta(k)\ \le\
       C\left[X^{-1}+k^{1/4}q_d/X\right],\qquad k\ge1,\quad}\\
 4\log(X/q_d)-O(1)\ \le\
 E[\log D]_0^{4\log(X/q_d)}
 \ \le\ E\log^+D\ \lesssim_l L^3/\beta .                        \tag{FD3}
 \end{gathered}
\]
使用 NF §4 的固定带位置。在 \(c_d\) 有固定正下界的子列上，下端与 NF14 同阶，可与之取优。\(c_d\to0\) 则任一 \(o(X^4/q_d^4)\) 门槛的 \(\Theta\) 趋一。\(c_d=O(1/X)\) 时可到任一 \(o(X^8)\)。FD65a–b 还给任意份独立根的固定和自选重接估计。FD65a 的门槛式可直接用中性真表的 FD62 小密度积分。对数下端若也这样替换，要按 FD65 保留截断误差。

**一张真实对径表可以复算另一端。** 普通四向给完整空间边对径联合表，等价地给两端短圈表加三位相对号的全部联合权。FD73、76a–g 给对上下折面的真实反向检验，包括按箱给误差时可逐次收紧的上端。斜向给对径处各常数格厚的真实原边，FD76h–k 放回半周缝后也得到反向检验。FD76l 将十六向的正向相对熵上控在 \(\log X+O(q_d)\)，反向项是剩余的难点。FD78a–b 的严格正例有同样的各角色热谱及任意多片各自取商的联合律，两带比值仍有可核的差。

这里有两处关键。先对低频参考场作协变 Laplace 平滑，在四维把中心边四次和与普通差分平方和都付在中心曲率平方和上。再在整带只给**块均值**加二次势，在大边处加凸罚。散度换元保留截断行列式，逆向用一份有质量的真非线性方程。全体积的一阶质量迹须在两个方向用同一数值相消。两端小密度用另一种相消，在平方根核的积分中先扣掉同号混合已经占据的部分。

上端仍为裸面积乘对数因子，未到 \(L^{3-\varepsilon}\) 或 \(\log X\)。没有排除普通 S1、极慢支、全零标记堆积，没有证明原号首达、物理质量隙或单尺度 32。

## 1　低频参考场的一个离散估计

### 1.1　协变差分

先做确定性引理。四维周期盒上的边 \(C\) 取单位四元数。函数 \(v\) 为四元数值，内积取实欧氏。用
\[
 S_i v(x)=v(x+e_i)\overline {C_{x,i}},\quad D_i=S_i-I,\qquad
 \Delta_C=\sum_i D_i^*D_i,\qquad
 f^2=\sum_p |1-C_p|^2 .                                         \tag{FD4}
\]
每个 \(S_i\) 为正交算子。下式同样适用于开矩形盒上的自由端 Laplace、只计内边。先证周期式。若 \(\|v\|_\infty\le1\)，则
\[
 \Big(\sum_{x,i}|D_i v(x)|^4\Big)^{1/2}
    +\Big(\sum_{i,j}\|D_jD_i v\|_2^2\Big)^{1/2}
                   \le C_0(\|\Delta_C v\|_2+f) .                \tag{FD5}
\]
确实，第二个根号记 \(B\)。用 \(D_i^*\) 将 \(D_i v\) 从与 \(|D_i v|^2D_i v\) 的配对中移开。三次映射与右乘单位四元数对易，差的模至多 \(C(|a|^2+|b|^2)|a-b|\)。因 \(\|D_i^*D_i v\|_2=\|D_i D_i v\|_2\)，Cauchy 得第一个根号至多 \(C B\)。又
\[
 \begin{split}
 B^2={}&\|\Delta_C v\|_2^2+
       \sum_{i,j}\langle [D_j^*,D_i]D_jv,D_iv\rangle\\
       &+\sum_{i,j}\langle [D_j,D_i]v,D_jD_i v\rangle .
 \end{split}                                                      \tag{FD6}
\]
每个方括号为两次走边次序之差，其点值至多相应面弦长乘公共终点的输入模。同轴交换为零。末两项合计的绝对值至多 \(C f B\)，从而得 FD5。开盒在各端半格偶反射，反折步边取一，镜像反向边读逆。折处每张面平坦，各点 Laplace 正好复制自由端值，反射盒上总平方和只增固定倍数。下文用在开盒的只有四次项和 Laplace。

### 1.2　小曲率盒的逐点归一

取各轴点数 \(\asymp s\) 的开盒 \(Q\)，\(f_Q\) 用盒内面。按 [BT34](../physical-bath171/AREA.md) 选角点树的一个起点，使得单位截面 \(p\) 满足
\[
   \|D p\|_2\le C s f_Q,\qquad
   v=(I+s^2\Delta_C)^{-1}p,\qquad
   \|v\|_\infty\le1,\quad
   \|p-v\|_2\le C s^2 f_Q,\quad
   \|\Delta_C v\|_2\le C f_Q .                                  \tag{FD7}
\]
第一式沿固定坐标次序的树，单步比较至多用 \(Cs\) 张面，平方 Cauchy 后再对起点平均，每面总重至多 \(Cs^2\)。其余由最大值处的邻点和、与 \(p\) 比较 \(\|v-p\|^2+s^2\|D v\|^2\) 及方程。四维标量函数 \(u\) 有
\[
   \sup_Q |u-\bar u_Q|\le C\log(2+s)\|du\|_{4,Q} .
\]
从任一点依次取与盒相交的二进制同心方盒，直至覆盖。相邻平均之差按前一盒的体积和后一盒的二次 Poincaré，至多 \(C s_j^{-2}s_j\|du\|_{2,Q_j}\le C\|du\|_{4,Q}\)，其中 \(s_j\) 是本级点数尺度。用 \(u=|v|\)，有 \(|d u|\le|D v|\)。由 FD5–7，只要 \(f_Q\le c_0/\log^2(2+s)\)，就有 \(\min|v|\ge1/2\)。置 \(p_Q=v/|v|\)，得到
\[
      \sum_{e\subset Q}|D p_Q|^4+
                \|\Delta_C p_Q\|_2^2\le C f_Q^2 .               \tag{FD8}
\]
在每一点先把邻点按边搬回，再对归一化函数作一次 Taylor。二阶余项至多常数乘搬回的邻差平方，差大于 \(1/4\) 时由有界性也成立。由 FD5、FD7 即得。这里没有用小的最大面弦长替换小的**总曲率平方和**。

### 1.3　任意中心场的拼合

在各轴远大于 \(D\) 的周期盒上取 \(D\) 为二的幂，\(2\le D\le\beta\)。盒点数 \(M_0\)。有一套只依赖 \(C\) 和独立种子的点规 \(p\)，令 \(C'=C^p\)，使
\[
 E_p\sum_{x,i}\left(
       |1-C'_{x,i}|^4+\sum_j|C'_{x+e_j,i}-C'_{x,i}|^2\right)
             \lesssim_l M_0 D^{-4}+f^2 .                       \tag{FD9}
\]
以下给出覆盖和拼合细节。

按 \(s=D,D/2,\ldots,1\) 预置每级中心，轴向间距与 \(s\) 可比且至多 \(s\)。在中心放内半径 \(s\) 的最大坐标距方盒作核，半径 \(2s\) 内的非负光滑帽在核上一，支撑再留邻层由半径 \(4s\) 的盒 \(Q\) 包住。帽的一、二阶差分至多 \(C/s,C/s^2\)。从大到小选择。该级所有满足 FD8 小曲率条件且核含前级尚未覆盖点的帽全选，最末级不验条件而用常单位截面。每个较小的选中帽都有一只两倍尺度的候选坏盒，因取它的未覆盖点，上一层任一含该点的核皆未通过。每只坏盒至多被指派固定个本层帽。逐级有界重叠，故选中数 \(k_0\) 满足
\[
         k_0\le C(M_0 D^{-4}+l^5 f^2) .                         \tag{FD10}
\]
将选中帽在各点除以帽值平方和的平方根，所得 \(\chi_b\) 满足 \(\sum_b\chi_b^2=1\)。记 \(s_x\) 是 \(x\) 及其邻点上有非零值的最小帽尺度。分母不小于一，每层只有固定个相邻帽。逐差分得
\[
 |d\chi_b|_x\lesssim_l 1/s_x,\quad
 |\Delta\chi_b(x)|\lesssim_l 1/s_x^2,\qquad
 \sum_x s_x^{-4}\le C k_0 .
\]
末式把每点送给一只最小帽，单帽付 \(O(s^4)s^{-4}\)。

令 \(\zeta_b\) 是独立标准四维高斯四元数，
\[
  Y_x=\sum_b\chi_b(x)\zeta_b p_{Q_b}(x),\qquad
                     p_x=Y_x/|Y_x| .
\]
每个 \(Y_x\) 都是标准四维高斯，零点任定。置
\(a_{xy}^2=E_p|Y_y\bar C_{xy}-Y_x|^2,\ b_x^2=E_p|(\Delta_C Y)_x|^2\)。
乘积差分、FD8 和有界的每层重叠给
\[
        \sum_{xy}a_{xy}^4+\sum_x b_x^2
                       \lesssim_l k_0+ l f^2 .                 \tag{FD11}
\]
确实一阶只含帽差与截面差。二阶含帽 Laplace、截面 Laplace 和一阶积，其平方用两种四次项。最末级每帽只需固定常数。单个协变差在给 \(Y_x\) 后可写成 \(A Y_x+\eta\)，其中 \(\eta\) 独立、\(\|A\|^2+E|\eta|^2\le C a_{xy}^2\)。由 \(E|Y_x|^{-2}<\infty\)，在 \(|Y_x|\ge1/\beta\) 上四次逆矩至多 \(Cl\)，小球余量 \(O(\beta^{-4})\)。按 [FI45](../physical-film184/README.md) 的做法，一阶归一差的四次矩至多 \(C l a_{xy}^4+C\beta^{-4}\)。搬回邻点后先在 \(Y_x\) 处作 Taylor 再求和，归一化 Laplace 二次矩至多
\(C b_x^2+C l\sum_{y\sim x} a_{xy}^4+C\beta^{-4}\)。线性项对总和作回归，只需二次逆矩。

于是 \(\sum E|1-C'_e|^4+\sum E|\Delta_C p|^2\lesssim_l M_0D^{-4}+f^2\)。对 \(a=\Im C'\)，有
\[
 \sum_{x,i,j}|a_{x+e_j,i}-a_{x,i}|^2
   =\|d_1a\|^2+\|d^*a\|^2
   \le C\left(f^2+\sum_e|1-C'_e|^4+\|\Delta_Cp\|^2\right).
                                                                    \tag{FD12}
\]
周期前差分对易给等号。有向面一次和与乘积虚部的差至多四根弦长平方和乘常数。散度为 \((\Delta_Cp)_x\bar p_x\) 的虚部，符号按 \(d u(xy)=u_x-u_y\) 取。实部差用 \(\Re C'_e=1-|1-C'_e|^2/2\)。这证明 FD9。

## 2　真实原场的参考场与涨落

### 2.1　同一工作盒内的选择

取各轴点数在 \([m_0,2m_0]\) 的互不交大盒，\(m_0=\lceil\beta^3/16\rceil\)，铺满原格后作独立均匀平移。每只用 [DA §8.3、DA33–38](../physical-audit149/README.md)、[BT31–32](../physical-bath171/AREA.md) 的四开盒**本盒真实边缘**，给完整原场后逐盒按其解体补图和种子。给图及带噪低读数后，表中中心 \(U_*\) 已定，且有耦合的条件标准高斯。取 \(D=[\beta^{3/4}]_2^\downarrow\)，将本盒临时按周期封口，新增边置一。封口处总面数至多 \(CM_0/m_0\)，付平凡上端即可。于是
\[
 E f^2/M_0\lesssim_l \beta^{-3},\qquad
 E\sum_{e\subset Q}|U_e^{\gamma_{\rm ch}}-U_{*,e}|^2/M_0\le C/\beta,
 \qquad
 \sup_{e\subset Q}|U_e^{\gamma_{\rm ch}}-U_{*,e}|
                      \lesssim_l\beta^{-1/2}.                   \tag{FD13}
\]
\(\gamma_{\rm ch}\) 是送入同一张图的点规。按 BT31 前的约定仅以 \(I/(I+\lambda)\) 接受 DA36 代表，不叠加单盒事件指示。未选中部分的总概率小于任意固定逆幂，可在该支取中心等于原边，单独设高斯项为零。这里及下文 \(\sup\) 在被选中部分用图半径，在未选中部分用零。无需对全圆作成功事件取交。

在这只临时周期盒的中心上施行 FD9，保留原内边，去掉新增边。跨大盒的真实原边先随两端实际点规变换，直接以该变换值为中心。由此在整格上令 \(B=U^\Gamma=C E\)，这是逐边相乘，\(C\) 改指**已变换的中心边表**，\(E\) 是单位四元数偏差。记 \(u_e=|1-C_e|\)。另可对整套做最后一次独立均匀平移，原场一起平移，仍按原律。则每条预定原边及其各向邻边均有
\[
 \begin{split}
 E u_e^4+E|C_{x+e_j,i}-C_{x,i}|^2&\lesssim_l\beta^{-3},&
 E u_e^2&\lesssim_l\beta^{-3/2},\\
 \sup_e|1-E_e|&\le l^{A_1}\beta^{-1/2},&
 \Im B_e&=\Im C_e+G_e+\eta_e,\qquad E|\eta_e|^2\lesssim_l\beta^{-2}.
 \end{split}                                                       \tag{FD14}
\]
第一行只用 FD9、13 和相邻点碰缝概率 \(O(\beta^{-3})\)。期望仍记 \(E\)，偏差边带下标。\(A_1\) 固定充分大。第二行的 \(G\) 在一只大盒内给本盒图、低读数及 FD9 种子后是中心高斯。由 [FI39](../physical-film184/README.md)、[SE55–57](../physical-seam150/README.md) 同样的一阶指数展开，
\[
    \operatorname{Cov}_c G\preceq {\cal R},\qquad
         \|{\cal R}_{ef}\|\le C\beta^{-1}(1+\operatorname{dist}(e,f))^{-2}.
                                                                    \tag{FD15}
\]
确实按图写 \(\exp(a)U^0\)，在 \(a_*\) 处只留一次导，DA38 的线性替换误差均方平均为 \(O_l(\beta^{-2})\)，图半径及有界二阶导给同阶余项。送过 FD9 的两端正交变换仍为逐边有界合同，系数未看本盒涨落。跨盒边的 \(G,\eta\) 皆为零。取给定盒布局下本盒边缘的条件律即可。**没有给全格中心后再使用条件高斯。** 此处临时周期封口只用于 FD9。FI39、SE55 的协方差仍来自原四开盒。

### 2.2　矩形带上的线性估计

以下取真矩形带 \(V\)，每轴至少 \(h\) 点，自由端，或完整保留某些周期轴。总点数 \(N\)，正边集 \(E_0\) 含全部内部步。写
\[
 d v(xy)=v_x-v_y,\quad \Delta=d^*d,\qquad
       m=h^{-1},\quad M=\Delta+m^2 I .
\]
点阵复制到三色时记 \(M_3\)。有
\[
 \begin{gathered}
 (M^{-1})_{xx}\le C,\quad (M^{-2})_{xx}\le C l,\qquad
 \|M^{-1}d^*\|_{\infty\to\infty}\le C h,\quad
 \|d M^{-1} d^*\|_{\infty\to\infty}\le C l .                     \tag{FD16}
 \end{gathered}
\]
前两式为 FI25，可将各轴分为长度 \(h\) 到 \(2h\) 的段再用 FI11。后两式用 FI79 的热积分。对自由轴作端外半格反射，沿周期轴作周期和。一阶差分热核行和或列和由整线对称单峰热核的两倍峰值控制，常数倍的重数无碍。峰值按 Fourier 积分至多 \(C(1+t)^{-1/2}\)。有两个差分时先将时间二分，再分别作一次行列和。乘 \(e^{-t/h^2}\) 积分即得。这里要求矩形，未将任意台阶域的导数算子按整线估计。

将 \(V\) 分成各轴长在 \([h,2h]\) 的点盒。每个点盒和每个方向取一只单位二范的非负权 \(\chi\)，作用于以该盒内点为起点的该向边，距盒界至少 \(h/8\)，由固定内帽重标度而得。\(\|\chi\|_\infty\le C h^{-2},\ \|d^*\chi\|_2\le C/h\)。以 \(P\) 记逐色投影到这些权，\(\|P\|\le1\)，各行绝对和有常数上端。此处的 \(P\) 是投影，和 FD2 的路径数在不同小节使用。按 FI11 的去平均式及 \(\|\chi\|_1\ge c h^2\)，
\[
 m^2\|v\|^2\le C(\|\nabla_0 v\|^2+m^2\|P v\|^2),\qquad
              \|P d q\|\le C m\|q\| .                            \tag{FD17}
\]
\(\nabla_0\) 对各方向的边函数在起点作普通四轴差分，缺向末端可补零，第一式只用于外层已经为零的变量。第二式用 \(d^*\chi\)。用硬的整盒指示会多付一份边界。

由 FD14–16、[FI25–27](../physical-film184/README.md)，
\[
 E\|M^{-1}d^*G\|^2/N\lesssim_l\beta^{-1},
        \qquad E\|P G\|^2/N\lesssim_l\beta^{-1} h^{-2}.            \tag{FD18}
\]
首式对 \(M^{-1}\) 的每一点列 \(v\)，距点 \(\beta^{3/2}\) 外的 \(|dv|\) 一范可忽略，因 FI26 的非负步矩阵行和及 \(h\le\sqrt\beta\)。留下部分只碰固定个大盒。每盒单独用 FD15 的阵序，再用 FI27 的绝对配对，二范三角合计。末式按每个 \(\chi\) 付 \(C\beta^{-1}h^2\)，因支撑内 \((1+\operatorname{dist})^{-2}\) 的行和至多 \(C h^2\)，权数 \(O(N/h^4)\)。不要求不同盒的线性误差独立。

## 3　插入的点规积分

选 \(A_0>A_1+30\)，后面还可加大。用小固定 \(\epsilon\)，置 \(r=\epsilon/h\)。给定孔点 \(H\subset V\)，自由边 \(E_1\) 为 \(E_0\) 中不碰 \(H\) 的边。对给出的单位边 \(W\)，本节将 \(E_0\setminus E_1\) 的值**替成一**再定义所有插入量。这些点仍保留虚点规坐标。记 \(\delta_e=|1-W_e|,\ a_e=\Im W_e\)。将帽 \(\vartheta\) 取成在 \([0,1]\) 为一、在 \([2,\infty)\) 为零的光滑函数，值在 \([0,1]\)。置
\[
 \widehat a_e=\vartheta(\delta_e/r)a_e,\qquad
 \widehat c_e=\sqrt{1-|\widehat a_e|^2},\quad
 {\cal A}(W)\xi=m^2\xi+d^*\big[\widehat c_e(d\xi)_e+
                        (\xi_x+\xi_y)\times\widehat a_e\big].
                                                                    \tag{FD19}
\]
\(\|M_3^{-1/2}({\cal A}-M_3)M_3^{-1/2}\|\le C(r^2+rh)<1/4\)。行列式严格正。点规一阶导中的叉乘次序来自左速度 \(\xi_x W_e-W_e\xi_y\)。

为写凸罚，取 \(\varphi_t(v)\) 非负光滑凸非减，在 \(v\le t/2\) 为零，\(v\ge t\) 后斜率一，\(\varphi_t''\le C/t\)。例如固定一份再按 \(t\) 缩放。取
\[
 V_x=\sum_{e\in E_0:\ |x_e-x|_\infty\le4}\delta_e^2,\qquad
 t_0=c_1r^2,
\]
其中 \(c_1\in(0,1/8)\) 固定。对充分大的固定 \(K_0,K_1\) 置
\[
 \begin{split}
 {\cal P}(W)={}&\tfrac\beta2\|d^*a\|^2+
         \tfrac{\beta m^2}2\|P a\|^2+
          K_0\sum_{x\in V}
            [\beta\varphi_{t_0}(V_x)^2+r^{-1}\varphi_{t_0}(V_x)]\\
   &+K_1\sqrt\beta\, m^2\sum_e\delta_e^2,\\
 b_0={}&K_1 l^3 [N m^4+N m^2/\sqrt\beta+|H|],\\
 {\cal F}(W)={}&(2\pi^2)^N(\beta/(2\pi))^{3N/2}
      \det{\cal A}(W)
       \exp[-3m^2\operatorname{Tr}M^{-1}-b_0-{\cal P}(W)] .
 \end{split}                                                       \tag{FD20}
\]
\(\operatorname{Tr}M^{-1}\) 是单色点迹。\(x_e\) 取正起点。这里的二次势只罚 \(P a\) 到系数 \(\beta m^2/2\)。逐边剩余的系数小了 \(\sqrt\beta\) 倍。对任意场有
\[
                    \boxed{\quad\int {\cal F}(W^z)\,dz\le1 .\quad} \tag{FD21}
\]
孔点上的 \(z\) 不施于实际原边，积分底仍用概率 Haar。

### 3.1　局部片与两种行列式

沿 [FI11–18](../physical-film184/README.md) 分割原 \(h\) 盒。为给下文比较阵留足空间，将 \(H\) 和它的所有邻点都标成必须单点化。任一非单点末盒接触的 \(E_1\) 边弦长四次和至多小固定 \(\epsilon_1^4\)。令 \(J\) 为 \(E_1\) 中 \(\delta_e>\epsilon_1\) 的边，\(E_2=E_1\setminus J\)，\(k\) 是末盒数。依次用点规左乘，固定布局与 \(J\)，在每末盒按 FI14 将相对点规的平均对准一。 
\[
 \begin{gathered}
 k\le C_{\epsilon_1}[N m^4+l(|H|+\sum_e\delta_e^4)],\quad
 T=\sum_Q s_Q^{-2}P_Q,\quad R=d_{E_2}^*d_{E_2}+T,\qquad
                    R\succeq c M,\quad (R^{-1})_{xx}\le C,\\
 \Phi(z)=d_{E_2}^*\Im W^z+T\Im(z\bar z_*),\qquad
 {\cal J}=D\Phi,\quad
 \|R_3^{-1/2}({\cal J}-R_3)R_3^{-1/2}\|\le 1/3 .
 \end{gathered}                                                    \tag{FD22}
\]
\(P_Q\) 是点盒常数投影，\(s_Q\) 是长边点数。\(R_3\) 表复制三色。FI11 及每盒均值项给 \(m^2 I\) 的支配，每根删边的两端都是单点，故全 \(\Delta\) 也被 \(CR\) 支配。其余按 FI16–18，\(\epsilon_1\) 充分小。具体地，同片两规相对值减一记 \(w\)，其虚部与 \(\Phi\) 差的配对至少为 \((1-C\epsilon_1)\langle w,Rw\rangle\)，故单射。导数在边项用 \(\sum\delta_e^2(|\xi_x|^2+|\xi_y|^2)\le C\epsilon_1^2\langle\xi,R\xi\rangle\)（只计 \(E_2\)），在 \(T\) 项用片内的块均方对准。每个 \(k\) 的布局和对准选择总数至多 \(C^k\)，先不计 \(J\)。

所需行列式的比较为
\[
 \begin{split}
 \log\det {\cal A}-\log\det{\cal J}
 \ \le{}&3 m^2\operatorname{Tr}M^{-1}\\
  &+C[k+N l m^4+m^2\sqrt{Nl}\|\delta\|_2+
                      \sum_{\delta_e>r}\delta_e] .
 \end{split}                                                       \tag{FD23}
\]
为验证，矩阵两侧按 \(R_3^{-1/2}\) 合同后加波浪。置
\(A={\cal A}-{\cal J}-m^2I\)。有
\[
 \|\widetilde A\|\le C,\quad
 \|\widetilde A\|_{\rm tr}\le C(k+\sum_{\delta_e>r}\delta_e),\quad
 \|\widetilde{\cal J}-I\|_{\rm HS}^2\le C(k+\sum_e\delta_e^2).
                                                                    \tag{FD24}
\]
算子界用 FD19、22。低项及删边最多 \(Ck\) 秩，有界低项按块均值估，单根删边用两端点逆对角。余下只在 \(\delta>r\) 时有差，单根边颜色块在合同后的迹范数至多 \(C\delta_e\)，还是用点逆对角。末式用 FI19 的 HS 证明。一般实阵 \(I+B\) 可逆时
\[
       \log|\det(I+B)|\le\operatorname{tr}B+\tfrac12\|B\|_{\rm HS}^2
\]
来自 \((I+B)^*(I+B)\) 的对数切线。取
\(B=\widetilde{\cal J}^{-1}(\widetilde A+m^2R_3^{-1})\)。平方项由 FD24、\(\|\widetilde A\|_{\rm HS}^2\le\|\widetilde A\|\|\widetilde A\|_{\rm tr}\) 及 \(\operatorname{Tr}R^{-2}\le C Nl\) 支付，后者用 FD16、22 的特征值序。一次项只须再估
\[
 \begin{split}
 m^2\operatorname{tr}{\cal J}^{-1}
   &\le 3m^2\operatorname{Tr}R^{-1}
        +C m^2\sqrt{Nl}\,(\sqrt k+\|\delta\|_2),\\
 m^2\operatorname{Tr}R^{-1}
   &\le m^2\operatorname{Tr}M^{-1}+C(k+N l m^4).
 \end{split}                                                       \tag{FD25}
\]
第一行以 HS 对偶。第二行先给 \(R\) 加 \(m^2 I\)，逆迹之差至多 \(m^2\operatorname{Tr}R^{-2}\)。加后与 \(M\) 相差至多 \(Ck\) 秩，两逆都不超过 \(m^{-2}I\)，逆差仍至多 \(Ck\) 秩。将 \(m^2\sqrt{Nl k}\) 平方配方得 FD23。保留的一次迹没有乘不定常数。

### 3.2　积分预算

按 FI22，在每片以 \(\Phi\) 换元。各末盒均值的正交补上恰是 \(d^*a\) 的同一投影，删边 \(J\) 两端都是单点。其余 \(3k\) 个坐标只按区间长 \(C\sqrt{|Q|}\) 积。加上 FD20 的高斯常数及布局费用，至多多付 \(C k l\) 的对数。FD23 首项被 FD20 精确消去。其余有
\[
 \begin{split}
 m^2\sqrt{Nl}\|\delta\|_2
    &\le C N l m^2/\sqrt\beta+C\sqrt\beta\,m^2\|\delta\|_2^2,\\
 \sum_{\delta_e>r}\delta_e
    &\le C r^{-1}\sum_x\varphi_{t_0}(V_x),\\
 k l&\le C l^2[N m^4+|H|+\sum_x\varphi_{t_0}(V_x)^2].
 \end{split}                                                       \tag{FD26}
\]
最后一项分 \(\delta_e\le r\) 和其余，前者 \(\delta_e^4\le r^4\)。因 \(l^2=o(\beta)\)，凸罚还能留 \(c\beta |J|\)。求和 \(\sum_J e^{-c\beta|J|}\le(1+e^{-c\beta})^{4N}\)。预留 \(C'k\) 以求和布局，再取 \(K_0,K_1\) 足够大，全部由 FD20 支付。上述收费逐点合并后才换元积分，故 FD21 成立。

## 4　反向试点与同一个质量迹

本节给一份依原场及已选标架的点规概率密度 \(f\)，相对 \(V\) 上的概率 Haar。它将 FD14 的规 \(\Gamma\) 再左乘 \(z\)（只在 \(V\setminus H\) 实施，孔点保留虚变量），记结果为 \(W\)。则按整圆边缘及试点平均，
\[
 \begin{split}
 0\le E\log(f/{\cal F}(W))
       &\lesssim_l N(m^4+m^2/\sqrt\beta)+\beta m^2|H|,\\
 E\delta(W)_e^2&\lesssim_l m^2,\qquad
   \Pr(\delta(W)_e>\rho_0)\lesssim_l\beta^{-3}
                    \qquad(e\in E_1).
 \end{split}                                                       \tag{FD27}
\]
\(\rho_0>0\) 是任意小**固定**常数。首式下端由 FD21。本节的估计均先在完整 \(E_0\) 上做，再挖孔。

### 4.1　受限的高斯仍可分部

在 \(\mathbb R^{3N}\) 的标准高斯上乘
\[
 w(g)=\prod_j w_0((M_3^{-1}g)_j/l^3),\qquad
 Z_w=E_{\rm std} w,\qquad d\gamma_w=w\,d\gamma/Z_w .
\]
\(w_0\) 偶、光滑、对数凹，在 \([-1,1]\) 为一，\((-2,2)\) 内为正，其余为零。可在 \(1<t<2\) 取负对数的二阶导为 \(e^{-1/(t-1)}(2-t)^{-4}\)，从 \(t=1\) 两次积分。任意删去部分因子后的律满足
\[
   E g=0,\qquad E\,e^{s\langle a,g\rangle}\le e^{s^2\|a\|^2/2}.
                                                                    \tag{FD28}
\]
确实可先将各负对数用光滑凸、有界二阶导的全空间势近似，在 \((-2,2)\) 内逐点趋原值，在外趋无穷。例如截住上述非负二阶导再两次积分，在对称端反射。加任意线性倾斜，势 Hessian 仍至少为一。按 FI35 的同步驱动与分部，线性函数方差至多 \(\|a\|^2\)，对对数母函数二阶导积分即可。高斯支配送极限。

FD16 给 \(M_3^{-1}\) 的每行二范平方至多 \(Cl\)。逐个加入因子，每次损失至多 \(C e^{-c l^5}\)，故 \(0\le-\log Z_w\le C N e^{-c l^5}\)。对在支持邻域光滑的向量 \(b(g)\)，若各分量受固定的 \(\beta\) 多项式控制，
\[
       \left|E_w[g\cdot b-\operatorname{div}_g b]\right|
                    \le C_K N\beta^{-K}\qquad(K\text{ 任意固定}).
                                                                    \tag{FD29}
\]
分部后对每个 \(w_0'\) 用只删它的律，导数支撑在尾部，归一比至多二，用 \(M^{-1}\) 行一范 \(m^{-2}\) 即得。没有要求在 \(N\) 个坐标上一致成功的概率接近一。

### 4.2　一份逐点可解的方程

取 \(s_0=m l^{-8}\)。用 FD19 的单边截断，半径改 \(s_0\)，实部恢复正平方根，把 \(C\) 变为 \(C^0\)。该映射在球上全局 Lipschitz 常数一致有界。置 \(B^0=C^0 E\)，沿用 FD14 的**同一**偏差因子。则
\[
 \|1-B^0\|_\infty\le C s_0,\qquad
 |B_e-B^0_e|\le C u_e{\bf1}_{u_e>s_0},\quad
 E|B_e-B^0_e|^j\lesssim_l \beta^{-3}h^{4-j},\quad j=1,2 .
                                                                    \tag{FD30}
\]
大 \(\beta\) 时 \(|1-E_e|\ll s_0\) 因 \(A_0>A_1+30\)。给定这些量，抽 \(g\sim\gamma_w\)，解
\[
 z_x=\sqrt{1-|q_x|^2}+q_x,\quad W^0_{xy}=z_x B^0_e\bar z_y,\qquad
         d^*\Im W^0+m^2q=\beta^{-1/2}g,\quad q_x\text{ 纯虚}.
                                                                    \tag{FD31}
\]
在 \(\|q\|_*=\|q\|_\infty+h\|dq\|_\infty\le l^{-4}\) 内有唯一解且
\(\sup |1-W^0|\le r/4\)。写
\[
 \Im W^0=\Im B^0+dq+R(q),\qquad
  q=M^{-1}[\beta^{-1/2}g-d^*(\Im B^0+R(q))] .
\]
逐边视为 \(q_x,q_x-q_y\) 的函数。当 \(B^0_e=1,q_x=q_y\) 时恒为一的虚部，公共参数导数为零。扣去 \(dq\) 后，公共参数导数上端 \(C(s_0+\|dq\|_\infty)\)，差参数导数上端 \(C(s_0+\|q\|_\infty)\)。于是
\[
 R(0)=0,\quad
 \|R(q)-R(q')\|_\infty\le C m l^{-4}\|q-q'\|_*,
 \quad \|R(q)\|_2\le C m l^{-4}\|q\|_2 .                         \tag{FD32}
\]
末式也可直接用 \(|R_e|\le C(s_0+|q_x-q_y|)(|q_x|+|q_y|)\)。FD16 使右边映射的收缩系数至多 \(Cl^{-3}\)。在零处的范数至多
\(C h\beta^{-1/2}l^3+C h l s_0=o(l^{-4})\)，因为 \(M^{-1}g\) 的每个分量至多 \(2l^3\)。同法在支持的稍大开邻域成立。由隐函数或收缩迭代得解及其光滑性。不同的 \(g\) 产生不同的 \(z\)。

写 \(L_z\xi=\Im(\xi z)\) 为逐点左速度下的导数，
\(B_U\xi=(\Re U_e)(\xi_x-\xi_y)+(\xi_x+\xi_y)\times\Im U_e\)，这个边阵对一般四元数边也按实线性定义。FD31 的左导数是
\[
 J_0=d^*B_{W^0}+m^2L_z,\quad
 \|M_3^{-1/2}(J_0-M_3)M_3^{-1/2}\|\le1/3,\qquad \det J_0>0 .
                                                                    \tag{FD33}
\]
由 FD19 及 \(\|L_z-I\|\le C\|q\|_\infty\)。相对 Haar，点规 \(z\Gamma\) 的密度在试点值满足
\[
 f=(2\pi^2)^N(\beta/(2\pi))^{3N/2}\det J_0
                      \exp(-|g|^2/2)\,w(g)/Z_w .                 \tag{FD34}
\]
这里用的是左速度下的球体积，所以不再加一次 \(q\) 的球坐标雅可比。固定原场及选规种子后，右乘 \(\Gamma\) 保持 Haar。孔点也生成这些变量，只在计算 \({\cal F}\) 及原作用时丢弃它们。

### 4.3　均值、点规和大边

下文 \(W_{xy}=z_x B_e\bar z_y\) 先包含虚孔的两端，\(W'\) 将其碰孔边改为一。利用 FD14、18、30–32，
\[
 \begin{split}
  E\|q\|^2/N&\lesssim_l \beta^{-1}+h^2\beta^{-3/2},\\
  E(\|dq\|^2+\|\delta(W)\|^2)/N&\lesssim_l\beta^{-1},\\
  E\|P\Im W\|^2/N&\lesssim_l \beta^{-1}m^2+\beta^{-3/2}.
 \end{split}                                                       \tag{FD35}
\]
第一行高斯项由 FD16、28 付 \(Cl/\beta\)。在 \(\Im B^0\) 中只对 \(G\) 用 FD18。其余每边均方至多 \(O_l(\beta^{-3/2}+\beta^{-3}h^2)\)，用 \(\|M^{-1}d^*\|\le h\)。非线性余项由 FD32 吸收。第二行对噪声用 \(d M^{-2}d^*\) 迹至多 \(\operatorname{Tr}M^{-1}\)，原边用 \(\|d M^{-1}d^*\|\le1\)，再按三角。末行先用 FD18 估 \(P G\)，再用 FD17、32 估投影后的 \(dq,R(q)\)。从 \(W^0\) 换回 \(W\) 只需 FD30。特别，不能用点规的最大值代替第一行。

逐边 \(\delta(W)\le u_e+C m l^{-4}\)（加大 \(\beta\)）。因而 FD27 第二行已证。若 \(V_x>t_0/2\)，邻近至少一根 \(u_e\ge c r\)，而 \(V_x\le C\sum_{\rm 邻}u_e^2\)，包括先挖孔的值。因此
\[
 E\sum_x\left[\beta\varphi_{t_0}(V_x)^2+
                         r^{-1}\varphi_{t_0}(V_x)\right]
       \lesssim_l N(\beta^{-2}+\beta^{-3}h^3).
                                                                    \tag{FD36}
\]
用 \(V_x{\bf1}_{V_x>t_0/2}\le2V_x^2/t_0\)。挖孔对 \(P\) 的平方项按 \(\|P\|\le1\)，另付 \(C_l \beta m^4 |H|\)。故除散度和行列式外，FD20 相对 FD34 的全部上端不超过 FD27 首行右侧。这里及后文 \(C_l\) 与 \(\lesssim_l\) 同义。

### 4.4　截断只动中心，散度在内部按差分付

置 \(T_e=W'_e-W^0_e\)。有
\[
 \begin{split}
  E\sum_e |T_e|&\lesssim_l N\beta^{-3}h^3+|H|,\\
  E\|d^*\Im T\|^2&\lesssim_l
       N\beta^{-3}(1+h)+ m^2 |H|.
 \end{split}                                                       \tag{FD37}
\]
首式由 FD30。次式先不挖孔。每个方向的内点有前后两边，其差在
\(z_x(C_e-C_e^0)E_e\bar z_y\) 上展开。中心差的差由一致 Lipschitz 性及 FD14 的普通差分支付。另三因子各自沿一步的差至多 \(C m\)，用 FD30 的二次式，故均方至多 \(C_l\beta^{-3}\)。缺前边或后边的点至多 \(C N/h\)，对该方向直接付 \(C_l\beta^{-3}h^2\)。挖孔后再加 \(C\sum_{e\notin E_1}\delta(W)_e^2\)，逐根用 FD27 第二行。**若截断整个原场，前后边差会含裸涨落的差，不能使用这个预算。**

由 FD31 有
\[
  \sqrt\beta\,d^*\Im W'=g+\sqrt\beta\,b,\qquad
                   b=d^*\Im T-m^2q .
\]
于是
\[
   \beta E\|b\|^2\lesssim_l
       N(\beta^{-2}h+m^4+m^2/\sqrt\beta)+\beta m^2|H| .           \tag{FD38}
\]
其中 \(\beta^{-2}h\le m^2/\sqrt\beta\)，用了 \(h\le\sqrt\beta\)。换成一次项时不可取绝对值后按 \(g\) 的大小逐根付。

### 4.5　一次迹的消去

在 FD29 用 FD33 作逆导数。孔边上 \(T_e=1-W^0_e\)，常数一的导数为零，故用
\(\widetilde T_e=T_e-1\) 于孔边、\(\widetilde T_e=T_e\) 于其余边。得到
\[
 \sqrt\beta\,E(g\cdot b)
   = E\operatorname{tr}\left[(d^* B_{\widetilde T}-m^2 L_z)J_0^{-1}\right]
                         + O_K(N\beta^{-K}) .                    \tag{FD39}
\]
分部所需分量界由 FD31、37 的有界边逐点给出，计算对 \(g\) 的导数时中心及原边都已固定。

说明三个比较。对任一 \(J\) 满足 FD33 的相对范数条件，\(J^{-1}\) 的点块条目、\(J^{-1}d^*\) 的点边块条目绝对值至多常数，因为 \(\|M^{-1/2}\mathbf1_x\|\le C,\ \|d M^{-1/2}\|\le1\)。含三个色分量只改常数。因此
\[
 \begin{split}
 |\operatorname{tr}(d^* B_{\widetilde T} J_0^{-1})|
                         &\le C(\sum_e|T_e|+|H|),\\
 |\log\det J_0-\log\det{\cal A}(W')|
                         &\le C(\sum_e |T_e|+m^2\sum_x |q_x|),\\
 |\operatorname{tr}[(L_z-I)J_0^{-1}]|
                         &\le C\sum_x |q_x|.
 \end{split}                                                       \tag{FD40}
\]
第二行沿两阵线段对数求导。FD19 的单边截断一致 Lipschitz，\(W^0\) 全在未截区，故导数按同一条目上端。线段全在 FD33 允许球内。再由 FD16、33，
\[
 \begin{split}
 |\operatorname{tr}J_0^{-1}-3\operatorname{Tr}M^{-1}|
    &\le C\sqrt{N l}\,
          \|M_3^{-1/2}(J_0-M_3)M_3^{-1/2}\|_{\rm HS}\\
    &\le C\sqrt{N l}\,(\|\delta(W^0)\|_2+m\|q\|_2).
 \end{split}                                                       \tag{FD41}
\]
第二行边项用 \(M^{-1/2}d^*\) 的收缩及 FD16 的点逆对角，点项一侧用 \(h\)，另一侧逐点用对角。这里 \(E\|\delta(W^0)\|^2/N\lesssim_l\beta^{-1}\)，由 FD30、35。


FD40 中 \(m^2\sum |q_x|\) 在 \(h>\beta^{1/4}\) 时太大。为此两项一起算。令 \(U_0=J_0-{\cal A}(W')\)。在 FD33 的球内沿线段作一次 Taylor，按合同后的有界逆及 HS 配对，
\[
 \begin{split}
 \log\det J_0-\log\det{\cal A}(W')
 &=\operatorname{tr}(U_0 J_0^{-1})+
    O(\|M_3^{-1/2}U_0 M_3^{-1/2}\|_{\rm HS}^2),\\
 \|M_3^{-1/2}U_0 M_3^{-1/2}\|_{\rm HS}^2
    &\le C\left(\sum_e|T_e|^2+m^2\|q\|^2\right).
 \end{split}                                                       \tag{FD42}
\]
第二行同 FD41，用截断的一致 Lipschitz 性。一次项中恰有
\(m^2\operatorname{tr}[(L_z-I)J_0^{-1}]\)，与 FD39 相加只剩 \(-m^2\operatorname{tr}J_0^{-1}\) 的点项。边项仍按 FD40。FD41 再把这一负迹换成 FD20 所需的同一个单色逆迹。于是
\[
 \begin{split}
 &E[\sqrt\beta\,g\cdot b+3m^2\operatorname{Tr} M^{-1}
                +\log\det J_0-\log\det{\cal A}(W')]\\
 &\hspace{12mm}\lesssim_l N[\beta^{-3}h^3+m^2/\sqrt\beta+
                     m^2/\beta+\beta^{-3/2}]+|H|
          \lesssim_l N(m^4+m^2/\sqrt\beta)+|H|.
 \end{split}                                                       \tag{FD43}
\]
因为 \(|T_e|\le2\)，平方项也可用 FD37 首行。合并 FD28–29、34–38 和 \(\log w\le0\)，即证 FD27。保留 \(L_z\) 的左速度导数、以 \(J_0^{-1}\) 取展开点，两处都用到了真实非线性方程。

## 5　变量积分在矩形带内的衰减

### 5.1　先固定掩码

取充分小的固定 \(\rho_0\)，\(\delta_e\le\rho_0\) 的边取 \(a_e=\Im W_e\) 坐标，实部为正。取活动点集 \(B_0\)，要求每个活动点及其固定格距二十内的点都在 \(V\setminus H\)，且该邻域内所有正向原边都在 \(E_1\)、弦长不超过 \(\rho_0\)。将这些点上**全部四向出边**作为变量，记 \(B\)。每根在半径 \(\rho_0\sqrt{1-\rho_0^2/4}\) 的球上积分。其余固定坐标叫 \(S\)。固定边中和 \(B\) 共用一个局部面、一个 \(V_x\) 或一个散度平方项的，均可用同样的好球坐标。为后面的插值，给所有近边扩大固定邻域时预先相应扩大二十。

把所有碰到 \(B\) 的真实 Wilson 面、FD20 的整个 \({\cal P}-\log\det{\cal A}\)、变量 Haar 的负对数加成势 \({\cal V}\)。只含固定边的原面另算。位于 \(E_0\setminus E_1\) 的实际边不入本势。其余固定边若远离 \(B\) 的局部项，可沿四元数实球内的直线到一。这里 \(\delta_e=|1-W_e|,\ a_e=\Im W_e\) 原样用于 FD19–20，不对这条插值线要求 \(\Re W_e=\sqrt{1-|a_e|^2}\)。在混合参数中，近边用固定的好球坐标，远边即使好也可用四元数坐标。令 \(L_B(z)\) 为固定值 \(z\) 下活动球积上 \(e^{-{\cal V}}\) 积分的对数。以 \(0\) 指所有固定边都为一。则
\[
 \begin{gathered}
 {\cal V}''_{BB}[v,v]\ge c Q[v],\qquad
 Q[v]=\beta(\|\nabla_0v\|^2+m^2\|v\|^2),\qquad
                  \|{\cal V}''\|\le C\beta,\\
 L_B'(0)=0,\qquad \|L_B''\|\le C\beta,\qquad
 \|\partial^2_{S_1,S_2} L_B\|
       \le C\beta h^2 \exp[-c\,\operatorname{dist}(S_1,S_2)/h] .
 \end{gathered}                                                    \tag{FD44}
\]
\(S_1,S_2\) 是任意两批固定坐标。距离取对应矩形中的一步格距，周期轴绕回。最后一条是整批算子范数，有界常数不随横向长度增加。后两条 Hessian 均在允许插值域上。以下证明也包括活动集为空的情形。

### 5.2　截断行列式的导数

给任意一阶差分不超过一的实点权 \(\psi\)，取点、边对角权 \(P_v,P_e\)，条目为 \(e^{\alpha\psi}\)，边取正向起点。\(|\alpha|\le c_2/h\)。在本节 \(P_v,P_e\) 与 FD17 的平均投影 \(P\) 不同。令 \({\cal R}={\cal A}^{-1}d^*\)。有
\[
 \|M_3^{1/2} P_v{\cal R}P_e^{-1}\|\le C,\qquad
 (\log\det{\cal A})''=D_0+D_1,\quad
 \|P_eD_1P_e^{-1}\|\le C .
                                                                    \tag{FD45}
\]
\(D_0\) 只有同边块，在 \(\delta\le r\) 时模至多 \(C\)，其余地方至多 \(C/r\)。确实
\(P_e d P_v^{-1}-d\) 及另一向转置扰动有 \(C|\alpha|\) 的算子上端。两侧用 \(M_3^{-1/2}\)，FD19 的相对范数只增加 \(C(|\alpha|h+\alpha^2 h^2+|\alpha|rh^2)\)，故带权后仍在可逆球内。点质量对角不变。由此得首式。

写 \({\cal A}'[u]=d^*B'[u]\)，二阶类似。每个边行的两个点块上端 \(C|u_e|\)，二阶上端 \(C|u_e||v_e|\) 或截断处的 \(C|u_e||v_e|/r\)。于是
\[
 \partial^2\log\det{\cal A}[u,v]
    =\operatorname{tr}(B''[u,v]{\cal R})
       -\operatorname{tr}(B'[u]{\cal R}B'[v]{\cal R}).
                                                                    \tag{FD46}
\]
首项用点逆对角，得到 \(D_0\)。第二项带权后在第一因子上放 \(P_e B'[u]{\cal R}P_e^{-1}\)，另一因子不带权。这是因为 \(B'[P_e u]=P_e B'[u]\)。首因子 HS 范数至多 \(C\|u\|\)，在中间插入
\(P_v^{-1} M_3^{-1/2} M_3^{1/2}P_v\)，左边用点逆对角及邻点有界权比，右边用 FD45 首式。另一因子同理。截断处 \(1/r\) 只在同边项，不乘在远隔两端的交叉上。

### 5.3　椭圆性及加权变分

变量在外延零。FI33–34 的面展开及格分部给出原面与散度主项的 Hessian 下端
\[
  \tfrac12\beta\|\nabla_0 v\|^2-
        C\beta\sum_x V_x \sum_{|x_e-x|_\infty\le4}|v_e|^2 .
                                                                    \tag{FD47}
\]
其中三次面项 \(\langle d_1 a,Q_2''[v,v]\rangle\) 必须先对所有平移求和，把一阶差分移给乘积，不能先在每张面取模。所有碰到活动量的面和邻差都在完整好球内。FD20 中的凸罚在 \(V_x\ge 2t_0\) 给下端
\(cK_0(\beta V_x+1/r)\sum_{|x_e-x|_\infty\le4}|v_e|^2\)，因 \(\delta_e^2=2(1-\sqrt{1-|a_e|^2})\) 的 Hessian 至少为二倍恒等。它同时吸收 FD45 中超过 \(r\) 的同边项。余下 \(V_x\le 2t_0\) 只负付 \(C\epsilon^2\beta m^2\|v\|^2\)。由 FD17 和块均值势，先选小 \(\epsilon\) 再选大 \(K_0\)。\(\beta m^2\to\infty\)，其余有界 Haar 和行列式项亦可吸收。\(V_x\) 的导数满足 \(|V_x'|^2\le C V_x\)。在凸函数过渡区 \(\varphi_{t_0}''\le C/t_0\) 仍只给 \(C(\beta+1/r)\) 的局部二阶上端。于是 FD44 第一行成立。

对称部分带权后的活动 Hessian 仍至少 \(c'\beta m^2 I\)。原局部项及罚的行和是 \(C\beta\)，对称化产生 \(\cosh(\alpha(\psi_i-\psi_j))-1\) 的相对扰动，总范数至多 \(C\beta \alpha^2\)。平均投影项的范围 \(C h\)，行和 \(C\beta m^2\)，扰动仍是 \(C\beta \alpha^2\)。FD45 的同边项不动，其余只需 \(O(1)\)。取 \(c_2\) 充分小。整个带权 Hessian 的算子上端仍为 \(C\beta\)。

另有不带权的混合估计，对任意固定坐标变化 \(w\)，
\[
        |{\cal V}''[w,v]|\le C\sqrt\beta\|w\|\sqrt{Q[v]} .        \tag{FD48}
\]
局部项只碰距固定起点有界格数的活动边。同一方向的变量在那个固定点为零，故沿短路作差并一次 Cauchy，重复数有界。平均项直接用 \(C\beta m^2\|w\|\|v\|\)，行列式的交叉项用 FD45 的 \(C\) 上端。所有固定点要同时留四向零变量正是为此。

### 5.4　带边界的协方差

在活动球积上对固定边求导，
\[
    L_B''[w,z]=\operatorname{Cov}(\partial_w{\cal V},\partial_z{\cal V})
                    -E\,{\cal V}''[w,z].                         \tag{FD49}
\]
不带权时换成 \(Q^{1/2}\) 坐标，沿同步驱动的变分方程由 FD44 首行收缩 \(e^{-ct}\)，用 FD48 和分部积分得协方差至多 \(C\beta\|w\|\|z\|\)。带权时回原坐标，\(\psi\) 取到 \(S_1\) 的格距。变分方程 \(J_t'=-{\cal V}''_{BB}(X_t)J_t,\ J_0=I\) 给
\(\|P_e J_t P_e^{-1}\|\le e^{-c\beta m^2 t}\)。由
\[
 -\partial_t\int F P_tG\,d\mu
       =\int\nabla F\cdot\nabla P_tG\,d\mu,\qquad
 dX_t=-\nabla{\cal V}\,dt+\sqrt2\,dB_t
\]
和带权混合块的 \(C\beta\) 上端，将两端权移到固定坐标，得
\[
 C\beta^2 e^{-c\operatorname{dist}(S_1,S_2)/h}
                  \int_0^\infty e^{-c\beta m^2 t}\,dt
          \le C\beta h^2 e^{-c\operatorname{dist}(S_1,S_2)/h}
\]
的协方差算子界。直接二阶项同阶或更小。所有近边的同时共轭不变性给 \(L_B'(0)=0\) 的虚部分量。远边的实部分量只经 \(\delta^2\) 及截断，固定值一处导数为零。

为明确上述球积上的分部，给出全空间逼近。固定好球半径为常数。主势先在两倍好球内保留原式，常数预先使 FI34 等在该处成立。对局部非二次项在三倍球外光滑截断。散度与块均值二次式全空间保持。将每个活动坐标径向夹回两倍球比较 Hessian。行列式对大于两倍球的变量本来已截断到 \(\widehat a=0\)，向外一直用此值，行列式导数在夹回处和夹回前相同。其余损失只在含出球变量的有限程项内，至多 \(C\beta\sum_{\rm 同项}|v_e|^2\)。按 FI35，对同项内每对活动边（含自身）加
\(C'\beta \psi(|a_e|^2+|a_f|^2-3\rho^2)\)，\(\rho\) 为好球半径，\(\psi\) 光滑凸非减、非正处零、过 \(\rho^2\) 斜率一。该罚不动球积，且在需补的地方足以恢复下端。再加逐边凸硬壁逼近 \(n\psi_0(|a_e|^2-\rho^2)\)，非正处零、正处严格正且远处线性。它没有异边块，不动带权扰动。固定边导数作为协方差中的函数用相同的光滑延拓，FD48 仍成立。各个有限 \(n\) 的梯度 Lipschitz 且测度有高斯尾，变分方程与分部有界。最后支配收敛回球积。这样不会用整圆大小估算硬球逃逸概率。

## 6　把矩形放在真带里

沿 FI55，路径预定，各路互不重原边。与同给的固定旧片须完全不交或全重可删。每路给精确积或关于该积的独立正似然，逐根边视作一路。条件坐标须与两端交换相容，跨两侧的路径保留可解回的内边。若只有一端的资料则留作单侧项。

取 \(H_*= \lceil A_2 h l\rceil\)，其中 \(A_2\) 为充分大固定数。此节 \(P\) 恢复为给定路径的总边数，\(P_j(v)\) 计支撑中起点距切口高度 \(j\) 至多 \(v\) 的根数。先给一条时间带取其中央三分之一的 \(j\)。取 \([j-10H_*,j+10H_*]\) 乘全空间作 \(V\)，并与两个端盖留正距。若是 \(x,t\) 上的方壳，取方形高度为 \(j\) 的四边，各从两头让开 \(30H_*\)，余下长直段向两边各扩 \(10H_*\)，乘余两轴。四只矩形带互不相触。\(H\) 取在 \(V\) 内碰给定支撑的所有点。可按各矩形分开使用 FD20。全矩形点数合计 \(N\le C L^3 H_*\)，有
\[
  |H|\le C P_j(11H_*),\qquad
          \overline{P_j(v)}\le C(v+1)P/g .                      \tag{FD50}
\]
横向太短不足 \(h\) 的段可全部留给转角。本文的两只方壳在充分晚都不需这一步。

### 6.1　换序及活动积分

给真实端盖及共同资料，记正向的两份积分积为 \(Z_\parallel\)，换掉高侧的为 \(Z_\times\)。有限格用连续原边正积分版本。先在**交换**两份插入各自 FD20。点规只在未碰资料的带点施行，由 FD21，交换的插入积分至多 \(Z_\times\)。给路径时按 [FI55](../physical-film184/README.md) 的坐标。一条跨越高低侧的给定路径，选切口附近一根内边换成整个有序积，Haar 行列式一。正向、反向读都有唯一解。各路互不重边。交换其它高侧边，保持本路积，最后解回这一根。每根解回只付 \(C\beta\) 的原面损失，总额 \(C\beta P_j(3)\)。同侧路径的全根一起换或一起留。精确同值或同报告的两份似然相乘不变。旧片原边始终相同。所有给定支撑都不会进入插入的保留边。

在每只 \(V\) 上用两份之并判坏边 \(J_*\subset E_1\)，即任何一份 \(\delta_e>\rho_0\) 均列入。距带外、孔、或坏边端点不超过固定四十格的起点全部固定，其余起点为 \(B_0\)。未被积分的边中属于 FD44 的固定层记为 \(S\)。再将起点在高侧的固定原边同时交换，其余留原位。布局由两份共同决定，各个活动边只须在同一好球内，两份内部积分在固定边给定后分开。固定边是否为坏的指示和球域都保持不变。所有全在固定层的原面只有横跨切口或碰解回边才会改变。除转角外，跨口又全固定，必在距孔或坏边有界格数处。转角包括矩形两头的有界格余量及未覆盖的原切口，一共至多 \(C L^2 H_*\) 张跨口面（真时间带为零）。这些全固定原面按 \(C\beta\) 逐张支付。

还要比较两份 FD44 的 \(L_B\) 之和。先把所有高度在 \([j-2H_*,j+2H_*]\) 的固定坐标暂置零。它们可在一个共同的参数域做直线插值。固定分量范数由 \(C\delta_e\) 控制。先只开高度在 \([j-4H_*,j+4H_*]\) 的固定值，用 \(L_B'(0)=0\) 和 FD44 的不带权 Hessian，再开余下的，用远隔批的混合导数。对换后恢复同理。去掉中心固定值后，两批外固定值相距至少 \(4H_*-O(1)\)，真正交换的四项混合差也只用 FD44 末式。总上端
\[
       C\beta\sum_{e\in S:\ |R(x_e)-j|\le4H_*,\ i=1,2}
                   \delta(W^i)_e^2+C N\beta^{-5}.               \tag{FD51}
\]
\(R\) 是所在矩形的切口高度。两批长度最多为 \(C\sqrt N\)，故选大 \(A_2\) 足够。近切口的这些 \(S\) 坐标只在孔和坏边的固定邻域或转角的固定邻域。孔边本身在插入里为一，不以未变换的实际边计费。靠坏边按 \(C\beta |J_*|\) 支付，转角固定边按 \(C\beta L^2 H_*\) 支付，因固定的边界层只占矩形两头常数格厚。

以上得一非负、依两份固定值的损失上端 \({\cal E}\)，其在试点下满足
\[
 \begin{split}
 E{\cal E}\lesssim_l{}&
 N(\beta^{-5}+\beta^{-2})+\beta m^2 P_j(11H_*)+
 \beta P_j(100)+{\cal C},\\
 {\cal C}={}&0\quad\text{真时间带},\qquad
              C\beta L^2H_*\quad\text{两只方壳分别}.
 \end{split}                                                       \tag{FD52}
\]
用 FD27 的逐根坏概率和靠孔的逐根平方，后者先去掉随机的固定层指示。孔附近的全固定原面只有切口上固定格厚的部分，归入 \(P_j(100)\)，并未让每个孔都付 \(\beta\)。

### 6.2　换序方向与真实平均

如 [FI52–53](../physical-film184/README.md)，先交换固定值，再恢复活动积分，可写成
\[
 Z_\times/Z_\parallel
       \ge E_\parallel\left[e^{-{\cal E}}\prod_{i=1,2}{\cal F}(W^i)\right].
                                                                    \tag{FD53}
\]
这里正向是在固定端盖和资料下各自补真的内部桥。只将各个矩形的插入相乘。随后可给每份原边补到整圆，并沿带内点规作 Haar 平均，再分别保留 FD34 支持的部分并除以密度。原作用和固定资料保持，插入量及 \({\cal E}\) 在变换后计算。给每份完整原场，各矩形可独立选试点种子。Jensen 给
\[
 E\log^+D_F\le E\big[{\cal E}
             +\sum_{V,i}\log(f_{V,i}/{\cal F}_{V,i})\big] .      \tag{FD54}
\]
取正部的理由是先给端盖、共用资料，右侧的条件均值由 FD21 和非负损失为非负。FD27 用在**最后无条件的每份边缘**，包括原弧的真实闭合权。不在罕见资料下套单盒输入。代入 FD50、52、27 并按 \(j\) 平均，注意 \(m^2 H_*=O_l(1)\)，即得 FD2 及方壳附项。孔支撑可以为零。

### 6.3　两套任意分离的支撑

取周期轴分点，各粗段长在 \([b/100,b/30]\)，整数误差改常数即可。每个积胞按其中心距第一套支撑的距离是否超过 \(b/2\) 判高、低。按正边起点归胞。所有第一套原边及其 \(b/4\) 邻域在低侧，第二套同理在高侧。切口为异侧邻胞的共面，其总三面积至多 \(C L^4/b\)。每面在三个切向各从两头让开 \(30H_*\)，余下部分往法向各扩 \(10H_*\) 作矩形带。取 FD1 中的宽度常数足够大。它们互不接触，内部只有这个单一切口，且一切点规都避开两套原支撑。总点数和需直接处理的转角量满足
\[
            N\le C L^4 H_*/b,\qquad
             {\cal C}\le C\beta L^4 H_*/b^2 .                   \tag{FD55}
\]
第二式因每只三维面余下的切口至多 \(C b^2 H_*\) 个起点，矩形的切向固定层也只有同阶。若某张原面跨越几个粗胞，其起点仍在同一有界邻域。这里整圆直接交换，不用指定一条闭合弧。用 FD54 即得 FD1 的原边版。

对加工表按 [FI7](../physical-film184/README.md) 的底测度解体版本。给两组报告后分别补真实原边，交叉核由两侧底条件作积平均，实际配对核恰消去，故
\[
     D_{\rm 报告}^{-1}
       = E(D_{\rm 原边}^{-1}\mid\text{两组已配对报告}) .         \tag{FD56}
\]
奇异配对也要用此版本。取 \((-\log t)_+\) 即得 FD1 全式。对于方壳，给 \(m\) 后环区以外只余单侧权，也可对其真联合表作单侧加工。这里不据此断言任意单弧给报告后都有 FD56。

由 [BR24–25](../physical-braid183/PRICE.md)，同 \(m\)、各用自己的 \(m\) 解释行、单列三种对数平均为 \(2(\mathcal I+\mathcal R), 2(\mathcal I+\mathcal R),\mathcal I+\mathcal R\)。换到正部最多加 \(1/e\)。又由 [FI97–100](../physical-film184/README.md)，两套间隔 \(b\asymp L\) 的全联合表在读完 \(n\) 份各有真实边缘的记录后任选置换，最大重接对数的期望至多
\[
             C_l\, n L^3/\beta .                               \tag{FD57}
\]
用独立双根，NF17 的 \(\log^+\Omega\) 均值至多 \(C_l L^3/\beta+2/e\)，未把 \(\Omega\) 当成归一密度。以上都是同一有限原表的比较。

## 7　独立双根，先扣掉同号混合的亲和度

FD1–2 不用谱。本节改用 NF3 原折面及 §4 的区位，兼用普通与十二个斜向。先保留折面上全部原边，记联合律 \(J\)、边缘积 \(\pi=\nu\otimes\eta\)、\(\Lambda=dJ/d\pi\)。这一节直到取商前，\(\Lambda\) 还没有删中心位。对任意常数 \(K>1\) 定义
\[
 \begin{split}
 A(J)&=\int\sqrt{X\Lambda}\,d\pi,\qquad
 B_K(J)=\int\min(\sqrt{X\Lambda},K\Lambda)\,d\pi,\\
 q_K(J)&=A(J)-B_K(J)
      =\int(\sqrt{X\Lambda}-K\Lambda)_+\,d\pi
      =E_J\big(\sqrt{X/\Lambda}-K\big)_+ .
 \end{split}                                                       \tag{FD58}
\]
全边版本的结论是
\[
          A(J)\le \sqrt{X e^{c_d}/\operatorname{Tr}(W_1J_d)},
  \quad B_K(J)\ge1-O(1/X),\quad q_K(J)\le e^{c_d/2}-1+O(1/X)
                                                                    \tag{FD59}
\]
对充分大固定 \(K\) 成立。首式由 [NF6–9](../physical-fuse183/README.md) 的正反循环及常单位向量配对。这里要用**整条折面绕一次**，故分母为 \(X+O(1)\)，斜向 \(J_d\) 仍在。对可缩壳不宣称此式。

说明第二式。按 [XD67](../physical-diagonal176/MULTI.md)、[NF21–28](../physical-fuse183/README.md)，保留原号而**未取中心轨道**时，两张全边折面的真行律、真列律分别记 \(\mu_i,\gamma_i\)，则
\[
 Q=\sum_i p_i\mu_i\otimes\gamma_i,\quad
      {\rm TV}(J,Q)\le C/X,\qquad
  \sum_i p_i\mu_i=\nu,\quad\sum_i p_i\gamma_i=\eta,\quad
   \#\{i\}=X+O(1),\quad p_i\le C/X .                            \tag{FD60}
\]
确实先在各自包含折面的分离整带用 B17 及换到实际等变号的 XD67，再推给两套全边。指定中心分量和 \(F_d\) 的位置沿 NF §4。斜向用实际未读隙的半周缝，不取无缝表的边缘冒充原律。FD60 不要求从单折面准确读号。

对正测度 \(P,R\) 写
\[
 F_K(P,R)=\int\min(\sqrt{p r},Kp)\,d\lambda,\qquad
  p=dP/d\lambda,\quad r=dR/d\lambda .
\]
它分别非减、联合凹、一次齐次，且第一变量在固定 \(R\) 下对一范 \(K\)-Lipschitz。最后一条只因标量斜率在切换前是 \(K\)，切换后至多 \(K/2\)。余下用 \(\pi\) 展开为全部号对的积，
\[
 \begin{split}
 B_K(J)=F_K(J,X\pi)
 &\ge F_K(Q,X\pi)-2K{\rm TV}(J,Q)\\
 &\ge\sum_i F_K(p_i\mu_i\otimes\gamma_i,
                    Xp_i^2\mu_i\otimes\gamma_i)-O(1/X)\\
 &=\sum_i p_i\sqrt{Xp_i}-O(1/X)
      \ge\sqrt{X/\#\{i\}}-O(1/X).
 \end{split}                                                       \tag{FD61}
\]
这里 \(K\ge\sup_i\sqrt{Xp_i}\)。次行只保留同号部分，再用超可加性。末步用凸性。故 FD59 成立。单独对 \(A\) 作平方根连续性换律会放大误差。必须截在 \(Kp\) 再作第一步。

### 7.1　只在实际中性表上读

记 \(\bar J,\bar\pi,\bar\Lambda\) 为 NF3 原短圈表的真律、边缘积和密度比。NF5、10 将 \(\bar\Lambda\) 提回全边后恰为
\[
       \bar\Lambda(y,z)=\tfrac18\sum_{a\in G}\Lambda(y,a z),
       \qquad G=\mathbf F_2^3 .
\]
这里两侧走廊共用一个相对位。两边缘各自对 \(G\) 不变。于是取 \(K_*=K\sqrt8\)，有
\[
 \boxed{\qquad
 q_*:=q_{K_*}(\bar J)
    \le\sqrt8\,q_K(J)\le C(c_d+1/X).
 \qquad}                                                          \tag{FD62}
\]
逐点对平方根用和上界，再把正部移到各项，因 \(K_*/8=K/\sqrt8\)。若在 NF11 上先付八倍，再对中性号用 FD61，则两端常数不能这样约消。这里的 \(q_*\) 完全只读中性表。特别，知道 \(q_*\) 小本身就够用，下节的有限式不要求知道 \(c_d\)。即使没有预先给出 \(p_i\) 的常数上界，\(K\) 可固定为二，因 \(\sum_i(Xp_i-1)^2=O(1)\)，\(\sqrt{Xp_i}>2\) 的项合计损失也只有 \(O(1/X)\)。

## 8　实际两端的四角与单列

本节仅记 \(P=\bar J,\ \pi=\bar\pi,\ a=\bar\Lambda\)。先在任一固定格上选 \(Q>0\) 使 \(q_*\le Q\)，不要求 \(Q\ge1/X\)。对 \(0<z\le1\)，
\[
 \begin{split}
 P\{a<X/(K_*+Q/z)^2\}&\le z,\\
 \pi\{a>4Q^2/(X z^2)\}&\le z+4K_*^2/X .
 \end{split}                                                       \tag{FD63}
\]
首式按 FD58 末项，次式在 \(a\le X/(4K_*^2)\) 用
\(\sqrt{Xa}-K_*a\ge\sqrt{Xa}/2\)，余下用 \(\int a\,d\pi=1\)。注意第二行使用**实际两端单独抽取**，没有把一根的两侧直接重抽成某种同号条件律。

两独立根的两次正项各有 \(P\) 律，两交叉项各有 \(\pi\) 律。单列 \(D^\circ=a(Y,Z)/a(Y',Z)\) 中 \(Y'\) 另从真实行边缘独立抽。只用并集就得
\[
 \begin{gathered}
 b(z)=\frac{X^2 z^2}{4Q^2(K_*+Q/z)^2},\\
 \Pr\{D<b(z)^2\}\le 4z+8K_*^2/X,\qquad
 \Pr\{D^\circ<b(z)\}\le 2z+4K_*^2/X .                          \tag{FD64}
 \end{gathered}
\]
特别，若 \(Q\le C_1\) 且 \(p=1,2\) 分别指单列与双根，\(D_p=D^\circ,D\)，则
\[
 \begin{split}
  E\min(1,k/D_p)
       &\le C[X^{-1}+(k(Q/X)^{2p})^{1/(4p)}],\\
  E[\log D_p]_0^{\,2p\log(X/Q)}
       &\ge 2p\log(X/Q)-C[1+X^{-1}\log(X/Q)] .
 \end{split}                                                       \tag{FD65}
\]
假定第二行 \(Q<X\)。确实 \(b(z)\ge c(X/Q)^2z^4\)，先选 \(z\) 给下尾，再用 \(\int_0^1\Pr\{D_p<k/t\}\,dt\)，积分 \(t^{-1/(4p)}\) 有限。第二行沿对数阈值积分。取 \(Q=C(c_d+1/X)\) 证明 FD3 的对数下端（阈值的固定倍数只影响有界项）。也可用 \(Q=q_*+1/X\)，不加 \(1/X\) 时照 FD65 保留第二个误差。用 FD64 原式设 \(v=(k(Q/X)^{2p})^{1/(2p)}\)，选 \(z=C(v+\sqrt{Qv})\) 截到一，所得第一行右端还可改为 \(C(X^{-1}+v+\sqrt{Qv})\)。FD63–66 只用两独立根。FD1 的上确界范围更大。

同根的 NF17 也可直接用。若孤立两室的 \(\Theta_{\rm box}(k)\to0\)，则
\[
       \frac{X^4}{Q^4 k^2\Omega}=O_{\Pr}(1) .                    \tag{FD66}
\]
两只孤立小表超过 \(2k\) 的事件按 NF16 总付 \(4\Theta_{\rm box}(k)\)，余下用 FD64。若有 \(n\ge2\) 份独立根读 FI99 的 \(H_n\)，用 \(Q=C(c_d+1/X)\)，有
\[
       2n\log(X/Q)-O(n)\le H_n\lesssim_l n L^3/\beta .          \tag{FD67}
\]
首端取任一无不动点置换，每个交叉对均给真实边缘积，平均等于 \(n E\log D/2\)。FD65 的截断下端到未截只须另付 \(1/e\)。常数不随 \(n\) 增长。

### 8.1　用两条交叉项同时截断，恢复四分之一次幂

对双根可以改进 FD65 的门槛依赖。这里同时证明任意 \(n\ge2\) 份独立记录的版本。写
\[
 H=\sqrt a,\quad C(y,z)=H(y,z)\mathbf1_{\{a(y,z)\le X/(4K_*^2)\}},
 \qquad \alpha=\|H:L^2(\eta)\to L^2(\nu)\|^2_{\rm op}.
\]
本小节的 \(\nu,\eta\) 为**中性**的真实两边缘。由 FD58 及 NF11，
\(\int C\,d\pi\le 2q_*/\sqrt X\)，\(\alpha\le 8 e^{c_d}/\operatorname{Tr}(W_1 J_d)\)。任取一个无不动点置换 \(\sigma\)，记 \(a_{ij}=a(Y_i,Z_j)\)，\(D_\sigma=\prod_i a_{ii}/a_{i,\sigma(i)}\)，\(G_\sigma\) 为所有交叉密度都不超过上述截值。则有有限表式
\[
 \begin{split}
 E[D_\sigma^{-1/(2n)}\mathbf1_{G_\sigma}]
   &\le\sqrt\alpha\int C\,d\pi,\\
 E\min(1,k/D_\sigma)
   &\le\frac{4n K_*^2}{X}+2q_*\,k^{1/(2n)}\sqrt{\alpha/X}.
 \end{split}                                                       \tag{FD65a}
\]
首行对任意严格正联合表成立。把左端换到底 \(\pi^{\otimes n}\) 上，交叉因子为 \(\prod_i C_{i,\sigma(i)}^{1/n}\)，正项按几何平均至多
\[
   \prod_i a_{ii}^{1-1/(2n)}
        \le \frac1n\sum_j H_{jj}\prod_{i\ne j} a_{ii} .
\]
固定 \(j\)，先积 \(Y_j,Z_j\)。两条入出交叉分别以 \(Z_j,Y_j\) 为变量，其间恰有 \(H_{jj}\) 一项。用算子范数以及 \(2/n\le1\)，上端是
\[
 \sqrt\alpha
 \left(\int C(y,Z_{\sigma(j)})d\nu(y)\right)^{1/n}
 \left(\int C(Y_{\sigma^{-1}(j)},z)d\eta(z)\right)^{1/n}.
\]
剩下各份都是独立的真配对。连同尚未积分的 \(n-2\) 根交叉，对这 \(n\) 份因子用等指数 Hölder，每份去幂后均值都等于 \(\int C\,d\pi\)。二循环时入边与出边的其余端属于同一份，也适用。第二行把 \(G_\sigma^c\) 按并集另付。\(n=2\) 取 FD62 即给 FD3 第一行。直接用 \(E D^{-1/4}\) 而不先限制两条交叉，遇到同号碰撞会丢掉小因子 \(q_*\)。

### 8.2　样本多于号数时也可读完再重接

最大重接的下尾有另一种不随样本数变差的估计。令
\(H^{\max}_n=\max_{\sigma:\ \sigma(i)\ne i\ \forall i}\log D_\sigma\)，只在本段要求无不动点，原 FI99 若允许恒等则更大。对 \(q_*\le Q\le C_1,\ Q>0\)，任意 \(n\ge2\)、
\(u\ge0\) 有
\[
 \Pr\{H^{\max}_n<2n\log(X/Q)-n u\}
                      \le C(e^{-u/4}+X^{-1}).                   \tag{FD65b}
\]
给一行的 \(Y_i\)，每个 \(j\ne i\) 处 \(a_{ij}>X/(4K_*^2)\) 的概率至多 \(p=4K_*^2/X\)，且这些事件条件独立。列同理。若 \(n<16\)，直接排除全部超限交叉。若 \(n\ge16\)，任一行或列的超限数大于等于 \(\lceil n/8\rceil\) 的概率至多 \(2^n p^{\lceil n/8\rceil}\)。合计至多 \(2n\,2^n p^{n/8}=O(1/X)\)，对大 \(X\) 一致。排除这些事件后，禁用对角和超限位置，每行列还可用至少 \(3n/4\) 格（小 \(n\) 时用全部非对角）。大 \(n\) 可反复取走 \(\lfloor n/4\rfloor\) 个边不交的完美匹配。每次二分图的两侧最小度至少 \(n/2\)，小集合的邻集由单点度数保证，大于半数的集合有全部邻点，故有完美匹配。小 \(n\) 用各循环平移。

于是有一项无不动点重接满足
\[
 \frac{\sqrt X}{n}\sum_i H_{i,\sigma(i)}
       \le C\,\widehat m,\qquad
 \widehat m=\frac{\sqrt X}{n(n-1)}\sum_{i\ne j} C_{ij},
 \quad E\widehat m\le 2Q .
\]
对正项令 \(\widehat b=n^{-1}\sum_i\sqrt{X/a_{ii}}\)，由 FD58 有 \(E\widehat b\le K_*+Q\)。分别用对数凹性，
\(H_n^{\max}\ge2n\log(X/Q)-2n\log(C\widehat b\,\widehat m/Q)\)。
最后对两个因子各以 \(e^{u/4}\) 量级作 Markov 即得 FD65b。此处未要求读数总数先固定再沿支送极限。


### 8.3　有限表误差

对同一报告域上两张表 \(P,\widetilde P\)，记 \(\delta=\|P-\widetilde P\|_1\)，边缘积随表变。由 \(\|\pi-\widetilde\pi\|_1\le2\delta\)、两份平方根差的二范界和正部收缩，
\[
 |q_{K_*}(P)-q_{K_*}(\widetilde P)|
      \le (1+\sqrt2)\sqrt{X\delta}+K_*\delta .                  \tag{FD68}
\]
在任一共同支配底上用 \((\sqrt{X p\pi}-K_*p)_+\) 即可。固定格的递细有限分箱，按真实边缘积的条件密度平均可一范恢复 \(a\)，故 \(q_*\) 可恢复。单用粗表的同一正部统计量不能作上界。实际求出 \(O(1/X)\) 的精度，充分条件是 \(\delta=O(X^{-3})\)，未给随格一致的箱数。

**一张粗的中性表也能给另一种单侧界。** 按 FD60 将混合推到中性表，同一中心轨道上的条件行、列律各自相同，故只剩 \(M=\# I\) 个乘积项。设此混合到中性真表的 TV 至多 \(\varepsilon\)，用真实混合边缘。独立地粗化两侧并记新表 \(P_0\)、边缘积 \(\pi_0\)。若 \(M_0\ge M,\ s=\sqrt{X/M_0},\ K_*\ge3s/2\)，则
\[
 \boxed{\qquad
 q_{K_*}(P)\le
 \int\sqrt{X\,dP_0\,d\pi_0}-\sqrt{X/M_0}+2K_*\varepsilon .
 \qquad}                                                         \tag{FD68a}
\]
第一项来自平方根亲和度在粗化下只增。用 FD61 的截断步骤，给轨道质量 \(p_o\)，令 \(t_o=\sqrt{Xp_o}\)。对所有 \(t\ge0\) 有
\(2t^2\min(t,K_*)\ge 3s t^2-s^3\)，因未截时差为 \((2t+s)(t-s)^2\)，截后用 \(2K_*\ge3s\)。按 \(o\) 加总、除以 \(2X\)，得 \(B_{K_*}(P)\ge s-2K_*\varepsilon\)。这里不必知道单个轨道质量。由 NF20 可取 \(M_0=X-7m_{\rm el}+O(1)\) 的上界，或只取 \(X+O(1)\)，且 \(\varepsilon=O(1/X)\)。若一张粗中性表的首项已接近 \(s\)，便能直接用于 FD65a，毋须控制 FD68 的全密度误差。若粗化太多，首项可达 \(\sqrt X\)，则该界可能无效。

对独立伙伴还有精确条件式
\[
 q_*=
 E_P\left(\sqrt{X E[D^{-1}\mid Y,Z]}-K_*\right)_+             \tag{FD69}
\]
按独立伙伴解体得 \(E[D^{-1}\mid Y,Z]=1/a(Y,Z)\)。此式有小分母，开根再取正部的函数并非全程凹或凸，不能把有限次伙伴抽样直接当作上端。

## 9　FI2 的真实两端上端

以下固定普通 \(t\) 向及 NF3 的实位置。这里可以把一项比 FD1 易于解释的**实际数据上端**化到两张对径直片上。它取决于小密度的对数尾，未取得随格一致的数值。用 \(a=1/4,\ F_s=\operatorname{Tr} W_s,\ c=c_t\)，\(F_1=X+O(1)\)。在 \(t=1/8,3/8,5/8,7/8\) 取完整空间片，前两片间及后两片间的两条**闭带**分别含 \(Y,Z\)，余下两个间隙同宽 \(a\)。各带取在点规与三个空间平坦中心同时作用下的商，所得联合表记 \(J_B\)。中心在一条带上同时作用于两端。写
\[
 H_s(x)=W_s(x,x),\quad m_1(x)=H_1(x)/F_1,\quad
 R_s(x,y)=W_s(x,y)/\sqrt{H_s(x)H_s(y)},\qquad
 J_s(x,y)=W_s(x,y)W_{1-s}(y,x)/F_1 .
                                                                    \tag{FD70}
\]
两片底是各自空间边积 Haar。按 [C1](../physical-label118/CIRCLE.md)，\(0<R_s\le1\)，\(R_s\) 为短圆两种起点下中点律的亲和度。下列两份平均分别用真实配对和独立边缘。
\[
 \begin{split}
 A_s&=E_{J_s}[-\log R_s]\le
           \log(e^{c(1-s)}F_s/F_1)=O(q_t),\\
 B_s&=E_{m_1\otimes m_1}[-\log R_s],\qquad
 E\log D_{F,s}=2(B_s-A_s).
 \end{split}                                                       \tag{FD71}
\]
\(0<s<1\) 取固定正宽，末式用两独立原圆、只比较长 \(s\) 的**一条桥**。第一行用
\(E_{J_s}R_s^{-1}=\langle\sqrt{H_s},W_{1-s}\sqrt{H_s}\rangle/F_1\)
及 Jensen。第二行直接消掉每个单端项。因此 \(B_a\lesssim_l L^3/\beta\) 由 FD2。对径直片 \(s=1/2\) 的全联合双根对数恰为 \(4(B_s-A_s)\)，因相同的两支均要算。

### 9.1　中性两带只优化一个相对位

记一带两端 \(x=(x_-,x_+)\)，另一带两端 \(y=(y_-,y_+)\)，均沿时间递增。把 \(G=\mathbf F_2^3\) 代入得到
\[
 \begin{split}
 C_B(x,y)&=\tfrac18\sum_{\gamma\in G}
          R_a(x_+,\gamma y_-)\,R_a(\gamma y_+,x_-),\\
 b(x)&=\sqrt{H_a(x_-)H_a(x_+)}/W_{3a}(x_-,x_+),\\
 \Lambda_B(x,y)&=F_1 b(x)b(y) C_B(x,y),\qquad
              \Xi(x,y)=-\log C_B(x,y).
 \end{split}                                                       \tag{FD72}
\]
这是两条实际闭带的真联合密度比。未取商前，带内全部正权与单带边缘的同一部分相消，只剩两条间隙及各带的补弧。两带分别取商，在边缘积下独立作中心平均，再用全场同时不变性，恰剩同一 \(\gamma\)。端点的独立点规在物理核中已消去。取端点代表读 FD72，值与选择无关。没有在两处间隙分别选择最好的一位。

设 \(\mathcal P_0\) 为 \(x,y\) 各自按 \(J_a\) **独立**抽，\(\mathcal P_1\) 为原圆四个端点真联合。这些商不变量无需先选代表即可积分。记
\[
 \Delta_B=E_{\mathcal P_0}\Xi-E_{\mathcal P_1}\Xi,\quad
 D_B=\frac{C_B(x,y) C_B(x',y')}{C_B(x,y') C_B(x',y)}.
\]
则
\[
 \begin{split}
 0\le E_{\mathcal P_1}\Xi&\le\log8+2A_a,\qquad
  \Delta_B=\mathcal I_B+\mathcal R_B=\tfrac12 E\log D_B,\\
 \Theta(k)&\le E(1-k/D_B)_+,\qquad
 \boxed{\quad E\log^+D\le E\log^+D_B
       \le 2\Delta_B+1/e\le4(B_a-A_a)+1/e .\quad}
 \end{split}                                                       \tag{FD73}
\]
首行取 \(\gamma=1\) 的原配对项给下界再取负对数。\(\mathcal I_B,\mathcal R_B\) 分别指 \(J_B\) 对带边缘积及反向的相对熵。第二行用单侧加工，先从全边带到中性带，再到折面。全边带比较每条间隙恰付 FD71 第二行一次。这里 \(D_B\) 的两份四端数据独立。单根里四端仍有真实闭合权。

等价的有界加法误差是
\[
 \left|E\log D_B-2E_{\mathcal P_0}
    \min_{\gamma\in G}
      [-\log R_a(x_+,\gamma y_-)-\log R_a(\gamma y_+,x_-)]
           \right|\le 2\log8+4A_a .                            \tag{FD74}
\]
因为负对数平均在最小负对数与其加 \(\log8\) 之间。若只需**一份**相对位在两条间隙上同时留有成本不大的绕行，这个式子即可传回 FI2。FD3、73 又要求
\[
       E_{\mathcal P_0}\Xi\ge 2\log(X/q_t)-O(1).
\]
还有不靠均值的反向检查。两条全边带比两张全边折面保留的变量多，所以 \(A(J_{\rm 全边带})\le A(J_{\rm 全边折面})\)，由条件期望取平方根即可。FD60 对两条全边带同样成立，故 FD62 的上端也给 \(q_{K_*}(J_B)\)。谱序 \(W_{3a}\preceq e^{2ac}W_a\) 取点对角后用半程 Cauchy，得 \(b(x)\ge e^{-2ac}\)。用 FD63 的第二行和 FD72 得
\[
  \boxed{\quad
     \Pr_{\mathcal P_0}\{\Xi<2\log(X/q_t)-u\}
                     \le C e^{-u/2}+C/X,\qquad u\ge0 .
  \quad}                                                         \tag{FD75}
\]
这给的是将两份真实端点对**各自保持**、两带间另作独立后对最佳共同中心位的检验。它和对真实同一圆积分的 \(O(1)\) 不冲突。

### 9.2　只需原圆一张对径两端表

若给完整空间边对径联合密度 \(p(x,y)\)，则
\[
    U(x,y)=\sqrt{p(x,y)}=W_{1/2}(x,y)/\sqrt{F_1},\qquad
             U^{1/2}=W_a/F_1^{1/4} .                            \tag{FD76}
\]
先逐点开根，再作正自伴算子唯一的非负平方根。第二次开根的核在这里确为真实整步核，依据是同一轴的原传递。不会将一般阵的非负平方根当作逐点非负。\(U^{3/2}\) 也给 \(W_{3a}/F_1^{3/4}\)。所以 FD70–75 的全部量，真四端律用四个 \(U^{1/2}\) 核按圈相乘，单带律用 \(U^{1/2}\) 与 \(U^{3/2}\) 的逐点积，即可从这**一张表**复算。核的连续版本用真实正步，或用较短正步的平方和恢复对角。

等价地，每端取 [NF5](../physical-fuse183/README.md) 那样的中性短圈表，用空间三周期的可测平坦代表，再保留两端之间的三位相对号。给原边积 Haar 推前为底，若每个相对号 \(\gamma\) 的**联合权**为 \(p_\gamma\)（按号求和得中性联合密度），则提回到全边时
\[
                   p(x,\gamma y)=8 p_\gamma(\bar x,\bar y) .
                                                                    \tag{FD77}
\]
\(x,y\) 在右侧给定商点上取固定代表。实际上每个给定商对在**底**上有均匀相对号，物理密度对同时平移中心及两端独立点规不变。式中没有对实际条件号重新均匀化。有了这些量可以按商底加均匀的单端三位实施 FD76。单独给两张短圈表的边缘或两端的单个中心平均，均未提供这八个联合权。

有限格若作连续表稠密逼近，先按全边 Haar 的等距嵌入做算子开根。固定格上的正核 \(U\) 是正迹类。取有限分箱正交投影 \(P_n\to I\)，\(P_n U P_n\to U\) 在迹范数成立，先近似有限秩即得。其非负方根在 HS 收敛，因算子范数收敛给弱 HS 收敛（先验有限秩测试），HS 范数平方即迹也收敛。**开根结果在有限分箱上可能有负条目**。若要求对数上端，须另用本格真实正核的正下端和上端逐点夹回后再算各积分。对每个固定格可从原权在紧空间的正上下界及归一常数粗界给这对夹值，HS 收敛仍成立。四核产品及各对数的 \(L^1\) 收敛于是由有界性得到。这里用的是 \(P_n U P_n\)。先求箱中 \(p\) 的均值再逐项开根可能失去正定性。未给随格的计算量或外推误差。

### 9.2.1　按箱给对径概率也能作严格的单侧检验

下面加一层误差控制，避免从有负本征值的箱表取得虚假的上端。给每个完整空间片取 \(n\) 个等 Haar 箱 \(C_i\)，中心作用置换这些箱。写
\[
 V=U^{1/2},\qquad
 c_0\le V(x,y)\le C_0,\quad
 \sup_{C_i\times C_j}V\ \le A\inf_{C_i\times C_j}V,\qquad
 c_0>0,\quad A\ge1 .                                              \tag{FD76a}
\]
这里的 \(V\) 是按 FD76 归一的短核，\(c_0,C_0\) 是全局界。若每根空间边在同箱内的弦径至多 \(\delta\)，取 \(E=3L^3\)，可用
\(A=\exp(12\beta E\delta),\ C_0=1/c_0=\exp(24\beta E)\)。
确实每根端边只碰至多六张面，乘积的变化逐边望远镜，在两头一起付费后对内边积分，核比仍在该范围内。用弦径二比较任意两点对，再用 \(\operatorname{Tr}V^4=1\) 即得全局界。每根单位四元数可写成
\((\sqrt t\,e^{2\pi i\alpha},\sqrt{1-t}\,e^{2\pi i\gamma})\)，三参数在单位方盒上均匀独立（球面体积元直接计算）。逐参数二分、各边作积给一套所需细分，全场平坦位在指定边同时将两角平移半周，在箱上自由作用。取指数的有理外界即可。在真实格上这些粗常数极大。

输入的是**整张对径联合表的各箱质量区间** \(l_{ij}\le p(C_i,C_j)\le u_{ij}\)，可由正负偏差已核实的积分给出。令 \(P\) 投到箱常数空间，基取 \(\sqrt n\,\mathbf1_{C_i}\)，\(M=PVP\)。逐个乘积箱上 \(V\) 与 \(nM_{ij}\) 至多差 \(A\) 倍。由于 \(U=V^2\)，对 \((x,y)\in C_i\times C_j\) 有
\(A^{-2}n(M^2)_{ij}\le U(x,y)\le A^2 n(M^2)_{ij}\)。
对 \(U^2\) 的**逐点值**取箱积分后开根，得到
\[
 \begin{split}
 a_{ij}=A^{-2}\sqrt{l_{ij}}
 &\le (M^2)_{ij}\le b_{ij}=A^2\sqrt{u_{ij}},\\
 \|V\|_{\rm HS}^2&=\int U(x,x)\,dx\le \tau:=\sum_i b_{ii}.
 \end{split}                                                       \tag{FD76b}
\]
末式同样成立，因为 \(U\) 在一个乘积箱中的任意两值之比至多 \(A^2\)，包括对角与非对角的比较。各端可再向外舍入。

任选有理 Gram 阵 \(B=RR^*\)，记
\[
 \begin{split}
 r^2&=\sum_{i,j}\max\{|(B^2)_{ij}-a_{ij}|^2,
                         |(B^2)_{ij}-b_{ij}|^2\},\\
 e^2&=\min\big\{\tau-\operatorname{Tr}B^2+2\sqrt r\,\operatorname{Tr}B,\quad
                    (A-1)^2\tau+\sqrt n\,r\big\}.
 \end{split}                                                       \tag{FD76c}
\]
则将 \(B\) 按上述基嵌回全空间，\(\|V-B\|_{\rm HS}\le e\)。证明如下。取 \(M-B\) 的单位本征向量 \(v\)，本征值 \(t\)，则
\[
        |\langle v,(M^2-B^2)v\rangle|
          = |t|\langle v,(M+B)v\rangle\ge t^2 .
\]
因此 \(\|M-B\|_{\rm op}\le\sqrt r\)，\(\sum t^4\le r^2\)。一方面
\(\operatorname{Tr}VB=\operatorname{Tr}MB\ge\operatorname{Tr} B^2-\sqrt r\,\operatorname{Tr}B\)给出第一项。另一方面 \(M\) 正是核 \(V\) 的箱平均，\(\|V-M\|_{\rm HS}^2\le (A-1)^2\tau\)，与 \(M-B\) 正交。用 \(\sum t^2\le\sqrt n\,r\) 得第二项。第一项的误差不显含箱数。

把 \(n B_{ij}\) 夹到 \([c_0,C_0]\) 内，再按同时中心位平均，得逐箱核 \(V_*\)，其 HS 误差仍至多 \(e\)。按 FD72、76 沿四端相乘再作一次相对位平均，得到提升回四片 Haar 底的 \(J_*\)，**不作二次归一**。分别在两份四端上组成正配对和交换权，记它们为 \(f_*,g_*\)。对真核同法得 \(f,g\)。根据八因子望远镜、平均收缩和概率底，
\[
 \begin{gathered}
 \max(\|f-f_*\|_1,\|g-g_*\|_1)\le d:=8 C_0^7 e,\qquad
      \Theta_B(k)=\int (f-k g)_+ ,\\
 |\Theta_B(k)-\int(f_*-k g_*)_+|\le(1+k)d,\\
 \left| E\log^+D_B-\int f_* \log^+(f_*/g_*)\right|
    \le [1+8\log(C_0/c_0)+(C_0/c_0)^8]d .                         \tag{FD76d}
 \end{gathered}
\]
末行对 \(f(\log(f/g))_+\) 分别用两变量的斜率界，所有正配对及交换权密度都在 \([c_0^8,C_0^8]\)。点规在真核中不改变值。在近似核上允许保留，逐项比较在相同 Haar 空间上进行。由 FD73，两项上端也给 FI2 **实际折面**上端。下端只属于带表。

**固定有限格的完备性。** 取逐次细分并使概率外界足够精确，满足 \(A\to1\)、\(\tau-\operatorname{Tr}U\to0\)、\(\omega=\|b-a\|_{\rm HS}\to0\)。固定格上由正核连续且严格正，精度可以做到。存在 Gram 候选使 FD76c 第一项趋零。确实令 \(D=(a+b)/2\) 对称化（区间可先按对称性取交），则 \(\|D-M^2\|_{\rm HS}\le\omega\)。将 \(D\) 保留大于 \(2\omega\) 的本征值，余下取零，开根得 \(B\)。按本征值序，保留的每根不超过 \(2\lambda_j(M^2)\)，故 \(\operatorname{Tr}B\le\sqrt2\operatorname{Tr}M\le\sqrt2\operatorname{Tr}V\)，末项在固定格由更短正步有限。每个固定正本征值都收敛，因 \(P\to I\) 且 \(V\) 紧。由 \(\lambda_j(M)\le\lambda_j(V)\) 及迹尾，可得 \(\operatorname{Tr}B^2\to\operatorname{Tr}U\)。同样，将舍去的 \(D\) 的本征向量投影记 \(Q\)，\(M^2 Q\) 的 HS 范数趋零。具体地
\(\|M^2 Q\|_{\rm op}\le3\omega\)（\(D\) 的负根至少 \(-\omega\)），迹范数至多 \(\operatorname{Tr}M^2\)。故
\(\|DQ\|_{\rm HS}\le\omega+\|M^2 Q\|_{\rm HS}\to0\)，即 \(r\to0\)。最后将 \(B\) 的 Gram 因子充分精确地取成有理数即可。检验只看输出残差。这个收敛没有要求各层的最小本征值随加细一致远离零，也没有给出格间一致的成本。

### 9.2.2　有限表上的正部与截断可以直接合计

若离散原子本身就是完整表，可用更小的乘性误差。给精确的对径联合质量 \(p\)，取有理、对称、同时中心不变的候选 \(V_0\)。有理消元验证 \(V_0\succ\eta I,\ \eta>0\)，以逐项开根区间求
\(r\ge\|\sqrt p-V_0^2\|_{\rm HS}\)，左边根逐项取。若 \(r<\eta^2\)，则 \(U\succ0\)，并且
\[
 \|V-V_0\|_{\rm HS}\le r/\eta,\quad
     (1-z)V_0\le V\le(1+z)V_0\quad\text{逐项},\qquad
 z=\frac{r}{\eta\min_{ij}(V_0)_{ij}}<1 .                        \tag{FD76e}
\]
末行另验候选各项严格正且 \(z<1\)。这是对
\(V(V-V_0)+(V-V_0)V_0=U-V_0^2\)
用 \(V-V_0\) 作 HS 配对。于是两根的八因子权皆只差 \([l,u]=[(1-z)^8,(1+z)^8]\) 中的因子。记近似表未归一的两根总质量 \(M_*\)，直接求得的正部积分为 \(H_*\)，同样的截断积分为 \(\Theta_*(k)\)。有
\[
 \begin{split}
 l\,\Theta_*(ku/l)&\le\Theta_B(k)\le u\,\Theta_*(kl/u),\\
 l[H_*-M_*\log(u/l)]_+
   &\le E\log^+D_B\le u[H_*+M_*\log(u/l)] .
 \end{split}                                                       \tag{FD76f}
\]
这是对每个正配对和交换权分别用上下端。这里明确区分真正离散模型与连续原格的分箱模型。后者只能用 FD76a–d，或另给足够的逼近依据。

两种算法最后都需在一张正表 \(J\) 上合计。对固定两行 \(u,v\) 按 \(\rho_j=u_j/v_j\) 升序，分别合入
\[
 \sum_j u_j\sum_{\rho_i<\rho_j} v_i(\log\rho_j-\log\rho_i),
 \qquad
 \sum_j\sum_{k\rho_i<\rho_j}(u_j v_i-k v_j u_i).                 \tag{FD76g}
\]
对全部有序行对求和即两种积分。第一式相等项贡献恰为零。用前缀和及单调移动的下标，\(a\) 行 \(b\) 列至多 \(O(a^2 b\log(2+b))\) 次有理运算及比较，未计位长。带端点表每侧 \(n^2/|G|\) 种。脚本以整数开平方向两侧舍入，对数先剥出二的幂，在 \([1,2]\) 上用 \(t=(x-1)/(x+1)\)，求 \(2\sum_{j=0}^{31}t^{2j+1}/(2j+1)\)，余项至多 \(3t^{65}\)，逐步向外舍入。这两条有限途径都不要求抽到罕见的实际交换事例。


### 9.2.3　十二个斜向只增两端各常数格的原边

对 \(d=e_t\pm e_x\) 用 [XD5–8](../physical-diagonal176/CUTS.md) 的 \(u=t\pm x\)，切向 \(v=\pm x-t\) 周长 \(2L\)，真实闭合为 \(J:v\mapsto v+L\)，\(J^2=I\)。对径辅助截面若直接取自真圆，其密度正比
\(W_{1/2}(x,y)W_{1/2}(y,Jx)\)，通常不能用 FD76 的逐点开根。下面只需**真实原圆的一张两端表**，每端先读起点层距 \(u=0,L/2\) 至多四格的全部原边。若 \(x\) 反向，在改正轴坐标时依旧用同一套真实原边读逆。用完整原边，不承诺删去平坦位后本式仍成立。

将有缝图和无缝图按基本域内的顶点及出边编号相认。每步的 \(u\) 位移至多一。保留每根出边的 Haar 坐标，只将经过 \(u=L\) 的终点重新接到不作 \(J\) 平移的位置。原面与无缝面字的区别只在 \(u=0\) 附近。按新终点重取所有邻边。以 \(S^J,S^0\) 记两套原面和，
\[
 w=\exp[-\beta(S^0-S^J)],\quad
 \frac{d\rho^0}{d\rho^J}=\frac w{E_J w},\quad
             e^{-C\beta L^3}\le w\le e^{C\beta L^3}.             \tag{FD76h}
\]
\(w\) 只需第一端。确实每张面至多横跨两个 \(u\) 步，而且只改 \(O(L^3)\) 张。此处 \(E_J\) 表对有缝真圆取期望。没有使用放开缝后稀有事件的 TV 连续性。

在两端按无缝接法各取一次 XD5 的辅助截面，给所读原边后保留该层切边，穿层面按其**无缝**两条半路 \(a,b\) 各补独立 \(N(\sqrt\beta(a+b),I_4)\)。两套截面的条件核记 \(\mathcal Q^0\)，只用这两端的原边。取各自 Haar 与标准高斯为底。由 FD76h 以及 XD5 的逐面恒等式，无缝对径表由一张有缝真表给出
\[
 p_0=\frac{E_J(w\mathcal Q^0)}{E_J w},\qquad
 V=\left[\sqrt{p_0}\right]_{\rm op}^{1/2}
    =W_{1/4}/F_1^{1/4},\qquad
 Z_J=\operatorname{Tr}(V^4J)=(E_J w)^{-1}.                       \tag{FD76i}
\]
左边 \(p_0\) 指推前律的密度。传递按实际偶层，\(64\mid L\)。无缝积分只是由同一批端数据形成的中间量。对分离的 \(u=1/8,3/8,5/8,7/8\) 四个偶层（以周为单位），把缝放回最后一个间隙。以数字表示四状态，得真实有缝圆的四端联合和各带的边缘
\[
 f_J(1,2,3,4)=
   \frac{V(1,2)V(2,3)V(3,4)V(4,J1)}{Z_J},\qquad
 j_J(1,2)=\frac{V(1,2)V^3(2,J1)}{Z_J}.                          \tag{FD76j}
\]
\(V^3\) 指算子幂。这里保留完整端状态。两条带内的原边在给定四端后各自用本带正权补，且互相独立，NF3 对应的两套斜向阶梯表正在带内，故是各自的单侧加工。对 \(f_J\) 的真双根交比记 \(D_J\)，再写 \(m_J(1)=V^4(1,J1)/Z_J,\ R=R_{1/4}\)，有
\[
 \begin{split}
 A_J&=E_{j_J}[-\log R]\le
       \log(e^{3c_d/4} F_{1/4}/\operatorname{Tr}(W_1J)),\qquad
 B_J=E_{m_J\otimes m_J}[-\log R],\\
 \Theta(k)&\le E(1-k/D_J)_+,\qquad
 E\log^+D\le E\log^+D_J\le4(B_J-A_J)+1/e .
 \end{split}                                                       \tag{FD76k}
\]
首行与 FD71 一样用 \(W_{3/4}J\) 的范数，故 \(A_J=O(q_d)\)。第二行消掉两条带内部的单带项。跨缝时将末端按 \(J\) 平移后正配对仍有 \(j_J\) 律，独立配对仍有 \(m_J\otimes m_J\) 律。用 [S §3.1](../physical-slope119/README.md) 的固定格指数上下界，辅助高斯下各对数均可积。这个反向检验同时适用于十二个斜向。两端必须是带有同一真实半周缝的原律。按普通向 FD76a 的紧空间全局界直接处理高斯辅助状态并不合适，脚本的分箱上端限于确有 FD76a 的输入。FD76h 仍可能有裸面积指数损失，故 FD76i–k 只给数据恒等式和检验量。


### 9.2.4　十六向的正、反相对熵分开估

令 \(J\) 为真缝（普通向取恒等），\(F^J=\operatorname{Tr}(W_1J)\)，\(a=1/4\)，\(d_a=(e^{a c_d}+e^{3a c_d})/2\)。以下 \(\mathcal I,\mathcal R\) 属于 **NF3 本身的中性折面**，\(P,\pi\) 为其真实联合与边缘积，
\[
 \begin{split}
 \mathcal I&=D_{\rm KL}(P\Vert\pi),\qquad
 \mathcal R=D_{\rm KL}(\pi\Vert P),\\
 \log(F^J/8)-c_d
     &\le\mathcal I
       \le\log\frac{F_a^4 d_a^4}{(F^J)^3}
       =\log X+O(q_d),\\
 \log(X/q_d^2)-O(1)&\le\mathcal R\lesssim_l L^3/\beta,\qquad
 E\log^+D=2\log X+2\mathcal R+O(1).
 \end{split}                                                       \tag{FD76l}
\]
正向下端直接按 NF11 对两侧常单位向量配对，再用 Jensen。上端只须算未取商的两条带。写 \(I_4\) 为 FD76j 四片对四个单片边缘之积的 KL，\(I_2\) 为单带两端对两片边缘之积的 KL。两带的互信息就是 \(I_4-2I_2\)，因为给四端后两带内部按各自端点补真桥。由 [C1](../physical-label118/CIRCLE.md) 或直接逐段用 \(W_a(x,y)\le\sqrt{H_a(x)H_a(y)}\)，
\[
 I_4\le 4\log F_a-\log F^J .
\]
确实跨缝端用 \(H_a(Jx)=H_a(x)\)，每端另有 \(-D_{\rm KL}(m_J\Vert H_a/F_a)\le0\)。单带的端点密度满足
\[
  \sqrt{j_J(x,y)}
    \le \frac{W_a(x,y)+W_{3a}(y,Jx)}{2\sqrt{F^J}} .
\]
右边算子范数至多 \(d_a/\sqrt{F^J}\)。两侧各与 \(\sqrt{m_J}\) 配对后用 Jensen，
\(I_2\ge\log F^J-2\log d_a\)。这证得上端，最后用 [XD7–8](../physical-diagonal176/CUTS.md) 的 \(F_a,F^J=X+O(1)\)。反向下端既可由 FD3 及 \(\mathcal I\) 上端得到，也可直接在 FD63 第二行取 \(Q=C q_d\) 并沿对数阈值积分。负部只需 \(E_\pi(\log(dP/d\pi))_+\le1/e\)。末式用 \(E\log D=2(\mathcal I+\mathcal R)\) 和 \(E D^{-1}=1\)。因此所需进一步压低的正是 \(\mathcal R\)。正向已经不付裸面积。


### 9.3　两类严格正半群障碍

**只留中性对径表。** 在两种轨道 \(i=1,2\)，每轨道一位 \(\sigma=\pm1\) 上。令
\[
 K_{i\sigma,j\tau}=(E_{ij}+\sigma\tau O_{ij})/2,\quad
 E=\begin{pmatrix}4&a\\a&4\end{pmatrix},\quad
 O=\begin{pmatrix}1&b\\b&1\end{pmatrix},\quad
 (a,b)=(2,0)\ \text{或}\ (80/41,18/41).
                                                                    \tag{FD78}
\]
取热半群 \(K^{2s}\)，首根归零时除以其最大根。两阵都正定，\(\log K\) 非对角严格正。因为 \((\log E)_{12}=\operatorname{artanh}(a/4)>\operatorname{artanh}(b)=(\log O)_{12}\)，且对角差为 \(\frac12\log[(16-a^2)/(1-b^2)]>0\)。加常数使生成阵逐项非负，再展开指数，得所有正时逐点严格正。对径中性表为 \((E_{ij}^2+O_{ij}^2)/42\)，同为对角 \(17/42\)、非对角 \(4/42\)。四分之一圈中性表则为
\[
 \{(E^{1/2})_{ij}(E^{3/2})_{ij}
              +(O^{1/2})_{ij}(O^{3/2})_{ij}\}/42 .
\]
其非对角分别在 \((0.07313,0.07315)\)、\((0.07302,0.07304)\) 内。只用中性对径表的逐点根会丢掉 FD76 所需的分量。该二元中心例限于一般严格正半群。

**即使每个时距都给独立取商的中性表。** 下面保留与原空间片相同阶的 \(G=\mathbf F_2^3\)。两种轨道 \(i=1,2\)，每种再有 \(g\in G\)。比较 \(\epsilon=1,-1\)，令
\[
 \begin{split}
 E&=\begin{pmatrix}4&2\\2&4\end{pmatrix},\qquad
 O_\epsilon=\begin{pmatrix}1&\epsilon/16\\\epsilon/16&1\end{pmatrix},\\
 (K_\epsilon)_{ig,jh}
      &=\tfrac18[E_{ij}+(8\mathbf1_{g=h}-1)(O_\epsilon)_{ij}],
 \qquad T_s^{(\epsilon)}=(K_\epsilon/6)^{2s}.
 \end{split}                                                       \tag{FD78a}
\]
平凡角色上只有 \(E\)，另七角色都是 \(O_\epsilon\)。对切向号不同、轨道相同的非对角元，
\(\log K_\epsilon\) 的符号由 \(12>1-1/256\) 给正。轨道不同的元用
\(\operatorname{artanh}(1/2)>7\operatorname{artanh}(1/16)\)，等价于 \(3\cdot15^7>17^7\)，也严格正。所有 \(s>0\) 热核都逐点严格正。两种模型在**每个角色内**全部热谱相同。更有，两种模型只观测轨道 \(i\)，给定任意有限组时刻的联合律完全相同。证明只需在每个非平凡角色用 \(\operatorname{diag}(1,-1)\) 共轭，在平凡角色不动。这个正交变换与每一时刻乘任意轨道函数对易，故任意多次插入的闭迹相同。用相同的中心扭迹也一样。

两带表在各带上只除掉一份共同中心，保留该带内两端之间的相对号。此时 FD76e–g 给两套不相交的有理区间
\[
 \begin{array}{c|cc}
   \epsilon&E\log^+D_B&\Theta_B(1)\\ \hline
   +1&(2.73130,2.73131)&(0.56334,0.56335)\\
   -1&(2.73107,2.73108)&(0.56316,0.56317).
 \end{array}                                                       \tag{FD78b}
\]
输入用 \(K_\epsilon\) 的逐项平方作未归一对径质量。各带有 \(2^2\cdot8=32\) 个端点轨道，指两端各自选 \(i\)，另余一个相对号。此例区分了每片单独取商和一条带同时取商。即使所有单片中性报告的有限时间联合律和角色热谱都已给出，一般严格正传递仍不能唯一恢复 FD73 的两个上端。它也未声称在 Wilson 局域积分中发生这种歧义。


**同谱，反向对数可任意大。** 在 \(n\) 点取严格正单位列 \(v\)，
\[
 T_s=e^{-d s} I+(1-e^{-ds})vv^*,\quad
 K(s)=1+(n-1)e^{-d s},\quad 0<d\le1 .                           \tag{FD79}
\]
所有正时严格正，首根一。\(X=n+O(1)\)，\(X[K(1)K(3)/K(2)^2-1]=O(1)\)，\(c=\log(K(1)/K(2))\asymp d\)，短热尾也一致。取真实对径表 \(J_{ij}=T_{1/2}(i,j)^2/K(1)\)，两根在两个不同对角 \((i,i),(j,j)\) 时
\[
           D=\left[
       \left(1+\frac{1}{(e^{d/2}-1)v_i^2}\right)
       \left(1+\frac{1}{(e^{d/2}-1)v_j^2}\right)
                                  \right]^2 .                    \tag{FD80}
\]
两根异对角的概率 \(1-O(1/n)\)，因全部非对角平方和至多一，单点边缘至多 \(C/n\)。取平列 \(v_i=1/\sqrt n\)，\(D\asymp(n/d)^4\)，特别 \(d=1/n\) 给 \(n^8\)，显示 FD3 在这档的幂端。固定 \(d>0\)，只把 \(i\ge2\) 的 \(v_i\) 改成 \(e^{-R}/\sqrt n\)，首项按单位长度补齐，\(R\ge1\) 任意。除 \(O(1/n)\) 外 \(D\asymp n^4 e^{8R}\)。两个模型**全部时刻热谱相同**。后一个模型的 FD58 小密度项甚至有
\(q_K(J)\le C(e^{-2R}+e^{-R}/\sqrt n)\)（固定充分大 \(K\)）。对角的 \(\Lambda\) 至少 \(c_0n\)，不贡献。非对角把 \(\sqrt{X J_{ij}m_i m_j}\le C v_i v_j/n\) 相加即可。故真实的两端小密度能增加判别力，反向对数不能只据热迹、短正性和真空重数求上端。本例未给 Wilson 局域性及多轴同史。

## 10　物理对照和未完成的部分

* **紧 \(U(1)\) 及三色自由场。** 按 [NF §7.3](../physical-fuse183/README.md)、[TU §14](../physical-tube181/README.md) 的逐盒加细，\(\beta=B_0\log(1/a_{\rm lat}), B_0>8\)，保留磁模时，令 \(v_i=\coth(\pi i/32)\)，有 \(\limsup K(2)/\sqrt{K(1)K(3)}\le[4v_1v_3/(v_1+v_3)^2]^j<1\)，\(j=1,3\)。平坦连续角不能只补八项，FD11 所用的四实维小球也不能直接换成两实维圆。三色自由 Maxwell 固定耦合，保留整数电磁通量。给空间 \((x,Y,Z)\) 与热周 \(\varrho x\)，逐盒 \(a_{\rm lat} E_\gamma=2\operatorname{arsinh}(\sin(\pi a_{\rm lat}/x))\)，\(x E_\gamma\to2\pi\)。固定 \(Z\) 让 \(x=Y\to\infty\)，\(Y E_\gamma\to2\pi\)，通量因子 \((x/(\varrho Z))^3\) 的三迹比是 \(64/27\)。若先固定 \(Y,Z\) 仅让 \(x\to\infty\)，则 \(Y E_\gamma\to0\)，此热秩有限。反动量双模在方盒给 \(4\pi<32\)。两种拉伸次序和固定四向形状的原提取分开。
* **BZ 与 \(\mathcal N=4\)。** 任意两正热根 \(u\ne v\) 及整重数 \(p,q\) 对三迹差贡献 \(pquv(u-v)^2\)。固定形状、有限非平凡的归零共形热表严格对数凸。两味伴随 Dirac 的形式两圈 \(2-40z\) 在 \(1/20\) 的零点不能据以判定 Banks–Zaks 红外相。含物质时原局域积分、平坦中心和热边界必须重核。\(\mathcal N=4\) 的周期超迹不能替代普通热迹，有连续平坦方向时还须先核对有限热迹前提。FD1 所用 DA 四开盒是纯 Wilson 输入。
* **Ising 及 UV。** 三维 Ising 解禁闭临界取固定物理周 \(Z_c=1/T_c\)，则 \(Z_c/u\to0\)，固定裸层数时 \(N_\tau a_{\rm lat}\to0\)。均未保持本支同比形状。裸格 \(4\sin^2(\pi/L)\ll1/\beta\)，在 \(p=\pi/2\) 的两模和 \(8\sin^2(p/2)=4\) 不约束最低模。FD19 的 \(m^2\) 在辅助点规逆上，FD20 只在插入带用。没有把 \(m^2 a_{\rm lat}^{-2}\) 当物理质量。没有改动原 (29) 保和双副本或 (58) 的 \(d\chi\)、有序色括号及各混合项。
* **限度。** FD61、75 的方向都要求换侧代价大。FD73、76 把要证的另一个上端放在一张真实对径联合表，尚未控制这张表在极小值处的尾。FD1–3 仍有裸 \(L^3\)。尚无真实反向量足以排普通 S1、零标记堆积、极慢支或证明原质量隙。未交换加细、扩盒及增层次序。

## 11　复算及两端数据入口

在项目根目录运行

~~~bash
OPENBLAS_NUM_THREADS=1 python3 -IB math_tools/handoffs/2026-12-15/physical-drape185/check.py --lean
~~~

[check.py](check.py) 用标准库和 NumPy，只读现有 Lean、Mathlib 缓存。有限复算包括 144 个协变交换子、九份四维分部与 Hodge 恒等式、1696 个镜像点、511 组有理预算、九套含删边的非线性导数与一次迹、600 个坐标的带权行列式检验。另验 24 张同号混合、405 组门槛、90 组至五份重接、78 个边不交匹配、八份正步恢复与四份拒绝样例、三种格长的斜缝、四组有缝短传递、48 组同谱参数。FD63、76、78 的有理复算含 14 个小密度区间、七个粗化上端、八个离散带表区间、七个分箱区间、两个 32 态带表的分离检验及正交共轭。并查 §10 的标尺算术。

[Audit.lean](Audit.lean) 由 Lean 4.32.0 核验 126 条有限代数、求和与不等式引理，警告作错，公理至多为 `propext`、`Classical.choice`、`Quot.sound`。连续积分、条件解体、正核、算子估计、极限与 Wilson 上游仍由正文及所引原稿承担。浮点残差检验不承担定理证明。未输入真实数值的 Wilson 对径表。

### 11.1　复算自己的有限表

以下示例只提供**输入格式**和可复现的正表。将 `-` 换为本地 JSON 文件名也可。输出有理数字符串，分母为一时省略。

~~~bash
p=math_tools/handoffs/2026-12-15/physical-drape185/check.py
printf '%s\n' '{"table":[[9,1],[1,9]],"X":2,"k":"3/2"}' | OPENBLAS_NUM_THREADS=1 python3 -IB "$p" --neutral - --certify
printf '%s\n' '{"table":[[625,576],[576,625]],"order":1}' | OPENBLAS_NUM_THREADS=1 python3 -IB "$p" --antipodal - --certify
printf '%s\n' '{"lower":[["625/2402","576/2402"],["576/2402","625/2402"]],"upper":[["625/2402","576/2402"],["576/2402","625/2402"]],"kernel_ratio":1,"kernel_min":"3/4","kernel_max":"3/2"}' | OPENBLAS_NUM_THREADS=1 python3 -IB "$p" --boxes -
~~~

* `--neutral` 读正矩形联合权，先除以总和。取固定 \(K_*=6\ge 2\sqrt8\) 计算 FD58 的 \(q_6\) 区间，用 `Qfloor`（默认 \(10^{-12}\)）和区间上端二者之大为 \(Q\)，按 `z`（默认 \(1/40\)）作 FD64 检验。小 \(X\) 下概率上端可能就是一。加 `--certify` 按 FD76g 直接合计本表的 \(E\log^+D,\Theta(k)\)，其中 `k` 默认一。只给粗表时，这两个量可作加工后的下端，\(q_6\) 本身须按 FD68 控制换表误差。另给完整混合的轨道数上界 `M_upper` 与总变差上界 `tv`，会按 FD68a 输出完整表的 `unbinned_q6_upper`。这要求 \(X/M_0\le16\) 并由输入保证混合假设。
* `--antipodal` 读完整对径联合权，矩阵按相同状态次序，整体先归一。`order` 默认一，可取 \(1,2,4,8\)，每个轨道的行列连续，轨道内从零按异或重排。原普通向全中心应取八。离散模型的质量已包含底权，算子用归一指示基。加 `--certify` 时以 FD76e–g 核验并输出 \(E\log^+D_B,\Theta_B(k)\) 的两侧有理界。浮点只提议候选，严验不足会拒绝。省略 `--certify` 时另报 FD71–74 的浮点诊断，普通数值列为 JSON 数。两种都要求真正离散的同一正传递模型。
* `--boxes` 读已归一的完整对径质量下、上界 `lower, upper`，不可自动除总和。`kernel_min, kernel_max, kernel_ratio` 分别为 FD76a 的 \(c_0,C_0,A\) 的有效外界。按 FD76b–d 计算有理上下端。`bits` 控制平方根区间精度，默认 160。可用 `gram` 直接给 FD76c 中有理 \(R\) 的各行。否则由浮点谱截断提议，最后只靠有理区间验算。真实区间和正性常数由输入方提供，脚本不检验该数据是否由某个 Wilson 格产生。输入误差大时只会留下平凡界。输出带表的上端也上控实际折面表，对折面不能引用带表的下端。

