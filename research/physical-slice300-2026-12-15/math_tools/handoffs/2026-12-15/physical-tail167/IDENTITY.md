# 第 167 轮　空间高频余项的定位

2026-12-17，式号 TI。记号、输入、物理限序均见 [TA1–20](README.md)。TA19 给出与原力的全部固定路配对。本页把它提升为二范数等式，先排除一类稀少的根，再明确写出返回全根所需的量。证明不需要全局未加权的 \(\|\nabla b\|=O(1)\)，也不用任何盒内重抽的速度估计。

## 1　局部化方式

任取小的固定 \(\eta>0\)，\(l=l_1=\lfloor\beta^{1/6}\rfloor\)。令 \({\cal F}_a\) 为起点到某一 \(|1-P_p|\ge\eta/2\) 的面基点不超过 \(a l\) 格的边。取 \(\chi_x\in[0,1]\) 为一减去
\[
 \max_p\Big\{\varpi(|1-P_p|/\eta)
                        \vartheta(\operatorname{dist}(x,x_p)/l)\Big\}.
\]
其中 \(\varpi\) 从 \(1/2\) 到 \(1\) 线性升起，\(\vartheta\) 从 \(1\) 到 \(2\) 线性降落，区间外取相应端值。它只乘输出根。弱导数足够。对每个固定 \(a\)，
\[
 \begin{gathered}
 \mathbf1_{\chi<1}\le \mathbf1_{{\cal F}_2},\quad
 |\partial_{\rm space}\chi|\le C/l,\quad |d\chi|\le C_\eta,
 \qquad m\le \eta\ \text{在}\ \{\chi>0\}\text{及其固定邻域},\\
 \|\mathbf1_{{\cal F}_a} b\|^2\le C_{a,\eta}/\beta,\qquad
 \|\mathbf1_{{\cal F}_a} H\|^2\le C_{a,\eta}.                   \tag{TI1}
 \end{gathered}
\]
第一项质量由 RD2、40c 取阈值 \(\eta^2/8\) 得到，对每个固定 \(\eta\) 均可应用到 \(l=o(\beta^{1/4})\)。若 RD2 的时间常数依赖阈值，改用以下办法使同一 \(T\) 对全部 \(\eta\) 有效。在 TA4 的第一档好盒中 TA5 逐面给 \(|1-P|\le C/l_1\)，故对每个固定 \(\eta\)，从充分大的 \(\beta\) 起，\({\cal F}_a\) 必落在 TA4 第一档非好盒的固定倍邻域。扩张时对有限个相邻盒逐根重用 TA4、12 的证明，读数中心相对根仍在多项式半径内。故两条质量界的常数均可取与 \(\eta\) 无关，起效点可以依赖 \(\eta\)。所有固定 \(\eta\) 的等式先令原格 \(\beta\to\infty\)，最后让 \(\eta\downarrow0\)，以下记这种上极限为 \(o_\eta(1)\)。

主要结果为
\[
 \boxed{\quad\|\chi\sqrt\beta A^2 b-T_{\mathcal V}(b)g\|=o_\eta(1).\quad}
                                                                  \tag{TI2}
\]
\(g=\sqrt\beta Z_S\)，\(\mathcal V\) 由 TA18 定义，是一个**有限**乘子。这个等式保留同一格场、原梯度和原作用的力。批量大小不出现在范数误差中。

## 2　精确梯度的第二导数，只截输出行

在矩阵的输出端取 \(A_x=A\)，输入端记 \(B_y M=MB\)。定义
\(F=d_0d_0^*H-\mathcal B(b)\)，用 TA14 的精确点规微分将 \(F\) 写成带宽固定、逐项只读局部 \(b\) 的矩阵。由 TA17 之前的有限路替换，有强范数
\[
 \|F-T_{\mathcal F}(b)\|=o(1),\qquad
 \mathcal F=st^\top-\dot K,\qquad
 (rI+\text{右乘 }K)\,\mathcal H=\mathcal F,\quad
 r\mathcal H=st^\top+ts^\top-wI .                              \tag{TI3}
\]
最后两式由代入得到。取固定 \(N\)，记 \(T_N=T_{G_N r\mathcal H}(b)\)，\(G_N\) 同 TA19 之后。对 \(M=\chi H-T_N\) 有
\[
 \|M\|\le C_N+C\beta^{1/4},\qquad
 \|\nabla M\|\le C_{N,\eta}\sqrt\beta,\qquad
 \|D M\|\le C_{N,\eta},\qquad \|A_x M\|\le C_{N,\eta}.
\]
最后两式的上极限可取与 \(N,\eta\) 无关。事实上 \([D,\chi]H=O_\eta(l^{-1})\) 由 TI1，且
\(\limsup\|D T_N\|^2\le C\) 用有限矩阵配对和 \(\sqrt r\,|G_N r\mathcal H|\le C\sum |v_i|\)。\(\|A_x M\|\le4\|D M\|\)。

将 TA14 的 \(B H\) 展开为 \(A_x H-d_0d_0^* H+\mathcal R H\)，以 \(\chi A_x M\) 测试。得到
\[
 \begin{split}
 \langle A_x M,(\mathscr L+B_y+A_x)M\rangle
    &=\langle A_x M,T_{(1-rG_N)\mathcal F}(b)\rangle
        +O(\sqrt\eta)+o_{N,\eta;\beta}(1).                       \tag{TI4}
 \end{split}
\]
内积均取实部。末尾 \(o_{N,\eta;\beta}(1)\) 在固定 \(N,\eta\) 时趋零。逐一核对如下。

* \(\|\chi\mathcal R H\|^2\le C\eta\|\sqrt m H\|^2\le C\eta\)，扩大固定邻域。TI1 给 \(\|[A,\chi]H\|\le C_\eta/l,\ \|(1-\chi)F\|=o(1)\)。\(B_y\) 逐场与输出乘子交换。
* \(\mathscr L\) 的乘子交换只在型中作。两项至多
\[
 \beta^{-1}\big(\|(d\chi)H\|\|\nabla(A_x M)\|
             +\|\nabla H\|\|(d\chi) A_x M\|\big)=o(1).
\]
用了 TI1 及 \(\|\nabla(A_x M)\|\le C(\|\nabla M\|+\|M\|)\)。\(\mathscr L T_N\) 项同样只分部一次，代价 \(O_{N,\eta}(\beta^{-1/4})\)。
* \(A_x T_N+B_y T_N\) 在总二范数中等于 \(T_{rG_N\mathcal F}(b)+o(1)\)，因为保留了右端 \(K\)。TA14 的 \(E_b\) 乘有界量。

最重要的是 TI4 左边的前两项联合下端。沿用 TA9 的矩形丛联络，\(D M\) 的输入保留一形式联络，输出用平联络。记它的配置导数为 \(\nabla' D M\)，则
\[
 \langle A_x M,(\mathscr L+B_y)M\rangle
  =\beta^{-1}\|\nabla' D M\|^2+\langle D M,B_y D M\rangle+o(1)
  \ge -2\beta^{-1}\|D M\|^2+o(1).
                                                                  \tag{TI5}
\]
确实，乘 \(\beta^{-1}\) 前交叉项的模至多
\(C(\|\nabla M\|\|M\|+\|M\|^2)\)，由 TA9 的两条导数平方和界得到。\(B_y\) 和 \(D\) 交换。逐输出坐标对输入应用原一形式 \(H_1\ge0\)，得到第二步。在此处若独立地用 \(-24\) 支付输入势，将无法得到趋零余项。

由 TI4–5，\(\|A_x M\|^2\) 的上极限至多
\(C\sqrt\eta+C\limsup_\beta\|T_{(1-rG_N)\mathcal F}(b)\|\)。
第二项在 \(N\to\infty\) 后为零，因为 \(\mathcal F\) 的系数一致有界，\(0\le1-rG_N\le1\) 且几乎处处趋零。\(A_x T_N\) 强逼近 \(T_{r\mathcal H}(b)\) 同理。先取原极限，再取 \(N\to\infty\)，最后 \(\eta\downarrow0\)。得到
\[
 \|\chi A_x H-T_{r\mathcal H}(b)\|=o_\eta(1),\qquad
 \|\chi\nabla(A b)-T_{\mathcal V}(b)\|=o_\eta(1).                  \tag{TI6}
\]
第二式用 TA18 的同一有限路微分。只含局部 \(b\) 的项可直接用 TI1 去掉截断。

## 3　再用一次空间差，把曲率写回原力

为简记，令 \(u=A^2 b-T_{\mathcal V}(b) Z_S\)，\(e=\chi^2 u\)。有
\[
 \sqrt\beta\|u\|\le C,\qquad
 \|\chi\nabla u\|+\|\nabla e\|=o_\eta(1).                         \tag{TI7}
\]
第一式用有限路、TA7 和 TA10。第二式的主项：\(\chi A\nabla(Ab)\) 按 TI6 等于 \(T_{r\mathcal V}(b)+o_\eta(1)\)，乘 \(\chi\) 的空间交换误差至多 \(C/l\) 因 \(\|\nabla(Ab)\|\le C\)。\(\chi T_{\mathcal V}(b)\nabla Z_S\) 给 \(T_{\mathcal V K}(b)\)，两者相等。微分 \(A\) 或搬运路的余项按 \(\|Ab\|+\|m b\|=o(1)\) 支付；落在 \(T_{\mathcal V}\) 的 \(b\) 上则用
\(\|\chi m H\|\le C\sqrt\eta\|\sqrt m H\|\)。导数落在 \(\chi\) 上仅付 \(C_\eta/\sqrt\beta\)。

对任一有限邻域的光滑有界搬运系数线性作用于 \(b\) 所成的矩阵 \(C(b)\)，每行列带宽固定，系数及其局部一阶导数有界，则
\[
                     \beta\langle e,C(b) Z_S\rangle=o_\eta(1).
                                                                    \tag{TI8}
\]
把力按原律分部，导数落在 \(e\) 上花 \(C\|\nabla e\|\|b\|\)，其余至多 \(C\|e\|(\|H\|+\|b\|)\)。若有许多列，先逐列再 Cauchy，使用的仍为总平方。类似地
\[
 \beta\langle e,A\mathscr L b\rangle
       =\langle\nabla e,A_x H\rangle+
                O(\|e\|\|H\|)=o_\eta(1) .                       \tag{TI9}
\]
注意此处 \(A\) 只放在测试一侧。没有对小余项再求一次热导数。

还需这一条有限路化简
\[
 \chi A(\mathcal R b)
     =\chi C_1(b) Z_S+\varepsilon,\qquad
                   \sqrt\beta\|\varepsilon\|\le C\sqrt\eta .      \tag{TI10}
\]
给出细节以说明这里如何保持非交换的乘法次序。固定一个相对形状的局部盒，沿盒内一棵树置一，以输出根为基点。对每一矩阵块，\(\mathcal R=B-A+D\delta\) 的平坦值为零。树外边是沿预定路送到根的有向面乘积。每条路长有统一上端，在 \(\chi>0\) 邻域用 \(P=1+\Phi+O(m^2)\)、\(\Phi=\operatorname{Im}P\) 展开，逆面取相反的一次项。树外闭路在盒内用逐个交换相邻异轴步和抵消反步填满，所得每份一次项都是一张 \(\Phi\) 的伴随搬运，误差为 \(O(m^2)\)。故将原块作用于 \(b\) 后有有限多个形如
\[
       L_0\big(T_{\gamma_1}\Phi_{ij},\,T_{\gamma_2} b_\mu\big)
\]
的项，\(L_0\) 为常系数等变双线性映射。各路以同一根出发，形状逐根平移。余项的点值不超过固定邻域内 \(C\sum m^2 |b|\)。对上式用 \(A\)，把方向步交换到各路末端时多出 \(O(m)\) 乘在双线性式上。使第二个输入在三处取同一个 \(b\) 时，多出固定邻域内 \(C\sum m|D b|\)。因此只剩在第一个输入对 \(\Phi_{ij}\) 施 \(A\)。按 [SU6](../physical-screen165/README.md)，
\[
 A\Phi=d_U Z_S+O\Big(\sum_{\rm 邻近}m^2\Big)
\]
在小曲率处成立。这里 \(d_U=\sum_i\varepsilon_iD_i\)，取 \(d_U^*\Phi=Z_S\)，另一符号约定同时改两处。交换子乘 \(\Phi\) 和 Bianchi 差的离散散度均为二次余项。剩下的局部力即 \(C_1(b)Z_S\)，其系数在大角处也可用原搬运路光滑定义。逐项平方后
\[
 \beta\|\varepsilon\|^2\le
 C\eta^2\beta\|m b\|^2+C\eta\beta\|\sqrt m D b\|^2\le C\eta .
\]
最后一项是 TA11 证明中已得的估计，有限邻域增大不影响它。此处只需在 \(\chi>0\) 的输出根附近展开，未对所有场取统一的平坦化。

以 \(\beta A e\) 测 \(H_1 b=\mathscr L b+A b+\mathcal R b+(2/\beta)b\)。右侧的热余项由 \(\|H_1 b\|\le C/T\) 支付 \(O(\sqrt\beta/T)\)。用 TI8–10，得到 \(\beta\langle e,A^2 b\rangle=o_\eta(1)\)，再减去 TI8 的 \(C=T_{\mathcal V}\)，得 \(\beta\|\chi u\|^2=o_\eta(1)\)。最后
\[
        \|(1-\chi)T_{\mathcal V}(b)g\|=o(1)
\]
对固定 \(\eta\) 成立。由 [PF13](../physical-force163/README.md) 每个固定相对偏移的归一化力在以 \(|b|^2\) 取根下有一致四次矩，带外余项至多 \(C_k\beta^2 e^{-cT}\)。与 TI1 作一次 Cauchy 即得。至此证明 TI2。

## 4　哪些速度只读到这份系数

对每个固定连续 \(\varphi:[0,16]\to\mathbb R\) 且 \(\varphi(0)=0\)，
\[
        \beta\|\chi\varphi(A)A b\|^2
                      =c(\varphi)\|b\|^2+o_\eta(1).             \tag{TI11}
\]
先用无常数项多项式逼近。固定多项式每次搬运交换 \(\chi\) 花 \(O(l^{-1})\) 乘上 \(\sqrt\beta\|A b\|\)，然后应用 TI2 和 TA19。连续逼近误差由 TA10 一致控制。以 \(\varphi\) 连续逼近指标，TA15–16 的固定正频带在去掉高曲率邻域后得到相等的系数。更准确地，若 \(I\) 边界为有限点且 \(\inf I>0\)，证明时对 \(\chi b\) 与谱投影不可直接用不连续函数的交换子。可以在连续测试两侧先放 \(\chi\) 于 \(A b\) 之前，得到
\[
 \|\varphi(A)\chi\sqrt\beta A b\|^2=c(\varphi)\|b\|^2+o_\eta(1).
\]
以连续上下夹逼给出 \(\|\mathbf1_I(A) A^{-1}\chi\sqrt\beta A b\|^2\) 的等式，其中 \(A^{-1}\) 仅在 \(I\) 上取。若要将 \(\chi\) 搬到不连续谱投影外，还须控制其余根在端点的质量。

特别地，对 \(\varphi(0)=0\) 的连续函数，完整场的差额恰为
\[
 \beta\|\varphi(A)A b\|^2-c(\varphi)\|b\|^2
       =\beta\|\sqrt{1-\chi^2}\,\varphi(A)A b\|^2+o_\eta(1).     \tag{TI12}
\]
若每个固定 \(\eta>0\) 及固定有限格距离 \(a\) 满足
\[
 \beta E_\rho\sum_{e:\,\exists\,p,\ d(x_e,x_p)\le a,\
                 |1-P_p|\ge\eta}|b_e|^2\longrightarrow0,        \tag{TI13}
\]
也可改用半径为固定大整数 \(R\) 的 \(\chi\)，各式先取 \(\beta\to\infty\)，再 \(R\to\infty\)，最后 \(\eta\downarrow0\)。在 TI1 仍用 TA4、12 的统一上端，空间交换误差现在是 \(C/R\)，TI13 对无常数项多项式的每条固定路使 TI12 右侧的显式项趋零。故 TI13 足以给完整高频等式。TA4 本身只给 \(O(1)\) 的缩放费用。关于 \(\varphi(0)\ne0\) 的情形，另需排除随格距移动的零频原子。

## 5　同一张原表上去掉所有输出根截断

[IR4–5](../physical-inner167/README.md) 使 TI13 有一个可直接实现的版本。取 \(r_{\rm in}=\lceil\beta^{1/6}\rceil\)，在 IR4 取这一半径和同一最大时刻 \(T\)，保留全部 \(m_*\asymp\log\beta\) 个时刻。令
\[
 b^\natural=\sum_{j=1}^{m_*}c_j b_{t_j},\qquad
 \sum|c_j|\le C,\qquad \sum c_j^2=o(1).
\]
可直接取等权平均。每个 \(t_j\) 满足
\(c\beta^{4/3}\le t_j\le c_t\beta^{3/2}/\log\beta\)。
则 TA2、TA15–20、TI2 在 \(b^\natural\) 上成立，且有完整等式
\[
 \boxed{\quad
 \|\sqrt\beta A^2 b^\natural-T_{\mathcal V}(b^\natural)g\|=o(1),
 \qquad
 \beta\|\varphi(A)A b^\natural\|^2
          =c(\varphi)\|b^\natural\|^2+o(1),\quad \varphi(0)=0 .
 \quad}                                                         \tag{TI14}
\]
这里的试验算子 \(T_\mathcal V\) 从头到尾对梯度线性，同一份原力 \(g\) 同时用于所有时刻。

为核查最早时刻，RD2 直接把 TA4 两档质量给到 \(C\beta^{-5/6}, C/\beta\)。这些上端足以沿 RI24、25 证明 TA3。在 TA7 及 TA11 的中间部分，分别乘 \(l_1^{-2}\)、\(l_1^{-1}\)，后者恰好够 \(O(1/\beta)\)。TA12 第一行改成 \(C_k\beta^{1/12}\)，乘 \(l_1^{-1}\) 仍有界。其余估计在这批时间上一致，故平均后成立。大盒质量也可更小，但这里不用。最后 IR4 以单一固定小作用阈值和任意固定倍邻域给第一档高作用盒并上的质量 \(o(\beta^{-1})\)，读数失败照旧可忽略。对每个固定 \(\eta\)，TA5 因而给 \(\beta\|\mathbf1_{{\cal F}_a} b^\natural\|^2=o(1)\)，邻域扩张任意固定倍数仍成立。于是 TI2 的乘子 \(\chi\) 可去掉。对 \(\mathbf1_I(A)b^\natural\)，\(\inf I>0\)，TA16 的右侧给出相等的主项，因有限端点在极限密度下为零测集。

还有一种读法。由 TA15、TI14 和谱定理，按 \(r^2\) 收费的谱测度 \(\beta r^2 d\|\Pi_A(r)b^\natural\|^2\) 取任何弱极限，只可能在零点另有一个非负原子。去掉该点的密度全部由 TA15 的显式积分推前，乘上相应子列的总质量极限。固定 \(s\) 未平均时，TI12 还允许大角附近的费用，不能仅据 IR4 删除。
