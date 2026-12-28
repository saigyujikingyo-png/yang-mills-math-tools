# 第 260 轮　整圈信息在相邻两段上的检测

2026-12-28，式号 WND。[来源与复算入口](math_tools/handoffs/2026-12-15/physical-winding260/INPUT.md) · [有限例](math_tools/handoffs/2026-12-15/physical-winding260/check.py) · [有限代数](math_tools/handoffs/2026-12-15/physical-winding260/Audit.lean)

若两列同属开半圈组，且它们在留余隙的宽带上可分，或在正锥原子基中的支撑不交，取两个相邻的固定时间区间，给定其上两堵侧墙的真实记录。对各区间分开积分内部场，然后在共同端片上把两只算子相接。下面给出一项**只依赖这两段**的非负实数。分裂要求这类数的上尾在普通原圆上不紧。两段的总宽可以任取够小的固定值。无需事先找到分裂的两列，也不用计算给两缝外全场后的条件数。

判据从 [SWL21](math_tools/handoffs/2026-12-15/physical-slits259/README.md) 和 [HLO2–6](math_tools/handoffs/2026-12-15/physical-hollow254/README.md) 推出。原始检验是整圈上的对数似然。这里把它写成若干个重叠矩阵相乘的迹，局部检验则只保留其中一个矩阵。全过程保留真实边界热权。并未得到排除分裂所需的上尾界。

## 1　闭区间的共用交线

沿 [COL §1](math_tools/handoffs/2026-12-15/physical-collars259/README.md)、[NCK23–25](math_tools/handoffs/2026-12-15/physical-necklace257/README.md) 同一四维基本表示 \(SU(2)\) Wilson 裸史，概率 Haar、每个正向面一次 \(\beta(1-\operatorname{ReTr}U_p/2)\)，保留时键、完整 Gauss 热迹、指定相、共用四体积扣除和全部重数。这里只在普通全尾 S1 有界支下使用同一组固定正长度的归首热迹上端。普通 S1 有界支指标准空间 \((4,8,32)\) 的单位热概率 \(p_b\) 满足 \(X=(\sum p_b^2)^{-1}=O(1),\ X\sum p_b(Xp_b-1)^2=O(1)\)。横长 \(L\) 选相容偶格，圆为 \((4,L,8,32)\)。物理长度以 \(u_j=2^ju_0\) 为单位。先选固定物理菜单、正余量，按同一历史每一充分晚外盒中充分细化，再送外盒，最后升物理层，记为 \(*\)。允许按 NCK 同一提取。固定阈值及有限秩均先于星限。不用裸常数代替统一常数。

在 \(x=0\) 读整墙 \(q\)，按时间切为 \(n\ge4\) 个相接的**闭段** \(W_i=(c_i,\omega_i,c_{i+1})\)，\(i\) 按模 \(n\)。\(c_i\) 是交线的 \(y,z\) 键，\(\omega_i\) 是严格内部的 \(y,z\) 键与本段所有沿时间的键。区间并集及其密度只取一次交线。以下式子在两墙 \(q,u\) 同读时也用，此时 \(u\) 在 \(x=L/2\)，\(c_i,\omega_i\) 各含两份记录。记 \(p_A\) 为实际边缘密度，\(p=p_{\rm all}\)。定义
\[
 U=\log p-\sum_i\log(p_{i,i+1}/p_i).
 \tag{WND1}
\]
每个切点在分子出现三次、分母两次。故更换各键的乘积底不改变 \(U\)。没有把相邻两个记录当作有相对乘积密度的两随机变量。

先在单墙上取相邻 \(L_0,J,R_0\) 三段。将 \(R_0\) 起至 \(L_0\) 止的开链依序按真相邻条件律生成，每步只添新键。最后按 \(p(\omega_J\mid L_0,R_0)\) 补全，得概率密度 \(Q\)。则
\[
 \log(p/Q)=U+i(L_0:R_0)
              -i(L_0\setminus J:R_0\setminus J\mid J).
 \tag{WND2}
\]
这里及下文 \(i\) 为真条件信息密度。把第一项条件预测之积中经过 \(J\) 的两项除以 \(p_{R_0}p(\omega_J\mid L_0,R_0)\)，恰得
\(p_{L_0 J}p_{J R_0}p_{L_0R_0}/(p_{L_0}p_Jp_{R_0}p_{L_0JR_0})\)，即 WND2。给 \(J\) 后先固定两张交线，再对剩余部分取条件积。

两对径缝 \(A,B'\) 取 [NCK23](math_tools/handoffs/2026-12-15/physical-necklace257/README.md) 的同一组，先固定全部不同细组的见证及宽 \(2<l<4\)，再固定 \(0<g<\min(1,4-l)\)。取等宽段且 \(3\cdot4/n<2-g\)，格上容许有余量的相容取整。于是闭三段至多碰一道缝的私键。给真余场 \(S\)，\(Q\) 的两缝独立，开链也保持 \(L_0\) 边缘。由 [SWL17](math_tools/handoffs/2026-12-15/physical-slits259/README.md) 在两处各留固定正宽空隙，取 \(p_{L_0R_0}\le Cg_Lg_R\) 的概率乘积上端。于是
\[
 E_p e^{(i(A:B'\mid S)-U)/3}\le C^{1/3},\qquad
 E_p e^{-U/2}\le\sqrt C .
 \tag{WND3}
\]
确实，令 \(D_0=Q_S/p_S\)、\(D_j=Q_{j\mid S}/p_{j\mid S}\) 对两缝 \(j\)，\(G_L=g_L/p_{L_0}\)、\(G_R=g_R/p_{R_0}\)，\(w\) 为 WND2 最后一个信息密度。选碰到 \(L_0\) 的缝为第一缝，无则任选。第一指数去掉除三后取指数，上控为 \(C(D_0D_1G_L)D_2(e^{-w}G_R)\)。三个括号因子均值各一，因 \(e^{-w}dp\) 仍给 \(R_0\) 真边缘。第二式用 \(C(QG_L/p)(e^{-w}G_R)\) 同理。

记 \(Z_L^x\) 为归首横迹，\(r_0,B,f_B\) 分别为同一提取的近首重数、开半圈组与 NCK25 团约束的线性规划值。写
\[
 \Delta=r_0-\sum_B f_B.
\]
NCK25 和 WND3 给每个固定实 \(M\)
\[
 Z_L^x\liminf_*\Pr\{U(q)>M\}\ge\Delta.                              \tag{WND4}
\]
这里 \(Z_L^x\) 取同一极限，必要时先在全式保留其格值。任一同组内不同细组或原子支撑不交的边都使 \(\Delta\ge1\)。

## 2　对侧墙的费用

在两墙真律 \(P\) 下，对任一段并集 \(A\) 定义
\(j_A=\log[p_A(q,u)/(p_A(q)p_A(u))]\)。由 [HLO10](math_tools/handoffs/2026-12-15/physical-hollow254/README.md) 横向普通圆对径两片的乘积上端，投影再用 Cauchy，
\[
 E_P e^{-j_A}=1,\qquad E_P e^{j_A/2}\le\sqrt{\Lambda},\qquad
 \Lambda=(Z_{L/2}^x)^2/Z_L^x .
 \tag{WND5}
\]
故
\[
 U(q,u)=U(q)+U(u)+j_{\rm all}-\sum_i(j_{i,i+1}-j_i).
 \tag{WND6}
\]
右侧 \(U(u)\) 的负尾由 WND3 控制。对固定 \(n\) 和 \(s\ge0\) 有
\[
 P\{U(q)-U(q,u)>(2n+2)s\}
 \le(\sqrt C+n\sqrt\Lambda)e^{-s/2}+(n+1)e^{-s}.                    \tag{WND7}
\]
这一步未以给定两墙后的独立性替换真边缘。先用 WND4 的任意固定阈值，再增 \(s\)，故 WND4 对 \(U(q,u)\) 仍成立。

## 3　同一批端权可同时替换所有单段与双段

以下读两墙。在时间片两交线 \(c\) 之外，私半片 Hilbert 空间记为 \(\mathcal H\)。取 [HLO2](math_tools/handoffs/2026-12-15/physical-hollow254/README.md) 的实矩形核 \(K_i\) 从右私半片送到左私半片。固定该段两墙，内部场原积分，切面一半、交线四分之一，时间归首标量均分到各半盒。于是
\[
 Z_4 p(q,u)=|\operatorname{Tr}K_1\cdots K_n|^2,\qquad
 K_{i,i+1}=K_iK_{i+1}.                                              \tag{WND8}
\]
\(Z_v\) 始终是相同空间的时间归首热迹。反射两半给的是**标量迹的平方**。交线已读，故第二式没有再对交线积分。

设 \(A\) 为任一单段、相邻双段，长 \(v\)，两端 \(c,c'\)。取统一 \(0<h\le4-\max v\)，按实际格宽取。时间整片热列 \(P_{b,c}\) 在两私半片重排成实核，按 \(x\) 反射可取 \(P_{b,c}^*=\pm P_{b,c}\)。依 [HLO3](math_tools/handoffs/2026-12-15/physical-hollow254/README.md) 设
\[
 \Omega_c^2=\sum_b e^{-h E_b}P_{b,c}P_{b,c}^*,\qquad
 \Phi_c=\Omega_c+\epsilon I,\qquad
 g_A=\|\Phi_c^{1/2}K_A\Phi_{c'}^{1/2}\|_2^2 .                         \tag{WND9}
\]
\(\Omega_c\) 为正平方根，矩阵下标范数为 Schatten 范数。\(\epsilon>0\) 允许依格取小，**不依样本**。下列两条同时成立
\[
 \boxed{\quad Z_4p_A\le g_A,\qquad
            \int g_A\le Z_h+1 .\quad}                               \tag{WND10}
\]
故取 \(D=1/Z_4\)、\(E=Z_h+1\)，有
\[
 \ell_A=\log(g_A/(Z_4p_A))\ge0,\qquad
 E_P e^{\ell_A}\le DE .                                              \tag{WND11}
\]

证明第一条。令 \(r=4-v\)，用 [HLO4](math_tools/handoffs/2026-12-15/physical-hollow254/README.md) 的空段算子直接作用于向量化的 \(K_A^*\)。于是
\[
 Z_4p_A=\|B_{r,c'c}\operatorname{vec}K_A^*\|^2\le
 \|\Omega_{r,c}^{1/2}K_A\Omega_{r,c'}^{1/2}\|_2^2\le g_A .
\]
末步用归首正谱 \(\Omega_{r,c}^2\preceq\Omega_c^2\)，取算子平方根及两端张积保序。没有逐项对热根取绝对值。\(\Omega_{r,c}\) 指 WND9 以 \(r\) 代 \(h\) 的正根。

另一条较粗的核查在 \(r>h\) 可用。固定 \(b,c\)，由反射奇偶得 \(|P_{b,c}|=|P_{b,c}^*|\le e^{hE_b/2}\Omega_c\)，用的是平方根保序。对 \(P_{b,c}\) 作极分解后二因子 Cauchy 给
\(\|\Phi_c^{-1/2}P_{b,c}\Phi_c^{-1/2}\|_\infty\le e^{hE_b/2}\)。
沿真实余弧积分，时间谱式为
\[
 Z_4p_A=\sum_b e^{-(4-v)E_b}
     \operatorname{Tr}(P_{b,c}^* K_A P_{b,c'} K_A^*).
 \tag{WND12}
\]
单项可有符号。将两份逆半权插在列两边，留下两只 WND9 的加权核，按算子、二、算子、二范数相乘，得到 \(Z_4p_A\le Z_{r-h}g_A\)。该上界也给绝对可积控制。固定格的谱式可先对未读余弧的连续核作正谱展开，用 Mercer 对角上界和 Cauchy 取极限。

第二条在 \(\epsilon=0\) 时为 \(\langle\Omega,T_v\Omega\rangle\le Z_h\)。展开 \(g_A\) 是常项、一次和二次项，系数均非负。后两项系数的积分有限，因为固定格 \(K_A\) 有界、截面底为概率、\(\int\|\Omega_c\|_2^2dc=Z_h\)。可取 \(\epsilon\le1\) 为一加所有后两项系数积分之和的倒数。未把恒等算子当作 Hilbert–Schmidt 核。无需对 \(\|\Phi^{-1}\|\) 要求细化一致上端。

**一项有用的自由度。** 若只要把 \(U\) 从上控制，可以让单段与双段取不同的端权。双段仅需在原样本上保证 \(p_{i,i+1}\) 不能比替代量小太多，这只要 \(\int g_{i,i+1}\) 有界。单段用逐点 \(p_i\le Dg_i\)。下面先给同一端权的等式版本。

## 4　只依相邻两段的算子

取
\[
 D_i=\Phi_{c_i}^{1/2}K_i\Phi_{c_{i+1}}^{1/2}/\sqrt{g_i}
       =V_i S_i,\qquad S_i=|D_i|,\qquad
 R_i=\frac{g_{i,i+1}}{g_i g_{i+1}}
     =\|D_i\Phi_{c_{i+1}}^{-1}D_{i+1}\|_2^2 .
 \tag{WND13}
\]
\(V_i\) 为极部分等距，核空间上取零。所有 \(S_i\) 的二范数为一。定义
\[
 M_i=S_i^{1/2}\Phi_{c_{i+1}}^{-1}V_{i+1}S_{i+1}^{1/2}/\sqrt{R_i},
 \qquad N_i=S_i^{1/2}M_i S_{i+1}^{1/2} .
 \tag{WND14}
\]
有 \(\|N_i\|_2=1\)。若用左右奇异基 \(v_{ia},u_{i+1,b}\) 和奇异值 \(s_{ia},s_{i+1,b}\)，\(M_i\) 的非零支撑上矩阵元为
\[
     (s_{ia}s_{i+1,b})^{1/2}
       \langle v_{ia},\Phi_{c_{i+1}}^{-1}u_{i+1,b}\rangle/\sqrt{R_i}.
 \tag{WND15}
\]
\(N_i\) 中的奇异值权改成一次。取半次正是为恢复一圈的原振幅。重根基的正交变化不影响下述量。也可完全按 WND13–14 定义，避免逐点挑选本征基。极部分由 \(D_i(S_i+\eta I)^{-1}\) 强极限给出，所有读数可测。

\[
 \begin{split}
 Z_4 p(q,u)&=\left|\operatorname{Tr}\prod_i M_i\right|^2
               \prod_i g_{i,i+1}/g_i,\\
 U(q,u)&=\log\left|\operatorname{Tr}\prod_i M_i\right|^2
              -\log Z_4+\sum_i(\ell_{i,i+1}-\ell_i).
 \end{split}                                                       \tag{WND16}
\]
把相邻两个半次 \(S_i\) 合并，循环消去 \(\Phi\) 的半权，与 WND8 对照即得。\(S_i^{1/2}\in S_4\)，故对每格 \(M_i\in S_2\)，连乘迹和循环置换均合法。\(R_i>0\) 由 WND10 及严格正原权给出。无须假定 \(K_i\) 对称、正常、可逆或逐点平方根保持半正定。

置 \(\mathcal C=\log|\operatorname{Tr}\prod M_i|^2\)，\(J_i=\log\|M_i\|_n^2\)。有
\[
 \begin{split}
 P\{|U(q,u)+\log Z_4-\mathcal C|>ns\}&\le2n DE e^{-s},\\
 \mathcal C&\le\sum_i J_i .
 \end{split}                                                       \tag{WND17}
\]
第一行用 WND11，第二行用 Schatten Hölder。第一行使整圈残余的正尾紧性与矩阵乘积的迹上尾紧性等价。后一行会损失相邻奇异向量的相对方向，仅单向使用。特别对每个固定 \(M\)，有
\[
 \boxed{\quad Z_L^x\liminf_*\sum_i P\{J_i>M\}\ge\Delta.\quad}        \tag{WND18}
\]
先取 WND7、17 的固定余量，再过星限，最后增余量。若 \(n\) 等分真圆，各段同分布，故 WND18 左侧只须 \(n Z_L^x\liminf_* P\{J_1>M\}\)。用足够大但固定的 \(n\) 得到任意短的固定宽度。相容取整不等分时保留有限和。

单段归一还给出每个局部读数的符号。若 \(\|M_i\|_\infty=m_i\)，则
\(1=\|N_i\|_2\le\|S_i^{1/2}\|_4\|M_i\|_\infty\|S_{i+1}^{1/2}\|_4=m_i\)。
故 \(J_i\ge0\)。单看 \(N_i\) 没有 WND18 的信息。每格可直接由 WND14 构造 \(M_i\)，不用求任何 \(S_i\) 的逆。

## 5　从两段降到一次单段平均

对同宽相邻两段，时间反射把 \(K\) 变为 \(K^*\)，不改变 \(g\)。固定右端交线 \(c\)，以原乘积底积分其他墙键，定义
\[
 L_v(c)=\Phi_c^{-1/2}\left(\int g_{(c',\omega,c)}
                 S_{(c',\omega,c)}\,dc'\,d\omega\right)\Phi_c^{-1/2},
 \quad \mathcal L_v=\int\|L_v(c)\|_2^2 dc .
 \tag{WND19}
\]
记 \(L_v^{[2]}\) 为将被积 \(S\) 换为 \(S^2\) 的结果，\(\mathcal L_v^{[2]}\) 同理。固定格为实正算子，允许先在可测截集上积分再逼近。\(S\) 的二范数一，\(\Phi^{-1}\) 有界，\(\int g\,dc'd\omega\) 对 \(c\) 平方可积，由 WND9、开核有界及 \(\Omega\) 的二范数平方可积。于是
\[
 \begin{split}
 \int g_{i,i+1}\|M_i\|_2^2 &=\mathcal L_v,\\
 \int g_{i,i+1}&=\mathcal L_v^{[2]},\\
 E_P e^{J_i} &\le D\mathcal L_v .
 \end{split}                                                       \tag{WND20}
\]
第一行把 \(R_i\) 消掉。余下 \(g_i g_{i+1}\) 乘
\(\operatorname{Tr}(S_i\Phi_c^{-1}V_{i+1} S_{i+1}V_{i+1}^*\Phi_c^{-1})\)，
其中 \(VSV^*=|D^*|\)。左右独立**积分**后恰为 WND19 的平方范数。第二行把 \(M_i\) 换成 \(N_i\) 即得。第三行用 WND10、\(\|\cdot\|_n\le\|\cdot\|_2\)。两段不等宽时右侧换为相应两核的 HS 内积，再取 Cauchy。特别有
\[
       1/D\le \mathcal L_v^{[2]}\le E .
 \tag{WND21}
\]
这给出单段判据中恰好少的一次 \(S\)。原输入已控制平方权，若能在**积分后的核**上以常数倍控制一次权的二范数，即能排除分裂。完全无需逐样本控制 \(S\) 的有效秩，但不能把给 \(c\) 的两个积分改作给全墙的真后验平均。

有一项无须指数矩的改进。任取非负阈值 \(b\)，在 WND19 内只保留 \(s_j(S_i)\le e^{-b}\) 的部分，得到 \(L_v^{\rm lo}\)。其余部分有 \(L_v^{\rm hi}\preceq e^b L_v^{[2]}\)。若允许随格的例外单段集 \(E_v\)，右、左互为镜像，去掉其对 WND19 的贡献，写余下的低权部分为 \(L_v^{\rm lo,ok}\)。则
\[
 P\{J_i>M\}\le2P(E_v)+D e^{-M}
 \left(e^b\sqrt E+\|L_v^{\rm lo,ok}\|_{L^2(dc;S_2)}\right)^2 .         \tag{WND22}
\]
在两个单段都通过时才用 WND20，正锥序给 HS 范数序。这里只要例外概率可任意小，随后 \(b\) 和括号可分别取依精度的任意大有限常数。最后才选固定 \(M\)。保留 \(Z_L^x\) 后，甚至 \(2n Z_L^x\limsup_* P(E_v)<1\) 已足，只须余项星上限有限。

## 6　不对易的方向损失可以任意大

给一个严格正的有限检验。私人字母数 \(d\ge2\)，观测一枚均匀置换 \(\pi\)，\(P_0\) 为常列的秩一正交投影，\(P_\pi\) 为置换矩阵。取
\[
 K_\pi=P_0+a(P_\pi-P_0),\qquad 0<a<1,\qquad
 T=E_\pi K_\pi\otimes K_\pi .
 \tag{WND23}
\]
观测用均匀底，私态用正交坐标。所有矩阵元严格正，\(T\) 为正半定。它的非零根恰为 \(1,a^2\)，单位列重排成 \(P_0,(I-P_0)/\sqrt{d-1}\)。确实同时置换有对角、非对角两条轨道，去常部分的唯一不变列即第二列。交线为空，取 \(n\) 个单位步成圈，\(0<h<n-2\) 取整数。此例 \(\Omega=P_0+a^h(I-P_0)/\sqrt{d-1}\) 已可逆，可取 \(\epsilon=0\)。有
\[
 \begin{split}
 F &= \#\operatorname{Fix}(\pi_1\cdots\pi_n),\qquad
 p=\frac{(1+a^n(F-1))^2}{1+a^{2n}},\\
 g_i&=1+a^{2(h+1)},\quad g_{i,i+1}=1+a^{2(h+2)},\\
 M_i&=\sqrt{g_i/g_{i,i+1}}\,K_{\pi_{i+1}},\\
 J_i&=\log(g_i/g_{i,i+1})+\frac2n\log(1+(d-1)a^n).
 \end{split}                                                       \tag{WND24}
\]
固定任一真子集的记录，总有一只未定置换使积仍均匀。\(E F=1,E F^2=2\)，故所有真子集密度恰一，\(U=\log p\)。取 \(a=d^{-1/(2n)}\)，固定 \(n\)，有 \(P\) 距独立均匀底的 TV 趋零，因 \(E_{\rm base}|p-1|\le2a^n+2a^{2n}\)。所以 \(U\to0\) 依概率，任意固定两组私键给余下记录的条件信息密度同样趋零。而每一段的 \(J_i\) 都趋正无穷。即使时间次根也趋零，WND17 第二行仍可损失发散量。观测后核的奇异向量不能仅以单个奇异值表替换。这个例子只有时间反射的二副本表示，不含四维 Wilson 的固定群与局部单面权。

## 7　按交替段截去大奇异值，再算余项真迹

这里用另一种读数，能避开 WND24 的误报。取 \(n=2m,\ m\ge2\)，\(0<h\le\min_{i\ {\rm odd}} v_i\)，仍满足 WND9 的长度条件。令 \(p_0\ge1\) 为固定整数，偶段置
\[
 L_i=(I-S_i^2)^{p_0},\quad
 \eta_i=\int g_i\operatorname{Tr}(S_i^2 L_i^2),\quad
 \widehat K_i=\sqrt{g_i}\,\Phi_{c_i}^{-1/2}D_i L_i\Phi_{c_{i+1}}^{-1/2}.
 \tag{WND25}
\]
奇段 \(L_i=I,\ \widehat K_i=K_i\)。不用新核重算任何 \(R_i\)。余量为
\[
 \begin{split}
  \mathcal R_{p_0}&=Z_4^{-1}\int|\operatorname{Tr}\prod_i\widehat K_i|^2 ,
   &J_i^\infty&=\log\|M_i\|_\infty^2,\\
 0\le\mathcal R_{p_0}&\le Z_4^{-1}\prod_{i\ {\rm even}}\eta_i ,
   &0\le\eta_i&\le E .
 \end{split}                                                       \tag{WND26}
\]
所有积分仍按原乘积底，每个 \(\eta_i\) 只用一段，不要求把微观操作后仍当作概率核。固定全部偶段及交线，对每个奇段用 HLO4 的收缩。确切地，把各偶段 \(\widehat K_i\) 向量化再张积，按相邻奇段两头重排指标，逐对送入奇段的 \(B\)。结果正是被平方的标量迹在奇段内部记录上的函数。每个 \(B^*B\) 在这两个指标上至多为相应两只 \(\Phi\) 的张积，故平方积分不超过各偶段的 \(g_i\operatorname{Tr}(S_i^2L_i^2)\) 乘积。偶段此时没有共用端，积分给 WND26。

对每一固定实 \(M\) 与正整数 \(p_0\)，
\[
 \boxed{\quad
 Z_L^x\liminf_*\left(\sum_i P\{J_i^\infty>M\}
                                +\mathcal R_{p_0}\right)\ge\Delta .
 \quad}                                                           \tag{WND27}
\]
证明。记 \(T=\operatorname{Tr}\prod M_i,\ T_0=\operatorname{Tr}\prod (L_iM_i)\)。因 \(S_i\) 与 \(L_i\) 对易，WND16 中两个振幅在同一公因子下正好为 \(T,T_0\)。且 \(I-L_i\) 的迹范数至多 \(p_0\operatorname{Tr}S_i^2=p_0\)，逐次相减有
\[
  |T-T_0|\le m p_0\prod_i\|M_i\|_\infty,\qquad
  E_P|T_0/T|^2=\mathcal R_{p_0}.                                    \tag{WND28}
\]
原迹严格正。若 \(\log |T|^2>H\) 且每项 \(J_i^\infty\le M\)，则
\(|T_0/T|\ge[1-mp_0 e^{(nM-H)/2}]_+\)。由 WND4、7、17，任意固定 \(H\) 的首事件仍有同一概率下限。乘上述因子平方后过星限，再送 \(H\to\infty\)。这允许 \(p_0\) 在星限后另增。

**只看有限时间热窗。** 还可以保留余项方向。把 \(\widehat K_i\) 代入 HLO2 两处得 \(\widehat T_i\)。它是实算子，未用其正性。固定格可取有界版本，由 \(\Phi^{-1}\) 有界、\(\Omega^2\) 的迹在每条交线上由热核对角积分给出以及 \(\|\widehat K_i\|_2\le\sqrt{g_i}/\epsilon\)。置 \(Y_i=T_{h/2}\widehat T_iT_{h/2}\)，需要时半格取正谱幂。于是
\[
 Z_4\mathcal R_{p_0}=\operatorname{Tr}\!\!\prod_{i\ {\rm even}}
                   (Y_i T_{v_{i+1}-h}),\qquad \|Y_i\|_2\le\eta_i.
 \tag{WND29}
\]
第一次相等是在整片上合回两半并利用余热段可加。第二式将
\(\operatorname{Tr}(\widehat T_i T_h\widehat T_i^*T_h)\)
写回两个相同偶段与两只长度 \(h\) 的空段的振幅平方，倒读给转置，再按 WND26 证明。若余热长均至少是 \(\delta>0\)，令 \(P_A\) 为整片真时间热能 \(\le A\) 的谱投影，则
\[
 \left|Z_4\mathcal R_{p_0}-
 \operatorname{Tr}\!\!\prod_{i\ {\rm even}}(P_A Y_i P_A T_{v_{i+1}-h})\right|
 \le m e^{-\delta A}\prod_{i\ {\rm even}}\eta_i .
 \tag{WND30}
\]
逐个替换余热段，一次付一个算子范的尾、两只 \(Y\) 的二范及其余算子范。固定 \(A\) 的格上秩由 \(e^{hA}Z_h\) 控。有限热窗可先选定精度再取，误差对 \(p_0\) 一致。

在 WND23 取偶 \(n\)、\(h=1\)、\(a=d^{-1/(2n)}\)。有 \(J_i^\infty=\log(g_i/g_{i,i+1})\to0\)，且
\(\eta_i\le a^4+(a^4/g_i)^{2p_0}\to0\)。偶段贡献的平方和已在 \(S_i\) 加权下消掉高秩小项。此处没有把 \(J_i^\infty\) 直接代入 WND17 的第二行。若只保留 \(J_i^\infty\) 而省去余项，例如所有 \(M_i\) 都是 \(d\) 维单位矩阵，算子范看不到闭合后的 \(d\) 倍。

## 8　边界

WND16 是精确的有向乘积式，WND18、WND22 和 WND27 是必要条件及其充分排除检验。它们缩短了需要查的时间区间，未缩小横向私半片。固定盒中调小 \(\epsilon\) 对迹恒等式无碍，可能显著放大单项的上界。没有估计这项在原场上的实际代价。

本轮未推出原四维低温费用、刚度下降、单尺度 32 或指定相正隙。上述纯算子步骤没有区分紧致 \(U(1)\)、三色 Maxwell、四维共形窗口及有限盒解禁闭临界点，尤其没有把方盒的非零纵动量换成固定横宽的无限纵长界。所需额外输入须在同一原史上证明，不能由 WND21 直接推出。

## 9　复算

从项目根执行

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -IB math_tools/handoffs/2026-12-15/physical-winding260/check.py --lean
~~~

只读 Python、NumPy、已安装的 Lean 4.32 与 Mathlib 缓存。去掉最后一个选项可只跑有限计算。

* 有理数逐原子检查 5,376 份重叠切口记录的 WND1–2、开链质量和各段边缘。
* 另取三维 \(\mathbb Z_2\) 纯规范作用，四层、两格横周和两格切向周期。直接按原边求全部 \(3\times4096\) 份矩形单段表，交线权和面权都在原底计，另以整片 \(256\) 维传递比对 1,536 份闭合记录。这里私键用计数测度，固定的统一常量在归首时消失。
* 用 7,200 对私核核对 WND19–20，含非满秩。固定种子下 2,700 条乘积核对 WND25–29、810 份有限能窗检查 WND30。正传递由相同反向核并取两步构造。双精度相对残差以 \(1\) 和两值之模的最大者为底，阈值 \(2\cdot10^{-9}\)，正性比有 \(10^{-7}\) 余量。
* 枚举 46,232 只置换，精确核固定点矩与全圈归一，另在小维数用 SVD 比对 WND24。
* Lean 的 30 个有限声明核查闭环相消、正则量、四段分母、局部阈值与置换标量，不包含 Wilson 积分、极限、原史或整篇算子证明。
