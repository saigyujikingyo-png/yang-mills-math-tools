# 两个时间方向在同一近片正带上的新增预测

沿用[强耦合长时位移稿](seed13-explore.md)的普通各向同性四维 \(SU(2)\) Wilson 圆、格距 1 和充分小的固定 \(0<\beta<\beta_0\)。取 \(T=2n\to\infty\)，偶周期 \(N\ge64T\)，\(L=N/2\)。同一个裸面差
\[
       F=(I-\tau_y^2)\chi_{yz}/2
\]
放在同一空间位置，正臂两个时距为 \(t_1=n,t_2=2n\)。两列都用时间片 \(0,L\) 切开，\(\zeta\) 为这两片的全部切向边。本文证明**每个实线性组合都在同一正带内保留统一正的新增预测份额**。系数可以随格盒和时间任意变化。两个探针只读第 0 片，不含未知扩散系数。

## 1　几何、归一和结论

沿 x 取站点反射面 \(0,N/2\)，负半侧为 \([-N/2,0]\)。旧信息 \(\mathcal A\) 可为 \(\zeta\) 的任意负半侧子信息，包括两道墙上的切向边，但不含从 0 伸入正半侧的 x 边。固定 \(a>b>0\)，令 \(d_T=\lfloor a\sqrt T\rfloor\)。可把正带取为从 0 起到 \(2d_T\) 的连续层，中心在 \(d_T\)。试验只用其内部的同一个方盒
\[
  B_T=\{z:\ |z_1-d_T|\le b\sqrt T,\quad |z_2|,|z_3|\le b\sqrt T\}.
\]
坐标取最短有符号代表。源可放在带心 \(x=d_T\)，也可放在 \(x=0\)。更一般地允许两列共同的 x 坐标为 \(x_T\)，其中 \(x_T/\sqrt T\to v\in\mathbb R\)。两列的 y、z 基点取零。令 \(\mathcal J\subseteq\sigma(\zeta)\) 包含 \(\mathcal A\) 和第 0 片 \(B_T\) 上 yz 面所需的边。只新增这些面也够，加入整个连续带仍成立。

写 \(P,Q\) 为给定 \(\mathcal A,\mathcal J\) 的条件投影。令
\[
 f_i=F(t_i),\quad m_i=E[f_i\mid\zeta],\qquad
 D_{ij}=E[(\Theta_t f_i)f_j]=E[m_i m_j],\qquad
 V_{ij}=E[((Q-P)m_i)((Q-P)m_j)] .
\]
嵌套性给 \((Q-P)m_i=(Q-P)f_i\)，所以 V 正是实际新增预测的 Gram。\(D_{12}\) 是同一原圆上时距 \(3n\) 的配对。若 \(c_j=E[F(0)F(j)]\)，则 \(D=\left(\begin{smallmatrix}c_{2n}&c_{3n}\\c_{3n}&c_{4n}\end{smallmatrix}\right)\)。下式对充分大的 T 分母正定，
\[
 \boxed{\displaystyle
   \liminf_{T\to\infty}\ \inf_{\alpha\in\mathbb R^2\setminus\{0\}}
       \frac{\alpha^{\mathsf T} V\alpha}{\alpha^{\mathsf T} D\alpha}
           \ \ge\ \eta_* >0 .}                                      \tag{1}
\]
对 \(N\ge64T\) 及所有上述旧信息、新信息一致。常数见式 (9)，可依赖 \(\beta,a,b,v\)。特别是，不需要假设两时距在原热圆上正交，或者它们有相近的未归一范数。

## 2　旧信息的上端和有限格线性行

用 \(z_2\) 和 \(z_2^3\) 作两把探针。为方便读极限取
\[
 g_j=T^{-3/4}\sum_{z\in B_T}(z_2/\sqrt T)^{2j-1}\chi_{yz,z}(0),
                   \qquad j=1,2.
\]
去掉各自正的公共尺度后就是整数矩。两列都因 y 坐标对称和原场平移不变而精确中心化。记
\[
 G=E[gg^{\mathsf T}],\qquad H=E[(\Theta_xg)g^{\mathsf T}],\qquad
 \mathcal L=E[gf^{\mathsf T}]=E[gm^{\mathsf T}].
\]
其中 g、f、m 均为两行列向量。\(H\) 的反射沿空间 x，D 的反射沿时间。令 \(\mathcal W\) 为**四维原圆**两道 x 反射墙上的全部切向链接，包括所有时间层。给定 \(\mathcal W\)，正负两个空间半圆的内部条件独立，反射交换其条件律。故
\[
 0\preceq H_{\mathcal A}:=E[(Pg)(Pg)^{\mathsf T}]
       \preceq E[E(g\mid\mathcal W)E(g\mid\mathcal W)^{\mathsf T}]
       =H.                                                         \tag{2}
\]
这里 \(\mathcal A\) 不必给出整面墙。先条件于包含墙的全部负半侧，g 的条件均值等于墙条件均值，再向 \(\mathcal A\) 投影即可。无需对两片的边缘另设空间 Markov 性。

两组基本面间的 x 距离至少 \(2(a-b)\sqrt T-O(1)\)，另一条绕行方向更长。由[原稿第 2.2 节](seed13-explore.md)对无固定片有限圆的局域协方差界，中心化后每对至多 \(C e^{-c\sqrt T}\)。每把探针的系数绝对和为 \(O(T^{3/4})\)。因此
\[
                 \|H\|\le C T^{3/2}e^{-c\sqrt T}.                 \tag{3}
\]
此处先用每把探针的系数和为零消掉面均值乘积，不能对未中心化单面取指数界。

对任意实二阶矩阵 X 和 \(0<\tau<1\)，有
\[
 (1-\tau)V\succeq
 \mathcal L^{\mathsf T}X+X^{\mathsf T}\mathcal L
 -X^{\mathsf T}\big[G+(\tau^{-1}-1)H\big]X-\tau D .                 \tag{4}
\]
事实上给定 \(\alpha\)，写 \(m_\alpha=\alpha^{\mathsf T}m\)，\(g_X=(X\alpha)^{\mathsf T}g\)。内积 \(2\langle m_\alpha,g_X\rangle\) 分成 \(Q-P\) 和 P 两项。前项至多
\(\|(Q-P)m_\alpha\|^2+\|g_X\|^2-\|Pg_X\|^2\)，后项至多 \(\tau\|Pm_\alpha\|^2+\tau^{-1}\|Pg_X\|^2\)。代入 \(\|Pm_\alpha\|^2\le\|m_\alpha\|^2-\|(Q-P)m_\alpha\|^2\) 及 (2) 即得。式 (4) 保留了**原场单臂线性响应**，没有用两臂平方代替它。

## 3　把两列在同一条热圆上同时归一

以下沿用[原稿第 5 节](seed13-explore.md)的真空归一转移 S、最高向量 \(\psi\)、真空片律 \(\pi=\psi^2dX\)、真空条件转移 \(P_{\rm vac}\) 和 \(\mathcal Z_N=\operatorname{Tr}S^N\)。令
\[
 K=S^L,\qquad A_i=S^{t_i}M_F S^{L-t_i},\qquad
 v_i=P_{\rm vac}^{t_i}F,\qquad \Xi=\operatorname{diag}(\sqrt{D_{11}},\sqrt{D_{22}}).
\]
两端 Haar 变量记为 \(X_0,X_L\)。在它们上面，原切片密度是 \(K^2/\mathcal Z_N\)，\(m_i=A_i/K\) 为逐核比值。故逐项精确有
\[
 \begin{split}
 D_{ij}&=\langle A_i,A_j\rangle_{\rm HS}/\mathcal Z_N,\\
 \mathcal L_{ji}&=\langle M_{g_j}K,A_i\rangle_{\rm HS}/\mathcal Z_N,\\
 G_{jl}&=\langle M_{g_j}K,M_{g_l}K\rangle_{\rm HS}/\mathcal Z_N .
 \end{split}                                                       \tag{5}
\]
乘法算子在近片一侧。特别地，\(\mathcal L\) 的空臂 K 仍是全长 L，两个有源臂的其余长度各自补足。

对两列的反射分离 \(T_i=2t_i=iT\) 都有 \(N\ge32T_i\)。原稿 (6)、(13) 及第 5.2 节给
\[
 \frac{\|A_i-(\psi v_i)\otimes\psi\|_{\rm HS}}{\|v_i\|_{L^2(\pi)}}
       +\|K-\psi\otimes\psi\|_{\rm HS}
       +|\mathcal Z_N-1|\le C_\beta e^{-c_\beta T}.
\]
因此 \(\Xi_{ii}/\|v_i\|_2=1+O_\beta(e^{-c_\beta T})\)。由于 \(\|g_j\|_\infty=O(T^{3/4})\)，在 (5) 的线性项和探针二次项中同样可以作上述替换。交叉误差按 \(\Xi_{ii}\Xi_{jj}\) 逐项支付，不能只除以较大一列的范数平方。具体得到
\[
 \begin{split}
 R_T:=\Xi^{-1}D\Xi^{-1}
   &=\big(\langle v_i/\|v_i\|_2,v_j/\|v_j\|_2\rangle_\pi\big)_{ij}+o(1),\\
 B_T':=\mathcal L\Xi^{-1}
   &=\big(\langle g_j,v_i/\|v_i\|_2\rangle_\pi\big)_{ji}+o(1),\\
 G&=\big(\langle g_j,g_l\rangle_\pi\big)_{jl}+o(1).
 \end{split}                                                       \tag{6}
\]
这一步只用了 \(L^2\) 配对，不需要将实际普通圆上的条件均值逐点替换成真空均值。

## 4　同一方盒的一阶和三阶矩足够

令 \(\phi(u)\propto u_2e^{-|u|^2/(2\kappa)}\) 为[原稿](seed13-explore.md)的单位形状，比例系数正。以同一个 \(\sqrt T\) 为单位，两个归一信号形状为
\[
 \Phi_i(u)=i^{-3/4}\phi((u-ve_1)/\sqrt i),\qquad i=1,2 .
\]
其中 \(i^{-3/4}\) 来自 \((iT)^{-3/4}\) 的系数。取
\[
 \mathcal C=[a-b,a+b]\times[-b,b]^2,\quad
 h_j(u)=u_2^{2j-1}\mathbf1_{\mathcal C}(u),\quad
 W_{jl}=\langle h_j,h_l\rangle,\quad A_{ji}=\langle h_j,\Phi_i\rangle .
\]
本节 A 无下标时表示这个实二维矩阵。由原稿 (13)、(15) 的二阶结论及 (6)，同一符号 \(\delta=\pm1\) 下有
\[
 \begin{split}
 R_T&\longrightarrow R=\begin{pmatrix}1&\omega\\\omega&1\end{pmatrix},
               \qquad \omega=(2\sqrt2/3)^{5/2},\\
 B_T'&\longrightarrow B=\delta r_\beta\sigma_Y A,\qquad
 G\longrightarrow G_*=\sigma_Y^2 W .
 \end{split}                                                       \tag{7}
\]
这里 \(\sigma_Y^2\) 是真空裸 yz 面迹协方差的零动量值，\(r_\beta=1/\sqrt3+O(\beta)>0\)。两探针已经中心化，故直接给出 \(\sigma_Y\) 倍的归一裸场读数。方盒边界零测，格点取整误差在二范数中消失。两时间的混合项为 \(\langle\Phi_1,\Phi_2\rangle\)。高斯积分给上述 \(\omega\)，也可由同一分母长时因子 \(\lambda_*^{t_i+t_j}(t_i+t_j)^{-5/2}\) 验算。特别 \(0<\omega<1\)。

W 正定，因为两个不同奇次单项式在方盒上独立。再记
\[
        M_j(q)=\int_{-b}^b y^j e^{-qy^2}\,dy,\qquad q_i=1/(2i\kappa).
\]
分离 x、y、z 积分，A 的第 i 列是一个严格正数 \(c_i\) 乘 \((M_2(q_i),M_4(q_i))^{\mathsf T}\)。该正数包括 x 偏移 \(a-v\) 的高斯积分和 z 的高斯积分。比值满足
\[
 \frac{d}{dq}\frac{M_4(q)}{M_2(q)}
       =-\frac{M_6(q)M_2(q)-M_4(q)^2}{M_2(q)^2}<0 .
 \tag{8}
\]
严格性来自概率密度正比 \(y^2e^{-qy^2}\) 时 \(y^2\) 的正方差。故 \(q_1>q_2\) 使 \(\det A>0\)。不需要在探针里拟合 \(\kappa\) 或选未知的时间组合。

## 5　统一余量和真实前缀

在 (4) 取 \(\tau=T^{-1}\)（\(T>1\)），\(X=[G+(\tau^{-1}-1)H]^{-1}\mathcal L\)。充分大的 T 上 G 正定，(3) 使 \(H/\tau\to0\)。以 \(\Xi^{-1}\) 两侧作合同变换得到
\[
 (1-\tau)\Xi^{-1}V\Xi^{-1}
 \succeq (B_T')^{\mathsf T}[G+(\tau^{-1}-1)H]^{-1}B_T' -\tau R_T
 \ \longrightarrow\ r_\beta^2 A^{\mathsf T}W^{-1}A
\]
其中箭头指右侧矩阵。由 \(R\succ0\) 和 (8)，式 (1) 成立，且可取
\[
 \boxed{\displaystyle
 \eta_*=r_\beta^2\,
 \lambda_{\min}\!\left(R^{-1/2}A^{\mathsf T}W^{-1}A R^{-1/2}\right)>0 .}
 \tag{9}
\]
在实际验收中也可固定 \(0<\eta<\eta_*\)，再选足够小的常数 \(\tau>0\) 使 \(\tau+(1-\tau)\eta<\eta_*\)。用 \(X=G_*^{-1}B\Xi\) 即使 (4) 的验收行最终严格正定。式 (9) 是两个固定试词的保证值，并未声称它等于完整新增预测的最优值。若 \(a,b,v\) 在满足 \(a>b>0\) 的固定紧集中变化，(8) 和连续性还给一致正的最小值。

按[循环前缀的揭示方式](../reverse-force/PREFIX.md)，若新带为从 0 起的连续 \(2d_T+1\) 层，所有从 \(-N/2,\ldots,0\) 起按正向读到带首之前的前缀都满足 (2)。起点为 0 时旧信息为空。若以正边起点归层，负侧末层只可包含到墙为止的 x 边。对这些起点，加入整带时的 V 就是该带内逐层新增 Gram 之和。其余起点的逐层贡献非负，因此按全部 N 个起点平均，仍保留至少 \(\eta_*/2\) 的下极限。若只把方盒本身当作新增信息，(1) 仍成立；若把方盒前面的正半侧链接先加入旧信息，必须重新选择空间反射墙并核对间隔，不能直接沿用 (2)。

以上是固定格距、充分小正 \(\beta\) 上同一个真实 Wilson 源的两时间联合结论。没有把不同热圆的分母混用，也没有把该常数外推到生产耦合或连续格族。
