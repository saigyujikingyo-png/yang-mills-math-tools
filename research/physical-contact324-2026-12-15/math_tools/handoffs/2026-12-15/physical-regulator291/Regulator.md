# 增长原盒的远场互信息

四维普通周期纯 \(SU(2)\) Wilson 场，\(S=\sum_p(1-\Re U_p)\)，每张正面一次，四元数实部为半迹。概率密度为 \(Z^{-1}e^{-\beta S}\) 对原边概率 Haar 乘积。符号和原问题见 [Joint A1–15](../physical-tube288/Joint.md)。本稿只用有限格上的积分、矩形上尾及四维无限格的确定格林核。三项物理对照在文末。

## 1　结论和条件

取整数 \(b\ge1\) 和充分大的二幂 \(R\)，
\[
  4(b+3)\le R,\quad 32R\le N_{\min},\quad R^6\le\beta.
\]
令 \(B=[-b,b]^4\)，\(U_B\) 是所有两端留在 \(B\) 的原边。给出全部不完全落在 \([-4R,4R]^4\) 的原边，或它们生成的任一子 \(\sigma\) 代数 \(\mathcal E\)。从根 \(0\) 沿固定坐标序的树路读 \(T_x\)。对树外边 \(l=(x,y)\) 读
\(W_l=T_xU_lT_y^{-1}\)，记基本圈流 \(J_l=[0\to x]+[l]-[0\to y]\)。
以这些流作列组成 \(J\)，\(G=(8I-\operatorname{Adj})^{-1}\) 为四维全格标量格林核，逐方向作用。设
\[
 M=(J^t GJ)\otimes I_3,\quad X_l=\sqrt\beta\log W_l,\quad Y_l=\sqrt\beta\Im W_l.
\]
主图外把 \(X\) 的条件密度 \(q_o\) 延零。记
\(\mathcal F_M(q)=\int q\,|M^{1/2}\nabla\log(q/\phi_M)|^2\)，其中 \(\phi_M\) 为 \(N(0,M)\) 的密度，导数在平方根意义取。则
\[
 \boxed{\quad I(U_B;\mathcal E)+D(Eq_o\Vert\phi_M)
     =E D(q_o\Vert\phi_M)
     \le\tfrac12 E\mathcal F_M(q_o)
     \le C b^4(R^{-4}+R^2/\beta).\quad}                          \tag{G1}
\]
常数与位置、体积、周期比、奇偶和 \(b,R,\beta\) 无关。普通欧氏相对 Fisher 也至多为右侧的常数倍。对距盒至少 \(D\) 的远场记录，若 \(\min(D,N_{\min},\beta^{1/6})\ge C_0(b+3)\)，可取不超过 \(\min(D/8,N_{\min}/32,\beta^{1/6})\) 的最大二幂。上端成为
\[
 C b^4(D^{-4}+N_{\min}^{-4}+\beta^{-2/3}).
\]
特别允许 \(b=o(\min(D,N_{\min},\beta^{1/6}))\)。每个量都在同一普通圆下平均，未取外场赋值的上确界。

### 输入和独核

* [Local L1](../physical-tube288/Local.md) 给原面 \(\|\sqrt\beta(1-U_p)\|_q\le C_q\)。对最长边 \(\ell\le 8R\) 的任意坐标矩形，本稿用
\(\|1-U_{\square}\|_q\le C_q\sqrt{\ell/\beta}\)，只需若干固定阶矩。可直接按 [Fan P6、P8](../physical-perimeter287/Fan.md) 分解一只，再用 [Poisson CP1](../physical-tube288/Poisson.md) 于各项。各检验共两端点、沿单轴平移，\(S=n\sum p_e^2\)，\(r\le2\)。路长至多 \(5\ell\)，横向余量至多 \(\sqrt\ell\)，周期留有余弧。按 P8 的 \(\sum \sigma_\nu\le C\sqrt\ell\) 用三角即可。此处没有把原 P2 的体积假设带进来。
* 原坐标树中，\(V_e=T_xU_eT_y^{-1}\) 满足 \(\|1-V_e\|_q\le C_q\sqrt{r/\beta}\)，\(r=1+|x|_\infty\)。至多三只单位宽矩形即得。割点处还用 [Joint A4](../physical-tube288/Joint.md) 的全阶 \(\sqrt q\) 界，该界只需一次正核。原点规可分别右乘 \(T_x\) 而保持 \(W\) 和记录不动，故给记录后各非根 \(T_x\) 为独立 Haar，且独立于整张 \(W\)。从 \((T,W)\) 到全部 \(U_B\) 是双向可测换元。
* [Joint A6](../physical-tube288/Joint.md) 的差分格林核界从 Fourier 二幂分解直接用到四阶。本文逐张单位面作源，切函数固定在盒中心。内盒每个源到切换带的距离 \(\ge cR\)，避免随 \(b\) 增长的隐常数。

## 2　用全盒的面控制基本圈矩阵

下面略去颜色单位阵。Fourier 乘子给 \(G\ge I/16\) 于有限支撑。因树外边上的 \(J\) 是单位阵，有
\[
 M\ge I/16,\qquad M_{ll}\le Cb,\qquad
    \|M^{-1/2}J^t G a\|^2\le\langle a,Ga\rangle.                 \tag{G2}
\]
后式是格林内积的正交投影。沿任一坐标直路 \(a\)，\(G(z)\le C/(1+|z|^2)\) 给右端至多为路长的常数倍。有限段用三角，故中式和长至多 \(4b\) 的坐标树路也满足同一上端。

记 \(d_B\) 为盒内外差，\(J_l=d_B^*\sigma_l\) 取最小二范实二链。令 \(\Sigma\) 为这些二链的列矩阵。关键是一致比较
\[
                  \Sigma^t\Sigma\le C J^t GJ.                     \tag{G3}
\]
证明如下。盒内一链 \(a\) 先减去梯度使 \(d_B^*a=0\)。在这一步 \(d_Ba\) 及 \(\langle Jc,a\rangle\) 不变。此时
\(\|a\|_2\le Cb\|d_Ba\|_2\)。确实，盒为四个路径图的直积，\(d_B^*d_B+d_Bd_B^*\) 的混合项因交错符号抵消，每个方向分量为一个一维边拉普拉斯和另三维顶点拉普拉斯的和。边拉普拉斯是对角二、邻项负一的 \(2b\) 阶矩阵，最小值 \(4\sin^2(\pi/(4b+2))\)。这也说明无旋一链皆为梯度，故所有 \(Jc\) 均可填。

把 \(a\) 沿每轴按顶点镜面反射到三倍盒，折回时逆边带负号。每张面折回为原面或逆面，故一链及其旋度的二范都只增常数倍。在顶点取等于一于 \(B\)、支撑于两倍盒的截断，边乘起点值，一阶差分 \(O(1/b)\)。所得延拓 \(\bar a\) 满足
\(\|d\bar a\|_2\le C(\|d_Ba\|_2+b^{-1}\|a\|_2)\le C'\|d_Ba\|_2\)。
全格上 \(d^*GJc=0\)，因而
\[
 \langle Jc,a\rangle=\langle dGJc,d\bar a\rangle,\qquad
 \|dGJc\|_2^2=\langle Jc,GJc\rangle .
\]
有限维对偶给 \(\|\Sigma c\|=\sup_{\|d_Ba\|\le1}|\langle Jc,a\rangle|\)，证得 G3。结果是任意相关的面误差向量 \(e\) 都有
\(\|M^{-1/2}\Sigma^t e\|^2\le C\sum_{p\subset B}|e_p|^2\)。

## 3　时间反对称的电面与平滑边界

在大盒仍以同一坐标树为准，\(F_p=\sqrt\beta\Im V_{\partial p}\)，从面标定顶点读。对一对轴向 \(\mu,\nu\) 的系数 \(a_p\)，假设支撑在 \([-3R,3R]^4\)，
\(|a_p|\le C R^{-4}\)、\(|\nabla_\mu a_p|\le C R^{-5}\)。有
\[
                \|F(a)\|_{L^2}\le C(R^{-2}+\sqrt{R/\beta}).        \tag{G4}
\]
这里系数确定。把 \(\mu\) 当时间，按该方向在含支撑的开弧上定时间规。留真实点规投影于余弧。两层空间原场按时间键对齐后写成 \(X_0,X_1\)，本节简写为 \(X,Y\)，与主图变量无关。对空间 \(\nu\) 边 \(e=(x,y)\)，\(S_x(X)\) 为该层空间原点到 \(x\) 的坐标树路积，记 \(O_x(X)=\operatorname{Ad}_{S_x(X)}\)。置
\[
 D_e(X,Y)=\sqrt\beta\Im(Y_e X_e^{-1}),\quad
 h_c(X,Y)=\tfrac12\sum_e c_e(O_x(X)+O_x(Y))D_e(X,Y).
\]
按所选面方向可整体变号。\(h_c(Y,X)=-h_c(X,Y)\)。以根的时间轴作共同标架，\(O_x(X)D_e\) 恰是先时间后空间的同面读数。交换原树路的轴序只付有界只 \(O(R)\) 矩形。相邻两层的 \(O_x\) 差用三只单位宽矩形。由四阶矩和 Hölder，将 \(F(a)\) 换为 \(\sum_t h_{a_t}(X_t,X_{t+1})\) 的二范误差至多 \(C\sqrt{R/\beta}\sum |a_p|\)。

先证同一步
\[
       E|h_c|^2\le C\left(\sum_e c_e^2+(R/\beta)(\sum_e|c_e|)^2\right).
                                                                    \tag{G5}
\]
沿 [Transport T3](../physical-tube288/Transport.md) 的高斯特征改权，
\(z=X+Y+\xi/\sqrt\beta\)，\(\xi\) 是独立标准四元数高斯。令
\[
 L(X,z)=\sqrt\beta\sum_e c_e O_x(X)\Im((z_e-X_e)X_e^{-1}).
\]
条件于两端，\(L(X,z)-L(Y,z)\) 的均值为 \(2h_c\)。同侧 Gram 与 \(PT^{N-1}\ge0\) 取迹给 \(E\langle L(X,z),L(Y,z)\rangle\ge0\)。故
\(4E|h_c|^2\le E|L(X,z)+L(Y,z)|^2\)。右端的噪声方差至多 \(C\sum c_e^2\)，条件均值是 \(\sum c_e(O_x(X)-O_x(Y))D_e\)。上面的相邻层四阶矩估计给 G5。这样对随机空间框架没有使用确定系数的 L1。

固定 \(c\) 的一实分量，核 \(K=Th_c\) 逐点相乘，满足 \(K^*=-K\)。相隔 \(j\ge1\) 步的交乘期望为
\[
 Z^{-1}\operatorname{Tr}(K T^{j-1} K PT^{N-j-1})\le0 .
\]
迹的相反数是 Hilbert–Schmidt 范数平方除以 \(Z\)，因为 \(P\) 与 \(T\) 对易。此处在同一开弧内读所有时间步，投影只插于余弧。故长 \(m\le 7R\) 的常权时间段和二范至多 \(\sqrt{m E|h_c|^2}\)。对时变权 \(a_t\) 从末端补零，用前缀和及差分 \(c=a_t-a_{t+1}\)。每份 \(c\) 有 \(O(R^3)\) 个大小 \(O(R^{-5})\) 的分量。至多 \(CR\) 份的总二范由 G5 至多
\(CR\sqrt R(R^{3/2}R^{-5}+\sqrt{R/\beta}R^3R^{-5})\le C(R^{-2}+\beta^{-1/2})\)。
加上框架误差得 G4。不同时间的不同权重没有直接套交乘非正。

## 4　辅助框架及其微分

在 \(\Lambda=[-4R,4R]^4\) 上取步长 \(4R,2R,\ldots,1\) 的嵌套直角网格。粗点初值 \(\Theta_x=T_x\)。从步长 \(h\) 细分至 \(h/2\) 时，在父胞每个新点 \(x\) 令
\[
 \Theta_x=\sum_i w_i(x)\Theta_i P_{ix},
\]
\(i\) 枚举父角，\(w_i\) 是普通多重线性权，\(P_{ix}\) 沿固定轴序由 \(i\) 到 \(x\)。共面时零权消去不在共面的父角。全程 \(|\Theta_x|\le1\)，旧值保持。取光滑等变的径向函数 \(\eta(q)=q\,f(|q|^2)\)，\(|\eta|\le1\)，在 \(|q|\ge1/2\) 为 \(q/|q|\)，在单位球一、二阶导数有界，置 \(H_x=\eta(\Theta_x)\)。

对每个固定 \(q\ge2\) 有
\[
 \begin{split}
 \|H_x U_{xy}-H_y\|_q&\le C_q\beta^{-1/2},\\
 \|H_x-T_x\|_q&\le C_q\,\delta,\qquad
     \delta=\log^2(2R)\sqrt{R/\beta},\\
 \|1-|H_x|^2\|_q&\le C_{q,m}\beta^{-m}\quad(m\text{ 固定}).         \tag{G6}
 \end{split}
\]
首式中 \(x,y\) 是细格邻点。写 \(\delta_h\) 为各步长 \(h\) 直边 \(\|\Theta_xP_{xy}-\Theta_y\|_q\) 的最大值。初值 \(\delta_{4R}\le C_q\sqrt{R/\beta}\) 由轴序换位。对新邻点 \(x,y\)，先把 \(P_{ix}P_{xy}\) 变为 \(P_{iy}\)，付至多三只最长边 \(\le h\) 矩形。比较两点的权差，只在移动轴将父角配对，相对步长为 \(1/2\)，每对中把父边移过其余段又付至多三只矩形。故
\(\delta_{h/2}\le\frac12\delta_h+C_q\sqrt{h/\beta}\)，迭代到一并用 \(\eta\) 的 Lipschitz 即得。每个 \(\Theta_x\) 还是事前确定的路径概率平均。每路总长 \(O(R)\)，直段 \(O(\log(2R))\)，任一前缀改为同终点的坐标树路只需 \(O(\log^2(2R))\) 个矩形。每段交换都留在 \(\Lambda\)，因为各轴步的内部先后次序保持。故每路及其前缀与对应树路之差的 \(q\) 范至多 \(C_q\delta\)。这给第二式，同样适用于 \(\Theta\)。若 \(|\Theta_x|<1/2\) 则 \(|\Theta_x-T_x|\ge1/2\)，用任意固定高阶矩和 \(R^6\le\beta\) 得末式。无需同时假设整盒都在小场。

对单位纯虚颜色 \(E\)，定义沿正边 \(e=(x,y)\) 的左乘方向
\(n_x=\overline H_x E H_x,\ t_x=T_x^{-1}E T_x\)。梯度和散度用原边乘积圆球度量。则
\[
 \|n_x-t_x\|_2\le C\delta,\qquad
 |\nabla n_x|+|\nabla t_x|\le CR,\qquad
 \|\operatorname{div}_{e} n_x\|_2\le C R\delta,\quad
                  \operatorname{div}_{e}t_x=0.                     \tag{G7}
\]
梯度上端由路径总长。为核对散度，若一条平均路在 \(e\) 正走或反走，沿 \(U_e\mapsto e^{sA}U_e\) 的导数贡献为
\(\pm (P A P^{-1})P_{\rm end}\)，\(P\) 为该次走到 \(x\) 的前缀，反走时取该逆步之后。用 G6 前缀估计，把 \(P,P_{\rm end}\) 换成 \(T_x\) 每次二范支付 \(C\delta\)。再将复合函数 \(q\mapsto\overline{\eta(q)}E\eta(q)\) 的微分从 \(\Theta_x\) 换到 \(T_x\)，同样每次支付 \(C\delta\)。剩下的导数是有向次数的平均乘 \([t_x,A]\)，与 \(A\) 正交。对三个 \(A\) 求迹得到 G7。原树若读此边，只会在末步逆读，向量场就是右乘固定方向，对该边 Haar 散度仍为零。

用任意确定实边权 \(u\) 记两种乘积场为 \(Z_H=(u_e n_x)_e,\ Z_T=(u_e t_x)_e\)。所需换场估计为
\[
 \|\sqrt\beta(Z_H-Z_T)S\|_2
 \le C\{(\delta+R/\sqrt\beta)\|u\|_{\ell^2}
          +\beta^{-1/2}R\delta\|u\|_{\ell^1}\}.                    \tag{G8}
\]
这里不能把依赖全场的系数视作确定。对光滑场 \(Z\)，两次分部给
\[
 E|\operatorname{div}Z-\beta ZS|^2
 =E\left[\sum_{ij}\nabla_i Z^j\nabla_j Z^i+
             \operatorname{Ric}(Z,Z)+\beta\nabla^2 S(Z,Z)\right].
\]
确实先把带权散度移到另一因子的负梯度上，再对 \(\nabla_j\nabla_i Z^j\) 移一次带权导数，换序项为 Ricci，权的一阶项消去，只余 Hessian。乘积 Ricci 为二倍度量。每边只入六面，每面四边，故 \(|\nabla^2 S(Z,Z)|\le C|Z|^2\)。对首项用平方和，代 \(Z=Z_H-Z_T\) 与 G7，再加回散度，即得 G8。

## 5　逐面作用导数与整盒得分

以 \(p\subset B\) 为单位面源。取 \(\chi\) 光滑，在单位立方为一，在两倍立方外为零，
\[
 v_p=\chi(\cdot/R)(G*\mathbf1_p),\qquad
 u_p=d^*v_p,\qquad \psi_p=\mathbf1_p-\Delta v_p .
\]
\(\mathbf1_p\) 表带方向的单位二链。对距源 \(r-1\) 的边或面，
\(|u_p|\le Cr^{-3},\ |du_p|\le Cr^{-4}\)，故
\(\|u_p\|_{\ell^1}\le CR,\ \|u_p\|_{\ell^2}\le C,\ \|du_p\|_{\ell^1}\le C\log(2R)\)。
\(\psi_p\) 只在 \(R-2\le|x|_\infty\le2R+2\) 非零，系数及一阶差分满足 G4。对任意实一链 \(A\) 有
\[
              (dA)_p=(dA)(du_p)+(dA)(\psi_p),                    \tag{G9}
\]
因为 \(d^*d u_p=d^*\Delta v_p\)。配对不越过局部提升范围。

取 \(A_e=\sqrt\beta\Im V_e\)，再取
\(A'_e=\sqrt\beta\Im(H_xU_e\overline H_y)\)。令 \(F'_f\) 为从面标定点 \(z\) 出发的原和乐用 \(H_z\) 共轭后取虚部乘 \(\sqrt\beta\)，即使 \(H_z\) 非单位也用 \(\overline H_z\)。有
\[
 \|F_f-(dA)_f\|_2\le Cb/\sqrt\beta \ (f\subset B),\quad
 \|F'_f-F_f\|_2\le C\delta,\quad
                 \|F'_f-(dA')_f\|_2\le C/\sqrt\beta .             \tag{G10}
\]
第一式逐项由原树矩和四元数二阶余项。第二式因虚部在左右共轭下只读原虚部，用 G6 和原面四阶矩。第三式在四角皆单位时同样展开，G6 给各边弦差四范 \(O(\beta^{-1/2})\)，个别非单位的例外以确定上端 \(C\sqrt\beta\) 和 G6 高阶稀有界支付。

原作用对 \(Z_H\) 的一次导数在各面可冻结当前框架。四角皆单位时，正读将 \(E\) 插在边前，逆读插在逆步后并变号。把插入色沿面前缀移回 \(E\)，二范误差至多为 \(C/\sqrt\beta\) 乘该插入的权重绝对值，用 G6 和原面四阶矩。例外如上。因此
\[
       \|\sqrt\beta Z_H(u_p)S-(F')^{E}(du_p)\|_2\le CR/\sqrt\beta.
\]
由 G8，原树场替换此场也只付 \(CR/\sqrt\beta\)，因为 \(\delta\le CR/\sqrt\beta,\ R\delta\le C\)。再以 G10 换 \(dA'\)，用 G9，把 \(dA'(\psi_p)\) 按 G4、G10 估计，最后把源处 \(dA'\) 换回 \(dA\)。得到
\[
       \|\sqrt\beta Z_T(u_p)S-(dA)_p^E\|_2
                \le C(R^{-2}+R/\sqrt\beta).                        \tag{G11}
\]
G8 和 G11 只用真实非条件原场。这里辅助框架不参与原盒换元。

对基本圈 \(i\) 取 \(u_i=\sum_{p\subset B}\sigma_i(p)u_p\)，在 \(B\) 的所有边上精确为 \(GJ_i\)。树边 \(A\) 为零，故 \(Y=\Sigma^t d_B A\)。记 \(r_{ic}=\sqrt\beta Z_T^{c}(u_i)S-Y_{ic}\)，由 G3、G11
\[
                       E|M^{-1/2}r|^2\le Cb^4(R^{-4}+R^2/\beta).
                                                                    \tag{G12}
\]
以下 \(s_l=\beta^{-1/2}L_l\log p_o(W)\)，\(p_o\) 为 \(W\) 的条件 Haar 密度，\(L\) 表左乘导数。令 \(P_y=[0\to y]\)，\(C_{il}=\langle J_i,G P_{y_l}\rangle\)。对 \(W_l\) 的实际左乘系数为
\[
 M_{il}E+C_{il}(I-\operatorname{Ad}_{W_l})E
\]
（标量矩阵元乘颜色）。树路读出的前缀只有一与 \(W_l\)，以 \(P_x+l-P_y\) 合并常数项即得。它是常数左乘场加常数右乘场，故对 \(W\) 的 Haar 散度也为零。由 G7，原边散度同样为零。先在原边后在 \(W\) 分部，得到
\[
      M s+Y=-E[r\mid W,\mathcal E]
          -\sum_l C_{\cdot l}\otimes (I-\operatorname{Ad}_{W_l})^t s_l.
                                                                    \tag{G13}
\]
记录不读求导边。每个有限体积的条件密度光滑严格正，可先给其余全部原边再混合。

给全部非弦原边时，\(W_l\) 只对对应原弦作固定左右乘。完整条件得分 \(\hat s_l\) 等于该原边 \(-\sqrt\beta L_l S\) 的正交搬运，其 \(q\) 范由六面及 L1 一致有界。投影到 \((W,\mathcal E)\) 得 \(s_l\)。对任意块矩阵函数 \(D_l(W_l)\)，
\[
 \xi_l=D_l(W_l)^t\hat s_l+
       \beta^{-1/2}\operatorname{div}_{W_l}D_l(W_l)
\]
给除第 \(l\) 根弦外所有原边后的均值为零，散度逐列取。若 \(l,j\) 无共面，\(\xi_j\) 不读第 \(l\) 根弦。故对确定线性映射 \(K_l\)，
\[
        E|\sum K_l\xi_l|^2\le C\sum_l E|K_l\xi_l|^2                \tag{G14}
\]
由每弦只有常数个共面邻居即得。只在投影前作此估计。取 \(D_l=I-\operatorname{Ad}_{W_l}\)，其散度为零，且 \(\|\xi_l\|_2^2\le C b/\beta\)。G2 给 \(\|M^{-1/2}C_{\cdot l}\|^2\le Cb\)。由收缩和 G12–14，
\[
           E|M^{-1/2}(Ms+Y)|^2
                  \le C\{b^4(R^{-4}+R^2/\beta)+b^6/\beta\}.       \tag{G15}
\]

## 6　逐弦处理主图割点

记 \(w_l=\exp z_l,\ z_l=x_l/\sqrt\beta,\ |z_l|<\pi\)，指数映射微分在左乘标架中为 \(P(z_l)\)，\(j(z)=(\sin|z|/|z|)^2\)。主图有
\[
 q_o(x)=(2\pi^2)^{-k}\beta^{-3k/2}p_o(w)\prod_l j(z_l),\qquad
 \nabla_l\log q_o-s_l=(P(z_l)-I)^t s_l+\nabla_{x_l}\log j(z_l).
\]
\(k\le Cb^4\) 为弦数。指数的径向和横向比例给 \(\|P\|\le1,\ \|P-I\|\le C|z|\)。注意精确的散度恒等式
\[
        \beta^{-1/2}\operatorname{div}_{W_l}(P-I)
                              =\nabla_{x_l}\log j(z_l).
\]
因为 \(P\) 的每一列恰为 \(z_l\) 坐标向量的推前，Haar 体积元为常数乘 \(j(z_l)\,dz_l\)。于 \(|z_l|=\pi-\varepsilon\) 截断再分部，单弦球面面积为 \(O(\varepsilon^2)\)，向量场有界，在每个有限格上条件密度有界，故极限无边界项。

对单弦的无条件 Haar 密度 \(\rho_l\)，任意方向的 \(|\nabla\log\rho_l|\le 6\beta\)，先给其余原边再混合即可。若 \(\theta(w)\ge\pi/2\)，半径 \(1/\beta\) 的球内密度下端为 \(e^{-6}\rho_l(w)\)。球质量由 A4 尾界至多 \(Ce^{-c\beta/b}\)，球体积下端 \(c\beta^{-3}\)，故 \(\rho_l(w)\le C\beta^3 e^{-c\beta/b}\)。在 \(\theta\le\pi/2\) 时 \(|\nabla_{x_l}\log j|\le C|x_l|/\beta\)，其余处 \(\int|\nabla_z\log j|^2 j\,dz<\infty\)。于是
\[
 E|\nabla_{x_l}\log j(z_l)|^2\le C b/\beta^2,\qquad
 E|\log j(z_l)|\le Cb/\beta .
\]
只用单弦尾界，没有乘上随整盒维数指数增长的常数。每个有限格上 \(\sqrt{q_o}\) 在每个球边界有零迹，延零属于 \(H^1\)。

对 \(D_l=P-I\) 用 G14，\(\|\xi_l\|_2^2\le C b/\beta\) 由四阶矩和上式成立。令 \(K_l\) 是 \(M^{1/2}\) 的第 \(l\) 块列，\(\|K_l\|^2=M_{ll}\le Cb\)。条件投影即给
\[
 E|M^{1/2}(\nabla\log q_o-s)|^2\le C b^6/\beta.
\]
又 \(|\theta-\sin\theta|\le C|\theta|^3\) 和 G2 给
\(E|M^{-1/2}(X-Y)|^2\le C b^7/\beta^2\)。代入 G15 得 G1 的 Fisher 上端。高斯对数 Sobolev 界在标准坐标应用后保留 \(M^{1/2}\) 的梯度，系数 \(1/2\)，不另乘 \(\|M\|_{\rm op}\)。熵链式法则和第 1 节的树独立性给 G1。普通 Fisher 由 G2 也受控。

## 7　群参考、读数与副本

取 [Joint A3](../physical-tube288/Joint.md) 的群参考
\[
 k_{\beta,M}\propto\exp\{-\tfrac\beta2[(\Im w)^t M^{-1}\Im w
                                      +\sum_l(1-\Re w_l)^2]\}.
\]
设 \(\mathfrak e=b^4(R^{-4}+R^2/\beta)\)。有
\[
 \begin{split}
 E D(p_o\Vert k_{\beta,M})&\le C\mathfrak e,\\
 E\{D(p_o\Vert k_{\beta,M})+D(k_{\beta,M}\Vert p_o)\}
 &\le C b^5\mathfrak e (1+\log_+(1/\mathfrak e)).                \tag{G16}
 \end{split}
\]
第二式是单独的粗界，不能用 G1 的同一增长范围宣称逆向熵趋零。

验证归一化时改用 \(y_l=\sqrt\beta\Im w_l\) 的两个半球。设 \(\mathsf Y\sim N(0,M)\)，归一化常数除以
\((2\pi^2)^{-k}\beta^{-3k/2}(2\pi)^{3k/2}\sqrt{\det M}\)
后精确等于 \(Z_*=E\prod_l a(\mathsf Y_l)\)，其中 \(u=|y|^2/\beta\)，
\[
 a(y)=\mathbf1_{u<1}
 \frac{\exp[-\beta(1-\sqrt{1-u})^2/2]+\exp[-\beta(1+\sqrt{1-u})^2/2]}{\sqrt{1-u}} .
\]
在 \(u\le1/4\) 有 \(e^{-C|y|^4/\beta}\le a(y)\le e^{C/\beta}\)，上界用 \(Cu-c\beta u^2\le C'/\beta\)。在其余域 \(a\) 的 Lebesgue 积分 \(\le C\beta^{3/2}e^{-c\beta}\)。G2 给任一子表的高斯边际密度上界 \(C^{\#\text{子表}}\)。按大域分量集合求和，上端 \(Z_*\le(e^{C/\beta}+C\beta^{3/2}e^{-c\beta})^k\)。下端限制所有 \(u\le1/4\)，概率损失 \(\le C b^4 e^{-c\beta/b}\)，再对条件高斯期望用 Jensen 和 \(E\sum|\mathsf Y_l|^4\le C b^6\)，得
\(|\log Z_*|\le Cb^6/\beta\)。主图比较中的
\(E|X^t M^{-1}X-Y^tM^{-1}Y|\le C b^6/\beta\)
由 G2、\(E|X|^2\le Cb^5\) 和第 6 节的三阶差给出。
另有 \(E\beta\sum(1-\Re W_l)^2\le C b^6/\beta\)。配合雅可比对数和 G1 得 G16 首式。

为核对逆向粗界，设 \(t^2=\beta\sum_l\theta(w_l)^2,\ D_o=E[t(W)^2\mid\mathcal E]\)。原多弦条件对数密度的 Hessian 下端为 \(-C\beta I\)，同 G8 的六面计数，混合时增加非负方差。峰值处在各块半径 \(\beta^{-1/2}\) 的球积积分，得
\(\sup p_o\le C^k\beta^{3k/2}\)。反向延长等长测地段，把任一点 \(h\) 当中点，有
\(p_o(w)\ge p_o(h)^2 C^{-k}\beta^{-3k/2}e^{-C\beta\operatorname{dist}(w,h)^2}\)。
在 \(t(h)^2\le2(1+D_o)\) 内选密度达到该球平均的 \(h\)，球质量至少一半，体积至多
\((C/\sqrt\beta)^{3k}e^{2(1+D_o)}\)，后式由积分 \(e^{-t^2}\) 给出。G2 和 \(3\sum_l\log M_{ll}\) 的行列式上端给
\[
 L=|\log(p_o/k_{\beta,M})|\le C(b^5+D_o+t^2).
\]
树路尾界和 Jensen 给 \(E e^{cD_o/b^5}\le C\)。在群参考下也有 \(\int k_{\beta,M} e^{c t^2/b^5}\le C\)。在 \(a(y)\) 的正半球小域乘上的权至多 \(e^{C c |y|^2/b^5}\)，其余项仍有 \(e^{-c'\beta}\) 的积分上端，取 \(c\) 充分小。将该正二次权先吸收入高斯，因 \(\operatorname{Tr} M\le C b^5\)，新归一化比有常数上端且协方差下界保持，故上述子表估计仍适用。于是 \(E\int(p_o+k_{\beta,M})e^{c'L/b^5}\le C\)。对 \((p_o-k_{\beta,M})\log(p_o/k_{\beta,M})\) 用 [Joint §5](../physical-tube288/Joint.md) 的平方根差截断，阈值取 \(C b^5(1+\log_+(1/\mathfrak e))\)，尾部支付 \(C b^5 e^{-cT/b^5}\)，得到 G16。

对群比较律追加独立 \(T_x\) 后可重建原盒，任意可测读数的数据处理仍成立。对给同一记录后独立抽取的 \(m\) 份内部，正向熵上端乘 \(m\)。同样适用于预定的分离盒，要求各自放开区互不交且无共面作用，记录只给共同剩余边。A13 的有序字可整张推送，重边复用同一输入。G1 本身没有把任意增长字替换为一阶高斯的结论。固定字、固定私有边的 A13–15 保留原范围，见下文补充。

