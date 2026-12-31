# 固定格盒原边对真实远场的互信息与联合极限

本节是独立的定量加强。用 [Local 的 L1、L2](Local.md) 和 [T3 的一步正核](Transport.md)，其余估计在此证明。四维 `SU(2)` 普通周期 Wilson 场，作用为
\(S=\sum_p(1-\operatorname{Re}U_p)\)，实部为半迹，每个正面计一次，逆边读共轭，密度正比于 \(e^{-\beta S}\)。令 \(\beta,N_{\min}\to\infty\)，无需周期奇偶或长宽比例。下述估计都在普通圆平均。

## 1　结论

在局部提升的 \(\mathbb Z^4\) 中固定顶点盒 \(B=[-b_0,b_0]^4\)，\(U_B\) 是两端在盒内的**全体原边**。取充分大的整数 \(R\ge4(b_0+3)\)，
\[
  R\le\beta^{1/6},\qquad N_{\min}\ge32R.
\]
以 \(\mathcal E\) 表示一个真实外部记录，可给出所有不完全落入 \([-4R,4R]^4\) 的原边，也可取其任一子 \(\sigma\) 代数。记
\[
            \epsilon_R=R^{-3/2}+R^{3/2}/\sqrt\beta .
\]
则
\[
      I(U_B;\mathcal E)\le C_B\epsilon_R^2.                         \tag{A1}
\]
若已给定的记录距盒为 \(D\to\infty\)，取 \(R\asymp\min(D,N_{\min},\beta^{1/6})\)，前式至多
\(C_B(D^{-3}+N_{\min}^{-3}+\beta^{-1/2})\)。本节常数可依赖固定盒，未取盒长趋于无穷的统一估计。

从原点沿固定坐标序走到 \(x\)，记树运输为 \(T_x\)。树外正边 \(e=(x,y)\) 共 \(k_0\) 根，
\[
 W_e=T_xU_eT_y^{-1},\quad
 J_e=[0\to x]+[e]-[0\to y],\quad
 C_{ef}=\langle J_e,G_4 J_f\rangle,\qquad M=C\otimes I_3 .
\]
树路按有向边计数，\(G_4=(8I-\operatorname{Adj})^{-1}\) 是全空间格林核，逐坐标作用。各 \(J_e\) 有私有树外边，故 \(M>0\)。令 \(X_e=\sqrt\beta\log W_e\) 取主对数，割点为零测集。以 \(q_o\) 表示 \(X\) 给记录后的欧氏密度，\(\phi_M\) 表示协方差为 \(M\) 的中心高斯密度。有
\[
  E\int q_o\,|\nabla\log(q_o/\phi_M)|^2
      + E D(q_o\Vert\phi_M)\ \le C_B\epsilon_R^2 .                 \tag{A2}
\]
积分按平方根的弱导数解释。记录后，所有非根顶点的 \(T_x\) 仍是相互独立的概率 Haar，且与 \(W\) 独立。于是全盒模型可直接用独立的树运输和 \(\exp(X_e/\sqrt\beta)\) 重建，\(X\sim N(0,M)\)。A2 对此模型有正向熵的数据处理推论。

若求双向熵，在群上比较。对概率 Haar 定义光滑正密度
\[
  k_{\beta,M}(w)=Z^{-1}e^{-\beta Q(w)},\qquad
  Q(w)=\tfrac12(\operatorname{Im}w)^t M^{-1}(\operatorname{Im}w)
                  +\tfrac12\sum_e(1-\operatorname{Re}w_e)^2.
\]
记 \(p_o\) 为 \(W\) 的条件群密度，\(k=k_{\beta,M}\)，有
\[
 \begin{split}
  E D(p_o\Vert k)&\le C_B\epsilon_R^2,\\
  E\{D(p_o\Vert k)+D(k\Vert p_o)\}
    &\le C_B\epsilon_R^2\bigl(1+|\log\epsilon_R|\bigr).             \tag{A3}
 \end{split}
\]
A3 对树运输取独立 Haar 后的整盒及其任意可测读数仍真，比较律也作相同读数。主对数的支持有界，直接把 A2 的两个参数倒置会给无穷大。

## 2　树规的细长矩形估计

记录后可在盒内任意非根顶点独立作点规变换。它们保持 \(W\) 不变，对各 \(T_x\) 分别作任意右乘。按群平均即得第 1 节的精确独立性。以下在更大盒内用同一坐标树，写 \(V_e=T_xU_eT_y^{-1}\)，树边自动为一。

需要对距根 \(r-1=|x|_\infty\) 的一根边证明
\[
       \|1-V_e\|_{L^q}\le C\sqrt{qr/\beta}\quad (q\ge1,\ r\le 4R).
                                                                    \tag{A4}
\]
在树圈中将该步移过其后的各坐标段，至多用三只宽一格、长 \(\le Cr\) 的矩形。对每只矩形把宽一格的方向作时间。设 \(F\) 为长直路积的任一实坐标，在相邻对齐两层上读 \(F(X),F(Y)\)，时间规中这四个坐标差的欧氏范恰为所需矩形的弦距。

用 [Transport §2](Transport.md) 的逐边延拓
\(J(z)=2z/(1+|z|^2)\) 除以常数 \(c_\beta=1+O(1/\beta)\)，使
\(E J(u+\xi/\sqrt\beta)=c_\beta u\) 对单位 \(u\) 成立。常数由正交对称性和有界二阶导数得到。因路内无重边，延拓 \(f\) 无偏，且 \(f(H+\xi/\sqrt\beta)\) 对标准独立高斯 \(\xi\) 的 Lipschitz 常数至多 \(C\sqrt{r/\beta}\)，逐边求导时其余因子的积至多 \(c_\beta^{-Cr}\le C\)。置
\[
 Z_*=X+Y+\xi/\sqrt\beta,\quad
 G_X=F(X)-f(Z_*-X),\quad G_Y=F(Y)-f(Z_*-Y).
\]
在 [T3](Transport.md) 的同一个高斯特征上，给原函数乘任意同侧函数再与正半定余弧取迹，故两端同一实函数的交乘期望非负。对 \(\sinh(sG_X)\) 给
\[
 E\cosh(2s(F(X)-F(Y)))\le E\cosh(s(G_X-G_Y))
      \le E\cosh(s(G_X+G_Y))\le e^{Cs^2r/\beta}.
\]
首步按 \(X,Y\) 条件 Jensen，末步因和式给定两层后中心化且为高斯的 Lipschitz 函数。具体地，再取独立 \(\xi'\)，用 Jensen 把中心化改为两个样本之差，沿 \(\xi\cos t+\xi'\sin t\) 在 \([0,\pi/2]\) 积分该差，再用 Jensen。每个 \(t\) 上位置与速度为独立标准高斯，因此 Lipschitz 常数 \(L\) 付 \(e^{\pi^2s^2L^2/8}\)。这证明 A4。此法同样适用于无偏延拓的同端路径平均（每条路无重复无向边，路长至多 \(C_0\beta\)），\(r\) 可换成占用率平方和乘固定常数。

尤其在固定盒中，\(E e^{c_B\sum|X_e|^2}\le C_B\)。下文设 \(A_e=\sqrt\beta\operatorname{Im}V_e\)，\(F_p=\sqrt\beta\operatorname{Im}V_{\partial p}\)，每个面从其标定顶点起读。由 [L1](Local.md) 或 A4 的宽一格证明，
\[
      \|F_p\|_4\le C,\qquad \|F_p-(dA)_p\|_2\le Cr/\sqrt\beta.    \tag{A5}
\]
第二式将单位四元数积减去一次展开，余项至多各因子弦距和的平方。对任意个因子也有同一确定界，由逐个前缀与一之差的三角上界可得。

## 3　四维截断与边界余项

以下外差 \(d\) 按正向格胞取，\(d^*\) 为计数测度伴随，\(\Delta=d^*d+dd^*\) 逐方向为 \(8I-\operatorname{Adj}\)。对固定一条基本圈 \(J_i\)，选固定有限二链 \(\sigma\) 满足 \(d^*\sigma=J_i\)。取光滑 \(\chi\) 在单位立方上为一，在两倍立方外为零，置
\[
 v=\chi(\cdot/R)(G_4*\sigma),\qquad u=d^*v,\qquad
 \psi=\sigma-\Delta v.
\]
有
\[
 \begin{split}
 |u_e|&\le Cr^{-3},\qquad |(du)_p|\le Cr^{-4},\\
 \operatorname{supp}\psi&\subset\{R-2\le |x|_\infty\le2R+2\},\qquad
               |\nabla_\mu\nabla_\nu\psi|\le CR^{-6}.               \tag{A6}
 \end{split}
\]
这里 \(\nabla\) 是任一单位坐标差分。为核对衰减，\(G_4\) 的 \(j\) 阶差分 Fourier 乘子在原点外光滑，在 \(|p|\asymp h\le1\) 有 \(a\) 阶导数界 \(C_a h^{j-2-a}\)。作光滑二幂分解，在最大位移坐标分部 \(m>2+j\) 次，单档逆变换至多 \(C h^{2+j}(1+h|x|)^{-m}\)。求和得 \(C_j(1+|x|)^{-2-j}\)，\(0\le j\le4\)。再用差分乘积法则得 A6。对每只固定基本圈 \(J_l\)，
\(\langle J_l,u\rangle=C_{li}\) 精确成立，因截断在圈及其邻域恒为一。

由 \(d^*d u=d^*\Delta v\) 得到准确的实线性恒等式
\[
    \sqrt\beta\operatorname{Im}W_i
        = A(J_i)=(dA)(du)+(dA)(\psi).                              \tag{A7}
\]
记号 \(A(J)\) 表边配对，面配对同理。第一等号使用树边 \(A=0\)。边界项满足
\[
                 \|(dA)(\psi)\|_2\le C(R^{-3/2}+R/\sqrt\beta).
                                                                    \tag{A8}
\]
对 \(\mu\nu\) 面在自身两轴按矩形前缀作两次离散求和分部。前缀从坐标 \(-3R\) 起，另两坐标固定。每个矩形前缀和的系数为 \(\psi\) 在这两轴的混合差分，共 \(O(R^4)\) 项，故系数绝对值和至多 \(CR^{-2}\)。一个前缀和即 \(A\) 沿该矩形有向边界的和。它与 \(\sqrt\beta\operatorname{Im}H_{\rm rect}\) 的二范差至多 \(CR^3/\sqrt\beta\)，因边界长 \(O(R)\)，逐根用 A4 的四范再应用 A5 的确定余项。由 [L2](Local.md)，矩形主项二范至多 \(C\sqrt R\)，故得 A8。这里取的是局部树规内真实有序积，树规的共轭不改变弦距。若只用 [Transport T4](Transport.md) 的直路面积界，可将 A8 和后续 \(\epsilon_R\) 中的 \(R^{-3/2}\) 改为 \(R^{-1}\)，仍足以证所有无速率极限。

## 4　条件密度的李导数

在每根树外边的群上令 \(L_a\) 为沿单位纯虚四元数左乘的导数，令 \(a\) 同时索引边和颜色，实维数 \(d_0=3k_0\)。先给定树外边以外的所有原边。在此条件下它们到 \(W\) 的变换只是逐边固定的左右乘法。条件对数密度的测地 Hessian 下界为 \(-C_B\beta I\)，因为每根原边只邻接六张面，每个面项的二阶导数一致有界。互相共面的树外边也包括在内。混合回 \(\mathcal E\) 时，沿任一测地线，对数密度二阶导数为重加权的原二阶导数均值加一阶导数的方差，下界保持。密度严格正且光滑，在各个有限格上可逐次求导。

记 \(t(w)^2=\beta\sum_e \theta(w_e)^2\)，\(D_o=E[t(W)^2\mid\mathcal E]\)。有
\[
 \begin{split}
 |\log(\beta^{-d_0/2}p_o(w))|&\le C(1+D_o+t(w)^2),\\
 |s_o(w)|^2&\le C(1+D_o+t(w)^2),\qquad
        s_{o,a}=\beta^{-1/2}L_a\log p_o .                         \tag{A9}
 \end{split}
\]
确实，在峰值处按 Hessian 下界在半径 \(\beta^{-1/2}\) 球积分得 \(\sup p_o\le C\beta^{d_0/2}\)。从任一点沿梯度方向走长度 \(|\nabla\log p_o|/(C\beta)\)，得到
\(|\nabla\log p_o|^2\le C\beta\log(C\beta^{d_0/2}/p_o)\)。沿任意测地线用正反两侧的中点界可得
\[
   p_o(w)\ge c\beta^{-d_0/2}p_o(h)^2
                       e^{-C\beta\operatorname{dist}(w,h)^2}.
\]
在 \(t(h)^2\le2(1+D_o)\) 内取密度至少达到球平均的一点，球的质量至少一半，体积至多 \(C\beta^{-d_0/2}(1+D_o)^{d_0/2}\)。代入即得 A9。由 A4 和 Jensen，\(E e^{cD_o}\le C\)，故 \(s_o(W)\) 的四范一致有界。

对第 \(i\) 个圈和单位颜色 \(E_c\)，以上节 \(u\) 在原边上作向量场 \(Z\)，即在每根正边 \((x,y)\) 以 \(u_e T_x^{-1} E_c T_x\) 左乘微分。全部被微分的原边都在未给定的内部。树路无重边，\(|\operatorname{div} Z|\le C\sum|u_e|\le CR\)，散度相对原边乘积 Haar。记 \(Y=\sqrt\beta\operatorname{Im}W\)。则
\[
          \|\sqrt\beta\,ZS-Y_{ic}\|_2\le C\epsilon_R.             \tag{A10}
\]
具体地，微分某个闭圈时可在当前场值冻结树框架。正读将颜色插在该边之前，逆读插在该逆边之后并变号。对面作用 \(1-\operatorname{Re}V_{\partial p}\) 求导时，把插入移到最前，得到 \(F_p\) 与沿前缀共轭的带符号颜色的内积。将该颜色换回 \(E_c\) 的二范误差，由 A4–5 和 Hölder 至多为每项 \(C|u_e|\sqrt{r/\beta}\)。每个半径上有 \(O(r^3)\) 根边，故
\[
 \|\sqrt\beta\,ZS-F^c(du)\|_2\le CR^{3/2}/\sqrt\beta,\qquad
 \|F^c(du)-(dA)^c(du)\|_2\le CR/\sqrt\beta.
\]
第二式用 A5–6。配合 A7–8 得 A10。这里冻结框架只用于求闭圈本身的一次方向导数，分部时仍计入 \(Z\) 系数的散度。

对任意光滑函数 \(f\)，有
\[
        Z f(W)=\sum_a B_{ic,a}(W)L_a f(W),\qquad B(1)=M.
\]
每个基本圈的树规前缀仅为 \(1\) 或该圈 \(W_l\)，因而矩阵 \(B\) 确实只依赖 \(W\)。在单位元，各色系数为 \(B_{ic,la}(1)=\delta_{ac}\langle J_l,u\rangle\)，这里 \(a\) 只计颜色。其一阶导数一致有界，因为被读的基本圈固定且圈上 \(u\) 与 \(R\) 无关。故 \(\|B(W)-M\|_4\le C/\sqrt\beta\)。

对原边和 \(W\) 变量各分部一次得到
\[
 E[\sqrt\beta\,ZS-\beta^{-1/2}\operatorname{div}Z\mid W,\mathcal E]
 =-\sum_a B_{ic,a}(W)s_{o,a}(W)
       -\beta^{-1/2}\sum_a L_a B_{ic,a}(W).                        \tag{A11}
\]
可先乘 \(f(W)\) 及任意有界外部函数再在原场分部，外部函数对 \(Z\) 恒定，无需对外部取导。由条件投影收缩、A9–10 及 \(M\) 正定，
\[
                  \|s_o(W)+M^{-1}Y\|_2\le C\epsilon_R.             \tag{A12}
\]

## 5　主对数坐标、割点和熵

主图 \(\mathcal D_\beta=\{x:|x_e|<\pi\sqrt\beta\}\) 上令 \(w=\exp(x/\sqrt\beta)\)，
\[
 q_o(x)=(2\pi^2)^{-k_0}\beta^{-d_0/2}\,p_o(w)\,J(x),\qquad
 J(x)=\prod_e\left(\frac{\sin(|x_e|/\sqrt\beta)}
                            {|x_e|/\sqrt\beta}\right)^2 .
\]
图外置零。指数映射在左乘切向标架中的导数 \(P(z)\) 满足
\(\|P(z)\|\le1,\ \|P(z)-I\|\le C|z|\) 于 \(|z|\le\pi\)，由球坐标的径向和切向比例及原点处光滑性即得。逐块使用它，
\[
  \nabla\log q_o(x)=P(x/\sqrt\beta)^t s_o(w)+\nabla\log J(x).
\]
\(\|X-Y\|_2\le C/\beta\)，因为 \(|z-\sin z|\le C|z|^3\)，且 A4 给各阶矩。由 A9，\((P-I)^t s_o\) 的二范为 \(O(\beta^{-1/2})\)。

还须控制割点附近的 \(\nabla\log J\)。在所有角距不超过 \(\pi/2\) 的区域其模至多 \(C|x|/\beta\)。在补集上原无条件群密度 \(\rho=Ep_o\) 至多 \(C\beta^{d_0/2}e^{-c\beta}\)。确实混合后的 \(\rho\) 亦满足 A9 前的中点下界，在该点半径 \(\beta^{-1/2}\) 的球内积分，左端由 A4 的无条件尾界控制。又 \(J|\nabla\log J|^2\le C/\beta\)，因为每个 sinc 因子的导数有界。图总体积为 \(O(\beta^{d_0/2})\)，故割点区域的积分指数小。每一有限格上 \(\sqrt{q_o}\) 在图边界有零迹，延零属 \(H^1\)，没有额外边界导数。至此由 A12 得 A2 的第一项。

为说明熵常数，对标准高斯 \(\gamma\) 及密度比 \(h\)，用
\(P_t h(x)=E h(e^{-t}x+\sqrt{1-e^{-2t}}Z)\)，\(Z\sim\gamma\)。高斯分部给熵的负导数为 \(\int|\nabla P_t h|^2/(P_t h)\,d\gamma\)，梯度对易及 Cauchy 使它至多
\(e^{-2t}\int |\nabla h|^2/h\,d\gamma\)。积分得到高斯对数 Sobolev 界。本处各有限格上密度比有界，平方根具有平方可积导数，可先取 \(t>0\) 平滑再从零积分，熵端点按有界收敛处理。作协方差换元即
\[
   D(q_o\Vert\phi_M)\le \tfrac12\|M\|_{\rm op}
                        \int q_o|\nabla\log(q_o/\phi_M)|^2.
\]
由树运输的条件独立性及相对熵链式法则，
\[
 E D(q_o\Vert\phi_M)=I(U_B;\mathcal E)+D(E q_o\Vert\phi_M).
\]
这给出 A1–2。

群上参考密度 \(k\) 在同一主图的密度记为 \(l_\beta\)。因
\(Q(w)\asymp\sum\theta(w_e)^2\)，
\[
 \left|\beta Q(\exp(x/\sqrt\beta))-\tfrac12 x^tM^{-1}x\right|
       \le C|x|^4/\beta,\qquad 0\le1-J(x)\le C|x|^2/\beta,
\]
比较两个未归一化指数并积分，主图上归一化常数与高斯的比为 \(1+O(\beta^{-1})\)。在小角区域
\( |\log (\phi_M/l_\beta)|\le C(1+|x|^4)/\beta\)，补集还须加 \(|\log J|\)，由上面的无条件指数尾及 \(J|\log J|\le C\) 可积。故
\(E D(p_o\Vert k)\le E D(q_o\Vert\phi_M)+C/\beta\)。

记 \(L=|\log(p_o/k)|\)，由 A9 及参考密度的二次界，
\(E\int (p_o+k)e^{cL}\le C\)。此处对 \(p_o\) 一项用 Cauchy 和 \(E e^{cD_o}\le C\)，无逐条件尾假设。对 \(a,b>0\)，
\[
 (a-b)\log(a/b)\le C(1+|\log(a/b)|)(\sqrt a-\sqrt b)^2 .
\]
按 \(L\le T\) 及余部截断，平方根差的平方积分由正向相对熵控制，故平均双向熵至多
\(C(1+T)\epsilon_R^2+Ce^{-c'T}\)。取 \(T\) 为 \(|\log\epsilon_R|\) 的充分大倍数即 A3。

## 6　固定字、独立副本与不同起点

* **一份原场的固定字。** 同一盒内任取有限只固定闭词，允许重边和逆行。先沿树搬到同一根，令 \(J^{(a)}\) 为各词的有向计数流。其主对数乘 \(\sqrt\beta\) 后，给记录的联合律在平均有界 Lipschitz 距离中趋于中心高斯，协方差为
  \[
      \langle J^{(a)},G_4 J^{(b)}\rangle I_3 .                    \tag{A13}
  \]
  允许该矩阵奇异。确实，\(J^{(a)}=\sum_e J^{(a)}(e)J_e\)，和只遍历树外边，差流若支撑在树上且无散度必为零。在树规中，词的主对数缩放后等于 \(\sum_e J^{(a)}(e)X_e+O_{L^q}(\beta^{-1/2})\)，由固定乘积展开和 A4 得到。A2 及总变差界再给 A13，平均有界 Lipschitz 误差 \(O_B(\epsilon_R)\)，常数还可依赖词。所有固定阶矩也按平均绝对误差趋于相应极限，由一致高阶矩和截断即得。
* **满秩及退化。** 若这些流线性无关，主对数的联合收敛还在平均总变差中成立。先由 A2 将输入换为固定高斯。词映射在每个固定紧集上 \(C^1\) 趋于满秩线性映射，将目标分量补上固定线性坐标，再作固定可逆线性变换使极限为恒等。取光滑截断后在大球上用换元公式，近恒等映射在该球内导数与恒等之差小于 \(1/2\)，故单射。最后令球增大，删去补充坐标。退化时不可作此推论。例如 \((A,B,AB)\) 的三个一阶量满足第三个等于前两个之和，真读数在任何有限 \(\beta\) 下一般不满足对数相加。对零流的交换子，\(\beta\log(ABA^{-1}B^{-1})\) 的极限为 \([X_A,X_B]=2X_A\times X_B\)，其中 \(X_A,X_B\) 来自 A13。证明只需保留乘积展开的下一阶。A3 对有序词的原样推送始终成立。
* **不同原框架。** 若闭词分别留在自己的原起点 \(x\)，还需对每个起点使用同一只旋转 \(\operatorname{Ad}_{T_x^{-1}}\)，不同非根起点取独立 Haar，根保持原框架。故一般为旋转混合。最小反查是同一张面从两个不同顶点同向起读，两份对数的长度完全相等，各颜色交叉协方差为零，不能视为独立高斯。
* **条件副本。** 给同一 \(\mathcal E\) 独立重抽 \(m\) 份内部。主图及树运输的联合律连同外部，与 \(m\) 份相互独立且独立于外部的高斯和树运输相比，正向熵至多 \(C_Bm\epsilon_R^2\)，因为条件熵对乘积精确相加。撤去外部后用数据处理。A3 的群模型双向熵亦按 \(m\) 相加。特别是两副本给出 [Fixed 的 F2](Fixed.md)，且在一阶量上不需私有边。互信息可直接用 A1，不能仅凭两副本弱收敛推出。
* **分离盒族。** 若 \(m\) 个平移盒的 \([-4R,4R]^4\) 区域互不相交且活动边之间无共同作用面，先给全部其余原边，内部按 Wilson 局部性条件独立。每个盒所见的记录是该盒完整外部的子记录，A2 可以各自使用，故与独立模型的正向熵至多 \(C_Bm\epsilon_R^2\)。这容许 \(m\epsilon_R^2\to0\) 的增长族。未把选盒本身读取局部原边的情形纳入。

## 7　有一根只读一次的固定闭词可恢复 H2–3 的速率

取这只词的原起点框架，流为 \(J\)，\(\tau=\langle J,G_4J\rangle>0\)。令 \(p_o^H\) 为记录后的密度，\(K=k_{\tau/\beta}\) 为单位三球生成元 \(\Delta/2\) 的热核。对任意固定整数 \(m\ge0\) 和 \(0<\alpha<1\)，
\[
 \begin{split}
 &E\big[\beta^{-(3+m)/2}\|\nabla^m(p_o^H-K)\|_\infty+
                     \|p_o^H-K\|_1\big] \\
 &\qquad{}+ E\{D(p_o^H\Vert K)+D(K\Vert p_o^H)\}
             \le C_{B,H,m,\alpha}\epsilon_R^\alpha .              \tag{A14}
 \end{split}
\]
证明中，起点的点规保持外部，所以条件律共轭不变。第 \(j\) 个 Fourier 矩阵是归一化字符期望乘恒等。由 A2 将输入换为固定高斯，对这些模不超过一的测试，平均误差至多 \(C\epsilon_R\)。在换成高斯输入后，将群字换成 \(\exp(Z/\sqrt\beta)\)，其中 \(Z\sim N(0,\tau I_3)\) 为线性项。由有序积展开，群弦距均值至多 \(C/\beta\)，字符误差至多 \(Cj/\beta\)。在 \(|Z|\le\sqrt\beta\) 上，将
\[
 \frac{\operatorname{sinc}((j+1)|Z|/\sqrt\beta)}
      {\operatorname{sinc}(|Z|/\sqrt\beta)}
\]
的分母换成一，平均误差 \(O(1/\beta)\)，补集用有界测试。球面平均给 \(e^{-\tau(j+1)^2/(2\beta)}\)，与热系数 \(e^{-\tau j(j+2)/(2\beta)}\) 相差 \(O(1/\beta)\)。故低频上端可取
\(C\epsilon_R(1+j/\sqrt\beta)\)。与 [Fixed §3](Fixed.md) 的私有边上端 \(C_L(1+j/\sqrt\beta)^{-L}\) 按 \(\alpha,1-\alpha\) 作几何平均，先取 \(L\) 充分大，再按 [Density §1](Density.md) 反演得 A14 的第一项。

其余项可先在第一项中取更大的 \(\alpha'<1\)。真实与热核的 \(\sqrt\beta\theta\) 都有所有固定阶矩的统一上界。前者由 A4，后者因 \((1-\operatorname{Re}h)^k\) 为有限字符组合，在单位元的零至 \(k-1\) 阶热时间导数皆为零，故热期望为 \(O_k(t^k)\)。在角半径 \(\epsilon_R^{-\delta}/\sqrt\beta\) 内按体积，外部用任意高阶矩，所得一范可以取任意指数 \(<\alpha'\)。由 [D3](Density.md) 和条件 Jensen，对数差在记录及两份密度之和下具有每个固定阶矩。对 \(|p_o^H-K||\log(p_o^H/K)|\) 用 Hölder，只再损失任意小的指数，得到 A14。这一步的私有边仍然必要于所用证明。平方映射会把整个赤道压到负单位元，不能期望任意重边词都有有界密度。

## 8　每只闭词各有私有边时的联合熵及更强的热核比较

设 \(H_1,\ldots,H_m\) 为在同一根起读的固定闭词。每只词各有一根无向边只读一次，其余词均不读这根边。其它边可以共用、重复或逆行。若用固定连接路搬到同一根，私有性按添加连接路后的实际词检查。以 A13 的整个协方差取代 \(M\)，以 \(H_i\) 取代 \(W_i\)，**A2、A3 原样成立**。此处不主张树运输独立于任意未换框的读数。A13 的正定性由私有边即得。

逐步验证变化之处。先给私有边以外的所有原场，各私有边到对应 \(H_i\) 的变换是带固定左右因子的正读或逆读，互相独立地换元，保 Haar 及度量。私有边可以共面，因此条件密度依然可以有相互作用。A9 的 Hessian 证明照用。对第 \(i\) 只词取其流构造 A6 的 \(u\) 和原向量场 \(Z\)。A7 的第一等号现在有 \(O_{L^2}(\beta^{-1/2})\) 的误差，因为固定词在树规中逐项一阶展开。A8 及 A10 保持。

此时 \(Zf(H)\) 的系数矩阵 \(B\) 可能依赖整盒，不能直接对 \(H\) 变量分部。固定 \((i,c)\) 后，令第 \(l\) 只词的左乘切向系数为三维向量 \(b_l\)，目标常向量为 \(m_l=(M_{ic,la})_{a=1}^3\)。在当前树规中，\(b_l\) 是有限只前缀共轭的有符号和，换成全一即给 \(m_l\)，故 \(\|b_l-m_l\|_4\le C/\sqrt\beta\)。令 \(O_l\) 是把第 \(l\) 根私有原边的左乘方向传到 \(H_l\) 的正交矩阵。正读是沿插入前缀的共轭，逆读是带负号的共轭。把 \(Z\) 在该边的原方向加上
\[
                           O_l^t(m_l-b_l).
\]
得到 \(\widetilde Z\)，它对所有词的切向系数精确为目标常数。新增项的散度为 \(O(1)\)，因涉及的固定前缀及树路光滑且导数有界。每根私有原边满足 \(\|\sqrt\beta\nabla_e S\|_4\le C\)，由六张面和 L1 得到。因此
\[
  \|\sqrt\beta(\widetilde Z-Z)S\|_2\le C/\sqrt\beta.
\]
A11 现在对 \(\widetilde Z\) 用常矩阵 \(M\)，无需对隐藏的前缀分部。A12 至 A3 的证明全部适用。这里的精确修正只作用于微分向量场，原场及条件记录均不改变。

特别地，单词情形将 A14 的热核熵加强为
\[
  E D(p_o^H\Vert K)\le C\epsilon_R^2,\qquad
  E D(K\Vert p_o^H)\le C\epsilon_R^2(1+|\log\epsilon_R|),\qquad
  E\|p_o^H-K\|_1\le C\epsilon_R .                                  \tag{A15}
\]
单词可把其起点取作所有树路的根，在固定盒内平移原点只需缩小 \(R\) 一个固定比例。若多词的 A13 没有交叉项，同样可用相应热核的乘积。

为证明 A15，只需把第 5 节的群参考密度换为热核。令 \(t=\tau/\beta\)，\(\theta\in[0,\pi]\)，归一化 Haar 下
\[
 k_t(\theta)=
 \frac{e^{t/2}\sqrt{2\pi}}{2t^{3/2}\sin\theta}
   \sum_{n\in\mathbb Z}(\theta+2\pi n)e^{-(\theta+2\pi n)^2/(2t)} .
\]
将周期化一维高斯逐项求导，或直接取 Fourier 系数，得 \(e^{t/2}\sum_{j\ge1} j e^{-tj^2/2}\sin(j\theta)/\sin\theta\)，即字符反演。在 \(\theta\le\pi/2\) 处，配对 \(\pm n\) 后用中值定理，非零项和至多 \(C\theta e^{-\theta^2/(2t)}e^{-c/t}\)。故缩放主图上的热密度与 \(\phi_{\tau I_3}\) 的比为
\(e^{t/2}\operatorname{sinc}(\theta)(1+O(e^{-c/t}))\)。
在 \([\pi/2,\pi]\) 上，求和在 \(\pi\) 消失，一阶导数至多 \(Ct^{-1}e^{-\pi^2/(8t)}\)，故热密度至多 \(Ct^{-5/2}e^{-\pi^2/(8t)}\)。这也给出热核的 \(e^{c\beta\theta^2}\) 一致矩。对数下界仍由 [D3](Density.md) 给出。连同第 5 节的割点处理，说明用热核代替主图高斯时平均正向熵至多增加 \(C/\beta\)，双向熵的截断同前，一范由平方根差的 Cauchy 界得到。
