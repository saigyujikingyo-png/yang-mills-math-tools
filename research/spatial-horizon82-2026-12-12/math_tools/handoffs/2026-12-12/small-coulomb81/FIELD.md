# 从闭室权到全边高能配对

令 \(G\) 为紧连通群，李代数非阿贝尔简单。取单连通覆盖 \(\pi:\widehat G\to G\)，核 \(C\) 有限，允许平凡。固定 \(G\) 的忠实酉表示及其归一实迹 Wilson 价，允许乘固定正数。在两层使用同一内积，取 \(h=\beta^{-1/2}\)，\(4\le L_i\le L=h^{-o(1)}\)。本页保留 \(G\) 上的全部空间表，包括没有兼容提升的磁扇区。

取任意不同的中心特征 \(\chi_0,\chi_1\)，记 \(\chi=\chi_1/\chi_0\)。在 [PRICE](PRICE.md) 的上层闭室中使用 \(\widehat\chi=\chi\circ\pi\)。因为 \(\pi^{-1}(Z(G))=Z(\widehat G)\)，被检测的轴仍相同。前一等式可由与任一中心提升的交换子连续取值于 \(C\) 得到。在每个被检测轴按 (D1) 选最短被检测标记。恢复轴下标 \(S_i,T_i,Q_i\)，仍以 \(P\) 表逐处可变的 \(L,1+|\log h|\) 多项式。

## 1　势顶的严格余量

令
\[
 \begin{array}{c|c}
    \text{根系}& b\\\hline
    A_r &1\\
    B_r\ (r\ge2)&2-1/\max(5,r)\\
    C_r\ (r\ge2),\ D_r\ (r\ge4)&2\\
    E_6,\ E_7 & b_6,\ b_7\ \text{如 (D23)}
 \end{array}                                                       \tag{D28}
\]
低秩同构可选任一适用行。本页的高能结论对所有行成立。以下 \(P_0=\Phi_i(\pi)\)，\(c_i=\sqrt V/(L_i\sqrt{C_{\rm ad}})\)。对某个可取成 \(L\) 多项式倒数的 \(\epsilon_*>0\)，(D3) 实际可在每轴上使用
\[
       H_i(q)=\left(\frac{S_i-bqT_i}{2}+\epsilon_* q^2\right)_+
                       \qquad(0<q\le Q_i P_0/b).                    \tag{D29}
\]
对 \(q>Q_iP_0/b\) 取 \(H_i=0\) 和零权。

确实 [第 80 轮 SUPPORT (B14)](../small-coulomb80/SUPPORT.md) 和 [第 78 轮 CONVEX (C15)](../small-coulomb78/CONVEX.md) 给
\[
      F_\lambda(2\pi)\ge J_0-\lambda T_0+\lambda^2/P,\qquad
                       0\le\lambda\le P_0 .                         \tag{D30}
\]
为核对严格余量，在 (C15) 用 \(X=t(2\pi-t),\ A=\pi^2,\ G(X)=\Phi_i(t)\) 及 \(a=G^{-1}(\lambda)\)。割线斜率等于
\(\int_0^1G'(a+s(A-a)v)\,ds\)。按 \(a\) 求导得
\(\int_0^1(1-sv)G''(a+s(A-a)v)\,ds\ge1/P\)。
用 \(1/P\le G'\le P\) 及积分式可知 \(T_0-T_0(\lambda)\ge\lambda/P\)，其中 \(T_0(\lambda)\) 是未乘弧元的截能时间。积分到 \(\lambda\) 即得 (D30)，包括端点。故 \(Q_iP_0 T_i-S_i\ge1/P\)，\(\epsilon_*\) 可选得在顶端 \(H_i=0\)，正部内的表达式在整个所示区间严格递减。

在 (D2) 的任意部分积分下端也可加同一 \(\lambda^2/P\)，因为失去的积分不超过整圈的失去量。于是 [SPIN (D11)](SPIN.md)、[VECTOR (D14)](VECTOR.md) 及 [ODD (D20)](ODD.md) 的平台下端均可加 \(q^2/P\)，这里用有限表 \(\sum\lambda_j^2\ge(\sum\lambda_j)^2/|I|\)。参数集的非空性只用 \(q\le Q_iP_0/b\)，局部斜率估计也仅用这个限制。\(D_r\) 在两份平台上加同样的余量，不影响 (D18)。[EXCEPTION (D27)](EXCEPTION.md) 用半圈 (D30) 和球外 \(Q_iP_0/b\) 下端即可，包括 \(A_r\)。因此在 \(H_i>0\) 时，(D3) 对 (D29) 保持成立。

## 2　全表平滑与倾斜

固定一轴并省略下标。将 \(a_q\) 视作 \(\widehat G\) 上的类函数。闭室的 (A1) 给群上相同的局部 Lipschitz 上端。因其中心不变，它在 \(G\) 上也是良定义的类函数，仍记 \(a_q\)。同样，\(U(g)\) 只读伴随谱，(D3) 的局部斜率界在 \(G\) 上逐点保持，因为覆盖是局部等距。

令 \(\epsilon=h^{3/10}\)，用群上支于 \(\epsilon\) 球的光滑共轭不变概率卷积核，得 \(a^\epsilon\)。可由李代数的径向光滑紧支概率密度缩放后按指数推前。在原场写
\[
   s(X)=M^{-1}\sum_y a^\epsilon(g_y(X)),\qquad
       \phi(X)=(s(X)-P_1\epsilon)_+,\qquad \mathscr A=\{\phi>0\},
                                                                    \tag{D31}
\]
其中 \(g_y\) 是真实 \(G\) 轴圈，\(P_1\) 是下文选取的固定多项式。卷积改变函数值至多 \(P\epsilon\)，一、二阶导数上端依次为 \(P,P/\epsilon\)。第二式从卷积核二阶导数的 \(L^1\) 界 \(P/\epsilon^2\) 及减去中心值后 \(P\epsilon\) 的振幅即得。

用 [CURVATURE (C1)](../small-coulomb77/CURVATURE.md) 的 \(\delta=h^{99/100}\) 截断，\(Y=e^\xi X\)，并令 \(\sigma=h^{49/50}\)。在 \(\|R_X\|\le\delta\) 上，任意平行圈与固定基圈 \(g=g_0(X)\) 经共轭后相差至多 \(P\delta\)，逐面支付条带即可。故 \(P_1\) 可选得 \(X\in\mathscr A\) 时，每份卷积取样点都在 \(a_q>0\) 的区域。由 (D3)，每个这样的取样点 \(g'\) 的局部 Lipschitz 常数平方乘 \(m/(2M)\) 至多为 \(U(g')-q\le U(g)-q+P\epsilon\)。用同一左平移平均差商，得到平滑后每根圈的同一梯度上端。故对双活跃端的 \(\zeta=\nabla s(X)\)，有
\[
 \begin{split}
       \tfrac12\|\zeta\|^2
         &=\frac{m}{2M^2}\sum_y\|\nabla a^\epsilon(g_y(X))\|^2
               \le U(g)-q+P\epsilon,\\
  |\phi(Y)-\phi(X)-\zeta\cdot\xi|&\le P\delta^2/\epsilon,\qquad
                     \|C_X\zeta\|\le P\delta/\epsilon .
 \end{split}                                                       \tag{D32}
\]
两端都活跃时差值等于 \(s\) 的差值，中途不必活跃。线内微分和横向梯度搬运逐步与 [OUTER (A19)](../small-coulomb79/OUTER.md) 相同，只使用类函数的等变性和真实平行圈条带。没有选取兼容的全表提升。

令 \(B_h\) 为原核，\(\Lambda=\exp(-\mathscr F_0)\) 为普通零点频率给出的首项。按 [CURVATURE (C3)–(C7)](../small-coulomb77/CURVATURE.md) 的同一正权，(D32) 新增的行对数费用至多
\[
        P\left(\frac{\delta^2}{h\epsilon}
                 +\frac{\delta^2}{\sigma\epsilon^2}\right)
                          =P(h^{68/100}+h^{2/5}).
\]
对半频率迹直接用 [LOW (H1)](../small-coulomb77/LOW.md)，在主轴保留全部不小于 \(h^{7/15}\) 的角。其余丢失至多 \(P h^{7/15}\)，正则化的代价至多 \(P(h^{73/100}+\sigma h^{-7/15})\)。这是任意紧连通群的单轴下端，其他轴无需与之共环面。结合 (D32)，对数行和至多
\(-\mathscr F_0-q+P h^{3/10}\)。

记 \(\mathcal B\) 为 \(B_h\) 或同样的大步标记核，\(\ell_0\) 为其物理首值，\(T_{\rm op}=\mathcal B/\ell_0\)。在单连通层也允许 [CENSOR 第 1 节](../spatial-centre79/CENSOR.md) 的同度量停用核。令
\[
               w\ge h^{1/8},\qquad q=w+h^{27/100}.
\]
若平台非空，\(q\le P\)。由 \(\ell_0/\Lambda=\exp(O_*(h^{2/3}))\) 和 Schur 检验，得到
\[
 \left\|1_{\mathscr A} T_{\rm op}(X,Y)
       \cosh((\phi(X)-\phi(Y))/h)1_{\mathscr A}\right\|
                    \le e^{-w-h^{27/100}/2}.                       \tag{D33}
\]
这里 \(O_*\) 允许乘 \(P\)。未保留步的范数在归一后至多 \(\exp(P-c' h^{-1/50})\)，标记阈值取充分大的 \(P_2(L)(1+|\log h|)\)，使标记差至多 \(h^{10}e^{-1-\max_i Q_i\Phi_i(\pi)}\)。同度量停用核只在单位提升支内比较，均见 [FOLD (B22)–(B23)](../small-coulomb80/FOLD.md)。若 \(H_i=0\)，取 \(\phi=0\)，活跃区为空。

## 3　真中心相位

在基圈 \(g_0(X)\) 上读取 \(D_i\)。非平台区域，(D3) 保证相位不依赖选择的提升，因为 \(\widehat\chi_i\) 在 \(C\) 上为一。平台上可以直接在 \(G\) 上补一个可测规范不变相位。把固定忠实表示分成有限个不可约块，各块上中心按标量作用，且合起来区分全部中心。每个块的迹是非恒零解析函数，在一根 Haar 圈上几乎处处非零。对每个中心平移后的整列复迹按实虚部顺序取字典序最小者，就能唯一选出一个中心标号。用其特征值或共轭值使相位按 \(\overline{\chi_i}\) 变换。余下零测集合可任意补足。若 \(H_i=0\)，全域都按此法处理。

若一轴上两端的相位不同，则
\[
     \phi(X)+\phi(Y)\ge2 H_i(q)
        -P\{\epsilon+\operatorname{dist}(X,Y)+\|R_X\|+\|R_Y\|\}.
                                                                    \tag{D34}
\]
确实基圈间的任一最短测地必碰到平台，否则沿整条曲线相位局部常值。该曲线长至多 \(P\operatorname{dist}(X,Y)\)。对任一空间表，以真实条带搬回时各圈到基圈的共轭距离至多 \(P\|R_X\|\)，这一估计无需磁场小，因忠实矩阵弦与测地距离全局等价。再用 (D31) 的平滑损失即可。特别地，这里不能直接按无权范数丢掉坏磁表。将 (D34) 的距离和磁弦除 \(h\) 后放进指数，仍由原电价和两侧磁端价各留固定比例来吸收，所得核行列和上端均为 \(e^P\)。

如 [PAIR (B24)–(B25)](../small-coulomb80/PAIR.md)，在两个物理扇区分别排列 \(\pm T_{\rm op}\) 的正值，两个符号独立处理。记一对为 \(p_j,q_j\)，令 \(w_j=-\log\max(p_j,q_j)\)，全零对忽略。取 \(w=w_j\)，当 \(w\le W=1+\max_i Q_i\Phi_i(\pi)\) 时，由 (D33) 和二步迹，较大者前 \(j+1\) 维谱空间每个单位向量均有 \(\|e^{\phi/h}f\|\le e^P\)。具体地，先对单个特征向量取加权方程实部和绝对值，右端由 \(T_{\rm op}\cosh\) 支配，未活跃端的加权质量至多一，故由 (D33) 余量得界。再以 \(e^{2W}\|T_{\rm op}\|_{\rm HS}^2\le e^P\) 上控维数。对这整张空间乘所有检测轴相位之积，或按方向取共轭。利用 (D34) 分轴估算改变的 Rayleigh 商，再取极小极大，得到
\[
     |p_j-q_j|
       \le\exp\left(\frac{-2\min_i H_i(w_j+h^{27/100})+P h^{3/10}}h\right),
      \qquad h^{1/8}\le w_j\le W.                                   \tag{D35}
\]
不需要不同轴的指数权同时进入同一个加权范数。

取统一充分小的 \(1/P_3>0\)，(D29)–(D30) 给
\[
  \boxed{\quad
    |p_j-q_j|\le
        \exp\left(\frac{-\min_i(S_i-bw_j T_i)-w_j^2/P_3}h\right),
                         \qquad h^{1/8}\le w_j\le W .
  \quad}                                                           \tag{D36}
\]
注意 \(h^{1/4}\le w_j^2\)，故 \(P h^{27/100}\) 和 \(P h^{3/10}\) 均可由二次余量吸收。若 \(q>Q_i\Phi_i(\pi)/b\)，则 \(S_i-bq T_i\le-1/P\) 由 (D30) 的顶端式得到。用 \(q\le W+1\le P\) 可在该轴也取同一个 \(P_3\)。这一严格余量允许后文的读出时间恰取 \(b\max_i T_i\)，无需在高能段上再乘 \(1+h^\tau\)。
