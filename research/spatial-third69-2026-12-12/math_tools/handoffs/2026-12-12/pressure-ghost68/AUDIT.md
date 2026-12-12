# 独立复核高模变换和长轴读数

本页按 [spatial-pressure68](../spatial-pressure68/) 的纸面公式逐项复核。关键输入是保留全部高模、共同的扭转平移以及首值的独立上端。下列结论并未由数值脚本替代。

## 1　扭转下的速度和 Wick 二次项

[OUTPUT (1)–(4)](../spatial-pressure68/OUTPUT.md) 中把实三次张量复化，三份频率的和必须在 \(2\pi\mathbb Z^4\)，因为三个输入一起平移的作用是将该系数乘 \(e^{\mathrm i(p_j+q_j+r_j)}\)，每个 \(j\) 都须为一。特别地每个非零顶点的三个联合扭转字符之积为一。逆 Fourier 作正系数卷积时先固定这样一组相容字符，在各自的整张移位网格上补零并取模。有限和的正交性严格给 \(N^{-1/2}\) 的三线性系数。两份输入除以 \(\kappa\) 后的数组可对模长用带质量 Sobolev，下端 \(\kappa\ge c_a/m\) 控制质量项。对所有相容字符求和只损失固定因子。不能把不相容的移位网格也接入这一步。

指定最大腿 \(-p\) 为输出，三个动量的 \(\kappa\) 满足三角不等式，故输入 \(q,r\) 至少一个的 \(\kappa\) 不低于 \(\kappa_p/2\)。其余一个在半径 \(\kappa_p\) 下求 \(\kappa^{-2}\) 的和至多 \(C N\kappa_p^2\)。故输出方差有界。固定输入 \(q\) 时只能保证 \(C\kappa_q^{-2}\)。实双线性配对令输出频率与测试频率互为共轭，最大腿权在此操作下不变，并列时平分恰保证三个位置的权和为一。高模内没有不变向量，故 \(Ev=0,\ E\nabla P=0,\ \operatorname{div}v=0\)。输入二次型的迹收缩为零是二次协方差等于两次交叉缩并的前提。

若 \(A=\sum_i\xi_i C_i\)，设 \(U=\sum C_i C_i^*,\ V=\sum C_i^*C_i\)。则
\(\sum_{ij}\|C_i C_j\|_{\rm HS}^2=\operatorname{Tr}(VU)\le\|U\|\operatorname{Tr}V\)。
交换配对的绝对值不超过此式。余配对将 \(\sum_i C_i^2\) 看成行块乘列块，也由 \(\|U\|\operatorname{Tr}V\) 控制其 Hilbert–Schmidt 平方。这样没有出现 \(\operatorname{Tr}V^2\)。[WICK (6)](../spatial-pressure68/WICK.md) 的方向计算亦可直接核实：
若 \(P_h=\partial_hP,\ W_h=\delta(\partial_h v)=P_h-h\cdot v\)，则
\[
     E(P_h W_h-W_h^2/2)
                =\tfrac12 E P_h^2-\tfrac12 E(h\cdot v)^2.
\]
最后一项只用输出方差有界。[WARD](WARD.md) 只证明前一项与原四次顶点和行列式之和的抵消，没有消掉最后一项。Wick 四次系数可先对非对称张量估 Hilbert–Schmidt 范数，因为对称化是正交投影。

## 2　试分布、梯度代价和熵方向

[REMAINDER §2](../spatial-pressure68/REMAINDER.md) 的五次式只含 \(Z^5,Z^3Y,ZY^2\)。这是在 \(\beta=\tau^{-2}\) 后按 \(\tau\) 次数计数，原二阶精度已完全扣去，三次、四次与五次顶点分别给最后、中间、第一项。令 \(L=\partial_Y B_5=L_1+L_3\) 按正规次分开。若 \(R^*L_1=\sum_j\xi_j b_j\)，则 \(E(A^*R^*L_1)=0\) 因为该向量在 \(E\) 中且等变。故
\[
 E|A^*R^*L_1|^2\le 2\sum_{ij}|C_i^* b_j|^2
                           \le 2\|U\|\sum_j |b_j|^2 =O(Nm^2).
\]
对 \(ZY\) 的三次正规项，要先将 \(R^*\) 作用在输出，再对三个输入对称化。省去该对称化后的平方和是三层半正定矩阵的配对。各层分别来自 \(K=RR^*\)、某些行的 \(Z\) 协方差以及某些行的 \(Y\) 半协方差。最后一层有 \(EYY^*=R E(vv^*)R^*\preceq C K\)。坐标抽取、移位、跨缝共轭和局部系数都可分别视作线性变换的合同。与第二层的逐项积保持正序，因为可用张量积的对角压缩实现。再与第一层取迹，替换后得到 \(CN\sum_x(1+|x|)^{-6}\)。若直接对 \(Y\) 的协方差逐元素宣称相同衰减，则一般矩阵正序不足以支持该说法。主稿避开了这个问题。随后固定阶高斯四矩和 (4) 的六矩恰给 \(O(Nm^2)\) 梯度费用，乘 \(\tau^6\) 即到 \(O(N\tau^4)\)。

[TRIAL](../spatial-pressure68/TRIAL.md) 使用 \(D_{\rm KL}(\nu\Vert\mu)\)，\(\mu\) 是原高模截断律。标准坐标势的 Hessian 下端 \(1/2\) 只依 \(\delta_a,\delta_a^2,m^2\tau^2\) 小，由 [STEIN (32)–(33)](../variance62/STEIN.md) 可得。在 \(\{\tau\|Dv\|<1/2\}\) 内，线性导数 \(Dv\) 保证这一集合凸，\(T=I+\tau v\) 的逆导数范数至多 2 且两点间最小伸缩至少 \(1/2\)。三重截断的实际支撑紧含于该域，\(T\) 的像紧含于原球。故密度平方根可延零。变换后
\[
 \log(d\nu/d\mu)(T\xi)
   =\log\mathcal Z+\log(w/Ew)
       -\big(F(T)-\tau P-\tau^2|v|^2/2+\log\det(I+\tau Dv)\big)
\]
的符号和导数方向均与试分布一致。\(w=\psi^2\) 使 Fisher 的截断部分按 \(4E|\nabla\psi|^2/Ew\) 计算，无需 \(\log w\) 在边界有界。取熵下端零及上端 Fisher 即可夹住 \(\log\mathcal Z\)，强凸性只用在原高模律上。

## 3　小于 \(\beta^{1/4}\) 的基准长度

对任意固定 \(A\)，长度在 \([m,Am]\)，\(m\to\infty,\ m=o(\sqrt\beta)\)。若 \(m<\beta^{1/4}\)，[ASPECT §2](../spatial-pressure68/ASPECT.md) 的覆盖确实可不用稀疏模板。对给定 \(D>0\) 取 \(p=\lceil C(D+1)\log(2+\beta)\rceil\)，[PERIMETER (52)](../spatial-maxwell66/PERIMETER.md) 的根矩与 \(O_A(m^6)\) 个矩形的并集给 \(1-O_A(\beta^{-D})\) 的好事件。在 [REFINED (60)](../spatial-maxwell66/REFINED.md) 取 \(\tau'=\tau\sqrt{\log(2+\beta)}\)，小尺度的二进和由逐点估计给上端 \(C_{A,D}(\tau')^2\sum_{s\ {\rm 二进}}s^{-1}\)，且 \(m\tau'\to0\)。\(m\) 再慢地趋于无穷也可这样做。对 \(m\ge\beta^{1/4}\) 用 [COVER](../current-audit67/COVER.md) 的联合矩。

高模积分的裸量仍用 \(\tau\)。在较小尺度上，[SHARP (66)–(67)](../spatial-maxwell66/SHARP.md) 的误差
\(O_A(N\ell/\beta^2+N\ell/(m^2\beta)+\beta^{-2})=o_A(1)\)。实际末列与简化末列分开比较。若用 [GHOST §4](GHOST.md) 的附加版本并坚持从实际末列中扣去简化末列的二次项，其均值误差另有 \(O_A(\tau^2)\)，在 \(N<\beta\) 时未必是 \(O_A(N\tau^4)\)，但仍为 \(o_A(1)\)。[SHAPE (C8)](SHAPE.md) 和 [INTERCEPT](../spatial-pressure68/INTERCEPT.md) 都不需要这种附加版本。

## 4　大长宽比时的固定图

[ASPECT (A3)](../spatial-pressure68/ASPECT.md) 对每个非零的分量 \(p_i\) 有 \(|1-e^{ip_i}|\ge c_a/l_i\)，故 \(|b_i||1-e^{ip_i}|\le C_a d_a |1-e^{ip_i}|^2\)。若 \(p_i=0\)，此项自动为零。这只给 \(G_0^*G_b\) 的相对扰动小，不需 \(G_b-G_0\) 的全相对扰动小。逆投影 \(I-G_b(G_0^*G_b)^{-1}G_0^*\) 的范数至多 \(C_a A\)。Hodge 估计和 \(m^2 f_b\) 足够小给 (A4)。到频率 \(C_a/m\) 以下只有 \(O_a(A^4)\) 个块，逐块除以 \(N\ge m^4\)，高于此处可用原连续符号分壳。对 \(G_b\) 的一次差估计还可用 \(m^{-1}(1+r)^{-2}\le C A(1+r)^{-3}\)，因最近提升距离为 \(O(Am)\)。

在 (A5) 换到固定图时 \(\operatorname{Ad}p_x\) 的一阶差为 \(O(1/m)\)，\(\widetilde b\) 的每边长度也为 \(O_A(\eta_A/m)\)。BCH 中除线性和外的项均有一份 \(\widetilde y\) 与一份 \(\widetilde b\)，由此得到 (A6) 的散度范数。对 (A7) 中 \(r^{-3}\) 型核，用近区 \(R\mathcal M u\) 和远区 \(R^{-1/2}\|u\|_{8/3}\) 的平衡给八次范数。半径小于一或超过直径时可取一或直径，或对格点单位壳直接取近区，近区上端对超过直径仍成立。对 \(L=G_0^*G_b\) 及 \(u=G_b k\)，沿用
\[
    m^{1/2}\|u\|_8+\|u\|_4+\|k\|_\infty
                     \le C_A m^{1/2}\|Lk\|_{8/3}.
\]
散度乘积中最高的两类误差是 \(\|G_0 k\|_8\|Z\|_4\) 与 \(\|G_0 k\|_8\|u\|_4\)，均恰付 \(m^{-1/2}\)。同点二阶余项的散度对 \(8/3\) 范数只需固定个平移。因而压缩映射的 Lipschitz 常数可按给定 \(A\) 任意缩小，图心的选取仍独立于 \(A\)。

[INTERCEPT (B2)](../spatial-pressure68/INTERCEPT.md) 的热核积分在 \(s\le m^2\) 扣去 \(k\) 个常值颜色，给 \(-2(d-k)\log m-O(1)\)，中段只以 \(-d\) 控制导致 \(O(\log(2A))\)，末段用非零角隙。高模余项和路径二阶余量只需 \(o_A(1)\) 与 \(o_A(\tau)\)。[READ](../current-audit67/READ.md) 留下的同片线性式按空间动量、颜色压缩，每块至多
\(C A^2 l_x^{-1}\sum_{p_x}\kappa^{-2}\le C A^C m\)，零模略去。若 \(p_x=0\) 但空间动量非零，该项另用 \(\kappa\ge c_a/(Am)\)。根路的三项必须同用一次共轭才有这个界。低模卷积先保留半份 \(e^{-c\beta N f_b^2}\) 吸收读数中的 \(m^2 f_b/\tau\)，另一半才放宽到 \(e^{-c A^{-4}\beta Q(B)}\)。[TUBE (L1)](../current-audit67/TUBE.md) 所需的角半径及常数只按固定图取，时间尺度换成 \(A^2\tau\) 对体积只多 \(A^{6k}\)。这给 (B1) 的固定图截距下端。没有以总配分中非中心图的相对小量替代这样的局部小球估计。
