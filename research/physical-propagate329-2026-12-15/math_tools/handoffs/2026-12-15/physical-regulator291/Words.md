# 共边闭词的显式误差

取 [Stretch S1](Stretch.md) 的格、盒、真实外部与 \(R^5\le\beta\)。\(H_l,\ 1\le l\le m\)，为同根的事前给定有序闭词，均留在 \(B\)，每只至多读 \(L\ge1\) 根边，重复按实际次数计算。若以连接路改为同根，连接路计入 \(L\) 及私有性检查。取根为原点。这里沿用 [Joint A13–15](../physical-tube288/Joint.md) 的主对数、热核和群密度约定，\(H\) 表读数，[Regulator](Regulator.md) 的辅助框架另记为 \(K_x\)。

## 1　一般的有序闭词

记 \(J_H\) 为各词的实际有向流列，\(M_H=(J_H^tGJ_H)\otimes I_3\)，可奇异。条件于真实外部，\((\sqrt\beta\log H_l)_l\) 与 \(N(0,M_H)\) 的平均有界 Lipschitz 距离至多
\[
             C\left(\sqrt{\mathfrak s}+\sqrt m\,L^2 b/\sqrt\beta\right),
        \qquad \mathfrak s=b^4(R^{-4}+R/\beta).                    \tag{W1}
\]
有界 Lipschitz 测试的模及欧氏 Lipschitz 常数各不超过一。确实 \(J_H=JD\)，\(D\) 的每列是该词在 S1 树外边上的有向次数，两流之差无散度且支撑在树上，故为零。在树规中将有序积的虚部乘 \(\sqrt\beta\) 换为各项缩放主对数之和，四元数乘积的二次余项以各弦差和的平方支付。群角与虚部之差在整个主图内也至多为弦差平方的常数倍。用 S4 和三角得每词二范误差 \(C L^2 b/\sqrt\beta\)。线性读数 \(D^t X\) 由 S1 的 Pinsker 界比较，得 W1。

任意原框架读数直接用 S1 的整盒模型按同一读法推送，正向熵上端仍为 \(C\mathfrak s\)。若从不同原起点读对数，再对同一树根的高斯模型按起点施以独立 Haar 共轭，同一点共用同一只，根保持。W1 不保证退化流时的总变差收敛。例取 \((A,B,AB)\)，线性读数满足加法关系，实际主对数一般不满足。若私有性缺失，平方映射还可在负单位元产生奇异密度。

## 2　各词都有私有边

每只词有一根无向边只读一次且其余词均不读，方向任意。此时 \(M_H\ge I/16,\ (M_H)_{ll}\le C L^2 I_3\)。令 \(q_o^H\) 为缩放主对数的联合条件密度，设
\[
                \mathfrak w=\mathfrak s+m L^4/\beta.
\]
在 \(m L^4\le\beta\) 时，
\[
       E D(q_o^H\Vert\phi_{M_H})\le\tfrac12 E\mathcal F_{M_H}(q_o^H)
                                       \le C\mathfrak w .         \tag{W2}
\]
在群上取 G16 的 \(k_{\beta,M_H}\)，则
\[
 \begin{split}
 E D(p_o^H\Vert k_{\beta,M_H})&\le C\mathfrak w,\\
 E\{D(p_o^H\Vert k_{\beta,M_H})+D(k_{\beta,M_H}\Vert p_o^H)\}
 &\le C m L^2\mathfrak w(1+\log_+(1/\mathfrak w)).               \tag{W3}
 \end{split}
\]
如各词的实际支撑更小，可在所有条件仍满足时缩小 \(b\)。这些式子只给充分范围。

### 2.1　有序积与短前缀

粗点包含根，故 \(K_0=1\)。对任一从根出发的前缀 \(P\) 到 \(x\)，逐边迭代 G6 首式，即得
\[
            \|P-K_x\|_q\le C L\sqrt{q/\beta}.                     \tag{W4}
\]
逆读也一样，乘法保范。G6 首式的常数可取 \(C\sqrt q\)，因逐层插值只用了矩形尾及固定的 Lipschitz 映射。W4 对闭词特别给 \(\|1-H_l\|_q\le C L\sqrt{q/\beta}\)。以 \(T^0\) 表固定坐标树，也有 \(\|P-T_x^0\|_q\le C L\sqrt{q/\beta}\)，只需对坐标树路再次用 W4，它至多长 \(L\)。

令 \(A'_e=\sqrt\beta\Im(K_xU_e\overline K_y)\)。每一步都在末点乘 \(\overline K\)。对正读有
\[
 \Im(P U_e\overline K_y-P\overline K_x)
  = A'_e/\sqrt\beta
       +\Im((P-K_x)(U_e\overline K_y-\overline K_x)).
\]
这里 \(\Im(K_x\overline K_x)=0\)，不要求 \(K_x\) 严格单位。逆读用同一式改号。末项两个因子用 W4 和 G6 首式，再按步求和得
\[
             \|\sqrt\beta\Im H_l-A'(J_{H,l})\|_2
                                  \le C L^2/\sqrt\beta .           \tag{W5}
\]
这样主项没有树路长度 \(b\) 的损失。

### 2.2　精确修正微分方向

把 G3 中的流改为 \(J_H\) 仍成立。取相应最小填面 \(\sigma_i\)，权 \(u_i=\sum_f\sigma_i(f)u_f\)，对 \(T^0\) 作 G7 的方向 \(Z_i\)，下式暂略颜色。S12 的证明到 \(dA'\) 即止，免去 \(h_p/\sqrt\beta\) 一项。由 G3、W5，
\[
       E|M_H^{-1/2}(\sqrt\beta\,ZS-\sqrt\beta\Im H)|^2
                    \le C(\mathfrak s +m L^4/\beta).              \tag{W6}
\]
令 \(B_{i,l}\) 为 \(Z_i\) 对词 \(l\) 实际产生的左乘方向块，\(B^0_{i,l}=(M_H)_{i,l}\)。每次正读 \(e=(x,y)\) 的插入为 \(u_i(e)\operatorname{Ad}_{P(T_x^0)^{-1}}E\)，逆读取负且 \(P\) 读到该逆步之后。因 \(u_i(e)=(GJ_{H,i})(e)\) 在 \(B\) 内精确，G2 给
\(\|M_H^{-1/2}(u_i(e))_i\|\le\sqrt{G(0)}\)。替各前缀共轭为恒等即得 \(B^0\)。

第 \(l\) 根私有原边的左乘切向传至对应词的正交映射记为 \(O_l\)。将各 \(Z_i\) 在该边的方向增加 \(Y_{i,l}=O_l^t(B^0_{i,l}-B_{i,l})\)，使对所有词的实际切向精确为 \(M_H\)。用 \(M_H^{-1/2}\) 组合各行，记所得新增原边场为 \(\bar Y\)。其在第 \(l\) 根私有边的全部行平方和范数满足
\[
       \|\bar Y_l\|_{L^2}\le C L^2/\sqrt\beta,\qquad
       |\nabla\bar Y_l|\le C L^2 .                                 \tag{W7}
\]
第一式按每次插入用 W4。第二式中，每个前缀、\(O_l\) 和相应 \(T_x^0\) 的梯度至多 \(CL\)，允许重边。未求导的差块组合有确定上端 \(CL\)，逐项乘法法则即得。用 G8 证明中的带权散度恒等式于所有新增行，**保留**散度在组合内，有
\[
       E|\sqrt\beta\,\bar Y S-\beta^{-1/2}\operatorname{div}\bar Y|^2
                          \le C m L^4/\beta.
\]
原 \(Z\) 散度为零。修正后对所有词的切向恒定，故两次分部和条件投影与 W6 合用，给群得分的 G15 型上端 \(C\mathfrak w\)。此处没有对依赖隐藏前缀的 \(B\) 在读数上分部。

### 2.3　割点和归一化

给私有边以外的原场，每根私有边到对应词为带固定左右因子的正读或逆读，且不进入别词。因此完整条件得分仍由相应六面上端控制，G14 适用于每个只依赖本词的块函数。W4 给割点尾 \(C e^{-c\beta/L^2}\)，由于 \(L\le\beta^{1/4}\) 足以吸收任意预定多项式。主图 \(P-I\) 加雅可比的 G14 费用为 \(C m L^4/\beta\)，主对数与虚部差的平方和为 \(O(m L^6/\beta^2)\)。这证得 W2。G16 的双半球归一化论证以 \(m L^4/\beta\) 控制四次项，权和 \(\operatorname{Tr}M_H\le C m L^2\)。正向熵比较的交叉项为 \(O(m L^4/\beta)\)，逆向截断取矩尺度 \(m L^2\) 即 W3。

## 3　单词热核

当 \(m=1\) 且有私有边，设 \(\tau=\langle J_H,GJ_H\rangle\)，\(K=k_{\tau/\beta}^{\rm heat}\) 是单位三球生成元 \(\Delta/2\) 的热核。对任一固定导数阶 \(d\) 和 \(0<\alpha<1\)，
\[
 \begin{split}
 E D(p_o^H\Vert K)&\le C\mathfrak w,\qquad
 E D(K\Vert p_o^H)\le C L^2\mathfrak w(1+\log_+(1/\mathfrak w)),\\
 E\|p_o^H-K\|_1&\le C\sqrt{\mathfrak w},\qquad
 E\beta^{-(3+d)/2}\|\nabla^d(p_o^H-K)\|_\infty
                          \le C_{\alpha,d}\mathfrak w^{\alpha/2}. \tag{W8}
 \end{split}
\]
由于 \(1/16\le\tau\le C L^2,\ t=\tau/\beta\to0\)，[Joint A15](../physical-tube288/Joint.md) 的热核像和在 \(\theta\le\pi/2\) 给主图热核与高斯的对数差至多 \(C(t+\theta^2)\)，补集用 [Density D3](../physical-tube288/Density.md) 的热核对数下端、W4 和单块割点积分。故正向熵只增加 \(C L^2/\beta\)。热核的 \(\theta^2/t\) 指数矩有数值上端，G16 的对数差截断可用尺度 \(L^2\)。一范由 Pinsker。对第 \(j\) 个 Fourier 矩阵的范，平均误差先用这一范，又有 [Fixed §3](../physical-tube288/Fixed.md) 的私有边上端 \(C_n(1+j/\sqrt\beta)^{-n}\)，热核同样因 \(\tau\ge1/16\) 满足。两者按 \(\alpha,1-\alpha\) 几何平均，再取 \(n(1-\alpha)>3+d\) 作群 Fourier 反演即得 W8。固定字取固定 \(b\) 时，正向熵为 \(O_{b,H}(R^{-4}+R/\beta)\)，逆向多一个对数。没有假定共边读数之间独立。

## 4　库仑参考下的一般词加强

本节用 [Log D1](Log.md) 的尺度条件，可放宽至 \(R^4\log(2\beta)\le\beta\)。\(L\) 在本节仍指各词的最大边数。设
\[
  \mathfrak d=b^4(R^{-4}+(\log(2\beta)+\log^2(2R/b))/\beta).
\]
对第 1 节的一般闭词，无需私有性，W1 的平均有界 Lipschitz 上端加强为
\[
                 C\big(\sqrt{\mathfrak d}+\sqrt m\, L^2/\sqrt\beta\big).
                                                                    \tag{W9}
\]
确实 D1 先将原盒输入在平均总变差下换为 C19 的 \(Q\)，支付 \(C\sqrt{\mathfrak d}\)。记 \(\mathcal A\) 为 \(Q\) 在指数化、顶点 Haar 之前的全边高斯，其协方差为 \(\Pi G\Pi\)，\(\Pi=I-d_B N\) 是盒内无散度投影，颜色坐标独立。任一单边的方差有数值上端。由 C4，
\[
 |(\Pi\mathbf1_e)(g)|\le C(1+|x_g-x_e|)^{-4}.
\]
代入格林内积，以 \(e\) 为心将两个变量按二幂半径 \(r,s\) 分壳。若 \(r\le s/4\)，格林核上端 \(C s^{-2}\)，其余两权在各壳绝对和有界。给定 \(s\) 的此类项合计 \(C\log(2s)s^{-2}\)。半径可比时在固定第一点后格林核对第二点求和至多 \(Cs^2\)，乘两权及第一壳体积，得 \(Cs^{-2}\)。求和收敛。

各闭词同根，顶点 Haar 因子精确消去。对每只词展开 \(\exp(\pm\mathcal A_e/\sqrt\beta)\) 的乘积，缩放主对数与线性项的二范差至多 \(C L^2/\sqrt\beta\)，用上面的单边四阶矩和 W1 的确定余项即可。因 \(\Pi J_H=J_H\)，线性项的联合协方差恰为 \(M_H\)。这给 W9。它没有将退化流的总变差问题变为非退化问题。
