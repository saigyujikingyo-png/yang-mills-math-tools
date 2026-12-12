# 同一表的全段归一与低费用方向数

以下在固定物理长度 \(A\)、周期 \(R\) 和有限有界源表上使用 [MASK (16)](MASK.md)。取 \(n=A/a\)。所有确定矩阵都可由原 Gram 选出，但不给试场额外读取原场的权限。旧 \(A_j=f_j^*f_j\) 允许在共同有效子空间上使用，要求 \(A_n\) 在该空间有固定正下端。维数为 \(r\)。先处理一组变动的时间权，再代入反向归一。

## 1　允许相邻系数不同

令 \(Z_j\) 为右乘第 \(j\) 条缝的确定矩阵，各有同样的列数且范数统一有界。写
\[
   \widetilde Z_i=(Z_i+Z_{i+1})/2\quad(1\le i<n),\qquad
   d_j^Z=d_jZ_j,\quad w_j^Z=w_j Z_j,\quad r_j^Z=r_j Z_j .
\]
所有列按 Hilbert–Schmidt 平方求和。每个 \(J_iV_i\) 和 \(r_i^Z,r_{i+1}^Z\) 配对，含 \(f_i\) 的部分合成 \(-2D_i f_i\widetilde Z_i\)。因此 [IDENTITY (3)](IDENTITY.md) 仍精确成立，只需把 \(A\) 中的响应换成 \(D_if_i\widetilde Z_i\)。不同缝的 \(d^Z,r^Z\) 仍各自正交。试场取
\(v_i=T_i^{-1}D_i f_i\widetilde Z_i\)。令 \(R_i=(D_i f_i)^*T_i^{-1}D_i f_i\)，并写 \(H^Z\) 为各缝高阶平方之和，\(W_b^Z\) 为坏盒一阶平方之和。由 (16) 有

\[
  \sum_{j=1}^n \operatorname{tr}Z_j^*(A_{j-1}-A_j)Z_j
       \ \ge\ 4\sum_{i=1}^{n-1}\operatorname{tr}
                 \widetilde Z_i^*R_i\widetilde Z_i
                +4(H^Z+W_b^Z)-O(e^{-c\beta}).                     \tag{20}
\]

对这一用法的误差核查如下。对每一原源坐标先用 [PRESSURE (8)](PRESSURE.md)，再取有界线性组合并按有限维求和。各切口上相同的 \(T_i\) 与源列无关。因而未多出一个时间层数。或者直接用 \(B^\circ\) 的带权 (5) 给 \(\sum\|v_i\|^2\) 的多项式界，再逐项用 (11)–(12)。固定体积上的误差常数可依赖源表维数与端点下界。

## 2　整表反向归一，无须删掉突降层

从 \(W_n=A_n^{-1/2}\) 反向递推
\[
       C_j=(W_j^*A_{j-1}W_j)^{-1/2},\quad W_{j-1}=W_j C_j .
\]
则 \(W_j^*A_jW_j=I,\ 0<C_j\le I\)。取 \(Z_j=W_{j-1}\) 即有
\(\widetilde Z_i=W_i(I+C_i)/2\)。令 \(K_i=W_i^* R_i W_i\)，
\(\mathcal L=\log\det A_0-\log\det A_n\)。式 (20) 成为
\[
 \boxed{
 \mathcal L\ \ge\ \sum_{j=1}^n\operatorname{tr}(I-C_j^2)
 \ \ge\ \sum_{i=1}^{n-1}\operatorname{tr} K_i (I+C_i)^2
            +4(H^Z+W_b^Z)-O(e^{-c\beta}) .}                        \tag{21}
\]
第一步用 \(-2\log c\ge1-c^2\)。第二步只用迹循环性，不假定 \(K_i,C_i\) 对易。\(C_i\le I\) 给 \((I+C_i)^2\succeq4C_i^2\)，故还下控 \(4\sum_i\operatorname{tr}(A_{i-1}^{-1}R_i)\)。整表同一源按每条缝两边的系数**取平均后**再算成本。若只取外侧归一 \(W_i\)，一般不能用 4 倍支付突降层。

## 3　低惯性检验

在选定的层 \(i\in I\) 上，若 \(K_i\) 在 \([0,\tau)\) 的总重数为 \(m_i\)，写 \(P_i\) 为其余谱投影。有
\[
 \begin{split}
 \operatorname{tr}K_i(I+C_i)^2
 &\ge 4\tau(r-m_i)-\tau\operatorname{tr}[4I-(I+C_i)^2],\\
 4-(1+c)^2&=(1-c)(3+c)\le-4\log c .
 \end{split}
\]
所以
\[
  (1+2\tau)\mathcal L+O(e^{-c\beta})
     \ \ge\ 4\tau\sum_{i\in I}(r-m_i)+4(H^Z+W_b^Z).                 \tag{22}
\]
取 \(\tau=ca/(1+ca)\) 时，只需标量生成元 \(G_i\) 低于 \(ca\) 的方向数上端，由 (19) 及压缩最小最大原理可付 \(m_i\)。也可只考察归一真预测的压缩。已收取的高阶费用不能再以独立假设加第二遍。

**条件应用。** 沿第 53 轮 [DENSITY 的原多簇构造](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/2a8a0703b63d47fe25cf44fb37c721deb1033876/research/seam-order-2026-12-12/math_tools/handoffs/2026-12-12/seam-order/DENSITY.md)，固定 \(\ell=1,2,4,\ldots\)。若存在支撑相在 \((0,g)\) 有谱，在该稿的有界代理、相传递和位置分组前提下有 \(r\gtrsim_A R^{3\ell}\)，\(A_0\preceq C I,\ A_n\succeq c_0^\ell e^{-2\ell A g}I/4\)。于是 \(\mathcal L/r\le2\ell A g+\log(4C/c_0^\ell)\)。若在至少 \(\theta\) 比例的内层上，中心化且规范不变的 \(G_i\) 在 \(ca\) 以下仅有 \(o(R^{3\ell})\) 个方向，代入 (22) 即得 \(g\ge2\theta c/\ell\)。这里需要相同的源序列、相同裸参量和相同两片。先固定 \(A,R\) 细化，再扩盒，最后让 \(A\) 无界。该推论给可检验的充分条件，未证明真实 Wilson 取得这种计数。若使用 \(G_i\) 的不变限制，掩码亦应规范不变。

## 4　算法的边界

给定旧的复 Gram \(A_i\)、响应 \(Y_i\) 及试场成本 \(C_i^{\rm test}\)，则
\(R_i\succeq Y_i^*(C_i^{\rm test})^\dagger Y_i\)。可在不做浮点逆的情况下检验
\[
 \begin{pmatrix} C_i^{\rm test}&Y_i\\Y_i^*&\tau A_i\end{pmatrix}.
\]
正半定的上块加上真实核条件后，整个矩阵的严格负惯性数就是试场读出的强于 \(\tau\) 的方向数。若希望证明所有方向，则用完整 Schur 差的符号，先按原 Gram 核取商。若旧成本奇异且未核 \(\ker C_i^{\rm test}\subset\ker Y_i^*\)，这个读法会报假信号。复 Hermitian 表可以实化并将各惯性数除以二。小字典的强方向数可下控同一有限真源表的强方向数。仅读有限源表无法上控整个标量空间的低方向数，除非另付遗漏空间的费用。
