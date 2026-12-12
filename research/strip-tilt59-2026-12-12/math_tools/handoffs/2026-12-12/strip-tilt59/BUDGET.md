# 把整缝读数送回低能窗

这一步把 [ADAPTIVE](ADAPTIVE.md) 和 [HEAT](HEAT.md) 送到[真实两片的熵式 (11)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/af18cdde175647541ebc8c4ebacf5e808d2e5ec9/research/entropy-innovation-2026-12-12/math_tools/handoffs/2026-12-12/entropy-innovation/PROOF.md)。这里的费用由**未发标签时的原场平均**支付，不需要对每份后验分别求不等式。输入噪声可任意重叠。以下 \(I\) 均指原场与标签的互信息。

## 1　按输出边计费

在原正半圆上取 \(M\) 个绝对值至多一的实词 \(U_i\)，取一批事前固定的实向量场 \(V_{ij}\)。每个场的输出是第 \(j\) 缝上的实矩阵向量。先给出两种可选的读法。

* **连续读法。** 取 \(V_{ij,s_0}\)，按给定真实场的电缝噪声取平均，
\[
        H_i=E_\xi\sum_j D_j\cdot V_{ij,s_0}(S_j+\xi_j/\sqrt\beta).
\]
按 [HEAT (21)](HEAT.md) 先选择不依赖标签的延拓 \(V_{ij,s}\)，逐项计算
\[
 c_{ij}=\int_{s_0}^\infty s^2 E|\mathcal A V_{ij,s}(Z_{j,s})|^2\,ds . \tag{25}
\]
可在**先验**下作 (24)，或直接选短支撑。每个输出坐标最多由 \(b\) 个 \(i\) 写入，按 \(\mathcal A V_{ij,s}\) 计算。输入 \(Z_{j,s}\) 可覆盖全空间，所有输出共用同一份高斯。
* **顺序读法。** 固定与标签无关的 (16) 和记录上的向量 \(v_{ijk}=v_{ijk}(Z_{j,<k})\)，取
\[
     H_i=E_\xi\sum_{j,k} v_{ijk}\cdot B_{jk}D_j,\qquad
     c_{ij}=\sum_k E|v_{ijk}|^2 .                                    \tag{26}
\]
这里 \(B_{jk}\) 可依记录选择。特别地，已读坐标和当前输出正交时，只需付 (20) 的费用，整批 \(v\) 对已读坐标的依赖可任意非线性。\(b\) 按每次输出坐标计算。可以在不同电缝用不同读法，若在同一缝分别使用多套互不相容的协议，应先逐套取平方根再相加。

写 \(\mathcal E\) 为外部两端，\(Y\) 在给定这两端后独立于内部。读数中的半时间键框架也可在给定原场后先按原条件平均。使用反射平方时，须先做这一步，并对同一组半键与缝噪声完成平均后再反射。设
\[
 \mathcal B=\frac bM\sum_{i,j}c_{ij},\qquad
 e^2=M^{-1}\sum_i\|E[U_i-H_i\mid\mathcal E]\|_2^2,\qquad
 Q=M^{-1}E\|E[U\mid Y]\|^2 .
\]
则
\[
             \boxed{\quad Q\le e\sqrt Q+
                        \sqrt{2\mathcal B\,I/M} .\quad}              \tag{27}
\]
证明取 \(m_i(y)=E[U_i\mid Y=y]\)。误差内积至多 \(Me\sqrt Q\)。其余读数在每条缝上先合成 \(\sum_i m_i(y)V_{ij,s}\) 或 \(\sum_i m_i(y)v_{ijk}\)。用 (21) 或 (17)。合成费用按每个**输出**的 Cauchy 不等式及 \(|m_i|\le1\) 至多为 \(M\mathcal B\)，因为最后解除 \(Y\) 的条件，所有单场费用回到原平均。允许直接用合成成本上端代替 \(b\) 倍逐项费用。例如若将所有 \(i\) 的场作为列，在真实场加噪声的每一项上取平方 Gram 矩阵 \(C\)，可以使用 \(M^{-1}\) 乘各项先取 \(\max_{\sigma_i=\pm1}\sigma^*C\sigma\) 再积分的总和。同一 \(i\) 的多项先合成可保留符号抵消。

## 2　物理条件

按[对跖起步 (12)–(16)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/ed01b0baa4f0f59ee65014c831713ccef650ee56/research/temporal-tilt-2026-12-12/math_tools/handoffs/2026-12-12/temporal-tilt/PREDICTION.md)，基础输入是同一两端的真实预测 \(f_i=E[U_i\mid\mathcal E]\)，\(D=E f_i^2\) 与 \(i\) 无关。令 \(Y_i=f_i/\sqrt D+\tau G_i\)，\(G_i\) 为独立标准正态，\(I\le M/(2\tau^2)\)。按任意顺序只读此前标签得
\[
  D(1-\nu)= M^{-1}\sum_i E|E[U_i\mid Y_{<i}]|^2\le Q,\quad
                       Q\le e\sqrt Q+\sqrt{\mathcal B}/\tau .         \tag{28}
\]
若 \(U-H\) 全在初始两对跖片的同侧半弧内，所有外移动作的 \(e^2\) 均不大于初始平均反射平方。试词可以是原电增量的多时距和，可以另外使用 (6) 的读法。由多种方案拼同一列时，必须对每个方案的内积余项分别开平方计入 (27)。

固定紧连通规范群和十月轨迹。设某个支撑相在 \(0<E<g\) 有谱权。[有界回拉](../uv53/README.md)及[多位置构造](../thermal-entropy/ENTROPY.md)给一批 \(M\asymp R^3\) 个实平移词，\(Q_0\ge q_*>0,\ Q_4>e^{-4g}Q_0\)。对于任意大但先固定的物理 \(A\)，在上述移端范围内 \(D\ge q_*^2 e^{-2gA}\)，用**补弧**上的反射副本 \(Q_A\) 配出此界。因而若在同一提取有
\[
 e\to0,\qquad
             \mathcal B\le R^{\rho+o(1)},\qquad \rho\ge0,              \tag{29}
\]
取 \(\tau^2=R^{\rho+o(1)}\) 使 \(\sqrt{\mathcal B}/\tau\to0\)，就有 \(\nu\to1\)。趋零要求和上限都依先细化再放大体积的次序。若只能使 \(e\) 任意小，须先固定 \(A\)，再让误差小于所需的固定比例乘 \(q_*e^{-gA}\)，相应常数可随 \(A\) 和精度变化，指数 \(\rho\) 共用。

设 \(S_2(t)=2\log Z(t)-\log Z(2t)\)，\(Z\) 为含真空、最大本征值已归一的转移热迹。若每份这样的低窗探针都满足 (29)，且同一抽取在 \(t_R/\log R\to C>0\) 上满足 \(S_2(t_R)\le R^{\delta+o(1)},\ \delta+\rho<3\)，则
\[
                         \Delta_\xi\ge (3-\delta-\rho)/C             \tag{30}
\]
对所有被覆盖的支撑相成立。核算时若 \(\Delta_\xi<g<(3-\delta-\rho)/C\)，选 \(\rho+Cg<\gamma<3-\delta\)，取熵试态角度平方 \(R^{-\gamma}\)。由两片熵式，激活系数的对数除以 \(\log R\) 趋于 \(\gamma-\rho\)，双向能量费用除以 \(\log R\) 在先取大 \(A\)、小截断余量后至多为 \(Cg\) 加任意小量。于是 \(\log Z(t_R)\ge cR^{3-\gamma}\log R\)，与 \(S_2\ge\log Z\) 矛盾。这里秩尾在每个固定 \(R\) 先取细化时压掉。

**缺项**。这不是在 (30) 中得到一个数值。还没有以原作用证明 (29) 的同源逼近和费用幂，或相应的热迹幂上端。[斜向反射路线](../innovations59/THERMAL.md)可独立绕过 (29)，代价是改变体积幂并另核对边界差。
