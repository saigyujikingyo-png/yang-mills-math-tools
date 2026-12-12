# 补弧的同源配对直接给创新

沿 [第 59 轮 BUDGET](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/f4b42d0bf4bc79e5b86c18fec09cca2024dac4a3/research/strip-tilt59-2026-12-12/math_tools/handoffs/2026-12-12/strip-tilt59/BUDGET.md) 的真实端点和标签。这里采用一条不同的检验。把所有试缝放在与 \(U_i\) **相反的补弧**，从真实原配对直接下控创新。允许只收回一部分。以下每个 \(\mathcal E\) 都是实际两张原片，不设两弧等长。

## 1　固定读法的真实平方

写 \(F_i=E[U_i|\mathcal E]\)，\(|U_i|\le1\)，每个 \(\|F_i\|^2=D>0\)。先选固定协议和实向量表 \(V_i\)，不用任何标签。令
\[
 H_i=E_{\rm aux}\sum_j D_j^\top V_{ij}(Z_{j,*}),\quad D_j=X_j-X'_j .
\]
这是在给定原路径后积掉辅助缝和额外 Haar 框的**原路径函数**。也可用 (30) 的记录形式 \(H_i=E_{\rm aux}\sum_{j,l}v_{ijl}^\top Q_{jl}^{1/2}D_j\)，或 (35) 的强度平均。试验表先固定，标签仅在证明上取系数。

以 \(c_i\) 支付该读法在未发标记时的真实二次费用。记录式取 \(\sum_{jl} E|v_{ijl}|^2\)，热延拓取 (38) 的各缝之和。若在 \(t\in[\epsilon,1]\) 上按 \(w(t)dt\) 归一平均 (35)，则取
\[
       c_i=\frac1\beta\sum_j\int_\epsilon^1
                  w(t)^2 E|V_{ij,t}(Z_{j,t})|^2 dt .               \tag{46}
\]
同一读数有多种构造时只选一个，或按真实联合平方使用同一协议。逐输出坐标至多有 \(b\) 个不同位置 \(i\) 使用，按最终合成后的被积向量计。允许各位置共读所有输入。令 \(C=M^{-1}\sum_i c_i\)。

有 \(E H_i=0,\ E H_i^2\le c_i\)。记录式可用无标签指数比较在原点二阶展开。另一证明取辅助公平号，其条件偏置为 \(\delta f(\Omega)\)，\(f\) 有界实、均值零。读数的两种标签系数分别为正负一，(30)、(31)、(38) 或 (46) 各按原式给
\(\delta^2 |E fH_i|^2\le2\mathcal I c_i\)，而
\(2\mathcal I=\delta^2 E f^2+o(\delta^2)\)。
常标签给 \(E H_i=0\)。稠密性即得平方上端。试词若直接使用有界输入裁剪，可先在真实 \(L^2\) 表上取极限。该证明也给同一空间的整表 Gram 上端。

## 2　不必直接估算完整旧预测

取 \(Y_i=F_i/\sqrt D+\tau G_i\)，\(m_i=E[U_i|Y_{<i}]\)，
\(\nu=(MD)^{-1}\sum_i E|F_i-m_i|^2\)。设
\[
       R=M^{-1}\sum_i E U_i H_i,\qquad
       C_E=M^{-1}\sum_i\|\Pi_{\mathcal E} H_i\|^2\le C .
\]
给两端后，两弧独立。因此 \(E U_i H_i=E F_i H_i\)，对任意两个指定源也有同样的交叉等式。按 BUDGET (27) 的熵变分对 \(m_i\) 的有符号合成表，真实总费除以 \(M\) 至多为 \(bC\)。于是
\[
 |R|\le\sqrt{D\nu C_E}+\sqrt{2 bC\mathcal I/M},\qquad
 \boxed{\quad \nu\ge\frac{(|R|/\sqrt C-\sqrt b/\tau)_+^2}{D}.\quad}    \tag{47}
\]
若能直接验收 \(C_E\)，保留第一式更强。第二式 \(C=0\) 时按零读。只用原源与对侧的原配对，不能将同侧协方差当作 \(R\)。任意 \(U_i\) 条件于端点后仍可在本侧使用全部原场。

**最优记录读数。** 在一个固定的可预测协议内，对第 \(i\) 个源逐缝逐块取
\[
 v_{ijl}=P_{ijl} Q_{jl}^{1/2} E[D_j U_i\mid z_{j,<l}],
\]
其中 \(P_{ijl}\) 仅保留事先选好的实际输出坐标。则 \(R=C\)，且 \(0\le C\le D\)。这是正交投影，后一个不等式也由 \(C=R\le\sqrt{D C_E}\) 得出。此时 (47) 为 \(\nu\ge(\sqrt C-\sqrt b/\tau)_+^2/D\)。有限列的最佳线性读法由真实 Gram 的 Schur 补给出。不用在保留样本中学习真实后验。

**矩阵。** 若 \(U\) 为同一位置的多列，\(H\) 为试词列，\(R=E H U^\top\)，\(G\) 为完整费用 Gram，\(D=E F F^\top\)，则
\(0\preceq R^\top G^\dagger R\preceq D\)。
确实 \(G\succeq E H H^\top\)，再对 \((\Pi_{\mathcal E}H,F)\) 用正 Gram。对一实组合 \(u\) 用 \(G^\dagger Ru\) 即可。若要求 \(|u^\top U|\le1\)，需同时归一，例如 \(k\) 列按 \(\|u\|_2=1\) 合成时除 \(\sqrt k\)。同一布局应用于各位置后使用 (47)，不能把各列最优份额相加。

## 3　接回物理目标要核哪些项

若相同低窗、同一原端点序列上能使 \(|R|^2/(CD)\) 对梯形时间平均有共同下端 \(\eta>0\)，\(b\le R_{\rm box}^{\rho+o(1)}\)，则取噪声方差略高于 \(b\)，在每个固定物理移端长度下由 (47) 给 \(\liminf\bar\nu\ge\eta\)。此处 \(D\) 须如 [AUDIT](AUDIT.md) 有同一固定长度的共同正下端。若这些条件对所需的任意大固定长度、每个低窗见证和所覆盖各相成立，且同一提取的短圆热熵幂为 \(\delta<3-\rho\)，则
\[
                      \Delta_\xi\ge\eta(3-\delta-\rho)/C_{\log},    \tag{48}
\]
其中 \(t_{\rm short}\sim C_{\log}\log R_{\rm box}\)。按 (17) 取
\(\rho+C_{\log}g/\eta<\gamma<3-\delta\)，严格余量允许先略降 \(\eta\)，再压掉截断费和 \(1/A\) 端费。激活收益的对数系数至少为 \(\eta(\gamma-\rho)\)，超过双端能量系数 \(C_{\log}g\)。这是条件结论。若 \(\eta\) 只在每个固定长度上正且可任意快地衰失，此推法不成立。

[BUFFER](BUFFER.md) 和 [LIFT](LIFT.md) 给真实 Wilson 律的一族增长格步正例，物理支架收缩。它没有支付 (48) 的红外前提。
