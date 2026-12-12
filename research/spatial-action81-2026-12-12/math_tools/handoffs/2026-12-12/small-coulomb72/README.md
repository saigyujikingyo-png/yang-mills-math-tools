# 原 Wilson 电核的二次修正与快模频率

固定紧连通简单 Lie 群和忠实酉表示，归一实 Hilbert–Schmidt 度量，各边概率 Haar。三维空间周期 \(4\le L_i\le L\le\beta^{1/100}\)，\(V=\prod_i L_i\)。每步电核除真实单边积分的 \(3V\) 次幂，保留全部顶点的 Gauss 投影。以下定理在任一个中心平坦井的酉坐标中成立。

* [ZERO (C1)–(C7)](ZERO.md) 从固定根坐标精确换到零均值顶点规变。切片体积因子 \(V^{-d/2}\) 与真实规积分中的 \(V^{d/2}\) 抵消。在同时共轭不变的物理空间上，可选一个对称核代表。它的主项是以中点横向度量 \(g_u\) 给出逆协方差和归一幅度的 Gaussian。大规变和四阶余项均按原 Haar 估计。
* [FREEZE (C8)–(C15)](FREEZE.md) 取 \(\kappa=(\beta V)^{-1/3},\ \tau=\beta^{-1/2}\)，实际边对数为 \(y=\kappa\widehat x+\tau z\)，\(x\) 在每方向取常值，\(z\) 横向且各方向平均为零。在 \(|x|+\|z\|\le\Theta\le\kappa^{-1/100},\ \Theta\ge1\) 的双端支架上冻结背景。真实电核等于自由积核乘以 \(1+\kappa^2({\cal H}_0+{\cal H}_h)\) 加余核。两项分别是慢、快位移的中心化 Hermite 二次式。余核逐点受自由积核略微增宽至 \(1+1/V\) 后乘 \(C L^{13}\kappa^{5/2}\Theta^2\) 控制，此系数除以 \(\kappa^2\) 至多 \(C\beta^{-3/100}\)。
* [COVARIANT (C16)–(C25)](COVARIANT.md) 在快基态上，电项对负对数的二次系数为 \(\frac12\operatorname{Tr}(D_h\omega'(D_h)M_h)\)。这里 \(D_h\) 是非零动量上的零背景磁 Hessian，\(\omega(u)=\operatorname{arcosh}(1+u/2)\)，\(M_h\) 是横向度量亏损的二次项。合入磁 Hessian 和快激发回返后可用协变频率核验。每个 \(p\ne0\) 都有
\[
  \operatorname{Tr}_{E_p}(H_2+\ell(p) M_h)
               = 2c_{\rm ad}\sum_i\cos(p_i)|x_i|^2 .
\]
该式对非交换 \(x_i\) 也成立。总系数是 (C20) 的 \(c_{\rm ad}\sum_i S_i |x_i|^2\)。按本轮主稿将轴系数另记为 \(D_i\) 时，\(D_i=-S_i\)。

这里的核替换只在物理子空间上保证同一算子。根规变与零均值规变的核代表不要求逐点相同。快模求和始终排除普通动量 \(p=0\)。将该块也移入协变快频率会产生多余的 \(|q|\) 项。恒定背景的快能量计算不负责慢态谱窗、其他井及高阶磁顶点，单独不能推断物理尺度的质量隙。

## 核验

从项目根运行

    python3 -IB math_tools/handoffs/2026-12-12/small-coulomb72/check.py

或在本目录运行

    python3 -IB check.py

只需 Python 3 标准库。脚本在 \(4^3\) 上用整数和有理数逐频核对非交换 \(SU(2)\) 的原磁 Hessian 与电度量抵消，在 \(4\times5\times4\) 上再做独立数值求和。另核实际根体积、同谱、单边归一及窗口指数。详见 [SOURCES](SOURCES.md)。
