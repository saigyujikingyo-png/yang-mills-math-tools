# 同一有质量场中，固定最坏端片和平均真实端片的标度

强耦合四维 Wilson 盒的证明可以对每一对远片值一致成立。要把估计移向较细裸格，是否仍应追求这种一致性，可以在一个已知有隙、可完全求解的四维场上检验。[四维强耦合的空间消元](mixed_paired_spatial_dirichlet.md) · [按真实端片平均的纯度判据](mixed_paired_spatial_affinity.md)

取一个实高斯场，作用为 \(\tfrac12\sum[(\nabla\phi)^2+(aM)^2\phi^2]\)，普通周期为时间 \(m=2k\)、空间 \(L=2m\)，\(\ell=ma\)。空间正交 Fourier 模 \(\mathbf n\) 在时间方向的格能量满足
\[
 4\sinh^2(E_{\mathbf n}/2)=(Ma)^2+4\sum_j\sin^2(\pi n_j/L).
\]
给定整张远片 \(X\)，另一张片 \(Y\) 在每个实模上的条件律是高斯，其均值为 \(\rho_{\mathbf n}X_{\mathbf n}\)，\(\rho_{\mathbf n}=\mathrm{sech}(kE_{\mathbf n})\)，条件方差为 \(S_{\mathbf n}=\tanh(kE_{\mathbf n})/(2\sinh E_{\mathbf n})\)。反演原时间周期三对角精度矩阵也给出这些量。

选两张固定远片，一张全为零，另一张的无量纲格场各点均为一。这项扰动在归一化空间零模上有大小 \(\sqrt V\)，因而两个**真实**条件分布间的精确 KL 为
\[
 D_{\rm unit}=\frac{V\rho_0^2}{2S_0}
 =\frac{2V\sinh E_0}{\sinh(mE_0)}
 \ \sim\frac{16M\ell^3}{\sinh(M\ell)}\,a^{-2}.
 \tag{1}
\]
任何要求对所有这种远片给相同固定上限的估计，在这个有隙模型上也会失败。此处的单位位移明确取在无量纲格场中。

若按两张独立平衡远片的真实律取平均，得到的却是
\[
 E_{X,X'}D(p_X\Vert p_{X'})=\sum_{\mathbf n}\frac1{\sinh^2(kE_{\mathbf n})}.
 \tag{2}
\]
其连续极限有限。具体说，两个平衡切片的空间平均之差的方差为 \(\coth(kE_0)/(V\sinh E_0)=O(a^2)\)。将它乘到式 (1) 上，恰好得到式 (2) 的一项零模成本。其余非零动量仍需逐模相加，均已进入右侧。

| \(M\ell=8\)，一份场 | \(m=6\) | \(m=12\) | \(m=24\) | \(m=48\) | \(m=96\) |
|---|---:|---:|---:|---:|---:|
| 两张均匀固定片的 KL | 6.115 | 15.012 | 52.017 | 200.391 | 793.977 |
| 两张平衡片平均，全动量 KL | 0.06346 | 0.02603 | 0.02077 | 0.01961 | 0.01932 |

表中有限格的零模同时用独立周期矩阵反演核对。此前含六份实场的连续和 \(\mu=0.1153894233\)，对应单份场的极限约 \(0.01923157\)。[全模数值和与作图](mixed_paired_spatial_affinity_control.py) · [绘图](mixed_paired_spatial_boundary_covariance.png) · [连续尾的向外区间](mixed_paired_fixed_anchor_entropy.md)

对四维 \(SU(2)\)，上述发散是可解标度对照。一个具体可检验的替代是，在块 \(i\) 和前缀 \(\eta\) 上，用某组规范不变量 \(z(x)\) 的正二次型控制远片条件响应。若能证明 \(D_i\le(z(x)-z(x'))^{\mathsf T}B_i(\eta)(z(x)-z(x'))\)，其中 \(B_i\succeq0\)，可先对真实的 \(x\sim J(dX\mid\eta)\) 和独立 \(x'\sim J_X\) 求平均。右侧等于 \(B_i\) 与两个条件协方差之和、再加两个均值之差的外积的迹配对。这保留不同空间动量的真实权重。实际 Wilson 格上仍需找出覆盖完整块的 \(B_i\)，并控制所有块的迹和。已测的两档非零空间模以及随机弦边可对这个方向作独立检验。[真实四维空间模](mixed_paired_spatial_information_probe.md) · [弱裸耦合的完整条件块](mixed_paired_spatial_pin_entropy.md)

在单条 Wilson 弦边上，以已读磁面的 \(R_b\) 为参照，已经可以给出显式的定向六面源核。平均密度差的平方等于该核的正二次型，低密度处的额外代价可用四次正尾控制。原粗格全部八库的预定参数检验中，四次尾判据给每弦工作上端 \(0.00314\)，尚高于直接积分两个密度的上端。[显式核、平均迹与尾部证明](mixed_paired_spatial_clipped_covariance.md) · [实际八库、Haar 参照和已知磁面参照](mixed_paired_spatial_clipped_probe.md)
