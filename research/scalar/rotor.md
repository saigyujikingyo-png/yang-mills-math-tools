# 阶段十三　单方格上对磁耦合完整求和

沿[阶段十二](vacuum.md)提示的组合 \(\lambda=\beta_s\beta_t\)，取连续时间 Hamiltonian，以 \(1/\tau\) 为能量单位。先把一个空间正方形的全部四条边设为动态。Gauss 约束后，物理态是绕行群元的类函数。对 \(P=\operatorname{Tr}(U)/2\)，记 \(C_\lambda(t)\) 为基态中的连通自关联。下表同时给出真实的最低激发能 \(G\)、等时方差和探针在最低激发上的归一化谱权 \(w_1\)。能量、方差区间包括全部自旋。

| \(\lambda\) | \(G\) | \(\lambda C_\lambda(0)\) | \(w_1\) 下界 |
|---:|---|---|---:|
| 1 | [6.057972, 6.057973] | [0.246171, 0.246172] | 0.998901 |
| 16 | [13.076396, 13.076397] | [1.261144, 1.261145] | 0.962531 |
| 64 | [29.308400, 29.308401] | [1.382224, 1.382225] | 0.993092 |
| 256 | [61.413023, 61.413024] | [1.441263, 1.441264] | 0.998568 |
| 1024 | [125.458332, 125.458333] | [1.470668, 1.470669] | 0.999670 |

比如已知 \(G\in[G_-,G_+]\) 时，对所有 \(t\ge0\) 有 \(w_1 e^{-G_+t}\le C_\lambda(t)/C_\lambda(0)\le e^{-G_-t}\)。最低能级的谱权与方差同时出现，后者会在弱裸耦合时趋零。[完整证书](rotor.py)

## 表象、全谱与截断证书

置 \(P=\cos\theta\)。每条边贡献单位 \(S^3\) 转子的动能，四条边在物理特征标基 \(\chi_n\) 上给对角元 \(2n(n+2)\)。磁势 \(-\lambda P\) 在相邻标签之间的矩阵元为 \(-\lambda/2\)。等价地，将类函数乘以 \(\sin\theta\) 做酉变换后，在 \((0,\pi)\) 得 Dirichlet 算子
\[
 H=-2\partial_\theta^2-2-\lambda\cos\theta .
\]
令 \(\theta=2z\)，其第 \(j\) 个能级是 \(b_{2j+2}(-\lambda)/2-2,\ j=0,1,\ldots\)，\(b_n\) 是奇 Mathieu 函数的特征值。一维 Sturm 振荡定理保证第一激发 \(\psi_1\) 只有一个零点 \(\theta_*\)，真空 \(\psi_0>0\)。选定相位后 \((\cos\theta-\cos\theta_*)\psi_1(\theta)\) 两侧均同号，因此 \(\langle\psi_1,P\psi_0\rangle\ne0\)。用单面谱与 Mathieu 方程核对是格点 Hamiltonian 的已有基准。[Ligterink、Walet、Bishop 的单面归约](https://arxiv.org/abs/hep-lat/0001028) · [NIST 的特征值约定](https://dlmf.nist.gov/28.2) · [SciPy 的固定版本与 Mathieu 检查](https://github.com/scipy/scipy/blob/v1.11.4/scipy/special/tests/test_basic.py#L604)

保留标签 \(0,\ldots,N-1\)。被舍去的整个子空间能量至少为 \(D=2N(N+2)-\lambda\)，且它与保留部分只有最后一条跃迁。以头三个标签试探给 \(E_2\le U=16+\lambda\)。选 \(D>U\)，消去外部子空间。在 \(z\le U\) 时，截断矩阵最后一个对角元最多须减去 \((\lambda/2)^2/(D-U)\)。在此修正矩阵和未修正矩阵上分别计算低能级，即得完整谱的上下界。浮点本征值仅用于选区间端点，随后对两端精确计算三对角矩阵顺序主子式的符号变化。程序也检查高能尾部的分离条件。

将数值试探向量的坐标乘 \(10^{14}\) 再取整，得可精确计算的 \(\phi_j\)。对其归一化，取 Rayleigh 均值 \(e_j\) 与完整空间残量 \(r_j=(H-e_j)\phi_j\)，保留新生成的第 \(N\) 个标签。若其它能级距 \(e_j\) 至少为 \(d_j\)，选相位后 \(\|\phi_j-\psi_j\|\le\epsilon_j=\sqrt2\|r_j\|/d_j\)。因 \(\|P\|\le1\)，试探等时方差与真实方差之差不超过 \(6\epsilon_0\)。试探跃迁振幅的绝对值减 \(\epsilon_0+\epsilon_1\) 给真实振幅下界，再平方并除以方差上界给表中的 \(w_1\)。保留子空间的外侧矩阵元也进入方差，所有开方均向外取整。

## 弱裸耦合端的能隙与标量谱权

置 \(y=\lambda^{1/4}\theta\)，将 \(H+\lambda+2\) 除以 \(\sqrt\lambda\)。得到半轴渐长区间的 Dirichlet 算子 \(-2\partial_y^2+W_\lambda(y)\)，其中
\[
 W_\lambda(y)=\sqrt\lambda[1-\cos(y/\lambda^{1/4})],\qquad
 2y^2/\pi^2\le W_\lambda(y)\le y^2/2 .
\]
任意固定紧集上 \(W_\lambda\to y^2/2\)。紧支撑试探给上谱界，有界动能和二次势下界给紧性，用极小极大原理得各固定低能级及其本征投影收敛。极限是奇谐振子，置 \(y=\sqrt2\,x\) 后能量为 3、7、11 等。欲将无界的极限探针 \(x^2\) 带入，只须控制矩。对低能本征函数 \(\psi\) 用 \(y^m\) 乘基态型恒等式，得
\[
 2\|(y^m\psi)'\|^2+\langle y^{2m}W_\lambda\rangle
  =E\langle y^{2m}\rangle+2m^2\langle y^{2m-2}\rangle .
\]
取 \(m=1,2\)，结合 \(m=0\) 的能量界得一致六阶矩。这保证 \(W_\lambda\psi_0\) 的平方范数也收敛。半轴真空等价于全线的 \(n=1\) 奇本征态，其 \(x^2\) 的方差为 \(3/2\)。从 \(x^2\) 中扣均值后，它将此态全部送入 \(n=3\) 态。于是
\[
 \frac{G}{\sqrt\lambda}\to4,\qquad
 \lambda C_\lambda(0)\to3/2,\qquad w_1\to1,\qquad
 \frac{C_\lambda(u/\sqrt\lambda)}{C_\lambda(0)}\to e^{-4u}.
\]
这里的弱裸耦合极限是在固定四条空间边上取的。[Mathieu 大参数特征值渐近](https://dlmf.nist.gov/28.8)

**阶段判断。** 对 \(\lambda\) 完整求和以后，这个最小空间块的标量能隙按 \(\sqrt\lambda\) 增长，原始方差却按 \(1/\lambda\) 缩小。单块无法代表跨越许多格点的低动量态。[下一阶段](box_modes.md) 同时增加三个空间方向的块宽，计算真正立方盒中最慢规范不变态的速率和标量能见度。

~~~bash
OPENBLAS_NUM_THREADS=1 python3 -B -m scalar.rotor
~~~
