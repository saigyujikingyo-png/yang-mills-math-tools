# 任意周期 Wilson 格上的单面指数矩

设四维长方周期格有 \(V=\prod_iN_i\) 个站点，\(N_i\ge3\)，每个基本面取一个正取向。固定紧群的有限维酉表示 \(\rho\)，记 \(s(U)=1-\operatorname{ReTr}\rho(U)/\dim\rho\)、\(Y_p=\beta s(U_p)\)，Haar 概率给出 Wilson 配分函数 \(Z(\beta)\)。固定一种面取向 \(o\)，令 \(Z_o(t)\) 表示该取向全部面的耦合为 \(t\)、其余仍为 \(\beta\) 的配分函数。对任意面 \(p\) 及 \(0<a<1\)，

\[
 \mathbb E_\beta e^{aY_p}
 \le \left[\frac{Z_o((1-a)\beta)}{Z(\beta)}\right]^{1/V}
 \le \left[\frac{Z((1-a)\beta)}{Z(\beta)}\right]^{1/V}.                 \tag{1}
\]

所有周期都可独立取奇数或偶数。对固定 \(o\)，更一般地令第 \(x\) 个面有耦合 \(t_x\ge0\)。其配分函数满足

\[
       Z_o(\{t_x\})\ \le\ \prod_{x\in\Lambda}Z_o(t_x)^{1/V}.             \tag{2}
\]

同取向的每一层要么全是切片内的面，要么全是跨一个时间步的面。这一点使两个方向的传播都可使用正算子。原始 Wilson 转移构造由 Lüscher 给出，下文写出所用的非均匀耦合版本。[Lüscher，Communications in Mathematical Physics 54 (1977)](https://doi.org/10.1007/BF01614090)

## 两类层及其规范投影

任选一轴为时间，周期为 \(N\)。在一个切片的空间边上以积 Haar 定义 \(L^2\)，取切片各顶点规范变换的不变子空间 \(\mathcal H\)。在每步积分该步的所有时间链接，就在两切片之间插入规范平均 \(P\)。在周期闭合处也按原 Wilson 律积分这些链接。写 \(M\) 为半个切片空间作用的指数乘法 \(\exp[-\beta\sum_{p\,{\rm spatial}}s_p/2]\)。令 \(D_{\mathbf t}\) 是各空间边卷积 \(K_{t_e}\) 的张量积，卷积核为 \(k_t(q)=\exp[-t s(q)]\)。\(M\) 与 \(P\) 对易。每个 \(k_t\) 是类函数，故各边的卷积与左右独立平移分别对易，即使 \(t_e\) 随边变化，\(D_{\mathbf t}\) 也与 \(P\) 对易。于是在 \(\mathcal H\) 上直接取迹，每步为 \(M D_{\mathbf t}M\)。这保留周期方向全部规范积分，改选哪条轴都无需额外的固定规范体积因子。

\(K_t\) 正且为迹类。事实上 \(\operatorname{ReTr}\rho(q)/\dim\rho\) 是 \(\rho\oplus\bar\rho\) 的归一角色，其第 \(n\) 次幂是张量幂的归一角色。相应的卷积为有限秩正算子，归一 Haar 下的迹为 1。按 \(e^{-t}t^n/n!\) 相加就在迹范数中得到 \(K_t\)，也包括 \(t=0\)。因此标准单步 \(T=M D_{\boldsymbol\beta}M\) 以及替换一部分时间面耦合的单步都在 \(\mathcal H\) 上为正迹类。

设沿当前轴的第 \(j\) 层取该层实际的 \(t_x\) 分布。

* 若该轴垂直于 \(o\) 平面，改动发生于第 \(j\) 个切片内。令 \(G_j\) 乘上 \(\exp[\sum_{x\,\mathrm{in\ slice}\ j}(\beta-t_x)s(U_{x,o})]\)。这是有界的正规范不变乘法。原积分等于 \(\operatorname{Tr}(G_0T\cdots G_{N-1}T)\)。取 \(S_j=T^{1/2}G_jT^{1/2}\ge0\)，迹的循环性给出 \(\operatorname{Tr}(S_0\cdots S_{N-1})\)。
* 若该轴在 \(o\) 平面内，第 \(j\) 层改动的是从 \(j\) 到 \(j+1\) 的时间面。将有关空间边的 \(K_\beta\) 换成 \(K_{t_x}\)，其余保持 \(K_\beta\)。此时 \(S_j=M D_{\mathbf t_j}M\ge0\)，原积分同样为 \(\operatorname{Tr}(S_0\cdots S_{N-1})\)。面取反向时 \(k_t(q^{-1})=k_t(q)\)。

两种情形下，\(\operatorname{Tr}(S_j^N)\) 恰是把第 \(j\) 层的耦合分布沿该轴重复 \(N\) 次得到的真实周期配分函数。Schatten Hölder 给出

\[
 0<\operatorname{Tr}(S_0\cdots S_{N-1})
 \le\prod_{j=0}^{N-1}\|S_j\|_{\mathfrak S_N}
 =\prod_{j=0}^{N-1}[\operatorname{Tr}(S_j^N)]^{1/N} .               \tag{3}
\]

将 (3) 沿四条轴依次使用，已重复的坐标在以后每个切片中仍为常数。最后每个起点 \(x\) 给出一份全取向耦合 \(t_x\) 的模型，每份取 \(1/V\) 次幂，这就证明 (2)。令一个 \(t_x=(1-a)\beta\)，其余为 \(\beta\)，再用 \(s\ge0\) 得 (1)。证明也适用于任意维数的同取向面。

## 单面、稀疏面集及联合矩

令 \(C_\Lambda(a)=V^{-1}\log[Z((1-a)\beta)/Z(\beta)]\)。在四维对固定非平凡紧连通矩阵 Lie 群和忠实表示，已有的两棵树积分计数分别给出 \(Z(\beta)\ge e^{-C_GV}\beta^{-g(3V+1)/2}\) 及 \(Z(u)\le[C_G u^{-g/2}]^{3V-3}\)，其中 \(g=\dim G\)，\(\beta,u\ge1\)。这两个配分函数估计适用于各周期的所有奇偶组合。于是对固定 \(a<1\) 及充分大的 \(\beta\)，

\[
 C_\Lambda(a)\le C_{G,a}+\frac{2g\log\beta}{V}.
\]

若 \(N_{\min}\ge\beta^{1/20}\)，在 \([(1-a)\beta,\beta]\) 积分单位格点平均能量的估计，还得 \(C_\Lambda(a)=(3g/2)\log(1/(1-a))+O_{G,a}(\beta^{-1/80}\sqrt{\log\beta})\)。因此 \(a=1/2\) 已给全部上述真实周期格一致的指数尾 \(\Pr(Y_p>T)\le C_G e^{-T/2}\)。[周期树计数及配分函数](equilibrium_upper.md) · [单位格点平均能量](equilibrium_energy.md)

对属于 \(r\) 种取向的任意非空面集 \(A\)，先将同取向的 \(t_x\) 同时在该子集设为 \((1-a)\beta\)，再对 \(r\) 组使用普通 Hölder。得到

\[
 \mathbb E_\beta\exp\!\left(\frac{a}{r}\sum_{p\in A}Y_p\right)
       \le \exp\!\left(\frac{|A|}{r}C_\Lambda(a)\right),\qquad
 \Pr\!\left(\sum_{p\in A}Y_p\ge |A|t\right)
       \le\exp\!\left[-\frac{|A|}{r}(at-C_\Lambda(a))\right].       \tag{4}
\]

对固定图形的面组 \(p_i\)，若 \(u_i\ge0\) 且 \(\sum_i u_i<1\)，取 \(b>1\) 使 \(b\sum_i u_i<1\)，用 (1) 和普通 Hölder，即得 \(\exp(\sum_i u_iY_{p_i})\) 的一致 \(L^b\) 界。结合局域曲率的 Maxwell 联合弱收敛，这些指数矩及任意固定次数的裸能联合矩都收敛到相应高斯曲率平方的矩。单面极限为

\[
     \lim\mathbb E_\beta e^{aY_p}=(1-a/2)^{-g/2},\qquad 0\le a<1.
\]

对受控增长时距的裸面二点函数和任意固定阶时间差，可沿用有界截断的证明。取 \(T=A\log\beta\)，两端同时用 (1) 控制尾，故各周期的偶性条件均可去掉。得到的标度窗口仍满足 \(n^{8+j}=o(\beta^{1/100})\)。[平衡曲率局部极限、时间差系数及适用尺度](equilibrium_curvature.md)

## 确定性核验

二维 \(SU(2)\) 周期格的角色积分给出 \(Z=\sum_{\ell\ge0}a_\ell(\beta)^V\)，其中 \(a_\ell(t)=2e^{-t}I_{\ell+1}(t)/t\)。单面换耦合时只替换一个因子。取 \(a=1/2\)，在 \(5\times7,\ \beta=32\) 得单面矩 2.769298816、铺满面后的右端 2.781910754。在 \(9\times5,\ \beta=64\) 为 2.786726925 和 2.797221969。脚本还在三维有限群 \(\mathbb Z_2\) 的规范不变切片上独立构造 \(3\times2\times2\) 转移矩阵，分别检查切片内面和跨时间面，以及两个不对易正算子的一层铺满。该有限群用来验证 (3) 的矩阵代数。[核验脚本](plaquette_spreading.py)

```bash
OPENBLAS_NUM_THREADS=1 python3 -B -m scalar.plaquette_spreading
```
