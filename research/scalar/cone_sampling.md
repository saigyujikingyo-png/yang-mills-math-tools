# 在固定物理间距上读取完整的低能投影

给定一个正的候选质量 \(m\)，可以为每个正时间场词构造一个空间取样，使它在 \(0<E<m\) 中的向量与原词完全相同。采样点之间的物理距离 \(s\) 可以固定，只需 \(s<\pi/m\)。这个结论使用连续真空的联合能量动量谱条件，也适用于无质量理论。它让长时间测量有一个明确的空间分辨率要求。对有限格距 Wilson 模型的动力学，另有[完整盒内条件估计](flat_patch_cost.md)和[固定物理墙距的直接测量](wall_measurements.md)。

## 空间取样的谱

在一个有联合平移谱的真空 Hilbert 空间中取 \(v\)，令 \(U(x)=\exp(i\mathbf P\cdot x)\) 为整体空间平移，令 \(H\) 为哈密顿量，取光速为 1。其联合谱满足 \(E\ge|\mathbf p|\)。选取 \(m<\Lambda<\pi/s\)，令实偶函数 \(\widehat h\in C_c^\infty(B_\Lambda)\) 满足 \(0\le\widehat h\le1\)，并在 \(|\mathbf p|\le m\) 取值 1。采用 \(\widehat h(p)=\int h(x)e^{ip\cdot x}\,d^3x\)，则 \(h\) 是 Schwartz 函数。对任意固定偏移 \(o\) 定义
\[
 v_h=\int_{\mathbb R^3} h(x)U(x)v\,d^3x,\qquad
 w=s^3\sum_{n\in\mathbb Z^3}h(o+sn)\,U(o+sn)v .
\]
积分和级数均在范数中绝对收敛。平移谱表示中，\(v_h\) 的乘子是 \(\widehat h(p)\)。对调制后的 Schwartz 函数逐坐标作 Poisson 求和，\(w\) 的乘子为
\[
 A(p)=\sum_{k\in(2\pi/s)\mathbb Z^3}e^{ik\cdot o}\widehat h(p-k).
 \tag{1}
\]
各个半径 \(\Lambda\) 的支撑球两两不交，故 \(|A|\le1\)，相位不影响对角谱权。除 \(k=0\) 项外，每一项都只落在 \(|p|\ge E_*:=2\pi/s-\Lambda\) 处。由光锥条件，同一区域中的能量满足 \(E\ge E_*\)。于是
\[
 {\bf1}_{[0,m)}(H)w={\bf1}_{[0,m)}(H)v,\qquad
 {\bf1}_{[0,E_*)}(H)(w-v_h)=0.                                     \tag{2}
\]
把绝对值平方对联合谱测度积分，任意能量集合 \(I\) 还满足
\(\nu_w(I)=\nu_{v_h}(I)+\nu_{w-v_h}(I)\)。不同空间动量支撑使交叉项恰为零。因此 \(C_u(t)=\langle u,e^{-tH}u\rangle\) 满足
\[
 0\le C_w(t)-C_{v_h}(t)\le e^{-tE_*}\|v\|^2 .
 \tag{3}
\]
这里的正指数只控制空间取样增加的动量副本；原场在 \(0<E<m\) 内可能具有的谱权在式 (2) 中完整保留。[Poisson 求和与格点对偶](https://people.math.harvard.edu/~elkies/M272.19/sep16.pdf) · [Shannon 的带限取样原文](https://doi.org/10.1109/JRPROC.1949.232969) · [十月提交中的前向光锥与谱条件](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicTheory.lean#L268-L276)

有限和也给出与场词无关的相对误差。截取 \(|n|_\infty\le J\) 得 \(w_J\)，令 \(\varepsilon_J=s^3\sum_{|n|_\infty>J}|h(o+sn)|\)。在整个动量空间 \(|A-A_J|\le\varepsilon_J\)。取 \(\varepsilon_J<1\)，则对任何 Borel 集 \(I\subset[0,m)\)，
\[
 (1-\varepsilon_J)^2\nu_v(I)\le\nu_{w_J}(I)
 \le(1+\varepsilon_J)^2\nu_v(I).
\]
这个有限和可直接用于谱窗是否为空的判断。式 (3) 的精确正分解使用完整的和。

## 接到实际场词与 Wilson 数据

取任意一个固定、点彼此分离且均处在正时间的场词 \(b\)。\(U(x)v_b\) 把该词所有插入整体移动 \(x\)，词内的相对位移不变。十月重建在欧氏 Gram 空间给出此平移，物理空间与之等距满射并交织平移，各字符相都有前向锥谱条件。[正时间点词的空间平移](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/OS/Dynamics.lean#L57-L63) · [空间与物理平移的等同](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Next/ROTATIONS/Axis.lean#L158-L164) · [满射及谱投影](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Projection.lean#L20-L45) · [各相的锥条件](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Projection.lean#L124-L127)

若以边长 \(s\) 的规则空间网读取一个有 \(k\) 个插入的词，只需最多 \(k\) 个相应偏移的空间网及各标签固定的格点支架。还能使每个词只使用一张网。取十月构造自身的格距 \(s_j=a_j=1/D_j\)，其中 \(D_j\) 是前 \(j\) 个整数细分因子的乘积；这些物理网逐级嵌套。选 \(j_0\) 使 \(s_{j_0}<\pi/m\)，把词的各插入空间坐标限制在稠密集合 \(\bigcup_{j\ge j_0}s_j\mathbb Z^3\)，取 \(o=0\)。每个有限词的坐标落在某一张 \(s_b=s_j\) 的网上，其所有 \(s_b n\) 平移也落在该网。点词关于分离坐标在 Hilbert 范数中连续，故这些词仍生成稠密子空间。每个词可用不同的 \(s_b\)，候选能窗 \(m\) 则共同。一个空间取样只控制**整个词**的总动量，任意两次场插入之间的中间态仍可有大动量。[场词对插入位置的范数连续性与稠密性](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Work/B14.lean#L99-L140) · [尺度分母及嵌套周期](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L39-L100)

固定词、有限截断 \(J\) 和每个有限时间差。在每级 \(N\ge j\)，\(R_{N,j}=D_N/D_j\) 是整除该级周期边长的整数，故 \(R_{N,j}a_N=s_b\) 严格成立。用 \(R_{N,j}n\) 平移同一个格点词，支架在有限个交点邻域。取足够大的物理周期使这组有限点避开周期缝。取原来的格距极限，再取体积子列极限，即得到有限和的混合反射矩。各项的反射左词与右词有正时间间隔，各自内部点仍分离。同一空间坐标可在不同时间重复。固定周期的强位置定理覆盖模周期无碰点；体积极限用分离紧集的一致一阶差分界与有序涂抹收敛识别。最后可取 \(J\to\infty\)。相选择使用混合谱对正时间差分的正性与相参数的连续性。加权和的截断、格距、物理体积和长时间在这里没有交换。[强位置定理及相选择的逐条核对](wall_fields.md) · [同一构造中的分离点与涂抹极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L26-L39) · [混合谱窗传至指定相](phase_words.md)

## 用稀疏的物理时间检查下一条估计

对上述每个 \(w\)（也可选取 \(\varepsilon_J<1\) 的 \(w_J\)）取 \(\ell,t_0>0\)。在无限时间真空定义
\[
 D_n=C_w(t_0+n\ell)-C_w(t_0+(n+1)\ell)
 =\int_{(0,\infty)}e^{-t_0E}(1-e^{-\ell E})e^{-n\ell E}\,d\nu_w(E).
\]
若其正能谱非空，记其下缘为 \(E_b\)。把上式看作 \(z=e^{-\ell E}\) 的正测度矩，矩的 \(n\) 次根趋于支撑的最大值。事实上 \(z\le z_{\max}\) 给出上界，每个 \((z_{\max}-\epsilon,z_{\max}]\) 的正质量给出下界。于是
\[
 \lim_{j\to\infty}\left(D_{2^{j+1}}/D_{2^j}\right)^{1/2^j}=e^{-\ell E_b}.
 \tag{4}
\]
若 \(D_0=0\)，该向量已无正能谱。为证明共同阈值 \(m\)，足以对上述稠密词族的每个取样向量给出式 (4) 左侧至多 \(e^{-m\ell}\)；等价地，对每个 \(m'<m\)，最终 \(D_{2n}\le e^{-m'\ell n}D_n\) 可只取 \(n=2^j\)。靠 (2) 或有限和的双侧比较，这会排除原词在 \((0,m)\) 的全部谱权。若 \(D_n\) 只按 \(n^{-p}\) 衰减，倍时比值本身也趋向小于 1 的 \(2^{-p}\)，但其 \(n\) 次根趋于 1。这一检验区分临界幂律与真空隙。[原谱矩判据](positive_time.md) · [无隙墙的四维临界对照](flat_patch_cost.md)

式 (4) 使用完整正时间墙历程的反射矩。积分掉内点一般会在墙作用中生成跨多个时刻的相互作用。把单时刻墙数据直接当作 Markov 切片来作双端方差，在无隙模型中也可产生接近 1 的读数。可以保留原 Wilson 完整切片进行双端实验，或直接用墙历程测 \(D_n\)。目前缺少的是原作用在无界物理时间上的非微扰估计。抑制倒格动量副本只处理了式 (3) 的余项。[真实消元诱导的时间相互作用](column_elimination.md) · [粗切片的无隙检验](adaptive_scalar.md)

### 从一个有限时间读数得到正下界所需的额外估计

令 \(d_n=D_n/D_0\)。对一个非零差分谱定义 \(J_n=d_{2n}/d_n^2\)。这个量至少为 1，它是 \(u=e^{-t_0H/2}(I-e^{-\ell H})^{1/2}w\) 与 \(e^{-n\ell H}u\) 在 Hilbert 空间中夹角余弦平方的倒数。在任一固定正整数 \(n_0\) 处出发，沿倍增时刻把 \(\log d_{2n}=2\log d_n+\log J_n\) 相加，再用正矩的极限，可得精确式
\[
 -\ell E_b=\frac{1}{n_0}\left(\log d_{n_0}
     +\sum_{j=0}^\infty 2^{-j-1}\log J_{2^j n_0}\right).
 \tag{5}
\]
每个遗漏项都非负，所以只计算有限项时，得到的是谱下缘的上界。现在有一个能给相反方向结论的定量任务。若能在这些倍增时刻证明 \(J_n\le A n^p\)，其中 \(p\ge0\)，那么
\[
 E_b\ \ge\
 \max\left\{0,-\frac{1}{n_0\ell}\log\!\big[d_{n_0}A(2n_0)^p\big]\right\}.
 \tag{6}
\]
这里用了 \(\sum 2^{-j-1}=1,\ \sum j2^{-j-1}=1\)。\(A,p,n_0\) 允许依赖给定的词，最后的正谱阈值需要对稠密族共同成立。对原 Wilson 作用，这个角度代价的上界以及同一连续轨迹上的有限时间读数尚待建立。

可解检验取 \(\ell=1\) 和 \(d_n=e^{-\mu n}(1+n)^{-3}\)，它是平移了 \(\mu\) 的 Gamma 正测度的矩。无隙的 \(\mu=0\) 与有隙的 \(\mu=1/2\) 给出相同的 \(J_n=[(1+n)^2/(1+2n)]^3\)。对所有 \(n\ge1\)，\(J_n\le(4/3)^3 n^3\)。将同一个界与两个模型各自在 \(n_0=16\) 的读数配合，式 (6) 分别给出 0 和大于 0.32 的谱下界。因而一个固定时间的衰减和此后谱权重新集中的代价可以分别检验。图中使用另一组正谱 \(C(n)=e^{-\mu n}(1+n)^{-3}\) 演示式 (4) 的有效质量趋向不同阈值。

![空间动量副本处在低能窗之外，以及有隙与无隙正谱的倍时读数](cone-sampling.png)

### 有限 Wilson 空间盒里，这项夹角代价来自哪里

记 \(\mu\) 为上文 \(D_0\) 归一化后的正能差分谱测度。在任意固定有限空间格上，原 Wilson 单步转移在规范不变空间是正的紧算子，归一化使真空本征值为一。紧性也可直接从紧群上有限乘积的连续积分核得到。在无限时间真空中，只要词的差分谱非零，它所见的最大非真空转移本征值就有正的权重 \(w_b\)。这给实际有限格 **所有** \(n\) 的上界 \(J_n\le1/w_b\)：分子 \(d_{2n}\le e^{-n\ell E_b}d_n\)，分母中 \(d_n\ge w_b e^{-n\ell E_b}\)。即使各格点上的读数都满足这个估计，\(w_b\) 在增大空间或减小格距时仍可趋零。在零空间耦合、任意 \(\beta_t>0\) 的可解 Wilson 校准中，基本面只含一个非真空转移本征值 \([I_2(\beta_t)/I_1(\beta_t)]^4\)，\(w_b=J_n=1\)，式 (6) 给出它的精确可见能量。[Wilson 正转移的原始构造](https://doi.org/10.1007/BF01614090) · [时间核的角色系数与四边基本面](discrete_strong_time.md)

向连续阈值推广时，可以把一根谱线换作窄能带。若已知对充分小的 \(u>0\)，\(\mu([E_b,E_b+u])\ge c u^p\)，取 \(u=1/(n\ell)\) 得 \(d_n\ge e^{-n\ell E_b-1}c (n\ell)^{-p}\)，故 \(J_n\le e(n\ell)^p/c\)。反向也有可检验内容。若从倍增时刻 \(n\) 起有 \(J_{2^jn}\le A(2^jn)^p\)，式 (5) 给
\(e^{n\ell E_b}d_n\ge[A(2n)^p]^{-1}\)。设 \(u_n=\log[2A(2n)^p]/(n\ell)\)，能量超过 \(E_b+u_n\) 的贡献至多为 \(e^{-n\ell u_n}\)，所以 \(\mu([E_b,E_b+u_n])\ge[2A(2n)^p]^{-1}\)。这说明所需的是谱下缘附近**有足够的权重**，并配合式 (6) 中实测或解析的衰减；先前已知的逐词低能权重上界给的是另一个方向。[原构造中低能权重的量词与方向](phase_words.md)

例如取归一化正谱 \(\mu(dE)\propto e^{-1/E-E}\,dE,\ E>0\)，其低能质量小于 \(u\) 的每个固定幂，谱下缘仍为零。在 \(\ell=1\) 时 \(d_n\) 正比于 \((1+n)^{-1/2}K_1(2\sqrt{1+n})\)，故 \(\log J_n\sim(4-2\sqrt2)\sqrt n\)。这个正谱甚至不满足任何固定的多项式夹角界。这里使用普通正谱例来检验逻辑方向。[Bessel 积分表示](https://dlmf.nist.gov/10.32.E10) · [大参数渐近](https://dlmf.nist.gov/10.40.E2)

数值核对在三维周期盒逐点求和后做离散 Fourier 变换，与动量副本展开作独立比较。用 9,261 个动量，取倒格间距 8、\(\Lambda=3\)、\(m=1.5\)、粒子质量 0.45，展开误差低于 \(2\times10^{-14}\)，首个非零副本的能量为 6.01685。若改用在 \((8,0,0)\) 也有低能 0.45 的正色散，该点出现幅度为 1 的副本，说明有限模型只具有转移正性时确实还缺少谱锥这个前提。[三维求和与反例的复算](cone_sampling.py)

~~~bash
python3 -B -m scalar.cone_sampling
python3 -B -m scalar.cone_figure
~~~
