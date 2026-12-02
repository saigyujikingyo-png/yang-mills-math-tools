# 阶段三十四　在均匀 Wilson 哈密顿量中同时加入正密度的中心通量

现把所有空间小方格的真实 Wilson 磁势打开。固定空间格距、连续时间以及 \(SU(2)\) 度量约定，记 \(e_\square(\tau,\Gamma)\) 为四条动态边上电能加 \(-\Gamma\operatorname{Tr} U_p/2\) 的单方环基态能量。用 \(S\) 的两组面作参考，其磁耦合取 \(\Gamma\)，所有剩余面的耦合取 \(\lambda\)。在周期盒 \(L=4n,\ V=L^3\) 中可写出一个规范不变的试探态 \(\Phi\)，其在**全部磁面都打开**的哈密顿量中的能量满足

\[
 \lim_{n\to\infty}\frac{\langle H\rangle_\Phi}{V}
       =\tfrac32 e_\square(\tau,\Gamma)+\tfrac18 e_\square(\tau,\lambda).
\]

当 \(\lambda=\Gamma=\gamma\)，这给通常空间均匀的 Wilson 哈密顿量以变分上界
\[
 \limsup_{n\to\infty}\frac{E_0(H_{\rm uniform})}{(4n)^3}
            \le \tfrac{13}{8} e_\square(\tau,\gamma).
\]
所用哈密顿量为 \(H=(2\tau)^{-1}\sum_e(-\Delta_e)-\gamma\sum_p P_p\)，未加常数。任意 \(\lambda\ne0\) 时单环地能严格负，因此变分改进在除以体积后仍严格为正。在 \(\tau=1,\Gamma=\lambda=8\)，相对于原双组试探态，单位顶点的上界下降约 \(0.27433511\)。这个量是同一个哈密顿量中两种试探态的平均能量差。给出激发谱下界仍需要独立估计。[单环与正负耦合](strong_layers.md) · [原双组态的能量与有理数端点](surface_energy.md)

## 可以同时切开的 \(V/8\) 个非分离环

取铺法 \(000,011\)。以基本立方体的最小角顶点作对偶坐标。选取从 \((x,y,z)\) 到 \((x+1,y,z)\) 的对偶边，其中
\[
 x\equiv y\equiv z\pmod2,\qquad
 \lfloor y/2\rfloor+\lfloor z/2\rfloor\equiv0\pmod2 .
\]
记对应的缺面集为 \(\mathcal C\)。每个这样的 \(yz\) 方格的四边是 \(S\) 上一条简单闭环。共有 \(N=V/8\) 条。不同 \(x\) 平面的曲线分离，同一平面的根点沿各轴以两个格距为步，因此不同的方格连顶点也不共享。

阶段三十三中穿过每个选中对偶边的两个 \(2\times2\) 见证矩形都在缺面的对偶图中，可缩，且只共该边。它们所含的其他 \(x\) 边均不在所选集。与选边同一行的另一个 \(x\) 起点奇偶相反，另外一行的 \(y\) 或 \(z\) 相差 2，恰使棋盘条件翻转。整条周期的长度为四的倍数，跨周期也保留这项判断。与可缩回路作模二交数，使每个 \(\partial q\) 可和其余所选缺面区分，给出这 \(N\) 个曲面同调类的线性独立性。若另一个缺面 \(r\) 的类是它们的线性组合，对系数为 1 的任一 \(q\)，两个矩形都须经过 \(r\) 对应的边，但它们只共 \(q\)。这不可能；全部缺面类均非零，故也排除了空组合。因此每一个其他缺面的类都在所选张成空间之外。[见证矩形、同调与中心翻转](surface_classes.md)

沿这 \(N\) 条互不相交的简单回路切开 \(S\)，补面仍连通。若它不连通，取切开后一个或数个分量使它与其余分量有公共切口。其在原曲面上的模二边界给出若干不同所选曲线的非空零和，违反独立性。补面亏格为 \(g-N\)，有 \(2N\) 条边界，Euler 示性数还是 \(-V/2\)。可在 \(L=4,8,12\) 上用模二消元直接重算独立性和遗漏的缺面数。[有限格核验](plaquette_surface.py)

## 切口数量随体积增长时的 Haar 积分

令 \(\Psi=\prod_{p\in S}h_\Gamma(U_p)\)，\(w=h_\Gamma^2,\ \int w=1\)，\(a_d=d^{-1}\int w\chi_d,\ F=3V/2\)。沿全部切口积分曲面内部，所选 holonomy 的联合类函数积分相对于 \(N\) 份归一化 Haar 的未归一化密度为
\[
 K(U_1,\ldots,U_N)=\sum_{d\ge1}d^{-V/2}a_d^F
                                      \prod_{j=1}^N|\chi_d(U_j)|^2,\qquad
 1\le K\le1+\sum_{d\ge2}d^{-V/4}.
\]
这里的第一个不等式用到 \(F\) 偶，第二个用到 \(|\chi_d|\le d\)。亏格增长使非平凡表示在切开正密度的把手后仍一致受抑。这个公式只用中心函数，固定基点的非交换 holonomy 仍有各自的共轭自由度。[带边界的有限格角色展开](https://arxiv.org/pdf/1901.09830#page=3) · [原曲面的逐边推导](plaquette_surface.md)

取任一实光滑类函数 \(b\)，\(\int b^2=1\)。写 \(J=\prod_{q\in\mathcal C} b(U_q)\)、\(\Phi=J\Psi\)。其范数平方为 \(Z_J=\int J^2 K\)，介于 1 和上式同一个上界之间。这里及下文写切口积分时，\(J\) 在所选 holonomy 上求值。其余缺面的中心字符在固定所有 \(S\) 面与所选面符号的子群中非平凡，故对所有 \(r\notin S\cup\mathcal C\) 有 \(\langle P_r\rangle_\Phi=0\)。对每个所选面，\(\langle P_q\rangle_\Phi=\int P b^2+O(\sum_{d\ge2}d^{-V/4})\)，误差对 \(q\) 一致。

利用双组态精确满足的乘积恒等式，记 \(X_e=\nabla_e\log h_p\cdot\nabla_e\log h_{p'}\)，\(p,p'\) 为共享 \(e\) 的入选面。则
\[
 \langle H\rangle_\Phi
  =F e_\square(\tau,\Gamma)+\frac1{2\tau Z_J}\int\Psi^2\sum_e|\nabla_e J|^2
  -\frac1{\tau Z_J}\int\Psi^2J^2\sum_eX_e
  -\lambda\sum_{q\in\mathcal C}\langle P_q\rangle_\Phi .
\]

第一项以后的电能积分只涉及所选的 \(4N\) 条互不重合的边。各边的独立 Haar 主项为 \(\int|\nabla b|^2\)，其余 \(N-1\) 个因子的 \(b^2\) 积分均为一，故逐边的相对误差由同一核界控制。关于 \(X_e\) 的项用 \(2\nabla w_p\cdot\nabla w_{p'}=\Delta_e(w_pw_{p'})-(\Delta_e w_p)w_{p'}-w_p\Delta_e w_{p'}\)。第一项将 \(\Delta_e\) 移给 \(J^2\)。若该边在某一切口，就积分一次 \(\Delta b^2\)，其独立 Haar 主项为零，误差至多为 \(\|\Delta b^2\|_1\sum_{d\ge2}d^{-V/4}\)。其余边这一项为零。后两项各在曲面角色公式里乘上 \(d^2-1\)，因而每条边的绝对贡献至多为常数乘 \(\sum_{d\ge2}(d^2-1)d^{-V/4}\)。将 \(3V\) 条边求和再除以体积，这些余项都趋零。因此
\[
 \lim_{n\to\infty}\frac{\langle H\rangle_\Phi}{V}
 =\tfrac32e_\square(\tau,\Gamma)+\tfrac18
       \left[\tfrac2\tau\int|\nabla b|^2\,dU-\lambda\int P b^2\,dU\right].
\]
括号正是全部四条动态边的类函数 Rayleigh 商。取其正基态 \(b=h_\lambda\) 得开头的公式。两个系统使用同一 \(\tau\)，无需对缺面作用取弱耦合展开。[从单个缺面开始的真实矩阵元](flux_energy.md)

用单环本征方程还可核对全部有限体积修正。设 \(s_d=d^{-V/2}a_d^F,\ C_d=d^2-1,\ M_d=\int b^2|\chi_d|^2,\ B_d=\int(\Delta b^2)|\chi_d|^2\)，于是 \(Z_J=\sum_ds_dM_d^N\)。在 \(b=h_\lambda\) 时有
\[
 \langle H\rangle_\Phi-F e_\square(\tau,\Gamma)-N e_\square(\tau,\lambda)
  =\frac{N}{2\tau Z_J}\sum_ds_d B_d M_d^{N-1}
    -\frac{3V}{4\tau Z_J}\sum_ds_d C_d M_d^N .
\]
第一项来自单环方程与 \(\Delta_eJ^2\) 贡献合并，第二项来自两张强面上的 Laplacian。两项的 \(d=1\) 都严格为零。可进一步给出**同时对全部 \(\Gamma,\lambda\) 一致**的有限体积误差。把 \(B_d\) 的 Laplacian 移给 \(|\chi_d|^2=\sum_{j=0}^{d-1}\chi_{2j+1}\)，有
\[
 |B_d|\le\|\Delta|\chi_d|^2\|_\infty
 =\sum_{j=0}^{d-1}\big\{(2j+1)^2-1\big\}\,(2j+1)=2d^2(d^2-1).
\]
等号在单位群元取到。用 \(M_d\le d^2,\ Z_J\ge1\)，上一式给出
\[
 \left|\frac{\langle H\rangle_\Phi}{V}
   -\tfrac32e_\square(\tau,\Gamma)-\tfrac18e_\square(\tau,\lambda)\right|
 \le \frac{7}{8\tau}\sum_{d\ge2}(d^2-1)d^{-V/4}.
\]

这项构造保留了密度 \(1/8\) 的新通量，可以与只在线性空间内加入单个缺面比较。后者对归一化态的第一步耦合按 \(\sqrt V\) 增长。这里把这些通量同时相乘，能量改进达到了 \(V\) 量级。对全部激发态和长时间演化的控制仍待建立。
