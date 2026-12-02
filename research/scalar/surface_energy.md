# 双层 Wilson 试探态的能量密度与能量涨落

取偶边长 \(L\ge4\) 的三维空间周期格，\(V=L^3\)。任选两种不同的方环铺法，记所选方格组成的曲面为 \(S\)。每个链接独立取归一化 \(SU(2)\) Haar 测度。电能是 \((2\tau)^{-1}\sum_e(-\Delta_e)\)，两组面均有势 \(-\Gamma\operatorname{Tr}U_p/2\)，其余面磁耦合为零。给 \(SU(2)=S^3\) 以单位半径度量，故维数 \(d\) 的不可约表示的正 Casimir 为 \(C_d=d^2-1\)。\(e_\square=e_\square(\tau,\Gamma)\) 为四条动态边组成的单环基态能量，\(h>0\) 是其光滑实中心波函数，\(\int h^2=1\)。定义
\[
 \Psi=\prod_{p\in S}h(U_p),\qquad
 E_{\rm trial}=\frac{\langle\Psi,H\Psi\rangle}{\|\Psi\|^2},\qquad
 K=\int_{SU(2)}|\nabla h|^2\,dU .
\]
则有两个精确的热力学极限
\[
 \lim_{L\to\infty}\frac{E_{\rm trial}}V=\frac32 e_\square,\qquad
 \lim_{L\to\infty}\frac{\langle(H-E_{\rm trial})^2\rangle_\Psi}V
        =\frac{K^2}{\tau^2}.
\]
角括号均用归一化试探态。第一个极限的误差对所有实 \(\Gamma\) 有共同指数界。第二个极限取固定 \(\tau>0,\Gamma\)。当 \(\Gamma\ne0\)，\(K>0\)，能量标准差为 \(K\sqrt V/\tau+o(\sqrt V)\)。因此可以从该态得到双层的真空能量密度上界；对低激发谱的控制仍需引入其他态。[单环 Hamiltonian 与四种铺法](strong_layers.md) · [曲面拓扑、角色展开及范数](plaquette_surface.md)

## 每条共享边的精确平均

曲面有 \(F=3V/2\) 张面、\(3V\) 条边和 Euler 示性数 \(\chi=-V/2\)。每点六条半边由两个没有公共配对的匹配组成一个六圈，所以是曲面点。全部空间链接都在 \(S\) 中，故 \(S\) 连通。三个坐标对偶圈分别穿越 \(S\) 零次或 \(L\) 次，基本对偶小方格穿越两次，所以 \(S\) 模二是若干立方体的边界，从而可定向。[独立的局部与全局验证](plaquette_surface.py)

令 \(w=h^2\)，记
\[
 a_d=d^{-1}\int w(U)\chi_d(U)\,dU,\qquad
 Z=\|\Psi\|^2=\sum_{d=1}^\infty d^\chi a_d^{F},\qquad
 M_j=Z^{-1}\sum_{d=1}^\infty C_d^j d^\chi a_d^{F}\quad(j=1,2).
\]
其中 \(\chi_d\) 是维数 \(d\) 的角色。\(a_1=1,\ |a_d|\le1\)，且 \(F\) 为偶数，故 \(Z\ge1\) 且 \(M_j\ge0\)。任一面换成另一光滑中心权，只需在角色公式内换掉这一面的系数。这来自逐边矩阵元正交及顶点的指标收缩，也能处理有导数的插入。光滑性保证角色级数逐项微分、积分成立。[Bonati 与 Rossi 对有限格角色公式的推导背景](https://arxiv.org/pdf/1901.09830#page=3) · [Rusakov 的曲面角色公式](https://doi.org/10.1142/S0217732390000780)

对边 \(e\) 的两个入射面 \(p,q\)，设
\[
 X_e=\nabla_e\log h(U_p)\cdot\nabla_e\log h(U_q).
\]
单环本征方程和 Laplacian 乘积律给出
\[
 (H-Fe_\square)\Psi=-\tau^{-1}\Psi\sum_e X_e.
\]
对同一个边变量积分时，仅 \(p,q\) 两张面的权重依赖它。紧群 Haar 分部积分给出
\[
 \begin{aligned}
 Z\langle X_e\rangle_\Psi
 &=\tfrac14\int \nabla_e w(U_p)\cdot\nabla_e w(U_q)\!
                       \prod_{r\ne p,q} w(U_r)\prod_i dU_i\\
 &=-\tfrac14\int (\Delta w)(U_p)\prod_{r\ne p}w(U_r)\prod_i dU_i
 =\tfrac14\sum_d C_d d^\chi a_d^{F}.
 \end{aligned}
\]
单边左右乘法及求逆在双不变度量下都为等距，故这里的边 Laplacian 正好是面 holonomy 上的 \(\Delta\)，没有额外的四边因子。四条边各自的单面贡献已经计入 \(e_\square\)。这给出有限盒的精确能量及一致界
\[
 \frac{E_{\rm trial}}V=\frac32 e_\square-\frac{3M_1}{4\tau},\qquad
 0\le\frac32 e_\square-\frac{E_{\rm trial}}V
 \le\frac{3}{4\tau}\{\zeta(V/2-2)-\zeta(V/2)\}.
\]
这里 \(\zeta\) 为 Riemann zeta 函数。当 \(\Gamma\ne0\) 时 \(w\) 非常数，至少一个非平凡 \(a_d\) 非零，故有限盒的修正严格为正。

## 方差留下哪些局部项

写 \(b=\sup_{SU(2)}|\nabla\log h|<\infty\)，\(\epsilon_m=\sum_{d\ge2}d^{-m}\)。在两个边的入射面集合不相交时，可连续对两条边作前述分部积分，一共把两张不同面的权重换成 \(\Delta w\)。故对所有这类边对有
\[
 \langle X_e X_f\rangle_\Psi=M_2/16,\qquad
 0\le M_2\le\sum_{d\ge2}(d^2-1)^2d^{-V/2}.
\]
每条边至多有七条边与其共享入射面，计入它自身。对这些边对可用小圆盘的精确边际。

取 \(D\) 为一条边邻接的两面，或者取为 \(e\ne f\) 共享一面时全部三面。这些都是嵌入的闭圆盘。两张外面来自同一铺法，无法共享链接。若 \(e,f\) 是公共方格上的相邻边，两张外面只碰公共端点；若是相对边，它们分离。边长 \(L\ge4\) 排除了这几个方格在周期边界处的自识别。去掉圆盘内部留下一个连通曲面，亏格不变，有一个边界分量。

在圆盘的边界各链接固定时，外部权重只依赖其环 holonomy \(U\)，具体为
\[
 B_D(U)=\sum_d d^{\chi-1}a_d^{F-|D|}\chi_d(U),\qquad
 \|B_D-1\|_\infty\le\epsilon_{V/2}.
\]
边界环的色指标留下一个 \(\chi_d(U)\)，外部示性数为 \(\chi-1\)。这也可从 Schur 正交关系沿边收缩得到。自由圆盘上的权重 \(\prod_{p\in D}w(U_p)\) 总积分为 1，可依次积分外面的自由边。对任意仅用圆盘内和边界链接的有界观测量 \(A\)，因此
\[
 |\langle A\rangle_\Psi-\langle A\rangle_D|
 \le 2\|A\|_\infty\,\epsilon_{V/2},
\]
因为 \(Z\ge1\) 且 \(Z-1\le\epsilon_{V/2}\)。下标 \(D\) 指所有圆盘链接按 Haar 积分、边界自由的分布。

在两面圆盘中，将每张面的 holonomy 从公共边起点出发写成 \(U_e V_p,U_e V_q\)。若原词是 \(A U_e^{-1}B\)，求逆并循环移位便得 \(U_eA^{-1}B^{-1}\)。两者对每个 \(U_e\) 的 \(h\) 值相等，因为 \(SU(2)\) 中每个元素共轭于其逆且 \(h\) 为中心函数。因此此换基点在求导前已是函数恒等式。定义 \(\langle Y(U),X\rangle=\partial_t\log h(e^{tX}U)|_{t=0}\)。按 \(U_e\mapsto e^{tX}U_e\) 改变公共边，两个梯度在同一个基点的同一 Lie 代数标架上分别等于 \(Y(U_eV_p),Y(U_eV_q)\)。若改换公共基点标架，二者同作 \(Y(kUk^{-1})=\operatorname{Ad}_kY(U)\)，点积保持不变。给定公共边，积分两侧一边各自独有的自由链接后，两个 holonomy 独立且各服从 \(w\,dU\)。相应梯度向量 \(Y\) 有零均值，因为 \(w\nabla\log h=\nabla w/2\)；其协方差与所有伴随旋转对易，故二阶矩为 \((K/3)I\)。得到
\[
 \langle X_e^2\rangle_D=K^2/3.
\]
对三面圆盘，令 \(p\) 为公共面，\(q\) 为只附着于 \(e\) 的外面。积分 \(q\) 的一个自由链接，将 \(\nabla_e\log h(U_q)\) 在权重 \(w(U_q)\) 下平均为零，另外三个梯度均与该链接无关。因此 \(\langle X_eX_f\rangle_D=0\)。

对有序边对求和。因 \(|X_eX_f|\le b^4\)，与 \(e=f\) 的圆盘结果相差的全部近邻项给出的误差至多 \(42b^4\epsilon_{V/2}\)（已除以 \(V\)）。远对至多 \(9V^2\) 个，故
\[
 \left|\frac{\tau^2}V\langle(H-Fe_\square)^2\rangle_\Psi-K^2\right|
 \le 42b^4\epsilon_{V/2}+\frac{9V}{16}M_2.
\]
最后扣除均值平方，右侧再增加至多 \(9VM_1^2/16\)。对固定 \(\Gamma,\tau\) 所有余项按体积指数趋零。这里的正方差系数来自同一条边的两个独立三分量梯度；仅保留平均能量会漏掉这一项。

利用留下的局部涨落，在正密度的分离双面圆盘上加入实乘子可以严格降低整个双层试探能量密度。改进量由单环基态的 \(\langle P\rangle,\langle P^2\rangle\) 给出。[稀疏圆盘的显式变分改进](surface_dressing.md)

## 边界与可复算检查

若在格中保留若干完整方格，全部链接仍独立取 Haar 并保留其电能，而且每个沿公共边相连的面分量都至少有一条自由边界边，则 \(\|\Psi\|^2=1\)，并有 **\(E_{\rm trial}=F e_\square\) 精确成立**。在角色展开中，先积分仅属一张面的自由边会迫使其面标签为平凡表示，之后沿公共边传遍整个分量。任何 \(\Delta w\) 插入都给零。边界边本身只有一个入射面，不产生 \(X_e\)。因此这个平均值结论也允许切割后有些面分量仅共享顶点。固定边界链接或固定非平凡边界 holonomy 会改变积分；若还删去边界电能，单面本征方程的四边计数也要改。上面的方差极限是针对原偶周期格的声明。

直接检验一次系数可取光滑正权 \(w=1+\chi_2/4\)。它用于角色积分核验。此时 \(a_1=1,\ a_2=1/8\)，其余皆零。若取两张边界完全相同而取向相反的方盘粘成球，则 \(Z=1+1/16\)，任一共享边的交叉平均为 \(3/68\)。直接在单群变量上积分，交叉平均亦为 \((4Z)^{-1}\int|\nabla w|^2=3/68\)。在上述 \(L=4\) 双层曲面上，得到 \(Z=1+2^{-320}\)、\(\langle X_e\rangle_\Psi=3/[4(2^{320}+1)]\)。任意实际单环基态应代入其自身的 \(a_d(h^2)\)。两种几何的比对检验了 Laplacian 符号、\(1/4\) 及 Euler 幂次。

对实际单环，用 \(P=\operatorname{Tr}U/2\) 有 \(K=\tfrac{\tau}{2}(e_\square+\Gamma\langle P\rangle_h)\)。例如在 \(\tau=1,\Gamma=8\)，保留 24 个角色，用上下两组 Ritz 端点及完整算子残差得到有理包围
\[
 -2.19468089\le e_\square\le-2.19468088,\quad
 0.78218940\le K\le0.78218941,\quad
 0.61182026\le K^2\le0.61182028.
\]
下列片段调用已有单环程序。\(P\) 的算子范数至多为 1，归一化近似基态与真基态的 \(L^2\) 误差 \(\delta\) 对期望产生至多 \(2\delta\) 误差。几何方面，另对 \(L=4,6,8\) 的六对铺法分别遍历全部 4,608、15,552、36,864 个两面或三面补片，逐个验证示性数为一且边界是一条连通的简单圈。[单环有理谱包围程序](rotor.py) · [面和链接的构造](strong_layers.py)

~~~python
from fractions import Fraction as Q
from scalar.rotor import apply_plaquette, dot, enclosed_ritz, trial_state_error

r, n = Q(8), 24
diagonal = [Q(2*j*(j+2)) for j in range(n)]
lower_diagonal = diagonal.copy()
lower_diagonal[-1] -= (r/2)**2 / (2*n*(n+2)-2*r-16)
lo, _ = enclosed_ritz(lower_diagonal, -r/2)
hi, vec = enclosed_ritz(diagonal, -r/2)
levels = [(a[0], b[1]) for a, b in zip(lo, hi)]
ground = [Q(int(round(x*10**14))) for x in vec[:, 0]]
delta = trial_state_error(ground, levels, 0, r)
plaquette = dot(ground, apply_plaquette(ground)) / dot(ground, ground)
Kmin = (levels[0][0] + r*(plaquette-2*delta))/2
Kmax = (levels[0][1] + r*(plaquette+2*delta))/2
assert Q(61182026, 10**8) < Kmin**2 < Kmax**2 < Q(61182028, 10**8)
~~~
