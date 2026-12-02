# 单组强面环函数在均匀 Wilson Hamiltonian 下的精确残差

在偶边长 \(L\ge4\) 的周期三维空间格上，令 \(V=L^3\)、\(\tau>0\)、\(W_p=\operatorname{Tr}U_p/2\)。四种铺法中任选一组 \(\alpha\)，它的 \(n_s=3V/4\) 个四边环互不共边，恰好用完所有空间链。把任意函数的变量限制为这些环的共轭类，允许各环之间任意相关。对这个空间中的每个归一化波函数 \(\Phi\)，均匀磁耦合 \(\gamma\) 的 Hamiltonian 都会产生大小恰为 \(3|\gamma|\sqrt V/4\) 的正交分量。四种铺法各取一个产品地态，再作任意线性叠加，在固定非零耦合下也保留 \(\sqrt V\) 级的绝对能量残差。[方环铺法与 Hamiltonian 约定](strong_layers.md) · [Kogut–Susskind 的格点 Hamiltonian](https://doi.org/10.1103/PhysRevD.11.395)

## 漏掉的每个磁面进入不同的中心字符

在完整空间链的乘积 Haar 测度中，以双不变度量定义电能 \(K=(2\tau)^{-1}\sum_e(-\Delta_e)\)。写

\[
 H(\gamma)=K-\gamma\sum_p W_p,\qquad
 H_\alpha(\Gamma)=K-\Gamma\sum_{p\in\alpha}W_p .
\]

令 \(\mathcal K_\alpha\) 为强环共轭类生成的 \(L^2\) 子空间，\(P_\alpha\) 为其正交投影。每个函数都满足所有顶点的 Gauss 约束。电能保持该子空间，因为作用于同一环任一条边的 Laplacian 在环 holonomy 的函数上给出同一个群 Laplacian。这先在光滑类函数上成立，再由角色乘积的正交基与自伴闭包延拓。乘以任一 \(W_p,\ p\in\alpha\) 也保持该空间。

考虑中心变换 \(U_e\mapsto s_e U_e,\ s_e=\pm1\)，其中每个强环的四个 \(s_e\) 的乘积等于 \(+1\)。这些变换保持每个强环 holonomy 与 Haar 测度。在其作用下，\(\mathcal K_\alpha\) 全部属于平凡字符，而 \(W_q,\ q\notin\alpha\) 按 \(\prod_{e\subset\partial q}s_e\) 变换。每个弱面 \(q\) 的四条边分别属于四个不同强环，因为两个不同基本面至多共一边。弱面的字符因而非平凡。若两个弱面的字符相同，两者边集的对称差在每个强环内必须为空或为整个强环。这个条件来自四个符号乘积为一的群的湮灭子，它由全零与全一两个指数向量组成。该对称差在任一强环内至多占两条边，所以只能为空，两个弱面必然相同。

由此得到 \(P_\alpha W_q P_\alpha=0\)，对 \(q\ne r\) 还得到 \(P_\alpha W_q W_rP_\alpha=0\)。对角项也能精确求出。在四条独立 Haar 边组成的强环中，任何至多三条指定边都与完整 holonomy 独立，因为可对一条剩余边作 Haar 平移或取逆。条件于所有强环的 holonomy，每个弱面用到的四个边变量仍彼此独立且服从 Haar。弱面 holonomy 因而服从 Haar。由归一化角色正交性 \(\int W_q^2\,dU=1/4\)，故作为有界算子恒等式，

\[
       P_\alpha W_q W_rP_\alpha=\tfrac14\delta_{qr}P_\alpha
       \qquad(q,r\notin\alpha).
\]

这保留了完整的非交换群乘法与顶点约束。以 \(\mathbb F_2\) 消去强环边界向量后作独立检查，\(L=4,6,8,10\) 的每种铺法分别有 \(144,486,1152,2250\) 个互异且非零的弱面字符。[生成基本面及其链边界](strong_layers.py) · [公开 Wilson 格点测量实现](https://github.com/claudio-bonati/yang-mills)

## 正交残差与短时演化

当 \(\Phi\in\mathcal K_\alpha\cap D(H)\)、\(E\in\mathbb R\) 时，强环子空间内的分量为 \((H_\alpha(\gamma)-E)\Phi\)，各弱面方向彼此正交。弱面数为 \(n_w=3V-n_s=9V/4\)，因此

\[
 \boxed{\quad
 \|(H(\gamma)-E)\Phi\|^2
   =\|(H_\alpha(\gamma)-E)\Phi\|^2
      +\frac{9}{16}\gamma^2 V\,\|\Phi\|^2 .
 \quad} \tag{1}
\]

在 \(\mathcal K_\alpha\) 中允许任意相关的试探函数时，式 (1) 给出统一的绝对残差下界。取 \(H_\alpha(\gamma)\) 的任意物理环类本征函数及其本征值即可达到等号中的第二项。对于归一化初态，实时间演化还有

\[
 \lim_{t\to0}\frac{\|(1-P_\alpha)e^{-itH(\gamma)}\Phi\|^2}{t^2}
   =\frac{9}{16}\gamma^2V .
\]

这是每个固定有限盒的导数。将这一泰勒系数用于固定 \(t\) 的热力学极限，还需要一致的余项控制。

令单强环基态为 \(h>0\)，\(\int h^2\,dU=1\)，令 \(\Omega_\alpha=\prod_{p\in\alpha}h(U_p)\) 为 \(H_\alpha(\Gamma)\) 的基态。记 \(v_h=\operatorname{Var}_{h^2 dU} W\)。在其概率律中，各强环独立。由式 (1) 直接得到真实均匀 Hamiltonian 的方差

\[
 R^2=\operatorname{Var}_{\Omega_\alpha} H(\gamma)
    =\frac{3V}{4}(\Gamma-\gamma)^2 v_h
       +\frac{9V}{16}\gamma^2. \tag{2}
\]

## 四组产品地态叠加时相消的上限

四组取同一 \(\Gamma\)，四态在均匀 Hamiltonian 下的能量均值 \(\bar E\) 相同。记 \(z\) 为任意两个不同态重叠的统一上界。两组强面的几何可独立核查。每个顶点的两套完美匹配无公共边而并成单一六圈，整个一维骨架连通。穿过选中面的对偶边给一个模二上闭链，它在任一坐标直周期环上取值 \(0\) 或 \(L\bmod2=0\)，故可以给两侧立方体一致选色和取向。所得闭曲面有 \(F=3V/2\) 个面和 \(\chi=-V/2\)。逐边 Schur 正交收缩给出维数因子 \(d^{-1}\)，每个顶点留一个闭合色指标，给因子 \(d\)。写 \(a_0=\int h\,dU\)，角色展开由此给出

\[
 a_0^F\le \langle\Omega_\alpha,\Omega_\beta\rangle
     \le \zeta(V/2)a_0^F .
\]

下界利用 \(F\) 为偶数，上界利用 \(|\int h\chi_j\,dU|\le (2j+1)a_0\)。对非零 \(\Gamma\)，\(a_0<1\)。这也核对了真空乘积的重叠对数除以体积趋于 \((3/2)\log a_0\)。[逐面取向、精确角色和及其尾界](plaquette_surface.md) · [Bonati–Rossi 的闭曲面格点角色积分](https://doi.org/10.1103/PhysRevD.99.054503)

令 \(M=2|\Gamma-\gamma|n_s+|\gamma|n_w\)。由每个 \(W_p\in[-1,1]\) 及 \(H_\alpha(\Gamma)\) 的本征方程，逐构型有
\[
 |(H(\gamma)-E)\Omega_\alpha|\le (|E-\bar E|+M)\,\Omega_\alpha .
\]
若 \(\psi=\sum_{\alpha=1}^4 c_\alpha\Omega_\alpha\)，则 \(\|\psi\|^2\le(1+3z)\sum_\alpha|c_\alpha|^2\)。两个不同态的残差交叉内积绝对值至多 \(z(|E-\bar E|+M)^2\)，同一态的对角项为 \(R^2+(E-\bar E)^2\)。利用 \(\sum_{\alpha\ne\beta}|c_\alpha c_\beta|\le3\sum_\alpha|c_\alpha|^2\) 得到，当 \(6z<1\) 且 \(R^2-6zM^2>0\) 时，

\[
   \frac{\|(H(\gamma)-E)\psi\|^2}{\|\psi\|^2}
      \ge \frac{R^2-6zM^2}{1+3z}\qquad(\psi\ne0).
\]

固定 \(\Gamma,\gamma\ne0\)，\(M=O(V)\) 而 \(z\) 指数小，因此在四态张成空间中同时对 \(E,\psi\) 优化，所得残差平方与 \(R^2\) 相差至多 \(O(V^2 a_0^{3V/2})\)。取 \(\tau\Gamma=8,\ \tau\gamma=2,L=8\)，有 \(\tau M=6912\)、\(\tau^2R^2\ge1152\)，角色尾界给 \(z<6.12\times10^{-38}\)。于是对任意这四态的归一化叠加及任意实 \(E\)，\(\tau^2\|(H-E)\psi\|^2>1152-10^{-28}\)。可用已有的有理数尾界复算此端点。

~~~python
from fractions import Fraction
from scalar.plaquette_surface import overlap_at_eight

z = overlap_at_eight(8)
lower = (1152 - 6 * z * 6912**2) / (1 + 3 * z)
assert lower > 1152 - Fraction(1, 10**28)
~~~

以上结果约束试探波函数的绝对能量残差。按体积归一的能量涨落仍可趋零，真实基态的能量和其上的谱隙均需另外估计。两组地态逐构型相乘会进入新的波函数空间，其缺面字符要按并集曲面的同调重新计算。[两组曲面缺面的中心字符](surface_classes.md)
