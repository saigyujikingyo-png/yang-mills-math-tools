# 任意紧连通简单型的带电最低能

取固定紧连通 \(G\)，李代数 \(\mathfrak g\) 非阿贝尔简单。设
\(\widetilde G\) 为单连通覆盖，\(C=\ker(\widetilde G\to G)\)。采用真实三维周期空间 \(V=\prod L_i,\ 4\le L_i\le L=h^{-o(1)}\)，\(h=\beta^{-1/2}\to0\)。取任一固定忠实酉表示的归一实迹 Wilson 作用。价格 Hessian 决定内积，所有根、子代数和 Casimir 均用这个内积。时间单位是一格。保留站点 Gauss 投影，\(\lambda_\chi\) 为三根中心缝上特征 \(\chi=\prod_i\chi_i\) 的首值，\(\lambda_0\) 为真空首值。非平凡 \(\chi\) 时记
\[
    \delta_\chi=-\log(\lambda_\chi/\lambda_0),\qquad
    \kappa=(h^2/V)^{1/3}.
\]
\(O_*\) 的常数依赖于群及固定价格，可乘 \(L,1+|\log h|\) 的固定多项式。

## 1　只用覆盖根系的计算式

把 \(\chi_i\) 拉回到 \(Z(\widetilde G)\)。对 [ORBITS 节点表](../small-bridge79/ORBITS.md) 中每个标记基本余权 \(J\) 记
\[
 z_J=\exp(2\pi J),\qquad
 q_J=\#\{\alpha:\alpha(J)\ne0\}=C_{\rm ad}\|J\|^2,\qquad
 \mathfrak k_J=[\ker\operatorname{ad}J,\ker\operatorname{ad}J].
\]
这里采用实根角约定，\(\operatorname{ad}J\) 的特征值为 \(i\alpha(J)\)。\(C_{\rm ad}\) 由根平方和给出。令 \(E_{\mathfrak l}\) 是
\[
  -\frac12\Delta+\frac12\sum_{i<j}|[x_i,x_j]|^2
                 \quad\text{在 }\mathfrak l^3\text{ 上的最低能量}.
\]
对半单代数取各因子的和，对零代数取零。中心化子多出的一维自由方向只贡献谱底零。由 [ORDER (D1)](../small-bridge78/ORDER.md)，
\(D_J=E_{\mathfrak g}-E_{\mathfrak k_J}\ge e_D(C_{\rm ad}q_J)^{1/3}>0\)，
\(e_D\) 是半直线 Dirichlet 算子 \(-\partial_r^2/2+r\) 的首值。

定义 \(p_i=2\pi m_i/L_i,\ 0\le m_i<L_i\)，\(l(p)=4\sum\sin^2(p_i/2)\)，\(\omega(t)=2\operatorname{arsinh}(\sqrt t/2)\)，
\[
 \Phi_i(u)=\sum_p[\omega(l(p+ue_i/L_i))-\omega(l(p))],\quad
 c_i=\frac{\sqrt V}{L_i\sqrt{C_{\rm ad}}},\quad
 J_i=c_i\int_0^{2\pi}\!\sqrt{2\Phi_i(u)}\,du,\quad
 T_i^*=c_i\int_0^{2\pi}\!\frac{du}{\sqrt{2\Phi_i(u)}}.
\]
标量势在开区间严格正，端点为线性零点，由 [AXIS](../spatial-flux76/AXIS.md) 的一维行列式或端点零模直接得到。两个积分均有限。\(J_i\) 是与余权无关的轴系数。

**结论。** 对每个非平凡 \(\chi\)，
\[
 \boxed{\displaystyle
  -h\log\delta_\chi=
    \min_{\chi_i(z_J)\ne1}\big\{q_J J_i-\kappa D_J T_i^*\big\}
          +O_*(h^{7/10}).}                                         \tag{E1}
\]
候选总数有固定上界。最小首项至少 \(c/L\)，第二项的绝对值对每个候选至少 \(\kappa/P(L)\)，均比误差大。每个候选保留自己的轴与余权。若两组首项接近，仍以括号内整个数取小。

证明。先在单连通群上选一份忠实表示并以常数配平下层 Hessian。按 [RETURN (A27)](../small-coulomb79/RETURN.md)，左侧先用 \(1-\lambda_\chi/\lambda_0\) 取对数时，有右侧减误差的下界。反方向是 [ORBITS (R3)](../small-bridge79/ORBITS.md) 及 [SPLIT (S1)](../small-bridge78/SPLIT.md)。上端只需在一条可见的轴上走一条中心直路，其余半单变量贯穿全程。下端用每一对井之间都适用的权，先截在第一次碰到任一口井，再按 \(\chi\) 支付相位差平方。首项给分裂快于任何固定幂趋零，因而把 \(1-\lambda_\chi/\lambda_0\) 换为 \(\delta_\chi\) 改变左侧的量也小于任何正幂。最后 [COVER (Q1)](COVER.md) 对每一份非平凡下层字符给 \(O(h^{1+6/50})\) 的左侧绝对误差，得到 (E1)。[SHORT (Q6)](SHORT.md) 后续再把**分裂本身**的相对误差收紧到 \(O_*(h)\)。这个改进没有用于建立 (E1)，因而没有循环依赖。

## 2　哪些低能量会出现在局部真空读数里

* \(G=SU(4)/\{1,-1\}\) 时，覆盖上的轴特征只剩 \(k=0,2\bmod4\)。非零特征仍检测标记 \(1,3\)，\(q=6\)，用原度量下的 \(\mathfrak{su}(3)\)。若按商群的中心阶数拿 \(SU(2)\) 的系数，则首项与第二项都会变。
* \(D_l,\ l>4\) 时，向量中心和旋量中心有不同 \(q\)。若某轴只检测旋量中心而另一轴检测向量中心，先按 [RETURN §3](../small-coulomb79/RETURN.md) 各组取最长被检测轴，再在两个括号之间取小。
* \(G=SO(3), PSU(N),G_2,F_4,E_8\) 等中心平凡的群没有非平凡 \(\chi\)。此时 [第 71 轮](../spatial-well71/SPECTRUM.md) 给首个物理激发的格能 \(\kappa(E_1-E_0+o(1))\)，这里按同时伴随不变空间计重。

若 \(Z(G)\ne1\)，每个非平凡扇区的首能都远低于上述 \(\kappa\) 尺度。但对支撑在可收缩盒中的规范不变词，可以将每个中心缝移至支撑之外。移缝只差一次站点规范变换，故该词与三个中心作用对易，作用于真空时只落在平凡特征扇区。任意有限组此类词及其时间平移仍保持这一点。于是 (E1) 所读到的指数小量不能当成中性局域激发的能量。它们在整圈热迹中确实存在，能改变包含全部扇区的纯度判据。

极限范围也要单列。即使让格点数 \(L\) 无界增长，若 \(L=h^{-o(1)}\)，在指定对数裸轨迹上也有 \(aL\to0\)。这里的真空和能量都是原有限空间的真空和格能。要控制固定物理支撑、扩盒、各支撑相与局域词的共同正指数，还要另外估计连续极限。
