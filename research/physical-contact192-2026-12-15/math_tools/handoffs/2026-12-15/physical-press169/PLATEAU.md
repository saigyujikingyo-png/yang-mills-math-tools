# 正交平台和真实后验的联合检验

2026-12-17，EX73–80。接 [WALL.md](WALL.md)、[PRESS.md](PRESS.md)。单变量后验下界还有一个缺口。平台过渡和界面变号可能发生在不同的场上。这里用同一个标量试探保留两者的联合分布，端点在二维费用下须有正容量。所有梯度和后验都在谱窗之外直接构造，只有被配对的一形式来自谱窗。

## 1　同一批原指标的正交平台

取平移多数版本 \(g_j=\sqrt{w_j}\)，用 [CF2–3、27、33–36](../physical-clock160/README.md)，或取 [IR73–74](../physical-inner167/README.md) 的 \(\widehat g_j\)。以下量对两种表同时成立。设 \(I_j={\bf1}_{A=j}\)，\(A\) 是原两片号，不是平移多数号。存在非负 \(c_j\) 使
\[
 \begin{gathered}
   0\le g_j\le1,\quad {\rm supp}(g_j)\cap{\rm supp}(g_l)=\varnothing
                 \quad(j\ne l),\qquad \sum_j c_j\le C/X,\\
   E|g_j-I_j|^2+\Pr(0<g_j<1)+L^2\|{\cal D}g_j\|^2\le c_j,\qquad
   \|Q_{D_r(x)}g_j\|^2\le c_j(r/L)^6
                  \quad (1\le r\le L/16).                       \tag{EX73}
 \end{gathered}
\]
对 CF 表取常数倍的 CF27 逐号误差加上该号多数与原号的平方差。后者的和由 CF1 给出，因为多数号若与原号不同，至少一半平移给出不同号。对 IR 表再加常数倍的 IR73 误差，局部方差经 Lipschitz 函数时用两份条件独立根。补号不作正号使用。单有 CF3 的某 \(cX\) 列不保证能与所要正窗的 \(c'X\) 维相交。这里可在 [EX45](WALL.md) 把 \(d_j\) 改成 \(d_j+c_j\)，只多删 \(O(X/K_0)\) 个原指标，而且两张表的费用可以先相加。

对同一好号集 \({\cal J}\)，\(y\) 支撑在 \({\cal J}\)，取 \(|h_j|\le1,\ \phi_j(t)=\int_0^t h_j\)，定义 \(F_y=\sum_j y_j\phi_j(g_j)/\sqrt{p_j}\)。逐点最多一列非零，比较两场时最多两列。以 \(C_{K_0}\) 记常数，EX73 立刻给
\[
 \begin{split}
 \|F_y-{\mathsf A}\operatorname{diag}(\phi_j(1))y\|^2
      +L^2\|{\cal D}F_y\|^2&\le C_{K_0}|y|^2/X,\\
 \|Q_{D_r(x)}F_y\|^2&\le C_{K_0}|y|^2(r/L)^6/X .
 \end{split}
\]
因此 [EX54、56](WALL.md) 适用。令 \(v_z,B\) 如 [EX59](PRESS.md)，\(w=\zeta v_z\)，取
\[
 \nu_{z,j}(D)=\sqrt{Z_*/p_j}\ E_\rho{\bf1}_{g_j\in D}
                          \langle w,{\cal D}g_j\rangle .
\]
由 EX56 和逐号选符号，
\[
 \boxed{\qquad
 \sum_{j\in{\cal J}}\|\nu_{z,j}-(Bz)_j\,dt\|_{\rm TV([0,1])}^2
                         =o(1)|z|^2 .\qquad}                      \tag{EX74}
\]
这里全部阈值可逐号独立选，无须乘 \(\sqrt t\)。令
\(C_j(t)\,dt=(Z_*/p_j)E_\rho{\bf1}_{g_j\in dt}|{\cal D}g_j|^2\)。
按 [EX46 后](WALL.md) 的局部坐标换元，此测度绝对连续，且好号有 \(\int C_j\le K_0\)。对 Borel \(J\subset(0,1)\) 与固定 \(\varepsilon>0\)，有
\[
 \begin{split}
 \sum_{j\in{\cal J}} |(Bz)_j|^2\int_J {dt\over C_j(t)+\varepsilon}
  &\le E_\rho\!\left[{\bf1}_{\exists j\in{\cal J}:\ g_j\in J}
                                      \sum_e |w_e|^2\right]
                                              +o_\varepsilon(1)|z|^2 .
                                                               \tag{EX75}
 \end{split}
\]
按 EX64 配平方，因闭支撑互斥，测试向量 \(\sum_j \sqrt{Z_*/p_j}(Bz)_j{\bf1}_J(g_j){\cal D}g_j/(C_j(g_j)+\varepsilon)\) 的平方没有交叉。右侧事件概率至多 \(C/X\)，且 [EX65](PRESS.md) 的同批正窗单位球上左边至少 \(|J|^2 m_*^2/(K_0+\varepsilon |J|)\)。取 \(\chi^\circ\)，过渡所占质量必须同时落在 \(\chi=1\) 的边上。此式包含时间边。不能把它与 EX65 的空间下端直接相加。

## 2　同一原场上的二元配对

给任意固定 \(C^1\) 函数 \(\Phi\) 在 \([0,1]^2\) 上，记 \(\Phi(0,0)=0\)，\(\Phi_i\) 为偏导。对单个好号用
\[
        F_j(U)=\frac1{\sqrt{p_j}} E_* \Phi(g_j(U),\pi_j).
\]
这里 \(\pi_j\) 是 [EX47、52](WALL.md) 的原场桥后验，先给 \(U\) 再积辅助变量。该试量仍满足 EX49 第一行（系数为 \(\Phi(1,1)\)）、EX54 及 \(\|{\cal D}F_j\|^2\le C/Z_*\)，常数只依赖 \(K_0\)、固定几何和 \(\|\Phi\|_{C^1}\)。第一项和导数项由三角不等式、EX53 单列版及 EX73。局部方差需另查。

给 \(D_r(x)^c\) 后取两份条件独立的场 \(U,U'\)。比较 \(F_j(U),F_j(U')\) 时先只换第一变量 \(g_j\)，这一项由 EX73 支付。余项是两场用**同一个** \(g_j(U')\) 作为参数的桥预测差。若切口不碰盒，两场的预测函数一样。碰盒时沿 EX54 把相应块高度移到较远端，移动后预测函数两场仍一样。每场至移动后函数之差，按 EX48 的耦合用
\[
 |\Phi(g_j(U'),\pi_j)-\Phi(g_j(U'),\pi'_j)|
           \le \|\Phi_2\|_\infty|\pi_j-\pi'_j| .
\]
这是对参数一致的逐点界，无须 \(g_j(U')\) 独立于原场。随后碰到的时长、中心个数、EX55 一律照旧。于是 EX56 可用。只知道两种标量各自有小局部方差，未必足以控制任意二元组合，这里使用了移动切口前的耦合。

令 \(w_j^v=\zeta v_{e_j}\)，\(V_j=V_{e_j}\) 如 [EX61](PRESS.md)，以上标 \(v\) 区别概率表。链式微分并配对得到
\[
 \begin{split}
 B_{jj}\Phi(1,1)
    ={}& E\!\left[\Phi_1(g_j,\pi_j)
                    \sqrt{Z_*/p_j}\langle w_j^v,{\cal D}g_j\rangle\right]\\
       &+ E\!\left[\Phi_2(g_j,\pi_j)
                     \sqrt{XL/(\beta p_j)}
                         \langle V_j,\nabla_Z\pi_j\rangle\right]+o(1).
                                                               \tag{EX76}
 \end{split}
\]
第二项的时间速度按 EX61 消失，第一项仍有时间分量。第二项可将 \(V_j\) 投影到 \((\omega,Z,g_j)\)，一般不能只投影到 \((\omega,Z)\)。EX76 对好号、固定上端的 \(C^1\) 球一致。即使两边各自的浓缩事件很稀少，这里仍读的是同一场 \(U\) 和同一号 \(j\)。

## 3　二维端点的容量

只用 EX59 第二张表。定义两份普通有限测度，\(\delta_{g_j,\pi_j}\) 指在相应二元点的单位质量，
\[
       \sigma_1=Z_* \sum_j E |{\cal D}g_j|^2\delta_{g_j,\pi_j},
 \qquad \sigma_2={2XL\over\beta}\sum_j E|\nabla_Z\pi_j|^2\delta_{g_j,\pi_j}.
                                                               \tag{EX77}
\]
此处 \(E\) 对后面整个乘积取期望。总质量由 EX73 和 EX50–53 分别上控于 \(C,\ (2L/n)\int\bar D\le C_\ell\)。不需要先找正窗，也不出现 \(v_z\)。记 \(\sigma=\sigma_1+\sigma_2\)。沿 \(p_*\to p>0\) 及两份测度在闭方形上弱收敛的任意子列，以 \(\sigma_i^\infty\) 指极限。每个 \(C^1\) 函数都有
\[
 \boxed{\qquad
 \int |\Phi_1|^2\,d\sigma_1^\infty+\int|\Phi_2|^2\,d\sigma_2^\infty
 \ \ge\ \tfrac12[-\log(1-p)]\,|\Phi(1,1)-\Phi(0,0)|^2 .
 \qquad}                                                        \tag{EX78}
\]
证明从 \(\Phi\) 减去常数，以 \(p_j\) 对 EX76 求和，第一份向量取
\((w_j^v,V_j/\sqrt2)\)，另一份向量的第二部分相应乘 \(\sqrt2\)。前者平方的加权和由 EX61、68 至多 \(2\kappa(p_*)+o(1)\)，后者由 EX77 上控。先固定 \(K_0\) 通过极限，再令 \(K_0\to\infty\)，损失至多 \(O(1/K_0)\) 的对角和消失，除以 \(2\kappa(p)>0\) 即得。因极限沿同一对测度取，所有固定 \(\Phi\) 都可试，无须逐个函数重取历史。若保留速度读数，令
\[
  W=\sum_jp_j E\big(|w_j^v|^2+\tfrac12|E[V_j\mid\omega,Z,g_j]|^2\big),
\]
则 EX78 的常数还能换成 \(p^2/\limsup W\)。分母若为零就已矛盾。用 \(W\) 时需另测原谱投影。

**必要的环带序列。** 令 \(b=(0,0)\) 或 \((1,1)\)，\(r_h=2^{-h},\ h\ge2\)，
\[
       A_h(b)=\{(s,t): r_h/2<|(s,t)-b|<r_h\}.
\]
取沿半径的台阶，内为一，外为零，中间以 \(1-3x^2+2x^3\) 在宽 \(r_h/2\) 上下降。它是 \(C^1\)，梯度模至多 \(3/r_h\)。任意有限个台阶以非负权 \(\theta_h\) 加权，\(\sum\theta_h=1\)。梯度支撑的内部两两不交。EX78 给
\[
 \boxed{\qquad
       \sum_{h\ge2}{r_h^2\over \sigma^\infty(A_h(b))}
            \le {18\over-\log(1-p)}\qquad (b=(0,0),(1,1)).
 \qquad}                                                        \tag{EX79}
\]
确实零分母已不可能，对有限和取 \(\theta_h\propto r_h^2/\sigma^\infty(A_h)\) 再放大上端。可将两端的和直接相加仍用原常数，因两族台阶的梯度也不交，在 \((0,0)\) 端取相反的符号即可。原点或终点上的原子均无帮助。只要一端有无限多档满足 \(\sigma^\infty(A_h)\le C r_h^2\)，就与正失配矛盾。特别，极限费用在任一端有有界二维密度且没有额外奇异部分时，不能支持正支。两份一维边缘各自满足倒数检验也未必通过这个联合检验，例如闭方形上的两份均匀面积费用。

**直接有限格读法。** 不必先作弱极限。对任意预定有限环族 \(\mathscr H\)，用 \(\eta>0\) 使权重可直接计算，得
\[
 p_*^2 \sum_{(b,h)\in\mathscr H}
       \frac{r_h^2}{\sigma(A_h(b))+\eta}
        \le 18\kappa(p_*)+o_{\mathscr H,\eta}(1).
                                                               \tag{EX80}
\]
使用依原表确定的 \(\theta_h\) 仍在固定的 \(C^1\) 球中，EX76 误差一致。先沿原限序，然后 \(\eta\downarrow0\)，最后增加环数。本页未证明 Wilson 律的实际费用在任一端按面积有界。[三带证明](TRIPLE.md) 不要求这一条件。若沿对角线从 \((0,0)\) 到 \((1,1)\) 均匀收费，两边同取此线测度，则链式法则与 Cauchy 给 EX78 左侧至少为端点差平方的一半，环带质量是常数乘 \(r_h\)。故不可只由费用总量有限推出矛盾。
