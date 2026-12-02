# 用同一 Wilson 截面的空间导数测量纯自旋二质量阈

在十月构造的一个物理真空相中，取原平移 Ward 应力 \(T_{\mu\nu}\)，令 \(m_2=\inf\{\sqrt{s}:s\in\operatorname{supp}d\sigma\}\)，其中 \(d\sigma\) 是类时静止系的 \(T_{12}\) 正谱。用空间导数构造如下局部场
\[
 Y=(\partial_2^2-\partial_3^2)T_{11}
   +(\partial_3^2-\partial_1^2)T_{22}
   +(\partial_1^2-\partial_2^2)T_{33}.                              \tag{1}
\]
它只含剪切谱，在固定空间点看到的门槛恰为 \(m_2\)。原格构造只用一个实际四阶截面的空间旋转和平移。对 (1) 的点源，下面算出的质量壳条件能量均值随 \(m=\sqrt{s}\) 非减，斜率至多为一。因此原格上只要能证明文末的时域残差界，就可从这一个通道给出全谱质量下界。[原应力与剪切谱](stress_rest_channels.md) · [剪切阈值与全谱的传递](shear_gap_transfer.md)

## 一个原格代表

写 \(R_{ab}\) 为同一四阶截面 \(D\) 上求出的裸函数 \(D.\mathrm{places}(F(A_a-A_b))\)，其中 \(A_a=\sum_i p_{ai,ai}\)。对选定的应力多项式提升，任意空间轴 \(a,b\)、任意 \(n\ge\mathrm{ref}(4)\)、周期 \(p\)、锚点及链接配置都有
\[
 (J_{aa}-J_{bb})_{n,p}=a_n^{-4}w_1z_{n,p}R_{ab},
 \qquad w_1z_{n,p}\in\mathbb R\setminus\{0\}.
\]
三个轴对共享这个乘数。格点的空间轴置换把 \(R_{12}\) 送到其他有序对，也按同一置换转动支架和链接。实际截面由原构造的存在选择给出。它在基本表示 \(SU(2)\) 上有固定的有限实单迹展开，具体的短环系数须从该截面提取，或用覆盖其方向的基底估计。[同一截面、共同乘数及单迹覆盖的推导](ward_diagonal_stencil.md) · [实际家族的截面](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Cross.lean#L46-L55) · [固定截面的选择](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Next/FOUNDATIONS/Primary.lean#L91-L107)

令 \(D_i^{(a)}f(x)=f(x+a e_i)-2f(x)+f(x-a e_i)\)。把 (1) 按导数方向收集，得到 \(\partial_1^2(T_{33}-T_{22})+\partial_2^2(T_{11}-T_{33})+\partial_3^2(T_{22}-T_{11})\)。在一格步长上，实际插入对应
\[
 -a_n^{-6}w_1z_{n,p}
 \big[D_1^{(a_n)}R_{32}+D_2^{(a_n)}R_{13}+D_3^{(a_n)}R_{21}\big].    \tag{2}
\]
负号来自 \(J_{ii}=-T_{ii}\)。括号里的三个中心项还按 \(R_{32}+R_{13}+R_{21}=0\) 精确相消。原始有锚点支架只需作固定旋转和一格平移，因此整个括号的支架可用一个与 \(n,p\) 无关的有限格点盒覆盖。二点和所有由其导出的线性读数都乘以同一真实乘数的平方。[连续张量的 Wick 约定](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Tensor.lean#L19-L29)

## 逐壳消迹及角平均

写 \(E=\sqrt{s+k^2}\)，\(\mathbf k=k\mathbf n\)，\(|\mathbf n|=1\)，\(u=k^2/s\)。在 \(s>0\) 壳上，(1) 的空间测试矩阵至多差一个整体负号为 \(k^2 A\)，其中
\[
 A=\operatorname{diag}(n_2^2-n_3^2,\,n_3^2-n_1^2,\,n_1^2-n_2^2),
 \qquad \operatorname{tr}A=0,\qquad \mathbf n^\top A\mathbf n=0.       \tag{3}
\]
后一等式中的每个单项 \(n_i^2 n_j^2\) 成对相消。守恒使静止系的时间分量消失，空间 boost 为 \(L=I+(\sqrt{1+u}-1)\mathbf n\mathbf n^\top\)，并有 \(L^2=I+u\mathbf n\mathbf n^\top\)。因此 \(LAL\) 的迹为 \(\operatorname{tr}A+u\mathbf n^\top A\mathbf n=0\)，类时自旋零完全消去。非零光锥上守恒、正性及小群只许纵向 \(p_\mu p_\nu p_\rho p_\sigma\) 谱，其振幅也正比于 \(\mathbf n^\top A\mathbf n\)。零四动量项由导数消去。这些都是对分离点真空两点的结论。[静止张量归一与光锥正谱](ward_audit.md) · [Karateev，式 3.49–3.52](https://arxiv.org/pdf/2012.08538#page=22)

静止系 \(T_{12}\) 自谱为 \(d\sigma\) 的约定，给出自旋二权
\[
 2k^4\operatorname{tr}[(LAL)^2]\,d\sigma
 =2k^4\big(\operatorname{tr}A^2+2u\,\mathbf n^\top A^2\mathbf n\big)\,d\sigma .
\]
这里原来的 \(u^2\) 项是 \(u^2(\mathbf n^\top A\mathbf n)^2\)。用单位球面上的归一角平均 \(\langle\cdot\rangle\)，有
\[
 \langle n_1^{2a}n_2^{2b}n_3^{2c}\rangle
 =\frac{(2a-1)!!(2b-1)!!(2c-1)!!}{(2a+2b+2c+1)!!},\qquad (-1)!!=1.
\]
四个独立的有理项分别为 \(\langle n_2^4\rangle=1/5\)，\(\langle n_2^2n_3^2\rangle=1/15\)，\(\langle n_1^2n_2^4\rangle=1/35\)，\(\langle n_1^2n_2^2n_3^2\rangle=1/105\)。逐项代入得
\[
 \langle\operatorname{tr}A^2\rangle=3(2/5-2/15)=4/5,\qquad
 \langle\mathbf n^\top A^2\mathbf n\rangle=3(2/35-2/105)=4/35.
\]
自旋二权的角平均是 \(k^4(8/5+16u/35)d\sigma\)。在固定空间点，\(d^3\mathbf k/[(2\pi)^3 2E]\) 的角积和变量变换 \(k\mapsto E\) 另给 \(k\,dE/(4\pi^2)\)。故点源的联合谱为
\[
 dW_Y(E,s)=\frac{8/5}{4\pi^2}
 \mathbf1_{\{0<s<E^2\}}(E^2-s)^{5/2}
 \left(1+\frac{2(E^2-s)}{7s}\right)dE\,d\sigma(s).                  \tag{4}
\]
\(d\sigma\) 可含质量原子或奇异连续部分。原应力的逆质量矩界 \(\int_{(0,S]}s^{-2}\,d\sigma<\infty\) 支配了紧能量区间上的 \(1/s\) 项。因此 (4) 的能量边缘有连续密度。对任一 \(E>m_2\)，区间 \(0<s<E^2\) 有正 \(d\sigma\) 权，且其被积函数严格为正。对 \(E<m_2\) 密度为零。故固定空间点的能量下缘正是 \(m_2\)，也包括 \(m_2=0\) 的情形。在零空间动量，(1) 的全部空间导数都给零。[低质量可积性](ward_audit.md) · [每相剪切谱的非零性](stress_rest_channels.md)

## 两个条件似然比

可取 \(b(E)=1\)，也可先给源加固定正时间缓冲 \(\tau\)，再作步长 \(h>0\) 的一次时间差。后一源在二点上的权重为
\[
 b(E)=e^{-2\tau E}(1-e^{-hE})^2 .
\]
只加缓冲时取 \(b(E)=e^{-2\tau E}\)。固定 \(t>0\)，总权为 \(b(E)e^{-tE}\,dW_Y(E,s)\)。记 \(e_m(t)=\mathbb E_t[E\mid\sqrt{s}=m]\)。合并 (4) 的两个正项，给同一质量壳的能量密度取出仅依赖 \(s\) 的因子 \(2/(7s)\) 后剩下
\[
 q_m(E)=(E^2-m^2)^\nu(E^2+\nu m^2)\mathbf1_{\{E>m\}},
 \qquad \nu=\tfrac52.                                                 \tag{5}
\]
因子 \(2/(7s)\) 在条件能量密度的归一化中消去，计算不同壳的相对权重时须保留。

固定 \(E>m\)，有
\[
 \partial_{m^2}\log q_m(E)
 =-\frac{\nu(\nu+1)m^2}{(E^2-m^2)(E^2+\nu m^2)}.
\]
右边随 \(E\) 非减。故对 \(m_b>m_a>0\)，在共同支撑上 \(q_{m_b}(E)/q_{m_a}(E)\) 随 \(E\) 非减，延至 \(m_a<E\le m_b\) 时比值为零。能量坐标下，缓冲与时间差的因子 \(b(E)e^{-tE}\) 在比值中相消。将较轻壳的概率乘这个非减比值再归一，其 \(E\) 均值只能增加。

再在每一壳取相同的超额能量 \(y=E-m>0\)。记 \(P=y^2+2my+(\nu+1)m^2\)，则
\[
 \partial_m\log q_m(m+y)
 =\frac{2\nu}{y+2m}+\frac{2(y+(\nu+1)m)}{P},\qquad
 \partial_y\frac{2(y+(\nu+1)m)}{P}
 =-\frac{2\{y^2+2(\nu+1)my+(\nu+1)m^2\}}{P^2}.
\]
两项都随 \(y\) 递减。缓冲时间差额外给出的质量导数为
\[
 \partial_m\log\{b(m+y)e^{-t(m+y)}\}
 =-t-2\tau+\frac{2h}{e^{h(m+y)}-1},
\]
它也随 \(y\) 递减。只加缓冲或完全不用缓冲时，该导数为常数。因此在 \(y\) 坐标，重壳与轻壳归一密度的比值随 \(y\) 非增，\(e_m(t)-m\) 随 \(m\) 非增。两次比较合起来给
\[
 0\le e_{m_b}(t)-e_{m_a}(t)\le m_b-m_a.                             \tag{6}
\]
在 \(m\downarrow0\)，(5) 趋向 \(E^7\)，用固定 \(t>0\) 的指数阻尼可把条件均值连续延到零。(4) 的质量测度本身没有光锥项。

## 不变质量矩与 Wilson 读数

令 \(C_b(t,\mathbf x)\) 为上述正时间源在相对位移 \((t,\mathbf x)\) 的二点，\(C(t)=C_b(t,0)\)。时间平移核及其一、二次欧氏拉普拉斯读数给出
\[
 \begin{split}
 \mathcal L&=\partial_t^2+\sum_{i=1}^3\partial_{x_i}^2,\\
 B(t)&=\mathcal L C_b(t,0),\qquad A(t)=\mathcal L^2 C_b(t,0),\\
 p(t)&=B(t)/C(t)=\mathbb E_t[s],\qquad
 \mathcal R(t)=A(t)-B(t)^2/C(t)=C(t)\operatorname{Var}_t(s).
 \end{split}                                                         \tag{7}
\]
在取空间位移零之前施加 \(\mathcal L\)，因为它在谱模式 \(e^{-tE+i\mathbf k\cdot\mathbf x}\) 上的乘子是 \(E^2-k^2=s\)。空间零位移的 \(C,B\) 始终严格为正。此处 \(h,\tau\) 固定，与取极限或微分的 \(t\) 独立。由 \(m_2^2\le s\le E^2\) 及 (4) 的精确能量下缘，长时间倾斜使 \(p(t)\to m_2^2\)。例如先在 \(E\le m_2+\epsilon\) 上夹住 \(s\)，再用 \(E<m_2+\epsilon/2\) 的正权和一个固定的较短时间阻尼控制余部，可逐一令 \(t\to\infty,\ \epsilon\downarrow0\)。

写 \(d=\operatorname{Var}_t(s)\)。(6) 使 \(-(\sqrt p)'\) 处在 \(0\) 与 \(d/(2p)\) 之间。于是对某个 \(t_0>0\)，若同一源满足
\[
 v^2\mathcal R(v)\le\gamma B(v)\quad\hbox{对几乎每个 }v\ge t_0,\qquad
 \gamma\ge0 ,
\]
从 \(t_0\) 积到无穷即得
\[
 m_2\ge\sqrt{B(t_0)/C(t_0)}-\frac{\gamma}{2t_0},\qquad
 \Delta\ge\frac12\max\!\left(0,\sqrt{B(t_0)/C(t_0)}-\frac{\gamma}{2t_0}\right).
                                                                         \tag{8}
\]
(8) 的全谱部分使用原平移荷的自旋二阈传递。应用它所需的长时间残差界仍是 Yang–Mills 动力学输入。[从壳序到漂移界的证明](casimir_dyadic_drift.md) · [全谱因子二](shear_gap_transfer.md)

在原 Wilson 表上有两种读取 (7) 的极限次序。

- 用一格差分时，按 (2) 在两个插入上分别作用空间二阶差分，再对相对位移作用零次、一次或二次离散 \(\mathcal L\)。对应至多八阶位置差分。对任一远离碰点的紧集及固定差分列表，原构造给充分细格距、所有周期一致的界。中心二阶差分是平移一格的前向二阶差分。再用一阶的界控制所算差分的连续模量，最高用到九阶。在固定物理周期，网格插值因而局部等度连续。对光滑紧支撑测试逐次离散分部积分，将任一子列极限识别为原点表的相应分布导数。这个唯一的极限给出固定周期全细化序列的收敛。再沿构造指定的体积子列，用同一等度连续性及分布识别得到混合连续点表的导数。时间缓冲与时间差只增加正物理分离处的有限个读数。[实际位置差分](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L9-L16) · [任意阶全周期一致界](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L48-L52) · [选定家族满足一致界](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Literal.lean#L42-L62) · [固定体积和选定体积子列的点极限](wall_fields.md)
- 也可先固定物理差分距 \(\delta>0\)，取整数格数 \(j_n\) 使 \(j_na_n\to\delta\)。两端都用这些平移形成中心二阶差分，需要时也用来读相对位移的 \(\mathcal L,\mathcal L^2\)。选 \(2\delta\) 小于所用各项的最小时间分离，避开碰点。在每个固定 \(\delta\) 先取固定周期的全细化极限，再以有限个分离点读数取指定体积子列的极限。最后 \(\delta\downarrow0\)，由连续表在分离构型上的光滑性恢复 (7)。每个位置用的仍是同一局部截面旋转，各位置之间的格数随细化增加。两种做法都只在连续极限中使用 (3) 的 Lorentz 壳投影。[原 Wilson 家族的有序极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L75-L90) · [分离点的连续极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L26-L39)

周期 Wilson 律给出的连续表是相混合。若残差界在某个纯相成立，(8) 用该相自身的 \(C,B\)。若界先在混合表成立，则将 (4) 用于混合剪切谱并用混合 \(C,B\) 得到一个共同的谱空窗。正的低能窗测试、固定测试的相连续性与相测度的满支撑再将该空窗传至每个相。格点符号或误差若先针对 (2) 的裸括号，应保留其平方乘数，或用相对于同一源的齐次形式 \(v^2(AC-B^2)\le\gamma BC\) 传递。[混合空窗与满支撑的逐相传递](phase_support.md)
