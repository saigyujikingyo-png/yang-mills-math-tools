# 最大热斜率严格负时，短圆的实频率读数也非负

2026-12-31。沿 [Nodes](Nodes.md) 和 [#318 B1](../physical-peaklaw318/Below.md) 的同史前件、极限次序。采用 [#318 Energy (21)](../physical-peaklaw318/Energy.md) 的有效矩阵 \(J\)。固定大 \(m\)，\(\tau=Y/T\) 在任意正紧段，\(x=1+v/T,\ |v|\le V_0\)。记
\[
 g=\min(1,a-\lambda_{r_{\rm eff}+1}(1)),
 \qquad I_Y=\{i:\mathbf k_i(Y)=0,\ |\mu_i(Y)|\le1\}.
\]
其中有效份数 \(r_{\rm eff}\) 取尽 \(T(a-\lambda_j(1))\) 有界的副本，下一份缺失时 \(g=1\)。所取子列上 \(Tg\to\infty\)。本页另需
\[
                       \boxed{\lambda_{\max}(J)<0.}             \tag{S1}
\]
这比 [Spectrum (17)](Spectrum.md) 的条件严格。单份有效首根时，下穿导数给 \(J\le-a_*/3\)，故满足 S1。下文也允许有效簇有多个副本和趋零的 \(g\)。

对长整数 \(k\) 和任一短横整数 \(\ell\)，有
\[
 \boxed{\quad
 e^{-aY}\sum_{i\notin I_Y}
    e^{x\mu_i(Y)}\cos(2\pi(k_i\theta+\ell_i\omega))
              \ \ge -C e^{-c gY}
                \quad(\theta,\omega\in\mathbb R).\quad}          \tag{S2}
\]
相应的原迹减标量 \(h\) 也有 S2。因而
\[
 \boxed{\quad J_\tau(u,v)\ge0
               \qquad(\tau>0,\ u,v\in\mathbb R).\quad}            \tag{S3}
\]
这里 \(J_\tau\) 是 B1 的 Fourier–Laplace 变换，\(J\) 是矩阵。S3 是实参数下的点值非负性。在一般 B1 中只知短圆给出正测度。

## 1　中心窗采用较低的普通首指数

先记录 [#318 CenterAudit (5)](../physical-peaklaw318/CenterAudit.md) 与 [Window (1)–(3)](../physical-peaklaw318/Window.md) 的直接版本。记 \(A(s;y,z)\) 为长边作热时间、三短边为 \(s,y,z\) 的首指数。\(s\) 作热时间时，普通空间为 \((Y,y,z)\)，指数为 \(\mu_i(Y;y,z)\)，\(I_Y(y,z)\) 如上。三短边可在固定正紧段内逐层移动，且 \(A(s;y,z)\ge a_0>0\)。对任一固定 \(M_0\)，
\[
 \sup_{|\xi|\le M_0}
 \left|\sum_{i\in I_Y(y,z)}e^{\xi\mu_i(Y;y,z)}-h\right|
 \le C e^{Y A(s;y,z)}/\sqrt Y .                                  \tag{S4}
\]
特别是在左端使用实际热时 \(x\) 时，右端的 \(s\) 可以另选。实 \(\xi=s\) 时另有
\[
 |Z(Y,s;y,z)-h|+
       \sum_{\mathbf k_i\ne0} e^{s\mu_i(Y;y,z)}
                                  \le C e^{Y A(s;y,z)} .          \tag{S5}
\]

核实紧段一致性。CenterAudit 的反例列论证可先令 \(s,y,z\) 均趋正极限。两旁观轴在该论证中固定不动；普通 A277.2 和同层紧盒一阶割线、二阶和、首指数上端都对该紧段一致，首簇固定阶多项式构造只改变热轴 \(s\)。在其同层由 \(Y+1\) 向 \(Y\) 的有序注入中，[#85 R2](../../2026-12-12/physical-thermal85/ROOTS.md) 的线性项是 \(yzP_{\rm unit}(\infty,\infty,y,z)Y\)，其系数及 \(B(1)\) 在紧段有界，故固定中心窗仍送到固定宽窗。零斜率、非正斜率判据、移路和带符号一阶矩控制沿用 CenterAudit。全标记中心窗便有 S4 的估计。

为去掉中心窗内的非零标记，用 [#308 Transfer (5)–(6)](../physical-rootmarks308/Transfer.md) 固定移动轴横截面的 \(g_{\rm row}=1,\ b_{\rm row}=y,\ c_{\rm row}=z\)，半平面起点一，线性系数在此紧段一致。每步从 \(Y\) 的宽一非零标记注入 \(Y-1\) 的固定宽非零标记，环带按同一 \(s,y,z\) 下的两次计数相减。由 Window (2) 的几何求和，每层递推时 \(s,y,z\) 均固定，因 \(A(s;y,z)\ge a_0\)，损失只有 \(C e^{Y A(s;y,z)}/\sqrt Y\)。乘上 \(e^{M_0}\) 即得 S4。普通迹沿长时间截根后积分两次，结合 S4 和正性得 S5。

## 2　两点外推

按 [Spectrum §6](Spectrum.md) 的矩阵分块，在 \(u=\delta g\) 和 \(2u\) 上均有
\[
 A(1+ju;1,1)\le a-c_0g,\qquad j=1,2.                            \tag{S6}
\]
确实 S1 使有效块一次项至多 \(-\nu I\)，无效块距首值至少 \(g\)，交叉代价 \(C(ju)^2/g\)。取 \(\delta>0\) 充分小且固定，同时保证三短边较小邻域的首指数有共同正下端。若沿原列无共同常数，取违反子列重作同一提取。由对称性、统一 Lipschitz 性和 \(Tg\to\infty\)，
\[
 A(x;1+ju,1)\le a-c_0g/2,\qquad j=1,2 .
\]
用 S4 在 \(s=1+u,\ y=z=1\) 得
\[
 \sup_{|\xi|\le M_0} e^{-aY}
    \left|\sum_{i\in I_Y}e^{\xi\mu_i(Y)}-h\right|
                       \le C e^{-c_0gY}/\sqrt Y.                 \tag{S7}
\]

保留短轴 \(y\) 不加缝，记 \(F(y)\) 为沿 \(k,\ell\) 插入 \(\theta,\omega\) 的未扣迹，热时 \(x\)，另一短轴一。对有理角沿 \(y\) 作时间，原两道缝都在空间商格上，故 \(F\) 是凸的正热迹，见 [#313 Right §2](../physical-plateau313/Right.md)。改动 \(y\) 保持另三根轴和相位不动。由 S5 在 \(s=x,\ y=1+ju\) 得
\[
         |F(1+ju)-h|\le C e^{(a-c_0g/2)Y},\qquad j=1,2 .
\]
去缝与有缝的差至多为非零标记总热权的两倍。用 \(F(1)\ge2F(1+u)-F(1+2u)\)，再对相位用实轴绝对可和，得标量式。S7 得 S2。令 \(\omega=0,\theta=u'/(Y\sqrt T)\)，再按 #318 B1 取极限，得 S3。该证明只对同一张表内有限有理菜单先用正切口，允许 \(u\) 随层变化，未把 \(g^{-1}\) 的多项式损失吸收到 \(e^{-cgY}\) 中。

## 3　适用范围

S3 容许在每个正倍数用实偏置趋正负无穷取极端能量的实频率非负性。例如 [#318 ColdLaw C8](../physical-peaklaw318/ColdLaw.md) 的单一负斜率形式例，在很短圆出现负值，故在 S1 和以上原格前件下不可能实现。S1 不由一般下穿负均值推出。S2 只给下端，尚未单独补足短圆上所有实角的 A1 上端。
