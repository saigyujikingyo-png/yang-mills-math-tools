# 时间边的守恒换元与密度

2026-12-17。RT8–18。以下是 [反向估计](RETURN.md) 的积分工具。换元只用于构造对偶试验，真实核始终取 [RT1](MATCH.md)。不把换过元的点作为一步可达点。

## 1　每格胞两根时间边

用 [DK1](../physical-dirac170/DUAL.md) 和 [SH10–14](../physical-shell169/DUAL.md) 的四维基本 \(SU(2)\) 约定。\(V=L^4,\ 8\mid L,\ \beta\ge1\)，\(L\) 大于绝对常数。写
\(D_i=\beta^{-1/2}\partial_i,\ g_i=D_i(\beta S)\)，\(i\) 是边和右不变标架方向。对速度场 \(Z=\sum z_iD_i\) 写
\(\operatorname{div}_\rho Z=\sum(D_i z_i-g_i z_i)=-Z^*1\)。
所有概率均取真 Wilson 积分。

留出 \(k\) 份被测场 \(U\)，另 \(N=n-k\ge1\) 份储备场 \(Z\)，均为现有的场。粗格点 \(x\in\mathbb T_{L/4}^4\)，
\(M_0=V/4^4,\ B=NM_0\)。每个 \(\lambda=(r,x)\) 在储备副本 \(r\) 中选起点为 \(4x\) 和 \(4x+\hat1\) 的两根正时间边 \(e_\lambda,f_\lambda\)，时间轴为 0。不同对之间没有共面。固定除全部这些对以外的场为 \(O\)，各对条件独立。以下 \(g_e\) 是三向力，
\[
 b_\lambda={|g_e|^2\over1+|g_e|^2},\qquad
 c_\lambda=E[b_\lambda\mid O],\qquad
 \psi_\lambda={b_\lambda\over c_\lambda},\qquad
 L_\lambda=\frac{g_e\cdot D_e}{c_\lambda(1+|g_e|^2)} .
 \tag{RT8}
\]
于是 \(L_\lambda\) 只动第一根时间边，\(L_\lambda(\beta S_r)=\psi_\lambda\)。有绝对 \(c_*>0\) 使
\[
 c_*\le c_\lambda\le1,\quad
 E[\psi_\lambda\mid O]=1,\quad
 E[d_\lambda\mid O]=0,\qquad d_\lambda=\operatorname{div}_{\rho} L_\lambda .
 \tag{RT9}
\]
第一条下端逐外部成立。给定 \(O\) 和第一根 \(e\)，第二根 \(f\) 是球上密度正比于 \(e^{v\cdot f}\) 的点，\(|v|\le6\beta\)。对应 \(g_e=\sqrt\beta(a+P f)\)，\(P\) 三行正交单位，来自唯一共面。取行空间内垂直 \(v\) 的单位投影。按 SH11，变为 \(\sqrt\beta\) 倍后该投影密度有绝对上端。故 \(\Pr(|g_e|\le t\mid O,e)\le Ct\)，取固定小 \(t\) 即得。末式在活跃边 \(e\) 上分部。这里**以两根为条件积分单位**很重要，若只对 \(e\) 平均，六钉可任意短。

\(\psi_\lambda,d_\lambda,L_\lambda\) 的标架系数均一致有界，沿本对活跃边的任意固定阶缩放导数也一样。确实 \(g_i\) 的正阶缩放导数有绝对上端，散度中的 \(g_e\) 乘速度正好是 \(\psi_\lambda\)。对外部的固定阶缩放导数，有任意固定有限 \(p\) 的一致 \(L^p\) 界。为核对后一点，直接对两根的条件积分求导。每对 \(c_\lambda\) 只读固定邻域，外部 \(D_j\) 给被积函数导数及与 \(-g_j\) 的条件协方差。反复求导只添有限次局部力和其正阶导数，再用条件 Jensen、Hölder 与 [SH12](../physical-shell169/DUAL.md) 的任意固定阶力矩即可。求逆用 \(c_*\)。特别可把外部导数上端写成 \(C\) 乘本对邻域内有限个 \(D^I c_\lambda\) 绝对值加一的固定次多项式。这个上端只读 \(O\)，在下文流中保持不动。无需对所有外部给出导数的逐点上端。

## 2　一个全局归一的速度场

令
\[
 Q=\sum_\lambda\psi_\lambda,\qquad
 R=\frac{\sum_\lambda L_\lambda}{B\eta(Q/B)},\qquad
 \chi(Z)={\chi_0(Q/B)\over E\chi_0(Q/B)} .                          \tag{RT10}
\]
固定光滑 \(\eta>0\)，在 \([1/2,\infty)\) 上等于恒等，以下只需在一个固定紧段内控制它及其倒数。\(0\le\chi_0\le1\) 光滑，在 \(t\le2/3\) 为零，在 \(t\ge3/4\) 为一。由 RT9 和条件独立，
\(\Pr(Q<3B/4\mid O)\le e^{-cB}\)，故充分大 \(B\) 上 \(0\le\chi\le2\)。令 \(\Phi_t\) 为 \(R\) 的流。由于 \(\left|R Q\right|\le C\)，取绝对小的 \(a_0>0\)，从 \(\chi\) 支撑出发在 \(|t|\le a_0 B\) 内总有 \(Q/B\ge1/2\)。在这些段上
\[
 R\sum_r\beta S(Z_r)=1,\qquad
 \sum_r\beta S((\Phi_t Z)_r)=\sum_r\beta S(Z_r)+t .                  \tag{RT11}
\]
各个时间边的改动量可不同，储备场的空间边完全不动。

写 \(d=\operatorname{div}_\rho R\)。将 \(\chi\,d\rho^{\otimes N}\) 用 \(\Phi_{-s}\) 推前，在 \(d\rho^{\otimes N}\) 下的密度为
\[
 \phi_s(Z)=\chi(\Phi_s Z)\exp A_s(Z),\qquad
 A_s(Z)=\int_0^s d(\Phi_t Z)\,dt .                                  \tag{RT12}
\]
符号可在 \(s=0\) 检验，\(\partial_s\phi_s=\operatorname{div}_\rho(\phi_s R)\)，每个 \(s\) 的积分为一。按 RT9，
\[
 d={\sum_\lambda d_\lambda\over B\eta(Q/B)}
        -{\eta'(Q/B)\sum_\lambda L_\lambda Q\over B^2\eta(Q/B)^2},
 \qquad
 |R d|\le C/B,\qquad
 |A_s-sd|\le C s^2/B .                                             \tag{RT13}
\]
对任意固定 \(p\ge1\)，有 \( \|d\|_p\le C_p/\sqrt B\) 及
\(E e^{p|A_s|}\le C_p e^{C_p s^2/B}\)。确实分母有确定下端，第二项至多 \(C/B\)。第一项可由 \(C|\sum d_\lambda|/B\) 控制，条件给 \(O\) 后为独立、有界、零均值求和。对单项利用指数在端点间的弦上界，得 \(E[e^{u d_\lambda}\mid O]\le \cosh(Cu)\le e^{C^2u^2/2}\)。两个符号分别相乘再合并即可。未给一般局部力协方差添加可和性。

## 3　对任意固定阶的密度估计

\(D_Z^I\) 表示任意一列指定储备指标的有序缩放导数，\(I\) 可空。对 \(j+|I|\le d_0\)、固定 \(p,d_0\)，常数只依赖这些固定数，\(|s|\le a_0B\) 时
\[
 \begin{split}
 \|D_Z^I\partial_s^j\phi_s\|_p
   &\le C B^{-j/2}e^{C s^2/B},\\
 \|D_Z^I\phi_s\|_p
   &\le C (1+|s|)B^{-1}e^{C s^2/B}\qquad (I\ne\varnothing).
 \end{split}                                                       \tag{RT14}
\]
首式按**一个指定指标列**算。第二式的一阶情况可在全部储备根上平方求和，结果至多 \(C e^{C' s^2/B}\)。

下面给出导数核算，特别防止全局归一的分母产生 \(B\) 次叠加。令 \(F_u\) 是 \(\sum_\lambda L_\lambda\) 的流，给外部后只是各自三球流的并行演化。它与 \(\Phi_t\) 的参数由
\[
 \Phi_t Z=F_{u(t,Z)}Z,\qquad
 t/B=\int_0^{u(t,Z)}\eta(Q(F_v Z)/B)\,dv .                          \tag{RT15}
\]
这里 \(|u|\le C|t|/B\)。在固定小段上，每个活跃球的演化只读本对和固定邻域。对 \(\psi_\lambda,d_\lambda,L_\lambda Q\) 沿 \(F_v\) 取任意固定次 \(v\) 导数，仍有界。再取外部或初始边的任意固定阶缩放导数，得到前述只读 \(O\) 的多项式上端。具体可对三球标架写变分方程，首次导数满足线性方程，系数由活跃导数及 \(O(\beta^{-1/2})\) 的架交换常数控制，外部导数为非齐次项。更高阶的新增项只含已控低阶变分和固定阶系数导数。对有限区间逐阶积分，用 RT9 后的界即得。固定一个初始边时，只有固定多个邻近对的这类导数可非零。

因此 \(Q(F_v Z)/B,\ d(F_v Z)\) 在固定 \(v\) 下的任意**非空** \(D_Z^I\) 有 \(C_{I,p}/B\) 的 \(L^p\) 上端，混合任意固定阶 \(v\) 导数仍成立，且可取 \(v\) 的上确界。这里用 RT13 的显式分式，分子求和后只要有一次指定初始边导数就只剩固定多项。RT15 的积分上端导数 \(\eta\) 有固定正下端。依次隐微分，得到
\[
 \|D_Z^I u\|_p\le C |t|/B^2\ (I\ne\varnothing),\qquad
 \|D_Z^I\partial_t^j u\|_p\le C B^{-j-{\bf1}_{I\ne\varnothing}}\ (j\ge1).
\]
确实初始边导数直接落在被积项时，付 \(|u|/B\)，落在端点时由低阶隐导数支付。先对 \(t/B\) 求导再还原 \(t\)，每次恰付 \(B^{-1}\)。用 Hölder 处理有限乘积时可以先取任意固定高矩。上面的外部多项式控制允许代入随场的 \(u\)。

回到 RT12。有 \(\|\partial_s A_s\|_p\le C(B^{-1/2}+|s|/B)\)，\(j\ge2\) 时 \(\|\partial_s^j A_s\|_p\le C B^{1-j}\)。非空 \(I\) 时 \(\|D_Z^I A_s\|_p\le C|s|/B,\ \|D_Z^I\partial_s^j A_s\|_p\le CB^{-j}\) 对 \(j\ge1\) 成立。对 \(\chi(\Phi_s Z)\) 直接用 RT15，非空初始边导数给 \(C/B\)，每个 \(s\) 导数再给 \(B^{-1}\)。将这些界代入乘积法则，由 RT13 后的指数矩吸收 \(1+|s|/\sqrt B\) 的固定次幂，得 RT14。整个论证未除以 \(\chi\)。

## 4　用被测场的总作用量作参数

给定实数 \(y_0\)，令
\[
 Y(U)=\sum_{\alpha\le k}\beta S(U_\alpha),\qquad s=Y-y_0,\qquad
 \phi(U,Z)=\phi_{s(U)}(Z),\qquad \Omega(U)=e^{C_* s^2/B}.           \tag{RT16}
\]
下文 \(k=1,2\)，只在
\[
 |s|\le a_0B,\qquad Y\le C_0 B                                    \tag{RT17}
\]
上估计导数，\(C_0\) 固定。每个 \(D_iY=g_i\)，正阶 \(D^j g_i\) 逐项有界，\(\sum_i g_i^2\le C Y\)，因为一面力平方至多 \(2\beta(1-\operatorname{Re}P)\)，每根只合并六面。于是任一固定的混合指标列，\(D^I\phi\) 的储备 \(L^p\) 范数至多 \(C e^{C s^2/B}\)。这由 RT14 及 \(|g_i|\le C\sqrt B\) 给出。对全部指标的一阶导数还有
\[
 \|\phi\|_{p,Z}^2+\sum_{i\ {\rm 所有份}}\|D_i\phi\|_{p,Z}^2
   \le C e^{C s^2/B}.                                             \tag{RT18}
\]
被测边使用 \(\sum_i g_i^2/B\le C C_0\)，储备边使用 RT14 第二行。下文取 \(C_*\) 足够大，一次覆盖所需的有限个阶数、矩数和平方。它不依赖 \(m,n,L,\beta\)。
