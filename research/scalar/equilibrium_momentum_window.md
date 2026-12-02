# 真实 Wilson 磁能的介观能量与动量联合谱

取四维周期 Wilson 测度，假设规范群与表示满足[曲率比较定理](equilibrium_curvature.md)的条件，记 \(g=\dim G>0\)。在一个时间切片上取该定理的空间立方标量，即对顶点邻接的十二个空间面平均 \(Y_p=\beta(1-\operatorname{ReTr}\rho(U_p)/D)\)，或平均 \(e^{-uY_p}\)，其中 \(u>0\) 固定。分别定义

\[
 A=\frac g{18},\qquad
 A=\frac{g u^2}{18(1+u/2)^{g+2}} .
\]

假设各周期 \(N_\mu\ge\beta^{1/20}\)，且 \(\beta,n\to\infty,\ n^8=o(\beta^{1/100})\)。在有限时间周期的**热跃迁**谱上，及在各有限空间先取无限时间的**真空**谱上，能量与标准布里渊区动量按 \((E,p)\mapsto(e,P)=(nE,np)\) 放大，探针谱权乘 \(n^8\)。所得联合测度依紧支撑连续测试收敛到

\[
 \boxed{\displaystyle
 d\nu(e,P)=\frac{A}{15360\pi^5}
    \big(15e^4-30e^2|P|^2+23|P|^4\big)
    \mathbf1_{\{|P|<e\}}\;de\,d^3P .}                       \tag{1}
\]

乘上任意固定的 \(e^{-t e}\)，\(t>0\)，即有有限测度的弱收敛，包括总质量收敛。能量壳内动量大小和方向的谱权都能读出。例如任意 \(0<a<b<\infty\) 上，\(|P|\le e/2\) 占 \(415/2048\)，\(|P|>e\) 的份额趋零。这是原 Wilson 概率中该切片探针的结果。沿 \(\beta\asymp\log(1/a_{\rm lat})\)，这里的物理长度 \(a_{\rm lat}n\to0\)，固定 \(e>0\) 对应的物理能量 \(e/(a_{\rm lat}n)\to\infty\)。质量隙需要固定物理能量的红外信息。[固定提交的 Wilson 总面能](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L24-L32) · [Haar 乘积先验和 Gibbs 权](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L52-L74)

## 从真实曲率估计到时空核

写 \(C(m,z)=\mathrm{Cov}(O(0,0),O(m,z))\)。任取整点序列 \(m/n\to t>0,\ z/n\to y\in\mathbb R^3\)，包含 \(m=\lfloor nt\rfloor,z=\lfloor ny\rfloor\) 和在任一端添有限格步的情形。两端距盒中心为 \(O(n)=o(R)\)，其中 \(R=\lfloor\beta^{1/200}\rfloor\)。已有估计对内区任意两面的一点和乘积矩一致，与全格 Maxwell 值差 \(O(\beta^{-1/100})\)。裸能和有界探针的一点矩均一致有界，故连通关联的误差乘 \(n^8\) 后趋零。[每对内区面的估计及裸能截断](equilibrium_curvature.md)

以 \(B=(F_{23},F_{31},F_{12})\) 标记单色磁场。全格 Maxwell 时间动量积分产生 \(e^{-m\omega}/(2\sinh\omega)\)，其中 \(2(\cosh\omega-1)=\sum_{j=1}^3|e^{ik_j}-1|^2\)。两端的空间相位为 \(e^{ik\cdot(z+O(1))}\)。在 \(k=q/n\) 处，离散双旋度分子乘 \(n^2\) 趋于 \(|q|^2\delta_{ij}-q_i q_j\)。\(\omega\asymp|k|\) 以及 \(|e^{ik_j}-1|\le |k_j|\) 给可积支配 \(C|q|e^{-c t|q|}\)。所以单色面协方差乘 \(n^4\) 后趋于

\[
 G_{ij}(t,y)=\int \frac{|q|^2\delta_{ij}-q_i q_j}{2|q|}
 e^{-t|q|+iq\cdot y}\frac{d^3q}{(2\pi)^3}
 =\frac{(t^2-r^2)\delta_{ij}+2 y_i y_j}{\pi^2(t^2+r^2)^3},\qquad r=|y|.
\]

最后一式由 \((-\delta_{ij}\Delta_y+\partial_i\partial_j)[4\pi^2(t^2+r^2)]^{-1}\) 得到。裸能的面间协方差为 \(g c^2/2\)，有界探针的首项为 \(g u^2 c^2/[2(1+u/2)^{g+2}]\)，余项 \(O(c^4)\)。十二个面中每个空间平面有四个，双平均分给每对取向的系数为 \(1/9\)。因此

\[
 n^8 C(m,z)\ \longrightarrow\ K(t,y)
 =A\sum_{i,j}G_{ij}(t,y)^2
 =\frac{A\big[(t^2+r^2)^2+2(t^2-r^2)^2\big]}{\pi^4(t^2+r^2)^6}.       \tag{2}
\]

在 \(r=0\) 恢复 \(3A/(\pi^4t^8)\)。上述傅里叶积分使用晶格色散的完整布里渊区，邻接面的固定格点偏移在缩放后消失。[Lüscher 与 Weisz 的格点传播子原文](https://arxiv.org/abs/hep-lat/9502017)

## 热圆上的确切谱与先取真空的次序

在有限空间的规范不变 Hilbert 空间将 Wilson 时间转移 \(T\) 的最大本征值归一到 1。同空间平移 \(U_z\) 同时对角化，写 \(T|a\rangle=e^{-\epsilon_a}|a\rangle\)、\(U_z|a\rangle=e^{i p_a\cdot z}|a\rangle\)。\(B=O-\langle O\rangle\) 是该热圆中心化的自伴切片乘法算子。两种探针在每个有限 \(\beta\) 都有界，故下面的非负测度质量有限。\(Z=\mathrm{Tr}\,T^{N_t}\)。在 \(0<m<N_t\)，展开 \(\mathrm{Tr}(T^{N_t-m}B T^m U_z B U_z^*)/Z\) 给出

\[
 d\mu=\sum_{a,b}\frac{e^{-N_t\epsilon_a}}Z |B_{ab}|^2
        \delta_{(\epsilon_b-\epsilon_a,\,[p_b-p_a])},\qquad
 C(m,z)=\int e^{-mE+ip\cdot z}\,d\mu(E,p).                     \tag{3}
\]

\([p]\) 逐分量取 \([-\pi,\pi)\) 内代表。任一零转移本征值在两条正时间弧间均不贡献。谱权非负，热跃迁能差 \(E\) 可取两种符号，交换 \(a,b\) 对 \(E>0\) 给出反向权 \(e^{-N_t E}\) 和模倒格矢反向的动量。中心化消去了热均值平方，有限圆上仍可有等能跃迁。[Lüscher 的 Wilson 正转移构造](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf) · [本项目的周期迹展开](thermal_transfer.md)

另一种取法是在每个固定 \(\beta\)、有限空间盒先令 \(N_t\to\infty\)。连续正 Wilson 核在紧切片上给紧的、改善正性的转移，按规范群平均后物理空间也有此性质，故顶本征向量 \(\Omega\) 唯一且平移不变。在此顺序下按真空期望重新中心化。式 (3) 为真空测度 \(\sum_b|\langle b|B|\Omega\rangle|^2\delta_{(\epsilon_b,[p_b])}\)。固定有限空间的真空间隙足以取此极限，而曲率比较的误差对 \(N_t\) 一致，所以同一 (2) 传给该真空序列。两种取法各自得到 (1)。

## 细格步相位、紧性与唯一性

记 \(\nu_n=n^8(nE,np)_*\mu\)，其中推前是对两个变量同时做的。先取整数 \(k=\lfloor nt\rfloor\)，用 \(\widetilde\sigma_{n,t}=e^{-k e/n}\nu_n\) 记倾斜的正测度。由 (2) 其总质量趋于 \(K(t,0)>0\)。任取 \(0<\delta<t\)，令 \(l=\lceil n\delta\rceil\)，则

\[
 \int e^{\delta|e|}\,d\widetilde\sigma_{n,t}
 \le n^8[C(k-l,0)+C(k+l,0)]=O_{t,\delta}(1).
\]

故能量紧，且 \(\sigma_{n,t}=e^{-te}\nu_n\) 同 \(\widetilde\sigma_{n,t}\) 的变差范数为 \(O_t(1/n)\)，因为乘子之差的相对绝对值至多 \((|e|/n)e^{|e|/n}\)。精确倾斜同样具有稍小指数的矩界。

空间动量存在取整混叠。逐分量用 \(p_j=P_j/n\in[-\pi,\pi)\) 和单位轴向量 \(e_j^{\,s}\)，(2) 与 (3) 给出

\[
 \int(1-\cos p_j)\,d\widetilde\sigma_{n,t}
   = n^8\left[C(k,0)-\operatorname{Re}C(k,e_j^{\,s})\right]\longrightarrow0 .
\]

由于 \(p_j^2\le(\pi^2/2)(1-\cos p_j)\)，Cauchy–Schwarz 使 \(\int\sum_j |p_j|\,d\widetilde\sigma_{n,t}=o(1)\)。对所有 \(y\)，整格相位 \(e^{ip\cdot\lfloor ny\rfloor}\) 与连续相位 \(e^{iP\cdot y}\) 的积分误差都受该量控制。于是

\[
 \int e^{iP\cdot y}\,d\sigma_{n,t}\ \longrightarrow\ K(t,y).
\]

右边在 \(y=0\) 连续。归一化后应用 Lévy 连续性定理，得到放大动量 \(P\) 的紧性，合并能量矩界即得联合紧性。对任一弱子列极限 \(\sigma_t\)，在 \(|s|<\delta/2\) 的实区间，统一指数矩允许对无界乘子取极限，得 \(\int e^{-se+iP\cdot y}d\sigma_t=K(t+s,y)\)。下节构造的 \(e^{-te}\nu\) 具有同一变换。对固定实 \(y\)，两边作为 \(s\) 的函数在 \(|\operatorname{Re}s|<\delta/2\) 内全纯。取纯虚 \(s\) 给出相同的四维特征函数，故联合极限唯一。去掉倾斜后，对紧支撑测试仍收敛。

所有反向与零能项的总权也可直接控制。给定 \(L>t\)，在 \(e\le0\) 上用更长的时间 \(\lfloor nL\rfloor\) 替代 \(nt\)，得到
\[
   \limsup_n \sigma_{n,t}(\{e\le0\})\le K(L,0)=3A/(\pi^4 L^8).
\]
令 \(L\to\infty\) 即得零。这同时处理可能向零聚集的负能热跃迁，且未对有限圆假定真空支配。

## 两光子相空间与锥内份额

在式 (2) 的两个傅里叶积分里令 \(Q(k)=I-\hat k\hat k^\top\)。横极化和 \(\mathrm{tr}(Q(k)Q(l))=1+(\hat k\cdot\hat l)^2\) 非负。因而 \(\nu\) 是下列正测度的推前，

\[
 \frac{A}{4(2\pi)^6}|k||l|\big[1+(\hat k\cdot\hat l)^2\big]\,d^3k\,d^3l,
 \qquad (e,P)=(|k|+|l|,k+l).
\]

令 \(q=|P|>0\)。用 \(\delta(e-|k|-|P-k|)\) 积去角变量，记 \(a=|k|,\ b=e-a\)。当 \(q<e\) 时，除总系数 \(A/[4(2\pi)^6]\) 外的密度是

\[
 \frac{2\pi}{q}\int_{(e-q)/2}^{(e+q)/2}
 \left[(ab)^2+\frac{(q^2-a^2-b^2)^2}{4}\right] da .
\]

代入 \(a=(e+qz)/2\) 并积分 \(z\in[-1,1]\)，得到 (1)。平行光子对及 \(P=0\) 的原像都是零测集。密度在开锥内各处严格为正。能量边际与每个正能壳中的径向占比为

\[
 \frac{d\nu_E}{de}=\frac{A e^7}{1680\pi^4},\qquad
 \Pr\{|P|/e\le v\}=\frac{35v^3-42v^5+23v^7}{16},\qquad 0\le v\le1 .
\]

任一固定有界正能壳及上述径向截断的边界在极限中均为零测集。在这样的能壳上去掉倾斜用的是有界乘子，动量尾由紧性控制，故这些占比也是实际格点测度的极限。方向均匀且与径向比独立，径向比分布也与能量无关。以 \(e^{-te}\) 倾斜归一后，能量服从形状 8、速率 \(t\) 的 Gamma 分布。因此，任一有体积的开锥内小球在有限格缩放后最终获得正谱权，整个锥面在极限中的谱权为零。对有限空间先取真空的情形，这些权对应探针从真空激发的实际转移本征态。对热圆则对应式 (3) 的能级差。

取 \(A=1\)，从 (1) 作径向 Fourier–Laplace 数值积分得到 \(K(1,0)=0.030797946764\)、\(K(1,1/2)=0.0072325076902\)、\(K(1,1)=0.00064162389092\)，与 (2) 一致。另从两光子能量分割和极化角直接积分，得到 \(\Pr(|P|\le e/2)=0.20263671875\)。[标准库独立复算](equilibrium_momentum_window.py) · [能量动量图](equilibrium-momentum.png) · [图的生成脚本](momentum_spectrum_figure.py)
