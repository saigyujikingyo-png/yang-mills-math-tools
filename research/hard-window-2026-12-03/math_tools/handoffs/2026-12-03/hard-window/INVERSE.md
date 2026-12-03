# 高斯逆半步的定义域及全态交换子

对照 [0b51eb5f 主稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/0b51eb5f4e4d975c12b92c34388e688a3a2ad070/research/propagated-inner-arms-2026-12-03/scalar/shear_charged_inverse.md)。有限格、普通 SU(2) Wilson 作用、规范投影完整。空间偶周期各至少四。磁面取半迹。第一节不要求大 β。第 2–3 节取 \(\beta\ge2\)。本页的 P 是除以最大本征值后的物理时间转移。

## 1　极分解确实给出逆平方根定义域

设 \(\mathscr H\) 为乘积 Haar 的规范不变闭子空间，\(\iota\) 为其等距嵌入。高斯边界空间用标准高斯概率。以主稿记号，写 \(A=S\iota,\ B=R\iota\)。X 的每条链接为单位四元数，格子有限，磁权 m 上下有界。有限维高斯乘任意固定多项式及线性指数均可积，故两算子是 Hilbert–Schmidt。电卷积在每个不可约表示上的系数严格为正，磁权可逆并保持物理空间。因此 \(T=A^*A\) 单射，\(\overline{\operatorname{ran}T^{1/2}}=\mathscr H\)。这里的正性背景可对照 [Lüscher](https://bib-pubdb1.desy.de/record/396349)，本节用的是上述具体分解。

\(S(G,X)S(G,Y)\) 归一后把同一 G 平移到均值 \(\sqrt\beta(X+Y)\)。对 \(S^*R\)，R 的参数是 Y，减 Y 后剩 X。故 \(A^*B=gT\)，这个次序不能交换。对 \(R^*R\)，两个反热延拓共用噪声。用指数作为多项式系数的生成函数，两次反热消去两个自协方差，余 \(\exp(\beta^{-1}v\cdot w)\)。所以
\[
 B^*B=gTg+D,\qquad
 D=\Pi[T_0(X,Y)J(X,Y)]\Pi,\qquad
 J=\sum_{k\ge1}\frac{\langle\nabla^kF(X),\nabla^kF(Y)\rangle}{k!\beta^k}.
\]
这里先在同一规范框收缩再投影。F 是在欧氏链接空间上规范不变、限制为 g 的实多项式。D 正半定是因为它是多个 \(M_\phi T_0 M_\phi\) 正和的物理压缩，J 的单个交叉值可负。

极分解 \(A=U T^{1/2}\) 的 U 为等距嵌入，未假定满射。对任意 \(f\in\mathscr H\)，
\[
 gTf=T^{1/2}U^*Bf\in\operatorname{ran}T^{1/2}=\operatorname{Dom}T^{-1/2}.
\]
故 \(T^{-1/2}gT=U^*B\) 在全部物理输入有界，主稿不等式还带有余项
\[
 gTg+D-(T^{-1/2}gT)^*(T^{-1/2}gT)=B^*(I-UU^*)B\ge0.              \tag{1}
\]
对 \(T^{N-1}\) 取迹合法，负一次读数按正谱和定义。由 \(g=g^*\) 配对正反能差即得 \(W_{-1}\ge W_1\)。并未先在核中对 T 求完整逆。

**完整逆的反例。** 在单个 SU(2) 链接的类函数空间取纯电卷积，特征向量为正交归一字符 \(\chi_l\)，本征值 \(r_l=I_{l+1}(\beta)/I_1(\beta)\)。取 \(g=\chi_1/2\)。作用到 \(\chi_l\) 的上升项在 \(T^{-1}gT\) 中有系数 \(r_l/(2r_{l+1})>(l+2)/\beta\)，由 [Bessel 递推](https://dlmf.nist.gov/10.29) 即得。令 \(f=\sum_{l\ge0}(l+1)^{-1}\chi_l\)，各系数为正，故 \(f\in L^2\) 而 \(gTf\notin\operatorname{Dom}T^{-1}\)。这是真实类函数对照，不是声称原四维各向同性下定义域已完全刻画。

## 2　从带符号输入到正核

记 \(D_0=D/\|T\|\)，\(E(X,Y)=(g(X)-g(Y))^2P(X,Y)\)。按形式展开 (1) 得
\[
 0\le [g,P]^*P^{-1}[g,P]\le D_0-E .
\]
物理 f 的绝对值仍规范不变。E 逐点非负，故
\(-\langle f,Ef\rangle\le\langle |f|,E|f|\rangle\le\langle |f|,D_0|f|\rangle\)。
最后一步确实需另将正平方用于 \(|f|\)。不能由核逐点非负推二次型非负。按时间键共框先对 J 用 Cauchy，再作规范积分，令 \(D_{\rm loc}=\beta^2 J(X,X)\)，则
\[
 \|\beta P^{-1/2}[g,P]\|^2\le
 2\|\sqrt{D_{\rm loc}}P\sqrt{D_{\rm loc}}\|
 =2\|P^{1/2}D_{\rm loc}P^{1/2}\| .                                  \tag{2}
\]
这里保留了两份同点费用，未把交叉 J 逐点视为正。

## 3　换一个延拓并合并常数项

取任意空间基本面实表 \(g=\sum a_p P_p,\ A_2=\sum a_p^2\)，同一无向面先合并。令 \(s_e=\sum_{p\ni e}a_p,\ Y_p=\beta(1-P_p)\)，用
\[
 F=g_{\rm multiaffine}-(\lambda/2)\sum_e s_e(|u_e|^2-1).
\]
在每个面、每根入射边，原梯度 \(v_{ep}\) 为单位向量，\(|v_{ep}-\lambda u_e|^2=(1-\lambda)^2+2\lambda Y_p/\beta\)。每边至多四项，每面四边。同边 Hessian 按 \(2\lambda^2\sum s_e^2\le32\lambda^2 A_2\) 支付。每个不同边导数集合至多来自一张面。二、三、四阶各付 \(24,64/\beta,64/\beta^2\) 倍 \(A_2\)。故
\[
 D_{\rm loc}\le a_\beta A_2+32\lambda\sum a_p^2Y_p,\quad
 a_\beta=16\beta(1-\lambda)^2+32\lambda^2+24+64/\beta+64/\beta^2 .
\]
这次仅为全态算子界取 \(\lambda=(\beta-7/4)/(\beta+2)\)。则
\[
 a_\beta+56\lambda=112-225/(\beta+2)+64/\beta+64/\beta^2\le112.
\]
最后一式清分母后是 \(161t^2+452t+132\ge0,\ t=\beta-2\)。所以可用 \((1-\lambda)112+\lambda(56+32Y_p)\) 逐面计费。

主稿单面估计 \(\|P^{1/2} e^{sY_p}P^{1/2}\|\le(1-s)^{-3/2}\) 由旋转时间轴、归一电卷积比较及偶次迹极限得到。每步即使不对易也只需 Schatten Hölder。取 \(s=4/15\)，在 \(y\ge0\) 上最大化 \((56+32y)e^{-sy}\)，得最大点 \(y=2\)，最大值 \(120e^{-8/15}\)。由 (2) 得
\[
 \boxed{\quad \|\beta P^{-1/2}[g,P]\|^2
 \le \max\{224,240e^{-8/15}(15/11)^{3/2}\}\,A_2
 <224.2\,A_2\quad (A_2>0). \quad}                                  \tag{3}
\]
零表时左端为零。指数下端用 \(e^{8/15}\) 的前八项，分数为 \(91743023117/53820703125\)。原 336 的推导也成立。对应主稿式 (5) 可将分子换为 \(\sqrt{224.2\,u A_2}\)，仍有 \(v-u\) 的谱分离代价。没有将式 (6)–(7) 的空间一范数损失去掉。

**有限热圆的任意面表。** 另取 \(\lambda=(\beta-3/2)/(\beta+2)\)。由单面正型比较及 Haar 均值，\(E Y_p\le3/2\)，所以
\[
 \beta^2\mathcal J_N(g)\le E D_{\rm loc}\le104 A_2 .
\]
此处 \(a_\beta+48\lambda=104-196/(\beta+2)+64/\beta+64/\beta^2\le104\)，清分母后余 \(132t^2+336t+16\)。这是对逆矩的共同上界，不能把此处的延拓系数移到式 (3)。在需要整张得分矩阵时，对全表使用同一个线性延拓方案。

[有理计算](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/hard-window-2026-12-03/research/hard-window-2026-12-03/math_tools/handoffs/2026-12-03/hard-window/charged.py) · [独立二维多项式共享噪声](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/hard-window-2026-12-03/research/hard-window-2026-12-03/math_tools/handoffs/2026-12-03/hard-window/inverse.py)。64 组交叉值中 22 组为负，均由反热多项式直接高斯积分复得导数和。此处没有在物理谱上把 K 的核零向量送进逆算子。
