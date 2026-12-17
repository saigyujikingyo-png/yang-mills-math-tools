# 第 180 轮狄拉克　原作用的分布与物理传递的耦合导数

2026-12-17。式号 DY。接 [DQ1–8、40–48](../physical-deficit179/README.md) 与[原式 (29)](../physical-stride168/INPUT.md)。四维基本表示 \(SU(2)\) 普通 S1 无界支。在指定裸点作导数，原史只用该点的热迹。下文的“固定下降”均指 \(\liminf(1-\Gamma_{m_A})>0\)。

## 短报告

**一张新的物理矩阵。** 写 \(x=\beta S/L^2\)，其密度记 \(p\)。总作用按每格物理时间分成 \(Y_t\)，跨片面整计，两端空间面各半。记
\[
 Z=\sum_{t=0}^{L-1}e^{2\pi i t/L}Y_t,\qquad \sigma^2=E|Z|^2 .
\]
用原一步未归一正传递 \(T(s)\)，在 \(s=\beta\) 取首根归零后整周物理能量为 \(E_i\)。沿原有的 \(c=\log(K_{\rm box}(1)/K_{\rm box}(2))\)，取 \(c-E_i\ge-1\) 上的完整 Gauss 投影 \(P_0\)。以下矩阵的逆只在所列窗内取。
\[
 \boxed{\displaystyle \mathfrak D=-\frac{\beta}{L}\,
  P_0 T(\beta)^{-1/2}\,T'(\beta)\,T(\beta)^{-1/2}P_0
  \quad\text{作用于 }\operatorname{ran}P_0.}
\]
令 \(\nu\) 为其本征值按重数的经验概率。第 1 节从 \(P_0\) 删 \(O(1)\) 维得 \(P\)，相应矩阵记 \(\mathfrak D_P\)，经验概率 \(\nu_P\)。在**任意**实数 Borel 集 \(B\) 上、任意 \(R>0\)，
\[
 \boxed{\begin{aligned}
 \nu_P(B)&\le \Pr(x\in B^{2R})+C(\sigma^2/R^2+X^{-1/2}),\\
 \Pr(x\in B)&\le \nu_P(B^{2R})+C(\sigma^2/R^2+X^{-1/2}).
 \end{aligned}}
\]
\(B^t\) 是闭 \(t\) 邻域。若 \(B\) 为 \(k\) 段，在 \(P_0\) 上只多 \(Ck/X\)。**更强的逐号版本**在第 10 节。不论密度形状，舍去 \(O(1)\) 个例外，可把原号与 \(\mathfrak D_P\) 的根按重数一对一配好。再去掉原概率 \(O(1/X)\) 的事件后，按原号查表预测 \(x\) 的未归一均方误差至多 \(C\sigma^2\)。此处先按号截断，避免把热迹的小误差乘整盒作用的最大值。

**同一实际时刻的后果。** 令 \(M=X+O(1),\ m=m_A\)，\(C_w(m)=\langle w,K^m w\rangle-\|E[w\mid x]\|^2\) 用原七批。假如沿子列 \(1-\Gamma_m\to0,\ C_h(m)\to0\)，则下列限制同时成立。

* 原作用在任意 \(o(M)\) 个总长 \(O(M)\) 的区间内的质量趋零。均匀裸耦合下，冻结原累积分布 \(F\) 所得 \(-(\beta/L^2)\partial_s E_s F(x)|_{\beta}\) 除以 \(M\) 发散。几乎全部热窗维数必须对空间平移、立方对称和三向中心都不变。
* 若 \(\sigma=O(M)\)，\(\nu\) 在任意长 \(O(M)\) 区间内的质量也趋零。若 \(\sigma=O(1)\)，原密度被迫出现 \(M-o(M)\) 个深谷。\(P\) 的导数矩阵上有 \(M-o(M)\) 个不同的简单根彼此距离趋于无穷，单位本征向量接近对应原号的正片向量。简单性只对导数矩阵断言。
* 若 \(\sigma/M\to\infty\)，则 \(Z\) 的归一平方质量在七批亏损和单份各根角亏损的 \(o(1/(M^2L^2))\) **正窗**内有固定下端。故 \(\sigma=O(M)\) 可替换为 \(C_Z(m)=O(M^2 e^{-\gamma m/(M^2L^2)})\)，\(\gamma>0\) 任意固定。尤其 \(m=O(M^2L^2)\) 时只要 \(C_Z(m)=O(M^2)\)。此处是二阶量，可以受稀有场影响。

**省去二阶量。** 第 5 节给有界标量 \(b\)，只用八次平移的加权四分之一圆作用和原 \(F\)。另用同一加权作用的平滑分位数作四分之一圆插入，得到一只有界物理矩阵。若 \(C_b(m)=o(e^{-\gamma m/(M^2L^2)})\)，上述慢子列迫使矩阵经验谱趋于 \([0,1]\) 均匀律，且在原号方向上满足 DY53。若不趋于均匀，可再取一支，由这个**有界** \(b\) 检出上述正窗。\(m=O(M^2L^2)\) 时两项读数均查 \(o(1)\) 即可应用。\(m\) 很大时不回推较早时刻。

**最简的物理充分条件。** 用同一空间、同一 \(\beta\) 的一根两倍热长圆，前后两半照原 \(L^2\) 分母读 \(x_+,x_-\)。置 \(\mu=E_\rho x,\ \Xi=E_2[(x_+-\mu)(x_--\mu)]\)。DY66–67、106 给
\[
 \boxed{\quad Q_x\ge c\exp[-C(\sigma^2+\Xi)/M^2] ,\qquad
         Q_x=E|h-E[h\mid x]|^2 .\quad}
\]
若 \(\sigma^2+\Xi=O(M^2)\)，加 \(C_h(m)=o(1)\) 得固定下降。也可将 \(\Xi\) 的上端换为 \(\nu\) 在某个长 \(O(M)\) 的区间内有固定正质量。仅查逐根斜率须另控近简并投影的变化，第 8 节给反查。

**去掉第 179 轮的形状假定。** 用 DQ6 的散度 \(d\)，令 \(D_d(m)=\langle d,K^m d\rangle\)，这里保留固定项。若四倍一段作用与 \(x\) 的差以至少 \(99\%\) 概率不超过 \(R\ge1\)，则
\[
  R\left(Q_x+\int |p'|\right)\ge c,\qquad
  \int |p'|=E|E[d\mid x]|\le\sqrt{D_d(m)} .
\]
若 \(R^2=O(m),\ C_h(m)=o(1),\ R^2 D_d(m)=o(e^{-\gamma R^2})\)，有固定下降。若另有 DQ9 的方向与段数，**无需总长度**，即得 \(Q_x\ge c/R\) 以及 DY90 的缩短费用。第 9 节还给免选 \(R\) 的有界正窗检验。

本轮没有在原史证明这些充分条件，未排除原作用深谷。热窗中的导数不是物理能级本身。未得到无条件固定下降、单尺度 32 或物理质量隙。

## 1　原史与原测度

沿 [EC1–4](../physical-echo174/SETUP.md)、[XD1–2、6–9](../physical-diagonal176/CUTS.md)。原空间 \(u_r(4,8,32)\)，\(u_r=2^r u_0\)，首根归零的全热表满足
\[
 X=K_r(1)^2/K_r(2)\to\infty,\qquad
 X[K_r(1)K_r(3)/K_r(2)^2-1]=O(1),\qquad v_0=XL^2\log X .
 \tag{DY1}
\]
工作方盒 \(La_{\rm lat}=16u_r,\ 8\mid L,\ V=L^4,\ L\ge X^4,\ \beta\to\infty,\ \beta=O(\log L)\)。工作圆物理周长取一。原参考外盒、指定支撑相、完整 Gauss 迹、首根一份、通量、动量、整数重数、原短时热尾和共同四体积减法均保留。固定有限物理前缀、几何与精度，对充分晚的参考外盒取同一相容充分细格，再扩外盒，最后增长物理层。只需固定正长及实作的整步。量词中的固定常数沿该序统一。以下微分、测试、阈值和谱投影都在相应有限格上作。

正边取单位四元数概率 Haar，反向取逆，基本半迹记 \(\Re\)，每张正向面一次。时间片 \(t\) 上空间面之和记 \(B_t\)，起点 \(t\) 的跨片面之和记 \(J_t\)，两者的被加项均为 \(\beta(1-\Re U_p)/L^2\)。令
\[
 \begin{split}
 S&=\sum_p(1-\Re U_p),\quad d\rho=e^{-\beta S}dU/Z_{\rm W},
 \quad Y_t=J_t+(B_t+B_{t+1})/2,\quad x=\sum_tY_t=\beta S/L^2,\\
 h&=e_A,\quad A=a(U_{-L/8},U_{L/8}),\quad
 3/(4M)\le p_j=\Pr(A=j)\le5/(4M),\quad M=X+O(1).
 \end{split}\tag{DY2}
\]
取 [B11](../physical-bands140/README.md) 的原对称两片函数。平移后记 \(A_t=a(U_t,U_{t+L/4})\)，与 \(A\) 的错率一致 \(O(1/X)\)，且 \(\sum_j(Mp_j-1)^2\le C\)。

\(T(s)\) 是工作格原一步对称传递。先给两端片，把时间边按 Haar 积去，指数中用 \(-(s/\beta)L^2Y_t\)，无额外依 \(s\) 变化的乘子。其 Gauss 压缩为正自伴，原片上的核逐点正。令 \(\xi_0(s)\) 为首根，\(K_{\rm box}(t)\) 用 \(T(\beta)/\xi_0(\beta)\) 实作 \(tL\) 步取迹，置
\[
 \begin{split}
 c&=\log[K_{\rm box}(1)/K_{\rm box}(2)],\quad
 U=e^{c/L}T(\beta)/\xi_0(\beta),\quad W_t=U^{tL},\quad H=W_{1/4},\\
 Ue_i&=e^{\lambda_i/L}e_i,\qquad \lambda_i=c-E_i,\quad
 X_c=\operatorname{Tr}H^4=X+O(1),\quad P_0={\bf1}_{\{\lambda_i\ge-1\}} .
 \end{split}\tag{DY3}
\]
\(H\) 在本文只指物理四分之一圆。零根放在窗外。用 [B1](../physical-bands140/README.md) 及 EC2 给出的同史结论
\[
 0\le c\le C,\quad \operatorname{rank}P_0=X+O(1),\quad
 \sum_{P_0}\lambda_i^2\le C,\qquad
 |\operatorname{Tr} W_t-X|+\|W_t-P_0\|_{\rm HS}^2\le C_t .
 \tag{DY4}
\]
只在所用固定 \(0<t\le2\) 引用末式。在 \([-1,-1/2]\) 中至多 \(O(1)\) 个根，选其中最大空档的中点 \(-a_*\)，包括两侧端点作分隔。置 \(P={\bf1}_{\{\lambda\ge-a_*\}}\)。在 \(H\) 的两组根之间有统一正距 \(\delta_*\)，而且
\[
 N=\operatorname{rank}P=X+O(1),\qquad
 \|(H|_P)^{-1}\|+\operatorname{Tr}((1-P)H)+\|H-P\|_{\rm HS}\le C .
 \tag{DY5}
\]
迹尾用 \(\sum_P |e^{\lambda_i/4}-1|^2\le C\) 和 \(\sum_{P_0}\lambda_i=O(1)\)，后者亦在 B1。也可用 \(H-H^2\) 在尾部的正下端倍数及 B1。此处保留原迹算概率，只在分析矩阵元时用 \(P\)。

真实辅助扩散 \(e^{-vH_0}\) 用 \(H_0=\mathcal D_\rho^*\mathcal D,\ \mathcal D=\beta^{-1/2}\nabla\)。\(m=m_A\) 为两端 \(A\) 不同的平稳概率首次达到 \(1/4\) 的正整数，\(m\gtrsim v_0\) 沿 [EX97](../physical-press169/TRIPLE.md) 和 [DK15](../physical-dirac170/SHELL.md)。\(Q_e\) 给单根外部与六钉内积，即给外部与 \(x\) 后重抽，整色记 \(Q_i\)。置
\[
 \begin{split}
 K&=Q_0Q_1Q_2Q_3Q_2Q_1Q_0,\quad {\sf A}=\sum_e(1-Q_e),\quad B=1-K,\\
 K_{\diamond,C}&=(K\otimes K)\Big(\prod_{e\in C}P_{\diamond,e}\Big)(K\otimes K),\\
 C_w(n)&=\langle w,K^n w\rangle-\|E[w\mid x]\|^2,\quad
 Q_x=\|h-E[h\mid x]\|^2,\qquad {\cal L}_n=1-\Gamma_n .
 \end{split}\tag{DY6}
\]
两份独立同参启动，中央同一预定整色，每一对同名边只给该对自己的两根六钉内积和及外部。以后一直用原两份。原号按 \(p_j^{-1/2}\) 归一后结楔，原序减换序。复列内积用共轭，等价于两实列相加。

由 [DQ3–8](../physical-deficit179/README.md)，\(\Pi={\bf1}_{\{0\}}({\sf A})={\bf1}_{\{0\}}(B)\)，\(\Pi_x w=E[w\mid x]\)，有
\[
 0\le Q_x-C_h(n)\le C{\cal L}_n,\qquad
 \|(\Pi-\Pi_x)w\|\le Ce^{-c_* V}\|w\|_\infty,\quad B\preceq C{\sf A}.
 \tag{DY7}
\]
首式可复核为 \(1-K^n\preceq 2nB(1+nB)^{-1}\)，先作预解式逆序，再将 \(h\) 去均值后置入两份正交的加性空间。两份 \({\sf A}\) 的和被再加中央逐对亏投影的总和上控，对差列用 DQ4。没有从 \(K_{\diamond,C}\) 取一个独立的单份边缘来代替 \(K\)。

记 \(l(y)\) 为给 \(x=y\) 的原号后验众数，按号序破同票。用最大概率与平方和夹逼可得
\[
 \delta=\Pr(l(x)\ne A)\le Q_x\le 2\delta,\qquad
 \Pr(A\circ g\ne A)\le2\delta
 \tag{DY8}
\]
对每个保原律且保持 \(x\) 的变换 \(g\) 成立。后式只用同一 \(l(x)\) 预测两端。

## 2　先在任意对称四分之一圆报告上作谱比较

以下是物理传递的结论，不用双份慢化，也不用 \(Q_x\) 小。取任意实标量报告 \(s_0\) 在从 \(-L/8\) 起的一条闭四分之一圆上可测，点规不变，关于端点对调的反射不变。逐格有界即可。顺次三段的同法读数记 \(s_1,s_2,s_3\)，对应端片号记 \(A^{(i)}\)，\(A^{(0)}=A\)。另取时间平移不变实标量 \(y\)，置
\[
 \epsilon^2=E|s_0-y|^2,\qquad
 H_f=H\circ E[f\mid\text{本段端片}],\qquad
 F_s=H_{s_0},\qquad D_s=P H^{-1/2}F_s H^{-1/2}P .
 \tag{DY9}
\]
\(\circ\) 是核逐点乘。\(H_f\) 采用同一段内原桥和物理传递的标量，段积则作算子乘。所有分段对称报告的插入核均自伴。\(D_s\) 只在 \(\operatorname{ran}P\) 上计谱，文中若将其延为零，会写明。

### 2.1　原号方向与每号的一只中位数

令 \(H_j=H_{{\bf1}_{A=j}}\)，\(R_j={\bf1}_{(1/2,\infty)}(H_j)\)。用 [B2–3、B11 以及 B18 前](../physical-bands140/README.md)，对同一原号有
\[
 \begin{split}
 &\sum_j\|R_j-H_j\|_{\rm HS}^2+\sum_j\|(1-P)H_j\|_{\rm HS}^2\le C,\\
 &\left\|\sum_j H_j^2\right\|\le C,\qquad
 \left\|\sum_j H_j^2-H\right\|_{\rm HS}^2\le C,\qquad
 \sum_{j\notin{\cal J}}(1+\operatorname{rank}R_j)\le C,\quad
 {\cal J}=\{j:\operatorname{rank}R_j=1\}.
 \end{split}\tag{DY10}
\]
从 \(P_0\) 删 \(O(1)\) 维用第二行的算子范数。\(j\in{\cal J}\) 时写 \(R_j=v_j v_j^*\)，可取 \(v_j\ge0\)，因逐点非负核的 Rayleigh 商在取绝对值后不降。无需假定各 \(v_j\) 正交。下列两式中 \(\|\cdot\|_1\) 用于算子时取迹范数。
\[
 \sum_{j\in{\cal J}}\|P H^{1/2}H_j-R_j\|_{\rm HS}^2\le C,\qquad
 \left\|\sum_{j\in{\cal J}}P R_jP-P\right\|_1\le C\sqrt X .
 \tag{DY11}
\]
首式用 \(\|P(H^{1/2}-1)\|_{\rm HS}\le C\) 及 DY10。第二式先在好号上用
\(\|R_j-H_j^2\|_1\le\|R_j-H_j\|_{\rm HS}(\|R_j\|_{\rm HS}+\|H_j\|_{\rm HS})\)
求和，坏号的 \(\sum\|H_j\|_{\rm HS}^2=O(1)\)。再把 \(\sum H_j^2-H\) 和 \(H-P\) 压到 \(P\) 上，秩平方根只付一次。

取 \(a_j\) 是给 \(A=j\) 后 \(s_0\) 的任一中位数，全篇同时用于所有半径。对 \(R>0\) 记 \(d_R(t)=\min(t^2,R^2)\)。则
\[
 E d_R(s_0-a_A)+E d_R(y-a_A)
                  \le C(\epsilon^2+R^2/X).
 \tag{DY12}
\]
用 [B17](../physical-bands140/README.md) 在第 0、2 两条四分之一圆上，\(d=1/4\)，报告包含两端和段内全部边。两段的联合律与按 \(p_j\) 混合、各给本段端片号 \(j\) 后独立的律相差 \(O(1/X)\) TV。若 \(S,S'\) 独立同律且 \(a\) 为中位数，给 \(S\) 后另一只在 \(a\) 另一边或等于 \(a\) 的概率至少一半，故
\[
 E d_R(S-a)\le2E d_R(S-S'),\quad
 E|s_0-s_i|^2\le4\epsilon^2 .
 \tag{DY13}
\]
先按号用第一式，再对截断的两段差改回原圆，用第二式和 \(d_R(u+v)\le2d_R(u)+2d_R(v)\)。这里 TV 误差严格乘 \(R^2\)。未截断的号内方差不从 B17 推出。

### 2.2　乘法误差与跨热窗项

对同段一组实对称标记 \(g_j\)，满足逐点 \(\sum_j g_j^2\le1\)。把半圆核 \(F_s H_{g_j}-H H_{s_0g_j}\) 与自身转置相乘再取迹，恰为四分之一圆四段的原积分。因此
\[
 \begin{split}
 X_c^{-1}\sum_j\|F_s H_{g_j}-H H_{s_0g_j}\|_{\rm HS}^2
 &=E\big[(s_0-s_1)(s_3-s_2)
                 \sum_j g_j^{(1)} g_j^{(2)}\big]\le4\epsilon^2,\\
 \|[H,F_s]\|_{\rm HS}^2&\le 4 X_c\epsilon^2 .
 \end{split}\tag{DY14}
\]
\(g_j^{(i)}\) 为在第 \(i\) 段的同一标记。乘积次序给 \(s_3-s_2\)，不是 \(s_2-s_3\)。第一式用两次 Cauchy，第二式取单一常标记。还可将 \(j\) 换成连续变量，把各处平方和一并换为积分。由 DY5 的热窗间距及逐点核上界，
\[
 \begin{split}
 &\|P F_s(1-P)\|_{\rm HS}^2\le\delta_*^{-2}\|[H,F_s]\|_{\rm HS}^2,\\
 &\left\|\sum_j H_{g_j}H_{g_j}^*\right\|\le\|H\|^2 .
 \end{split}\tag{DY15}
\]
末式对任意片函数 \(u\)，先对核积分用向量三角，得到 \((\sum_j|H_{g_j}u|^2)^{1/2}\le H|u|\)，再取范数。没有把逐点支配当成算子序。

置 \(V_g=P H^{1/2}H_g\)，其中 \(H^{1/2}=W_{1/8}\) 是真实整步。对 \(D=D_s\)，以及任一自伴 \(D\) 满足 \(\|D-D_s\|_{\rm HS}^2\le C X\epsilon^2\) 的情形，均有
\[
 \boxed{\qquad\sum_j\|D V_{g_j}-V_{s_0 g_j}\|_{\rm HS}^2
                                     \le C X\epsilon^2 .\qquad}
 \tag{DY16}
\]
确实
\[
 D_s V_g-V_{s_0g}=P H^{-1/2}
       [(F_sH_g-H H_{s_0g})-F_s(1-P)H_g].
 \tag{DY17}
\]
用 DY14–15，第二项和更换矩阵的误差均先合并右侧核再用算子范数。对有统一算子范数的固定右乘也可使用 DY16。

### 2.3　先截本段，后乘导数

设 \(E_D(B)\) 表 \(D\) 在 \(P\) 内的谱投影，\(I_P\) 表 \(P\) 内恒等。则有同一批原号的定位
\[
 \boxed{\quad
 \frac1{X}\sum_{j\in{\cal J}}\|
       (I-E_D([a_j-R,a_j+R]))v_j\|^2
 \le C\left(\frac{\epsilon^2}{R^2}+\frac1X\right).
 \quad}\tag{DY18}
\]
左边 \(I\) 是整个片空间恒等，因而包括 \(v_j\) 漏到窗外的部分。

对任意同段报告列 \(r_j\)，用条件 Jensen 及核点态 \(H^2_{\rm point}\le 2H W_{3/4}+(H-W_{3/4})^2_{\rm point}\) 得
\[
 \sum_j\|H_{r_j}\|_{\rm HS}^2
 \le 2X_c E\sum_j|r_j|^2 + C\left\|\sum_j|r_j|^2\right\|_\infty .
 \tag{DY19}
\]
式中带 point 的平方与 \(H W_{3/4}\) 在该点态比较内均为核逐点乘，积分用 DY4，见 [EC3](../physical-echo174/SETUP.md)。取
\(g_j={\bf1}_{A=j}{\bf1}_{|s_0-a_j|\le R}\)。
由 DY12、19 和 DY11，
\[
 \begin{split}
 &\sum_{j\in\mathcal J}\|V_{g_j}-R_j\|_{\rm HS}^2
                           \le C(1+X\epsilon^2/R^2),\\
 &\sum_j\|V_{(s_0-a_j)g_j}\|_{\rm HS}^2\le C(R^2+X\epsilon^2),\\
 &\sum_j\|(D-a_j I_P)V_{g_j}\|_{\rm HS}^2\le C(R^2+X\epsilon^2).
 \end{split}\tag{DY20}
\]
第一行只计被截质量，第二行计截内二阶，第三行用 DY16。先把 \(V_{g_j}\) 在各自区间外的平方投影用末行除以 \(R^2\) 支付，才用首行替换为 \(R_j\)，即 DY18。若先用 \(R_j\) 近似再乘 \(D\)，会多出无法吸收的 \(\|D\|^2\)。

记 \(\nu_D(B)=\operatorname{Tr} E_D(B)/N\)。DY11 与先验平方偏差给
\[
 \sup_B\left|\nu_D(B)-
           \sum_{j\in{\cal J}}p_j\|E_D(B)v_j\|^2\right|\le C X^{-1/2}.
 \tag{DY21}
\]
这里用 \(\sum|p_j-1/M|\le C/\sqrt X\)。把 \(a_A\) 作为共同中间量，DY12、18、21 给每个实 Borel 集 \(B\)
\[
 \boxed{\begin{split}
 \nu_D(B)&\le\Pr(y\in B^{2R})+C(\epsilon^2/R^2+X^{-1/2}),\\
 \Pr(y\in B)&\le\nu_D(B^{2R})+C(\epsilon^2/R^2+X^{-1/2}).
 \end{split}}\tag{DY22}
\]
例如首行先对 \(a_j\notin B^R\) 的项用 DY18，再对 \(a_A\in B^R,\ y\notin B^{2R}\) 用 DY12。另一个方向留 \(a_A\in B^R\) 后扣掉窗外和各自远端。不同区间没有重复支付尾概率。若 \(0\le s_0,y\le1\)，取 \(D=D_s\) 延零，DY16 直接用 \(g_j={\bf1}_{A=j}\)，DY12 取 \(R=1\)，由 \(\|D_s\|\le C\) 还能得
\[
 \frac1X\sum_{j\in{\cal J}}\|(D_s-a_j)v_j\|^2
         + E|y-a_A|^2\le C(\epsilon^2+1/X).
 \tag{DY23}
\]

## 3　正传递的第一非零时间频率，及均匀裸耦合导数

### 3.1　控制全部非零时间频率

取
\[
 Z_k=\sum_{t=0}^{L-1} e^{2\pi i kt/L}Y_t,\qquad
 Z=Z_1,\qquad \sigma^2=E|Z|^2 .
 \tag{DY24}
\]
则在每一有限格
\[
              E|Z_k|^2\le \sigma^2\qquad(1\le k<L).
 \tag{DY25}
\]
令 \(V_1\) 是 \(U\) 的一步 \(Y_t\) 插入核。时间反射交换两端且保持 \(Y_t\)，故 \(V_1\) 自伴。对 \(1\le r<L\)
\[
 E[Y_0Y_r]=X_c^{-1}\operatorname{Tr}(V_1 U^{r-1} V_1 U^{L-r-1})
 =X_c^{-1}\sum_{i,j}|(V_1)_{ij}|^2 u_i^{r-1}u_j^{L-r-1},
 \qquad u_i=e^{\lambda_i/L}.
 \tag{DY26}
\]
在 \(r=1\) 或 \(L-1\) 时两步会共用一个端片，片上项仍各按给定半权，桥积分直接拼接。\(r=0\) 单列，不能换成两次独立的单步插入。对非零频率，这一项与频率无关。其余项取余弦，若 \(u_i>u_j\) 则交换两者并反转 \(r\)。有 \(u_j>0\) 时置 \(a=u_i/u_j\le1,\ z=\cos(2\pi k/L)\)。去掉公因子 \(u_j^{L-2}\) 后得到
\[
 \sum_{r=1}^{L-1}a^{r-1}\cos(2\pi kr/L)
   =\frac{(1+a^L)z-a-a^{L-1}}{1-2az+a^2},
 \qquad
 \frac{d}{dz}\text{右端}
   =\frac{(1-a^2)(1-a^L)}{(1-2az+a^2)^2}\ge0 .
 \tag{DY27}
\]
取几何和的实部即得，\(a=0,1\) 也成立。两个零根无贡献。两次插入均为 Hilbert–Schmidt 核，有限格各级数可绝对求和。\(z\) 在非零频率中以 \(k=1,L-1\) 最大，证 DY25。这个计算没有要求面与面概率独立。

因此对任意 \(\sum_t r_t=0\) 的实权，平移不变使不同频率正交，Parseval 给
\[
 E|\sum_t r_tY_t|^2\le \frac{\sigma^2}L\sum_t r_t^2 .
 \tag{DY28}
\]
令 \(s_0=4\sum_{t=-L/8}^{L/8-1}Y_t,\ y=x\)。四段各自乘四。再令 \(s_{\rm h}\) 是两相邻段合并后乘二的读数。则
\[
 E|s_0-x|^2\le3\sigma^2,\qquad
 E|s_0-s_i|^2\le8\sigma^2\quad(i=1,2,3),\qquad
 E|s_{\rm h}-x|^2\le\sigma^2 .
 \tag{DY29}
\]
首式权为 \(3,-1,-1,-1\)，末式为两半各 \(1,-1\)。只有常数权能量共模未受 DY25 控制。

### 3.2　导数的系数及真实一步

只在本小节把 \(T(\beta)\) 换作 \(T(s)\) 后对 \(s\) 微分，\(\beta,L,c,\xi_0(\beta)\) 作为标定常数不动。写 \(\widetilde U(s)=e^{c/L}T(s)/\xi_0(\beta)\)，\(d=L/4\)。在 \(s=\beta\)，基本面的真实计数给
\[
 F_s\ \text{在 DY29 的读法} =
 -\frac{4\beta}{L^2}\,\frac{d}{ds}\widetilde U(s)^d\Big|_\beta,
 \qquad
 \mathfrak D_P=-\frac{\beta}L P T^{-1/2}T' T^{-1/2}P .
 \tag{DY30}
\]
\(F_s\) 的下标在 DY9 指报告，右式的撇号始终指裸耦合导数。\(Y_t\) 已含 \(L^{-2}\)，\(d=L/4\) 将 \(4\beta/L^2\) 变为 \(\beta/L\)。全程固定格数，不是沿选定历史的全导数。在 \(P\) 内有精确关系
\[
 (D_s)_{ij}=R_{ij}(\mathfrak D_P)_{ij},\qquad
 R_{ij}=\frac1d\sum_{p=0}^{d-1}
   \exp\!\left(\frac{p-(d-1)/2}{L}(\lambda_i-\lambda_j)\right).
 \tag{DY31}
\]
逐项微分幂，左右分别乘以 \(u_i^{-d/2}, u_j^{-d/2}\) 即得。配对正反指数，\(R_{ij}\ge1\)。由 DY4–5，
\[
 |1-R_{ij}^{-1}|\le C|\lambda_i-\lambda_j|
       \le C|e^{\lambda_i/4}-e^{\lambda_j/4}|,\qquad
 \|\mathfrak D_P-D_s\|_{\rm HS}^2
       \le C\|[H,F_s]\|_{\rm HS}^2\le C X\sigma^2 .
 \tag{DY32}
\]
故 DY16–22 对 \(D=\mathfrak D_P\) 成立，右侧 \(\epsilon^2\) 可统一取 \(3\sigma^2\) 作上端。尤其若报告本身的误差比 \(\sigma^2\) 还小，也只对更换后的矩阵引用此上端。

**平滑和删维的区别。** 同一个证明适用于压缩的 \(-\beta/L^2\) 倍整周对数传递导数。具体先在 \(P\) 内压缩 \(\widetilde U(s)\) 再对 \(L\log(P\widetilde U(s)P|_P)\) 求导。对角元与 \(\mathfrak D_P\) 一样，异根元另乘
\[
 \sqrt{u_i u_j}\,\frac{\log u_i-\log u_j}{u_i-u_j}
    =\frac{(\lambda_i-\lambda_j)/(2L)}
                  {\sinh[(\lambda_i-\lambda_j)/(2L)]} .
 \tag{DY33}
\]
用 \(\log t=\int_0^\infty[(1+v)^{-1}-(t+v)^{-1}]\,dv\) 在正定有限矩阵上微分即得。乘子的偏离同样满足 DY32 首项的上端。未在全空间对可能无界的对数求导。

对 \(P_0\) 的矩阵 \(\mathfrak D\)，\(\mathfrak D_P\) 是其主压缩。删 \(k_*\) 维后每条实半轴的本征值计数至多差 \(k_*\)，由取相应二次型严格正子空间并与所留空间相交可见。单段用两条半轴，闭开端点可分别取极限。因此 \(k\) 段上比较 \(\nu\) 与 \(\nu_P\) 只多 \(O(k/X)\)。\(B^{2R}\) 仍至多 \(k\) 段。取任意 \(0<\gamma<1/2\) 还可再压到
\[
 \{|\lambda_i|\le X^{-\gamma}\}\qquad\text{至多再删 } C X^{2\gamma}\text{ 维}.
 \tag{DY34}
\]
这一步在 \(k=O(1)\) 时归一误差趋零。DY18 的逐号向量结论始终先在 \(P\) 上使用，删维后的逐号本征向量不从交错自动得到。

## 4　从原作用的抗集中到实际七批和真实热谱

### 4.1　同一裸点的 Haar 余量

先复核 [AG16、24–26](../physical-angle160/README.md) 和 [DQ40–43、51–53](../physical-deficit179/README.md) 所需的一维步骤。不读号的时间边中取起点三个空间坐标均偶的一批，数为 \(V/8\)，不共面。给外部 \(W\) 后，\(A\) 已定，\(x=\nu_W+V^{-1/2}\sum_i(w_i-E_W w_i)\)，各 \(w_i\) 独立且
\[
    w_i=\beta |s_i|-\beta s_i\cdot U_i,\qquad
    q_a(w)\propto e^{-w}\sqrt{w(2a-w)}{\bf1}_{0<w<2a},
                  \quad a=\beta |s_i| .
 \tag{DY35}
\]
\(s_i\) 在此式是六钉向量，\(\nu_W=E_W x\)。零六钉按其条件常量。边在 \(S^3\) 上的轴向密度正比于 \(\sqrt{1-t^2}\)，由此得 DY35。坏外部定义为不足半数根有 \(|s_i|\ge3\)。每只坏星的六面缺损和至少三，并且这些星互不重面，[SH34](../physical-shell169/SHELL.md) 给坏外部概率 \(O(e^{-c_*V})\)。

好外部上 \(\operatorname{Var}_W x\le C\)，而且 \(1\le D\le c_0\sqrt V\) 时，条件密度满足
\[
                 p_W(v)\ge c e^{-C D^2}
                  \qquad (|v-\nu_W|\le D).
 \tag{DY36}
\]
这里倾斜只用于给外部的独立积分。用 \(\exp(t(x-\nu_W))\)，\(|t|\le\sqrt V/4\)。每项改为 DY35 的参数 \((1-t/\sqrt V)a\) 及相应尺度。各项中心三阶绝对矩一致有界，正比例项在固定区间有共同正密度下端和二范上端。故对数矩母函数二阶导在 \([c,C]\)，能取 \(|t|\le C D\) 使倾斜均值到 \(v\)。该处密度有一致正下端，因标准化和的特征函数在固定频段按三阶余项趋向高斯，在未缩放频率至多一处由好根的均匀成分给 \(e^{-c u^2}\) 上端，在更高处留两根作二范，其余给指数小量。Fourier 反演并撤倾斜得到 DY36。无需在 \(x\) 已知后再声称边条件独立。

在 DY36 的整个 \(D\) 范围内，删去坏外部以及
\(\Pr_W(l(x)\ne A)>c'D e^{-CD^2}\) 的外部。若保留外部的号不同，则 \(\nu_W\) 必相距超过 \(D\)，否则两个半宽 \(D\) 区间交长至少 \(D\)，同一解码器在交集至少错一边，与 DY36 相斥。若 \(I\) 是 \(k\) 段、总长 \(B_*\) 的并，扩各段 \(D\)，对所见每号取一只均值代表。用 \(p_j\le5/(4M)\) 和条件 Chebyshev，
\[
 \begin{split}
 \Pr(x\in I)&\le C\big[(k+B_*/D)/M + D^{-2}
                      +\delta e^{CD^2}/D+e^{-c_*V}\big],\\
 Q_x\to0\quad&\Longrightarrow\quad
   \sup_{k\le k_X,\ B_*\le CM}\Pr(x\in I)\to0
                 \qquad (k_X=o(M)).
 \end{split}\tag{DY37}
\]
先取原限序，再送 \(D\to\infty\)。计数没有假定每号只出现一次。

令 \(F\) 为 \(x\) 的原累积分布。\(x\) 无原子，由任一不读的时间边条件积分即可，六钉为零是给其余边后一只平行对边的零测条件。\(F(x)\) 严格按 \([0,1]\) 均匀律。若在 \(E_s\) 内把 \(x,F\) 都冻结为原 \(\beta\) 的读法，只变全场权 \(e^{-sS}\)，有
\[
 -\frac{\beta}{L^2}\partial_s E_s F(x)\big|_\beta
   =\operatorname{Cov}(x,F(x))=\frac14 E|x-x'|.
 \tag{DY38}
\]
\(x'\) 是同分布独立变量。用 \(E\max(x,x')=2 E[x F(x)]\) 即得。若 \(Q_x\to0\)，DY37 给每个固定 \(C\) 有 \(\Pr(|x-x'|\le CM)\to0\)，故 DY38 除以 \(M\) 发散。这个导数在原裸点取，若让 \(F\) 也随倾斜律改变，所得恒等式只会是 \(E_s F_s(x_s)=1/2\)。

### 4.2　实际时间的检验

由 DY7，沿 \({\cal L}_m+C_h(m)\to0\) 的子列必有 \(Q_x\to0\)。若 \(\sigma=O(M)\)，在 DY22 取 \(R=CM\) 及 \(D=\mathfrak D_P\)，先固定足够大 \(C\)，再取得上极限，最后送 \(C\to\infty\)。由 DY37 得
\[
 \boxed{\quad
 \sigma=O(M),\quad {\cal L}_m+C_h(m)\to0
 \quad\Longrightarrow\quad
       \sup_z\nu([z-c_1M,z+c_1M])\to0
                  \quad(c_1<\infty\text{ 任意固定}).
 \quad}\tag{DY39}
\]
还可取 \(k=o(M)\) 段、总长 \(O(M)\)，若 \(k\sigma=O(M)\) 则同样趋零，取 \(R=CM/k\)。因此当 \(\sigma=O(1)\)，任何 \(o(M)\) 段的同总长并均可。DY34 后的窄窗在单段结论仍可用。

为把 \(\sigma\) 与七批的时刻联系起来，若 \(v=\sum_t r_tY_t\)，相邻权差至多 \(d/L\)，一次 \(Q_e\) 重抽保持该根入射六面的和。先把各面权减去根起点的权，余下至多 \(Cd/L\)。设 \(T_e\) 为该星六个 \(\beta(1-\Re U_p)\) 之和，每项非负。则
\[
 |v(U')-v(U)|\le \frac{C d}{L^3}\,T_e,\qquad
 \langle v,{\sf A}v\rangle\le C d^2/L^2 .
 \tag{DY40}
\]
这里 \(U'\) 只更新这一根。用 [U5](../physical-uniform147/README.md) 的单面指数矩给 \(E T_e^2\le C\)，按 \(4V\) 根求和。\(Z\) 取 \(d=2\pi\)。平移给 \(E[Z\mid x]=0\)，且 \(|Z|\le12\beta L^2\)，故 DY7 扣尽固定根后只损指数小量。若 \(\sigma\ge1\)，对 \({\sf A},1-K\) 各自取正窗 \(P_\angle(u)={\bf1}_{(0,u]}(B_\angle)\)，有
\[
 \|P_\angle(C_2/(\sigma^2 L^2))Z\|^2\ge \sigma^2/2,\qquad
 C_Z(n)\ge\tfrac12\sigma^2 e^{-2C_2 n/(\sigma^2 L^2)}
                         \quad(n\ge1).
 \tag{DY41}
\]
以能量除截点付高根，\(C_2\) 充分大，低根上 \((1-u)^n\ge e^{-2un}\) 用 \(u\le1/2\)。没有要求 \(K\) 保持时间平移动量。

因此任一固定 \(\gamma>0\) 下
\[
 \boxed{\begin{gathered}
 C_h(m)=o(1),\qquad
 C_Z(m)=O\!\left(M^2 e^{-\gamma m/(M^2L^2)}\right),\\
 \liminf\sup_z \nu([z-c_1M,z+c_1M])>0
       \quad\Longrightarrow\quad \liminf {\cal L}_m>0 .
 \end{gathered}}\tag{DY42}
\]
第二项也可直接换 \(\sigma=O(M)\)。若 \(\sigma/M\to\infty\)，把 DY41 在 \(n=m\) 除以第二项的标度，指数因子最终至少一，前面已有发散因子。于是第二项推出 \(\sigma=O(M)\)。若所列下降失败取趋零子列，用 DY39 即矛盾。无需区间内密度上、下比，亦不用 [DQ24](../physical-deficit179/README.md) 的较早一步。若 \(m/(M^2L^2)\) 无界，指数上端可能极强，不能只报归一七批读数很小。

### 4.3　有界首谐波时给出几乎逐根的结论

假定 \(Q_x\to0,\ \sigma=O(1)\)。对第 2 节 DY29 的 \(a_j\)，有一批 \({\cal J}_*\) 含 \(M-o(M)\) 个原号使
\[
                  \min_{i\ne j,\ i,j\in{\cal J}_*}|a_i-a_j|
                     \longrightarrow\infty .
 \tag{DY43}
\]
证明固定 \(d>0,\ \eta>0\)。先由 DY12 和 DY35 的条件方差取 \(R\) 充分大，使 \(\Pr(|\nu_W-a_A|>R)<\eta\)。再以 \(D=2R+d+1\) 用 DY37 前的外部删取，所失为 \(o(1)\)。每个出现的号取一只外部，不同号均值相距超过 \(D\)，故中位数相距超过 \(d\)。未出现的号至多 \(C\eta M+o(M)\)，用原号概率下端。令 \(d\) 逐档增长、\(\eta\) 逐档减小即可。必要时将这批再与 \(\mathcal J\) 相交。

取 \(R_X\to\infty\) 充分慢，使相邻中位数距离至少 \(4R_X\)。DY18 在 \(D=\mathfrak D_P\) 上使 \(M-o(M)\) 个区间 \([a_j-R_X,a_j+R_X]\) 各自收进 \(v_j\) 的 \(1-o(1)\) 平方，删去少数号可让误差统一。各段不交，而总秩 \(M+O(1)\)，再删 \(o(M)\) 个号，每段恰有一只计重数为一的本征值 \(\xi_j^*\)。对相应单位向量 \(w_j\) 选符号后，
\[
 \boxed{\quad
  \#\{j\}=M-o(M),\qquad
  \min_{i\ne j}|\xi_i^*-\xi_j^*|\ge2R_X,\qquad
              \max_j\|w_j-v_j\|=o(1).
 \quad}\tag{DY44}
\]
对 \(i,j\) 的最小值只在所留集上取。DY4 及 \(w_j\) 正交还给删 \(o(M)\) 个后这些向量在 \(|\lambda|\le X^{-\gamma}\) 物理窗内的平方质量一致趋一，\(0<\gamma<1/2\)。不声称它们逐个是物理传递本征向量。

## 5　不使用大作用二阶矩的检验

仍用原 \(F\) 和 \(M\)，设
\[
 \tau=\sup_u [F(u+M)-F(u-M)],\qquad
 f(t)=\frac1{2M}\int_{-M}^M F(t+v)\,dv .
 \tag{DY45}
\]
则 \(0\le f\le1,\ \|f-F\|_\infty\le\tau,\ 0\le f'\le\tau/(2M)\)。若 \(Q_x\to0\)，DY37 给 \(\tau\to0\)。以下权在真实格步的中点取值。以 \(-L/8\) 为原点，将下标 \(t\) 平移到 \(0,\ldots,L-1\)，置 \(d=L/8\) 和
\[
 \begin{split}
 r_t&=8[1-|(t+1/2)/d-1|]_+,\qquad
 u_j=\sum_{t=0}^{L-1} r_{t-jd\bmod L}\,Y_{t-L/8},\quad 0\le j<8,\\
 b&=f(u_0)-\tfrac18\sum_{j=0}^7 f(u_j),\qquad
 D_f=P H^{-1/2}H_{f(u_0)}H^{-1/2}P .
 \end{split}\tag{DY46}
\]
这是一个对称的四分之一圆插入。每列权在八次平移中和为八，相邻差至多 \(64/L\)。故 \(x=\sum_j u_j/8\)，由单调性 \(f(x)\) 位于八个值的最小和最大之间。平移给 \(E[b\mid x]=0\)。写 \(\bar f=\sum f(u_j)/8\)，则
\[
 E|f(u_0)-f(x)|^2
 \le 2 E|b|^2+2E\sum_j|f(u_j)-\bar f|^2
 =18 E|b|^2 .
 \tag{DY47}
\]
尖锐切口的权会跳变，不能直接在 DY40 取常数 \(d\)。三角权避免该问题。对八列用 DY40 和 Lipschitz 界，得
\[
 \|b\|_\infty\le1,\qquad
 \langle b,{\sf A}b\rangle+\langle b,(1-K)b\rangle
                           \le C\tau^2/(M^2 L^2).
 \tag{DY48}
\]
因此当 \(E b^2\ge a>0\) 时，DY41 的同一证明给
\[
 \|P_\angle(C_a\tau^2/(M^2 L^2))b\|^2\ge a/2,\qquad
 C_b(m)\ge (a/2)\exp[-2 C_a\tau^2 m/(M^2 L^2)] .
 \tag{DY49}
\]
因 \(b\) 有界，这两只算子与任意作用事件的乘法都对易，原概率趋零的作用壳付不出此下端。对 \(C_Z\) 的未截断读数没有作此断言。

令 \({\cal U}_{01}\) 为 \([0,1]\) 上均匀概率，记 \(d_{\rm K}\) 为累积分布函数的上确界距离。DY22 取 \(s_0=f(u_0), y=f(x)\)，用 DY47 和 \(|F(x)-f(x)|\le\tau\)，对每个半轴有
\[
 d_{\rm K}(\nu_{D_f},{\cal U}_{01})
       \le C(\tau+R+E b^2/R^2+X^{-1/2}) \quad (R>0).
 \tag{DY50}
\]
可在 \(E b^2>0\) 时取 \(R=(E b^2)^{1/3}\)。\(D_f\) 的算子范数一致有界，因 \(0\le H_{f(u_0)}\le H\) 逐点，且 DY5 给逆的上端。并未假定此标记核正半定。

这给出第二个只测同一时刻的充分条件。任一固定 \(\gamma>0\)，
\[
 \boxed{\begin{gathered}
 C_h(m)=o(1),\qquad C_b(m)=o(e^{-\gamma m/(M^2L^2)}),\\
 \liminf d_{\rm K}(\nu_{D_f},{\cal U}_{01})>0
 \quad\Longrightarrow\quad \liminf {\cal L}_m>0 .
 \end{gathered}}\tag{DY51}
\]
确实若 \({\cal L}_m\to0\) 则 \(Q_x,\tau\to0\)。若 \(E b^2\) 有固定正下端的子列，DY49 的指数系数最终小于 \(\gamma\)，与第二项矛盾。故 \(E b^2\to0\)，DY50 迫使 \(d_{\rm K}\to0\)。若只验证有界矩阵的一个矩，也可用下列条件之一替代 DY51 的末个前件
\[
 \liminf\left|N^{-1}\operatorname{Tr}D_f-1/2\right|>0,\qquad
 \liminf\left|N^{-1}\operatorname{Tr}(D_f-I_P/2)^2-1/12\right|>0 .
 \tag{DY52}
\]
这只用同一格的标记传递，行列不读取原号。若更喜欢 \(P_0\)，有限秩交错可直接传 DY50 的极限。

**同一号的特征。** 在 DY51 前两项成立而 \({\cal L}_m\to0\) 时，取 \(\theta_j\) 为 \(f(u_0)\) 给 \(A=j\) 的中位数。DY23 进一步给
\[
 \boxed{\quad
 \frac1X\sum_{j\in{\cal J}}\|(D_f-\theta_j)v_j\|^2
       + E|F(x)-\theta_A|^2=o(1),\qquad
 \frac1M\sum_j\delta_{\theta_j}\ \Longrightarrow\ {\cal U}_{01}.
 \quad}\tag{DY53}
\]
最后用 DY2 后的近均匀先验。特别在固定正宽的分位区间内应有相应比例的不同原号。若另有 \(\sigma=O(M)\)，DY28 对三角权给 \(E|u_j-x|^2\le C\sigma^2\)，于是 \(E b^2=o(1)\) 无需 DY51 第二项。

在这一档，两张物理矩阵的对应还可直接写在同一系数空间。用 DY29 的 \(a_j\)，令 \(\phi=f\) 如 DY45。将 \(\phi(\mathfrak D_P)\) 在 \(P^\perp\) 上延为零。DY18 给
\[
 \frac1X\sum_{j\in\mathcal J}
  \|(\phi(\mathfrak D_P)-\phi(a_j))v_j\|^2
 \le C\big[(\tau R/M)^2+\sigma^2/R^2+X^{-1}\big].
 \tag{DY54}
\]
窗口内用 Lipschitz，外用有界性。DY12 给 \(E|\phi(x)-\phi(a_A)|^2\) 同样的上端。若 \(\sigma=O(M),\,Q_x\to0\)，先取 \(R=CM\) 再增大 \(C\)，与 DY53 合并，DY11 的迹范数误差只乘有界算子。故
\[
          N^{-1}\|\phi(\mathfrak D_P)-D_f\|_{\rm HS}^2\longrightarrow0 .
 \tag{DY55}
\]
两个不对易矩阵的差在此有明确定量含义。没有从各自经验谱相同推断共有本征向量。

## 6　把物理分支拆到原对称、逐根斜率和谱投影的变化

### 6.1　逐号信息先消去非平凡对称方向

空间三向中心、全部格平移和保持空间切片的立方点群在 Gauss 空间上生成有限群 \({\cal G}\)。记片上的保测算子为 \(V_g\)，它保持非负函数并与 \(H\) 对易。中心缝选时向恒定的代表。平移、转动或镜面对调有向边时按原逆边约定。所有这些变换均保持四维的 \(x\)。记 \(P_{\cal G}\) 为固定空间平均。由于 \(H_j\) 在端片上使用原号，DY8、19 给
\[
 \sum_j\|V_g H_j V_g^*-H_j\|_{\rm HS}^2\le C(1+X\delta)
                  \qquad\text{一致于 }g\in{\cal G}.
 \tag{DY56}
\]
由 DY10 同样控制 \(R_j\) 的差。好号上 \(t_j=\langle v_j,V_g v_j\rangle\in[0,1]\)，故
\[
 \|(1-V_g)v_j\|^2=2(1-t_j)
          \le2(1-t_j^2)=\|V_g R_j V_g^*-R_j\|_{\rm HS}^2 .
 \tag{DY57}
\]
非负代表排除了负一角色在投影上不可见的可能。对 \(g\) 平均，因 \(P\) 与之对易，再用 DY11，
\[
 \operatorname{Tr} P_0(1-P_{\cal G})
                  \le C(1+\sqrt X+X\delta).
 \tag{DY58}
\]
故 \(Q_x\to0\) 时低热窗中除去 \(o(X)\) 维均为全平移、立方及三向中心的共同不变量。仅空间平移一项，原史 [EC2](../physical-echo174/SETUP.md) 后已有更强的 \(O(1)\) 例外。第 10 节还将 DY58 右端的 \(\sqrt X\) 去掉。未事先以这些不变量替换原迹。\(T'( \beta)\) 也与这些对称交换。若同时 \(Q_x\to0,\ \sigma=O(M)\)，DY39 的单段分散亦适用于这部分与任一 DY34 窄窗的交，归一分母用交空间的实际秩。

在四维场上，各普通时间轴都用原两片函数换轴读取，DY8 还立刻给同场不同轴的号相异率至多 \(2\delta\)。此处只对原方盒的普通轴断言，未把斜向辅助高斯的条件号当成普通旋转。

### 6.2　非对角响应不能省去

固定有限格，用 \(u\) 标记 \(U\) 在 \(P_0\) 内的不同正根，\(P_u\) 为整个重根投影。\(P_u(s)\) 在 \(\widetilde U(s)\) 上取围住该簇的同一小圆周积分，撇号在 \(\beta\) 取。\(T(s)\) 的核在固定格上解析，正根孤立且有限重。小圆周预解式的 Neumann 展开给投影导数，不需要热根之间有格无关间距。写
\[
 \begin{split}
 S_{\rm diag}&=\sum_u P_u\mathfrak D P_u,\\
 \Omega_{uv}&=-\frac{\beta}{L}P_u P'_v P_v\quad(u\ne v),\qquad
 \Omega_{uu}=0,\\
 \mathfrak D&=S_{\rm diag}
    + U^{-1/2}[\Omega,U]U^{-1/2}\quad\text{在 }P_0\text{ 内}.
 \end{split}\tag{DY59}
\]
这里 \(P_v'\) 为投影的导数，\(\Omega\) 反自伴。对 \(\widetilde U(s)P_v(s)=P_v(s)\widetilde U(s)\) 求导，异根块为 \(P_u\widetilde U' P_v=(v-u)P_uP_v'P_v\)，故符号如上。对每只重根可将 \(P_u(s)P_u\) 的极分解等距部分作为局部同一化，压回 \(P_u\) 后一次项恰为 \(P_u\widetilde U'P_u\)，两侧等距导数因基点为纯量而消去。由有限矩阵极值原则，其根按一侧一阶增量计重数就是重根分出的全部斜率。因而 \(S_{\rm diag}\) 的谱是
\[
       -\frac{\beta}L\partial_s\log\xi_i(s)\Big|_\beta
         =\frac{\beta}{L^2}\partial_s E_i(s)\Big|_\beta
              -\frac{\beta}L\partial_s\log\xi_0(s)\Big|_\beta .
 \tag{DY60}
\]
\(\xi_i(s)\) 为一步未归一根，\(E_i(s)=-L\log(\xi_i(s)/\xi_0(s))\)。末项是共同平移，对区间检验无影响。这是固定格的裸响应，不把另一 \(\beta\) 的格当成已提取的同史热表。

在 DY39 的分散支上，若 \(S_{\rm diag}\) 的根有至少 \(a M\) 只落在某个 \([z-D M,z+D M]\) 内，\(a>0,D<\infty\) 固定，则有
\[
 \boxed{\qquad
 s_{\lfloor aM/8\rfloor}(\Omega)/(L M^{3/2})\longrightarrow\infty .
 \qquad}\tag{DY61}
\]
\(s_k\) 按奇异值降序。若用整周尺度的谱投影导数 \(\Omega/L\)，分母只余 \(M^{3/2}\)。由 DY4 先取 \(C_a\) 足够大，压到 \(|\lambda|\le C_a/\sqrt M\)，删去至多 \(a M/8\) 维。\(S_{\rm diag}\) 与此投影对易，所列段内还剩至少 \(7aM/8\) 维。原 \(\mathfrak D\) 在任意固定 \(K M\) 半宽内只有 \(o(M)\) 根，主压缩的同段至多再增 \(aM/8\) 加 \(o(M)\)，用半轴计数的单向交错即可。即使两端各付 \(aM/8\)，交掉这些方向后仍有 \(aM/2\) 维，其上压缩后的 \(\mathfrak D-S_{\rm diag}\) 的范数下端为 \((K-D)M\) 乘输入范数。此处 \(K>D\) 为任意固定常数。

在该窄窗内 \(\|U-I\|\le C_a/(L\sqrt M)\)。将 \(\Omega\) 分成秩小于 \(k=\lfloor aM/8\rfloor\) 的部分与算子范数 \(s_k(\Omega)\) 的余项，压缩后交换子第一部分秩小于 \(2k\)。在余下方向第二部分算子范数至多 \(C_a s_k(\Omega)/(L\sqrt M)\)，两边 \(U^{-1/2}\) 有界。于是
\[
                (K-D)M \le C_a\,s_k(\Omega)/(L\sqrt M).
 \tag{DY62}
\]
送 \(K\) 至任意大即得 DY61。故 DY42 可用“有固定正比例逐根斜率在一段，且该分位奇异值为 \(O(LM^{3/2})\)”替换其末个热矩阵前件。也可只用固定小 \(a\) 检验相应分位数。若所有的逐根斜率都相同，也不能略过这项。

### 6.3　不用求导或对角化的两倍物理热长检验

在同一空间取整步 \(L\) 和 \(2L\) 的原热圆。设
\[
 \mathscr R(s)=T(s)^L/\operatorname{Tr}T(s)^L,\qquad
 \dot{\mathscr R}=-(\beta/L^2)\mathscr R'(\beta),\qquad
 \mu=E_\rho x .
 \tag{DY63}
\]
这里只用首根归一前的普通正传递。记 \(D^{(1)}\) 为将 \(-(\beta/L^2)\partial_s\widetilde U(s)^L\big|_\beta\) 两侧各乘 \(P W_1^{-1/2}\) 的压缩。DY31 的 \(d\) 改成 \(L\) 正好是它与 \(\mathfrak D_P\) 的乘子。因 \(P\) 上 \(|\lambda|\le C\) 且比例 \((p-(d-1)/2)/L\) 仍有界，和 DY32 一样得
\[
 \|D^{(1)}-D_s\|_{\rm HS}^2\le C X\sigma^2,\qquad
 P\dot{\mathscr R}P=X_c^{-1}W_1^{1/2}(D^{(1)}-\mu I_P)W_1^{1/2}.
 \tag{DY64}
\]
这里 \(D_s\) 取 DY29 的四分之一圆作用。第二式由求导归一分母，\(-(\beta/L^2)\partial_s\log\operatorname{Tr}T(s)^L|_\beta=\mu\)。这笔中心化不能用两倍热长的均值代替。

设 \(\sigma=O(M)\) 且 \(Q_x\to0\)。由 DY16、22、37，\(D^{(1)}\) 在 \([\mu-KM,\mu+KM]\) 内只有 \(o(M)\) 根，任意固定 \(K\) 都成立。\(W_1^{1/2}\) 在 \(P\) 内奇异值至少 \(e^{-1/2}\)。取前述区间外的谱空间在 \(W_1^{1/2}\) 下的原像，DY64 右端在其上范数下端为 \(KM/(e X_c)\) 乘输入范数。于是有真物理归一核的分支
\[
 \boxed{\begin{gathered}
 \#\{i\le N:s_i(P\dot{\mathscr R}P|_P)\le C_0\}=o(M)
                   \quad(C_0<\infty\text{ 任意固定}),\\
   M^{-1}\|\dot{\mathscr R}\|_1\to\infty,\qquad
   M^{-1}\|\dot{\mathscr R}\|_{\rm HS}^2\to\infty .
 \end{gathered}}\tag{DY65}
\]
先在 \(P\) 内计奇异值，再由压缩不增迹范数及二范向全空间推出。此处不能靠极少数高能态提供第一行。

现在把末项改成完全不需求导的量。在 \(2L\) 格长的**一份**物理圆上，将前 \(L\) 步及后 \(L\) 步分别按 DY2 相加，仍除以 \(L^2\)，得 \(x_+,x_-\)。两端片的空间面各半给两侧。用 \(E_2\) 表该圆原律，\(\mathcal W\) 表两个切口全部空间边。则有精确恒等式
\[
 \boxed{\begin{split}
 \Xi&=E_2[(x_+-\mu)(x_--\mu)]
       = E_2|E_2[x_+\mid\mathcal W]-\mu|^2\\
    &= X_c\|\dot{\mathscr R}\|_{\rm HS}^2 .
 \end{split}}\tag{DY66}
\]
给 \(\mathcal W\) 后两段相互独立，反射保证两段的作用条件同律，得首行。第二行可直接把归一核的导数写成 \(W_1\) 乘给端片的 \(x_+-\mu\) 条件均值，再作核平方积分。也可在 \(\operatorname{Tr}(\mathscr R(s)\mathscr R(t))\) 两因子各微分一次，真实插入分别在两段。共同系数
\(\operatorname{Tr}T^{2L}/(\operatorname{Tr}T^L)^2=1/X_c\)
在有限格完全成立。两倍热长既没有对原动力学增加副本，也没有把裸参数换到 \(2\beta\)。

因此只用两只作用二阶量、原硬号末时刻的一项七批自相关，就有
\[
 \boxed{\quad
       \sigma^2+\Xi=O(M^2)
        \quad\Longrightarrow\quad
       \liminf Q_x>0,\qquad
       \liminf\big[{\cal L}_{m}+C_h(m)\big]>0 .
 \quad}\tag{DY67}
\]
若 \(Q_x\to0\) 子列存在，DY65–66 会给 \(\Xi/M^2\to\infty\)。后半用 DY7。特别 \(C_h(m)=o(1)\) 时原式 (29) 已有固定下降。还可将首谐上端换 DY42 的第二项。DY67 不要求直接验证 \(\operatorname{Var}_\rho(x)=O(M^2)\)，也没有从 DY1 推出两项上端。

写 \(C_2=\operatorname{Var}_2(x_++x_-)/2\)，\(\mathcal X(s)=(\operatorname{Tr}T(s)^L)^2/\operatorname{Tr}T(s)^{2L}\)，尚有
\[
 \Xi=\left(\frac{\beta}{2L^2}\partial_s\log\mathcal X(s)\big|_\beta\right)^2
             +\tfrac12 C_2-\tfrac14\operatorname{Var}_2(x_+-x_-).
 \tag{DY68}
\]
确实括号为 \(E_2 x_+-\mu\)。忽略末项只会放宽上端。因此在 DY65 的支上，两倍热长比热与真实热秩的平方斜率合计除以 \(M^2\) 必发散。只看各个裸点的 \(\mathcal X(\beta)\) 值而不估导数，不足以使用这个判断。

### 6.4　不用稀有大值的两张真端片检验

在单周上取一对对径片 \(W=(U_{-L/4},U_{L/4})\)。其两片密度相对于两片积 Haar 记为 \(p_s^W\)，即一步传递的 \(L/2\) 次幂的核逐点平方再除以单周配分。冻结 \(\beta\) 读 \(x\)，有限格给原权求导得
\[
 L_W=-\frac{\beta}{L^2}\partial_s\log p_s^W\big|_\beta
         =E[x\mid W]-\mu,\qquad
 E|x-\mu-L_W|^2 =E|s_{\rm h}-x|^2\le \sigma^2 .
 \tag{DY69}
\]
这里 \(s_{\rm h}\) 取这对片间一半圆的两倍读数，与 DY29 相差平移。给两片后两半独立同分布，和与差的条件方差相同，故有等号。\(L_W\) 是未在本对片上给原号的真实密度斜率。

因此只要 \(Q_x\to0,\ \sigma=O(M)\)，就有
\[
 \sup_{z}\Pr\{L_W\in[z-C_1 M,z+C_1 M]\}\to0
                              \qquad (C_1<\infty\text{ 任意固定}).
 \tag{DY70}
\]
先把所给区间两侧各宽放 \(R M\)，DY69 的 Chebyshev 损失至多 \(C/R^2\)，先用 DY37 再让 \(R\) 取大。相比只验大二阶量，DY70 要求典型两片已有分散。正比例质量落在一段即足以替换 DY42 的末一项。

两倍热长上也有相应的典型值检验。记 \(a_2(\mathcal W)\) 为 DY66 的 \(x_+\) 在给定两端片后的任一可测中位数，例如左分位点。任意 \(R>0\) 有
\[
 \Pr_2(|x_+-a_2(\mathcal W)|>R)\le C(\sigma^2/R^2+X^{-1/2}),
 \qquad
 \Pr_2(x_+\in B)\le\Pr(x\in B^{2R})+C(\sigma^2/R^2+X^{-1/2})
 \tag{DY71}
\]
对任意实 Borel 集 \(B\) 同时成立。证法只比较有固定正隙的真弧。在两倍热长上取八个连续的四分之一圆，各自仍读四倍作用 \(s_i\)。相邻两段的联合律与单周上的联合律相差 \(O(X^{-1/2})\) TV。确实，二者闭合余弧核分别为 \(W_{3/2},W_{1/2}\)，分母均为 \(X_c\)。逐点绝对值积分后上端为
\[
      X_c^{-1}\|W_{1/2}\|_{\rm HS}\,
             \|W_{3/2}-W_{1/2}\|_{\rm HS}=O(X^{-1/2}).
 \tag{DY72}
\]
由 DY29，除 \(C(\sigma^2/R^2+X^{-1/2})\) 质量外，八个相邻差都至多 \(R/8\)，故八个读数和两半各自的四项平均彼此相距不超过 \(R\)。给 \(\mathcal W\) 用同一中位数的另一侧概率下端 \(1/2\)，得 DY71 首式。比较其中第一只 \(s_i\) 与单周 \(s_0\) 的边缘，再用 DY29 得次式。于是同一分散支还迫使 \(a_2(\mathcal W)\) 在任意 \(O(M)\) 长区间中的质量趋零。DY66 的中心是单周的无条件均值，这里才使用两倍热长端片的条件中位数。没有用 TV 的小误差直接转移无界矩。

## 7　不借原号乘积近似时的另一种谱比较

DY22 给较好的量阶和逐号信息。此处独立检查它的物理含义，只用 DY3–5、14–17，不引用 B11、B17 或任何号。仍取 DY9 的 \(s_0,y,\epsilon,D\)。设 \(g(t)=\sqrt{3/2}\,(1-|t|)_+\)，\(g_v(t)=r^{-1/2}g((t-v)/r)\)，\(r>0\)。对每个本征值 \(\alpha\) 取 \(D\) 的全重根投影 \(E_\alpha\)。以下是正的次概率测度
\[
 d\pi(\alpha,v)=X_c^{-1}\|E_\alpha H^{1/2} H_{g_v(s_0)} H^{1/2}\|_{\rm HS}^2\,dv .
 \tag{DY73}
\]
求和后暂去 \(P\) 只会增加 \(v\) 边缘，所得正是 \(E[g_v(s_0)g_v(s_2)]\,dv\)。积分用
\[
 R_r(a-b)=\int g_v(a)g_v(b)\,dv,\qquad
 0\le R_r\le1,\qquad 1-R_r(t)\le 3t^2/(2r^2).
 \tag{DY74}
\]
因 \(g\) 的二范为一，平移差平方用 \(\|g'\|_2^2=3\)。恢复 \(P\) 所删总质量至多 \(C/X\)，理由是 \(\operatorname{Tr}(1-P)H=O(1)\)，而
\(G=\int H_{g_v(s_0)}H H_{g_v(s_0)}\,dv\)
算子范数有界，见 DY15。

写 \(D_*=H^3-G\)。它是**核逐点**介于零和 \(H^3\) 之间的对称核，因在三段桥的两端插入 DY74。故
\[
 \|D_*\|_{\rm HS}^2
 \le\operatorname{Tr}(H^3D_*)
 \le X_c E[1-R_r(s_0-s_2)] + \|H^3-H\|_{\rm HS}\|D_*\|_{\rm HS}
 \le C X\epsilon^2/r^2+C\|D_*\|_{\rm HS}.
 \tag{DY75}
\]
第一项用 \(H D_*\) 闭成恰好一周。没有把 \(3/2\) 周的测度当作一周。由 DY4–5，压到 \(P\) 后，\(P H^{1/2}G H^{1/2}P\) 与 \(P\) 的迹范数距离至多 \(C(X\epsilon/r+\sqrt X)\)，先减 \(PH^4P\) 再用秩平方根。故 \(\pi\) 的 \(\alpha\) 边缘到 \(\nu_D\) 的总一范至多 \(C(\epsilon/r+X^{-1/2})\)。

在 DY16 以 \(v\) 积分，右乘 \(H^{1/2}\)，再用 \(|s_0-v|\le r\) 于支撑上，得到
\[
 \int|\alpha-v|^2 d\pi\le C(\epsilon^2+r^2),\qquad
 \int E[|v-y|^2g_v(s_0)g_v(s_2)]\,dv\le C(\epsilon^2+r^2).
 \tag{DY76}
\]
具体地，\(H_{(s_0-v)g_v} \) 逐点绝对值至多 \(r H_{g_v}\)，两边的 \(H^{1/2}\) 都是实际正核，去掉最左边 \(P\) 后可按 DY73 的全迹支付。第二式用 DY74。沿 \(v\) 边缘作条件配对，各付一次 Markov 上端。于是 DY22 中的误差也可独立取
\[
 C\{X^{-1/2}+\epsilon/r+(\epsilon^2+r^2)/R^2\}
      \le C'\{X^{-1/2}+(\epsilon/R)^{2/3}\}
       \quad (0<\epsilon\le R,\ r^3=\epsilon R^2).
 \tag{DY77}
\]
若 \(\epsilon=0\) 直接送 \(r\downarrow0\)。这种推导不需要原号传递，但失去 DY18 的逐号方向和较佳的平方尾部。

## 8　能保留统一裸耦合和独立边角噪声的反查

以下是正传递模型，只检验基于热迹、单根卷积和统一裸微分的推理。没有四维 Wilson 共面约束、跨轴识别或 (29) 的角动力学。

取偶数 \(M\to\infty,\ L=8 M^4,\ V=L^4,\ \beta=\log L,\ e=M^{-12}\)。\(J\) 交换 \(M/2\) 对状态，\(G\) 为均值投影。取矩阵与状态值
\[
 U_*=(1-2e/L)I+(e/L)J+(e/L)G,\qquad
 r_{j,\pm}=M^2\pm j M,\quad 1\le j\le M/2 .
 \tag{DY78}
\]
这是严格正的对称随机矩阵，三个特征根为 \(1,1-e/L,1-3e/L\)，重数分别 \(1,M/2-1,M/2\)（\(M\ge4\)）。故 \(K(t)=\operatorname{Tr} U_*^{tL}=M+O_t(Me)\) 对固定正 \(t\) 成立，\(K(1)^2/K(2)=M+O(Me)\) 且 S1 有界。给每步另配 \(L^3\) 个独立 Haar 单位四元数 \(g\)，记 \(c(s)=\int e^{-s(1-\Re g)}dg\)。固定格的参考边权选成使积分后
\[
 T_{ij}(s)=(U_*)_{ij}
  \exp\!\left[-(s-\beta)\frac{\sqrt V}{2\beta L}(r_i+r_j)\right]
        \big[c(s)/c(\beta)\big]^{L^3} .
 \tag{DY79}
\]
即对固定正参考权乘同一 \(e^{-sS_*}\)，其中 \(S_*\) 是各步 \(\sqrt V(r_i+r_j)/(2\beta L)\) 与全部 Haar 代价的和。参考权只在定义该格时设定，求导时不随 \(s\) 改变。实轴上为正对角合同乘正标量，始终严格正定。实际 \(s=\beta\) 时 Haar 代价乘 \(\beta\) 服从 DY35 的 \(q_\beta\)。

取原长 \(L\) 的闭路。常状态路径质量至少 \((1-2e/L)^L\ge1-2e\)，因分母 \(\operatorname{Tr}U_*^L\le M\)。路径起点均匀。写 \(x_*=\beta S_*/\sqrt V\)，有
\[
 x_*=L^{-1}\sum_t r_{i_t}+G_*,\qquad
 G_*=V^{-1/2}\sum_{a=1}^V w_a,\qquad
 \operatorname{Var}G_*\le C,\qquad \sigma_*^2\le C+C e M^4 .
 \tag{DY80}
\]
末项用常状态的一阶谐波为零，其余状态项幅至多 \(2M^2\)，独立 Haar 项按平方和。按最近的 \(r_i+E G_*\) 解码起点，错率 \(O(e+M^{-2})\)。然而任何固定方向回升倍数的 [DQ9](../physical-deficit179/README.md) 区间若只有 \(o(M)\) 段，连固定正质量都收不到。

确实先取固定大 \(R\)，各中心半宽 \(R\) 的并以外质量至多 \(2e+C/R^2\)。每段只把按所选方向先碰到的第一只峰区单独计入，全部第一只的合计质量至多 \(o(M)/M+2e+C/R^2\)。其余每只被碰到的峰区之前有长至少 \(M/2\) 的空档仍在段内，充分大 \(M\) 时成立。若回升倍数为 \(B\)，峰区被收部分质量至多相应空档质量的 \(4RB/M\)。这些空档内部互不相交。先送 \(M\to\infty\) 再送 \(R\to\infty\)，所有此类区间捕获的质量趋零。该证明允许个别峰区只被切到很小一块。

**为何必须留非对角块。** 令 \(D_0=\operatorname{diag}(r_i-M^2)\)，则 \(JD_0J=-D_0\)。在原裸点，扣共同常数后的 DY30 一步矩阵正是
\[
 \mathfrak D_*=
    \tfrac12 U_*^{-1/2}(D_0 U_*+U_*D_0)U_*^{-1/2}.
 \tag{DY81}
\]
三个热根空间分别有确定的 \(J\) 奇偶，故每个同根块都为零，所有相对一阶斜率为零。但 \(\|\mathfrak D_*-D_0\|\le C(e/L)M^2=o(1)\)，直接展开两个 \(U_*^{\pm1/2}-I\)。其谱仍以 \(M\) 阶分开。这个模型满足 DY44 的分离图景，也允许 DY61 的大投影导数。单靠统一裸耦合和独立 Haar 波动没有压平各个峰心。参考权与环状态是额外输入，不是正单面四维作用的反例。

另一个反查是二阶矩。随机量以 \(1/N\) 的概率取 \(N\)，其余取零，则典型值为零而二阶矩为 \(N\)。不能将 DY41 的未截断 \(Z\) 的大二阶量直接换成任一固定截断值的正谱质量。DY45–51 的分位数是另一只独立检验。

## 9　不预设密度形状的散度判据

### 9.1　给定作用后的固定分量和正窗分量必须支付其一

用 [DQ6–7](../physical-deficit179/README.md) 的原时间边速度及其散度 \(d\)。即在每个固定大的稀疏时间边块中以 \({\cal D}_i(\beta S)\) 除以块内力平方和作系数取 \({\cal D}_i\)，按 DQ6 乘 \(V^{-1/2}\) 求和并平均细平移，最后取该速度对原律的伴随作用在常数一上。块大小固定到能用 DQ7 的四阶矩。该速度施于 \(x\) 得一，作用于硬号得零。写
\[
 \begin{split}
 V_p&=\int_{\mathbb R}|p'(t)|\,dt=E|\Pi_x d|,\qquad
 D_d(n)=\langle d,K^n d\rangle=C_d(n)+\|\Pi_x d\|^2\ge V_p^2,\\
 \bar\kappa_n&=\langle (1-\Pi)d,({\sf A}+1/n)^{-1}(1-\Pi)d\rangle,\qquad
 l_n={\cal L}_n+Q_x+e^{-c_* V}.
 \end{split}\tag{DY82}
\]
第一式用 \(p'=-p\,\Pi_x d\)。弱导数可积，取绝对连续代表，外推为零。\(V_p\) 为密度函数的全变差，不是两只概率间的距离。\(D_d\) 故意**保留**给定作用后的固定项。\(C_d\) 则同 DY6。预解式去掉全部固定根。

取固定 \(0<a<1,\ b_0>0\) 和可变 \(R\ge1\)。先只要求一项单份静态条件
\[
           p_*=\frac{b_0}{MR},\qquad
           \Pr\{p(x)\ge p_*\}\ge a .
 \tag{DY83}
\]
这不限制密度高的区域有多少段，可以散落到整个物理支撑上。则必有以下两者之一，常数只依赖 \(a,b_0\) 及原上游。
\[
 \boxed{\quad
  V_p\ge c/R\qquad\text{或}\qquad
  \text{DQ9 成立，质量 }a,\ B_0=2,\ D=\max(1,2/b_0)R .
 \quad}\tag{DY84}
\]
证明从物理支撑左端按累计 \(\int|p'|\) 每到 \(p_*/2\) 切一次，最后不足也留。共至多 \(1+2V_p/p_*\) 段。只保留碰到 \(\{p\ge p_*\}\) 的段，每段上 \(p\ge p_*/2\)，且任意两点密度比至多二。故保留总长至多 \(2/p_*\)。若第一项失败，令 \(c\le b_0 c_0/4\)，充分大的 \(M\) 下段数至多 \(c_0 M\)。这里 \(c_0\) 同时满足 DQ9、44。边界点可列入两侧，积分不变。

代入 [DQ19、44](../physical-deficit179/README.md)，对任意真实正整数 \(n\) 得
\[
 \boxed{\begin{split}
        Q_x+V_p &\ge c/R ,\\
   1&\le C R V_p+C l_n\Big(1+\frac{R^2}{n}(1+\bar\kappa_n)\Big).
 \end{split}}\tag{DY85}
\]
第二项若由 DQ9 支支付，DQ44 还给至少 \(cM\) 个不同号各自有 \(c/(MR)\) 的条件误差。第一项不是由 \(Q_x\le 2\delta\) 单独推出，关键是 [DQ40–46](../physical-deficit179/README.md) 对各号真实 Haar 边角卷积的单侧传播。\(R\) 可大于整个支撑长，届时 DQ44 可先用支撑长再放宽。

若 \(R^2=O(m)\)，沿 \(l_m\to0\) 的任意子列有
\[
 \boxed{\begin{split}
  D_d(m)&\ge \frac{c}{R^2}\exp(-C R^2 l_m),\\
  D_d(\max(1,\lfloor m/R^2\rfloor))&\ge c/R^2 .
 \end{split}}\tag{DY86}
\]
在 DY84 第一支，任意时刻由 DY82 支付。第二支用 [DQ21](../physical-deficit179/README.md)，在 \({\sf A},1-K\) 两只正窗分别有
\(\|P_\angle(C R^2 l_m/m)d\|^2\ge c/(R^2 l_m)\)。
窗宽为 \(o(1)\)。七批在 \(m\) 处留下至少 \(e^{-C'R^2 l_m}\) 倍，在所列较早时刻留下 \(1-o(1)\) 倍。此支两项还可用 \(C_d\) 替换 \(D_d\)，右侧多因子 \(1/l_m\)。合并两支只保留共同下端。没有对 \({\sf A}\) 与 \(1-K\) 的正谱投影作排序。

因此在 DY83 及 \(R^2=O(m)\) 下，对任意固定 \(\gamma>0\)，
\[
 \boxed{\begin{gathered}
 C_h(m)=o(1),\qquad
 R^2 D_d(m)=o(e^{-\gamma R^2})
 \quad\Longrightarrow\quad \liminf{\cal L}_m>0 .
 \end{gathered}}\tag{DY87}
\]
若 \(R\to\infty\)，第二个小 \(o\) 可换大 \(O\)。也可直接用 \(R^2D_d(\max(1,\lfloor m/R^2\rfloor))=o(1)\) 代替它。证明只须沿反例子列以 DY7 得 \(l_m\to0\)，再比较 DY86。这个较早时刻的条件独立列出，不由末时刻上端推出。若 \(R\) 有界，单查 \(V_p=o(1)\) 和 \(C_h(m)=o(1)\) 即够，完全省去散度的正窗估计。

### 9.2　怎样从原物理圆交出 \(R\)

取第 2 节任一四分之一圆读数 \(s_0\)，令 \(y=x\)。只用一张分位数表，设
\(\eta_R=\Pr(|s_0-x|>R)\)。
取与 DY12 同一只中位数 \(a_j\)。在给号后的独立乘积上，若 \(|s_0-a_A|>2R\)，另一只落在中位数另一侧或等于它的概率至少 \(1/2\)。再用 B17 对尾事件作比较，有
\[
 \begin{split}
 \Pr(|s_0-a_A|>2R)&\le2\Pr(|s_0-s_2|>2R)+C/X\le4\eta_R+C/X,\\
 E_R&=\bigcup_{j\le M}[a_j-3R,a_j+3R],\qquad
 \Pr(x\notin E_R)\le 5\eta_R+C/X,\qquad |E_R|\le6MR .
 \end{split}\tag{DY88}
\]
于是 \(\eta_R\le1/100\) 即满足 DY83 的 \(a=1/2,\ b_0=1/48\)，因 \(E_R\) 中低于 \(p_*\) 的部分至多 \(1/8\) 质量。取 DY29 的平权读数可以用 \(R=20(1+\sigma)\)。也可取任意固定正质量落入总长 \(O(MR)\) 的任意可测集，以同一低密度删法交出 DY83。由此得到不要求密度形状的静态关系
\[
 \boxed{\quad
        (1+\sigma)\big(Q_x+E|E[d\mid x]|\big)\ge c .
 \quad}\tag{DY89}
\]
例如首谐波有界且 \(Q_x\to0\) 时，\(d\) 的固定分量已有统一正下端，不能只看它的正窗。若希望以典型波动代替二阶矩，在 DY89 中直接以满足 DY88 的 \(R\) 代替 \(1+\sigma\)。

若愿另验 DQ9 的方向回升控制，此处可以**删除原来对总长度的限制**。设内部不交的 \(J_i\) 总质量至少 \(a\)，段数至多 \(c_0 M\)，各段按所选方向往前走允许密度回升至多 \(B_0\) 倍。\(c_0\) 取为质量 \(a/2\) 所需的常数。取 \(\eta_R\le a/100\)。由 DY88 去掉 \(E_R\) 外至多 \(a/16\) 的质量，再在 \(E_R\) 内去掉 \(p<a/(96MR)\) 至多 \(a/16\)。每段保留其定向起点至最后一只幸存点的前段，取上确界时端点可略去。整条前段的密度至少 \(a/(96B_0MR)\)，因每个内点之后都有幸存点。空段舍去。故
\[
 \boxed{\quad
  \text{DQ9 成立，质量 }a/2,\ D=96B_0 R/a,\qquad
  Q_x\ge c/R .
 \quad}\tag{DY90}
\]
这时 DY85 可去掉 \(V_p\) 的两项，DY86 可直接用其正窗加强版。若 \(R\) 有界，单查原号 \(C_h(m)=o(1)\) 即得固定下降。若 \(R\) 无界，可将 DQ19 及 DQ28 的 \(D\) 换成上述常数倍的 \(R\)，在各自原前件下读出 \(O(n/R^2)\) 的静态角向费用。这里仍用原两份在同名边上逐对保和，不沿真实轨迹施加额外移动。

### 9.3　固定有界的正窗见证量

对 DY46 的三角权，置
\[
 \Delta_j=u_j-x,\qquad k_R(t)=[t/R]_{-1}^1,\qquad
 w_R=k_R(\Delta_0)-\tfrac18\sum_{j=0}^7 k_R(\Delta_j).
 \tag{DY91}
\]
固定检验量是 \(w_1\)，不需要知道 \(R\)。先令 \(q=Q_x+V_p\)，若已给 DY90 的方向和段数条件则可用 \(q=Q_x\)。沿 \(q\to0\) 子列取 \(R=c_1/q\)，\(c_1>0\) 充分小。由 DY85、88 或 DY90 的逆否，必有
\(\Pr(|\Delta_0|>R)>c_2>0\)。
这些式子亦保证每格 \(q>0\)，因为可先取超过全部读数的 \(R\)。平移给 \(\Pi_x w_R=0\)，且 \(|w_R|\le2\)。由于 \(\sum_j\Delta_j=0\)，在上述尾事件上有一只与 \(\Delta_0\) 异号。利用循环平移不变性，
\[
 \langle w_1,w_R\rangle
 =\frac1{128}E\sum_{i,j=0}^7
       [k_1(\Delta_i)-k_1(\Delta_j)]
       [k_R(\Delta_i)-k_R(\Delta_j)]\ge c_2/64 .
 \tag{DY92}
\]
每一项非负，至少一对及其反向均不小于一。由 DY40 及 \(k_R\) 的 Lipschitz 常数，
\(\langle w_R,B_\angle w_R\rangle\le C/(R^2L^2)\)
对两只角亏损都成立。DY7 控制全部固定根。大于 \(C_3/(R^2L^2)\) 的根上 \(w_R\) 二范至多 \(\sqrt{C/C_3}\)，取 \(C_3\) 足够大，用 Cauchy 从 DY92 得
\[
 \boxed{\begin{split}
       \|P_\angle(C q^2/L^2)w_1\|^2&\ge c,\\
                 C_{w_1}(m)&\ge c\exp(-C q^2 m/L^2) .
 \end{split}}\tag{DY93}
\]
这是固定有界量的**正窗**读数，不能由原概率趋零的作用壳承担。用 \(D_d(m)=o(1)\) 可经 DY82 得 \(V_p=o(1)\)。所以任意固定 \(\gamma>0\)，不用密度形状也不用另给 \(R\)，有
\[
 \boxed{\quad
 C_h(m)=o(1),\quad D_d(m)=o(1),\quad C_{w_1}(m)=o(e^{-\gamma m/L^2})
        \quad\Longrightarrow\quad\liminf{\cal L}_m>0 .
 \quad}\tag{DY94}
\]
第二项可以换成 \(V_p=o(1)\) 或 DY90 的方向和段数条件。因 \(m\gtrsim XL^2\log X\)，末项可能很强，单报此项为 \(o(1)\) 不足以得出上式。固定有界量的意义在于确定失败时的正谱方向。

### 9.4　原密度本身会被迫出现什么

若 \(Q_x\to0,\ \sigma=O(1)\)，DY43 给 \(M-o(M)\) 个原号、最小间隔 \(G_X\to\infty\)。取 \(1\ll R_X\ll G_X\)。DY12 给 \(\Pr(|x-a_A|>R_X)=o(1)\)，故只需再删 \(o(M)\) 个号，每只 \(I_j=[a_j-R_X,a_j+R_X]\) 各有至少 \(1/(2M)\) 质量。按中心排序，每只可取 \(v_j\in I_j\) 使 \(p(v_j)\ge1/(4MR_X)\)。余下各间隙长至少 \(G_X/2\)，合计质量 \(o(1)\)。除去 \(o(M)\) 个间隙，每个质量一致为 \(o(1/M)\)，可在其中取一点 \(z_j\)。于是
\[
 \boxed{\quad
 \#\{j\}=M-o(M),\qquad
 v_j<z_j<v_{j+1},\qquad
 \max_j\frac{p(z_j)}{\min(p(v_j),p(v_{j+1}))}\longrightarrow0 .
 \quad}\tag{DY95}
\]
末式只取未删间隙，因其中可使 \(p(z_j)=o(1/(M G_X))\)。这是原正单面作用在该支上的必要深谷，不能因配分的每个有限格被积函数严格正就排除。DY89 还要求它们在全变差上留下固定正费用。第 8 节的模型避免了把这种可能性与真实几何的存在性混为一谈。

## 10　逐号配对与同一组近似正交的方向

DY22 的 \(X^{-1/2}\) 含有将原号权改为均匀权的费用。保留原权后，异常号和大误差事件可以分别只丢 \(O(1)\) 个和 \(O(1/X)\) 的概率。以下只用第 2 节，\(Q_x\) 可以不小。用 DY9 的 \(y,s_0,\epsilon,a_j\) 和 DY16 的 \(D\)。允许把 \(\epsilon\) 换成它的任一上端，同时要求 \(\|D-D_s\|_{\rm HS}^2\le C X\epsilon^2\)。特别对 \(y=x,\ D=\mathfrak D_P\)，可取 \(\epsilon=\sqrt3\,\sigma\)。

令 \(N_*=\max(M,N)\)，将 \(D\) 补零到 \(N_*\) 维，矩阵记 \(\widehat D\)。另在原号侧取 \(A_0=\operatorname{diag}(a_1,\ldots,a_M,0,\ldots,0)\) 同样补齐。两侧的补维都至多 \(O(1)\)。在补齐的片空间取列矩阵 \(F_0\)，好号列为 \(P v_j\)，坏号及补位为零。则
\[
 \|F_0F_0^*-I\|_{\rm HS}^2+\sum_{j\in\mathcal J}\|(1-P)v_j\|^2
             \le C .
 \tag{DY96}
\]
第二项见 DY11。为证第一项，DY10 给
\(\|\sum_{j\in\mathcal J}R_j^2\|\le C\)，
因 \(R_j^2\preceq 2H_j^2+2(R_j-H_j)^2\)。把
\(\sum(R_j^2-H_j^2)\)
分成 \(\sum(R_j-H_j)R_j+\sum H_j(R_j-H_j)\)。对每项合成一张块行乘块列，取差的块矩阵二范平方至多 \(C\)，另一张的算子范数至多 \(C\)。故和的 Hilbert–Schmidt 范数至多 \(C\)。坏号的平方和另有迹上端 \(C\)。用 DY10 压到 \(P\) 上，再扣 \(PH-P\) 和补维即得。

特别若 \(P_g=P(1-P_{\cal G})\)，则
\[
 \operatorname{Tr} P_g
 \le\sum_{j\in\mathcal J}\|P_g v_j\|^2+C\sqrt{\operatorname{Tr}P_g},
 \qquad
 \operatorname{Tr}P_0(1-P_{\cal G})\le C(1+X\delta) .
 \tag{DY97}
\]
第一式用 DY96 与 \(P_g\) 的二范配对。第二式用 DY56–57、群平均及 \(P_0-P\) 的秩。这里没有给所有方向都付一次 \(\sqrt X\)。

### 10.1　对无界标记也能在原号基中看见矩阵

先取 \(\epsilon>0,\ r=\sqrt X\,\epsilon\)。令 \(g_j={\bf1}_{A=j}{\bf1}_{|s_0-a_j|\le r}\)，取列矩阵 \(J\) 的好号列为 \(V_{g_j}v_j\)，其余列为零。由 DY20，
\[
 \|J-F_0\|_{\rm HS}^2\le C,\quad
 \|JJ^*-I\|_{\rm HS}^2\le C,\quad
 \|\widehat D J-J A_0\|_{\rm HS}^2\le C X\epsilon^2 .
 \tag{DY98}
\]
中式用 DY96 及 \(\|F_0\|+\|J\|\le C\)。注意最后一式保留了 \(J\)，没有直接把它换成正交矩阵。令 \(J=U_1 S U_2^*,\ S=\operatorname{diag}(s_i)\ge0\) 为全维奇异值分解，\(W=U_1U_2^*\)。因 \(|s_i-1|\le|s_i^2-1|\)，
\(\|J-W\|_{\rm HS}^2\le C\)，且 \(s_i<1/2\) 的下标至多 \(C\) 个。

令 \(D'=U_1^*\widehat D U_1,\ A'=U_2^*A_0 U_2,\ E'=D'S-SA'\)。自伴性给
\[
      (E'+E'^*)_{ij}=(s_i+s_j)(D'-A')_{ij}.
 \tag{DY99}
\]
只有**两端同时**是小奇异方向时不作除法。把该小方块原样归入 \(L_*\)，其余归入 \(E_*\)，两块均按 \(U_1\) 旋回。于是
\[
 \boxed{\begin{gathered}
  \widehat D=W A_0 W^*+L_*+E_*,\qquad
     \operatorname{rank}L_*\le C,\quad \|E_*\|_{\rm HS}^2\le C X\epsilon^2,\\
  \sum_{j\in{\cal J}}\|W e_j-v_j\|^2\le C .
 \end{gathered}}\tag{DY100}
\]
末行把补位视为与原片正交，使用 DY96、98。\(L_*\) 可以很大，不能按其迹或算子范数计费。若 \(\epsilon=0\)，在固定有限格以任意正上端趋零，取酉矩阵的收敛子列，余项二范趋零，有界秩集合闭合。

固定有限多个读数时可共用同一 \(W\)，只让常数依赖数目。把 \(g_j\) 的截断条件改为每个读数分别满足自己的 \(r=\sqrt X\,\epsilon\)。被截去的概率按 DY12 分别至多 \(C/X\)，可求并。DY20 第二行对每个读数的截内二阶上端仍然成立。由同一 \(J\) 应用 DY99，各自有 DY100。此结论没有要求各个 \(D\) 对易。

### 10.2　保留一个实际重数的匹配

写 \(\zeta_i\) 为 \(\widehat D\) 的根，\(z_i\) 为相应正交单位向量，\(\widehat a_j\) 为 \(A_0\) 的对角元。矩阵 \(b_{ij}=|\langle z_i,W e_j\rangle|^2\) 双随机。利用 DY98 及 \(\|W-J\|_{\rm HS}^2\le C\)，在 \(r=\sqrt X\,\epsilon\) 处有
\[
 \begin{split}
 \sum_{i,j} b_{ij}\min(|\zeta_i-\widehat a_j|^2,r^2)
   &\le 2\|\widehat D J-J A_0\|_{\rm HS}^2+2r^2\|W-J\|_{\rm HS}^2\\
   &\le C X\epsilon^2 .
 \end{split}\tag{DY101}
\]
双随机矩阵为排列矩阵的凸组合。简证如下，任意一批行的正邻列数至少等于行数，因行列和均为一。若有非空真行子集取等，分成两个方块归纳。若所有非空真行子集都是严格不等式，任取一条正边配对，删行列后邻列数条件仍在，可归纳配完。减去所得排列上最小正权乘该排列矩阵，若有余量则再按公共行和归一，每次至少少一条正边。故有一张排列的截断总费用不超过 DY101。

舍去补位、坏号及配对差超过 \(r\) 的各项，合计至多 \(O(1)\) 个，因为每个超差项已付 \(r^2\)。余下原号集记为 \({\cal I}\)，由排列给出到真实根的单射 \(\pi\)。定义原圆事件 \(G=\{A\in{\cal I},\ |y-a_A|\le r\}\)。有
\[
 \boxed{\begin{gathered}
   \#{\cal I}\ge M-C,\qquad
   \sum_{j\in{\cal I}}|\zeta_{\pi(j)}-a_j|^2\le C X\epsilon^2,\\
   \Pr(G^c)\le C/X,\qquad
   E[{\bf1}_G|y-\zeta_{\pi(A)}|^2]\le C\epsilon^2 .
 \end{gathered}}\tag{DY102}
\]
用 DY12 及 \(p_j\le5/(4M)\) 得末行，未匹配的号可任意赋值。零误差用有限张排列及有限个子集取常值子列，或直接使 \(r\downarrow0\)。DY102 对每只读数可有不同的匹配。它保留每根原重数，没有假定热根简单。它也没有估计被舍去的 \(O(1/X)\) 质量对全场方差的贡献。

### 10.3　实际误差很小时的热谱量级

DY37 第一行可定量反解。设固定 \(a>0\)，一段长 \(B_*\) 的区间有 \(x\) 的质量至少 \(a\)。则
\[
     Q_x\ge \delta\ge c_a\exp[-C_a\min(B_*^2,V)/M^2].
 \tag{DY103}
\]
理由是 [U5](../physical-uniform147/README.md) 给 \(E x\le C\sqrt V\)，所以也有区间 \([0,C'\sqrt V]\) 容纳质量 \(1/2\)。取较短一段，质量至少 \(\min(a,1/2)\)，记其长为 \(B'\)。在 DY37 取 \(k=1,\ D=C_a'(1+B'/M)\)。因 \(M\to\infty\)，\(D\le c_0\sqrt V\)，故 DY36 仍适用。依次取大 \(C_a'\) 及充分晚的原格，使除含 \(\delta\) 一项以外的右侧之和至多所需质量的一半。移项，常数吸收 \(D\) 中的一即得。这里用单面的原矩避免了把 \(12\beta\sqrt V\) 当成典型长度。特别 \(Q_x>0\) 且 \(\log(1/Q_x)\le C(1+V/M^2)\)。

设 \(w_a\) 为 \(\mathfrak D\) 或 \(\mathfrak D_P\) 的经验概率中承载至少 \(a\) 的最短区间长度。若改用 DY64 的 \(D^{(1)}\) 也可。以 \(R=C_a(1+\sigma)\) 用 DY22 和交错，将该区间扩至长 \(w_a+4R\) 已有至少 \(a/2\) 的原概率。故
\[
     Q_x\ge c_a \exp[-C_a(\sigma^2+w_a^2)/M^2].
 \tag{DY104}
\]
对 \(D^{(1)}\) 还可直接付 \(w_{1/2}\)。由 DY64 和 DY66，
\[
 \frac1N\|D^{(1)}-\mu I_P\|_{\rm HS}^2
 \le \frac{C X_c^2}{N}\|P\dot{\mathscr R}P\|_{\rm HS}^2
 \le C\Xi,\qquad
 w_{1/2}^2\le C\Xi .
 \tag{DY105}
\]
末项取以 \(\mu\) 为中心的区间，按重数用二阶矩。于是任意真实 \(n\ge1\)，
\[
 \boxed{\quad
 C_h(n)+C{\cal L}_n\ge Q_x
   \ge c\exp\!\left[-C\frac{\min(V,\sigma^2+\Xi)}{M^2}\right].
 \quad}\tag{DY106}
\]
这里亦可把分子的上端改成 DY38 的平方乘固定常数。事实上令 \(g=E|x-x'|/4\)。两独立样本相距至多 \(8g\) 的概率至少一半，对第二只取平均可找到一段长 \(16g\) 承载至少一半，用 DY103。上述界都允许 \(p\) 有任意多次回升。

写 \(t_m=\log[1/({\cal L}_m+C_h(m))]\)，沿其趋于无穷的子列，DY106 给 \(\sigma^2+\Xi\ge c M^2t_m\)。因此各格要么 \(\Xi\ge c' M^2 t_m\)，要么由 DY41
\[
 \boxed{\quad
       C_Z(m)\ge c' M^2 t_m \exp[-C' m/(M^2 L^2 t_m)] .
 \quad}\tag{DY107}
\]
后者的低窗亦可取 \(C/(M^2 L^2 t_m)\)。在 \(\sigma=o(M\sqrt{t_m})\) 时，对任意 \(w=o(M\sqrt{t_m})\)，DY104 给所列任一矩阵的长 \(w\) 区间所收比例一致趋零。若 \(\sigma=o(\sqrt{t_m})\)，DY43、44、95 中相邻间隔可按 \(c\sqrt{t_m}\) 取下端。具体在 DY36 取 \(D=c_1\sqrt{t_m}\)，由 DY7、8、103 它在允许范围内且 \(\delta e^{C D^2}/D=o(1)\)。DY12 与条件方差令 \(|\nu_W-a_A|\le D/4\) 的失败率趋零。故删 \(o(M)\) 个号后中位数相距至少 \(D/2\)。在 DY44、95 取 \(1+\sigma\ll R_X\ll D\) 即得。这个速率不借假想早时钟的读数。

## 11　物理反查与边界

**时间及归一。** DY26 的一步与 DY30 的导数均来自同一份实际物理传递，\(T(s)\) 的标准化若另乘依参数的纯标量，DY30 的矩阵会平移，DY22 须一同平移作用读数才能使用。本文冻结归一，原迹的四体积共同减法没有另选。\(m_A\) 属于单份辅助扩散的换号首达，代入七批和双份时均取同一整数。\(Y_t\) 只分配原正面，没有改变面耦合。DY35 的条件倾斜只是一维密度证明，DY79 则是另列对照。实际首达时间远大于 \(M^2L^2\) 时，DY49 的下端可能趋零。没有把只在小于 \(m_A\) 时有的慢留存下端移到首达。热矩阵元分散也不提供[原式 (58)](../physical-stride168/INPUT.md) 中混合项的符号。

**紧致 \(U(1)\)。** 给某方向所有边同加角 \(\delta\)，每面的正反因子相消，绕行相位改变 \(e^{iL\delta}\)。所以 \(Y_t\)、\(Z\) 和全部作用分位数均不检测这一方向。给定单根轴向内积一般只剩两点，共面混合块在面角 \(\pi/2\) 退化。不能把 \(SU(2)\) 的角向固定空间估计移去该情形。

**一色、三色自由 Maxwell。** 沿 [DQ 第 10 节](../physical-deficit179/README.md) 及[双片对照](../physical-noether168/CHECKS.md)，横宽 \(x_{\rm box}=Na_{\rm lat}\)，物理热厚 \(Y_{\rm th}=n_t a_{\rm lat}\)，\(8\mid n_t\)。去谐和、纵向后，欧氏高斯有 \(3n_c(V-1)\) 个实平方，\(n_c=1,3\)。此处 \(V=n_t N^3\)。所以欧氏作用比热为 \(3 n_c(V-1)/(2V)\)，物理横向极化另计。设 \(d=4\sin^2(\pi/N), d_j=4\sin^2(\pi j/n_t)\)。第一对实正弦余弦中心二次模式的辅助根 \(2d\)，物理单模 \(Y_{\rm th} E=2n_t\operatorname{arsinh}(\sin(\pi/N))\)，反动量对取其两倍。在两片距离 \(n_t/4\) 时，时间零模可见方差比与平方模式方差比分别是
\[
 r_0=\frac{2/d}{\sum_{j=0}^{n_t-1}(1+\cos(\pi j/2))/(d+d_j)},\qquad r_0^2 .
 \tag{DY108}
\]
两片协方差在对称向量上的逆直接给上式。等边先加细，\(2n_t^2 d\to8\pi^2\)，物理读数为 \(2\pi,4\pi<32\)，分母只留 \(0,\pm1\) 即 \(r_0\le2/3\)。固定热厚，每个有限比例先加细再令 \(x_{\rm box}/Y_{\rm th}\to\infty\)，辅助读数按反比平方消失，物理读数按反比消失，\(1-r_0^2=O((Y_{\rm th}/x_{\rm box})^2)\)。若先仅拉长物理传递轴而固定横宽，读到 \(E=2\pi/x_{\rm box}\)，仍须再放宽横向。三色只改重数。有限比热与小辅助费用均不排除这种无质量支。

**伴随、共形和临界。** 两味伴随 Dirac 的 Banks–Zaks 形式两圈因子 \(2-40z\) 在 \(1/20\) 消失，不能判定红外相。物质改变 DY35 的球密度及原微分中的作用。热边界共形检验须保留热反周期自旋结构，换轴也须随之搬移。周期超迹可以消去全部配对正能态。同比热表 \(1+3e^{-t/2}\) 严格对数凸且容许能量按盒长倒数消失。固定临界厚度 \(Z_c\) 只放大其余三方向，\(Z_c/u_r\to0\)，仍可能有三维 Ising 型慢化。固定裸 \(N_\tau\) 先加细则 \(N_\tau a_{\rm lat}\to0\)。两者都没有 DY1 的四轴同比原前缀。

**紫外。** 对归一实正弦余弦对，逐点平方和恒为 \(2/V\)，中心化会一同消去最低模及 \(k=\pi/2\) 模的对角量。两者均可合为零总动量，但后者的辅助二次根 \(8\sin^2(k/2)=4\)，物理能量在格距倒数阶。裸 \(1/\beta\gg L^{-2}\)，单边 Haar 的 \(3/\beta\) 也没有给出点规不变的物理激发。DY44 只定位耦合导数，DY34 只定位相对 \(c\) 的热窗。二者合用仍未证明 \(c\to0\)。

## 12　复算与交接

只需本目录的 [check.py](check.py)、[Audit.lean](Audit.lean) 与此文。项目根运行

~~~sh
python3 -IB math_tools/handoffs/2026-12-15/physical-energy180/check.py
python3 -IB math_tools/handoffs/2026-12-15/physical-energy180/check.py --lean
~~~

也可在本目录运行同名脚本。使用 Python、NumPy 和现有 Lean 4.32.0 Mathlib 缓存。脚本不保存编译产物，不下载依赖，不读封存样本，不产生生产链。

| 范围 | 独立检查 |
|---|---|
| DY1–8、35、40 | 确定的 \(8^4\) 单位四元数场，24,576 个非交换正向面。核对点规、四色、四个中心、六钉、角向改动及同名边各自保和。另一张有限表逐项扣换序。对八个六钉强度用两种积分变量核对 Haar 密度。 |
| DY9–34、73–77 | 正传递闭圆穷举与独立开段求积，核对四段拼接的符号、非零频率排序、耦合导数、一步乘子、热窗泄漏、实轴配对及有界加权标记。 |
| DY37–55 | 首谐、平滑分位数、真实时间留存、各段分位数和八次平移。裸导数用复步长对比冻结中位累积分布与独立差绝对值。 |
| DY56–62、78–81 | 五个严格正传递核，三只热根各自的重根压缩，斜率为零而非对角响应很大。极小改动另按精确有理数测时间尺度。 |
| DY63–72、103–107 | 单周和两倍热长的真端片条件积分、开段一二阶矩与归一热矩阵导数交叉核对。另检验区间宽与均方量的关系。 |
| DY82–95 | 在 72 组密度水平上用精确有理数分段积分，检查全变差切段及定向前段。穷举 6,561 个八位循环读数的五种截断，区分固定分量与正窗读数。 |
| DY96–102 | 72 组极分解及 70,944 张排列，检查小奇异值方向、左右旋转、重根和截断配对。 |
| DY108 和第 11 节 | 紧圆平移、42 个 Maxwell 几何各两种色重数、双片方差、形式两圈零点、热自旋、临界长度和紫外动量。 |

Python 的场和正传递表只核有限恒等式、量级推算及反查。Lean 逐条检查 95 个有限代数命题，允许的公理限于标准的命题外延、经典选择及商类型。两者均未形式化整份测度论和谱论证明，也未测定原史上的 \(\sigma,\Xi,Q_x\) 或七批留存。本轮仅交这三件，登记与发布由主控统一处理。
