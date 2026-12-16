# 第 116 轮独核　纵向谱底以下的整数回绕律和增长动量窗

本页审计 [Z22–Z44](../physical-zero116/README.md)，再给出四项加强。沿用该稿 Z1–Z5 的条件和取限顺序。指定同一原群、历史、全 Gauss 正转移谱、全部联合整数标记、共同四体积减法及换轴实表。每个固定物理前缀先在原历史上完成加细、扩盒，再在同一实表上取 \(X_nJ_n=O(1)\) 且每个固定移位 \(b_{n_j+d}\to0\) 的带标记剩余聚点 \(G\)。本页固定一张这样的表及 \(Y,Z>0\)，按 Z3 扣除全零标记体积根，沿另一空间轴取长度 \(L\)。**下文一切移动的长度、时间、整数和谱窗都在已取完的 \(G\) 上。**

假定 [L7](../physical-light112/MEASURE.md) 的长轴测度 \(\omega=\sum_h\omega_h(Y,Z)\ne0\)，记
\[
 \begin{gathered}
 g=\inf\{\sqrt a:a\in\operatorname{supp}\omega\},\qquad
 \gamma=\lim_{L\to\infty}\min_{i:m_i\ne0} E_i(L),\qquad
                  0<\gamma\le g<\infty,\\
 p=2\pi m/L,\qquad P=1+|p|,\qquad
 \rho_s(p)=\sqrt{s^2+p^2},\qquad a_i=E_i(L)^2-p^2\quad (m_i=m).
 \end{gathered}
\]
这里 \(E_i\) 是余谱，仍合并全部旁观整数。由 [C25、C28、C31](../physical-cusp114/README.md) 有上述下端及 \(m_i\ne0\) 的全局正质量平方界。非零纵行由 \(\omega\ne0\) 及 [LA1](../physical-lightaudit112/README.md) 保证存在。Z22 给 \(m_i=0\)、\(L\ge1\) 的正下端。\(g\) 是按单位纵长取极限后看到的质量下端，单份离散根可以不在这项极限中。

## 结论

**低于 \(g\) 的整数律。** 在 \(0<\eta<g\) 上存在非负整数重数函数 \(n(\eta)\)，其非零点都满足 \(\eta\ge\gamma\)，在每个 \(0<\eta\le b<g\) 上只有有限个。令
\[
 N_m(\eta)=\sum_{d\mid m}\frac{n(\eta/d)}d\quad (0<\eta<g),
 \qquad d\mid0\text{ 取所有正整数}.
 \tag{ZE1}
\]
这是纵整数 \(m\) 在极限质量 \(\eta\) 的整数重数，具体含义见 ZE3。若 \(\gamma<g\)，有 \(n(\gamma)>0\)。对每个 \(k\eta<g\)，
\[
 \boxed{\quad
       \frac{n(\eta)}k
       =\sum_{d\mid k}\mu_{\rm M}(k/d)\,N_d(k\eta)\in\mathbb Z_{\ge0}.
       \quad}                                                     \tag{ZE2}
\]
\(\mu_{\rm M}\) 表示 Möbius 函数。故 \(n(\eta)>0\) 时，所有 \(k\eta<g\) 的倍数都在第零行实际出现，\(n(\eta)\) 必被这些 \(k\) 的最小公倍数整除。特别地 \(n(\gamma)=1\) 迫使 \(g\le2\gamma\)。

**指数精度的低质量谱。** 固定 \(0<b<g\)，避开 \(N_0\) 的支撑。存在正数 \(\kappa_b,c_b\)，当 \(L\) 足够大且 \(P\log L\le\kappa_b L\) 时，在每个 \(m\) 行的 \(a_i\le b^2\) 内可以按副本一一配对
\[
 \boxed{\quad
 \{a_i\}_{m_i=m,\ a_i\le b^2}\quad\longleftrightarrow\quad
 \bigsqcup_{0<\eta<b} N_m(\eta)\{\eta^2\},
 \qquad |a_i-\eta^2|\le C_b e^{-c_b L/P}.
 \quad}                                                         \tag{ZE3}
\]
允许两边都空。此处配对不分辨旁观整数，也不跟踪本征向量。

**每个纵整数的最低质量。** 即使 \(\gamma=g\)，也存在 \(\kappa>0\)，对所有 \(P\log L\le\kappa L\) 和充分大的 \(L\)，第 \(m\) 行非空且
\[
 \boxed{\quad
 \left|\min_{i:m_i=m} a_i-\gamma^2\right|
                 \le C P\,\frac{\log L}L .
 \quad}                                                         \tag{ZE4}
\]
当 \(\gamma<g\) 时，右侧可改为 \(C e^{-cL/P}\)，最低一簇有 \(n(\gamma)\) 份。ZE4 对 \(P=o(L/\log L)\) 给质量平方收敛。与 [#114 B29–B35](../physical-boundary114/BESSEL.md) 和 [U1](../physical-boost114/README.md) 相比，所加输入为 Z2–Z3 的体积根剥离及其后的长轴余项。

**增长动量的逐行分布。** §7 的 ZE34–ZE36 在 \(|p|\to\infty,\ P=o(L/\log L)\) 的每一行给相对于 \(4\pi L|p|\) 的质量平方计数极限，保留依赖 \(m\) 的全部回绕系数。各式常数允许依赖 \(G,Y,Z\)。这些结果尚未判定 \(\gamma\) 与 \(g\) 是否相等，也未给出原有限格证书或原相的共同正隙。

## 1　独立审计 Z22–Z44

### 1.1　去根、余缝和分母

Z22 的两向倍率可以逐个剩余序号延续。正紧形状段上，Z2 给统一的剩余下端，在任一正紧能窗中扣去连续的有限个体积根后，合格端点间计数局部恒定。碰撞点以原整簇的 Z5 为界，剩余次序的对数沿对数长度在每个起点的两侧局部都满足斜率界一。由右上导数比较得整段界。对任一阈值 \(v\) 和放大比例 \(r\)，原低端相对编号在两形状的 \(v,rv\) 处之差中，Z3 给出的体积贡献和共同常数恰好相消。因此可在 [PA6](../physical-paudit115/README.md) 中用剩余次序的单条弦。若 \(E=E_i(x), E'=E_i(2x)\)，得到
\[
 e^{-2xE}\big((xE)^2-(xE'/2)^2\big)\le C x^2e^{-c x}.
\]
\(xE\ge E_i(1)\) 有统一正下端，故低于 \(c/4\) 时晚段有 \(E'\ge 3E/2\)，其余能量由倍率至少保住 \(c/8\)。这给 Z22。Z23 只用换轴后对 \(\lambda(x)/x\) 的相邻比例段差求和。下文将 Z23 的余项仍记为 \(q\)，将二次系数余项 \(d(x)\) 记为 \(D_2(x)\)，以免与分母混淆。记 \(H^\alpha(t;L)\) 为带纵角的剩余热和，\(K_m(t;L)\) 为其 Fourier 系数。

令 \(T=(t,L\alpha), X=(0,L)\)，取互素 \(d,b\)，\(d\ge1\)，写 \(dc+ab=1\)。变基
\[
 v=dT-bX,\qquad w=aT+cX=(a/d)v+X/d,\qquad A=tL .
\]
把 \(v\) 转成空间，沿 \(v\) 的余缝（以圈计）及新时间分别为
\[
 r^2=d^2t^2+L^2(d\alpha-b)^2,\quad
 \beta=\frac a d+\frac{L^2(d\alpha-b)}{d r^2},
 \qquad U=A/r .
 \tag{ZE5}
\]
方向反号可由反射消去。由 [K49](../physical-cone110/EXACT.md) 及整数换基，\(G^\alpha(t;L)=G^\beta(U;r)\)。Z3 的体积项在实角下不变，\(B A^2+\ell A\) 也不随基变。**保留** \(H^\beta(U;r)\) 后再用 Z22 取绝对值。实角、\(1\le t\le L\) 下最短列长 \(r\le C\sqrt A\)，其他无向原始列均长至少 \(A/r\)，格点间距至少一。因此把所有列都写入，误差 \(O(e^{-c\sqrt A})\)。这包括最短列并列和原空间列为最短的情形。

原空间列给 \(t^2 D_2(L)+tq(L)\)，恰与原切口同一项相消。其余列在 \(y=L(\alpha-b/d)\) 上展平，\(r=d\sqrt{t^2+y^2}\)，\(d\alpha=dy/L\) 这里左边是角微分。按 \(b\bmod d\) 求和给 \(c_d(m)=\sum_{b\bmod d,(b,d)=1}e^{-2\pi i mb/d}\)。设
\[
 \begin{split}
 R&=\sqrt{t^2+y^2},\qquad q_m(r)=\sum_{d\ge1}\frac{c_d(m)}d\,q(dr),\\
 Q_m(t,p)&=\int_{\mathbb R}e^{-ipy}\frac tR q_m(R)\,dy,\\
 F_m(t,p)&=4\pi\sum_{d\ge1}\frac{c_d(m)}{d^4}
       \int(\rho_{d\sqrt a}(p)+1/t)e^{-t\rho_{d\sqrt a}(p)}\,d\omega(a).
 \end{split}                                                      \tag{ZE6}
\]
\(q_m\) 的下标表示整组分母，首分母项另记 \(Q^{(1)}\)、\(F^{(1)}\)。二次项的 \(d^{-4}\) 中，\(d^{-2}\) 来自 \(U^2\)，[LA3](../physical-lightaudit112/README.md) 在 \(dy\) 上的 Fourier 反演及能量伸缩各付 \(d^{-1}\)。于 \(p=0,m=0\)，阈值权与连续段合计 \(4\pi E\,\Omega([0,E^2])\) 正是 Z27。故
\[
 K_m(t;L)=L F_m(t,p)+Q_m(t,p)+O(e^{-c\sqrt{tL}}).
 \tag{ZE7}
\]
固定 \(G,Y,Z\) 是必要的。两份不同纵长的 \(Q_0\) 可以完全相消，非零 \(m\) 若只保留同一整数，动量已经改变。

### 1.2　正测试在窄窗中的常数

Z28 的紧支撑收敛可用 \(e^{-E}\) 乘成有限测度，再用 \(e^{-E}\) 的多项式逼近。Z29–Z34 的消根因子在 \(y_i\ge a\) 时分母正。在 \(E\in[g+\epsilon/4,g+\epsilon/2]\) 时 \(2y/a-1\ge1+\epsilon\)，故 \(n=\lceil\epsilon^{-1/2}\rceil\) 给导数下端 \(c/\epsilon\)。归一化对数的积分下端与 \(\epsilon\) 无关。Z37 用较短长度 \(L/2\) 作差，从右侧删去的热和带负号。

Z38–Z44 的极窄窗也可以直接核对。取 \(I=[g+r,g+r+h]\)，\(0<h\le r/1000\)，\(\theta'(E)=(e^{E-g+r}-1)^{-1/2}\)。角宽 \(w\asymp h/\sqrt r\)，中心 \(\theta_0\) 满足 \(\theta_0/w\ge 2r/h\)。固定足够小的 \(r\) 上端使 \(\theta_0<1/10\)。区间 \([1/(8w),1/(4w)]\) 乘 \(\theta_0\) 后长度至少 \(125\)，网格步长小于 \(1/10\)，从中选整数 \(m\) 使 \(m\theta_0\bmod\pi\in[\pi/3,2\pi/3]\)。对整个 \(I\)，\(|m(\theta-\theta_0)|\le1/8\)，故 \(b_m=\cos(m\theta)\) 的能量导数模至少 \(c/h\)，而且符号固定。

在 Z38 取 \(n=\lceil 32/w\rceil\)。由 \(|\sin(\phi/2)|\ge\operatorname{dist}(\phi,2\pi\mathbb Z)/\pi\)，两项在窗外至多 \((2\pi/32)^2<1/16\)。窗内的 \(J=\{|\theta-\theta_0|\le1/n\}\) 有 \(|J|\gtrsim h\)，其上第一项本身的半权已超过 \(1/4\)。若 \(|b_m(y_i)|>3\)，消根因子平方前的模至少 \(1/2\)。其余用均匀 \(E\in J\) 时 \(b_m\) 值的密度上端 \(C h/|J|\)，乘以 \(\int_{-1}^1|\log|s||\,ds=2\) 支付负部。Z39 对数损失至多 \(C k\)，常数与 \(h,r\) 无关。

Z42 的补偿权在 \(y\ge e^{-g-1}\) 为 \(y\) 乘一份负二项分布的截断质量，其被截尾小于 \(1/4\)。在 \(0\le y\le1\) 上该权不超过 \(y\)。取 \(s\sim\alpha L,\ M\sim\beta Lw,\ k<\kappa Lw\) 时，次数与系数对数只付 \(O_g((\alpha+\beta+\kappa)L)\)，ZE7 的误差给 \(e^{-c\sqrt\alpha L}\)。先取小 \(\alpha\)，再取小 \(\beta\) 和更小的 \(\kappa\)。Z44 左边下端中的 \(c_{r,h}\) 只须为正，右边第一项与之相比至多 \(O_{r,h}(1)\exp(-2M\log4+Ck)\)。误差项同样可以吸收，**先固定 \(r,h\) 再送 \(L\to\infty\)**。移除 \(g-r\) 以下的 \(o_{r}(L)\) 个位置后，正整数重数给 \(\mu(I)\gtrsim h/\sqrt r\)。Z27 的连续段只付 \(O(h)\)，低于 \(2g\) 时其余质量都来自 \(d=1\)。向内缩开窗、在离开 \(g\) 的紧段分割后相加给 Z41。此推导未发现需更改的主结论。Z41 允许 \(g^2\) 处有原子，也允许重数逐渐逼近谱底的非孤立情形。

## 2　纵整数零在 \(g\) 以下的有限根

写 \(\sigma_L=\sum_{i:m_i=0}\delta_{E_i(L)}\)，\(V_L(u)=\sigma_L([0,u])\)。时间一处有 \(\int e^{-E}d\sigma_L\lesssim L\)。ZE7 给 \(L\le X\le2L,\ 1\le t\le L\) 时
\[
 \left|\int e^{-tE}\,d(\sigma_X-\sigma_L-(X-L)\mu)(E)\right|
             \le C e^{-c\sqrt{tL}},
 \qquad \operatorname{supp}\mu\subset[g,\infty).
 \tag{ZE8}
\]
这里 \(\mu\) 同 Z27。

### 2.1　计数在 \(L^{-1/4}\) 的误差内夹逼

固定 \(b<g\)，\(0\le u\le b\)，令 \(h=L^{-1/4}\)，
\[
 y=e^{-E},\quad v=\tfrac12(e^{-u}+e^{-u-h}),\quad
 j_0=\lceil nv\rceil,\quad n=\lfloor\epsilon L\rfloor,\qquad
 T(y)=\sum_{j=j_0}^n {n\choose j}y^j(1-y)^{n-j}.
\]
\(0\le T\le1,\ \|T\|_1\le3^n\)，\(\|\,\cdot\,\|_1\) 为单项式系数绝对和。起始次数至少 \(c_b n\)。有
\[
 1-T(y)\le e^{-c_bnh^2}\quad(E\le u),\qquad
 T(y)\le n y\,e^{-c_bnh^2}\quad(E\ge u+h).
 \tag{ZE9}
\]
确实 Bernoulli 变量 \(B\) 的 \(\log\mathbb E e^{s(B-\mathbb E B)}\) 在零处函数及一阶导数为零，二阶导数为倾斜后的方差，至多 \(1/4\)。对 \(n\) 份和作指数估计给偏离均值比例 \(a\) 的单侧上端 \(e^{-2na^2}\)。高能端取出一次成功，按其位置求并，剩余 \(n-1\) 次要求 \(j_0-1\) 次成功，均值比例仍差至少 \(c_b h\)。离 \(u\) 有固定正距离时两条误差中的 \(h^2\) 可以换成固定正常数。

对 \(T\) 用 ZE8 的误差至多 \(C3^n e^{-c'_b\sqrt\epsilon L}\)。先取小的固定 \(\epsilon\)。因 \(g-b>0\)，\(\mu\) 的积分项按 ZE9 的固定距离版及时间一支付，故
\[
 \left|\int T(e^{-E})\,d(\sigma_X-\sigma_L)\right|\le C_b e^{-c_b L}.
 \tag{ZE10}
\]
同样可乘任何固定非负整数次 \(y^j\)。ZE9 两端误差总计 \(O_b(L^2e^{-c_b\sqrt L})\)。由计数为整数，有
\[
         V_L(u)\le V_X(u+h),\qquad V_X(u)\le V_L(u+h).
 \tag{ZE11}
\]
这些式子对 \(X\in[L,2L]\) 及 \(u\in[0,b]\) 一致，允许阈值恰好穿过一个重根。

### 2.2　固定空窗之后，指数精度匹配

对每个 \(b_0<b\)，从足够大的固定 \(L_0\) 开始，沿 \(2^jL_0\) 作 ZE11，最后接一段可比长度。总偏差至多 \(C L_0^{-1/4}<b-b_0\)。于是所有 \(L\ge L_0\) 的 \(V_L(b_0)\) 均受 \(V_{L_0}(b)\) 控制。对同一次序的能量，若从任意足够大的 \(L\) 出发有一项不超过 \(b_0\)，则任意 \(X\ge L\) 上该序号均存在，且与出发点相差至多 \(C L^{-1/4}\)。这里先用一个方向确保该序号留在 \(b\) 以内，再在每一步用反向不等式。故每个下极限小于 \(g\) 的序号都有极限，记各极限的重数为 \(N_0(\eta)\)。这些极限在 \(g\) 以下局部有限，且由 Z22 一致离零。

取 \(u<g\) 不在极限谱上。由刚证的局部有界计数及逐序号结论，\(u\) 两侧有固定宽度的空窗，晚段总有同一数目的 \(J\) 份根在其下。ZE10 及离开过渡段的 ZE9 给出这些根的 \(y^j\) 和在 \(L,X\) 两长度上的差为 \(O(e^{-cL})\)，可取 \(1\le j\le J\)。沿二倍链求和到无穷，与极限幂和之差仍有同一误差上端。Newton 恒等式给首一多项式系数同一误差，在每个实际根处代入极限多项式，与最近极限根的距离至多 \(C e^{-cL/J}\)（\(J=0\) 时无需估计）。重数在逐序号收敛时已确定。在此正紧窗内恢复能量仍为指数精度。

在 ZE7 取 \(m=0,\ L=K t\)，其中 \(K\) 为足够大的固定数。对任意 \(b<g\)，从 \((b,g)\) 选空窗分界，\(K\) 取到足以使有限根的逼近误差以及 ZE7 误差均小于 \(O(e^{-bt})\)。高端以时间一支付，给
\[
       Q_0(t,0)=\sum_{\eta<b}N_0(\eta)e^{-\eta t}
                                 +O_b(e^{-b t})\quad(t\to\infty).
 \tag{ZE12}
\]
\(F_0(t,0)=O(e^{-gt})\) 可由 Z27 直接读出。此处对低于 \(g\) 的每个固定 \(b\) 选一次 \(K\)，尚未取 \(b=g\)。

## 3　一次余项的全纯界、回绕和径向变换

### 3.1　先在实轴取得速率

以下有用的初等延拓原则如下。若 \(f\) 在某右半平面全纯且有多项式上端，实轴上 \(f(t)=O((1+t)^C e^{-u t})\)，则在稍缩右半平面
\[
           |f(z)|\le C'(1+|z|)^{C'} e^{-u\Re z}.
 \tag{ZE13}
\]
在以大实数 \(R\) 为顶点的上下两个右象限，对 \(e^{u z} f(z)/(1+z)^M\) 用最大模原理。取足够大 \(M\) 控制两道径，在上象限另乘 \(\exp[-\epsilon e^{-3\pi i/8}(z-R)^{3/2}]\) 控制无穷圆弧。下象限取反号角，先放开圆弧，再令 \(\epsilon\downarrow0\)。同样的屏障允许下段使用象限调和测度。所有估计可对有共同实轴上端和共同复多项式上端的族一起使用。

为给 \(q\) 取得初始复界，取 \(X\ge1\)，令
\[
       q^X(z)=H(z;X)/X-XD_2(z).
\]
在 \(\Re z\ge1\)，Z22 与 L7 给 \(|q^X|\le C X\)。实 \(t\ge1\) 上由换轴有严格等式
\[
 q^X(t)-q(t)=X^{-1}\{H(X;t)-t^2D_2(X)-t q(X)\},
 \qquad |q^X(t)-q(t)|\le C t^2 e^{-cX}.
\]
将 \(q^{2X}-q^X\) 除以 \((1+z)^2\)，在顶点一的上下右象限用两常数原理，得模上端
\[
       C X e^{-cX\vartheta(z)},\qquad
       \vartheta(z)=1-\tfrac2\pi|\arg(z-1)|.
\]
可直接对对数模减去两径上端的线性角插值，内外圆弧分别用 \((z-1)^{-1/2},(z-1)^{1/2}\) 的正实部作屏障。沿二倍链求和，\(\sum 2^j e^{-c2^j\vartheta}\lesssim1/\vartheta\)。故 \(q\) 延拓到 \(\Re z>1\)，在 \(\Re z\ge2\) 有多项式上端。由 Z23 与 ZE13 先得某个正速率 \(u\)。于是 \(q_m\) 亦有同一型的一致上端，且
\[
     Q_m(t,0)=2t\int_0^\infty q_m(t\cosh v)\,dv
 \tag{ZE14}
\]
在稍缩半平面也有共同复多项式上端，甚至可保留某个严格正的衰减率。

### 3.2　零行反演

置 \(T(t)=Q^{(1)}(t,0)\)，有 \(Q_m(t,0)=\sum_{j\ge1}c_j(m)T(jt)/j^2\)。用
\(c_j(m)=\sum_{r\mid(j,m)}r\mu_{\rm M}(j/r)\) 展开，写 \(B_1(t)=Q_1(t,0)\)，得
\[
 Q_m(t,0)=\sum_{r\mid m}\frac{B_1(rt)}r,\qquad
 B_1(t)=\sum_{d\ge1}\frac{\mu_{\rm M}(d)}d Q_0(dt,0).
 \tag{ZE15}
\]
正衰减率支付全部重排。ZE12 给
\[
 \begin{split}
 n(\eta)&=\sum_{d\ge1}\frac{\mu_{\rm M}(d)}d N_0(\eta/d),\\
 Q_m(t,0)&=\sum_{\eta<b} N_m(\eta)e^{-\eta t}+O_b(e^{-bt}),
                      \qquad 0<b<g .
 \end{split}                                                      \tag{ZE16}
\]
这里 \(N_m\) 用 ZE1 定义，\(m=0\) 恢复原来的 \(N_0\)。误差对 \(m\) 一致，因为每个固定指数窗只涉及有限分母，其余用 ZE14 的某个正速率。此时系数仍可能为有理数，尚未使用非零行的整数性。令 \(\mathcal S\) 为所有 \(N_0\) 的正质量及其正整数倍在 \((0,g)\) 内的并，则每个 \((0,b]\) 内只有有限个候选，所有 \(m\) 在其中只有有限套可能的系数。

### 3.3　把实指数恢复到任意纵动量

定义
\[
 f_\eta(r)=\frac{1}{2\pi}\int_{\mathbb R}e^{-r\rho_\eta(v)}\,dv .
\]
在 \(t>0\) 有精确变换
\[
        \int_{\mathbb R}e^{-ipy}\frac{t}{R}f_\eta(R)\,dy
                 =e^{-t\rho_\eta(p)} .
 \tag{ZE17}
\]
例如将 \(e^{-r\sqrt B}\) 写成
\((r/(2\sqrt\pi))\int_0^\infty u^{-3/2} e^{-r^2/(4u)-uB}du\)，依次对 \(v,y\) 作高斯积分。该积分式由 \(w=r/(2\sqrt u)\) 和 \(\int_0^\infty e^{-w^2-a^2/w^2}dw=(\sqrt\pi/2)e^{-2a}\) 得到，后者对 \(a>0\) 求导后用 \(w\mapsto a/w\) 即得。

将 ZE16 的指数和从 \(Q_m(t,0)\) 减去，记余量为 \(J_m(t)\)。由 ZE13、ZE14 及 Cauchy 内点估计，
\(|J_m(t)|+|J_m'(t)|\lesssim_b(1+t)^C e^{-bt}\)。记 \(q_m^\circ=q_m-\sum_{\eta<b} N_m(\eta) f_\eta\)。ZE17 的零频变换给
\[
 F(u)=\frac{J_m(\sqrt u)}{\sqrt u}
       =\int_u^\infty \frac{q_m^\circ(\sqrt v)}{\sqrt v}
                                           \frac{dv}{\sqrt{v-u}},
 \qquad
 q_m^\circ(r)=-\frac r\pi\int_r^\infty
       \frac{J_m'(t)/t-J_m(t)/t^2}{\sqrt{t^2-r^2}}\,dt .
 \tag{ZE18}
\]
第二式把第一式再作一次相同积分，内层 Beta 积分为 \(\pi\)，再把积分变量平移后求导。初始复界给所需的指数可积性。故 \(q_m^\circ\) 在实轴保留带多项式的速率 \(b\)，再用 ZE13 得复界。

在剩余的变换中把 \(y\) 移到 \(y-itp/\rho_b(p)\)。沿途平方根取正实部，终线上
\[
 \Re R\ \ge\ \sqrt{(tb/\rho_b(p))^2+y^2}.
\]
当 \(t/P\) 足够大时整条移线都在已证半平面。两端竖边由指数可积性消失。设 \(v=tb/\rho_b(p)\)，\(\sqrt{v^2+y^2}\ge v\)，在 \(|y|\ge2v\) 还有 \(\sqrt{v^2+y^2}\ge v+|y|/2\)。因此只付多项式，指数为 \(b v+t p^2/\rho_b=t\rho_b\)，给
\[
 \boxed{\quad Q_m(t,p)=\sum_{\eta<b}N_m(\eta)e^{-t\rho_\eta(p)}
       +O_b((1+t+P)^C e^{-t\rho_b(p)}) .\quad}                   \tag{ZE19}
\]
同理，\(Q_0(t,0)\) 若本身有带多项式的实衰减率 \(b>0\)，由 ZE15 或 \(Q_0=T+\sum_{j\ge2}\varphi(j)T(jt)/j^2\) 反演，首分母 \(T\) 也有此速率。具体 \(B_1=\sum\mu_{\rm M}(d)Q_0(dt,0)/d,\ T=\sum_{j\ge1}B_1(jt)/j^2\)。对 \(T\) 作 ZE18、ZE13 得 \(q\) 的同速率。于是 \(Q^{(1)}\) 的上端用 \(\rho_b\)，其余分母合计上端可用 \(\rho_{2b}\)，因为 \(\sum_{d\ge2}c_d(m)q(dr)/d\) 有实速率 \(2b\)。

## 4　有理垂线上的复余缝给增长动量的误差

本节加强 ZE7 的余项。给定任意固定 \(B_*>g\)，存在常数 \(P_0>1\)，两种固定时间比例 \(\alpha_0,\alpha_1>0\)，使得
\[
 \left|K_m(t;L)-L F_m(t,p)-Q_m(t,p)\right|
       \le C L^C e^{-t\rho_{B_*}(p)-c L/P}.
 \tag{ZE20}
\]
使用范围为 \(P\log L\le L,\ \alpha_j L\le t\le 6\alpha_j L\)，\(P\le P_0\) 取 \(j=0\)，\(P>P_0\) 取 \(j=1\)，\(L\) 足够大。可以要求 \(6\alpha_j<1\)。两个比例都不随 \(L,m\) 改变。若把 \(L\) 换为 \(L'\in[L/3,L]\) 并保持同一 \(p\)，下文只在 \(P\log L\le\kappa L,\ \kappa<1/4\) 使用，这确保在 \(L'\) 处也合格。

### 4.1　同一全纯余项

记 \(T_0=t/L\)，仍用 \(A=tL\)。对 \(|\Im z|<T_0\) 中的复角，以
\[
 r_{d,b}(z)=\sqrt{d^2t^2+L^2(dz-b)^2}
\]
取正实部，另计原空间列 \(r_{0,1}=L\)。在下文所需的内条带设
\[
 \mathcal D(z)=G^z(t;L)-R_G(AYZ)-c_G-B A^2-\ell A
 -\sum_{(d,b)}^*\left[\frac{A^2}{r_{d,b}(z)^2}D_2(r_{d,b}(z))
                    +\frac{A}{r_{d,b}(z)}q(r_{d,b}(z))\right],
 \tag{ZE21}
\]
星号包括原空间列及 \(d\ge1,(d,b)=1\) 的全部整数对。这里 \(B=B_G(Y,Z)\)。原空间列与原切口的两项**精确相消**，因此 \(\widehat{\mathcal D}(m)\) 正是 ZE20 左侧绝对值中的差。Z3 的实角式在复角上由热级数和唯一性延拓。

暂取 \(T_0\) 在一个固定正紧段内，\(P\) 足够大且 \(P\log L\le L\)。令 \(\delta=T_0/P^2\)。在 \(|\Im z|\le T_0-\delta/2\) 有
\[
 \Re r_{d,b}(z)\ \ge\
 \sqrt{d^2t^2(1-\lambda^2)+L^2(d\Re z-b)^2},
 \qquad \lambda=\Im z/T_0 .
 \tag{ZE22}
\]
第一项平方根 \(\gtrsim dt/P\) 趋于无穷，故 ZE13 保证求和正常收敛且总模有 \(L\) 的多项式上端。固定 \(d\) 时，\(\sum_b e^{-c L|d\Re z-b|}\) 一致有界，再对 \(d\) 用几何和即可。对原角热和用 \(E_i\ge |p_i|\)，
\[
 |H^z(t;L)|\le H((1-|\lambda|)t;L).
\]
对 \(r\ge1\)，Z22 证明中的剩余倍率给 \(H(s;r)\le H(s/r;1)\lesssim 1+(r/s)^6\)。末步由 [PA7](../physical-paudit115/README.md) 前的二倍窗 \(O(R^6)\) 及 Z2 在单位处的正下端。这里所有 \(r,s^{-1}\) 都至多是 \(L\) 的固定幂。综上 \(\mathcal D\) 在该闭内条带的邻域全纯，且在其上 \(|\mathcal D|\le C L^C\)。

### 4.2　每个有理数给一条指数小的垂线

令 \(z=b/d+i\lambda T_0\)，最简分母 \(1\le d\le\lceil\delta^{-1/2}\rceil\)，并保留上一段的内条带。沿 ZE5 的换基有
\[
 r=dt\sqrt{1-\lambda^2},\qquad
 U=\frac{L}{d\sqrt{1-\lambda^2}},\qquad
 \beta=a/d+i\lambda U/r,\qquad
 G^z(t;L)=G^\beta(U;r).
 \tag{ZE23}
\]
证明从有理中心附近的实角使用 K49 与 ZE5，沿垂线作解析延拓。路径上 \(U,r\) 始终是正实数且 \(|\Im\beta|<U/r\)。[K58 的局部联合全纯性](../physical-cone110/SHELL.md) 在各点给出一片邻域，故实中心处的等式可以沿任意这样的紧线段延拓。这里仅添上实余角 \(a/d\)，所有绝对估计不变。没有假定复格基上的转移为正。

由 C28 最后一式和 Z22，有一个常数 \(\eta_*>0\)，对 \(r\ge1\) 的所有剩余根有 \(E^2-(2\pi m_i/r)^2\ge\eta_*^2\)。所以
\[
 U(E-|\lambda|\,|2\pi m_i/r|)
   \ge U\sqrt{1-\lambda^2}\,\eta_*=\eta_* L/d.
\]
留一半指数用 \(H((1-|\lambda|)U/2;r)\) 支付。这里 \(r\ge1\)，且 \(r,U,U^{-1},(1-|\lambda|)^{-1}\) 均有多项式界。ZE21 中 \((d,b)\) 那一项正好是 ZE23 右侧的两个余系数。其他非平行列 \((d',b')\) 有 \(|d'b/d-b'|\ge1/d\)，由 ZE22 每个复长实部至少 \(L/d\)。留出一半衰减供求和，原空间列也合格。因此
\[
           |\mathcal D(b/d+i\lambda T_0)|\le C L^C e^{-c_0 L/d}.
 \tag{ZE24}
\]
常数 \(c_0>0\) 可取只依赖 \(\eta_*\) 和 \(q,D_2\) 的固定实衰减率，与将要选择的小 \(T_0\) 无关。多项式前因子及起始长度允许依赖 \(T_0\) 的正紧段。

### 4.3　用有限方形的调和函数插入垂线间隙

取 \(\Im z=T_0-\delta\)，实部为 \(x\)。由鸽巢原理可取最简 \(b/d\) 使 \(d\le\lceil\delta^{-1/2}\rceil\)，且 \(w=|x-b/d|\le\sqrt\delta/d\)。设 \(P\ge 8/\sqrt{T_0}\)，从而 \(w\le T_0/8\)。以该垂线为方形左边（必要时左右反射），上边取 \(\Im z=T_0-\delta/2\)，边长 \(T_0\)，向下的坐标为 \(v\)，水平距离为 \(u\)。在方形中
\[
 h(u,v)=\frac2\pi\arctan(v/u)-v/T_0
\]
调和，左边至多一，另外三边至多零。对数模用 ZE24 和全条带多项式界比较，得
\[
 \log|\mathcal D(z)|\le\log(C L^C)-(c_0L/d)h(w,\delta/2).
\]
左上角可用连续的垂线界取上极限，\(w=0\) 直接用 ZE24。因 \(w\le T_0/8,\ \delta/2\le T_0/8\)，有 \(h(w,\delta/2)\ge c\min(1,\delta/w)\)。无论 \(w\) 是否小于 \(\delta\)，都有
\[
 \frac1d\min(1,\delta/w)\gtrsim\sqrt\delta.
\]
下侧作反射得到同一估计。故在适当符号的水平线上移 Fourier 积分，实周期一使两侧竖边相消，得到
\[
 |\widehat{\mathcal D}(m)|
 \le C L^C\exp\!\left[-t|p|+\frac{t|p|}{P^2}
                               -c_1\frac{\sqrt{tL}}P\right].
 \tag{ZE25}
\]
沿线的衰减指数 \(c_1\) 仍不依赖小 \(T_0\)。先用 \(\rho_{B_*}(p)-|p|\le C_{B_*}/P\) 取小 \(\alpha_1\)，使 \((1+C_{B_*})\sqrt{6\alpha_1}<c_1/2\)。再取 \(P_0\ge 8/\sqrt{\alpha_1}\)。大动量得 ZE20。小动量只需在 ZE7 取更小的固定 \(\alpha_0\)，使 \(c\sqrt{t L}>2 t\max_{|p|\le P_0}\rho_{B_*}(p)\)。证明完整。若只在实角上取绝对值，ZE7 的那一份误差无法直接抵付 \(t|p|\)。

## 5　整数谱的提取与低质量乘数

由 ZE6，对任意固定 \(k\ge1\)，在 \(t/P\) 足够大时有
\[
 |F_m^{(\ge k)}(t,p)|\le C_k P e^{-t\rho_{kg}(p)},
 \tag{ZE26}
\]
上标表示只加 \(d\ge k\)。确实在 \(s\ge kg\) 上有 \(\rho_s-\rho_{kg}\ge c_k(s-kg)/P\)。使用 \(|c_d(m)|\le d\)、L7 的任意正时间可积性和 \(s=d\sqrt a\) 即可求和。此处 \(k\) 固定。

取 \(0<b<g\) 避开 §3 的候选集 \(\mathcal S\)，选 \(b<b_1<b_2<g\)，使 \([b,b_2]\cap\mathcal S=\varnothing\)。令 \(\eta_1,\ldots,\eta_J\) 为 \(b\) 以下候选。取 ZE20 给出的对应 \(\alpha=\alpha_j\)，写 \(s=\alpha L\)。在 \(P\log L\le\kappa_b L\) 内，ZE19、ZE20、ZE26 给出
\[
 K_m(t;L)=\sum_{\ell=1}^J N_m(\eta_\ell)e^{-t\rho_{\eta_\ell}(p)}
            +O_b(L^C e^{-t\rho_{b_2}(p)})
             \qquad(s\le t\le 2s).
 \tag{ZE27}
\]
按实时间取 \(t=s+jP,\ 0\le j\le2J\)，均在该区间。记
\[
 Y(E)=e^{-P(E-|p|)},\qquad y_\ell=Y(\rho_{\eta_\ell}(p)),\qquad
                 W(y)=\prod_{\ell=1}^J(y-y_\ell)^2 .
\]
此处 \(Y(E)\) 是测试变量，与旁观长度分开。由
\[
 P(\rho_u-\rho_v)=\frac{P(u^2-v^2)}{\rho_u+\rho_v}
\]
可知这些 \(y_\ell\) 在 \((0,1)\) 中有共同正间距及正下端。通过 ZE27 的各时间读出 \(e^{-sE}Y(E)^j\)，因 \(e^{jP|p|}e^{-jP\rho_{b_2}}\le1\)，误差没有额外的动量费用。因此
\[
      \sum_{m_i=m} e^{-sE_i}W(Y(E_i))\le C L^C e^{-s\rho_{b_2}} .
 \tag{ZE28}
\]
对每个 \(E_i\le\rho_{b_1}\)，单位副本及 \(\rho_{b_2}-\rho_{b_1}\gtrsim 1/P\) 迫使 \(Y(E_i)\) 距某个 \(y_\ell\) 至多 \(C e^{-c L/P}\)。若 \(J=0\) 则窗内无根。这里及以下把 \(\kappa_b\) 缩至使固定的 \(L^C\) 可由一半指数支付。由相同的差商公式，质量平方亦有同阶误差。

对第 \(\ell\) 簇取固定小邻域 \(|Y-y_\ell|<\epsilon\)，使各邻域分离且都落在 \(E<\rho_b\)。以 \(W_\ell=W/(y-y_\ell)^2\) 作 ZE27 的测试。在该邻域外用 \(W_\ell\le\epsilon^{-2}W\) 和 ZE28，内侧每一份贡献除以 \(e^{-s\rho_{\eta_\ell}}W_\ell(y_\ell)\) 均为 \(1+O(e^{-cL/P})\)。因为 \(s|E_i-\rho_{\eta_\ell}|\lesssim(L/P)e^{-cL/P}\)，这里允许减小指数常数。右边除以同一量为 \(N_m(\eta_\ell)+O(e^{-cL/P})\)，首先得到簇大小有共同上端。再由各 \(N_m\) 的有限候选性，充分晚时簇大小恰为该系数。固定任一 \(m\) 送 \(L\to\infty\)，得所有 \(N_m(\eta)\) 均为非负整数。特别 \(n=N_1\ge0\)。于是 ZE1 在 \(m=0\) 的每项均非负，可把避开 \(\mathcal S\) 的条件放宽成只避开 \(N_0\) 的支撑，取邻近的两道合格窗夹逼即可。这证明 ZE3。

若有极限质量小于 \(\gamma\)，取 \(N_0\) 中最小的一份，则在 ZE16 中只有 \(d=1\) 贡献给该质量，所以第 \(m=1\) 行也有它，与 C25 矛盾。反之若 \(\gamma<g\) 且 \(N_0\) 支撑没有 \(\gamma\)，局部有限性给 \(\gamma<b<g\) 以下空窗。C25 的最低纵非零根有 \(|p|\le E_i\le b\)，由 ZE3 又不可能。故 \(\gamma<g\) 时 \(N_m(\gamma)=n(\gamma)>0\) 对全部 \(m\) 成立。最后在质量 \(k\eta\) 处对 ZE1 的正因子和作有限 Möbius 反演即得 ZE2。这里没有对 \(k\eta=g\) 作整除断言。

## 6　谱底相等时的增长窗

以下设 \(\gamma=g\)。由 §5 在 \(g\) 以下没有极限根。此处要保留 \(g\) 本身的指数速率，不能在 ZE19 任取 \(b<g\) 后擅自令 \(b=g\)。

### 6.1　纵零最低点和一次余项

记 \(e(L)=\min\operatorname{supp}\sigma_L\)，空谱取无穷。由 §2，\(\liminf e(L)\ge g\)。取小的固定 \(\alpha>0\)，在 ZE8 令 \(s=\alpha L\)，有
\[
  |K_0(s;L)-K_0(s;2L)|\le C L e^{-s g}.
\]
若 \(e(L)<g-D\log L/L\) 且 \(D\) 充分大，则 \(K_0(s;2L)\ge\tfrac12e^{-s e(L)}\)。另一方面 \(K_0(s;2L)\le C L e^{-(s-1)e(2L)}\)。故
\[
 e(2L)\le e(L)+C_1\log L/L .
\]
\(C_1\) 与 \(D\) 无关。取 \(D>4C_1\) 且满足前一步，则在 \(2L\) 可继续迭代，总增量至多 \(3 C_1\log L/L\) 于充分大 \(L\)。这与 \(\liminf e(L)\ge g\) 矛盾。因此 \(e(L)\ge g-D\log L/L\)。取 \(L=K t\) 于 ZE7，\(K\) 为足够大的常数，得 \(|Q_0(t,0)|\le C(1+t)^C e^{-g t}\)。由 ZE19 后的反演和移线，
\[
 |Q^{(1)}(t,p)|\le C(1+t+P)^C e^{-t\rho_g},\qquad
 |Q_m(t,p)-Q^{(1)}(t,p)|\le C(1+t+P)^C e^{-t\rho_{2g}}
 \tag{ZE29}
\]
于 \(t/P\) 足够大成立。结合 ZE20、ZE26，取 \(s=\alpha_j L\) 得
\[
 0\le K_m(s;L)\le C L^C e^{-s\rho_g},\qquad
 K_m(s;L)=L F^{(1)}(s,p)+Q^{(1)}(s,p)
                              +O(L^C e^{-s\rho_g-cL/P}).
 \tag{ZE30}
\]
常数 \(\alpha_0,\alpha_1,P_0\) 可沿用 §4，必要时减小 \(\alpha_0\)。以下把允许的 \(\kappa\) 一次取足够小。

### 6.2　用另一个纵长消掉首分母修正

由 Z26，在 \(s/P\) 充分大时有
\[
                 F^{(1)}(s,p)\ \gtrsim\
              P\sqrt{P/s}\,e^{-s\rho_g}.
 \tag{ZE31}
\]
在 ZE6 只取 \(g^2\le a\le g^2+P/s\)，该处 \(\rho_{\sqrt a}\gtrsim P\)，且 \(s(\rho_{\sqrt a}-\rho_g)\lesssim1\)。由此可把 ZE30 误差控制在 \(L F^{(1)}(s,p)\) 的任意固定小倍数内。

若 \(|m|\ge2\)，取同号整数 \(m'\) 使 \(|m'|=\lfloor |m|/2\rfloor\)，并取 \(L'=L m'/m\in[L/3,L/2]\)。两行有**相同动量**。时间 \(s\) 在第二处也合格。由两行相减和 \(K_{m'}(s;L')\ge0\) 得
\[
                        K_m(s;L)\ge \tfrac13 L F^{(1)}(s,p).
 \tag{ZE32}
\]
\(m=0\) 时直接取 \(m'=0,\ L'=L/2\)。

### 6.3　最小非零整数

取 \(|m|=1,\ p=\pm2\pi/L,\ s=\alpha_0 L\)。用无符号积分界
\[
 \left|Q^{(1)}(s,p)-T(s)\right|
      \le \frac{p^2s}{2}\int_s^\infty |T(u)|\,du ,
        \qquad T(u)=Q^{(1)}(u,0).
 \tag{ZE33}
\]
证明令 \(J_1(z)=\sum_{k\ge0}(-1)^k(z/2)^{2k+1}/(k!(k+1)!)\)。对实 \(z\) 有 \(|J_1(z)|\le |z|/2\)，由
\(J_1(z)=(z/\pi)\int_{-1}^1(1-v^2)^{1/2}e^{izv}dv\) 直接展开可验。恒等式为
\[
 Q^{(1)}(s,p)-T(s)
     =-p s \int_s^\infty
         \frac{J_1(p\sqrt{u^2-s^2})}{\sqrt{u^2-s^2}}\,T(u)\,du .
\]
代入 \(T(u)=2u\int_u^\infty q(r)(r^2-u^2)^{-1/2}dr\)，指数可积性允许换序。对 \(A=\sqrt{r^2-s^2}\)，换 \(v=\sqrt{u^2-s^2}\)，内层
\(p\int_0^A J_1(pv)(A^2-v^2)^{-1/2}dv=(1-\cos(pA))/A\)，在每个固定 \(A\) 展级数并用奇次正弦积分即可。于是得到 ZE33。此处用 \(T\) 的模，不能只在原 Fourier 积分中对 \(q\) 粗取绝对值后忽略其可能的消项。

在 \(s\le u\le2s\) 对 \(L'=L/2,\ m'=0\) 用 ZE30 的第二式（ZE20 有六倍时间范围）。由 Z22 和 \(F^{(1)}(\cdot,0)\) 的正核，
\[
 \int_s^\infty |T(u)|\,du
  \le C\big[K_0(s;L')+L' F^{(1)}(s,0)\big]
                  +O(L^C e^{-g s-cL}).
\]
尾部 \(u\ge2s\) 用 ZE29。代回 ZE33 只付右侧的 \(O(1/L)\) 倍。又
\(F^{(1)}(s,p)\ge e^{-s p^2/(2g)} F^{(1)}(s,0)\)，所以
\[
 K_m(s;L)\ge (1-O(1/L))K_0(s;L')
     +\left(\tfrac12-O(1/L)\right)L F^{(1)}(s,0)
     -O(L^C e^{-gs-c L}).
\]
因 \(F^{(1)}(s,p)\le (1+O(p^2))F^{(1)}(s,0)\)，这就给出与 ZE32 同阶的下端。

### 6.4　由热和回到第一根

综合 ZE30–ZE33，所有行均有
\[
          \log K_m(s;L)=-s\rho_g(p)+O(\log L).
\]
这里 \(s\asymp L\)，但 \(\rho_g(p)\) 可以增长。为避免留出时间一时在指数中损失 \(O(P)\)，留出时间 \(1/P\)。由 §4.1 的多项式短时上端，对第一根 \(E_*\) 有
\[
 e^{-s E_*}\le K_m(s;L)\le C L^C e^{-(s-1/P)E_*}.
\]
因 \(\rho_g/P\lesssim1\)，得 \(|E_*-\rho_g|\lesssim\log L/L\)，乘 \(E_*+\rho_g\lesssim P\) 即得 ZE4。若 \(\gamma<g\)，直接在 \((\gamma,g)\) 内取合格窗使用 ZE3。

## 7　增长动量上的逐整数质量分布

ZE3 控制阈值以下每份副本。同一方法还能给阈值以上的逐整数计数极限。令
\[
 \Omega_m=\sum_{d\ge1}\frac{c_d(m)}{d^4}S_d\omega,\qquad
 S_d:a\longmapsto d^2a,\qquad z_a=P(\rho_{\sqrt a}(p)-|p|).
\]
由 [LA4](../physical-lightaudit112/README.md) 对全部旁观整数求和，\(\Omega_m\ge0\)。所有 \(m\) 可用 \(\sum d^{-3}S_d\omega\) 一起控制。定义两份 \(x\ge0\) 上的正测度
\[
 \begin{aligned}
 \xi_{m,L}&=(4\pi LP)^{-1}\sum_{i:m_i=m}\delta_{P(E_i-|p|)},\\
 \Theta_{m,p}(dx)&=\int\left[
       \frac{\rho_{\sqrt a}(p)}P\,\delta_{z_a}(dx)
        +\frac1{P^2}\mathbf1_{x\ge z_a}\,dx\right]d\Omega_m(a).
 \end{aligned}                                                     \tag{ZE34}
\]
对每个固定 \(R>0\)，存在 \(\kappa_R>0\)，使任意固定连续测试 \(f\) 支撑在 \([0,R]\) 时
\[
 \boxed{\qquad
 \sup_{P\log L\le\kappa_R L}
   \left|\int f\,d(\xi_{m,L}-\Theta_{m,p})\right|\longrightarrow0 .
 \qquad}                                                          \tag{ZE35}
\]
特别对任意 \(|p|\to\infty,\ P=o(L/\log L)\)，逐个纵整数有
\[
 \boxed{\quad
 \frac{1}{4\pi L|p|}\sum_{i:m_i=m}\delta_{E_i^2-p^2}
                     -\Omega_m\ \longrightarrow 0
 \quad\text{在每个连续紧支撑测试下} .\quad}                       \tag{ZE36}
\]
\(\Omega_m\) 可以随整除数据而变。这里无需对邻近的 \(m\) 作平均。相较于 [LA1、LA5](../physical-lightaudit112/README.md)，在上述增长窗内可以跟随每个整数并保住相对动量的固定质量窗。此结论合并了所有旁观整数。它不处理固定 \(L\) 再送 \(m\to\infty\)。

### 7.1　短一些的实时间仍可接到复角

需要 \(s=t/P\to\infty\)，且 \(1\le t\le\alpha L\)，其中 \(\alpha\) 足够小。此时有
\[
 e^{t|p|}|\widehat{\mathcal D}(m)|\le C L^C e^{-c\sqrt{tL}/P},
 \qquad e^{t|p|}|Q_m(t,p)|\le C(1+s)^C e^{-c s}.
 \tag{ZE37}
\]
第一式分两段。若 \(P^2 T_0\le\epsilon_0\)，则 \(t|p|\le\sqrt{\epsilon_0}\sqrt{tL}\)，选小固定 \(\epsilon_0\)，用 ZE7 即可。否则在 §4 取 \(\delta=a_0 T_0/P^2\)，固定 \(0<a_0\le\epsilon_0/64\)，则 \(\sqrt\delta\le T_0/8\)。ZE22 的最小复长实部至少 \(c\sqrt{a_0}\,t/P\to\infty\)。其余参数仍至多为 \(L\) 的固定幂，因为 \(T_0\ge1/L,\ P\le t\le L\)，垂线分母至多 \(1+a_0^{-1/2}P/\sqrt{T_0}\)。因此 ZE24 的前因子可统一为 \(C L^C\)，其指数常数不变。调和估计及移线给指数 \(-c L\sqrt\delta+L|p|\delta\)，取小 \(\alpha\) 可吸收后一项。

第二式只需 \(q_m(z)\) 在 \(\Re z\) 充分大时共同受 \(C(1+|z|)^C e^{-b\Re z}\) 控制，\(b>0\) 可用 §3.1 的初始常数。在 ZE19 前的轮廓上令 \(v=tb/\rho_b\asymp_b s\)，先乘 \(e^{t|p|}\) 的净费用为 \(e^{t|p|(1-|p|/\rho_b)}\le e^{bv/2}\)。若 \(|p|\ge1\)，把水平坐标写成 \(w/P\)，此时
\[
 R^2=v^2+(w/P)^2-2i (t/P)(p/\rho_b)w,\qquad
 \Re R\ge\max(v,c_b\sqrt{s|w|}),\qquad
 |R|\le C_b(s+|w|).
\]
\((t/|R|)\,dw/P\le C_b\,dw\)。取 \(3/4\) 的实部用来支付 \(v\)，其余 \(1/4\) 用来对 \(w\) 积分。这给 ZE37 第二式。若 \(|p|<1\)，直接用 §3.3 的普通移线上端，\(t\asymp s\)。

### 7.2　补回随长度增长的时间权

先证 \(\int e^{-x} d(\xi_{m,L}+\Theta_{m,p})\le C\) 一致。后者用 \(\rho_{\sqrt a}/P\lesssim1+\sqrt a\) 和 \(z_a\gtrsim\sqrt a\) 于 \(a\ge1\)，再用 L7。前者在 \(m=0\) 时由 ZE7。当 \(m\ne0\)，用 [K52](../physical-cone110/EXCESS.md) 伸到 \(PL\)，同序号满足
\[
        E_i(PL)\le |p|/P+P(E_i(L)-|p|)\le1+x_i.
\]
因此 \(\sum e^{-x_i}\le e K_m(1;PL)\lesssim LP\)，时间一的常数对所有 \(m\) 统一，见 ZE6–ZE7。

两份测度在时间 \(s\) 的 Laplace 变换之差正好是
\(e^{t|p|}(Q_m+\widehat{\mathcal D}(m))/(4\pi LP)\)，\(t=sP\)。取正整数 \(s_0=\lfloor\epsilon\log L\rfloor\)。给定固定 \(C_R>1\)，由 ZE37 在
\(s_0\le s\le C_R s_0\) 上有
\[
           \left|\int e^{-s x}d(\xi_{m,L}-\Theta_{m,p})\right|
                                      \le C/L.
 \tag{ZE38}
\]
先固定 \(\epsilon\)，再取 \(\kappa_R>0\) 足够小，保证 \(t/L\le C_R\epsilon\kappa_R\le\alpha\) 和
\(\sqrt{tL}/P=\sqrt{sL/P}\ge\sqrt{\epsilon/(2\kappa_R)}\log L\)，抵付 ZE37 第一式的全部固定幂。

令 \(y=e^{-x}\)。用 Z42 在 \(y_*=e^{-R}\) 的版本取
\[
 T_s(y)=\sum_{j=0}^{\lceil4s/y_*\rceil}{s+j-2\choose j}(1-y)^j .
\]
则 \(0\le y^sT_s\le y\)，且 \(y^sT_s/y\to1\) 在 \(y\ge y_*\) 一致。末式由负二项分布方差 \((s-1)(1-y)/y^2\) 和均值上端 \(s/y_*\) 即得。次数与系数范数对数均为 \(O_R(s)\)。选 \(C_R\) 覆盖相应次数且多留两倍 \(s\) 的余量，再取小 \(\epsilon\) 使 \(\|T_{s_0}\|_1\le L^{1/2}\)，随后选 \(\kappa_R\)。用一个固定多项式在 \([0,1]\) 一致逼近 \(f(-\log y)/y\)，在零处取值零。乘上 \(y^{s_0}T_{s_0}\) 后，ZE38 的误差为 \(O_f(L^{-1/2})\) 对每个已固定的逼近多项式成立。逼近误差由统一的时间一上端支付。先送 \(L\to\infty\)，再让多项式逼近误差趋零，即得 ZE35。

最后 \(E^2-p^2=2|p|x/P+x^2/P^2\to2x\) 在固定正紧窗及零端一致。若原质量测试支撑固定，\(|p|\ge1\) 时 \(2|p|/P\ge1\)，故只需固定的 \(x\) 窗。ZE34 中的连续段在该窗内贡献 \(O(P^{-2})\)，阈值质量有 \(z_a\to a/2,\ \rho_{\sqrt a}/P\to1\)，可用共同控制测度。再乘 \(P/|p|\to1\) 得 ZE36。端点若有原子，不能由此把任意闭窗计数写成渐近等号。

## 8　由一次余项直接读出整数，并把回绕写成换基不变量

### 8.1　一个实轴检验

对 \(0<b<g\) 及 ZE17 的 \(f_\eta\)，用
\[
 q^{[\eta]}(r)=\sum_{k\ge1}\frac{f_\eta(kr)}k,\qquad
 q(r)=\sum_{\eta<b}n(\eta)q^{[\eta]}(r)+O_b((1+r)^C e^{-br})
                              \qquad (r\to\infty).
 \tag{ZE39}
\]
第二式来自 \(T=\sum_{k\ge1}B_1(k t)/k^2\)、ZE16 和 ZE18。确实 \(f_\eta(kr)=f_{k\eta}(r)/k\)，故 \(q^{[\eta]}\) 的首分母零动量变换正是 \(\sum_{k\ge1}e^{-k\eta t}/k^2\)。扣去 \(\eta<b\) 的有限和后，对剩余变换用 ZE13，再按 ZE18 反演即可。若 \(\gamma<g\)，取 \(\gamma<b<\min(2\gamma,g)\) 使最低质量与右侧其余支撑隔开，得
\[
 \boxed{\qquad
       \lim_{r\to\infty}
        \sqrt{\frac{2\pi r}{\gamma}}\,e^{\gamma r}
         [\lambda_G(r,Y,Z)-\ell r]=n(\gamma)\in\mathbb Z_{>0}.
       \qquad}                                                    \tag{ZE40}
\]
这里在 \(f_\gamma\) 用 \(v=w/\sqrt r\)，乘 \(e^{\gamma r}\) 后指数为 \(-w^2/(\rho_\gamma(w/\sqrt r)+\gamma)\)，可用 \(e^{-c\min(w^2,|w|)}\) 支配。若 \(\gamma=g\)，则 ZE29 前的证明给 \(|q(r)|\le C(1+r)^C e^{-gr}\)。故
\[
 \gamma<g\quad\Longleftrightarrow\quad
     \limsup_{r\to\infty} r^{-1}\log |q(r)|>-g ,
\]
其中 \(\log0=-\infty\)。特别地，若另知存在无界列上 \(q(r)\le0\)，则只剩 \(\gamma=g\) 一种可能。该判据用同一张表同一旁观对的一次余项。

### 8.2　完整整数格的对照

仍以 \(T=(t,L\alpha),X=(0,L)\) 表示两个周期列。对实角和任意 \(\eta>0\)，绝对收敛的整格和满足
\[
 \begin{aligned}
 \mathcal L_\eta
 &=\frac12\sum_{(j,k)\in\mathbb Z^2\setminus\{(0,0)\}}
                 \frac{tL}{|jT+kX|} f_\eta(|jT+kX|)\\
 &=t q^{[\eta]}(L)+
   \sum_{j\ge1}\frac1j\sum_{h\in\mathbb Z}
         e^{-jt\rho_\eta(2\pi h/L)}e^{2\pi i jh\alpha}.
 \end{aligned}                                                     \tag{ZE41}
\]
第一式显式保留整数换基与旋转。第二式在 \(j=0\) 先合并正负 \(k\)，再将 \(j>0\) 的所有 \(k\) 在角变量上展平。模 \(j\) 的全部剩余类给 \(j\mathbf1_{j\mid m}\)，ZE17 及 \(f_\eta(jR)=f_{j\eta}(R)/j\) 给第 \(m\) 行的 \(j^{-1}e^{-t\rho_{j\eta}(p)}\)。这说明 ZE1 的每份分数来自完整回绕，保留 \(j=1\) 会丢掉它。

固定 \(0<b<g\)，存在 \(K_b\ge1\)，使 \(L\ge K_b t,\ t\ge1\) 时对全部实角有
\[
 G^\alpha(t;L)-R_G(tLYZ)-c_G-B(tL)^2-\ell tL
         -\sum_{\eta<b}n(\eta)\mathcal L_\eta
             =O_b(L^2 e^{-bt}).
 \tag{ZE42}
\]
确实沿无向原始列重组 ZE41，其对每列的贡献是 \(A q^{[\eta]}(r)/r\)。取 \(b<b'<g\) 且 \((b,b')\) 不含任何 \(n\) 的支撑。若 \(n(b)>0\)，ZE39 的余项此时还含 \(n(b)q^{[b]}(r)=O_b(r^{-1/2}e^{-br})\)。其余余项由 \(b'\) 处的 ZE39 控制。故合计上端 \(C_b e^{-br}\)。另有 \(D_2(r)\lesssim e^{-gr}\)。实格间距至少 \(t\)，在半径 \((k+1)t\) 内至多有 \(C(k+1)^2\) 个列，且各列 \(A/r\le L\)。对这些列求和，再选 \(K_b\) 使 ZE7 前的实角余项 \(e^{-c\sqrt{tL}}\le e^{-bt}\) 即得 ZE42。

若仅有有限多个 \(\eta\) 和正整数 \(n(\eta)\)，而把 ZE41 整和当成一张独立的正整数热谱，则这种设想本身不成立。取最小质量 \(\eta_0\)，选素数 \(k>n(\eta_0)\) 且 \(k\eta_0\) 大于这份有限表的所有质量。在 \(m=k\) 行的质量 \(k\eta_0\)，ZE41 中只有 \(j=k\) 的贡献，重数恰为 \(n(\eta_0)/k\)。它是严格介于零和一之间的分数。ZE42 的误差只在低于 \(g\) 的固定指数精度上受控，故不能用此反向样本排除整个物理分支，也不能假设扣去整份 \(\mathcal L_\eta\) 后的其余谱仍为正整数。

### 8.3　用一对旁观长度的计数约束相邻形状

在同一张 \(G\) 上用撇号表示另一对 \(Y',Z'\) 的量。令
\[
 R=\max(Y'/Y,Y/Y')\,\max(Z'/Z,Z/Z'),\qquad
 M(b)=\sum_{\eta\le b}n(\eta)\quad(0<b<g).
\]
由 [K7](../physical-cone110/README.md) 及 C25，
\(R^{-1}\gamma\le\gamma'\le R\gamma\)。同一份 K7 对 [#108 (10)](../../2026-12-14/physical-cusp108/README.md) 的全部非零标记求和，先令纵长趋于无穷给
\(D_2(Rt)\le D'_2(t)\le D_2(t/R)\)，这里 \(D'_2\) 表示另一形状的函数。L7 的正核直接给 \(\lim t^{-1}\log D_2(t)=-g\)，所以 \(R^{-1}g\le g'\le Rg\)。

当 \(0<b<g,\ Rb<g'\) 时还有 \(M(b)\le M'(Rb)\)。在 \(m=1\) 行先按 ZE3 取低于或等于 \(b\) 的各极限质量份数，在每个充分大但有限的 \(L\) 用 K7 逐份配到另一对旁观边，终端能量至多 \(R b+o(1)\)。以略大的合格窗作 ZE3，再向下收紧得到闭窗结论。这个比较只在两张已知低窗都有整数极限的地方使用。

例如若 \(\gamma'<g'\) 且 \(R\gamma'<g\)，由交换两端和 ZE2，必有
\[
              \operatorname{lcm}\{k\ge1:k\gamma'<g'\}
                    \ \le\ n'(\gamma')\ \le\ M(R\gamma').
\]
于是即使最低簇在两形状间发生分裂，基准形状的一份有限计数也可以否定相邻形状上过大的 \(g'/\gamma'\)。若基准形状在 \([\gamma,g)\) 只有一份最低质量，取 \(R^2\gamma<g\) 即能断定 \(g'\le2\gamma'\)。

## 9　衔接、失效条件和反向核对

* **正向衔接。** ZE1–ZE3 适用于任意一张满足开头条件且 \(\omega\ne0\) 的表。若 \(n(\gamma)>0\)，取最小的 \(k\) 使 \(k\nmid n(\gamma)\)，则 \(g\le k\gamma\)。例如在同一张表上若能另证 \(g>2\gamma\) 且最低簇重数为奇数，即可排除这张表。固定 \(\gamma<g\) 后，ZE3 还给固定质量窗中每个可见簇在 \(P=o(L/\log L)\) 的重数和指数收敛。ZE4 无需预先判定两下端是否相等。
* **怀疑派核查。** ZE5 的余角通常不为零。ZE23 的虚位移恰为 \(\lambda U\)，它与时间同时变换。ZE24 需要 C28 及 Z22，单凭 \(E_i\ge|p_i|\) 无法保住 \(L/d\) 的指数。ZE8 用的是同一张表的纵整数零，ZE32 使用同一动量的两个纵长。ZE3 的谱窗只在聚点上变化。没有把某个原物理层的标记投影当成可任意连续转动的有限原格，也没有以 \(\gamma\) 或 \(g\) 代替指定相中的物理质量下端。
* **反向核对。** 只检验低质量算术，取 \(\gamma=1,\ g=7/2,\ n(1)=6\)，其余 \(n\) 为零。各行质量一有六份，质量二仅在偶行有三份，质量三仅在三倍行有两份。所有 ZE1–ZE2 整除条件成立。改成 \(n(1)=5\) 后，偶行在质量二得到 \(5/2\)，立刻失败。若改成 \(g=2,\ n(1)=1\)，当前论证不测试质量二。Z41 允许紧贴 \(g^2\) 的密度为 \(c(a-g^2)^{-1/2}\)，无法把严格不等式 \(k\eta<g\) 改为非严格。这些例子只保留所述局部条件，没有构造满足四轴换基的 Wilson 表。
* **尚缺的排除步骤。** 若无严格初值，用 [Z26 前的归约](../physical-zero116/README.md) 可保证本页所需的 \(\omega\ne0\)。ZE1 的整除只覆盖低于 \(g\) 的有限倍数。尚未得出某个应为非整数的必现重数，也未排除 \(\gamma=g\) 或最低重数有足够多因子的分支。未证明原运行的费用、压强或原相接口。

## 10　复算入口

在项目根运行

~~~sh
python3 -I -B math_tools/handoffs/2026-12-15/physical-zedge116/check.py
~~~

脚本只用 Python 标准库和内置样本，另读本页及核对相对链接，不写文件。本版通过 69,373 项有限检查，包括整数回绕反演、实角与虚角余缝、调和屏障、正多项式、Abel 与 Fourier 核、增长窗归一和整数格和。最大归一化浮点误差约 \(4.44\times10^{-15}\)。有限测试不验证无限极限、全纯延拓、真实 Wilson 能级或原相的物理下端。
