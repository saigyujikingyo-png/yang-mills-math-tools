# 第 133 轮　短圆的相邻奇次幂与同层长盒的动量计数

保留 [S1](../physical-spectra116/RECORDS.md)、[#107 (3)–(6)](../../2026-12-14/physical-mark107/README.md)、[Z1 所用的实表输入](../physical-zero116/README.md)及[指定相接口](../../2026-12-14/physical-roofaudit100/BRIDGE.md)。在同一普通四维基本表示 \(SU(2)\) Wilson 历史上，完整保留 Gauss 空间、整数重数、联合平移、真实有理缝、逐轴压强单调和共同四体积减法。每个有限物理前缀先布置所需时长、格步、形状、缝和精度，按原提取加细、扩外盒，最后才在得到的实表上放开层号及移动长度。下文给出必要条件。没有验证四维原场的 S1 或严格初值。未改动 VerifiedCore-P0、七件快照、Entropy114、Scale114。

**三个读数。** 在 [P1b 和 W1–W9](../../../../research/analysis-collapse-2026-12-15/WINDOWS.md) 的高热秩、小首根偏差分支上，进一步反设无严格初值。

* 一张普通短圆对径表，分别取相邻两个奇次幂，归一成概率律。两律的亲和度亏量乘热秩，在下述长层段内收敛到 \(A_G(S)>0\)。两张形状 \((4,8,32),(8,8,32)\) 的读数按 \(1,-1/4\) 组合仍有严格正下端。对同一条振幅曲线，任取两个相隔固定或增长的奇时长，归一化割线的方向一致，见 §3。
* 同一层把增长中的时长 \(L\) 当成空间。每个固定离零正能量窗内按纵向整数模 \(d\) 计数，除以 \(L^2\)，极限由短圆形状函数的三阶差唯一确定。在每个固定倍频窗 \((b/2,b]\) 上，每个余类都取得总极限的 \(0.90/d\) 至 \(1.13/d\)。对每个素数 \(p\)，零类比任何非零类多出的谱从同一谱底的 \(p\) 倍起出现，见 §4。层号与 \(L\) 同时增长。
* 允许提高读数精度时，任意 \(q\to\infty,\ q=o(\log X)\) 的一个相邻奇次对已给 P1b 的等价检验，见 §1。§5 的有界截断只须振幅误差 \(o(X^{-1/2})\) 即可保留形状检验。用同一精度也能传递 §1 的等价检验，不要求误差再乘 \(q\) 后趋零。

## 1　有限表上的一个次对数检验

设 \(B\) 为对径联合律的**逐点**平方根，\(\|B\|_{\rm HS}=1\)，令 \(p_i\) 为 \(BB^*\) 的正本征值，\(X=1/\sum p_i^2\)，并置
\[
 y_i=Xp_i,\quad \ell_i=\log y_i,\quad c=\max\ell_i\ge0,\qquad
 F(t)=\sum_i y_i^t,\quad M_t=F(t)/X,\quad
 V=\sum_i y_i(y_i-1)^2 .
\]
于是 \(F(1)=F(2)=X\)。对奇数 \(q\ge1\) 定义
\[
 A_q=\frac{(BB^*)^{(q-1)/2}B}{\|(BB^*)^{(q-1)/2}B\|_{\rm HS}},
 \qquad P_q=A_q^{\circ 2},\qquad
 D_q=X\|A_{q+2}-A_q\|_{\rm HS}^2=2X(1-\operatorname{Aff}(P_q,P_{q+2})).
\]
逐点非负保证亲和度等式。满幅表的 \(P_q\) 是同空间 \(q\) 倍时长的普通对径联合律。以下有限表计算对粗表也成立，粗表无需满足真半群。

**次对数速率。** 对 \(V\le C\)，当 \(X\to\infty,\ q\to\infty,\ q=o(\log X)\) 时一致有
\[
 \boxed{\qquad
 \frac{\log(1+D_q)}q=c+O_C\!\left(\frac{\log q}q\right).
 \qquad}                                                        \tag{S133.1}
\]
确实 \(e^c(e^c-1)^2\le V\)，而 \(M_t=\mathbb E_p y^{t-1}\)，\(\mathbb E_p y=1\)。在 1 作二阶估计得 \(0\le F(t)-X\le C t^2 e^{tc}\) 对整数 \(t\ge2\) 成立。记
\[
 D_q^0=F(q+2)-2F(q+1)+F(q)=\sum_i y_i^q(y_i-1)^2 .
\]
由同一奇异基，精确地有
\[
 D_q=\frac{X}{\sqrt{F(q)F(q+2)}}
       [D_q^0-(\sqrt{F(q+2)}-\sqrt{F(q)})^2],
 \qquad e^{qc}(e^c-1)^2\le D_q^0\le e^{(q-1)c}V .                 \tag{S133.2}
\]
所以 \(D_q-D_q^0=O_C(q^4 e^{2(q+2)c}/X)=o(1)\)。若 \(c\ge1/q\)，下端至少 \(e^{qc}/q^2\)，加一后足以取对数。若 \(c<1/q\)，零下端已足够。

据此 S1 下，在任意有界间隔的固定层集上取 \(q(X)\) 为不小于 \(\sqrt{\log(2+X)}\) 的最小奇数。沿该层集所有 \(X\to\infty\) 的层要求 S133.1 左边有统一严格正下端，等价于**全尾不存在** \(X\to\infty,\ c\to0\) 的列。必要性用 S133.1，充分性用 W6 的任意长前向坏段必命中层集。无高秩列时条件空真。此处乘了 \(X\) 再看对数速率，未以固定正阈值区分趋零的原概率距离。S133.1 本身不用无严格初值的反设。

## 2　固定形状的二阶质量如何留在增长中的时间窗内

用 \(u_n=2^nu_0\) 作单位。对 \(S=(x,Y,Z)>0\)，沿用
\[
 \begin{split}
 a_n(S)&=u_n^4\operatorname{vol}(S)P(\infty,u_nS),\qquad
 \lambda_i=a_n(S)-w_i,\quad 0=w_1\le w_2\le\cdots,\\
 Z_n(t;S)&=\sum_i e^{t\lambda_i}=e^{ta_n(S)}K_n(t;S),\qquad
 X_n(S)=K_n(1;S)^2/K_n(2;S),\quad c_n(S)=\log[K_n(1;S)/K_n(2;S)] .
 \end{split}
\]
无空间参数时取 \(S_*=(4,8,32)\)，记 \(J_n=\tfrac12\log[K_n(1)K_n(32)]-\log K_n(33/2)\)，\(h_n=K_n(1)[K_n(1)/K_n(32)]^{1/31}\)，\(b_n=a_n(1,1,1)\)。全尾 S1 即 \(\sup_n V_n<\infty\)，等价于 \(\sup_n X_nJ_n<\infty\)。按 #107 (3) 及 W5 在固定正紧窗上
\[
 \begin{split}
 Z_n(t;S)=h_n+O(1),\qquad X_n(S)=h_n+O(1),\qquad
 \sum_i\lambda_i^2 e^{t\lambda_i}=O(1),\\
 \ell_i=\lambda_i+\log[Z_n(1;S)/Z_n(2;S)]
       =\lambda_i+O(h_n^{-1}),\qquad c_n(S)=a_n(S)+O(h_n^{-1}).
 \end{split}                                                     \tag{S133.3}
\]
还用 \(Z_n'(1;S)=O(1)\)，由邻域凸性即得。高秩处 \(V_n(S)=O(1)\)。[第 108 轮 P1](../../2026-12-14/physical-windcheck108/PRESSURE.md) 在无严格初值下给 \(\liminf X_n b_n^2>0\)，压强单调及固定层移给每个正紧空间窗 \(a_n(S)\gtrsim h_n^{-1/2}\)。

若有 \(X_n\to\infty,\ c_n\to0\) 的列，设
\[
 \epsilon_n=c_n+1/X_n,\qquad R_n=\left\lfloor
                 \frac{\log(1/\epsilon_n)}{2\log16}\right\rfloor,\qquad
 m=n+j,\quad R_n/2\le j\le R_n .                                  \tag{S133.4}
\]
以下从每段任取一层 \(m\)。对每个固定整数 \(d\)，有 \(b_{m+d}=O_d(\sqrt{\epsilon_n})\)，且 \(h_m=X_n+O(1+R_n)\)。这是 W6 的直接估计，对每个固定 \(S\) 有 \(2^{j+d}S\ge S_*\) 逐坐标成立时，\(a_{m+d}(S)\le16^{j+d}\operatorname{vol}(S)a_n(S_*)/\operatorname{vol}(S_*)\)。因此可以沿进一步子列同时提取 [Z1–Z3](../physical-zero116/README.md) 所需的聚点、全部固定层移与有理缝。写
\[
 G=\lim_m (Z_m-h_m),\qquad
 A(S)=A_G(S)=\lim_{t\to\infty}G(t;S)/t^2,\quad
 B_G(Y,Z)=\lim_{x\to\infty} A(x,Y,Z)/x^2,\quad
 C_G(x)=\lim_{z\to\infty}B_G(x,z)/z^2 .
\]
\(A\) 中的零点二阶质量为 \(2A\)，在原未归零指数上读。下文也适用于直接满足 Z1 且 \(h_m\to\infty\) 的列。

### 2.1　首指数窗的局部化

使用 [第 115 轮 §1 的 P1](../physical-pressure115/README.md) 在上述局部列的版本
\[
 \lim_{M\to\infty}\limsup_m
 \left|\tfrac12\sum_{|\lambda_i|\le M a_m(S)}\lambda_i^2-A(S)\right|=0 .
                                                                    \tag{S133.5}
\]
这里核对该页开头的全尾小压强能否放宽。固定 \(S\)，以 \(a_*=a_m(S)\to0\) 为共同窗单位，对坐标逐个放大有理倍率的 \(S'\) 有 \(a_m(S')\lesssim_{S'} a_*\)。按该页 §1.2 对 \(S'\) 和正整数 \(M\) 同抽，记 \(A_*\) 为先取层限再放开 \(M\) 后窗内的一半二阶和，\(D=A-A_*\)。固定形状的二阶测度收敛给 \(0\le A_*\le A\)。[N3–N9](../physical-noatom111/README.md) 的展开在 \(s/a_*\) 处取限，再令 \(s\downarrow0\)，给 \(A_*\) 逐轴凸及 \(A_*(x,y,z)\ge k^{-2}A_*(kx,y,z)\) 对正整数 \(k\) 成立。所用终端缝在固定截面，由 #107 的非零标记下端支付。[有序根 R2](../../2026-12-12/physical-thermal85/ROOTS.md) 以 \(S_1\) 为左端，所有修正都是 \(O(a_*)\)。故当 \(x>S_1,\ r>1\) 有理时，
\[
 D(x,y,z)\le R^2 D(rx,y,z),\qquad R=(rx-S_1)/(x-S_1).
\]
确实在 \(M a_*<|\lambda_i|\le\eta\) 上像窗下端为 \((M/R-O(1))a_*\)，上端可用 \(2R\eta\)，先取层限，再缩外端、放开内端。

对三坐标都在内部的点，先放大 \(y,z\) 为 \(ky,kz\)，用上式及 \(D\le A\)，除以 \(k^4\) 送 \(k\to\infty\)。[W17–W20](../../2026-12-14/physical-winding108/SIX.md) 给
\(A_*\ge y^2z^2[C_G(x)-R^2C_G(rx)]\)，送 \(r\to\infty\) 得 \(A_*\ge y^2z^2 C_G(x)\) 及置换式。只放大 \(y\) 时，用刚证下端及 [P5](../physical-pressure115/README.md) 得
\[
 \limsup_{k\to\infty}D(x,ky,z)/(ky)^2
 \le R^2[B_G(rx,z)-(rx)^2 C_G(z)]\longrightarrow0 .
\]
故 \(A_*\ge y^2B_G(x,z)\) 及置换式。再用 P5 第一项，
\(D(x,y,z)\le R^2[A(rx,y,z)-(rx)^2 B_G(y,z)]\to0\)。
边界由逐轴凸性补回，反例对角抽列即给 S133.5。P5 和 W17–W20 都只在 Z1 的聚点及固定层移上使用，局部依赖见 [R19](../physical-pos116/README.md)、[Z1 后 §1](../physical-zero116/README.md) 及 [子列绕数 §3](../../2026-12-14/physical-windcheck108/PRESSURE.md)。同一论证允许起点在紧窗内收敛，P5 前后的连续性证明也照用。未使用全尾 \(b_n\to0\) 的结论。

### 2.2　同时增长的时长

令 \(L=L_m\to\infty\)，只要 \(La_m(S)\to0\)。于是 \(L^2=o(h_m)\)。有
\[
 \boxed{\quad
 Z_m''(L;S)\to 2A(S),\quad F''(L)\to 2A(S),\qquad
 \frac{Z_m(L;S)-h_m}{L^2},\quad
 \frac{F(L)-X_m(S)}{L^2},\quad
 \frac{X_m(S)-K_m(L;S)^2/K_m(2L;S)}{2L^2}
          \ \longrightarrow\ A(S).
 \quad}                                                          \tag{S133.6}
\]
对 \(Z''\)，在 S133.5 的固定 \(M\) 窗内 \(e^{L\lambda_i}=1+o(1)\)。窗外到 \(|\lambda_i|\le\eta\) 的二阶和，先送层限、再缩 \(\eta\)、放开 \(M\)，由固定窄窗上端及 S133.5 消失。更远的负端用 \(e^{-(L-1)\eta}\) 支付。对 \(1\le t\le2L\)，由 S133.3 有 \(Z''(t)=O(1)\)，故 \(Z'(t)=O(t)\)，\(Z(t)=h_m+O(1+t^2)\)。由 \(F(t)=Z_m(t;S)\exp(t\log[Z_m(1;S)/Z_m(2;S)])\)，同得 \(F''(t)=Z''(t)+o(1)\)。二次积分给中间两式，最后用 \(Z(L)^2/Z(2L)\) 展开。所有结论都允许在紧窗内令 \(S_m\to S\)，满足 \(L a_m(S_m)\to0\) 即可。

例如在 S133.4 取 \(L\asymp\epsilon_n^{-1/4}\) 即适用每个固定形状。只用当层标准短圆时可取
\[
 L_m=2\left\lceil(c_m+1/X_m)^{-1/2}\right\rceil+1.                \tag{S133.7}
\]
对所有逐坐标不小于 \(S_*\) 的固定形状同时适用，由压强单调得 \(a_m(S)\le [\operatorname{vol}(S)/\operatorname{vol}(S_*)]a_m(S_*)\)。这两个选法都无需预设 \(c_m\log X_m\to0\)。

## 3　相邻两步及两种形状

对同一空间和同一个 \(B\)，用两奇数 \(1\le q<r\) 置
\[
 U_{q,r}=\frac{\sqrt X}{r-q}(A_r-A_q).
\]
对第二对 \(q'<r'\) 同样定义。只要 \(r,r'\to\infty\) 且 \(\max(r,r')a_m(S)\to0\)，便有
\[
 \boxed{\quad
 \langle U_{q,r},U_{q',r'}\rangle_{\rm HS}\to A(S)/2,\qquad
 \|U_{q,r}-U_{q',r'}\|_{\rm HS}\to0 .
 \quad}                                                          \tag{S133.8}
\]
每层所有方向比较都在同一端点空间，不跨层配谱向量。特别当 \(q\to\infty,\ qa_m(S)\to0\) 时，
\[
 \boxed{\qquad D_q/2=X(1-\operatorname{Aff}(P_q,P_{q+2}))
          \longrightarrow A_G(S).\qquad}                          \tag{S133.9}
\]
这里无需 \(q=o(\log X)\)。

**证明。** 在同一奇异基中以分量 \(e^{t\ell_i/2}/\sqrt{F(t)}\) 作实参数插值 \(A_t\)，只在奇整数处认作概率振幅。设 \(H=\log F,\ v=(t+s)/2\)，直接求导得
\[
 X\langle A'_t,A'_s\rangle_{\rm HS}
 =\frac{XF(v)}{4\sqrt{F(t)F(s)}}
  [H''(v)+(H'(v)-H'(t))(H'(v)-H'(s))].
\]
由 §2.2，当 \(1\le t,s\le L=\max(r,r')\)，有 \(F(t)/X=1+o(1)\)，\(F'(t)=O(L)\)，\(F''(t)=O(1)\)，\(L^2=o(X)\)。所以右边一致有界，且 \(v\to\infty\) 时趋于 \(A/2\)。在各自区间作归一平均，\(v\) 落入任何固定有界区间的比例趋零。这也允许 \(r-q=2\) 或 \(q=1\)。原格上只需奇整数处的四个交叉迹，插值与求导均可在谱表上进行。

### 3.1　两个盒子消去平方体积项

固定 \(Y,Z\)，简记 \(A(x)=A_G(x,Y,Z)\)。由 [L7](../physical-light112/MEASURE.md) 及 [Z26 之后的非零性](../physical-zero116/README.md)，
\[
 \begin{split}
 A(x)&=x^2B_G(Y,Z)+d_G(x),\\
 d_G(x)&=2\int d\omega(a)\int_{\mathbb R}
       (\sqrt{p^2+a}+1/x)e^{-x\sqrt{p^2+a}}\,dp
       =\int_0^\infty e^{-xE} f_\omega(E)\,dE,\\
 f_\nu(E)&=4\int_{a<E^2}\frac{2E^2-a}{\sqrt{E^2-a}}\,d\nu(a),\qquad
 \int_0^b f_\nu(E)\,dE=4b\int\sqrt{(b^2-a)_+}\,d\nu(a).
 \end{split}                                                     \tag{S133.10}
\]
第二式对 \(p\ge0\) 换成 \(E=\sqrt{p^2+a}\)，其中 \(e^{-xE}/x=\int_E^\infty e^{-xu}du\)。末式可先对每个质量平方 \(a\) 求原函数。积分密度按几乎处处理解。这里 \(\omega=\sum_h\omega_h\ne0\)，\(g=\inf\sqrt{\operatorname{supp}\omega}>0\)。非零性用无严格初值、[子列绕数 §3](../../2026-12-14/physical-windcheck108/PRESSURE.md) 和 [Z26](../physical-zero116/README.md) 所引的标记配对。仅凭正热谱不保证它。

因此每个固定 \(d>1\) 有
\[
 A(x)-d^{-2}A(dx)=d_G(x)-d^{-2}d_G(dx)>0 .                       \tag{S133.11}
\]
对全部可能的 Z1 聚点这是统一正下端。确实这些聚点连同固定层移在紧盒拓扑下形成紧族，任意收敛列作对角逼近仍满足各固定移位的小压强。由 W20 和 P5 的连续性，\(A,B_G\) 连续，\(d_G(x)>0\) 可取统一下端。下文还用到存在 \(R\ge1,\eta>0\) 与聚点无关，使 \(\omega([0,R^2])\ge\eta\)。在 \(d_G(x)\) 第一积分中，\(a>R^2\) 的贡献至多 \(e^{-xR/2}d_G(x/2)\)，而 \(a\le R^2\) 上的积分核一致有界。先取足够大的 \(R\) 即得。

例如把 S133.7 同一个奇数记作 \(q\)，令
\[
 \mathcal D_m=\tfrac12 D_q(4,8,32)-\tfrac18 D_q(8,8,32).
\]
若坏列存在且无严格初值，S133.4 的**整段内部**必有 \(\liminf_n\min_{R_n/2\le j\le R_n}\mathcal D_{n+j}>0\)。否则选反例层和共同聚点，违背 S133.9–11。只要沿一个有界间隔的固定层集，在所有高秩小 \(c_m\) 列上有 \(\limsup\mathcal D_m\le0\)，即排除这一分支。任何模型若把近零二阶质量全压成同一个常数乘 \((xYZ)^2\)，即使另添有限个隔零的正能级，也违反此项。有限固定正能量不能贡献 S133.6 的二阶极限。

## 4　同一层、同一增长长度上的标记计数

固定 \(Y,Z>0\)。以下取 \(L=L_m\to\infty\) 使某个固定 \(x_0>0\) 满足 \(La_m(x_0,Y,Z)\to0\)。例如 \((Y,Z)=(8,32)\) 时可以直接取 S133.7 和 \(x_0=4\)。对所有固定 \(x\ge x_0\) 同时有 §2.2 的条件。现在读空间 \((L,Y,Z)\)，定义
\[
 v_i=w_i(L,Y,Z)-a_m(L,Y,Z),\qquad M_i\in\mathbb Z
       \text{ 为这根的纵向整数标记}.
\]
由压强单调，\(0\le a_m(L,Y,Z)\le (L/x_0)a_m(x_0,Y,Z)=o(1)\)。令 \(d\ge1,\ k\bmod d\) 固定，\(c_l(k)=\sum_{1\le r\le l,(r,l)=1}e^{2\pi i r k/l}\) 为 Ramanujan 和。以下 \(d\) 与 §3.1 中可取任意实数的形状倍率有别。

**计数极限。** 对 \(0<a<b<\infty\)，
\[
 \boxed{\quad
 \frac{\#\{i:a<w_i(L,Y,Z)\le b,\ M_i\equiv k\pmod d\}}{L^2}
     \longrightarrow\int_a^b f_{k,d}(E)\,dE,\qquad
 f_{k,d}(E)=\frac1d\sum_{l\mid d} c_l(k)l^{-3}f_\omega(E/l).
 \quad}                                                          \tag{S133.12}
\]
\(k\ne0\) 时还允许左端为零并包括端点。总计数对应 \(d=1\)。包括零类在内，对任何 \(x>x_0\) 有有限正测度的弱收敛
\[
 L^{-2}\sum_{M_i\equiv k\ (d)} v_i^2e^{-xv_i}\delta_{v_i}
 \ \Rightarrow\ 2B_G(Y,Z)\mathbf1_{k=0}\delta_0
                 + E^2 e^{-xE} f_{k,d}(E)\,dE .                   \tag{S133.13}
\]
这里保留了未归零指数的平方。零类没有把该式直接换成 \(w_i^2\)，因为原有 \(h_m\) 份近零热权。

**有理缝的证明。** 对约分后的 \(r/l\)，[真实换轴 (1)](../../2026-12-13/physical-shear86/SEAM.md) 给
\[
 \sum_i e^{-xv_i} e^{2\pi i r M_i/l}
 =Z_m^{\bar r/l}(L/l;lx,Y,Z)
 =Z_m(L/l;lx,Y,Z)+O_{l,x,Y,Z}(e^{-c_* L/l}).
\]
\(\bar r\) 为模逆，\(l=1\) 时取普通迹。末缝留在**固定**空间 \((lx,Y,Z)\)。该处非零标记有统一 \(w_i\ge c>0\)，由 [#107 §7 的相位倍乘](../../2026-12-14/physical-mark107/README.md) 及 (3) 得到，\(a_m(lx,Y,Z)\to0\)，留时间一支付其热和即得误差。未给移动盒的标记直接假设能量下端。减去 \(h_m\)，除以 \(L^2\)，由 S133.6 得 \(l^{-2}A(lx)\)。模 \(d\) 作 Fourier 反演便有
\[
 \frac{\sum_{M_i\equiv k\ (d)}e^{-xv_i}-h_m\mathbf1_{k=0}}{L^2}
 \longrightarrow \mathbf1_{k=0} x^2 B_G(Y,Z)
             +\int_0^\infty e^{-xE} f_{k,d}(E)\,dE .              \tag{S133.14}
\]
系数 \(l^{-3}\) 包含换元 \(E\mapsto lE\) 的一次 Jacobian。这里还得到
\(A(x)-A(2x)/4=2\int e^{-xE} f_{1,2}(E)dE\)，即 §3 的两形状组合等于同层纵向奇标记归一热和的两倍。

对 S133.14 用 \(x\pm\tau\) 的中心二阶差。差核 \(2(\cosh(\tau v)-1)\ge\tau^2v^2\)，所以在每个内部点有统一二阶热权上端，稍向左移即控制正无穷尾，负端 \(v_i\ge-o(1)\)。任一弱聚点以 \(2(\cosh(\tau v)-1)/v^2\) 测试，在零处取 \(\tau^2\)。先在较小时间用上端截尾，再令 \(\tau\downarrow0\)，得到 S133.14 右端的二阶导数为相应 Laplace 变换。唯一性给 S133.13。离开零后去权并用 \(w_i-v_i=o(1)\)，固定正端点无原子，故有 S133.12。非零类直接对 S133.14 的正热和作同一论证，无须乘平方。

### 4.1　每个余类都有正比例，且存在一列算术门槛

令 \(S_j\) 表示 \(a\mapsto j^2a\) 推前，\(\mu\) 为 Möbius 函数。由 [LA4](../physical-lightaudit112/README.md) 或 [CB1](../physical-checkboost117/README.md) 的逐行正性，先将旁观整数合并，
\[
 \pi=\sum_{j\ge1}\mu(j)j^{-4} S_j\omega\ge0,\qquad
 \omega=\sum_{j\ge1}j^{-4} S_j\pi .
\]
各有界质量窗内由 \(g>0\) 只需有限项。\(f_{S_j\nu}(E)=j f_\nu(E/j)\)，故按 \(J=lj\) 合并，以 \(\sum_{l\mid v}c_l(k)=v\mathbf1_{v\mid k}\) 得
\[
 \boxed{\quad f_{k,d}(E)=\frac1d\sum_{J\ge1}
    J^{-3}(J,d)\mathbf1_{(J,d)\mid k} f_\pi(E/J)
    \ \ge\ \frac1d f_\pi(E).\quad}                               \tag{S133.15}
\]
其中 \((J,d)\) 表示最大公因数。亦即第 \(J\) 项在模 \(d\) 的倍数子群均匀分配。

1. 由 \(\pi([0,R^2])\ge(1-\sum_{j\ge2}j^{-4})\omega([0,R^2])\) 及 S133.10 的核下端 \(8E\)，存在统一的 \(c_0>0,R\) 使每个 \(R<a<b<\infty\) 的 S133.12 极限至少为 \(c_0(b^2-a^2)/d\)。在 S133.4 整个内部段得相同的下极限。每个 \(d,a,b\) 先固定，未声称起始层对增长的模数或移动能窗一致。
2. 在 \(g<E<2g\) 只有 \(J=1\)，每份余类恰为 \(f_\omega(E)/d\)。一般地，素数 \(p\) 的所有非零类相同，且
   \[
      f_{0,p}(E)-f_{1,p}(E)=p^{-3}f_\omega(E/p) .                  \tag{S133.16}
   \]
   因而在任何固定离零区间内，零类和一类的极限计数差是 \(p^{-2}\int_{a/p}^{b/p} f_\omega\)。该差在 \(b\le pg\) 为零，在 \(b>pg\) 严格为正。这里的谱底指 \(L^2\) 级部分的起点，允许有更低且总数 \(o(L^2)\) 的根。
3. 任一固定正紧能窗内只需 \(J\le b/g\)，每个余类的极限计数至多总极限乘 \(\max(1,b/g)/d\)。故任一固定有界个数的纵向整数，即使逐层任选，也只能承载 \(o(L^2)\) 份该窗内的根。先固定 \(d\) 再放开，未用逐个整数的速率。

上述结论只在同一层相容的固定盒和长盒之间换轴。没有把 [LA1](../physical-lightaudit112/README.md) 对已取完 \(G\) 的逐整数估计直接写回移动物理层。S133.12 的适用范围是任意固定模数。

### 4.2　每个倍频窗的统一份额

还可以只用 S133.10 和 S133.12，**不借助 LA4 的正性**，给出无模型常数的必要条件。固定 \(b>0\)，对 \((b/2,b]\) 记总极限为 \(N(b)\)，余类极限为 \(N_{k,d}(b)\)。有
\[
 \boxed{\qquad
         \frac{0.90}{d}\,N(b)\ \le\ N_{k,d}(b)
               \le\ \frac{1.13}{d}\,N(b).
 \qquad}                                                       \tag{S133.16a}
\]
若 \(N(b)=0\)，这两边都为零，不能将它读成原根数的比值。若 \(b>R\) 固定，由 §3.1 的质量下端和 S133.10，\(N(b)\) 在所有聚点上一致离零。此时原层**计数之比**的上下极限也适用相同界，允许在 S133.4 的内部段任取层。

为证此式，取
\[
 W(u)=\sqrt{(1-u^2)_+}-\tfrac14\sqrt{(1-4u^2)_+}.
\]
S133.10 给 \(N(b)=4b^2\int W(\sqrt a/b)d\omega(a)\)。在 \(0\le u\le1/2\) 上 \(W\) 由 \(3/4\) 增到 \(\sqrt3/2\)，之后下降到零。因此对 \(l\ge2\)，若 \(W(lu)>0\) 就有 \(W(u)\ge3/4\)，从而
\[
   N(b/l)\le (2/\sqrt3)l^{-2}N(b),\qquad
   d\,N_{k,d}(b)-N(b)=\sum_{l\mid d,\ l\ge2} c_l(k)l^{-2}N(b/l).
\]
记 \(\varphi\) 为 Euler 函数。由 \(|c_l(k)|\le\varphi(l)\le l\)，相对上偏差至多
\[
 \frac{2}{\sqrt3}\left(\sum_{l=2}^{12}\frac{\varphi(l)}{l^4}
                              +\frac{1}{2\cdot12^2}\right)<0.13.
\]
下偏差只付 \(c_l(k)<0\) 的项。偶数 \(k\) 时 \(c_2(k)=1\)，直接在上式减去 \(2/(\sqrt3\cdot16)\) 即可。奇数 \(k\) 时 \(c_4(k)=c_8(k)=0\)，\(c_6(k)=-c_3(k)\)，3、6 两项的负部加权和至多 \(1/81\)。故下偏差至多
\[
 \frac{2}{\sqrt3}\left(\frac1{16}+\frac1{81}+\frac1{625}
                    +\frac1{2401}+\frac1{2\cdot8^2}\right)<0.10.
\]
这给出 S133.16a。对更靠近 1 的能窗端点比，不能原样使用同一常数。

## 5　短圆截断、粗表稳定性及两个不同的秩下界

### 5.1　不放大截断斜率

在同一奇异基定义 \({\cal C}_Q(B)\)，将 \(B\) 的奇异值 \(b_i\) 替为有符号系数
\[
 s_i=\sqrt X b_i=\sqrt{y_i},\qquad
 g_Q(s_i)=s_i(s_i^2-1)\chi(Q(s_i-1)),\qquad
 \chi(v)=\max(0,\min(1,2-|v|)),\quad Q\ge2 .
\]
取 \(Q\to\infty,\ Qa_m(S)\to0\)。在 §2 的局部列有
\[
 \boxed{\qquad
 \tfrac12\|{\cal C}_Q(B)\|_{\rm HS}^2\to A(S),\qquad
 \|U_{q,r}-\tfrac12 {\cal C}_Q(B)\|_{\rm HS}\to0
 \qquad}                                                         \tag{S133.17}
\]
其中 \(q,r\) 取 S133.8 的任何一对，\(Q\) 不必与它们同阶。

事实上，固定 \(M\) 后在 \(|\lambda_i|\le M a_m(S)\) 内，\(g_Q(s_i)=\ell_i(1+o(1))\)，而
\(\sum_{\rm 窗内}|\ell_i-\lambda_i|^2=O(1/h_m)\)，因固定小窗内至多 \(O(h_m)\) 根。整个截断支持落入趋零的窗，固定窄窗的二阶上端与 S133.5 夹出第一式。归一割线的第 \(i\) 分量是
\[
 \frac1{r-q}\int_q^r \sqrt{X/F(t)}\,e^{t\ell_i/2}
                     (\ell_i-H'(t))\,dt/2.
\]
在同一核心窗内它等于 \(\ell_i(1+o(1))/2+O(r/h_m)\)，末误差的平方和为 \(o(1)\)。先取层极限再令 \(M\to\infty\)，两边在核心窗内都取完各自的平方范数，由 S133.8 即得第二式。

由此对**任何**秩至多 \(K_m=o(a_m(S)^{-2})\) 的端点算子 \(R_m\)，沿该子列有
\[
 \boxed{\qquad \liminf_m\|U_{q,r}-R_m\|_{\rm HS}^2\ \ge\ A_G(S)/2 .
 \qquad}                                                         \tag{S133.18}
\]
投影到 \(R_m\) 的像空间，固定 \(M\) 的核心部分算子范数至多 \(C_M a_m(S)\)，投影后平方范数至多 \(C_M^2 K_m a_m(S)^2\)。窗外部分由上述夹逼任意小。故即使允许任意选择左右向量与奇异值，所述秩也只能解释趋零比例的平方响应。若 \(X a_m(S)^2\) 有界，任何 \(o(X)\) 的秩都不够。此式对**变化量**计秩，未把短圆本身的平坦大秩当成变化量。

### 5.2　振幅误差

另给一张短圆表的逐点平方根 \(B'\)，各自范数一。只要求两列奇异值补零后有二范差 \(\le\delta\)，例如可经本端条件核等距提升后有 \(\|B'-B\|_{\rm HS}\le\delta\)。若 \(V\le C,\ \sqrt X\delta=o(1)\)，则
\[
 |\log(X'/X)|\lesssim_C\delta,\qquad
 \|s'-s\|_2+|c'-c|+|\sqrt{V'}-\sqrt V|
       \lesssim_C\sqrt X\delta .                                 \tag{S133.19}
\]
确实两列 \(b_i,b_i'\) 的上确界皆为 \(O_C(X^{-1/2})\)，故
\(\left|\sum(b_i'^4-b_i^4)\right|\lesssim_C\delta/X\)，先对平方列作一范估计即可。由此 \(|\sqrt{X'}-\sqrt X|\lesssim_C\sqrt X\delta\)，并有两列 \(s\) 的二范差上端。最大 \(s\) 至少一，且 \(\sqrt V=\|(s_i(s_i^2-1))_i\|_2\)，即得其余两项。S133.1 因而可在粗表独立计算，允许粗表使用自身的 \(X'\) 选择奇数。

对所有 \(Q\ge2\)，\(g_Q\) 有共同 Lipschitz 常数。斜率含 \(Q\) 的项只出现在 \(|s-1|\le2/Q\)，由 \(s^2-1\) 抵消。故
\[
 \big|\|{\cal C}_Q(B')\|_{\rm HS}-\|{\cal C}_Q(B)\|_{\rm HS}\big|
             \lesssim_C\sqrt X\delta .                            \tag{S133.20}
\]
若振幅本身已在同一空间内接近，则 \(\|{\cal C}_Q(B')-{\cal C}_Q(B)\|_{\rm HS}\) 也满足相同上端。在自伴扩张 \(\left(\begin{smallmatrix}0&\sqrt X B\\\sqrt X B^*&0\end{smallmatrix}\right)\) 上应用 \(g_Q\) 的奇延拓即可。分别取两扩张的本征基，差的每个矩阵元为函数值之差乘两基向量内积，除以相应本征值差即可用标量 Lipschitz 界，重根取零差。与 S133.17 合用，**短圆粗表的截断算子能在 HS 范数中逼近真长圆的归一割线**，误差为 \(o(1)\)，这里要有实际提升，不能只给奇异值。

为保证 \(Q a_m(S)\to0\)，可在 S133.4 取 \(Q=\epsilon_n^{-1/4}\)，或已知 \(\sqrt X\delta\le e_m\to0\) 时，用粗表的 \(Q=(c'+e_m+1/X')^{-1/2}\)（下限截到 2）。对第二个更大形状沿用第一张表选的 \(Q\)。若各层只知道存在 \(o(1)\) 误差，无显式上界，可先固定 \(Q\) 再放大，或对角缓增。上述证明以 [A25](../physical-action117/README.md) 的实际提升和 [T15–16](../physical-heat117/TRANSITION.md) 的全尾上端为一种可用输入，未证明新粗化一定满足它。

**误差阶的边界。** 取偶数 \(N\)，\(B\) 对角，\(p_\pm=(1\pm N^{-1/2})/N\) 各 \(N/2\) 份，\(B'\) 为均匀对角。则 \(X=N/(1+1/N)\)，\(\sqrt X\|B-B'\|_{\rm HS}\to1/2\)。对 \(Q\to\infty,\ Q=o(\sqrt N)\)，\(\|{\cal C}_Q(B)\|_{\rm HS}^2\to1\)，而 \(B'\) 的读数恒为零。若把一份 \(p_i\) 改为 \(2/N\)，其余均分剩余概率，与均匀对角也只差 \(O(N^{-1/2})\)，此时 \(V=O(1)\) 而 \(c\to\log 2\)。所以单凭 \(O(X^{-1/2})\) 的振幅精度不能统一保留截断或速率。两例只核对有限表精度。

### 5.3　形状函数的平移矩阵

以下只看**标量**读数，与 S133.18 的端点算子秩不同。取 \((Y,Z)=(8,32)\)，\(t_0=4\)，写
\[
 (\mathcal T u)(t)=u(t)-3u(t+1)+3u(t+2)-u(t+3),\qquad
 H_{ij}^{(r)}=(\mathcal T A)(t_0+(i+j)/r),\quad 0\le i,j<r .
\]
存在与聚点及 \(r\) 无关的正常数，使
\[
                c e^{-Cr}\le\lambda_{\min}(H^{(r)})
                         \le C e^{-cr}.                            \tag{S133.21}
\]
的确三阶差消去 \(x^2 B_G\)，对任意系数列 \(v\) 和 \(P(y)=\sum_{j<r}v_j y^j\)，
\[
 v^*H^{(r)}v=\int e^{-4E}(1-e^{-E})^3
                        |P(e^{-E/r})|^2 f_\omega(E)\,dE .
\]
这也说明上述三阶差在整个时间半轴上唯一确定 S133.10 的密度。取 \(P=(1-y)^{r-1}\)，系数二范平方为 \(\binom{2r-2}{r-1}\)，而积分至多 \(d_G(4)\)，给上端。下端限在 \(r(R+1)\le E\le r(R+2)\)，此处 \(f_\omega(E)\ge8\eta E\)。换元 \(y=e^{-E/r}\) 后只需固定区间 \(I=[e^{-R-2},e^{-R-1}]\) 上的
\(\int_I|P|^2\ge c e^{-Cr}\|v\|_2^2\)。把长度 \(D\) 的 \(I\) 分 \(2r\) 等份，在隔一个取一个的 \(r\) 段各选点 \(y_j\)，使 \(|P(y_j)|\le(2r/D)^{1/2}\|P\|_{L^2(I)}\)。有 \(|y_j-y_k|\ge D|j-k|/(2r)\)。Lagrange 插值的第 \(j\) 个基多项式系数一范至多
\(2^{r-1}(2r/D)^{r-1}/[j!(r-1-j)!]\)，求和至多 \(C_I^r\)。即得所需估计。

用 S133.9 的 \(D_q/2\) 或 S133.17 的截断读数，在 \([4,9]\) 的这些点按同一奇数 \(q\) 或同一 \(Q\) 读取。先固定 \(r\)，再送层限，所有内部层的最小本征值最终至少为 S133.21 下端的一半。若某近似形状在这些点的最大误差为 \(\delta_*\)，矩阵误差至多 \(8r\delta_*\)。所以在固定小精度 \(\delta_*\) 下，先取 \(r\) 为足够小的常数乘 \(\log(1/\delta_*)\) 向下取整，再送层限，近似的三阶差矩阵必须有至少 \(r\) 秩。特别排除固定个数指数多项式加任意二次式的逐层趋零误差拟合，前提为各多项式次数有固定上界。每一项 \(P(x)e^{zx}\) 的平移矩阵秩至多 \(\deg P+1\)，三阶差仍在同一空间。未限制一般任意形状函数，也未给出随 \(m\) 同时增长的 \(r\) 的收敛速率。

### 5.4　对第 131 轮块例的直接区分

按 [R9、R12–14](../physical-red131/README.md)，取其 \(H=1024\)，写 \(\rho=\operatorname{vol}(S)/H,\ N=2^n,\ r=n^4,\ \epsilon=n^{-2}\)。前 \(r\) 个 \(\ell_i=\rho\epsilon+o(\epsilon)\)，随后 \(N-r\) 个为 \(O(r\epsilon/N)+O(N^{-19})\)，余热权超多项式小。任意奇数 \(q\to\infty,\ q=o(n^2)\)，直接用 S133.2 得
\[
                   D_q(S)/2\longrightarrow \rho^2/2.
\]
确实 \(D_q^0\to\rho^2\)，\(F(q)/X\to1\)，并且 \(F(q+2)-F(q)=O(q+1)\)，末式由 \(F(2)-F(1)=0\) 与 \(D_j^0=O(1)\) 求和。可取同一个 \(q\asymp n\) 对两种形状。因而该例在单盒有正读数，在两盒组合 \(\mathcal D\) 却趋零，所有三阶差也消失。即使只作使 \(D_q(S)\) 变化 \(o(1)\) 的修改，仍过不了 S133.11。这个检验只用归一化概率，另有该页 §7 已证的真实压强减法障碍。若允许随形状改变整团根的二阶质量，本文尚不能直接排除。

## 6　物理对照及范围

采用 [#120 §§9.2–9.4](../physical-group120/README.md) 与 [#118 §8](../physical-cross118/README.md) 已列的模型及限序，逐一检查进入条件。

* 对真正紧 \(U(1)\) Wilson 和三份独立拷贝，裸值 \(B_0\log(1/a_{\rm lat}),\ B_0>8\)。先固定物理形状再取连续极限，平坦角读数给 \(X\to\infty\)。在标准盒，令 \(v_t=\coth(\pi t/32)\)，颜色数 \(b=1,3\)。[真场磁片检验](../../2026-12-14/physical-neutral106/CONTROLS.md) 给 \(K(2)/\sqrt{K(1)K(3)}\) 的上极限至多 \((2\sqrt{v_1v_3}/(v_1+v_3))^{2b}<1\)。故 \(V/X\) 严格离零，S1 失效。未把非紧高斯近似当成紧模型的整张热表。
* 三色 Maxwell 取 \(g_{\rm em}>0\)，保留整数电磁通量。令 \({\cal Z}_d(\rho)=\prod_{0\ne k\in\mathbb Z^d}(1-e^{-2\pi\rho |k|})^{-6}\)，\(\Theta(s)=\sum_{m\in\mathbb Z}e^{-\pi s m^2}\)。先取时长 \(t=\rho x\)。方盒 \(x=Y\to\infty,\ Z\) 固定时，\(K(\rho)\sim(x/(\rho Z))^3{\cal Z}_2(\rho)\)，故 \(X\) 发散且 \(1+V/X\to(64/27){\cal Z}_2(\rho){\cal Z}_2(3\rho)/{\cal Z}_2(2\rho)^2>1\)。纵轴 \(x\to\infty,\ Y,Z\) 固定时，\(K(\rho)\to{\cal Z}_1(\rho)\prod_{s\in(Y/Z,Z/Y)}[\Theta(\rho g_{\rm em}^2s)\Theta(\rho g_{\rm em}^{-2}s)]^3\)，相等项也计两次。此时 \(X\) 有界，而单光子能量 \(2\pi/x\to0\)。若固定时长 \(t\) 后放大方盒或纵轴，按 C38 的振子积分，\(\log X,\log(1+V/X)\) 分别同阶为 \(x^2\) 或 \(x\)，通量只付对数项。四边固定比例同放大时 \(K,X\) 不变。以上限序均不产生本文的 S1 高秩小 \(c\) 段。
* 四维共形窗口若固定形状归零热迹趋向含真空和正能级的同一张有限正热迹，则 \(X\) 有界，正谱严格对数凸给 \(V/X>0\) 的极限。没有据此断言任何具体味数或指定相正隙。
* 三维最近邻铁磁 Ising 在 \(2s\times R\times R\) 周期盒，固定 \(s\ge6,\ 0<\beta<\infty\)，包括三维热临界耦合。按 C39，片间联合律与边缘积的亲和度 \(\alpha_R\le e^{-c_{\beta,s}^2R^2/72}\)，归零迹 \(K(1)\ge\alpha_R^{-2/3}\)，故 \(X\ge K(1)\) 也增长。该下端对一般正耦合成立，不能选出临界点，常数对 \(s\to\infty\) 未统一。另对 [固定 \(Z=Z_c\) 的解禁闭临界盒](../physical-cold130/README.md)，第四边未按本层单位留在正紧窗，不能据此推出一致短程混合。未把三维自旋翻转当成四维平移缝。

本文给出高秩小 \(c\) 逃逸必须满足的同步读数，缺少在原 Wilson 历史上独立否定 S133.11、S133.12 或 S133.18 的动力学上端。尤其没有把热谱下界倒用成局部热浴的上界。

## 7　标准库复算

在项目根运行 [check.py](check.py)。

```bash
python3 -B math_tools/handoffs/2026-12-15/physical-spectral133/check.py
```

程序以整数和有理数核对有限谱恒等式、余类反演、倍频窗份额常数及平移矩阵，以高精度双簇热谱对照相邻振幅、截断、端点秩及第 131 轮主项，以截断振子与通量作限序抽查。它不验证原格提取或无严格初值的反设。
