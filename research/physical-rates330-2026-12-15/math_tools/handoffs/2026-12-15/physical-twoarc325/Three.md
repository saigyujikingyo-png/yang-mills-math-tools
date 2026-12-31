# 保留两根横角的全纵向高频

2026-12-31。条件推导。采用 #325 Torsion、#323 Whole、#320 Subarc 的普通 S1 同史前件。固定充分大的峰参数 \(m\)，保留四维各向同性基本表示 \(SU(2)\) Wilson 原格的完整 Gauss 迹、真平移、整数重数、实整步正核、斜切同奇偶层的两步正核与半面高斯，以及按实际四体积乘同一密度的减法。每层先固定相容有理几何、分母、偶步及有限菜单，沿原提取加细、扩盒，取同一实表后才升物理层。可数菜单按共同有限前缀对角提取。没有增加连续旋转或分数步核正性。

记 \(a=A(1)\to a_*=1/m>0,\ b=P(\infty,\infty,1,1),\ T(a-b)\to D\in[0,\infty]\)。沿 #319 Spectrum (4)、(12) 同一子列，记
\[
 E(t)=\sum_{r=1}^J e^{-t(D+u_r)}\quad(D<\infty),\qquad
 J=0,\quad E(t)=0\quad(D=\infty).
\]
令 \(\tau=Y/T\) 在正紧段，\(x=1+v/T\)，\(v\) 在有界实段，\(e(s)=\exp(2\pi i s)\)。在普通空间 \((Y,1,1)\) 上，\(k_i\) 为纵整数，\(\boldsymbol\ell_i\) 为**两根**单位横轴的真整数。对任一固定 \(\epsilon>0\)，有
\[
 \boxed{\displaystyle
 \sup_{\substack{Y\|\theta\|_{\mathbb R/\mathbb Z}\ge1+\epsilon\\
                  \boldsymbol\omega\in(\mathbb R/\mathbb Z)^2}}
 \left|e^{-aY}\left[\sum_i e^{x\mu_i(Y)}
 e(\theta k_i+\boldsymbol\omega\cdot\boldsymbol\ell_i)-h\right]
 - e^{v\tau a_*}E(\tau)\right|=o(1).}                              \tag{1}
\]
三个角都可逐层移动。\(h\) 是同一层的公共平台。

#325 的 (T6) 和 (T8) 中无插入的端点容许两根横移。直接套用其最后的弦比较有一个困难。原时间列在旁观轴 \(y\) 上已有 \(p/q\) 周时，沿 \(y\) 改读，截距是 \(1/q\)，还留一道逆元缝。此时无插入行不再是原比较要用的正幂和。下面只对**没有横移的辅助表**使用那次比较，由同一斜切热谱的平方范数将结论传给任意两根横向时间缝。

## 1　有理平移群上的短二差

先给 #313 Odd (O1) 的补充。固定正实热时 \(u\)，整数 \(r\ge1\)，取 \(d=u/(2r),\ p=2r+1\)。设每个固定有限平移群都保留 (O1) 的原格核输入与角色收敛，平移群为 \(G=(\mathbb Q/\mathbb Z)^b\)。各正时迹可和。每个有限重能级上对角化全部相容有理平移，记其角色为 \(\chi_i\)。若先有各阶角色重数，用 \(n!\) 阶群的嵌套限制逐级细分同一能级的有限副本，所得每个副本也是 \(G\) 上的一个角色。则
\[
 M_G(u)=\sum_{\chi_i\ne1}e^{u\lambda_i}
 \le C p^4[Z(u)-2Z(u+d)+Z(u+2d)] .                              \tag{2}
\]
这里不要求 \(\chi_i\) 在实圆上连续。共同线性减法已计入 \(\lambda_i\)。

**抽取一根有限循环子群。** 给定有限个非平凡角色 \(\chi_1,\ldots,\chi_s\) 及大整数 \(B\)。在 \(G_n=(\tfrac1{n!}\mathbb Z/\mathbb Z)^b\) 上，各角色像的阶均趋于无穷。否则在 \(G\) 上会有固定幂为一，而 \(G\) 可除，非平凡角色没有有限阶。将这 \(s\) 个相位的周数分入边长 \(1/B\) 的半开方格。最大一格至少含 \(|G_n|/B^s\) 个原像。在格内固定一点，与其任一角色同值的原像合计至多
\[
           |G_n|\sum_{i\le s}|\chi_i(G_n)|^{-1}< |G_n|/B^s
\]
于充分大 \(n\)。取另一点避开全部同值集，作差得 \(g\in G_n\)。写 \(q=\operatorname{ord}(g)\)，则 \(\chi_i(g)=e(m_i/q)\)，\(0<|m_i|/q<1/B\) 对每个所选非平凡角色同时成立。

在 \(g\) 生成的真实循环群上取 \(N=\lfloor(q-1)/2\rfloor\)，\(c_j=(1-|j|/(N+1))_+\)。按 #313 Odd §2 在**取去混叠极限之前**的不等式及 #103 TRIANGLE (T8)，固定该群及 \(N\) 先过原格极限，得
\[
 \begin{split}
 S&\le C[p^2\sqrt{S}\sqrt{L}+R],\\
 S&=\sum_{0<|j|\le N} c_j^2 b_j,\qquad
 R=Z(u)-\sum_{|j|\le N}c_j^2 b_j,\\
 L&=Z(u)-2Z(u+d)+Z(u+2d),\qquad
 b_j=\sum_{\chi_i(g)=e(j/q)} e^{u\lambda_i}.
 \end{split}
\]
选中者的 \(c_{m_i}\ge1-2/B\)，平凡角色恒在 \(j=0\) 且权一。让所选集合穷尽所有非平凡副本，\(B\to\infty\)，绝对可和给 \(S\to M_G,\ R\to0\)。若无非平凡角色则结论直接成立。否则除以 \(\sqrt{M_G}\) 再平方即得 (2)。这是同层相容表上选择有限子群，没有令分母与原格步长同时取限。

#103 POWER (1) 也可在该群使用。先对有限子群作倍乘，固定窗内取递减交集。非平凡 \(\chi\) 的各个正幂互不相同。以下用于斜切的空间列均形如 \((V_0,c,0),(0,g,0),(0,0,1)\)，纵坐标是配对的另一根斜轴。#109 LATTICE §1 (C3) 给斜切商格、空间平移及正核，#87 SECOND §1 给正谱提取。倾斜空间的无缝实迹先沿 \(V_0\) 重读去缝，由斜矩形给各固定形状、各固定正时的上端。因而有限群前缀可同取。这里只使用这些局部输入，不用 #109 的压强趋零分支。

## 2　普通矩形的空间列同时有两根横移

令 \(Z^{\boldsymbol\psi}(u,S;\beta)\) 是普通热时 \(u\)、空间列 \((S,\boldsymbol\psi),(0,1,0),(0,0,1)\)、任意时间缝列系数 \(\beta\) 的迹。固定 \(\eta>0\)，\(u,S\ge1+\eta\)，\(P=uS\asymp T\)。一致于有理横移及有理时间缝有
\[
 e^{-aP}[Z^{\boldsymbol\psi}(u,S;\beta)-h]=E(P/T)+o(1).         \tag{3}
\]
这是 #325 Torsion (T2) 的双横移版。取固定有理 \(s_0<1\) 使 \(s_0(1+\eta)>1+\eta/2\)。在 \(s_0\le s\le2\) 无时间缝时，改读 \(S\) 为热时，空间列的两根横移都成为普通矩形的时间缝。#319 Nodes (R3) 及 Spectrum (16) 的三坐标并集上端、同页半缝二分，给
\[
  F(s)=e^{-asP}[Z^{\boldsymbol\psi}(su,S;0)-h]=E(sP/T)+o(1).
\]
(R3) 的证明已含并集，(16) 用紧盒的全部非零标记间隔及一时权、发散盒的 Spectrum (5) 及 O1，均对并集适用。因 \(uS\to\infty\)，两边至少一边发散。

简述去掉时间缝的步骤。在同一斜空间置 \(\delta_i=aP-u\nu_i,\ d_0=1/(2\lceil P\rceil)\)。由 #325 (T4) 的二差，在 \(s_0\le s\le1\) 得
\[
 \sum_i(e^{d_0u\nu_i}-1)^2e^{-s\delta_i}
   =(e^{a_*/2}-1)^2 E(sP/T)+o(1).
\]
因在 \(\delta_i\le aP/2\) 乘子有固定正下端，\(\min\delta_i\ge-C\)。在每个固定窗 \(\delta_i\le K\) 至多有 \(J\) 份。若不是，取 \(J+1\) 份极限，在上述等式的 \(2J+1\) 个等距读数套用 #325 (T5) 的非负平方多项式，先排除不同支撑点再按点限制重数。\(J=0\) 时直接由右端趋零得到。若有一份非平凡角色在固定窗，POWER 给 \(J+1\) 个不同正幂，仍全在一个固定大窗，矛盾。因此非平凡角色的 \(\delta_i\) 下端发散。在 \(K<\delta_i\le aP/2\) 用 \(s_0\) 的上端，权和至多 \(Ce^{-(1-s_0)K}\)。在 \(\delta_i>aP/2\) 用 (2) 于 \(s_0u\)，取 \(r=\lceil P\rceil\)，只付 \(C(1+P)^4 e^{-(1-s_0)aP/2}\)。故时间缝的归一误差趋零，得 (3)。

## 3　斜切无横移表的短角亏量

用 \(u=x'+Y',\ w=Y'-x'\) 为斜坐标，实际面积为斜面积的一半。记
\(D(U,V;g)\) 为斜矩形两长 \(U,V\)，横边 \(g,1\) 的无缝迹，省略 \(g\) 时取一。记 \(D^{\gamma,\xi}(U,V)\) 为其 \(U\) 热时、纵周数 \(\gamma\)、两横周数 \(\xi\) 的扭迹。以下 \(V\asymp T\)，\(2-C_0/V\le U\le C_1\)，均取有理数据。令
\[
 L_{U,V}(\gamma,\xi)=e^{-aUV/2}[D(U,V)-\Re D^{\gamma,\xi}(U,V)].
\]
取 \(V^{3/2}|\gamma|\to0\)。有
\[
 \boxed{\quad 0\le L_{U,V}(\gamma,0)
       \le C\,(V^{-1}+V^3\gamma^2)=o(1).\quad}                   \tag{4}
\]
这里允许 \(U\) 在 \(2\) 下方 \(O(1/V)\)，无需在 \(U=2\) 给无缝迹求主项。

### 3.1　紧截面和半缝

设 \(s\) 在固定正紧段，\(s\ge2-C_2/V\)，\(1\le g\le2\)。由 #87 SECOND (7) 交换两斜轴后取长热时极限，以及普通压强单调和紧段 Lipschitz 性，沿 \(V\) 的首指数满足
\[
 A_D(s;g)\le (s/2)g P(\infty,s/2,g,1)
             \le a s g/2+C/V .                                  \tag{5}
\]
斜紧盒 \(|D-h|\) 上端见 #313 Cold (C4) 后及 #106 (13)。紧截面一时的非平凡角色权由 (2) 控制。固定小正数 \(c_0<a_*/16\)，正二差表明 \(\lambda_i\ge c_0\) 的份数有统一上端。若 \(A_D\ge2c_0\)，由 POWER 取多于该上端的幂，每份非平凡角色与首根必有固定正间隔。若 \(A_D<2c_0\)，首指数本身已有余量。对 \(R=V,V/2\)，得
\[
 \begin{aligned}
 |D(s,R;g)-h|&\le C e^{a s g R/2},\\
 \sum_{\chi_i\ne1}e^{R\lambda_i(s;g)}
                    &\le C e^{a s g R/2-cV}.
 \end{aligned}                                                   \tag{6}
\]
第一行把 \(\lambda_i\ge c_0\) 截出，余下从一时的扣平台值、凸割线和二阶热和积分两次，至多 \(C(1+R)^2e^{c_0R}\)。第二行从一时权用上述间隔延长。第一行在 \(s\pm1/V\) 的界还给 \(|\partial_s D(s,V)|\le CV e^{a s V/2}\)，用实凸割线即可。对 \(g=1/2\) 只用首指数紧上端和 \(\log(2+h)=O(V)\)，有未扣平台的 \(D(s,R;1/2)\le e^{CV}\)。

### 3.2　把指定小角放在一个节点

若 \(\gamma=0\) 直接成立。以下记 \(N=V/U\)。在 \(k\asymp V\) 上
\[
 Q(k)=\tfrac12\left(k+\frac{k}{1-2k\gamma}\right),
 \qquad Q'(k)=\tfrac12[1+(1-2k\gamma)^{-2}]=1+o(1).
\]
在 \([N/2,2N]\) 中取第一个整数 \(k\) 使 \(Q=Q(k)\ge N+2\)。有 \(N+2\le Q\le N+4\)。置
\[
 t=V/Q,\quad z_1=(Q-k)/2,\qquad
 \gamma=\frac{2z_1}{Q^2-4z_1^2},\qquad
 |z_1|=O(V^2|\gamma|)=o(\sqrt V).
\]
取 \(z_2\in z_1+\mathbb Z\) 与 \(z_1\) 异号，\(1+|z_1|\le |z_2|\le2+|z_1|\)。在 \(z=0,z_1,z_2\) 取
\[
 s(z)=\frac{t}{1-4z^2/Q^2},\qquad
 h_z=\frac{2z}{Q^2-4z^2},\qquad
 A=(s(z),V h_z),\qquad F=\frac V{1+2z/Q}(-1,1).
\]
这些列先按斜坐标书写。另两列为 \(G=y e_y,Z=e_z\)。沿 \(y\) 读，第三列取 \(G\) 或 \(W=G+(F+kA)/2\) 的两张表分别记 \(B_y(z),B'_y(z)\)。同一 \(k\) 在三点不改。实际体积均为 \(s(z)Vy/2\)。有
\[
  2-O(V^{-1})\le t\le s(z)\le U,\qquad
  0\le s(z)-t\le C z^2/V^2=o(1/V).
\]
末个上端和 \(U-t\ge c/V\) 给出 \(s(z)\le U\)。记 \(P_0=tV/2\)。

在 \(z=0\)，沿 \(V\) 或 \(V/2\) 读，紧截面分别是 \((t,y,1)\) 和 \((t,2y,1)\)。前者的时间缝为 \((-V,0,0)\)，后者为 \(((k-Q)t/2,y,0)\)，后一表空间内 \(2G=2W-F-kA\)。由 (6) 有
\[
 e^{-aP_0}[B_1(0)-D(t,V)]=O(e^{-cV}),\qquad
 |B'_y(0)-h|\le C e^{ayP_0}\quad(3/4\le y\le1).                 \tag{7}
\]

在 \(z=z_i\) 有 \(k_i=Q-2z_i\in k+2\mathbb Z\)，故
\[
 F+k_i A=(0,V),\qquad W-\tfrac{k-k_i}{2}A=G+(0,V/2).
\]
无插入时 \(B_1(z)=D^{h_z,0}(s(z),V)\)。有插入时以 \(s=s(z)\) 为热时，空间列为 \((V/2,y,0),(0,2y,0),(0,0,1)\)，时间缝为纯纵移 \(Vh_z\)，列系数 \((2h_z,-h_z,0)\)。先无时间缝，在 \(s,s+d,s+2d\) 改读 \(V/2\)，\(d=s/(2\lceil V\rceil)\)。只剩紧截面 \((s+i d,2y,1)\) 的横移 \(y\)，由 (6) 其扣平台值的模至多 \(Ce^{ayP_0}\)。再在该斜空间上用 (2)，三次读数的 \(h\) 相消，任意时间缝只多付非平凡角色热权的两倍。于是
\[
 |B'_y(z)-h|\le C(1+V)^4e^{ayP_0},\qquad
 B_1(z)-h\le D(s,V)-h\le C e^{aP_0}.                            \tag{8}
\]
三点均有 \(B_{1/2}\le e^{CV}\)，用上一小节的半宽上端去缝。这里 (8) 第二式只写了单侧。#323 Filter §2 的 (5) 仅用半时上端与插入上端，右边逐项非负，先给另一侧 \(B_1-h\ge-O(e^{aP_0-cV})\)，故可用该页全结论。

### 3.3　两侧比较只用于亏量

核对所需的共同复盘。回普通坐标 \(((u-w)/2,(u+w)/2)\) 后，两列为
\[
  A=\left(\frac{t}{2(1+2z/Q)},\frac{t}{2(1-2z/Q)}\right),
  \qquad F=\left(-\frac V{1+2z/Q},0\right).
\]
沿第二轴作短时，首轴作长空间，短时列系数为 \(-1/(2Q)\) 周，不随 \(z\) 变。两行只作相对伸缩，\(z/Q\) 的复盘固定。插入平移在 \((A,F,Z)\) 列基恒为 \((k/2,1/2,0)\)。

这里可用 #313 Disk §1 的普通轴版。具体地，无缝矩形所需的 (N6) 直接由普通压强逐轴单调得到。设短时 \(b\ge b_*>0\)、长空间 \(L\asymp V\)、\(y\ge y_*>0\)。沿 \(y\) 作时间，首指数至多 \(C_{b_*}b L\)，起点 \(y_*\) 的迹沿 \(b\) 延长只付 \(\exp(C_{n,V,y_*,b_*}(1+b))\)。复化短时先去真缝。复化长空间时，取短时的 \(1/N_0\) 步，按 \(-1/(2Q)\) 生成的有限群分角色。总行第 \(l\) 个幂和由无缝矩形在实部长边给
\[
 |P_l|\le H^l,\qquad
 \log H=C_{n,V,y_*,N_0}+C_{N_0}Vy .
\]
每个有限群插入的第 \(l\) 个幂和沿长边换轴有某个几何上端，允许依赖分母。依 (N7) 后的行列式乘积、阶乘幂及总行倒根计数，先按固定相对盘选 \(N_0>2+2/\alpha\)，所得角色 \(N_0\) 次绝对倒根幂和总计至多 \(CH^{N_0}\)。两行的张量 Chebyshev 展开给无插入行共同小复盘的增长率 \(CVy\)，其 \(C\) 与 \(y_*,Q\) 无关。

插入行只需逐层几何界，用 #308 Transfer (1)–(4) 分别复化普通两行，先以该行作时间再在实部去缝，张量展开给同一固定小盘。取 \(R=8\lceil P_0\rceil,\ y_*=1/R\)。在每个 \(l/R\) 上 \((F+kA)/2\) 只插一次。有理几何下的正负号幂和为 \((B_{l/R}\pm B'_{l/R})/2\)。实径上由有理点的有序正谱抽取，\(1/(2R)\) 时的总行控制所有所需幂和尾部，故仍有同一对正谱。由 #323 Review §3，两个角色的行列式之积为总行，#313 Operator (N1) 给两个实径正紧的解析收缩算子，谱为 \(\exp[(\lambda_i-C_3 P_0)/R]\)，对参数 \(z/Q\) 的一、二阶导数一致有界。这里 \(\lambda_i\) 为 \(y\) 方向的热指数。没有把 \(Q\) 的分母带进导数上端。

以 \(P_0\) 为 #323 Filter 的大变量，其 (2) 及 #323 Review §5 的直接切线比较给出
\[
 e^{-aP_0}(B_1(0)-h)
 \le\sum_{i=1}^2 \rho_i e^{-aP_0}(B_1(z_i)-h)
       + C(1+z_1^2)/V,\qquad
 \rho_i=\frac{|z_{3-i}|}{|z_1|+|z_2|}.
\]
确实两点距离是 \(|z_i|/Q\)，切线误差至多
\(C[\min_i |z_i|/Q+P_0|z_1 z_2|/Q^2]\)，筛选误差 \(O(1/P_0)\)。由 (6) 后的实导数界，
\[
 e^{-aP_0}|D(s(z_i),V)-D(t,V)|\le C z_i^2/V .
\]
代入 (7)，得到两点非负亏量的加权和
\[
 0\le\sum_i \rho_i e^{-aP_0}
 [D(s(z_i),V)-B_1(z_i)]\le C(1+z_1^2)/V.
\]
因 \(\rho_1\ge1/2\)，可只保留所需节点。最后保持空间 \(V,1,1\) 和真缝 \(\gamma=h_{z_1}\) 不变，把热时从 \(s(z_1)\) 加到 \(U\)。每个亏量项是 \((1-\Re\chi_i)e^{s\lambda_i}\ge0\)，\(\lambda_i\le CV\) 由 #310 Pressure (L1) 给出，热时差 \(O(1/V)\)，故只损常因子。由 \(z_1=O(V^2|\gamma|)\) 得 (4)。

### 3.4　恢复两根横角

在同一热谱上，
\[
 \left|\sqrt{L_{U,V}(\beta,\xi)}
           -\sqrt{L_{U,V}(\beta',\xi)}\right|
        \le\sqrt{L_{U,V}(\beta-\beta',0)} .                       \tag{9}
\]
因为 \(2L\) 正是 \(\chi_i-1\) 以权 \(e^{U\lambda_i-aUV/2}\) 取的平方范数。此式只需有限群，所有实有理读数由实核配对共轭而为实。若 \(V^{3/2}|\beta-\beta'|\to0\)，且 \(e^{-aUV/2}(D^{\beta',\xi}-h)=O(1)\)，则 (6) 给 \(L(\beta',\xi)=O(1)\)，故
\[
               e^{-aUV/2}|D^{\beta,\xi}-D^{\beta',\xi}|=o(1).
                                                                    \tag{10}
\]
这里没有用 \(h e^{-aUV/2}=O(1)\)，也没有对带两根横移的迹另作三点比较。

## 4　两张有理网与最后一次整换基

若 (1) 失败，沿坏列把 \(x,Y,\theta,\boldsymbol\omega\) 取为有理，可预先缩小 \(\epsilon\)。同层先以绝对可和逼近角，再固定周数，按 #308 Transfer (6) 的逐角色实径比较和稍短时迹逼近两长。可使归一值的改动及 \(T|x'-x|+|Y'-Y|\) 为 \(o(1)\)。后续只在有理点做斜切，无需斜空间随角连续。

**第一张网。** 在最简 \(\theta=p/q\)，\(2\le q\le Y/(1+\epsilon/2)\) 上，令 \(d p+nq=1\)。普通列
\[
 E_0=(x,Y\theta,\boldsymbol\omega),\qquad F_0=(0,Y,0,0)
\]
换成 \(d E_0+nF_0,q E_0-p F_0\)。这正是 (3) 中热时 \(Y/q\)、空间长 \(qx\)、空间横移 \(q\boldsymbol\omega\)、时间缝系数 \((d/q,0,0)\) 的表。实际体积 \(xY\)。故有 #323 Grid (G2)，主项为 \(e^{a(x-1)Y}E(xY/T)=e^{v\tau a_*}E(\tau)+o(1)\)。

按 \(k\) 合并频率，系数可复。#322 Shortfilter (5)–(7) 用三整数全零窗仍给 Grid (G1)，因为该窗所有横向角色恒为一，别的项取绝对值即可。横角向量随层移动且在本层保持固定。由 Grid §§1–2 沿子列有一个最简小分母中心 \(\alpha=p/q\in(0,1)\)，\(2\le q=o(\sqrt Y)\)，\(qY|\theta-\alpha|\le2\)。必要时将纵角和两横角一同变号再作整数平移，取
\[
                0\le\theta-\alpha\le 2/(qY).
\]
允许 \(\alpha>1/2\)。Grid 这里只用绝对和、纵尾及节点小量，因此 \(D=\infty\) 也适用。

**第二张网。** 令 \(z=\theta+x/Y\)，
\(N=\lceil Y/(2x)\rceil+4\)。在 \(N\) 阶 Farey 网中，\(z\) 严格越过 \(\alpha\) 的首个右邻点。其分母 \(r>N-q\)，间距 \(1/(qr)<x/Y\)。当 \(q=2\) 这由加四保证，当 \(q\ge3\) 用 \(q=o(\sqrt Y)\)。又 \(0<z<1\)。取含 \(z\) 的闭格，较大分母端记为 \(l/j\)，另一端为 \(d/s\)。有 \(j>N/2\)，\(d/s\ne\alpha\)，故
\[
 \frac1{sq}\le |d/s-\alpha|\le\frac{1}{sj}+\frac3Y,
 \qquad s\ge cY/q,\qquad |l/j-z|\le Cq/Y^2=o(Y^{-3/2}).
\]
于是可将 \(\theta\) 换成 \(\theta'=l/j-x/Y\)，按 Grid §1 只付 \(o(1)\)。并且
\[
 M=\min(l,j-l)\ge cY/q,\qquad
 U=Y/j\ge2-O(1/Y),\qquad V=2jx\asymp Y,\qquad U\le C.             \tag{11}
\]
把两横角各改到最近的 \(j^{-1}\mathbb Z\)，记为 \(\boldsymbol\omega'\)。#308 Thermal (I6) 在当前热时 \(x\) 给归一横二阶矩 \(O(Y)\)，因 \(A(x)=a+O(1/Y)\)。在三整数全零窗外的总质量由 Shortfilter (6) 控制，窗内角差恒零。Cauchy 不等式给额外损失 \(O(\sqrt Y/j)=o(1)\)。这一步同时消除两根横向空间缝。

**在固定斜空间内改动一个角。** 用 \(\theta',\boldsymbol\omega'\) 写 \(E_0\)，令 \(a'l+b'j=1\)。在斜坐标 \((u,w)\) 中，
\[
 \begin{aligned}
 A&=a'E_0+b'F_0=(U,U-2a'x,\xi),&\qquad \xi&=a'\boldsymbol\omega',\\
 C&=-jE_0+l F_0=(0,V,-j\boldsymbol\omega')\equiv(0,V,0,0).
 \end{aligned}
\]
第二列只减整横周期。故为 \(D^{\beta,\xi}(U,V)\)，其中
\(\beta=U/V-a'/j\)。取 \(\varepsilon_0=1\) 若 \(M=l\)，否则为 \(-1\)。有
\[
 A_0=\frac{a'M-\varepsilon_0}{j}\in\mathbb Z,\qquad
 (A_0,M)=1,\qquad
 \beta'=U/V-A_0/M,\qquad
 |\beta-\beta'|=\frac1{jM}=o(V^{-3/2}).                          \tag{12}
\]
最后一步用 \(q=o(\sqrt Y)\)。改用 \(\beta'\) 而保持 \(\xi\) 不动。在普通坐标中两列为
\[
 A'=(A_0 X,U-A_0 X,\xi),\quad C=(-MX,MX,0,0),\qquad X=V/(2M).
\]
选 \(cA_0-dM=1\)，以 \(c A'+d C, M A'+A_0 C\) 作周期。它们为
\[
       (X,cU-X,c\xi),\qquad (0,MU,M\xi).
\]
新热时 \(X\ge2x\)，空间长 \(S=MU\to\infty\)，实际体积 \(XS=UV/2=xY\)。空间缝为 \(M\xi\)，时间缝**列系数**为 \(((cU-X)/(MU),(X/U)\xi)\)。因此 (3) 给
\[
           e^{-aUV/2}[D^{\beta',\xi}(U,V)-h]=E(xY/T)+o(1).
\]
由 (10) 与 (12)，同式适用于原 \(\beta\)。具体地，(9) 右端至多 \(C(V^{-1/2}+V^{3/2}/(jM))=O(q/\sqrt Y)\)。原纵角的改动也只付 \(O(q/\sqrt Y)+O(e^{-cY})\)，因为 Grid (G1) 截至 \(|k|\le Y^2\) 的绝对一阶矩为 \(O(Y^{3/2})\)。乘回 \(e^{a(x-1)Y}\)，恢复两次角逼近，矛盾。得 (1)。这是两次角改动的费用，(3) 的余量仍只用 \(o(1)\)。

## 5　余谱与边界

按 #322 Review (R1) 删同一批真实平台副本，有限支再删 #319 Spectrum (4) 的 \(J\) 份真实有限能量副本。两批都在三整数全零行。对其余副本 \(\mathcal B\)，(1) 给
\[
 \sup_{Y\|\theta\|\ge1+\epsilon,\ L\in\mathbb Z^2}
 \left|e^{-aY}\sum_{i\in\mathcal B:\boldsymbol\ell_i=L}
               e^{x\mu_i(Y)} e(\theta k_i)\right|=o(1).
\]
这是对两根横角作归一积分。也可把 \(L\) 换成任一有限指数子格的任一陪集，子格可随层移动，用对偶有限群的归一平均。没有对全部横行求绝对值后求和。没有验证普通 S1 等物理前提，未排除全零堆积，未推出指定相或全相质量隙。

## 6　所用本地材料与有限复算

文中编号对应项目的 `math_tools/handoffs`。2026-12-15 目录用 physical-twoarc325/Torsion.md，physical-allarc323 下的 Grid、Whole、End、Filter、Review，physical-hardzero322 下的 Shortfilter、Review，physical-subarc320/Subarc.md，physical-coldgap319 下的 Spectrum、Nodes，physical-plateau313 下的 Odd、Cold、Disk、Operator，physical-longangle310/Pressure.md 及 physical-rootmarks308 下的 Thermal、Transfer。2026-12-14 目录用 physical-cut109/LATTICE.md、physical-additive106/README.md、physical-rigid103/POWER.md、physical-flataudit103/TRIANGLE.md。2026-12-13 目录用 physical-shift87/SECOND.md。

运行 `python3 -IB threecheck.py`。标准库有理数复算通过 46 组有限群抽取、180 组第一张网、900 组第二张网与回普通切口、4,860 组小角辅助读数和 256 组平方根三角不等式。第二张网含 45 组 \(q=2\)，38 组 \(U<2\)，900 组恢复后两根空间横移都非整周。有限复算不验证极限谱、解析算子或原 Wilson 前件。
