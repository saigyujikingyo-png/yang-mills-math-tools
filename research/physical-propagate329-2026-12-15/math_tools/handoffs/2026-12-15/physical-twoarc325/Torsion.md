# 一根横向真整数的任意实角与斜空间的去缝

2026-12-31。条件推导，沿 [#323 Whole](../physical-allarc323/Whole.md) 和 [#322 Audit](../physical-hardzero322/Audit.md) 的普通 S1 同史。固定充分大的峰参数 \(m\)，保留四维各向同性基本表示 \(SU(2)\) Wilson 原格的完整 Gauss 迹、真平移、整数重数、整步正核、斜切同奇偶层和实际四体积乘同一密度的减法。每个有限菜单先固定相容有理数据、分母与偶步，按原限序加细、扩盒、取同一实表，最后升物理层。

设 \(a=A(1)\to a_*=1/m,\ b=P(\infty,\infty,1,1),\ \Delta=a-b,\ T\Delta\to D\in[0,\infty]\)，沿 [#319 Spectrum (4)、(12)](../physical-coldgap319/Spectrum.md) 的同一子列。\(h\) 是各形状共用的平台。有限支记
\[
 E(t)=\sum_{j=1}^{J}e^{-t(D+u_j)} .
\]
发散支令 \(J=0,\ E=0\)。\(Y/T=\tau\) 在正紧段，\(x=1+v/T\)，\(v\) 在有界实段。记 \(e(s)=\exp(2\pi i s)\)，\(k_i,\ell_i\) 分别为 \(Y\) 轴和一根单位轴 \(z\) 上的真整数。对每个固定 \(\epsilon>0\)，有
\[
 \boxed{\displaystyle
 \sup_{\substack{Y\|\theta\|_{\mathbb R/\mathbb Z}\ge1+\epsilon\\
                  \omega\in\mathbb R/\mathbb Z}}
 \left|e^{-aY}\left[\sum_i e^{x\mu_i(Y)}e(\theta k_i+\omega\ell_i)-h\right]
       -e^{v\tau a_*}E(\tau)\right|=o(1).}                         \tag{T1}
\]
两角都可逐层移动。没有横角例外。关键在下面的斜空间估计，它同时处理有理节点的 \(q\omega\) 和三处换基的 \(f\omega\)。

## 1　保留空间缝，再消去时间缝

记 \(Z_g^\psi(U,S;\beta)\) 为热时 \(U\)，空间周期列
\[
 C=(S,0,\psi),\qquad B=(0,g,0),\qquad Z=(0,0,1)
\]
的迹。时间缝为列坐标 \(\beta=(\beta_1,\beta_2,\beta_3)\)，即位移 \(\beta_1C+\beta_2B+\beta_3Z\)。先用有理参数，固定 \(g=1\)，省略下标。对 \(U,S\ge1+\eta\)、\(P=US\)、\(P/T\) 在正紧段，\(\eta>0\) 固定，**一致于空间缝和时间缝**有
\[
 \begin{split}
 e^{-aP}[Z^\psi(U,S;\beta)-h]&=E(P/T)+o(1),\\
 M^\psi(U,S):=e^{-aP}\sum_{\mathbf p_i\ne0}e^{U\nu_i}&=o(1).
 \end{split}                                                       \tag{T2}
\]
这里 \((\nu_i,\mathbf p_i)\) 是该斜空间自身的热指数与三个列整数。下文对原问题的实角取限只在普通空间上做。

**列整数。** 按 #322 Audit §2 的论证，在固定有理形状的任一有限谱窗上，沿 [#308 Transfer (5)–(6)](../physical-rootmarks308/Transfer.md) 逆行到单位截面。所需矩阵为 \(\operatorname{diag}(S,g,1)(I+\psi e_{31})\)，其中 \(e_{31}\) 为矩阵单位。非零有理剪切由正对角矩阵共轭 [#308 Transport (G4)](../physical-rootmarks308/Transport.md) 的单位剪切或其逆得到。沿途保持每个有限群的列角色。逆行目标窗有限且与平移群阶无关，故在整除链上，单位截面的有限整数清单最终可由角色逐个区分。角色重数相容即给原窗的真列整数。路径常数可依赖该形状，下文只用与形状无关的 [#313 Odd (O1)](../physical-plateau313/Odd.md) 和 [#103 POWER (1)](../../2026-12-14/physical-rigid103/POWER.md)。两式都在固定空间用真实正核、平移和计重，适用于这三个列整数。

**无时间缝。** 取有理 \(0<s_0<1\) 使 \(s_0(1+\eta)>1+\eta/2\)。对 \(s\in[s_0,2]\)，将 \(S\) 作热时，原空间缝成为普通矩形上沿 \(z\) 的一次时间缝。于是
\[
 F(s):=e^{-asP}[Z^\psi(sU,S;0)-h]
 =e^{-asP}[Z^0(S,sU;(0,0,\psi))-h]
 =E(sP/T)+o(1).                                                  \tag{T3}
\]
发散支用 [#319 Nodes (R3)](../physical-coldgap319/Nodes.md)，上端为 \(Ce^{-\kappa\Delta sP}\)。有限支用 Spectrum (16) 的全体非零标记版。其证明在紧截面用全部非零标记的统一归首间隔及一时权，在发散截面用 (5) 及 O1，三者都控制三个坐标的并。若 \(S\to\infty\) 用热时指数衰减，若 \(sU\to\infty\) 用空间发散的统一小量。故去缝的 \(e^{-bsP}\) 归一误差趋零。无缝项由 Spectrum §5 的半缝二分和 (4) 给出 \(\sum_j e^{-(sP/T)u_j}+o(1)\)，乘回 \(e^{-\Delta sP}\) 即得 (T3)。这些结论适用于移动的 \(s\)。

**用正二差计根。** 令 \(N=\lceil P\rceil,\ d=1/(2N)\)，在同一斜空间上置
\[
 \delta_i=aP-U\nu_i,\qquad w_i=(e^{dU\nu_i}-1)^2,\qquad
 w_*=(e^{a_*/2}-1)^2>0 .
\]
在 \(s_0\le s\le1\)，精确消去三个读数的 \(h\) 得
\[
 \begin{split}
 Q(s)&=F(s)-2e^{adP}F(s+d)+e^{2adP}F(s+2d)\\
     &=\sum_i w_i e^{-s\delta_i}=w_* E(sP/T)+o(1).
 \end{split}                                                       \tag{T4}
\]
当 \(\delta_i\le aP/2\) 时 \(w_i\ge c_m>0\)。于是 \(Q(1)=O(1)\) 给 \(\inf_i\delta_i\ge-C\)，没有先假设斜空间的首指数等于普通首指数。

任一固定实 \(K\) 下，晚层 \(\delta_i\le K\) 的根至多 \(J\) 份。发散支直接用 \(Q(1)=o(1)\)。有限支若有 \(J+1\) 份，沿子列取 \(P/T\to\rho\)，使这 \(J+1\) 个 \(\delta_i\) 有有限极限 \(d_i'\)，相应 \(w_i\to w_*\)。置 \(h_0=(1-s_0)/(2J)\)，将 (T4) 在 \(s_0+l h_0,\ 0\le l\le2J\) 的等式按多项式系数组合。对每个次数至多 \(2J\)、在正半轴非负的 \(R\)，由其余项非负有
\[
 \sum_{i=1}^{J+1}e^{-s_0d_i'} R(e^{-h_0d_i'})
 \ \le\ \sum_{j=1}^J e^{-s_0c_j}R(e^{-h_0c_j}),\qquad
 c_j=\rho(D+u_j).                                                \tag{T5}
\]
先取 \(R(z)=\prod_{c}(z-e^{-h_0c})^2\)，积遍不同的 \(c_j\)，得每个 \(d_i'\) 都属于这组数。再逐次省去一个不同值对应的因子，即得该值在左边的重数至多为右边重数。相加矛盾。这里的多项式只组合已经扣过平台的有限读数。

**非零标记。** 若有一份 \(\mathbf p_i\ne0,\ \delta_i\le K\)，令 \(\delta_{\min}=\min_i\delta_i\)。POWER 给 \(j=1,\ldots,J+1\) 各一份标记 \(j\mathbf p_i\) 的根满足
\[
 \delta^{(j)}\le\delta_{\min}+j^2(\delta_i-\delta_{\min})
          \le K+(J+1)^2(K+C).
\]
因为 \(\delta_i-\delta_{\min}=U(\max\nu-\nu_i)\)，这里对整个能量差乘同一个 \(U\)，即使 \(U\to\infty\) 也成立。这些标记互异，违反刚证的固定窗份数上端。因此 \(\inf_{\mathbf p_i\ne0}\delta_i\to\infty\)。

对于 \(K<\delta_i\le aP/2\)，(T4) 给 \(\sum e^{-\delta_i}\le C e^{-(1-s_0)K}Q(s_0)\)。对于 \(\delta_i>aP/2\) 只数非零标记，先在热时 \(s_0 U\) 用 O1，步长 \(s_0Ud\)、乘子一。三次读数由 (T3) 控制，故
\[
 \sum_{\mathbf p_i\ne0}e^{-s_0\delta_i}\le C(1+P)^4,\qquad
 \sum_{\substack{\mathbf p_i\ne0\\\delta_i>aP/2}}e^{-\delta_i}
 \le C(1+P)^4 e^{-(1-s_0)aP/2}.
\]
先升物理层再送 \(K\to\infty\) 得 \(M^\psi=o(1)\)。任意时间缝带来的归一误差至多 \(2M^\psi\)，由 (T3) 得 (T2)。整个论证沿任一候选坏列进行，常数和小量均不要求 \(\psi\) 的分母上端。

## 2　两个换基中的实际横移

坐标按 \(x,Y,y,z\) 排列。记
\[
 E_0=(x,Y\theta,0,\omega),\quad F_0=(0,Y,0,0),\quad
 G=(0,0,y,0),\quad Z=(0,0,0,1).
\]

**第一张网。** 在 \(\theta=p/q,\ (p,q)=1\) 处取 \(jp+nq=1\)。将前两列改成
\[
 A=jE_0+nF_0=(jx,Y/q,0,j\omega),\qquad
 C=qE_0-pF_0=(qx,0,0,q\omega).
\]
行列式为 \(-1\)，以 \(Y\) 轴作时间，时间缝恰为 \(jC/q\)。在 \(y=1\) 原迹等于
\[
                    Z^{q\omega}(Y/q,qx;(j/q,0,0)).                \tag{T6}
\]
故对固定 \(d_0>1,\ 2\le q\le Y/d_0\)，即使 \(x\) 在 \([9/10,11/10]\) 移动，以 \(e^{-axY}\) 归一的扣平台值仍为 \(E(x\tau)+o(1)\)。在 (T1) 的 \(x\) 范围乘回 \(e^{a(x-1)Y}\) 得所需主项。若把 \(q\omega\) 改成模一代表元，也需相应更改时间缝的第三个列系数。

**形变端点。** 以下把 \(\theta\) 换成移位节点 \(\eta'\)。用 Whole §2 的 \(M_t=\left(\begin{smallmatrix}1&t\\t&1\end{smallmatrix}\right)\) 只作用于前两行，保留 \(z\) 分量。沿旁观轴 \(y\) 读 \(D_y(t)\)，将 \(G\) 换成 \(W=G+F_t/2\) 得 \(D'_y(t)\)。取整数 \(c,d,f,n\) 满足 \(cn-df=1,\ r=f\eta'+n>0\)，置 \(t=-fx/(Yr)\)。有
\[
 \begin{gathered}
 A=cE_t+dF_t=(X,s',0,c\omega),\qquad C=fE_t+nF_t=(0,L,0,f\omega),\\
 X=x/r,\quad L=Yr(1-t^2),\quad F_t=-fA+cC,\quad
 \gamma=s'/L,\quad c-f\gamma=Y/L .
 \end{gathered}
\]
若 \(f\omega\notin\mathbb Z\)，空间格中投影为 \((L,0)\) 的向量，其 \(z\) 坐标模一恒为 \(f\omega\)。在保留这两个投影周期时，不能靠整换基直接将此空间变为矩形。

当 \(f\) 奇，将 \((A,C,W)\) 改成 \((B,C,2G)\)，其中
\[
 B=W+\tfrac{f+1}{2}A=G+\tfrac12 A+\tfrac c2 C,\qquad
 2G=2W+fA-cC .
\]
变换行列式为一。因此两次时间缝的**列坐标**分别给出
\[
 \begin{split}
 D_y(t)&=Z_y^{f\omega}\big(X,L;(\gamma,0,Y\omega/L)\big),\\
 D'_y(t)&=Z_{2y}^{f\omega}
    \big(X/2,L;((\gamma+c)/2,1/2,Y\omega/(2L))\big).
 \end{split}                                                       \tag{T7}
\]
确实 \(B_z=c(f+1)\omega/2\)，须扣除 \((\gamma+c)f\omega/2\) 才是第三个列系数。若将 \(A\) 改成 \(A+j C\)，两式的第一系数分别增加 \(j,\ j(1+f)/2\)，第三系数不变。若将 \(C\) 改成 \(C-jZ\)，两式各自的第三系数增加 \(j\) 倍该式第一系数。两张表实际体积均为 \(XLy=xY(1-t^2)y\)。

用 Whole (W3) 的同三个端点，\(X\ge2-o(1),\ L\to\infty,\ Yt^2=o(1)\)。由 (T2)、(T7) 有
\[
 e^{-aY}(D_1(t)-h)
   =e^{a(XL-Y)}\big[E(XL/T)+o(1)\big]=e^{v\tau a_*}E(\tau)+o(1).
                                                                    \tag{T8}
\]

**保留半周的上端。** 在 (T7) 第二式 \(U=X/2\) 可能略低于一。取 \(g=2y\in[3/2,2],\ \sigma=\min(U,1),\ \alpha=a+C(1-\sigma)\)。由 [#323 End §4 (4)](../physical-allarc323/End.md) 对 \(u,w\ge\sigma\) 的无缝矩形有 \(|Z_g^0(u,w;0)-h|\le C e^{\alpha guw}\)。先在 \(L\) 热时以 O1 控制 \(f\omega\)，再在斜空间的 \(U\) 热时以 O1 控制 (T7) 的时间缝。具体取 \(N'=\lceil Y\rceil\)，每方向查询相对倍数 \(1+i/(2N')\)，\(0\le i\le2\)。两方向共九个无缝读数，面积指数最多改变 \(O(1)\)，每次二差精确消去 \(h\)。得到
\[
 |D'_y(t)-h|\le C(1+Y)^8 e^{\alpha gUL}\le e^{ayY+o(Y)} .
\]
这里只需 \(1-\sigma=o(1)\)。在 \(D_{1/2}(t)\) 可用全迹，先去时间缝，再以 \(L\) 为时间去 \(f\omega\)，End §4 的 \(g=1/2\) 矩形上端和 \(\log(2+h)=O(Y)\) 给 \(D_{1/2}(t)\le e^{CY}\)。

## 3　传回原角

只核对 [#323 Grid](../physical-allarc323/Grid.md) 和 Whole §§2–4 所需的改变。

1. 若有失败列，可在每层先将 \(x,Y,\theta,\omega\) 取有理，固定略小的 \(\epsilon\)。先在原矩形上用绝对可和逼近两角，再固定有理周数按 Transfer (6) 的有限角色实径配对及稍短时迹逼近长度和热时。可使归一读数的变化及 \(T|x'-x|+|Y'-Y|\) 同时为 \(o(1)\)。无需斜空间随 \(\psi\) 的连续性。
2. 在固定该层 \(\omega\) 后，按 \(k\) 合并的 Fourier 系数可为复数。[#322 Shortfilter (5)–(7)](../physical-hardzero322/Shortfilter.md) 取全零窗，中心扣 \(h\) 后仍给 Grid (G1) 的绝对和及高斯尾，因为窗内 \(e(\omega\ell_i)=1\)。反射时两角同时变号取共轭。(T6) 给 (G2)，故同一正规族论证将失败转移到 (G4) 的 \(\eta'\)，保持本层横角不动。特别 \(\eta'\sqrt Y\to\infty\)，可用 (W3)。
3. 在 \(t=0\)，上一步给 \(|D_1(0)-h|\le C e^{aY}\)，[#320 Sign (S4)](../physical-subarc320/Sign.md) 已含两个角，给其余两项上端。另三点由 §2 解决。因此 [#323 Filter (1)–(3)](../physical-allarc323/Filter.md) 在四点同用，得到 (W6) 的去平台函数 \(H\)。
4. 写 \(\eta'+x/Y=l_0/j,\ a'l_0+b'j=1\)。斜坐标 \(u=x'+Y',\ v'=Y'-x'\) 上的列 \(a'E_t+b'F_t,-jE_t+l_0F_t\) 连同 \(z\) 分量为
\[
 ((1+t)Y/j,(1-t)\phi\,2jx,a'\omega),\qquad
 (0,(1-t)2jx,-j\omega).
\]
这里 \(\phi\) 为固定有理数，\(F_t/2\) 的列系数恒为 \((j/2,a'/2,0)\)。这恰是 #322 Audit §2 的联合相对盘，横移在形变中固定。无插入行给与分母无关的指数率，有插入行只用可依赖分母的几何界。对每个 \(l/R,\ R=8\lceil Y\rceil\) 仍只插一次 \(F_t/2\)。两角色的行列式相乘为总行，故可用同一个归一常数构造 [#313 Operator (N1)](../physical-plateau313/Operator.md) 的两个收缩算子。由此 [#323 Review §5](../physical-allarc323/Review.md) 的比较误差在 (W3) 下为 \(o(1)\)。

令 \(E_Y=e^{v\tau a_*}E(\tau)\)。以 \((t_-,0,t_1)\) 比较，由 (T8) 得 \(H(0)\le E_Y+o(1)\)。再以 \((0,t_1,t_2)\) 比较得
\[
 E_Y\le (1-t_1/t_2)H(0)+(t_1/t_2)E_Y+o(1).
\]
首权有固定正下端，故 \(H(0)=E_Y+o(1)\)。这否定失败列，证明 (T1)，同时覆盖 \(D=\infty\) 的零主项。

## 4　能从横角反演得到什么

删去 [#322 Review (R1)](../physical-hardzero322/Review.md) 的真实平台副本和有限支的 \(J\) 份真实有限能量根，两批均为三整数全零。对余谱 \(\mathcal B\)，(T1) 给
\[
 \sup_{Y\|\theta\|\ge1+\epsilon,\ l\in\mathbb Z}
 \left|e^{-aY}\sum_{i\in\mathcal B:\,\ell_i=l}e^{x\mu_i(Y)}e(\theta k_i)\right|
 =o(1).
\]
逐行用横角积分即可。把条件换成任意单个横余类 \(\ell_i\equiv l\bmod q\) 也成立，可任取移动的 \(q\)，因为投影是归一的有限平均。没有将误差对所有横向行求和，因而不推出 [#322 Combine](../physical-hardzero322/Combine.md) 在全余谱上的总变差版。这里只处理一根单位横轴，另一根用于旁观热时。未验证同史物理前件，也未推出全相或质量隙结论。

## 5　有限复算

在本目录运行 `python3 -IB torsioncheck.py`。标准库有理数检查 378 组 (T6)、486 组 (T7) 和 54 组斜轴坐标，其中 (T7) 含 360 组 \(f\omega\notin\mathbb Z\)、162 组 \(X/2<1\)。另核 162 组带 \(10^{300}\) 份形式零根的 (T4) 和 2,900 组多重集的 (T5) 排除，其中 576 组左侧支撑包含于右侧支撑，须检验重数。合计 3,980 组。有限复算不验证渐近谱输入及解析算子。

