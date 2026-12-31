# 保留两根真横整数的纵向 Shannon 熵

2026-12-31。条件推导。引用目录均在 `math_tools/handoffs/2026-12-15` 下。沿 #326 `physical-diaglaw326/Twist.md` §1、`Global.md` (G1)–(G2) 和 `Sharp.md` §6 的同一普通 S1 历史、P1 全零近零堆积反设和峰列。固定充分大的 \(m\)，\(a=A(1)\to 1/m\)，\(Y/T\) 在固定正紧段，\(x=1+v/T,\ |v|\le v_0\)。四维各向同性基本表示 \(SU(2)\) Wilson 原格保持正边概率 Haar、逆边取逆、每个正面一次原 Wilson 权，真实时间键、完整 Gauss 迹、通量、指定支撑相、真平移、整数重数、普通整步及斜切同奇偶层两步正核、半面高斯和实际四体积共同减法不变。各有限菜单先对齐有理形状、分母、整步和偶步，按原提取加细、扩盒，取得同层实表，最后升层。

只删 #322 Review (R1) 的真平台批 \(I\) 和 #325 One (L1) 的全零批 \(X_0\)。以 \(e^{-x(aY-\mu_i(Y))}\) 加权，三整数 \((k,\ell)\in\mathbb Z\times\mathbb Z^2\) 的余表记为 \(p^\circ(k,\ell)\)，横行质量 \(m_\ell=\sum_kp^\circ(k,\ell)\)，\(M=\sum_\ell m_\ell=O(1)\)。对 \(m_\ell>0\) 记 \(P_\ell(k)=p^\circ(k,\ell)/m_\ell,\ H_\ell=-\sum_k P_\ell(k)\log P_\ell(k)\)。空行不计。用自然对数，允许 \(H_\ell=+\infty\)。

**结论。** 取 \(e(t)=\exp(2\pi i t)\)，在 \(y=k/Y\) 的尺度定义
\[
 \mathcal B=\{f\ge0:\ \int_{\mathbb R}f=1,\quad
     \operatorname{supp}\widehat f\subset[-1,1]\},\qquad
 \widehat f(s)=\int f(y)e(sy)\,dy,\qquad
 A=\inf_{f\in\mathcal B} h(f),\quad h(f)=-\int f\log f .
\]
用真物理动量 \(2\pi k/Y\) 和相位 \(\exp(isp)\) 时同样带限于 \([-1,1]\)，相应的微分熵常数为 \(A+\log(2\pi)\)。令 \(L=\log Y\)，有
\[
 \boxed{\quad
 \sum_\ell m_\ell[\log Y+A-H_\ell]_+
       \le {3M\log L+O(1)\over L},\qquad
 0.52693303<A\le \tfrac12\log(\pi e/2)<0.726 .
 \quad}                                                         \tag{E1}
\]
只用固定窗 (G2)，第一式右端可写成 \(o(1)\)。因此只要 \(\liminf M>0\)，按 \(p^\circ/M\) 取条件熵即得
\[
        H(k\mid\ell)\ \ge\ \log Y+A-(3\log L+O(1))/L .
\]
(E1) 也允许逐层选任何横事件，归一后的误差要除以所选质量。没有要求每一行都带有固定正质量。\(A\) 为仅使用正性和 (G2) 时的锐常数，第 2–4 节给有限维逼近、显式增益、可达性及锐性范围。

在 #323 `physical-allarc323/Band.md` (B1)–(B2) 的原下穿提取上，\(M\) 确有正下端。沿任一候选零质量子列再取 \(Y/T\to\tau\)，在 \(V=\mu/T<0\) 的紧区间内部包住 (B2) 的正质量点 \(\tau s_-<0\)。新删的 \(X_0\) 满足 \(V\ge aY/T-(\log Y-O(1))/T>0\)，故一时在此区间保留至少 (B2) 的下极限质量。变到 \(x\) 只乘 \(e^{v(V-aY/T)}\)，在该区间一致有正下端。

## 1　同一圆周上按总误差修复非负性

以下引理只用正表。设 \(\chi\) 是实偶光滑窗，\(\chi(0)=1\)，在 \(|s|\ge B\) 为零，\(1<B\le2\)。记 \(W(\theta)=\sum_n\chi(Y(\theta+n))\)，
\[
  \Delta=\|(1-W)\widehat p^\circ\|_{\mathrm A(\mathbb T^3)}
\]
为所有三整数系数的绝对和。对任意整数 \(N\ge2\) 取
\[
 q=\lfloor NY/B\rfloor,\qquad Q=q/Y,\qquad
 A_N=\log N-\max_{F}\int_0^1 F\log F .
\]
最大化取所有非负、均值一、次数 \(<N\) 的实三角多项式。此集紧，因为 Fourier 系数模至多一。对充分大 \(Y\)，有
\[
 \boxed{\quad
 \sum_\ell m_\ell[\log Y+A_N+\log(Q/N)-H_\ell]_+
   \le E\log(eYM Q/E),\qquad
 0\le E\le\min\{M,C M^{1/3}(\Delta+M/Y)^{2/3}\}.
 \quad}                                                        \tag{E2}
\]
零质量和 \(E=0\) 时右侧读零。常数独立于 \(N\)、窗的导数及横行数。

**折叠。** 圆周长 \(Q\)，积分用长度测度。将 \(P_\ell\) 先折到模 \(q\)，再把第 \(b\) 格的概率均铺在 \([b/Y,(b+1)/Y)\)，所得密度为 \(u_\ell\)。另设
\[
 g_\ell(z)={1\over Q}\sum_{|j|<N}
       \chi(j/Q)\left(\sum_kP_\ell(k)e(jk/q)\right)e(-jz/Q).
\]
它实值、积分一，频率模至多二。因 \(BQ\le N\)，在 \(b/Y\) 处的 \(g_\ell/Y\) 正是乘窗后该行系数折到模 \(q\) 的结果，按 \(P_\ell\) 的归一读。端点 \(BQ=N\) 时 \(\chi(\pm B)=0\)。于是若 \(d_\ell\) 是这两种格概率的绝对差之和，则 \(\sum m_\ell d_\ell\le\Delta\)。

固定 Fourier 变换在 \([-2,2]\) 为一的 Schwartz 核，周期化后与 \(g_\ell\) 卷积仍为 \(g_\ell\)。所以 \(\|g_\ell^{(j)}\|_1\le C_j\|g_\ell\|_1\)，与圆周长无关。将 \(g_\ell\) 换成格左端值的阶梯函数只付 \(C\|g_\ell\|_1/Y\)。移项得
\[
 \sum m_\ell\|g_\ell\|_1\ll M+\Delta,\qquad
 \sum m_\ell\|g_\ell-u_\ell\|_1\ll\Delta+M/Y .                   \tag{E3}
\]

**正性修复。** 先设 \(0<\epsilon=(\Delta+M/Y)/M\le1\)。把圆周等分为 \(\lceil Q\rceil\) 段 \(I\)，每段长在 \([1/2,1]\)。记中心 \(c_I\)，\(a_{\ell I}=\max_I(g_\ell)_-\)。令 \(b=\epsilon^{1/3}/4\)，\(I^*\) 向两侧各扩 \(b\)。在负部最大点两侧对称平均，Taylor 余项给
\[
 a_{\ell I}\le {1\over2b}\int_{I^*}(g_\ell)_-
            +{b^2\over6}\sup_{I^*}|g_\ell''|.
\]
这些区间重叠数有界，且 \(\sum_I\sup_{I^*}|g_\ell''|\ll\|g_\ell''\|_1+\|g_\ell'''\|_1\)，由各段上平均值和导数积分即得。故 (E3) 给
\[
             \sum_{\ell,I}m_\ell a_{\ell I}\ll M\epsilon^{2/3}.
\]
取 \(\operatorname{sinc}(t)=\sin(\pi t)/(\pi t)\)，\(K=(\pi/2)^2\operatorname{sinc}^2\)。它非负，在 \([-1/2,1/2]\) 至少一，带宽一。记 \(K_Q\) 为其周期化。把
\(g_\ell+\sum_I a_{\ell I} K_Q(\cdot-c_I)\)
除以积分 \(1+s_\ell\)，其中 \(s_\ell=(\pi/2)^2\sum_I a_{\ell I}\)，得非负概率密度 \(f_\ell\)。它的次数仍 \(<N\)，因为 \(Q<N\)。记
\[
 t_\ell=\tfrac12\|f_\ell-u_\ell\|_1
       \le \tfrac12\|g_\ell-u_\ell\|_1+s_\ell,\qquad
 E=\sum_\ell m_\ell t_\ell .
\]
则 \(E\) 满足 (E2) 的上端。若 \(\epsilon>1\)，直接取各行 \(f_\ell=1/Q\)，仍有相同上端。

**熵。** 写 \(\eta(z)=-z\log z,\ \eta(0)=0\)。在 \(u_\ell\le Y\) 上，删去 \(u_\ell-\min(u_\ell,f_\ell)\) 引起的熵增加至多 \((1+\log Y)t_\ell\)，由 \(\eta'\ge-1-\log Y\)。再加上 \(f_\ell-\min(u_\ell,f_\ell)\)，由 \(\eta\) 次可加和 Jensen，至多增加 \(t_\ell\log(Q/t_\ell)\)。故
\[
 H_\ell\ge H(k\bmod q\mid\ell\text{ 取本行})
   =\log Y+h(u_\ell)
   \ge\log Y+A_N+\log(Q/N)-t_\ell\log(eYQ/t_\ell).
\]
最后用了 \(Qf_\ell(Q\cdot)\) 是 \(A_N\) 的准许多项式。乘 \(m_\ell\) 后用凹性即为 (E2)。误差在整个证明中都按横行实重合计。

## 2　有限圆周与实线的最优常数

有以下每个 \(N\) 都可用的双侧式
\[
             \boxed{\qquad A_N<A\le A_N+4/\sqrt N .\qquad}      \tag{E4}
\]
先将 \(f\in\mathcal B\) 折到长 \(N\) 的圆上。Fourier 系数是 \(\widehat f(j/N)/N\)，在 \(|j|\ge N\) 消失，包括两端点。因此折叠给准许的非负三角多项式，等分 \(N\) 点取均值又得折后密度至多一，故 \(f\le1\)。合并平移副本只减熵，得 \(h(f)\ge A_N\)。

反向取一只极小熵的圆密度 \(q_N(z)=F(z/N)/N\)，在实线上按周期延拓。令
\[
 J(t)=\tfrac34\operatorname{sinc}^4(t/2),\qquad
 W_R=\mathbf1_{[-1/2,1/2]}*(R J(R\,\cdot)),\qquad R\ge1 .
\]
三角形核 \((1-|s|)_+\) 是 \(\operatorname{sinc}^2\) 的 Fourier 变换，故由 Parseval，\(J\) 积分一、带宽一。于是 \(W_R\) 非负、带宽 \(R\)、所有整数平移之和为一，且
\[
                 h(W_R)\le 4/R .                               \tag{E5}
\]
确实 \(D(t)=\int_t^\infty J\le\min(1/2,4/(\pi^4 t^3))\) 对 \(t>0\) 成立。窗内用 \(\eta(w)\le1-w\)，窗外用 \(\eta(w)\le\sqrt w\)，得
\(h(W_R)\le(2/R)\int_0^\infty(D+\sqrt D)<4/R\)，在一处分段即可。

对任一 \(b\in[0,N]\)，\(q_N(z)W_R((z-b)/N)\) 是实线概率密度，折回仍为 \(q_N\)。熵为
\[
                 A_N+\int_{\mathbb R}q_N(z)\eta(W_R((z-b)/N))\,dz.
\]
后一项对 \(b\) 均匀平均恰为 \(h(W_R)\)。取不超过平均的平移。乘积带宽至多 \(\lambda=(N-1+R)/N\)，把随机变量乘 \(\lambda\) 就在 \(\mathcal B\) 内，微分熵只加 \(\log\lambda\)。取 \(R=2\sqrt N\) 得 (E4) 的上侧。此证不需要极小多项式的质量在某个预选圆弧上集中。

**极小元存在。** 取极小化列 \(f_j\)。由 \(h(f_j)\ge-\log\|f_j\|_\infty\)，可平移使 \(f_j(0)\) 统一有正下端。带限和 \(|\widehat f_j|\le1\) 给局部一致收敛的子列，极限 \(f\) 质量 \(m_0\in(0,1]\)，按分布测试仍带限。对 \(w(z)=\operatorname{sinc}^2(z/R)\)，将 \(f_j\) 分成 \(wf_j,(1-w)f_j\)，两份带宽至多 \(1+1/R\)。按各自质量归一并伸缩，再按两份展开熵，得
\[
 h(f_j)\ge A-\log(1+1/R)
       +h_2\big(\textstyle\int w f_j\big)-\int f_j h_2(w),
 \qquad h_2(t)=\eta(t)+\eta(1-t).
\]
固定 \(R\) 后两只测试函数 \(w,h_2(w)\) 均在无穷远消失。先让 \(j\to\infty\)，再令 \(R\to\infty\)，得 \(0\ge h_2(m_0)\)，所以 \(m_0=1\)。于是子列一范数收敛，Fatou 给 \(h(f)=A\)。极小元的 Fourier 反演是非零整函数，实轴上几乎处处为正。折到任一有限圆周必严格减熵，证完 (E4) 左侧。

上端的简短试函数为 \(g(t)=\sqrt2\sin(\pi t)\mathbf1_{[0,1]}\)，\(f=|\widehat g|^2\in\mathcal B\)。由 Plancherel 及两端零值，\(\int z^2f(z)\,dz=\|g'\|_2^2/(4\pi^2)=1/4\)。与方差 \(1/4\) 的居中高斯作相对熵比较即给 (E1) 上端。

## 3　有限极值，三次多项式给出 \(0.52693303\) 以上的增益

写 \(d=N-1,\ z=e(u)\)。极大化 \(\int F\log F\) 时必有
\[
 F(u)=\frac{|P(z)|^2}{Z},\qquad
 P(z)=\prod_{a=1}^d(1-\zeta_a z)=\sum_{j=0}^d b_j z^j,\qquad
 |\zeta_a|=1,\qquad Z=\sum_j|b_j|^2 .
\]
的确，按实次数给 \(F\) 乘适当的 \(z\) 幂，非圆根成互逆共轭对，圆根重数为偶数。提尽圆根模方后为 \(F=R\,S\)，\(R\) 是 \(r\) 个圆因子的模方，\(S>0\) 次数至多 \(d-r\)。若 \(r<d\)，可将 \(S\) 改为 \(S\pm\epsilon(\cos(2\pi u)-c)\)，选 \(c\) 使两式乘 \(R\) 后均值不变。充分小 \(\epsilon>0\) 保正，严格凸性排除最大值。

设 \(c_j=\sum_l b_{l+j}\overline{b_l},\ p_j=\sum_a\zeta_a^j\)，则
\[
        \int F\log F=-\log Z-\frac2Z
                 \Re\sum_{j=1}^d \frac{\overline{c_j}p_j}{j}.      \tag{E6}
\]
将各圆因子先缩半径到 \(\rho<1\)，展开其对数并令 \(\rho\uparrow1\) 即得。每个对数在其零点附近由常数加 \(2|\log|u-u_0||\) 控制。这里仅在对数内缩半径。因 \(Z\ge1\)，(E6) 也给每个 \(A_N\) 的有限参数算法。对各个相位用逐次加细的网格，并在每格用区间估计包住右式，误差趋零。结合 (E4) 可任意精度夹住 \(A\)。

* \(N=2\) 直接给 \(A_2=\log4-1\)。
* \(N=3\) 平移后两根共轭，\(F=(\cos(2\pi u)-a)^2/D\)，其中 \(|a|\le1,\ D=a^2+1/2\)。式 (E6) 为 \(3-1/D-\log(4D)\)，在 \(D=1\) 最大。故 \(A_3=\log12-2\)。
* \(N=4\) 平移后 \(\prod\zeta_a=1\)，令 \(s=\sum\zeta_a,\ r=|s|\le3\)。于是
\[
\begin{split}
 P&=1-sz+\bar s z^2-z^3,\qquad Z=2(1+r^2),\\
 (c_1,c_2,c_3)&=(-2s-\bar s^2,2\bar s,-1),\\
 (p_1,p_2,p_3)&=(s,s^2-2\bar s,s^3-3r^2+3).
\end{split}
\]
(E6) 右侧以 \(\Re s^3\le r^3\) 上控，每个 \(r\in[0,3]\) 均可取 \((1,e(u),e(-u))\)，使 \(1+2\cos(2\pi u)=r\)。故恰需最大化
\[
   D_4(r)=-\log(2+2r^2)+\frac{1+3r^2+r^3/3}{1+r^2},
   \qquad D_4'(r)=\frac{r(r^3-6r^2+3r+6)}{3(1+r^2)^2}.
\]
括号内三次式在 \([0,3]\) 先增后减，唯一零点 \(r_*\in(3/2,8/5)\)。结果为
\[
        A_4=\log4-D_4(r_*)\in(0.52693303,0.52693304).             \tag{E7}
\]
十进制端点由配套脚本用分数、二分和对数级数余项核验。这里 \(N\) 指因子多项式的系数个数，模数 \(q\) 仍随 \(Y\) 增大。

## 4　应用到原表和常数的锐性

取 \(N=\lceil Y\rceil\)，则 \(Q/N=B^{-1}+O(1/(NY))\)。用 (E4) 及 (E2)，(E1) 左侧至多为 \(M(4/\sqrt N+\log B+O(1/(NY)))+E\log(eYMQ/E)\)。在固定窗 (G2) 取 \(B=1+2\varepsilon\) 时，最后一项为 \(O_\varepsilon(Y^{-c_\varepsilon})\)，这里可减小正指数。先升层再令 \(\varepsilon\downarrow0\) 得无速率结论。

要得 (E1) 的速率，取 \(r=3\log L/L,\ B=1+r+1/L\)，光滑实偶窗在 \(|s|\le1+r\) 为一，在 \(|s|\ge B\) 为零，固定过渡剖面缩放到宽 \(1/L\)。先按 (G2) 取固定大窗，再把两窗之差代入 Sharp (S1)，支撑落在 \(1+r\le |s|\le D\)，各阶导数为 \(O_j(L^j)\)。从 \(F-C\) 换回 \(\widehat p^\circ\) 用 (G1) 及周期窗的 \(\mathrm A\) 范数 \(O(L^2)\)，后者由两次分部积分即得。总计
\[
       \Delta=O(Y^{-\sigma}+Y^{-r}+L^2/Y)=O(L^{-3}).
\]
所以 \(E=O(L^{-2})\)，(E2) 右侧为 \(O(1/L)\)。又 \(\log B\le(3\log L+1)/L\)，即得 (E1)。

**锐性限于抽象输入。** 选第 2 节实线构造中任一固定的伸缩后密度 \(f\)。它为 \(O_f((1+|y|)^{-4})\)。在单一横行取 \(P(k)=\int_{k/Y}^{(k+1)/Y} f(y)\,dy\)。则 \(\widehat P(\theta)\) 精确支撑在 \(\operatorname{dist}(\theta,\mathbb Z)\le1/Y\)。确实 \(g(y)=\int_0^{1/Y} f(y+t)\,dt\) 仍带限，\(Y\sum_n\widehat g(Y(\theta+n))\) 的第 \(k\) 个系数正好为 \(g(k/Y)=P(k)\)。因此每个 (G2) 窗的误差都是零。铺格密度逐点趋于 \(f\)，由上述尾界和 \(\eta(w)\le\sqrt w\) 支配，\(H(P)-\log Y\to h(f)\)。固定 \(N\) 后先升 \(Y\)，再令 \(N\to\infty\)，由 (E4) 的构造知任何更大的统一常数都会失败。没有声称这些概率表来自 Wilson 同史。

**原表趋近等号时的强收敛。** 加用 #320 Full (F1)，设 \(\liminf M>0\) 且 \(H(k\mid\ell)-\log Y\to A\)。令 \(U_\ell(y)=YP_\ell(\lfloor Yy\rfloor)\) 为未折叠的实线密度，\(\mathcal M=\{f\in\mathcal B:h(f)=A\}\) 包含所有平移，则
\[
       \sum_\ell m_\ell\inf_{f\in\mathcal M}\|U_\ell-f\|_1\to0.   \tag{E8}
\]
仍用上述移动窗，改取 \(N=\lceil Y^2\rceil\)，\(Q\asymp Y^2\)，(E2) 的误差仍为 \(O(1/L)\)。由 (F1)，\(\sum m_\ell\int_{|y|>Q/4}U_\ell=o(1)\)，两种归一相差 \(e^{(1-x)aY}=O(1)\)。故将 \(U_\ell\) 换成折叠后的 \(u_\ell\) 并在 \([-Q/2,Q/2)\) 外补零，再换成同样补零的 \(f_\ell\)，加权一范数费用为 \(o(1)\)。

把周期延拓的 \(f_\ell\) 乘 \(W_R(y/Q)\)，\(R=\sqrt Q\)，得实线概率密度 \(v_\ell\)。窗在 \(|y|\le Q/4\) 上为 \(1-O(R^{-3})\)，折回又精确等于 \(f_\ell\)，故 \(\sum m_\ell\|U_\ell-v_\ell\|_1=o(1)\)。熵增加为
\[
 h(v_\ell)-h(f_\ell)=
 \int_{-Q/2}^{Q/2} f_\ell(y)\sum_{j\in\mathbb Z}\eta(W_R(y/Q+j))\,dy .
\]
对 \(|t|\le1/2\)，和式 \(\sum_j\eta(W_R(t+j))\) 一致有界，对 \(|t|\le1/4\) 为 \(O(R^{-3/2})\)。这由 (E5) 的尾界及 \(\eta(w)\le\sqrt w\) 得到，\(|j|\ge2\) 各项至多 \(C(R|j|)^{-3/2}\)。故熵增加的加权和为 \(o(1)\)。

将 \(v_\ell\) 对应的随机变量乘 \(\lambda=(N-1+R)/Q\to1\)，所得密度 \(\tilde v_\ell\in\mathcal B\)。由第 1 节熵比较和趋等前件，\(\sum m_\ell(h(\tilde v_\ell)-A)=o(1)\)。第 2 节的紧性证明说明离 \(\mathcal M\) 一范数距离至少任一固定正数的密度有严格正的熵亏量。故 \(\tilde v_\ell\) 到 \(\mathcal M\) 的加权平均距离趋零。还原伸缩不影响此结论，因为 \(\mathcal M\) 模平移列紧，而伸缩在 \(L^1\) 强连续。具体地，任取一列极小元，先平移取一范数收敛子列，伸缩后与原子列的距离趋零，移回时可相应伸缩平移量。得到 (E8)，无须极小元唯一。

## 5　物理反查和适用边界

沿 #277 `physical-peakrelay277/REDTEAM.md` §2，三类对照须分别核对。

1. 紧 \(U(1)\) 的平坦角和通量可改变横向读数。三色 Maxwell 的纵模 \(E=2\pi/x\)，在 \(x=Y\) 有 \(YE=2\pi\)，固定 \(Y,Z\) 后放长 \(x\) 则 \(YE\to0\)。不能把两种限序混用。
2. Banks–Zaks 或热边界 \(\mathcal N=4\) 若同比放大且固定形状热表有界，则缺少发散热秩前件。积去物质后的正核要另核。
3. 固定短物理周期 \(Z_c=1/T_c\) 后再扩其余三向的三维 Ising 型解禁闭临界，改变了所用形状和限序。

此处没有验证原格物理输入、上游 S1 或堆积反设。结论约束删后热表，不能据此排除平台自身的全零堆积，也未得四维质量隙、真实热根逐份条件律或物理动量紧性。

## 6　有限复算

在本目录执行 `python3 -IB entropycheck.py`，只用标准库，共 5,980 项。

* 有理数核对 48 次三次式二分、3 个对数自变量界、(E7) 端点区间、(E5) 常数和 624 组 \(N=2,3,4\) 圆根公式。对数用 \(t=(x-1)/(x+1)\) 的奇次级数到 63 次，余项上端 \(2t^{65}/(65(1-t^2))\)。
* 浮点核对 21 组 (E6) 积分、4,638 个折叠格点，108 行各查质量、修复后非负性、熵拆分、圆熵下端与合并降熵。36 组加权测试含 \(10^{-12}\) 权的单点横行。另查 64 个整数平移和及 4 个窗熵积分。
* 浮点部分属于有限采样交叉检查。脚本不验证无限维极值、渐近误差、上游物理输入或 Wilson 实现性。
