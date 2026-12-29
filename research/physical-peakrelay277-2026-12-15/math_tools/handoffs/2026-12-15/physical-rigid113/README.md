# 两轴同比放大后留下的整数谱

在 [#110 的带平移剩余表](../physical-cone110/README.md) 上固定 \(Y,Z>0\)。沿用同一群、同一原历史、全 Gauss 谱、四体积共同减法和原来的极限次序。先对每个有限物理前缀加细、扩盒，再在 \(u_n=2^n u_0\) 上取聚点 \(G=\lim(Z_n-h_n)\)。使用 \(X_nJ_n=O(1),\ b_n\to0\)。无严格初值时本稿的 \(w\) 仍可能为零。

在空间 \((x,Y,Z)\) 取纵整数 \(m>0\)、旁观整数 \(h=0\)，按该联合标记内的次序计入全部重数。写
\[
 P_m=2\pi m,\quad
 e_{mi}=\lim_{x\to\infty}xE_{m,0,i}(x),\quad
 D_{mi}=e_{mi}-P_m,\quad
 b_{mi}(x)=x^2 E_{m,0,i}(x)^2-P_m^2 .
\]
由 [K7](../physical-cone110/README.md) 和 [K42](../physical-cone110/EUCLIDEAN.md)，\(xE_i(x)\) 单调非减，允许极限为无穷。下文称 \(e_{mi}<\infty\) 的编号为留下的根。若 \(h\ne0\)，由 K42 全都趋于无穷。记
\[
 w=\lim_{t\to\infty}t^2d(t,Y,Z)=8\,\omega_0\{0\},\qquad
 L_m(u)=\frac{\pi w}{2\zeta(4)}\,u\,\sigma_{-3}(m),\qquad
 \sigma_{-3}(m)=\sum_{r\mid m}r^{-3}.
\]
等式用 [L7](../physical-light112/MEASURE.md) 换 \(u\mapsto u/t\) 后的支配收敛及 K42。零质量原子是长轴的 \(\omega_0\{0\}\)，与原迹二阶导数的零点原子 \(2A_G\) 分开。

与 [#112 有序谱独核 (O2)–(O8)](../physical-orderaudit112/README.md) 对照，本文 \(w\) 等于该页 \(D\)。本文 §1 的双长轴极限和 §3 的普通单点谱为独立复算，(R10) 补充大参数导数。新限制为 §2 的严格锥内序列，§4 的固定平方窗、§5 的严格正余量窗、§6 的短区间和 §7 的反双曲余弦比较。

## 结论

**旁观边的变化可以排除一个非零系数。** §7 在任一有限空间得到 (R19) 的逐根反双曲函数比较，进而证明每张表的 \(w(Y,Z)\) 与两根旁观边都无关。联用[同轮 (S1)–(S3)](../physical-scale113/README.md)，得 \(B(t,Z)-t^2 C_G(Z)=o_Z(t^{-3})\)。这条推论不要求下列三条中的非零性。

1. **即使允许精确光状根，留下的谱若非空，也必须有无穷多个不同的 \(m\)，每个都有一个编号在所有纵长上同时满足**
\[
 \boxed{\quad 0<b_{mi}(x)\le b_{mi}(\infty)\lesssim \log^2 P_m
                                  \quad(0<x<\infty).\quad}       \tag{R1}
\]
这批根严格在锥内。只要求有一个有限的 \(e_{mi}\) 就足以启动，允许 \(w=0\)。证明用到了整数重数。

2. **同一批根可一直比较到无穷长。** 令 \(u_m=P_m/S\)，固定 \(0<c<C\)、\(R>0\)，任取 \(X_S\to\infty\)。记 \(n_m(R)\) 为 \(b_{mi}(\infty)\le R\) 的根数。也可逐编号把这里的 \(\infty\) 换成任取的 \(z_{mi}\in[X_S,\infty]\)。有
\[
 \boxed{\begin{split}
 \sup_{c\le u_m\le C}\big[n_m(R)/S-L_m(u_m)\big]_+&\longrightarrow0,\\
 \frac1S\sum_{c\le u_m\le C}|n_m(R)/S-L_m(u_m)|&\longrightarrow0 .
 \end{split}}                                                     \tag{R2}
\]
在 \(w>0\) 时，对每个固定 \(R>0\)，除 \(o(S)\) 个纵整数外，每个都有至少 \(c' S\) 根在**全部** \(x>0\) 同时满足
\(0\le E_i(x)^2-(P_m/x)^2\le R/x^2\)。取 \(b_{mi}(\infty)\le R\) 的同一批编号即可。本式中的 \(R\) 可任意小且先固定。没有把这批根认作精确光状根。

3. 还可在严格锥内计 \(D=e-P_m\) 为正常数量级的根。固定 \(q\ge1,\ j\bmod q\)，用 \(c_d(j)\) 记 Ramanujan 和。则在 \(u>0,D>0\) 上局部弱收敛
\[
 \boxed{\quad
 \frac1S\sum_{\substack{m>0,\ m\equiv j\ (q)\\ i:e_{mi}<\infty}}
         \delta_{(u_m,D_{mi})}
 \ \longrightarrow\
 \frac{w}{4q}\sum_{d\mid q}\frac{c_d(j)}{d^4}\,du\,dD .
 \quad}                                                           \tag{R3}
\]
所以 \(w>0\) 时，在任一固定正比例的纵整数区间、任一固定远离零的正宽余量窗中，留下的根数与 \(S\) 同阶。与 (R2) 的平方计数相差一幂。两种计数都可缩到宽度远大于 \(S^{1/5}\) 的纵整数区间，见 (R15)。固定严格正余量窗在单个 \(m\) 上至多有 \(O(m^{1/5})\) 根，见 (R18)。下面还给出每个精确 \(m\) 的高能计数。所有这些极限都在已经取好的同一张 \(G\) 上。

## 1　保住非零纵动量的整数重数并得到模变换

令面积 \(Q>0\)，\(x=\sqrt{Q/y}\)，时间 \(yx\)，纵移 \(\theta\) 周。定义
\[
 F_Q(\theta,y)=G^{(\theta,0)}(yx;x,Y,Z)
                  -G(\sqrt Q;\sqrt Q,Y,Z).
\]
用同一面积的方形只为消去角无关的大项。对 \(y>0\)，
\[
 M(y)=2\sum_{m>0,i:e_{mi}<\infty}e^{-y e_{mi}}
     =\lim_{x\to\infty}M_G(yx;x,Y,Z).
\]
右边的 \(M_G\) 计全体三维非零标记。由 K7 按所有联合标记内的次序比较，\(x\ge1\) 时逐项由 \(x=1\) 的热权支配。K42 排除所有非零旁观行。故保留的每个有限窗都是离散整数谱，角差与其导数在 \(y\) 的内紧段可逐项取限。尤其
\[
 M(y)\lesssim 1+y^{-2}\quad(y>0),\qquad
 \limsup_{y\downarrow0}y^2 M(y)\le w .                             \tag{R4}
\]
事实上对每个固定 \(t>0\)，\(M(y)\le M_G(t;t/y,Y,Z)\)。用 [#108 (10)](../../2026-12-14/physical-cusp108/README.md) 先送 \(y\downarrow0\)，再送 \(t\to\infty\)。另外 \(M(y)\) 在大 \(y\) 指数小，因 \(e_{mi}\ge P_m\ge2\pi\)。

由 [K49](../physical-cone110/EXACT.md)，同一面积上的实变换给
\[
 F_Q(\theta,y)=F_Q\left(\frac{\theta}{y^2+\theta^2},
                                     \frac y{y^2+\theta^2}\right).
\]
允许用反射改变余角的符号。对于 \(0<y\le1\)，取 \(\theta^2=y-y^2\) 使右边的纵横比为一。两端与各自无缝值之差已经收敛，且 \(F_Q(0,1)=0\)。故 \(F_Q(0,y)\) 收敛。对于 \(y>1\) 用 \(y\leftrightarrow1/y\)。于是整表有极限
\[
 F(\theta,y)=c(2y)+2\sum_{m>0,i} e^{-y e_{mi}}\cos(P_m\theta),
 \qquad f(y)=F(0,y)=f(1/y).                                      \tag{R5}
\]
以后求和只计有限的 \(e_{mi}\)。这里 \(c(s)\) 是 \(y=s/2\) 处的零 Fourier 系数。没有假设它有离散谱。\(f,c\) 都实解析。对任一给定 \(y\) 的邻域，另取固定 \(y_0>0\) 使 \(y y_0<1\)，在上述换轴中用 \(\theta^2=y/y_0-y^2>0\)。于是 \(f(y)-f(y_0)\) 由两份解析的角差给出。各级数的局部解析性由 \(e_{mi}\ge P_m\) 和稍短时间支付。

对最简 \(a/d\) 取 \(ab\equiv1\bmod d\)，\(d=1\) 时取 \(a=b=0\)。设 \(T,W>0\)，\(Y_0=T+W\)，记 \(e(r)=\exp(2\pi i r)\)，
\[
 Z_\alpha(T,W)=c(Y_0)+
 \sum_{m,i}e^{-Y_0D_{mi}/2}
   \left[e(m\alpha)e^{-P_m T}+e(-m\alpha)e^{-P_m W}\right].
\]
有
\[
 \boxed{\quad Z_{a/d}(T,W)
     = Z_{b/d}\left(1/(d^2W),1/(d^2T)\right).\quad}               \tag{R6}
\]
先在 \(y=(T+W)/2,\ \theta=a/d+\delta\) 用 [N8 的实换基](../physical-thin111/ROTATION.md)。新纵横比为 \(y/[d^2(y^2+\delta^2)]\)，新角为 \(b/d+\delta/[d^2(y^2+\delta^2)]\)。两边先取 \(Q\to\infty\)。再沿 \(\delta=-iv,\ v=(W-T)/2\) 延拓，整条路上新旧纵横比都是正实数，虚角模严格小于各自纵横比，逐点可用 (R5) 的解析邻域。故 (R6) 成立。特别 \(Z_0(T,W)\) 在 \(T,W\) 互换及二者同时取倒数下不变。各式来自 K49，未要求新的二维场论。

## 2　不能只有光状根和远离锥面的其余根

先证明 (R1)。把 \(D=0\) 的行和 \(D>0\) 的行分开，记
\[
 \chi(s)=\sum_{D=0} e^{-P_m s},\quad J(s)=\chi(1/s)-\chi(s),\quad
 N(T,W)=\sum_{D>0} e^{-(T+W)D/2}(e^{-P_mT}+e^{-P_m W}).
\]
\(J(1/s)=-J(s)\)。由 (R6)
\[
 c(V+1/U)-c(U+1/V)=J(V)-J(U)+N(1/V,U)-N(1/U,V).                 \tag{R7}
\]
本节先假设只有有限多个严格锥内的编号满足
\[
                     P_m D<256\log^2 P_m .                       \tag{R8}
\]
可以把“编号”改成“不同的 \(m\)”，因为固定 \(m\) 上满足 (R8) 的有限窗只容纳有限个编号。

### 2.1　两种纵横比之间的混合导数

当 \(U,V\to\infty,\ 1/2\le V/U\le2\) 时，(R7) 右侧两个 \(N\) 都是 \(O(U^{-5})\)，各自作用 \(U\partial_U,\ V\partial_V\) 各至多一次仍然如此。具体对 \(N(1/U,V)\) 的第一项，指数
\[
 L=P_m/U+(V+1/U)D/2\ \ge\ \sqrt{2(V/U)P_mD}.
\]
当 \(P_m\ge U^{7/8}\)，由 (R8) 的反设有 \(L\ge14\log U\)。其余 \(P_m\) 用严格锥内根的统一下端 \(P_mD\ge c_*>0\)，得 \(L\gtrsim U^{1/8}\)。第二项交换指数中的 \(P_m/U\) 为 \(P_m V\)，只会更大。用一半指数付 \(O(U^{-7})\)，四分之一付微分多项式，其余四分之一由 \(M(1/(4U))=O(U^2)\) 支付。交换 \(U,V\) 同理。若严格锥内没有根，以上界直接成立。

对 (R7) 作 \(\partial_U\partial_V\)，再乘 \(U^2V^2\)，得
\[
 V^2 c''(V+1/U)-U^2 c''(U+1/V)=O(U^{-3}).
\]
两个自变量都是本变量乘 \(1+1/(UV)\)。故 \(g(s)=s^2c''(s)\) 满足
\[
             |g(t)-g(s)|\lesssim s^{-3}\qquad(s\le t\le2s)
\]
于充分大 \(s\)。确实可取 \(V/U=t/s\) 并解 \(U+1/V=s\) 的大根。二进相加给 \(g(s)=g_\infty+O(s^{-3})\)，积分两次得
\[
 c(s)=a s+b+\ell\log s+O(s^{-3}),\qquad \ell=-g_\infty .
\]
再代回 (R7)，令
\[
 K(s)=J(s)-a(s-1/s)-\ell\log s .
\]
同样的二进相加给 \(K(s)=k+O(s^{-3})\)。由反对称性
\(K(s)=-k+O(s^3)\) 当 \(s\downarrow0\)。这里 \(a,b,\ell,k\) 都只在本节使用。

### 2.2　保持两个参数之和固定

取 \(Y_0>0,\ T\downarrow0,\ W=Y_0-T\)。此时 \(N(1/T,1/W)=O_{Y_0}(T^L)\) 对每个固定 \(L\) 成立。事实上其中较小的指数至少为 \(c_{Y_0}P_m+c_*/(2TP_m)\)，取一半作最小化，另一半用固定正时间的 \(M\) 支付。由 (R7) 或 (R6)
\[
 \begin{split}
 c(Y_0)+N(T,W)
 &=c(1/T+1/W)-J(1/T)+J(W)+N(1/T,1/W)\\
 &=aY_0+b+\ell\log Y_0+K(W)-k+O_{Y_0}(T^3).                    \tag{R9}
 \end{split}
\]
\(N(T,Y_0-T)\) 在 \(T\downarrow0\) 时逐项非减。由 (R9) 极限 \(N(0,Y_0)\) 有限。相减，每根贡献恰为
\[
 e^{-Y_0D/2}(1-e^{-P_m T})(1-e^{-P_m(Y_0-T)})\ge0.
\]
只要有一根严格锥内根，保留该项，除以 \(T\) 送至零，即得
\[
 K'(Y_0)\ge P_m e^{-Y_0 D/2}(1-e^{-P_mY_0})\qquad(Y_0>0).
\]
在 \(Y_0\) 的小正段积分强迫 \(K(Y_0)+k\gtrsim Y_0^2\)，与 \(O(Y_0^3)\) 矛盾。故 (R8) 的反设下只可能剩下精确光状根。这个推导并未假定光状部分是空的。

### 2.3　纯光状时的整数障碍

若全是光状根，(R7) 中没有误差。对所有 \(U,V>0\) 作混合微分，如上得 \(s^2 c''(s)\) 在 \(s>1\) 上为常数，再用解析性延到全轴。所以
\[
 F(\theta,y)=a' y+b'+\ell\log y+
        2\sum_{m>0} n_m e^{-2\pi m y}\cos(2\pi m\theta),\qquad
 n_m\in\mathbb Z_{\ge0}.
\]
给出所需模函数的直接计算，避免对一般非全纯模函数作分类假设。对实 \(s>1\)，令
\[
 \mathcal E_s(\theta,y)=
 \sum_{(j,k)\in\mathbb Z^2\setminus\{0\}}
   \frac{y^s}{[(j\theta+k)^2+j^2y^2]^s}.
\]
这是周期一、关于 \(\theta\) 偶、在 (R5) 的倒数变换下不变的函数。\(j=0\) 给 \(2\zeta(2s)y^s\)。其余行的零频相加为
\(2B(s)\zeta(2s-1)y^{1-s}\)，其中 \(B(s)=\int_{\mathbb R}(1+u^2)^{-s}du,\ B(1)=\pi\)。减去与形状无关的 \(2B(s)\zeta(2s-1)\)，再送 \(s\downarrow1\)，零频余下 \(2\zeta(2)y-\pi\log y\)。这里用积分夹逼得 \((v-1)\zeta(v)\to1\)。

对每个 \(j\ne0\)，按 \(j\theta\) 作周期求和，频率 \(l\ne0\) 的系数是
\(\int_{\mathbb R} y^s(u^2+j^2y^2)^{-s} e^{-2\pi i l u}du\)。
在正紧 \(y\) 段，积分分部两次给 \(O(|l|^{-2}|j|^{-1-2s})\)，可逐项取限。在 \(s=1\) 单极点积分得 \(\pi |j|^{-1}e^{-2\pi |lj|y}\)。合并 \(lj=m\)，每个非零频率的系数为
\(2\pi\sigma_{-1}(|m|)e^{-2\pi |m|y}\)。

从 \(F\) 减去这个极限函数的适当实倍数消去 \(\log y\)，余下为调和函数，仍满足平移与倒数不变。它只能为常数。具体在 \(|\theta|\le1/2,\ \theta^2+y^2\ge1,\ y\le H\) 的区域积分其平面 Laplacian。两条竖边通量抵消，单位圆弧上倒数把径向导数变号，故上边通量为零，消去线性项。于是无穷端去掉常数后趋零。由平移与倒数，总可把点移入上述无上边的区域。每次在单位圆内取倒数严格增高，且新高度均为 \(y/|c(\theta+iy)+d|^2\)，不低于起点者仅有有限种。若余下函数非常数，绝对最大值便在上半平面的有限点达到，违反调和最大值原理。

于是 \(n_m=n_1\sigma_{-1}(m)\)。若 \(n_1>0\)，取素数 \(p>n_1\)，则 \(n_p=n_1+n_1/p\) 非整数。故全部 \(n_m=0\)。去掉整数性，上述 \(\mathcal E_s\) 的有限部分本身就是反向对照。

综上，若至少留下一根，则必有无穷多个不同的 \(m\) 满足 (R8)。此时 \(b_{mi}(\infty)=2P_m D+D^2=O(\log^2 P_m)\)。由单调性 \(b_{mi}(x)\le b_{mi}(\infty)\)。若某一处为零，[K52](../physical-cone110/EXCESS.md) 强迫同一序号在所有 \(x\) 上光状，矛盾。得到 (R1)。

## 3　尖点系数与单个整数的高能谱

先证
\[
 \lim_{y\downarrow0}y^2 f(y)=\lim_{y\downarrow0}y^2 M(y)=w,\qquad
 \lim_{s\to\infty} c(s)/s^2=w/4,\qquad
 \lim_{s\to\infty}c'(s)/s=w/2 .                                  \tag{R10}
\]
这里及下文都不采用 §2 的反设。

对 \(0<y<1\)，在 [#108 (67)](../../2026-12-14/physical-cusp108/REAL.md) 取短边 \(x=\sqrt{Qy}\)、时间 \(t=\sqrt{Q/y}\)、\(r=1/\sqrt y\)，则 \(rx=t/r=\sqrt Q\)。由交换对称，左边乘 \(t\) 为 \(F_Q(0,y)\)。弦覆盖项非负，故
\[
 F_Q(0,y)\ge t(t-rx)[d(x)-r^{-2}d(rx)] .
\]
送 \(Q\to\infty\) 得 \(f(y)\ge w(1-\sqrt y)(y^{-2}-1)\)。

另一方面由 §1 的换方形公式、(R4) 及 \(f(1/y)=f(y)\)，有
\(|F(\theta,y)|\lesssim y^{-2}+y^2\)。小 \(y\) 时取最短原始向量长
\(\rho=\min_{(d,a)\ne(0,0)}\sqrt{d^2y^2+(d\theta-a)^2}\)。
有 \(y\le\rho\lesssim\sqrt y\)，可取 \(d>0\)，且
\(|\{\theta:\rho\le b\}|\lesssim b^2/y\) 于一周期内成立。第一项由抽屉原理，第二项按 \(d\le b/y\) 对 \(\|d\theta\|\le b\) 求并。实模变换使纵横比成为 \(y/\rho^2\gtrsim1\)，所以
\[
 |F(\theta,y)|\lesssim y^2/\rho^4,\qquad
 \int_{\rho\ge Ly}|F(\theta,y)|\,d\theta\lesssim y^{-1} L^{-2}
                     \quad(L\ge1).                               \tag{R11}
\]
第二式用二进分档。特别 \(c(2y)=O(y^{-1})\)。配合 (R4) 和刚证的下端给出前两个小 \(y\) 极限。再取倒数并用 \(M\) 的指数尾，得 \(c(s)/s^2\to w/4\)。

为核对导数，固定有界实 \(\xi\)，实换轴给
\(y^2F(y\xi,y)\to w(1+\xi^2)^{-2}\)。左边对 \(\xi\) 的四阶导数一致有界，因为 \(P_m\le e_{mi}\)，可取 \(M(y/2)\) 支付。中心差商给 \(y^4 F_{\theta\theta}(0,y)\to-4w\)。在倒数公式中对 \(\theta\) 求两阶导数，
\[
 y^4F_{\theta\theta}(0,y)
    =F_{\theta\theta}(0,1/y)-2y f'(1/y).
\]
第一项指数小，故由 \(c(s)=f(s/2)-M(s/2)\) 得最后一项。这一步没有对未知速度的小量直接求导。

现在令 \(S\to\infty,\ u_m=P_m/S\)，任取固定 \(t>0\)。有
\[
 \boxed{\quad
 \sup_{m>0}\left|
 \frac1S\sum_i e^{-t e_{mi}/S}
   -\frac{\pi w}{2\zeta(4)}\sigma_{-3}(m)(u_m+1/t)e^{-t u_m}
 \right|\longrightarrow0 .
 \quad}                                                            \tag{R12}
\]
在 \(y=t/S,\ \theta=a/d+y\xi\) 的固定有理中心盒内，实换轴及 (R10) 给
\(y^2 F(\theta,y)\to w/[d^4(1+\xi^2)^2]\)，在有界 \(\xi\) 上一致。(R11) 允许先保留 \(d\le L,\ |\xi|\le L\) 的有限盒，后送 \(L\to\infty\)。误差不依赖 Fourier 频率。用
\[
 \int_{\mathbb R}\frac{e^{-i k \xi}}{(1+\xi^2)^2}d\xi
       =\frac\pi2 (1+|k|)e^{-|k|},\qquad
 \sum_{d\ge1}\frac{c_d(m)}{d^4}=\frac{\sigma_{-3}(m)}{\zeta(4)}
\]
得 (R12)。第一式由上一节单极点积分对尺度求导，第二式展开
\(c_d(m)=\sum_{r\mid (d,m)}r\mu_{\rm M}(d/r)\)，其中 \(\mu_{\rm M}\) 是 Möbius 函数。两式的尾都绝对可和。

特别对任一固定 \(m>0\)，有
\[
 \lim_{H\to\infty} H^{-1}\#\{i:e_{mi}\le H\}
             =\frac{\pi w}{2\zeta(4)}\sigma_{-3}(m).              \tag{R13}
\]
更一般地沿 \(u_m\to u\)、\(\sigma_{-3}(m)\to v\) 的列，谱 \(S^{-1}\sum_i\delta_{e_{mi}/S}\) 的极限为
\(\pi wv[{\bf1}_{E\ge u}dE+u\delta_u]/(2\zeta(4))\)。用半时间热尾、\(e^{-E}\) 的多项式逼近和 Laplace 唯一性即可。因此若 \(w>0\)，每个固定 \(m\) 都有无穷多根满足 \(xE_i(x)\) 在全轴有界。对单个 \(m\) 固定为一也成立。

## 4　到无穷长的同一批编号

写
\[
 H_S(A,B)=S^{-2}\sum_{m>0,i}e^{-A u_m-BS D_{mi}/2},
                                  \qquad A,B>0 .
\]
在 (R6) 的零角上取 \(T=A/S,\ W=BS-A/S\)。原逆向项、换轴后时间参数为 \(1/T\) 的一项均指数小。由 (R10) 有
\[
 H_S(A,B)=\frac w4(A^{-2}-B^2)
       + H_S\left(\frac1{B-A/S^2},\frac1A+\frac1{S W}\right)+o(1).
\]
末项中的新 \(H_S\) 非负，且至多为 \(M(1/W)/(2S^2)\)，上极限为 \(w B^2/2\)。因此
\[
 \limsup_{S\to\infty}|H_S(A,B)-w/(4A^2)|\le w B^2/4 .
\]
对 \(0<r<B\) 固定，正权和 \(1-e^{-Bv}\le(B/r)(1-e^{-rv})\) 给
\[
 0\le H_S(A,r)-H_S(A,B)
       \le (2B/r)\,[H_S(A,r/2)-H_S(A,r)] .
\]
先送 \(S\to\infty\) 再送 \(r\to0\) 即得 \(H_S(A,B)\to w/(4A^2)\)。两个正热参数的唯一性给
\[
 S^{-2}\sum_{m>0,i}\delta_{(u_m,SD_{mi}/2)}
     \ \longrightarrow\ (w/4)\,u\,du\,\delta_0 .                  \tag{R14}
\]
取半时间付无穷尾，乘固定正热权后为有限测度的弱收敛。对 \(u_m\in[c,C]\) 有
\(b_{mi}(\infty)=4u_m v+4v^2/S^2,\ v=SD_{mi}/2\)。因此对每个固定 \(R>0\)，\(b_{mi}(\infty)\le R\) 的总数除以 \(S^2\) 趋于 \((w/4)\int_c^C u\,du\)。在 \([0,\infty)\) 上用从零开始的窗时，只有正的上端需要检验原子。

为给出逐纵整数的单侧上端，固定任意 \(K>0\)，所有所选 \(z_{mi}\) 最终均至少为 \(K\)。若 \(b_{mi}(z_{mi})\le R\)，则
\[
 E_i(K)^2-(P_m/K)^2\le R/K^2 .
\]
沿 \(u_m\to u\) 且所有固定整除事件稳定的列，用 [L31](../physical-light112/TRAJECTORY.md) 和 [LA4](../physical-lightaudit112/README.md)，可得
\[
 \limsup n_m(R)/S\le 4\pi u\,\Omega([0,R/K^2]),\qquad
 \Omega=\lim\Omega_{0,m}.
\]
这里 \(\Omega\) 按最终整除的项取和，右侧不依赖 \(K\)，仅窗端改变。由
\(\Omega_{0,m}\{0\}=\omega_0\{0\}\sigma_{-3}(m)/\zeta(4)\)，再送 \(K\to\infty\) 就得到 (R2) 首行，任意违反一致性的列都可作以上提取。若保留 \(h\ne0\)，\(b_{mi}(z)\ge z^2|2\pi h/(Y,Z)|^2\) 使其最终全被排除。

下端始终可取 \(z_{mi}=\infty\) 的计数。由 (R14) 其总数达到上端之和，因为 \(\sigma_{-3}\) 的长区间平均为 \(\zeta(4)\)，逐个固定除数求密度再由 \(\sum r^{-3}<\infty\) 去尾即可。故负偏差的平均也趋零。这证明 (R2)。此处 \(X_S\) 可以比 \(S\) 快任意倍，使用的是 \(b_{mi}\) 的单调性。把 \(X_S\to\infty\) 换成固定起点而保留同一上端会把正质量也计入。

## 5　严格锥内的固定余量

仍用 \(T=A/S\)，这次取 \(W=2B-A/S\)，其中 \(A,B>0\) 固定。在 (R6) 取任一固定的 \(a/d\)。左侧逆向部分和 \(c(2B)\) 均有界，右侧两个非零纵频部分也有界，因为 \(1/(d^2W)\) 有固定正下端，\(1/(d^2 T)\to\infty\)。于是
\[
 \sum_{m>0,i} e(ma/d)e^{-A u_m-B D_{mi}}
  =c\left(\frac S{A d^2}+\frac1{d^2(2B-A/S)}\right)+O_{A,B,d}(1).
\]
固定 \(0<B_1<B_2\)。将两式相减再除以 \(S\)，(R10) 的导数式给
\[
 \frac1S\sum_{m>0,i} e(ma/d)e^{-A u_m}
       (e^{-B_1D_{mi}}-e^{-B_2D_{mi}})
  \ \longrightarrow\ \frac w{4 A d^4}(B_1^{-1}-B_2^{-1}).
\]
对有限角格作 Fourier 反演便给 (R3) 的热版本。以 \(e^{-u-D}(1-e^{-D})\) 作公共权，取 \(A=1+l,\ B_1=1+k,\ B_2=2+k\)，非负整数 \(l,k\) 给 \(e^{-u},e^{-D}\) 的全部多项式矩。映入单位方块后是有限正测度，矩收敛给弱收敛，最后在 \(D>0\) 的紧段去掉权。系数正性还可由
\[
 \frac1q\sum_{d\mid q}\frac{c_d(j)}{d^4}
   =\frac1{\zeta(4)}\sum_{\gcd(r,q)\mid j}
                \frac{\gcd(r,q)}{qr^4}
\]
核对，右侧为 \(\sigma_{-3}(m)/\zeta(4)\) 乘余类指示的平均值。

## 6　纵整数区间可缩到宽度远大于五次方根

对任意 \(p_S\to p>0,\ J\to\infty,\ J=o(S^{4/5})\)，令 \(z_m=J(u_m-p_S)\)。固定 \(q,j\) 如 (R3)。有两条短区间结论
\[
 \boxed{\begin{split}
 \frac JS\sum_{\substack{m>0,\ m\equiv j\ (q)\\ i:e_{mi}<\infty}}
            \delta_{(z_m,D_{mi})}
   &\ \longrightarrow\
       \frac w{4q}\sum_{d\mid q}\frac{c_d(j)}{d^4}\,dz\,dD
                                &&(z\in\mathbb R,\ D>0),\\
 \frac JS\sum_{|z_m|\le1}\left| n_m(R)/S-L_m(u_m)\right|
   &\ \longrightarrow\ 0 &&(R>0).
 \end{split}}                                                     \tag{R15}
\]
第一行是局部弱收敛。第二行保留 (R2) 的逐编号选择，也可以把区间改为 \(z_m\) 的任一固定有界区间。因此在 \(w>0\) 时，近锥编号和严格锥内固定余量窗的计数在上述每个纵区间都保持各自的下端。本节没有把双长轴的 \(D_{mi}\) 换成固定纵长处的余量。

### 6.1　零频复界

使用[同轮零频正谱 (M2)](../physical-modular113/POSITIVE.md) 的方法，此处给出所需的短证。沿纵长 \(x\) 取 \(G_0(t;x)\) 为 \(G\) 去掉所有非零纵标记后的读数，保留全零位置的共同减法。对 \(r>1\)，
\[
 \frac{d}{dy}\frac{G_0(yx;x)-G_0(yx/r;rx)}y
 =x^2[d(x)-r^{-2}d(rx)]+x^2\int_0^\infty v e^{-yxv}N_0(v)\,dv .
\]
这由 [#108 (67)](../../2026-12-14/physical-cusp108/REAL.md) 得到。每个非零纵标记的成对差除以 \(y\) 等于
\(-x\int_{E_i(rx)/r}^{E_i(x)} e^{-yxv}dv\)。按联合标记配对去掉这些弦，余下纵零弦的覆盖数 \(N_0\) 仍非负。先取离零紧窗的配对，再用全部弦的正积分控制端点。第一项由 \(x^2d(x)\) 非增而非负。

若一列函数逐点收敛且其导数均为正测度的 Laplace 变换，则极限函数的导数也有此表示。导数在 \(y\) 处由 \(y/2,y\) 的割线支付，半时间支付热尾，按可数正时间提取极限测度并在紧段积分即可。用此闭性送 \(x\to\infty\)，上式中未微分的部分趋于 \([c(2y)-c(2y/r^2)]/y\)，因为两份方形相同。再除以 \(1-r^{-2}\)，送 \(r\downarrow1\) 得 \(4c''(2y)\) 是正测度的热变换。由 (R10)，\(c''(s)\to w/2\)。于是 \(c\) 在右半平面有全纯延拓，且对每个固定 \(a>0\)
\[
 \begin{split}
 |c''(v)|&\le c''(\Re v),\qquad
 |c'(v)|\lesssim_a 1+|v|,\quad |c(v)|\lesssim_a 1+|v|^2
                                             &&(\Re v\ge a),\\
 c'(v)&=(w/2)v+o(|v|),\qquad c(v)=(w/4)v^2+o(|v|^2)
                                             &&(\Re v\to\infty).
 \end{split}
\]
从实部处沿竖线积分，用 \(|c''(v)-w/2|\le c''(\Re v)-w/2\) 即可。因此 (R6) 可对 \(\Re T,\Re W>0\) 使用。

### 6.2　两种归一与实轴反演

对固定最简 \(\alpha=a/d\)，固定 \(B>0\) 及 \(0<B_1<B_2\)，有
\[
 \begin{split}
 \frac J{S^2}\sum_{m,i} e(m\alpha)e^{-u_m-B D_{mi}}\psi(z_m)
   &\longrightarrow \frac{w p e^{-p}}{4d^4}\int\psi(z)\,dz,\\
 \frac JS\sum_{m,i} e(m\alpha)e^{-u_m}
       (e^{-B_1D_{mi}}-e^{-B_2D_{mi}})\psi(z_m)
   &\longrightarrow\frac{w e^{-p}}{4d^4}
                 (B_1^{-1}-B_2^{-1})\int\psi(z)\,dz .
 \end{split}                                                       \tag{R16}
\]
先取 Schwartz 函数且 \(\widehat\psi(v)=\int e^{-ivz}\psi(z)dz\) 紧支撑。置
\[
 T=(1-i y)/S,\quad W_B=2B-T,\quad
 v=1/(d^2 T),\quad r_B=1/(d^2 W_B).
\]
反演积分的乘子是 \((2\pi)^{-1}e^{-ip_S y}\widehat\psi(y/J)\)。第一行被乘的函数可用 \(S^{-2}Z_\alpha(T,W_B)\)，第二行用 \(S^{-1}[Z_\alpha(T,W_{B_1})-Z_\alpha(T,W_{B_2})]\)。由 (R6) 左边的零频和逆向项有固定上端，替换后的积分总误差至多 \(O(J/S)\)。

按 (R6) 右侧，零频是 \(c(v+r_B)\)。固定 \(y\) 时，两种归一的零频极限分别为
\[
 \frac{w}{4d^4(1-iy)^2},\qquad
 \frac{w(B_1^{-1}-B_2^{-1})}{4d^4(1-iy)} .
\]
在 \(1\le |y|\lesssim J\)，有 \(\Re r_B\gtrsim1,\ |r_B|\lesssim1,\ |r'_B|\lesssim S^{-1}\)。第一种零频由 \(O(y^{-2}+S^{-2})\) 支付。第二种用 \(c'\) 的界及两点间线段，模至多 \(O(|y|^{-1}+1/S)\)，导数至多
\(O(y^{-2}+1/(S|y|)+S^{-2})\)。导数里 \(\partial_y v\) 乘的是两份 \(c'\) 的差，由 \(c''\) 和有界段长支付。故在 \(|y|\ge H\) 的反演尾对 \(e^{-ip_S y}\) 积分分部，先送 \(S\to\infty\) 后误差为 \(O(1/H)\)，因为 \(p_S\) 离零且 \(\widehat\psi(y/J)\) 总变差有界。最后 \((1-iy)^{-k}\) 的逆变换在 \(p>0\) 分别是 \(p e^{-p}\) 与 \(e^{-p}\)，\(k=2,1\)。这给出 (R16) 的右端。

### 6.3　换轴后的振荡频率

对每一根写 \(U=P_m+D/2,\ V=D/2\)，这里的 \(U,V\) 是频率。含 \(\exp(-r_B U-vV)\) 的项用 \(\Re r_B\gtrsim1\) 绝对求和，费用 \(O(J/S)\) 即够。余下项的公共指数是
\[
             e^{-v U},\qquad |e^{-v U}|=\exp[-S U/(d^2(1+y^2))].
\]
其系数除模一相位和归一化外，第一种为 \(e^{-r_B V}\)，第二种为 \(e^{-r_{B_1}V}-e^{-r_{B_2}V}\)。在任一二进段 \(Y\le |y|\le2Y,\ Y\ge3,\ Y\lesssim J\)，将上述系数、公共指数的模和 \(\widehat\psi(y/J)\) 相乘，所得振幅的上确界与总变差之和至多
\[
 C e^{-cS U/Y^2}
  \begin{cases}
          e^{-cD},&\text{第一种},\\
          D e^{-cD},&\text{第二种}.
  \end{cases}                                                     \tag{R17}
\]
公共指数的模在一侧单调。系数的导数上端只需另乘 \(C(1+D)/S\) 并略减 \(c\)。第二种在 \(D\) 小时的因子来自同一个 \(V\) 外提。省掉此因子会改变允许的短区间。

公共相位为
\[
             \phi(y)=-p_S y-\frac{S U}{d^2}\frac{y}{1+y^2}.
\]
任意子段上 \(\left|\int e^{i\phi(y)}dy\right|\lesssim\sqrt Y\)。若 \(SU/(d^2Y^2)\le p_S/2\)，则一阶导数单调且模至少 \(p_S/2\)。否则
\[
 |\phi''(y)|=\frac{2S U}{d^2}
        \frac{|y|\,|y^2-3|}{(1+y^2)^3}\gtrsim Y^{-1}
\]
且符号固定。将一阶导数模小于 \(Y^{-1/2}\) 的段按长度上控，其余段用一阶导数积分分部。这也覆盖负的 \(y\)。

按 (R17) 对振幅分部再求和。令 \(L=1+Y^2/S\)。第一种和至多 \(C L^2\)，用 (R4) 即可。第二种和至多 \(C L\)，因为
\[
 \sum_{m,i}D e^{-cD-cP_m/L}\lesssim L.
\]
这是 §5 热差的零角上端，取 \(B_1=c/2,\ B_2=c\) 支付 \(D e^{-cD}\)，有界 \(L\) 用普通热和。于是两个二进段在反演中的费用分别为
\[
      C\sqrt Y\, L^2/S^2,\qquad C\sqrt Y\, L/S .
\]
在 \(|y|\le3\) 上两份非零频绝对和未归一时就有界。各段几何相加得误差
\[
 O\big(\sqrt J/S^2+J^{9/2}/S^4\big),\qquad
 O\big(\sqrt J/S+J^{5/2}/S^2\big) .
\]
两项在 \(J=o(S^{4/5})\) 时同时趋零。这里只用一阶、二阶导数的初等积分界。

### 6.4　去测试及返回固定平方窗

两份零角热权均非负。取在 \([-1,1]\) 上至少为一的非负 Schwartz 函数，且变换紧支撑，例如将实偶光滑紧支撑函数的逆变换平方再调整尺度与常数。按 (R16) 的证明，每个单位 \(z\) 段在中心移回 \(p_S\) 的固定正紧邻域后都有一致上端，因所有反演估计只用中心的固定正上下界。远处 \(|z|\gtrsim J\) 的总热权按 (R4) 和 §5 至多 \(O(J)\)。故可用这两条上端支付 Schwartz 卷积尾，用变换紧支撑的近似恒等核将 (R16) 扩到连续紧支撑测试。非零角由零角支付误差。端点以连续函数夹逼，容许有界区间。第二行按有限角格投影，再用 §5 的多项式逼近于 \(D>0\) 去热权，得 (R15) 第一行。

在 \(|z_m|\le1\) 时 \(u_m\) 在固定正紧段。若 \(b_{mi}(\infty)>R\)，则 \(D_{mi}\ge \delta_R/S\)，\(\delta_R>0\) 与 \(B\) 无关。对每个固定 \(B>0\)，充分大 \(S\) 时
\[
 \sum_{b_{mi}(\infty)>R}e^{-B D_{mi}}
       \le \frac{2S}{B\delta_R}
            \sum_i(e^{-BD_{mi}}-e^{-2BD_{mi}}).
\]
只用零角 (R16) 两行，左侧在纵区间相加并乘 \(J/S^2\) 后的上极限至多 \(O_R(B^{-2})\)，其中 \(e^{-u_m}\) 可在该段换成 \(e^{-p}\)。先送 \(S\to\infty\)，再送 \(B\to\infty\)。留下的 \(b_{mi}(\infty)\le R\) 计数达到第一行的总量下端。§4 的逐点上端仍然成立。因为区间长 \(S/J\to\infty\)，\(\sigma_{-3}(m)\) 在该区间的均值仍趋于 \(\zeta(4)\)。故由正负偏差相减得 (R15) 第二行。取 \(z_{mi}\in[X_S,\infty]\) 时下端只会增加。

另有一个不需放宽区间的结果。取 \(J=S^{4/5}\)，上述第二种反演误差为 \(O(1)\)。用零角非负大函数和 \(p_S=P_m/S\) 只保留中心的一个纵整数，对任意固定 \(0<D_1<D_2\) 得
\[
        \#\{i:D_1\le e_{mi}-P_m\le D_2\}
                      \lesssim_{D_1,D_2} m^{1/5}\qquad(m\ge1).    \tag{R18}
\]
取 \(S=P_m\) 即可。没有得到固定 \(m\) 与固定余量窗的逐点下端。

## 7　反双曲余弦比较迫使零质量原子为常数

以下先固定有限空间 \((x,Y,Z)\)，让 \(Y\) 变化。保留全部三个整数标记 \((m,k,l)\) 及其内的有序编号。令
\[
 p=\sqrt{(2\pi m/x)^2+(2\pi l/Z)^2}>0,\qquad
 q(Y)=2\pi|k|/Y,\qquad
 M_i(Y)^2=E_i(Y)^2-p^2-q(Y)^2\ge0 .
\]
\(M_i\) 取非负平方根。对任意正 \(Y,Y'\)，有
\[
 \boxed{\quad
 \left|\operatorname{arsinh}\frac{M_i(Y')}{p}
       -\operatorname{arsinh}\frac{M_i(Y)}p\right|
       \le|\log(Y'/Y)| .
 \quad}                                                            \tag{R19}
\]
特别在 \(k=l=0,\ m>0\) 时，这是 \(\operatorname{arcosh}(xE_i/P_m)\) 对 \(\log Y\) 的常数一 Lipschitz 界。若一端恰为 \(p\)，另一端至多为 \(p\cosh(\log(Y'/Y))\)，从锥面出发的代价是二次。只沿实轴用 \(E\ge p\) 和 K7 得不到这个二次项。

### 7.1　半平面行列式有正常数下端时

设实 \(Y>0\) 上有正整数重数热和 \(K(t;Y)=\sum_j e^{-t L_j(Y)}\)，实根 \(L_j(Y)\ge A>0\)。每个 \(t>0\) 可在 \(\Re z>0\) 全纯延拓，对每个内紧集满足
\(\limsup_{t\to\infty}\sup_z t^{-1}\log|K(t;z)|\le0\)。则
\[
 \boxed{\quad
 \left|\operatorname{arcosh}\frac{L_j(Y')}{A}
       -\operatorname{arcosh}\frac{L_j(Y)}{A}\right|
       \le|\log(Y'/Y)|
 \quad}                                                            \tag{R20}
\]
对同一序号的有限根成立，且有限性在两端等价。这里只有实轴给出 \(A\)，没有要求复半平面也有同样的指数率。

固定步长 \(\tau>0\)，用 \(K(n\tau;z)\) 作 [半平面行列式 (R3)](../../2026-12-12/physical-thermal85/ROOTS.md) 的幂和。近零幂级数在单位圆盘局部一致收敛，其指数无零点。实轴上按正整数重数作乘积，系数有阶乘上端，故如该稿 §2 的矩形调和测度延拓，行列式对幂变量为整函数。在每一 \(z\) 上其非零倒根 \(\lambda\) 满足 \(|\lambda|\le1\)，在实轴恰为 \(\exp(-\tau L_j)\)。固定 \(\mu>0\)，置
\[
 U=\frac{1-e^{-\tau\mu}\lambda}{1-e^{-\tau A}},\qquad
 v(z)=\sup_{\lambda}\big|\Im\operatorname{arcosh}U\big|,
\]
上确界中另加入零。因 \(\Re U>0\)，取 \(\cosh w=U,\ |\Im w|<\pi/2\) 的两支，互为相反数，虚部绝对值相同。实轴上 \(U>1\)，故 \(v=0\)。倒根趋零时 \(U\to(1-e^{-\tau A})^{-1}>1\)，其贡献也趋零。

核对次调和性。对 \(\Re U>0\) 中每个 \(U\ne1\)，局部可选全纯的 \(w\)，两支的虚部绝对值给同一连续次调和函数。经过 \(0<U<1\) 时也可这样选。到 \(U=1\) 时函数连续趋零，次均值直接成立。等价地，若 \(U\) 在椭圆
\(\Re U=\cosh a\cos b,\ \Im U=\sinh a\sin b\) 上，取 \(a\ge0,\ |b|<\pi/2\)，则
\(\cos b=(|U+1|-|U-1|)/2\)。
在 \(v>0\) 的点附近只须保留有限多个离零的倒根簇，按 [R4 的根簇分解](../../2026-12-12/physical-thermal85/ROOTS.md) 用轮廓幂和、Newton 恒等式及不同根数的秩，在孤立例外点外取局部全纯根支。上确界在这里是有限个次调和函数的最大值，例外点由连续性补回。在 \(v=0\) 处由非负性得次均值，上半连续性用倒根趋零的情形和非零根簇的连续性。故 \(v\) 次调和，且 \(0\le v\le\pi/2\)。

右半平面的上下象限分别用 \(|\arg z|\) 作屏障，得 \(v(z)\le|\arg z|\)。零端与无穷端可加
\(\delta\Re(z^{1/2}+z^{-1/2})\) 后再送 \(\delta\downarrow0\)。在实根支的规则点沿虚方向取导数，由 Cauchy–Riemann 得
\[
 \left|\frac d{dY}\operatorname{arcosh}
     \frac{1-e^{-\tau(\mu+L_j(Y))}}{1-e^{-\tau A}}\right|\le 1/Y.
\]
实轴用 \(\mu>0\) 保证严格大于一。通过碰撞取有序根积分，倒根为零的闭集上左侧原函数是同一常数，分到首次和末次交点即可。固定两端，送 \(\tau\downarrow0\)。有限根给 \(\operatorname{arcosh}((\mu+L_j)/A)\)，无穷根给无穷，故不可只有一端有限。最后送 \(\mu\downarrow0\) 即得 (R20)。

### 7.2　保持纵标记和两个旁观标记

现在以 \(Y\) 为要变动的空间轴，任取 \(-1<s<1\)。欲对
\[
               L_i=E_i-s q,\qquad A=p\sqrt{1-s^2}
\]
使用 (R20)。实下端来自 \(E_i\ge\sqrt{p^2+q^2}\) 与二维 Cauchy 不等式。先将 \(m,l\) 固定到充分大共同模数 \(d\) 的余类，使 \(m,l\) 各自为绝对值最小的代表。因此同余类上 \(p\) 仍是未变两轴的动量下端。

* 若 \(k\ne0\)，精确保留 \(k\)。由 [K54](../physical-cone110/EXCESS.md) 在 \(Y\) 轴及有限旁观角色上的形式，热和乘以
\(\exp(2\pi t s|k|/z)\) 后在 \(\Re z>0\) 全纯，增长率上极限至多零。实轴正是所需的 \(L_i\) 热和。
* 若 \(k=0\)，先只要求 \(k'\equiv0\bmod d\)，取 \(L_i=E_i,\ A=p\) 即够。有限 Fourier 投影在 \(m,l\) 中至少一项非平凡，故共同常数和全零谱消失。复 \(Y\) 上的多项式界由 [K15](../physical-cone110/TILTED.md) 的有理角换轴给出。具体沿 \(Y\) 读取，若时间列在 \(Y\) 方向的角为最简 \(a/b\)，新时间为 \(z/b\)、纵长为 \(bt\)，其余有理角保留在空间和时间列。固定 \(d\) 后有限个分母只付多项式，故增长率也至多零。

在上述投影内 (R20) 对全部序号成立。固定两端及所需有限能窗，取 \(d\) 充分大。K42 保证窗内没有同余的额外标记，故所比较的有限序号就是指定 \((m,k,l)\) 内的序号。可先在一个端点固定上端，再用 (R20) 选另一端的外扩上端，两者都不依赖模数。由此当 \(k\ne0\) 有
\[
 \left|\Delta_{\log Y}\operatorname{arcosh}
       \frac{E_i-s q}{p\sqrt{1-s^2}}\right|\le|\Delta\log Y| .     \tag{R21}
\]
当 \(k=0\) 取 \(s=0\) 就已是 (R19)。在这里固定模数只是为了控制实轴谱和复延拓，从不让模数随热时间一起增长。

对 \(k\ne0\)，在 \(M_i>0\) 的开段上，\(E_i\) 由 K7 局部 Lipschitz。记点为对 \(\log Y\) 的导数。由 (R21) 对每个有理 \(s\in(-1,1)\) 得
\[
              |\dot E_i+s q|^2\le (E_i-s q)^2-p^2(1-s^2)
\]
几乎处处成立。取可数交集后用连续性代 \(s=q/E_i\)。整理得
\[
 |E_i\dot E_i+q^2|\le M_i\sqrt{p^2+M_i^2}.
\]
左端就是 \(|M_i\dot M_i|\)。故 \(|d\operatorname{arsinh}(M_i/p)/d\log Y|\le1\)。零集上原函数连续且为零，通过开段端点后对任意两点成立，得到 (R19)。反向校准可取 \(k=0,\ E(Y)=p(Y+Y^{-1})/2\)。此时 \(\operatorname{arcosh}(E/p)=|\log Y|\)，在 \(Y\ge1\) 取等。该单根的复延拓实部非负，满足 (R20) 的热输入，故该抽象引理的常数一不能减小。没有把这个单根当成完整的实表。

### 7.3　逐根与重复小步

取 \(k=l=0,\ m>0\)。由 (R19) 送 \(x\to\infty\)，对每个有限 \(e_{mi}\) 得
\[
 \left|\operatorname{arcosh}\frac{e_{mi}(Y',Z)}{P_m}
       -\operatorname{arcosh}\frac{e_{mi}(Y,Z)}{P_m}\right|
                    \le|\log(Y'/Y)|.
\]
两端的有限性同时成立。对任意 \(s>0\)，由 (R12) 阈值上方的计数，或 [O9](../physical-orderaudit112/README.md)，
\[
 \#\{i:e_{mi}(Y,Z)\le P_m(1+s)\}
   =\frac{\pi w(Y,Z)}{2\zeta(4)}
            P_m(1+s)\sigma_{-3}(m)+o(P_m).
\]
这里 \(s\) 先固定，随后才送 \(m\to\infty\)。令 \(\delta=|\log(Y'/Y)|\)。每个入选编号在 \(Y'\) 处的上端至多变为
\(P_m\cosh(\operatorname{arcosh}(1+s)+\delta)\)。两侧除以同一正因子 \(\pi P_m\sigma_{-3}(m)/(2\zeta(4))\)，先送 \(m\to\infty\)，后送 \(s\downarrow0\)，得
\[
             w(Y,Z)\le \cosh(\delta)\,w(Y',Z).
\]
反向同样。任意两点的对数段分成 \(n\) 个等分小段，总代价至多 \(\cosh(\delta/n)^n\to1\)。交换两根旁观边后得到
\[
             \boxed{\qquad w(Y,Z)=w(1,1)\qquad(Y,Z>0).\qquad}     \tag{R22}
\]
没有在 \(m\) 的阈值点本身取闭窗极限，也未要求不同 \(Y\) 的有序编号在根碰撞时保持本征向量。

与[同轮旁观边伸长 (S1)–(S3)](../physical-scale113/README.md) 联用，那里定义的 \(w\) 为本文的 \(w/8\)。由 (R22)，\(w(Y,Z)/Y\to0\)，故该稿的 **\(c(Z)=0\) 对所有 \(Z>0\) 成立**。这一步不需无严格初值，也不需先判定 \(w\) 是否正。于是
\(B(t,Z)-t^2 C_G(Z)=o_Z(t^{-3})\)，且 (S2) 的全部阈值系数消失。这个系数消失不能反推 \(w=0\)。

## 8　反查与复算

* 若所有留下的非零纵动量根都恰好光状，§2.3 给出素数上的整数矛盾。若将正整数改成正有理权，\(\sigma_{-1}(m)\) 配上该节的零频就是非平凡的纯光状模函数。故 (R1) 不能略去整数重数。
* 若 \(w>0\) 而在任一固定 \(m>0\) 只有有限个留下的编号，则与 (R13) 矛盾。若 \(w=0\)，(R2)、(R3) 都只给零极限。上游 [W17](../../2026-12-14/physical-winding108/SIX.md) 控制另一份系数 \(C_G\)，不能直接提供 \(w>0\)。本稿没有排除所有 \(xE_{mi}(x)\to\infty\) 或严格锥内根持续逼近锥面的情形，没有推出原物理历史具有质量间隙。
* 在项目根执行下式，仅用标准库且不写文件。程序核对有限换基、两次模变换与指数、带符号恒等式、几何伸缩、整除系数、连续核归一、反双曲函数屏障和分数重数反例。它不模拟 Wilson 原格，也不承担无穷极限、解析延拓或上游输入的验证。

~~~sh
python3 -I -B math_tools/handoffs/2026-12-15/physical-rigid113/check.py
~~~
