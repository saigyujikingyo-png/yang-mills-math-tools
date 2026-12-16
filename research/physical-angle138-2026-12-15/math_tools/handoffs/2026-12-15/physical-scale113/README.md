# 第 113 轮　伸长一根旁观边后的质量原子与模不变性

采用 [#108 (1)、(2)、(10)、(13)](../../2026-12-14/physical-cusp108/README.md)、[#109 (D16)–(D17)](../../2026-12-14/physical-double109/THRESHOLD.md) 和 [#110 K42、K49](../physical-cone110/README.md) 的同一张带标记剩余表 \(G\)，保留原群、全 Gauss 谱、共同四体积减法和原限序。假定 \(X_nJ_n=O(1),\ b_n\to0\)。以下不需无严格初值。先在每个有限物理前缀按原历史加细、扩盒，沿层列取完剩余表后才伸长各边。先送空间长轴 \(x\to\infty\)，两根旁观边为 \(Y,Z\)。其后只在这张极限表上改变 \(Y,Z\)。

记 \(h=(k,l)\in\mathbb Z^2\)，\(\omega_h(Y,Z)\) 为 D17 的纵向质量平方测度，动量按弧度计。沿用 [#112 O2](../physical-orderaudit112/README.md) 的归一
\[
 w(Y,Z)=\omega_{(0,0)}(Y,Z)\{0\}
       =\tfrac18\lim_{t\to\infty}t^2d(t,Y,Z),\qquad
 d(t,Y,Z)=A(t,Y,Z)-t^2B(Y,Z).
\]
[#113 R1](../physical-rigid113/README.md) 的 \(w\) 为这里的 \(8w\)。再写
\[
 b_Z(t)=B(t,Z)-t^2 C_G(Z),\qquad
 s_k=\begin{cases}\sum_{j\mid |k|}j^{-4},&k\ne0,\\ \zeta(4),&k=0.\end{cases}
\]
这里 \(b_Z\) 与有限层立方首指数 \(b_n\) 分开。用 \(S_R\) 表示 \(a\mapsto R^2a\) 的推前。

## 结论

**有一条明确的充分条件迫使 \(w>0\)，并有反向的消失判据。** 下式极限存在且有限
\[
 c(Z)=\lim_{t\to\infty}t^3b_Z(t)\ge0.                            \tag{S1}
\]
对任意 \(k\in\mathbb Z,\ Y,Z>0\) 都有
\[
 \boxed{\displaystyle
 \frac1R S_R\omega_{(k,0)}(RY,Z)
   \longrightarrow
 \frac{Y c(Z)s_k}{6\zeta(5)}\,\delta_{(2\pi k/Y)^2}
 \quad(R\to\infty).}                                            \tag{S2}
\]
这里在**每个闭窗 \([0,a]\)** 上从上单调收敛，含 \(a=0\) 和移动前恰为谱阈值的端点。对 \(l\ne0\) 极限为零。特别
\[
 \omega_{(k,0)}(Y,Z)\{(2\pi k/Y)^2\}
       \ \ge\ \frac{Y c(Z)s_k}{6\zeta(5)},\qquad
 \frac{w(Y,Z)}{Y}\ \downarrow\ \frac{\zeta(4)c(Z)}{6\zeta(5)}
        \quad(Y\to\infty).                                      \tag{S3}
\]
**第一式在 \(k\ne0\) 时恒为等号。** §5 还给每个精确纵整数的阈值原子等式与两侧窗极限。故若任一 \(Z\) 有 \(\limsup_{t\to\infty}t^3b_Z(t)>0\)，则每一对旁观边都满足 \(w>0\)，可用 O2–O3 及 R1–R3 检验所有非零纵整数。反过来，若任一对旁观边有 \(w=0\)，则全部旁观边有 \(w=0\)，所有 \(Z>0\) 均有 \(c(Z)=0\)，并且
\[
 \begin{split}
 B(t,Z)&=t^2 C_G(Z)+o_Z(t^{-3}),\\
 A(Rt,RY,Z)&=R^4(tY)^2 C_G(Z)+o_{t,Y,Z}(R^{-1}).
 \end{split}                                                     \tag{S4}
\]
而且每个固定旁观行 \(h\) 在其欧氏锥阈值上的原子全部消失，所有有界动量上的精确整数标记均满足 §6 的 S23 窄窗上界。§7 的 S24 还在任一固定空间上把 \(w\) 精确写成高纵动量窄窗计数的上极限。第二式可在 \((t,Y)\) 平面加任意实时间缝，余项对缝角一致。本结论提高了 [#108 (6)](../../2026-12-14/physical-cusp108/README.md) 的衰减幂。即便不先判断 \(w\)，两个余项分别有 \(O_Z(t^{-3})\) 和 \(O_{t,Y,Z}(R^{-1})\) 上界，主系数见下文。尚未证明真实表的 \(c(Z)\) 或 \(w\) 必须非零。

## 1　先在连续纵动量零点比较

记 \(N_h(a;Y,Z)=\omega_h(Y,Z)[0,a]\)，负参数取零。对 \(r\ge1\) 有
\[
 \boxed{\displaystyle
 r^{-1} N_h(a/r^2;Y,Z)\le N_h(a;rY,Z)
                      \le r N_h(r^2a;Y,Z) .}                      \tag{S5}
\]
交换 \(Y,Z\) 及对应标记同理。关键是热谱按能量积分时，曲线原子和连续段合在一起恰得一次幂。

具体地，在有限纵长 \(x\) 上保留全部 \((m,h)\ne0\)，在每个标记内按重数配对。由 [#108 (9) 前的双向比较](../../2026-12-14/physical-cusp108/README.md)，伸长 \(Y\mapsto rY\) 时 \(E/r\le E'\le rE\)，纵动量 \(p=2\pi m/x\) 保持。故在同一 \(|p|<\epsilon\) 带内，伸长后 \(E'\le M\) 的计数夹于伸长前 \(E\le M/r\) 和 \(E\le rM\) 的计数间。先除以 \(x^2\)，送 \(x\to\infty\)。由 D16–D17，在任一固定 \(L>0\) 上该带的闭窗计数极限恰为
\[
 \int_{-\epsilon}^{\epsilon} 2L\, N_h(L^2-p^2;Y,Z)\,dp.
\]
的确连续段的长度 \(L-\sqrt{p^2+a}\) 加上曲线权 \(\sqrt{p^2+a}\) 等于 \(L\)。端面 \(E=L\) 对每个固定 \(a\) 只碰至多两个 \(p\)，故总测度为零，动量边界也无质量。除以 \(2\epsilon\) 再送 \(\epsilon\downarrow0\)，先取 \(M^2\) 与相关倍率都在相应累积量连续点的情形，即得 S5。随后从上方经共同连续点逼近任意 \(a\ge0\)，用右连续性包括所有原子。直接把 \(M\) 固定在原子上缩带会读到开窗。尤其 \(h=0\) 时没有调用有限空间的全零标记迹。

S5 立刻给 \(r^{-1}w(Y,Z)\le w(rY,Z)\le r w(Y,Z)\)。所以 \(w\) 在一处为零必处处为零。更一般地，对固定 \(a\ge0\)，
\[
 R\longmapsto R^{-1} N_h(a/R^2;RY,Z)
 \quad\text{非增}.                                               \tag{S6}
\]
其极限是非负、局部有限且右连续的累积量。右连续性用 \(\inf_{b>a}\inf_{R\ge1}=\inf_{R\ge1}\inf_{b>a}\)。记相应测度为 \(\sigma_h(Y,Z)\)。由 K42，\(l\ne0\) 时为空，\(l=0\) 时支撑在 \([(2\pi k/Y)^2,\infty)\)。记后者为 \(\sigma_k(Y,Z)\)，换元给
\[
 \sigma_k(Y,Z)=Y S_{1/Y}\sigma_k(1,Z).                            \tag{S7}
\]
以上只有累积量的序，尚无任意 Borel 子集上的测度序。

## 2　先读出尺度极限，再用换轴定出整体系数

置
\[
 \Phi(v)=\int_0^\infty q\exp(-q-v^2/(4q))\,dq \quad(v\ge0).
\]
它连续、正、严格递减，\(\Phi(0)=1\)。令 \(d_h\) 为 D16 中固定旁观行的热权，\(d=\sum_h d_h\)。按 [#112 L7](../physical-light112/MEASURE.md)，
\[
 d_h(t,Y,Z)=\frac8{t^2}\int\Phi(t\sqrt a)\,d\omega_h(a;Y,Z).
\]
由 S6，对所有 \(t,Y,Z>0\)，
\[
 \begin{split}
 R d_h(Rt,RY,Z)&=\frac8{t^2}\int\Phi(t\sqrt a)\,
                      d(R^{-1}S_R\omega_h(RY,Z))(a)\\
 &\downarrow\frac8{t^2}\int\Phi(t\sqrt a)\,d\sigma_h(a;Y,Z).
 \end{split}                                                     \tag{S8}
\]
因为核是趋零的递减函数，写为其负导数的尾积分，再用 \(R=1\) 时的热权支配即可。对 \(h\) 求和同样成立，乘实角相位后极限对角一致。特别 \(R d(Rt,RY,Z)\) 非增且有有限非负极限。

为避免把两个长轴的极限交换，用 \(A\) 对称性直接求 \(c(Z)\)。固定 \(Z\)，省略其下标，记 \(g(u)=u^3 b_Z(u)\)。有
\[
 g(u)-2^{-5}g(2u)=\frac u4\,[d(u,2u,Z)-d(2u,u,Z)].              \tag{S9}
\]
这是将 \(A(u,2u,Z)\) 的两种读法相减。右边 \(u\ge1\) 时有界且有极限，记为 \(j(u)\to j_\infty\)。由 #108 (13) 除以第二根空间长边平方并送该边至无穷，\(u^2 b_Z(u)\) 非负非增，故 \(g(u)=O_Z(u)\)。迭代 S9 得
\[
 g(u)=\sum_{n\ge0}2^{-5n}j(2^nu)
       \longrightarrow \frac{32}{31}j_\infty=c(Z)\ge0 .
\]
从而 S1 成立。这个证明只需单长轴测度和实换轴。

## 3　模不变性使阈值以上的质量全消失

记 \(A^\alpha(t,Y,Z)\) 为先沿 \(x\to\infty\) 除以 \(x^2\) 的读数，时间沿 \(Y\) 平移 \(\alpha\) 周。由 D16 的总热极限和逐行极限，
\[
 A^\alpha(t,Y,Z)=t^2B(Y,Z)+\sum_{k,l}e^{2\pi i k\alpha}d_{k,l}(t,Y,Z).
\]
这里全零标记贡献已与非零标记分开。对固定面积 \(tY\)，该式在 \(\tau=\alpha+i t/Y\) 上模不变。确实每个有限 \(x\) 时就可用 [K49](../physical-cone110/EXACT.md) 和整数换基，\(x,Z\) 未改动，除以 \(x^2\) 后取限即可。

由 S1、S7、S8 有
\[
 \begin{split}
 H_Z(t,Y,\alpha)
   &=\lim_{R\to\infty}R\left[A^\alpha(Rt,RY,Z)-R^4(tY)^2 C_G(Z)\right]\\
   &=c(Z)t^2Y^{-3}
      +\frac8{t^2}\sum_k e^{2\pi i k\alpha}
             \int\Phi(t\sqrt a)\,d\sigma_k(a;Y,Z).
 \end{split}                                                     \tag{S10}
\]
\(H_Z\) 同比缩放次数为 \(-1\)。故 \(F_Z(\tau)=\sqrt{tY} H_Z(t,Y,\alpha)\) 只依赖 \(\tau\)，沿用面积相等的模不变性。置 \(Y=1,\ t=y\)，省略 \(Z\)，得
\[
 F(\alpha+i y)=c y^{5/2}
  +8 y^{-3/2}\sum_{k\in\mathbb Z}e^{2\pi i k\alpha}
                 \int\Phi(y\sqrt a)\,d\sigma_k(a;1,Z).           \tag{S11}
\]
对 \(y\ge y_0>0\) 各行积分由 \(y_0\) 时可和的热权支配。因此级数在正紧段上连续，且 \(F=c y^{5/2}+O_Z(y^{-3/2})\) 在 \(y\to\infty\) 对角一致。

现作直接比较。取原始整数对求和的 Eisenstein 级数
\[
 \mathcal E(\tau)=y^{5/2}+
   \sum_{d\ge1}\sum_{a\in\mathbb Z,\,(a,d)=1}
                         \frac{y^{5/2}}{|d\tau-a|^5}.
\]
将原始对按整体符号取一次，故整数换基只重排各项。绝对和在内紧集上一致收敛。按 \(a\bmod d\) 分组并展平每一类，令 \(c_d(k)\) 为 Ramanujan 和，有
\[
 \begin{split}
 \widehat{\mathcal E}_k(y)
  &=\mathbf1_{k=0}y^{5/2}+
       y^{-3/2}\sum_{d\ge1}\frac{c_d(k)}{d^5}
       \int_{\mathbb R}\frac{e^{-2\pi i k y s}}{(1+s^2)^{5/2}}\,ds\\
  &=\mathbf1_{k=0}y^{5/2}+
        \frac{4s_k}{3\zeta(5)}y^{-3/2}\Phi(2\pi|k|y).
 \end{split}                                                     \tag{S12}
\]
积分用 \((1+s^2)^{-5/2}=\Gamma(5/2)^{-1}\int_0^\infty q^{3/2}e^{-q(1+s^2)}dq\) 后作高斯 Fourier 积分，系数为 \(\sqrt\pi/\Gamma(5/2)=4/3\)。算术和用 \(c_d(k)=\sum_{j\mid(d,k)}j\mu_{\mathrm M}(d/j)\) 绝对重排。由 \(\Phi(v)\le4e^{-v/2}\) 可见大 \(y\) 时余项对实角一致为 \(O(y^{-3/2})\)。

设 \(D=c\mathcal E-F\)。它模不变，在大 \(y\) 一致为 \(O_Z(y^{-3/2})\)，因而在整个上半平面有界。为看清这一步，取使 \(|q\tau+p|\) 最小的非零整数对，用它作整换基底行，再把实部移到 \([-1/2,1/2]\)，新虚部至少为 \(\sqrt3/2\)。固定 \(k\)，将其 Fourier 系数乘 \(y^{3/2}\) 后令 \(y\downarrow0\)。由有界性和单调收敛得
\[
 \sigma_k(1,Z)[0,\infty)=\frac{c(Z)s_k}{6\zeta(5)}.              \tag{S13}
\]
此时仅确定总量。由支撑下端 \(a\ge(2\pi k)^2\) 和 \(\Phi\) 递减，S11–S13 给 \(\widehat D_k(y)\ge0\) 对所有 \(k,y\) 成立，含零行。两式 Fourier 级数均绝对收敛，故
\[
 |D(\alpha+i y)|\le D(i y)=D(i/y)=O_Z(y^{3/2})
                                   \qquad(y\downarrow0).
\]
任取 \(\tau\)，用底行 \((n,1)\) 的整换基，其新虚部 \(y/|n\tau+1|^2\to0\)。于是 \(D(\tau)=0\)。再用 \(\Phi\) 严格递减，等号迫使 S13 的全部质量都在各自阈值上。由 S6、S7 得 S2、S3，且
\[
 \boxed{\displaystyle H_Z(t,Y,\alpha)=
        \frac{c(Z)}{\sqrt{tY}}\,\mathcal E(\alpha+i t/Y).}          \tag{S14}
\]
这里没有假定所有模不变函数都由一个级数给出。消去余项依赖逐个 Fourier 系数的符号，包括零行。

## 4　双长轴的零质量、非负余项和第三根边

S1 可独立地用 [#109 D38–D41](../../2026-12-14/physical-double109/THREE.md) 识别。先 \(x\to\infty\)，再 \(Y\to\infty\)，每次除以相应长度平方。令 \(p\in\mathbb R^2\) 为这两根轴的连续动量，固定 \(Z\)，对全部非零三维整数标记求和。其极限测度 \(\mu_Z\) 满足
\[
 \int e^{-tE+i s\cdot p}d\mu_Z
       =\frac{t^2}{R^2}b_Z(R),\qquad R=\sqrt{t^2+|s|^2}.
\]
事实上两次用 D39 得带全部标记的读数 \(t^2B(R,Z)/R^2\)。全零标记在第一次取限后为 \(t^2 B(Y,Z)\)，第二次取限后为 \(t^2 C_G(Z)\)。热加权紧性由 D37 或 K42 和半时间上界给出。

与 D41 相同的论证在二维给出非负局部有限测度 \(\nu_Z\)，满足
\[
 d\mu_Z(E,p)=2d^2p\int
      [\mathbf1_{E\ge r_a(p)}\,dE+r_a(p)\delta_{r_a(p)}(dE)]d\nu_Z(a),
 \qquad r_a(p)=\sqrt{|p|^2+a}.
\]
为说明维数这一步，先由 K42 的锥将实位移延至 \(s=-i\alpha,\ |\alpha|<t\)。沿能量卷积 \(u\,du\) 后变换只依赖 \(t^2-|\alpha|^2\)，沿两个动量方向分别作助推，变换唯一性给出不变性。令 \(v=E^2-|p|^2\)，在锥内对助推求导给卷积测度乘 \(2E\) 后为 \(k(dv)d^2p\)，在 \(v\le0\) 延零。原点附近的局部有限性可在非零动量紧盒检查，能量卷积在锥面无质量。在 \(p\ne0\) 处求两次能量分布导数得 \(2k'+4(v+|p|^2)k''\)。按 D21 用非负紧测试并送 \(|p|\to\infty\)，即 \(k''=\nu_Z\ge0\)。积分两次得到 \(k(v)=\int(v-a)_+d\nu_Z(a)\)，再次求能量导数给上式。

在 \(p\) 平面作极坐标积分，得
\[
 t^3 b_Z(t)=4\pi\int [(t\sqrt a)^2+3t\sqrt a+3]e^{-t\sqrt a}\,d\nu_Z(a)
       \quad\downarrow\quad c(Z)=12\pi\nu_Z\{0\}.                \tag{S15}
\]
故 S4 还排除了双长轴的零质量原子。更一般地，S8 减去 S2 的阈值项后保持非负，S15 减去零点项后也非负。因此在每个**有限**的 \(t,Y,Z\) 上，逐个实角 Fourier 系数均有
\[
 \widehat{A^\alpha}_k(t,Y,Z)
  -\mathbf1_{k=0}(tY)^2 C_G(Z)
  \ \ge\ \frac{c(Z)}{\sqrt{tY}}\,\widehat{\mathcal E}_k(t/Y).
                                                                    \tag{S16}
\]
特别可取无缝读数求和。对任意实角不由系数符号推出点值序。

还有两根旁观边的共同限制。由 S3 及 S5 对 \(Z\) 使用一次，
\[
 r^{-1}c(Z)\le c(rZ)\le r c(Z),\qquad
 0\le Zc(Z)\le Z^4 b_Z(Z)\le C_* .                             \tag{S17}
\]
末式用 S15 和 [#108 (8)](../../2026-12-14/physical-cusp108/README.md)。所以 \(Z c(Z)\) 非减有界，任一处正即所有 \(Z>0\) 都正。若 \(c(Z_0)>0\)，则 \(Y,Z\ge Z_0\) 时
\[
 w(Y,Z)\ge\frac{\zeta(4) Z_0 c(Z_0)}{6\zeta(5)}
                   \max\{Y/Z,Z/Y\}.
\]
反过来，即使只知某个 \(Z_0\) 有 \(w(Y,Z_0)=o(Y)\)，也足以推出 S4 对每个固定 \(Z>0\) 成立。不能由 \(c\equiv0\) 单独断定所有有限 \(Y\) 的 \(w\) 为零。

## 5　改用旁观轴上的 K52，给出每个纵整数的阈值等式

保留 [#112 LA1、LA4](../physical-lightaudit112/README.md) 的约定。取 \(h=(k,0),\ (m,k)\ne(0,0)\)。令
\[
 \Omega_{h,m}=\sum_{d\mid h}d^{-4}c_d(m) S_d\omega_{h/d},
 \qquad a_k=(2\pi k/Y)^2,\qquad
 q_{m,k}=\sum_{j\mid(m,k)}j^{-3}.
\]
则
\[
 \boxed{\displaystyle
 \Omega_{(k,0),m}(Y,Z)\{a_k\}=Q_{m,k}:=
 \begin{cases}
 \dfrac{Y c(Z)}{6\zeta(5)}\,q_{m,k}, & k\ne0,\\[4pt]
 \dfrac{w(Y,Z)}{\zeta(4)}\,q_{m,0}, & k=0 .
 \end{cases}}                                                     \tag{S18}
\]
第二行就是 O2 所用的算术，直接将 \(\sum_{d\ge1}d^{-4}c_d(m)=q_{m,0}/\zeta(4)\) 代入。以下证第一行，允许 \(m=0\)。不能直接把 S3 的下端放进有负号的 Ramanujan 和。

先对固定 \(m,h=(k,0),\ k\ne0\) 在伸长 \(Y\) 前后按重数配对。由 LA1，\(x\to\infty\) 时除以 \(2\pi x\) 的热权趋于 \(f_{\Omega_{h,m}}(0,t)\)，故在能量连续端点 \(E=L>0\) 的归一累积量趋于 \(2L\Omega_{h,m}[0,L^2]\)。半时间上界支付远尾，热变换唯一性给该弱极限。取 \(P=2\pi|k|/Y>0\)。这次沿 **\(Y\) 轴**用 [#110 K52](../physical-cone110/EXCESS.md)，保留另外两轴的整数标记 \((m,0)\)。伸长 \(Y\mapsto rY\) 时
\[
 (E-P)/r\le E'-P/r\le r(E-P).
\]
故伸长后 \(E'\le P/r+\delta\) 的根数介于原来的 \(E\le P+\delta/r\) 和 \(E\le P+r\delta\) 的根数之间。先取共同连续端点送 \(x\to\infty\)，再送 \(\delta\downarrow0\)，两端同趋 \(2P\Omega_{h,m}(Y,Z)\{P^2\}\)。利用 K42 的支撑得
\[
 \frac1r\Omega_{h,m}(rY,Z)\{P^2/r^2\}=\Omega_{h,m}(Y,Z)\{P^2\}.
\]
这里使用 \(P>0\) 才能消去前因子，因而不对 \(k=0\) 作相同推论。按 S2 逐个 \(d\) 取限，得
\[
 \lim_{R\to\infty}\frac1R
     (S_R\Omega_{(k,0),m}(RY,Z))\{a_k\}
 =\frac{Y c(Z)}{6\zeta(5)}
    \sum_{d\mid k} d^{-4}c_d(m)s_{k/d}
 =\frac{Y c(Z)}{6\zeta(5)}q_{m,k}.
\]
最后等号用 \(c_d(m)=\sum_{j\mid(d,m)}j\mu_{\mathrm M}(d/j)\)，写 \(d=jr\)，再将 \(s_{k/d}\) 的除数 \(l\) 与 \(r\) 配成 \(n=rl\)。内和 \(\sum_{r\mid n}\mu_{\mathrm M}(r)\) 只在 \(n=1\) 时非零。以上各和均有限。再将 S18 对 \(m\bmod |k|\) 取平均，左边的 Ramanujan 和仅留下 \(d=1\)，右边 \(q_{m,k}\) 的平均恰为 \(s_k\)，从而 **S3 的第一个下端在 \(k\ne0\) 时是精确等式**。

设 \(p_m=2\pi m/x\)，\(R_{m,k}=\sqrt{p_m^2+a_k}\)。对每个固定 \(P>0\)、\(k\in\mathbb Z\)，在空间 \((x,Y,Z)\) 和精确联合标记 \((m,k,0)\) 内有
\[
 \lim_{\epsilon\downarrow0}\limsup_{x\to\infty}
 \sup_{\substack{|p_m|\le P\\(m,k)\ne(0,0)}}\!
 \left|
 \frac{\#\{i:R_{m,k}\le E_i\le R_{m,k}+\epsilon\}}{4\pi x}
       -R_{m,k}Q_{m,k}
 \right|=0 .                                                      \tag{S19}
\]
固定 \(\epsilon>0\)，对任意纵整数列再选子列，使 \(p_m\to p\) 及每个固定整除事件稳定。各 \(\Omega\) 在紧段及乘正热权后按全变差收敛，非零 \(k\) 用有限和，零行用 [O1 前的共同控制测度](../physical-orderaudit112/README.md)。LA1 给能量极限在阈值 \(R_*=\sqrt{p^2+a_k}\) 处的原子权，在除以 \(4\pi x\) 的归一下为 \(\lim R_{m,k}Q_{m,k}\)。用 \(R_*\) 两侧半宽 \(\epsilon/2\) 的开窗取下端，K42 排除移动阈值以下的根，故对每个固定 \(\epsilon\) 下端偏差的正部都一致趋零。

上端若失败，可直接取 \(\epsilon_j\downarrow0\)、\(x_j\to\infty\) 和相应整数的反例，再按上述方式提取。移动窗最终包含于 \(R_*\) 的任意固定闭邻域。由弱收敛取上极限，再缩小闭邻域，得到的上端至多为同一原子权，矛盾。若 \(k=0,p=0\)，曲线权为零，连续段也没有原子，结论仍成立。

尤其当 \(c(Z)>0,\ k\ne0\) 时，任意固定宽度的上侧窗内，所有 \(|p_m|\le P\) 都必须保留至少正常数乘 \(x\) 个编号。若 \(w=0\)，对每个固定 \(k\)，任意趋零宽度的上侧窗中，所有合格纵整数的根数都一致为 \(o(x)\)。正系数时没有保证有限长度恰在锥面上，也没有给出任意预选的随 \(x\) 缩小的窗宽上的匹配下端。

## 6　任意旁观整数方向的上端

不必先在所有斜格上重建 D17。对 \(h=(k,l)\ne0\)，设 \(g=\gcd(|k|,|l|)\)，\(D=\operatorname{diag}(Y,Z)\)，
\[
 v=(-l/g,k/g),\qquad L=|Dv|,\qquad b=YZ/L,\qquad
 P=|2\pi D^{-1}h|=2\pi g/b .
\]
有
\[
 \boxed{\displaystyle
 \omega_h(Y,Z)\{P^2\}\ \le\ \frac{b\,c(L)\,s_g}{6\zeta(5)}.}     \tag{S20}
\]
在坐标方向上由 §5 为等号。一般方向只证上端。

**先用有理斜缝。** 先设 \(Y^2/Z^2\in\mathbb Q\)。取整数列 \(u\) 使 \(h\cdot u=g\)，则 \(\det(u,v)=1\)。令 \(\alpha=Du\cdot Dv/L^2\in\mathbb Q\)。在旁观平面换基并旋转，\(Du,Dv\) 变为 \((b,\alpha L),(0,L)\)。取时间列沿该平面的实际位移 \(\theta D(u-\alpha v)\)，旋转后为 \((\theta b,0)\)。

说明两张表在这个时间缝上相同。对有理 \(\theta\)，时间列在 \((Du,Dv)\) 中的投影系数有理。将时间和两根旁观列按整数换基，先取投影核的原始生成元为纯时间列，长度为原时间的整数倍。余下两列即为旁观平面两列，附有到纯时间列的有理斜缝，\(x\) 仍是另一根纯轴。此时可用 K49 旋转旁观平面，再撤销整数换基。读数在两端都来自真实有理行的格子，因为 \(Y^2/Z^2\) 和 \(\alpha,\theta\) 有理，各行均为实数乘有理行。实 \(\theta\) 由 [K17 连续性](../physical-cone110/TILTED.md) 得到。

保持 \(x,L,\alpha\) 固定，将 \(b\) 伸长为 \(Rb\)，时间取 \(Rt\)，实际纯纵移为 \(\theta Rb\)，记读数为 \(P_R(\theta;x)\)。设 \(d\) 为 \(\alpha\) 的分母。按 K17，非零频率 \(j/d\) 的系数为非负热和，零频率可有减法。置
\[
 I_R(t;x)=\int_{-1}^1(1-|\theta|)e^{-2\pi i g\theta}
                                          P_R(\theta;x)\,d\theta.
\]
三角形权对频率 \(j/d\) 给 \(\operatorname{sinc}^2(\pi(j/d-g))\)，此处 \(\operatorname{sinc}(z)=\sin(z)/z\)，在零点延为一。这一积分保留目标频率 \(g\)，以非负系数保留其他频率，并完全杀掉零频率。不能对分母可能很大的斜格直接假定纯纵移以一周为周期。

在 \(R=1\) 时，原表的 \(h\) 行全部落在这个频率，因为 \(h\cdot(u-\alpha v)=g\)。傅里叶系数相同即给这一目标频率的完整热和相同。将整个频率 \(j=dg\) 按 [K52 有理空间倾斜版](../physical-cone110/EXCESS.md) 伸长，其下端从 \(P\) 变为 \(P/R\)，且 \(E'-P/R\le R(E-P)\)。因而
\[
 I_R(t;x)\ge e^{(R^2-1)tP}\sum_{i:h_i=h}e^{-R^2 t E_i(x,Y,Z)} .   \tag{S21}
\]
不需要在伸长后的各行中继续单独标出旧的 \(h\)。

**再把斜缝转回矩形。** 在时间和 \(Rb\) 平面交换两列并按 K49 转动，原时间列成为纯空间列，原空间斜缝成为时间沿 \(L\) 的平移。记
\[
 b'=\sqrt{t^2+\theta^2 b^2},\qquad t'=tb/b',\qquad
 \theta'=\theta b^2/(b')^2 .
\]
于是新的时间和空间纵长为 \(Rt',Rb'\)，两道时间缝为 \((\theta',\alpha)\)，允许同时反射相应轴以选定符号。\(x\) 始终无缝。将 S21 除以 \(x^2\) 送 \(x\to\infty\)，用矩形普通值及非零标记热权的二次上界控制积分，得
\[
 \int_{-1}^1(1-|\theta|)e^{-2\pi i g\theta}
        A^{(\theta',\alpha)}(Rt',Rb',L)\,d\theta
 \ge e^{(R^2-1)tP} d_h(R^2 t,Y,Z).                               \tag{S22}
\]
两角的 \(A\) 即将 §3 第一式中的相位换为 \(e^{2\pi i(j\theta'+n\alpha)}\)。此处两端已全是矩形表上的读数。

S22 对所有实 \(Y,Z>0\) 成立。确实固定 \(u,v,R,t\)，由 S5 逐坐标比较并以递减核积分，\(d_h\) 随矩形边长连续，且对旁观紧盒各行有同一可和上端。例如增加一边 \(r\) 倍时，用 S5 将 \(d_h(t;rY,Z)\) 夹在 \(r d_h(rt;Y,Z)\) 和 \(r^{-1}d_h(t/r;Y,Z)\) 之间。\(B\) 由逐轴凸性连续。故两端均可由有理平方比逼近，未在无理斜格使用逐根比较。

**最后读临界权。** 将 S22 乘 \(R\)。由 \(t'b'=tb\)，S10 的共同四次项在积分中精确抵消。由 S8、S15 在 \(t',b'\) 的正紧段有统一支配，沿 \(L\) 的非零行在 S8 极限消失。因此左侧趋于 \(H_L(t',b',\theta')\) 的同权积分。S14 及模反演、实角反射给 \(H_L(t',b',\theta')=H_L(t,b,\theta)\)。这时周期为一，三角形权只留下第 \(g\) 个系数，即
\[
 \frac{b\,c(L)\,s_g}{6\zeta(5)}
       \;2\int_{\mathbb R}(\sqrt{P^2+p^2}+1/t)
                      e^{-t\sqrt{P^2+p^2}}\,dp .
\]
在右侧只留 D17 的 \(a=P^2\) 曲线原子，用 \(p=q/R\) 及 Fatou，下极限至少为
\[
 2P\,e^{-tP}\sqrt{2\pi P/t}\ \omega_h(Y,Z)\{P^2\}.
\]
因为 \(R^2(\sqrt{P^2+q^2/R^2}-P)\to q^2/(2P)\)。上面左侧的积分连同前面的 2 除以 \(2P e^{-tP}\sqrt{2\pi P/t}\) 趋于一，取 \(p=q/\sqrt t\) 后用 \(t(\sqrt{P^2+q^2/t}-P)\ge\sqrt{P^2+q^2}-P\) 在 \(t\ge1\) 支配即可。送 \(t\to\infty\) 得 S20。

**若 \(w=0\)，每个固定旁观行都没有阈值原子。** 因为 S20 右边消失，且 \(h=0\) 已由假设给出。对 \(h\ne0\)，在 LA1 的有限除数和中每个推前项的阈值也恰在 \(P^2\)，故每个 \(\Omega_{h,m}\) 都无此原子。按 S19 的闭窗上端论证，对每个固定动量上限 \(K\) 及任意 \(\epsilon_x\downarrow0\)，
\[
 \boxed{\displaystyle
 \sup_{\substack{(m,h)\ne0\\ |\mathbf p|\le K}}
 \frac{\#\{i: \mathbf m_i=(m,h),\quad
         0\le E_i^2-|\mathbf p|^2\le\epsilon_x\}}{x}
       \longrightarrow0,\qquad
 \mathbf p=2\pi(m/x,h_1/Y,h_2/Z).}                               \tag{S23}
\]
这里固定 \(Y,Z\)，故 \(h\) 只取有限集合。质量平方窗包含在余量宽 \(\sqrt{\epsilon_x}\) 的能窗中。任一违反 S23 的列都强迫同一张剩余表的 \(w\) 在所有旁观边上为正。没有用固定空间的高能密度排除单个低能离群根。

## 7　从固定空间的高动量窄窗精确读回原子

以下固定任意 \(Y,Z>0\) 及旁观整数 \(h\)。记
\[
 a_h=|2\pi h/(Y,Z)|^2,\qquad
 Q_h^*=\sum_{r\mid h}r^{-3}\,
                    \omega_{h/r}^{\rm prim}\{a_h/r^2\}
       =\sup_{(m,h)\ne0}\Omega_{h,m}\{a_h\}.
\]
等式用 [LA4](../physical-lightaudit112/README.md) 的非负除数分解，\(h=0\) 时可让 \(m\) 被越来越多的固定正整数整除。由 S18，
\[
 Q_0^*=w(Y,Z)\frac{\zeta(3)}{\zeta(4)},\qquad
 Q_{(k,0)}^*=\frac{Y c(Z)}{6\zeta(5)}\sum_{r\mid |k|}r^{-3}
                    \quad(k\ne0).
\]
令 \(N_{m,h}(\delta;x)\) 计精确标记 \((m,h)\) 内满足
\(0\le E_i(x)^2-|\mathbf p|^2\le\delta\) 的根。固定任意参考能量 \(e_0>0\)，写 \(S_{m,x}=x\sqrt{e_0^2+|\mathbf p|^2}\)。对每个预先固定的纵长 \(x_0>0\) 有
\[
 \boxed{\begin{split}
 \lim_{\delta\downarrow0}\limsup_{m\to+\infty}
     \frac{N_{m,h}(\delta;x_0)}{2\pi m}
 &=\lim_{\delta\downarrow0}\lim_{T\to\infty}
    \sup_{\substack{x>0,\ (m,h)\ne0\\S_{m,x}\ge T}}
                   \frac{N_{m,h}(\delta;x)}{S_{m,x}}\\
 &=4\pi Q_h^* .
 \end{split}}                                                     \tag{S24}
\]
两个外层极限均按窗宽单调。第二个量允许纵长趋零或趋向无穷，也允许整数固定。第一个仅在一个空间上使用高纵动量。

**上端。** 若第二个量超过所示值，取 \(\delta\downarrow0,\ S=S_{m,x}\to\infty\) 的反例列。再取子列使 \(2\pi|m|/S\to u,\ x/S\to r\) 且整除事件逐个稳定，记相应质量测度极限为 \(\Omega\)。有 \(u^2+r^2(e_0^2+a_h)=1\)。当 \(r>0\) 时，LA1 给归一根数上极限至多
\[
 4\pi\sqrt{u^2+r^2a_h}\,\Omega\{a_h\}\le 4\pi Q_h^* .
\]
这是在极限能量阈值周围先取固定闭邻域再收缩，允许 \(u=0\)。当 \(r=0\) 时 \(u=1\)，由 [#112 L31 及其独核](../physical-orderaudit112/README.md)，以任意固定 \(a_h+\eta\) 先给质量平方上端，再送 \(\eta\downarrow0\)，得到 \(4\pi\Omega\{a_h\}\) 的上端。两种情况都矛盾。在固定 \(x_0\) 上 \(S_{m,x_0}/(2\pi m)\to1\)，故第一量不超过第二量。

**下端。** 只在固定 \(x_0\) 上取 \(m>0\)。对固定 \(q\ge1\) 只看 \(q\mid m,\ 1<2\pi m/U<2\)，令 \(U\to\infty\)。按 [LA6](../physical-lightaudit112/README.md)，对每个固定 \(\delta>0\)，
\[
 \liminf_{U\to\infty}\frac{\sum_m N_{m,h}(\delta;x_0)}
                               {\sum_m 2\pi m}
 \ge 4\pi q\,\sigma_{h;q,0}\{a_h\}
 =4\pi\sum_{r\mid h}\frac{(r,q)}{r^4}
                   \omega_{h/r}^{\rm prim}\{a_h/r^2\}.
\]
分子的下端用包含 \(a_h\) 且上端小于 \(a_h+\delta\) 的开窗，K42 排除阈值以下的根。分母除以 \(U^2\) 后趋于 \((2\pi q)^{-1}\int_1^2 u\,du\)，分子对应的系数为 \(2\int_1^2u\,du\)。上式的加权平均不能超过第一量在当前窗宽的上极限。最后令 \(q\) 取前 \(j\) 个正整数的最小公倍数，\(j\to\infty\)，各项从下增加至 \(r^{-3}\) 倍的原始原子，得 S24。这里先固定模数取动量极限，未对增长的模数作平均。

所以 **\(w=0\) 等价于任一固定空间在 \(h=0\) 的第一量为零**。一旦成立，S20 使所有固定 \(h\) 的两量同时为零。在任意趋零质量平方窗上，凡 \(x+|m|\to\infty\) 都有 \(N_{m,h}=o(x+|m|)\)，此处 \(h\) 固定。反向当 \(Q_h^*>0\) 时，S24 给的是先固定窗宽的上极限，不能改成对每个预定趋零窗都给下端。

## 8　反向检验和复算

* [#108 MODELS (72)–(73)](../../2026-12-14/physical-cusp108/MODELS.md) 的连续谱保留平方体积主项。取逐次极限有
  \[
  A(t,Y,Z)=(tYZ)^2\sum_{(n,j,l)\ne0}
                (n^2t^2+j^2Y^2+l^2 Z^2)^{-4},\quad
  B(t,Z)=(tZ)^2\sum_{(n,l)\ne0}(n^2t^2+l^2 Z^2)^{-4}.
  \]
  在 \(d\) 和 \(b_Z\) 中仅保留 \(n\ne0\)。将其余格点和改写成网格宽 \(Y/t,Z/t\) 或 \(Z/t\) 的 Riemann 和，得到
  \[
  d(t,Y,Z)\sim\tfrac{2\pi}{3}\zeta(6)YZ\,t^{-4},\qquad
  b_Z(t)\sim\tfrac{5\pi}{8}\zeta(7)Z\,t^{-5}.
  \]
  确实 \(\int_{\mathbb R^2}(1+|p|^2)^{-4}d^2p=\pi/3\)，一维积分为 \(5\pi/16\)。按各坐标非增性，网格和由积分与各坐标面的积分支配，\(n\ne0\) 的尾分别至多固定倍的 \(|n|^{-6},|n|^{-7}\)。所以本例 \(C_G(t)=2\zeta(8)t^{-6}\)，但 \(w=c=0\)。它缺少原来的离散整数谱，不能否定原 Wilson 历史的额外约束。
* S2 的闭窗收敛依赖 S6。单独取 \(\delta_{a+1/R}\) 也会弱收敛到 \(\delta_a\)，其在阈值闭窗内从未有质量。S6 中每个窗须从上逼近，排除了这种伪原子。若 S12 只用分母一，则 \(k=2,1\) 的总量比误成一，实际为 \(17/16\)。
* 从项目根执行下式。程序仅用标准库，不写文件。整数和有理数核验配对窗、S9、整换基、除数权、斜缝、阈值端点和 S24 的余类密度。数值积分核验 S12、S15、S20 的高斯归一和连续谱例。程序不验证解析极限、上游物理输入或真实整数谱。

~~~sh
python3 -I -B math_tools/handoffs/2026-12-15/physical-scale113/check.py
~~~
