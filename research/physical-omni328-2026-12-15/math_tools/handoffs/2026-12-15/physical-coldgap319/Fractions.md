# 固定有理缝附近的动量矩与余类联合律

2026-12-31。沿 [Nodes](Nodes.md) 的原同史和量词，另用 [#318 Turn (7)–(9)](../physical-peaklaw318/Turn.md)、[Moments (28)–(32)](../physical-peaklaw318/Moments.md) 和 [Below B1](../physical-peaklaw318/Below.md)。全篇固定最简非平凡 \(p/q,\ q\ge2\)。写 \(P_i(S)=2\pi k_i(S)/S\)，原热时 \(x=1+v/T\)，\(L=qx\)，\(\tau=Y/T\in[\tau_0,M]\Subset(0,\infty)\)，\(|v|\le V_0\)。常数可依赖这些固定范围及 \(q\)。真角改成 \(p/q+\beta\) 后只在实轴取有限阶 Taylor 系数。

**结论。** 对每个固定整数 \(j\ge0\)，
\[
\boxed{\quad
 e^{-aY}\left[
 \sum_i e^{x\mu_i(Y)} e(p k_i(Y)/q)\,P_i(Y)^j
 -q^j\sum_i e^{L\mu_i(Y/q)}\,P_i(Y/q)^j
 \right]=O_{q,j}(e^{-c_{q,j}Y}) .\quad}                         \tag{M1}
\]
第二项读换轴后的真实普通空间 \(Y/q\)，热时间 \(qx\)。 \(j=0\) 的两份平台精确相消。奇次时第二项为零。式中 \(a\) 是原单位截面的首值。

于是沿 [Spectrum (12)](Spectrum.md) 的取列，对有界实 \(u,v\) 有
\[
 \boxed{\quad
 e^{-aY}\left[\sum_i e^{x\mu_i(Y)}e(p k_i(Y)/q)
                      e^{iuP_i(Y)/\sqrt T}-h\right]
      = E(\tau)e^{v\tau a_*}+o(1).\quad}                          \tag{M2}
\]
在 \(T\Delta\to D<\infty\) 时，右边来自同一批实际全零有限能量根。删这批根及 [#318 Window](../physical-peaklaw318/Window.md) 的真实中心全零窗后，每个固定模数的余类与 \((P/\sqrt T,\mu/T)\) 联合极限均匀独立，按有限测度的乘积分解理解。\(D=\infty\) 时只删中心窗。这个结论覆盖所有正倍长的紧段和两种压强支。

## 1　平移后的整数节点

取 \(\ell\) 满足 \(p\ell\equiv1\bmod q\)，\(\rho=\ell/q\in[-1/2,1/2]\)，取 \(j_0\) 使 \(qj_0+p\ell=1\)。记
\[
 r=Y/(qL),\qquad c=qLa,\qquad H=2+h,\qquad B=\log H/\log(2+\log H).
\]
以 \(L\) 为单位，两旁观实边为 \(1/L\)，压强减法仍按原实际四体积。令 \(F_L(s,t)\) 为 [Mixed M6](../physical-shearroot316/Mixed.md) 的真迹，周期为 \((1,s),t(s-1,1-s)\)。参数 \(s\) 仅在此作剪切。

原周期 \(E=(x,Yp/q+xs),\,K=(0,Y)\)，换到基 \((qE-pK,\ell E+j_0 K)\)，以 \(L\) 为单位即
\[
 A=(1,s),\qquad C=(\rho,r+\rho s).
\]
在 \(r_0=N-\rho,\ r=r_0(1+s)\) 时，\(C-NA=(-r_0,r_0)\)。所以恰有
\[
 F_L(s,r_0/(1-s))
   =\sum_i e^{x\mu_i(Y)}e(p k_i(Y)/q)e^{isxP_i(Y)},\qquad
           Y=qLr_0(1+s).                                         \tag{M3}
\]
整格先取相容有理 \(x,s\)，再用真实整数权的实连续性。每层固定阶 Taylor 的余项用稍高阶的绝对矩支付，见 [#317 Axis (2)–(5)](../physical-momenttower317/Axis.md)。分母先固定，不在原格上把非整数倍周期删去。

## 2　一条共同的有限簇

记 \(\lambda=L A(L)\)，即新单位短截面在 \(s=0\) 的最大指数。P3 给
\[
 \lambda/(qL)=A(qx)/q \le bx+\Delta/(q^2x)
                              \le a+O_{q,V_0}(T^{-1}).
\]
故 \(\lambda\le c+O(T^{-1})\)。所有 \(r\) 只在 \(r\asymp T\) 的正紧倍数段上使用，区间可略扩。定义
\[
 X_j(r)=\sum_i e^{x\mu_i(qLr)}e(p k_i(qLr)/q)(ixP_i(qLr))^j
                              -h\mathbf1_{j=0},
\]
\[
 U_j(r)=\sum_i e^{L\mu_i(Lr)}(iL P_i(Lr))^j-h\mathbf1_{j=0}.
\]

若 \(\lambda\ge c/2\)，取 #318 Turn 在新单位的切线 \(\lambda-\delta>0\)，与余根、非零紧整数均隔固定距离。阈值只需 \(\lambda\) 有正下端，旁观边在固定正紧段。令 \(\mathcal I\) 为切线上方的全部副本，\(\alpha_l(s)\) 为其对数根簇。若 \(\lambda<c/2\)，则用空簇，取切线 \(3c/4\)。记
\[
 U^*_j(r)=\left.\partial_s^j\sum_{l\in\mathcal I}
                   e^{r\alpha_l(s)/(1-s^2)}\right|_{s=0}.
\]
每个固定 \(j,d\) 有
\[
 \partial_r^d[e^{-cr}(U_j-U_j^*)]=O(e^{-c' r}),\qquad
 |e^{-cz}U_j^*(z)|\le C(1+|z|)^D e^{CB}\quad
                    (|z-r|\le\epsilon r).                      \tag{M4}
\]
非空时第一条即 #318 Moments (28)，使用物理动量 \(LP\) 和 \(i^j\) 的因子，奇次两边均为零。第二条是 (29)。从新首值 \(\lambda\) 改成 \(c\) 时，\((\lambda-c)r\) 有共同上端。空簇时对 \(j=0\) 用普通 A277.2 从一时积分两次，\(j>0\) 的实轴界用 [#317 Axis (A)](../physical-momenttower317/Axis.md) 的任意小指数损失版，在 \(\lambda+\epsilon<c\) 处取固定余量，再以 Axis §3 在单位盘取长边导数即可。两种情形的 \(B=o(T)\)。

同时对任意固定 \(j\)，有
\[
 e^{-cr_0}\left.\partial_s^j\left[
 F_L(s,r_0/(1-s))-h-\sum_{l\in\mathcal I}
                 e^{r_0\alpha_l(s)/(1-s)}\right]\right|_{s=0}
                           = O(e^{-c' r_0}).                    \tag{M5}
\]
这是 #318 Turn (9) 及 Moments §1 的固定混导版本。为核对平移量，在其 \(t=N-w\) 中取 \(w=\rho\)；沿曲线取导只用 \((0,N-\rho)\) 的有限阶 \((s,t)\) 导和 \(O_j(N^j)\) 的乘数。混导的差商可用 \(|w|\le3/4\) 的粗界和实参数整函数系数上端，因 \(5-w>4>2\)，M6、M10 的可和余量仍固定。先对各有理 \(w\) 固定做 \(s\) 的幂迹围道，有限根在中心的紧整数均为零，故同一簇的分步因子为 \(e^{-w\alpha_l(s)}\)。所得中心导恒等式再在实 \(w\) 上连续化、取导。若为空簇，按 Axis §1 在 \(e^{-3c/4}\) 附近取圈，远离一且无首根极点，不越平台极点，仍得 M5。只用同层系数的取导界，其常数不要求各单根有共同解析半径。

## 3　带奇阶的三角递推与插回

记 \(D_j=X_j-U_j^*\)。比较 M3、M5 中的 \(s^j\) 项，用 \(r_0/(1-s)=r_0(1+s)/(1-s^2)\)，有
\[
 e^{-cr_0}\sum_{l=0}^j
       \frac{r_0^{\,j-l}}{l!(j-l)!}\partial_r^{j-l}D_l(r_0)
                           =O(e^{-c'r_0}).                      \tag{M6}
\]
这里包含所有奇阶，单独的非平凡角色读数在 \(s\) 上未必为偶函数。

证每个 \(j,d\) 均有 \(\partial_r^d(e^{-cr}D_j)=O(e^{-c' r})\)。在 \(j=0\) 用真实逆元缝换基和 N12，紧非零标记的一时总权有界，间隔固定，故去缝误差及其固定阶长时导数均为 \(O(e^{-c'r})\)（已除 \(e^{cr}\)）。再用 M4。假设低阶结论成立，M6 给当前阶在每个 \(N-\rho\) 的指数小上端。原矩的绝对实轴界由 [#318 B1](../physical-peaklaw318/Below.md) 给
\[
 e^{-cr}\sum_{k_i\ne0} e^{x\mu_i(qLr)} |xP_i(qLr)|^j
                                   \le C(1+r)^{j/2}.
\]
在 [#318 Moments (30)](../physical-peaklaw318/Moments.md) 的有限角色压缩中，按最小代表 \(\xi\) 复制 \(|\xi|^j\) 份，系数乘 \(i^j\operatorname{sgn}(\xi)^j e(p\xi/q)\)，模数沿 \(q\) 的整除链取尽。四分之一热时用稍高偶阶粗矩，无平凡行。小对角元仍可取指数小余量。因 \(qL\) 有固定上下界，M4 和该估计给
\[
 |e^{-cz}D_j(z)|\le C(1+r)^D
     \exp(CB+C|\Im z|^2/r)\qquad(|z-r|\le\epsilon_j r).
\]
按 #318 Moments (32) 后的留数插值，使中心 \(r_0=N-\rho\)，分母用 \(\sin\pi(z-r_0)\)，高斯因子取 \(e^{-A(z-r_0)^2/r_0}\)。矩形两竖边在距中心 \(\lfloor\delta r_0\rfloor+1/2\)，两横边高度为 \(\pm\delta r_0\)。先取 \(A>C+1\)，再取 \(\delta\) 小，四边均得 \(e^{-c'r_0+CB}\) 量级，中心固定小盘的留数和只读上述平移节点。Cauchy 在邻域内取任意固定阶导，归纳完成。结合 M4 除掉 \((ix)^j\) 即 M1。

## 4　固定动量测试

对 \(j\ge1\)，M1 用阶 \(2j\)，再按原绝对矩和 B1，即得
\[
 e^{-aY}\sum_i e^{L\mu_i(Y/q)}
       |q P_i(Y/q)/\sqrt T|^{2j}\le C_{j,q}.
\]
由 [Nodes R3](Nodes.md)，换后 \(k_i\ne0\) 的归一热权至多 \(C e^{-c\Delta Y}\)。若 \(D<\infty\)，同一热权由 [Spectrum (16)](Spectrum.md) 趋零，因热时 \(qx\) 留有严格余量且空间 \(Y/q\to\infty\)。故 Cauchy–Schwarz 给换后的第 \(j\) 阶绝对矩趋零。当 \(D=\infty\) 时还得 \(O_{j,q}(e^{-c_{j,q}\Delta Y})\)。M1 遂使原非平凡角色的每个正阶缩放矩趋零。零阶由 R2 确定。

最后删去实际中心窗，零阶变动 \(O(Y^{-1/2})\)，正阶不动。所得带角色复测度由 B1 的正测度控制，固定实 \(v\) 的偏置也如此。任一弱极限的动量边缘都有各阶矩的一致可积性，并由正极限的全部动量指数矩支配。按指数级数恢复 Fourier 读数，得 M2。也可直接在实轴用有限 Taylor 余项和 B1 的极限偶矩上端，再送阶数无穷。固定有界 \(u,v,\tau\) 的移动列均适用。对每个固定模数作 Fourier 反演，并用较大实热偏置控制尾，即得所述联合律。

M2 的 \(o(1)\) 只用于每个固定分母和有界扩散频率。有限阶导数各有自己的常数，未将 M1 的指数率传给整个 M2，亦未覆盖 \(|\theta-p/q|\asymp Y^{-1}\)。
