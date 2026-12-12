# 三轴环面上实际最短路和零能定时

固定紧连通群 \(G\)，李代数非阿贝尔简单，允许非单连通。内积为指定忠实酉表示的归一实迹给出的度量。空间三周期 \(L_i\ge4\)，从大到小记为 \(L\ge M\ge l\)，\(V=LMl\)。所有几何常数只依群及内积。沿用 [JOINT (G1)](../spatial-joint80/JOINT.md)，极大环面 \(\mathbb T=\mathfrak t/\Gamma\)，中心表 \(\mathcal Z=Z(G)^3\)。取轴角 \(x_i\) 和局部常边坐标 \(u_i=x_i/L_i\)，故
\[
 |d x|_L^2=V|du|^2,\qquad
 W(x)=\sum_{\alpha,p}
 \left[\Omega\big(p+(\alpha(x_i)/L_i)_i\big)-\Omega(p)\right],
 \quad \Omega(p)=2\operatorname{arsinh}\sqrt{\sum_i\sin^2(p_i/2)} .
\]
\(p_i=2\pi k_i/L_i,\ 0\le k_i<L_i\)，根取正负两份。\(W\) 是常边场 \(\Gamma(x)_{v,i}=\exp(u_i)\) 上的真实协变频率差。提升 \(x\) 改变时离散谱重排。下文记 \(S(z)\) 为从单位到 \(z\in\mathcal Z\) 的最小加权弧长，权为 \(\sqrt{2W}\)，允许全部绕数。

对每个 \(z\ne1\)，有**实际取到** \(S(z)\) 的路。可使 \(z_i=1\) 的坐标全程不动。在环面作连续实提升并取零能定时后，写时长为 \(T_z\)，全表弧长为 \(\ell_z\)，有
\[
 \boxed{\begin{split}
   V|\dot u|^2/2&=W(x),\qquad
   \int_0^{T_z}\big(V|\dot u|^2/2+W(x)\big)\,dt=S(z),\\
   T_z&\le C\sqrt{Ml}\,(1+\log(L/M))\le C'L,\qquad T_z/S(z)\le CL,\\
   \ell_z&\le C\sqrt V/l\le CL,\qquad
   \max_t\sqrt V\,|\dot u(t)|\le CL,\qquad
                   {\rm Lip}(\dot u)\le C .
 \end{split}}                                                       \tag{K1}
\]
这些界无需长宽比限制，也无需离开中心后所有根都正则。极值在 \(\mathbb T^3\) 与共同 Weyl 商上相同。这里只对可同时进入一个极大环面的三元组论证。

## 1　有限热和

对 \(s>0\) 置
\[
  B(s)=\prod_{a=1}^3\max(1,L_a/s),\qquad
  \tau(s)=\sqrt{V/(sB(s))},\qquad
  A(s)=\tau(s)B(s)/s=\sqrt{V B(s)/s^3}.
\]
\(s(z)=\min_{i:z_i\ne1}L_i\)。若 \(\delta_i=\operatorname{dist}_{\mathbb T}(x_i,Z(G))\)，记
\[
                 \rho(x)=\max_i\delta_i/L_i .
\]
用 \(d_0\) 表示 \(u\) 环面上的普通乘积距离，\(\rho\) 与 \(d_0(x,\mathcal Z)\) 在因子 \(\sqrt3\) 内相同。

取 \(r>0\)，定义
\[
 \begin{split}
   F_i(r,a)&=\sum_{p_i}\exp[-r(2-2\cos(p_i+a/L_i))],\\
   F(r,\theta)&=\prod_i F_i(r,\theta_i),\qquad
   f(r)=\frac1{2\pi}\int_{-\pi}^{\pi}e^{-r(2-2\cos t)}\,dt .
 \end{split}
\]
对 \(\theta_\alpha(x)=(\alpha(x_i))_i\)，由 [SPECTRAL §1](../small-flat71/SPECTRAL.md) 的对数积分，
\[
       W(x)=\sum_\alpha\int_0^\infty
        [F(r,0)-F(r,\theta_\alpha(x))]\, f(r)\,\frac{dr}{r}.          \tag{K2}
\]
确实 \(\log(1+\lambda/v)=\int e^{-rv}(1-e^{-r\lambda})\,dr/r\)，对 \(v=2-2\cos t\) 的均匀角积分恰给 \(\omega(\lambda)\)。各特征值的积分有限。\(F_i\) 对 \(a\) 的 Fourier 系数非负，因为将
\(e^{-2r}\exp(r e^{\mathrm it})\exp(r e^{-\mathrm it})\) 展开后，离散和只保留频数为 \(L_i\) 倍数的项。故 \(0<F_i(r,a)\le F_i(r,0)\)，也有
\[
 \max_i U_i(\exp x_i)\le W(x)\le\sum_i U_i(\exp x_i).
\]
这里 \(U_i\) 为 [AXIS (1)](../spatial-flux76/AXIS.md) 的精确单轴势。将任意一轴置零不会增大 \(W\)。

记 \(|a|_{2\pi}\) 为模整圈距离。对 \(r\ge1\)，
\[
 \begin{split}
 f(r)&\asymp r^{-1/2},\qquad
 F_i(r,0)\asymp 1+L_i/\sqrt r,\\
 F_i(r,a)&\le C F_i(r,0)\exp[-c r |a|_{2\pi}^2/L_i^2],\\
 F_i(r,a)&\ge c_D F_i(r,0)\quad (r\le D L_i^2,\ D\text{ 固定}).
 \end{split}                                                        \tag{K3}
\]
把每个相角取在 \([-\pi,\pi]\)，\(2-2\cos t\asymp t^2\)。上端先留半份最小角价，再对等间距 Gaussian 求和。下端若 \(L_i/\sqrt r\) 大，则取角绝对值至多 \(1/\sqrt r\) 的项。否则取最近的一个角，其价至多 \(\pi^2D\)。同一比较给连续 \(f\) 的界。

## 2　势的低端、轴尺度和径向连接

取一条最短根的 Weyl 轨道 \(\mathcal O\)。它生成整个根格。先看实张成空间，它在每个根反射下不变，每根或在该空间、或与之正交，故由不可约性已张成全部。对任一根 \(\gamma\)，取 \(\alpha\in\mathcal O\) 不与之正交。平行情形已得 \(\gamma=\pm\alpha\)，否则
\(\alpha(\gamma^\vee)=2(\alpha,\gamma)/|\gamma|^2\) 为绝对值小于二的非零整数，故
\(s_\gamma\alpha-\alpha=\pm\gamma\)。因此 \(\mathcal O\) 上所有角同时为零模整圈的群元恰为中心。由紧性、有限中心和单位处线性张成，
\[
       \max_{\alpha\in\mathcal O}|\alpha(x_i)|_{2\pi}\ge c\delta_i .
\]
当 \(\rho>0\) 时，对达到最大值的轴取这样的根，用 (K3) 于
\(D/\rho^2\le r\le2D/\rho^2\)，\(D\) 为充分大固定数。得
\(F(r,\theta_\alpha)\le F(r,0)/4,\ F(r,0)\asymp B(1/\rho)\)。
因 \(\rho\le C/l\)，可保证所用 \(r\ge1\)。由 (K2)，
\[
 \boxed{\quad W(x)\ge c \rho B(1/\rho),\qquad
      W(x)\le C \sum_i B(L_i)\delta_i/L_i .\quad}                  \tag{K4}
\]
第一项在零点按连续性读。第二项用 [SHAPE (1225)](../small-shape76/SHAPE.md)，其中 \((1+L_j/L_i)(1+L_k/L_i)\asymp B(L_i)\)。该文用群距离，此处可用环面距离，因中心有限，靠近中心两种距离相等，余处由紧性可比。若某一轴 \(\delta_i\ge a>0\)，其单轴势同时有
\[
           U_i(\exp x_i)\ge c_a B(L_i)/L_i
\]
直接来自 (1225)，或在该轴单独用 (K4)。

在各轴分别取距 \(x_i\) 最近的中心 \(z_i'\)，将其到 \(x_i\) 的一条最短环面线段以共同参数 \(v\in[0,1]\) 走完。记所得路为 \(x(v)\)。有
\[
        \max_{0\le v\le1} W(x(v))\le C W(x),\qquad
                         \int |du|\le\sqrt3\rho(x).                \tag{K5}
\]
确实当 \(\delta_i\) 小于固定群常数，沿此段每一根角从整圈沿直线走到绝对值至多 \(\pi\) 的代表。按 [AXIS (3)](../spatial-flux76/AXIS.md) 的一维行列式对数公式，单轴势沿段不减。其余轴 \(\delta_i\) 有固定正下端，用 (K4) 后的上、下端比较。最后用单轴势之和及最大值界。这里不需 \(W\) 沿任意三元射线单调。

作单轴投影和逐轴拼接，由 [AXIS (6)](../spatial-flux76/AXIS.md) 及 [SHAPE (1225)](../small-shape76/SHAPE.md)，有
\[
  S(\xi_i(v))=S_i(v)\asymp A(L_i)\quad(v\ne1),\qquad
       c\sqrt V/L^{3/2}\le S(z)\asymp A(s(z))\le C L^2.             \tag{K6}
\]
上端可直接逐轴用长度 \(O(\sqrt V/L_i)\) 的线段和 (K4)。下端因从一个中心走到另一个中心必经过固定宽的离中心带，在该轴的 \(U_i\) 下端取足。\(A(s)\) 随 \(s\) 不增，\(A(l)=LM/l^2\)，\(A(L)=\sqrt V/L^{3/2}\)。


## 3　奇异长度空间中的极小路

在 \(u\) 环面上定义
\[
 d_W(p,q)=\inf\int\sqrt{2VW(x)}\,|du|
\]
取绝对连续路径。它是与 \(d_0\) 拓扑相同的真距离。上端可用 \(\sqrt{2V\max W}\,d_0\)。下端令 \(a=d_0(p,q)>0\)，对任一路径用半径 \(r=d_0(p,x)\)。排除每个中心 \(z\) 的半径值 \(d_0(p,z)\) 两侧长 \(a/(4|\mathcal Z|)\) 的区间，在 \([0,a]\) 余下长度至少 \(a/2\)。在这些半径上，\(\rho\ge c a\)，由 (K4) 及 \(|dr|\le |du|\) 得
\[
                  d_W(p,q)\ge c\sqrt V\,a^{3/2}.
\]
相应的壳积分只须对所留半径的示性函数取原函数，再沿绝对连续路作链式法则。故 \(d_W\) 空间紧。取近最短路的加权长度中点，过收敛子列即得精确中点。对两半依次二分，按等距性和完备性得到参数 \(s\in[0,d_W(p,q)]\) 的等距路。若端点某些坐标均为单位，可以先限制到那些坐标固定为单位的子环面。投影只减权及速度，故该子环面中任意两点的内在加权距离与全空间相同。

有限 Weyl 商的普通距离取
\(\overline d_0([p],[q])=\min_\sigma d_0(p,\sigma q)\)，三个方向同时用同一 \(\sigma\)。任一商上绝对连续曲线可等速率提升。为见此，将分割逐步加密，从固定起点起在各分点选使相邻距离达到商距离的代表。分点间取线段，单段长度至多商曲线在该段的弧长。由其速度绝对可积，所得路列有一致收敛子列，投影极限是原路。任两时刻的距离上端由两侧向外取分点后再取极限，故极限提升绝对连续，速度至多商速度，反向由投影收缩。权 \(W\) 共同 Weyl 不变，中心端点各自固定，故两个问题有相同距离。此处不把三个坐标分别按三个无关的 Weyl 群折叠。

## 4　低势段的逗留时间

令上述等距路从单位到 \(z\)。在 \(W>0\) 的每个紧子段，\(d_W\) 的局部长度元是 \(\sqrt{2VW}\,|du|\)。具体地，固定正势点，在足够小球内用连续权的上下端夹住长度。离开此球要付正的距离，故两点充分近时可限球内求下界。让球缩小即得局部微分式。因而 \(u\) 在这些子段绝对连续，且
\[
        \sqrt{2VW(x(s))}\,|du/ds|=1\quad\text{几乎处处}.
\]
中心只可能经过有限次，因为等距路单射。以下证两份奇异积分可积，进而这条路本身是允许的普通绝对连续路径。

对 \(b>0\) 定义 \(R(b)>0\) 为严格递增方程
\[
                     R\, B(1/R)=b
\]
的解。由 (K4)，\(W\le b\) 上 \(\rho\le C R(b)\)。由 (K5)，每个这样的点到选定中心的 \(d_W\) 距离至多 \(C\sqrt{Vb}R(b)\)。把所有这些参数 \(s\) 按中心分成至多 \(|\mathcal Z|\) 个集合。各集合的直径至多该上端两倍，因为等距参数的差等于 \(d_W\)。所以
\[
                 |\{s:W(x(s))\le b\}|
                              \le C\sqrt{Vb}\,R(b).
\]
即使路曾多次进出同一低势区，这个估计仍保持同一常数。

取 \(b\) 从 \(b_0=C B(l)/l\) 起二进下降，\(b_0\) 足够覆盖 \(\max W\)。在 \(b/2<W\le b\) 这一壳上，
\[
  \int\frac{ds}{\sqrt{2W}}\le C\sqrt V R(b),\qquad
  \int\frac{ds}{2W}\le C\sqrt V R(b)/\sqrt b
                =C\sqrt{\frac{V R(b)}{B(1/R(b))}} .
\]
因 \(R(2b)/R(b)\in[2^{1/4},2]\)，且 \(R(b_0)\le C/l\)，第一项相加至多 \(C\sqrt V/l\)。特别 \(du/ds\) 在有限个缺点两侧的积分有限，由路连续性得 \(u\) 在全段绝对连续，加权弧长积分确为 \(S(z)\)。

对第二项按 \(R=R(b)\) 分段。

* \(R\le1/L\) 时上端 \(C\sqrt{VR}\) 的总和至多 \(C\sqrt{V/L}\)。
* \(1/L<R\le1/M\) 时上端至多 \(C\sqrt{V/L}\)，项数至多 \(C(1+\log(L/M))\)。
* \(R>1/M\) 时用 \(B(1/R)\ge LMR^2\)，上端为 \(C\sqrt{l/R}\)，总和至多 \(C\sqrt{Ml}\)。

故 \(T_z=\int ds/(2W)\le C\sqrt{Ml}(1+\log(L/M))\le C'L\)。另将 \(W\le 1/L\) 单独二分，其总用时由第一段估计至多 \(C\sqrt{V/L}\le CL S(z)\)，最后一步用 (K6)。余段用时直接至多 \(L S(z)/2\)。这给 (K1) 所需的时长作用比。

## 5　定时后速度

取 \(t(s)=\int_0^s ds'/(2W)\)，其逆为 Lipschitz 因 \(W\) 有界。按此时间取连续环面提升，得几乎处处 \(\sqrt V\,|\dot u|=\sqrt{2W}\)，全表弧长 \(\ell_z=\int ds/\sqrt{2W}\)。由 (K4) 与 \(\max B(L_i)/L_i\le C L^2\)，最大速度至多 \(CL\)。任一其他定时曲线有
\[
       V|\dot u|^2/2+W\ \ge\ \sqrt{2VW}\,|\dot u|,
\]
故新路还极小化自身时长上的作用。

最后 \(\Omega\) 在动量坐标全局 Lipschitz，故 \(W\) 对 \(u\) 的 Lipschitz 常数至多 \(CV\)。用内段紧支光滑试方向 \(q(t)\)，将实提升换成 \(u\pm\varepsilon q\)，由上述固定时长极小性得
\[
             \left|\int\dot u\cdot\dot q\right|\le C\int |q|.
\]
这说明弱二阶导数属于 \(L^\infty\)，上端与周期无关。速度取其连续版本，零能等式处处成立，两个中心端点速度均零。因此 (K1) 全部成立。取变分时没有要求势跨根碰撞壁可微。

