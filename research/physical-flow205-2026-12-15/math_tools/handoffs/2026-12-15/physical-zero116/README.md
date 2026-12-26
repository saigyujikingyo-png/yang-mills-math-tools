# 第 116 轮　小正根的四体积项与层移计数

**长轴谱底的条件结论。** Z22–Z25 将纵向整数投影在长轴上的热和算到一次修正，误差为 \(O(e^{-c\sqrt{tL}})\)。Z35–Z41 进一步要求长轴质量平方测度 \(\omega=\sum_h\omega_h(Y,Z)\) 若非零，则在其正谱底 \(g^2\) 的右邻域满足 \(d\omega(a)\ge c(a-g^2)^{-1/2}\,da\)。这个限制排除孤立最低点，允许最低点为非孤立奇点。§§6–9 用到 [#110 K49](../physical-cone110/EXACT.md) 的实际旋转等式，已扣去的全零标记体积项在每个实角都保持不变。

固定[原相接口](../../2026-12-14/physical-roofaudit100/BRIDGE.md)的一张相容 Wilson 实表，保留原群、历史、完整 Gauss 正转移谱、共同四体积减法、正整数重数和联合平移。每次先完成原加细及扩盒，再按 \(u_n=2^n u_0\) 读实表。采用 [#107 (3)–(6)](../../2026-12-14/physical-mark107/README.md) 的记号。假定全尾 \(X_nJ_n=O(1)\)，考虑所有满足
\[
                 m_j\to\infty,\qquad
         b_{m_j+d}\to0\quad(d\in\mathbb Z\text{ 逐个固定})             \tag{Z1}
\]
的列。把 \(Z_{m_j}-h_{m_j}\) 和所需标记一起取完聚点，记作 \(G\)。以下所有继续伸缩都作用在这些聚点上。

**条件归约。** 沿用 [#115 Y3–Y9、Y27–Y31](../physical-shape115/README.md) 在 Z1 族上的输入，局部化及依赖见 §1。记 \(S=(x,y,z)>0,\ V=xyz\)。存在仅依赖 \(G\) 的离散多重集 \(\mathcal V_G\subset(0,\infty)\)，满足
\[
 \begin{split}
 &\sup_{G,\ b>0}\#(\mathcal V_G\cap[b,2b])<\infty,\\
 &\mathcal E_G(S)=V\mathcal V_G\ \sqcup\ \mathcal E_G^{\,\rm rem}(S),\\
 &\inf_{G,\ S\in I}\inf\mathcal E_G^{\,\rm rem}(S)>0
                       \qquad(I\Subset (0,\infty)^3).               \tag{Z2}
 \end{split}
\]
这里 \(\mathcal E_G\) 为 [#108 (7)](../../2026-12-14/physical-cusp108/README.md) 的全部正能量。第一部分的每一份都可以在**三维全零标记**中取走。即使第一部分向零积聚，它对普通迹的全部贡献也能按四体积逐项扣去。
\[
 \boxed{\begin{aligned}
 R_G(v)&=\sum_{\nu\in\mathcal V_G}
                 (e^{-v\nu}-\mathbf1_{\nu<1}),\\
 G(t;S)&=R_G(tV)+c_G+A_G(S)t^2+\lambda_G(S)t
          +\sum_{E\in\mathcal E_G^{\,\rm rem}(S)} e^{-tE}.
 \end{aligned}}                                                    \tag{Z3}
\]
\(c_G\) 与空间无关，\(\lambda_G\) 是 Y31 的一次项。去掉 \(R_G+c_G\) 后，**每一份固定层移的加性常数都消失**。Z2 把 Y29 的任意阶小量提升为实际多重集中的精确等式。

Z3 也给出 §5 的原层下降公式。它说明固定窗计数的下降在局部族中有一类十分特殊的来源。本文未用 Z3 消去非零 \(A_G\) 或剩余标记谱，仍不能凭 Z1 单独断言严格初值。没有在原运行核验全尾费用、局部压强或原相接口。

## 1　局部输入与沿原层的编号

用 [#108 子列审计 §3](../../2026-12-14/physical-windcheck108/PRESSURE.md)。任意固定正紧空间盒的首指数一致趋零，因为可固定 \(k\) 使盒内 \(2^kS\) 的各边至少一，并使用
\[
                 a_{m_j+d}(S)\le V\,16^k b_{m_j+d-k}.
\]
全部 Z1 聚点构成固定整数移位封闭的紧族。确实取一列这样的聚点，对角选择逼近层，使前 \(j\) 份所用逼近的误差至多 \(1/j\)，同时 \(\max_{|d|\le j}b_{n+d}\le1/j\)。用 #107 (3) 的共同紧盒界、凸割线及所引标记紧性再提取。对每一固定 \(k\in\mathbb Z\)，取 \(r=2^k\) 后有
\[
 G^{[r]}(t;S)=G(rt;rS)-\Delta_k,\qquad
 \Delta_k=\lim_j(h_{m_j+k}-h_{m_j}),\qquad
 \mathcal E_{G^{[r]}}(S)=r\mathcal E_G(rS).                        \tag{Z4}
\]
在需要时共同提取所有这些固定的 \(k\)。能谱等式可用三阶导数消去常数，或直接从原谱缩放得到。

这里使用 [#114 E1](../physical-energy114/README.md) 与 [C1、C34–C35](../physical-cusp114/README.md) 的纸面输入。E1、C1 在已取完的单张表和固定旁观边上使用。C34 中令 \(M_{G_j}(t_j;t_j)\le M_{G_j}(L;L)\) 时，先固定 \(L\)，再用上述局部紧族，最后送 \(L\to\infty\)。伸缩任意旁观对只用 Z4。由此 [#115 PA5–PA8](../physical-paudit115/README.md) 或 [YA4–YA6](../physical-yaudit115/README.md) 的长轴输入仍在同一个族上统一。Y4 在固定 \(\eta>0\) 的短时实轴上由 Z4 及聚点上的逐轴二次上端给出，门槛允许依赖 \(\eta\)。Y5 在任何固定半平面截断及固定紧集只需该处的首指数趋零。Y3 先后送层号、步长，再在极限上选择长轴。PA8 的低端指数项把长轴取成大常数倍的 \(1+\log(1/a)\)，高端负幂次数任意大，故 Y29 的每个**固定**正整数幂均可得到。Y30–Y31 再只用 Z4、Y29 和紧盒中心差。这里没有采用 #115 全尾计数最终非增，亦不把长轴或谱窗与原层同时放开。以上是对所用移位量词的核对，未从有限格重建 E1、C1 的上游证明。

按 [ZA3–ZA4](../physical-zeroaudit113/README.md) 的总行版本取全部空间共用的整数编号。具体说，合格阈值 \(\eta\) 处用 [#108 (68)](../../2026-12-14/physical-cusp108/REAL.md) 的 \(C_\eta(S)\) 减同一基点的值作相对编号，重根拆副本。由 [R2](../../2026-12-12/physical-thermal85/ROOTS.md)，任何两端在正紧窗中的编号一一对应。令 \(E_i(S)\) 表示第 \(i\) 份，允许编号向下无界。把任一轴乘 \(a\ge1\)，得到 \(S'\)，则
\[
      a^{-1} E_i(S)\le E_i(S')\le a E_i(S),\qquad
      f_i(S):=E_i(S)/V\text{ 逐轴非增}.                           \tag{Z5}
\]
Z4 引起的共同编号平移不影响 Z5。下文只比较同一张表上的同一编号，标记留到 §4 处理。


## 2　实谱中的相对空窗在一个统一复圆盘内保持

### 2.1　结论

固定另两边 \(Y,Z\)，在一边 \(x\) 上读正根。取 \(x_0,Y,Z\) 落在固定正紧段中。给定 \(0<a\le1\) 及固定 \(\sigma>0\)，假定
\[
         E_i(x_0)/(a x_0)\notin[e^{-\sigma},e^\sigma]
                             \quad\text{对全部 }i.                 \tag{Z6}
\]
在 #115 Y4–Y9 对应的有限原层、步长 \(\eta\) 的复行列式上，用未修正倒根 \(\ell\) 和复空间长度 \(\zeta\) 写
\[
                         u=\frac{1-\ell}{\eta a\zeta}.
\]
存在 \(\rho>0\)，只依赖紧段、\(\sigma\) 与同一运行的共同上端，在 \(|\zeta-x_0|\le\rho x_0\) 上对全部倒根有 \(|u|\ne1\)。这条判定在每次固定 \(G,x_0,Y,Z,a\) 后，对充分小的 \(\eta>0\) 及继而充分晚的实现层成立。实际门槛无需统一。任一固定的有界上端 \(a\le a_*\) 也适用，常数可依赖 \(a_*\)。

于是两个这样的空窗 \(a_-<a_+\) 之间的整簇根，在同一相对圆盘上有全纯的幂和
\[
                     L_k(\zeta)=\sum_{i\ {\rm in\ cluster}}
                                    (E_i(\zeta)/\zeta)^k,\qquad k\ge1,
 \qquad                \Im L_1(\zeta)\le0\quad(\Im\zeta\ge0).       \tag{Z7}
\]
此式的右端求和只在实径上定义，复点用全纯延拓理解。圆盘稍缩后，\(-L_1'\) 在实径上非负，且任意两点的值之比有共同上端，恒零时用两向乘法不等式。若仅对每个实根知道 Z5，并不能获得与空窗中心无关的复圆盘。

### 2.2　有理函数与中心化全纯和

取一个大整数 \(m>2B+10\)，其中 \(B\) 为 Y4 的幂，并令
\[
 T_m(u)=\left(\frac{4u}{(1+u)^2}\right)^m,\qquad
 F_{p,q}'(u)=\frac{u^{p-1}}{(1+u)^{p+q}},\quad F_{p,q}(0)=0.
\]
直接求导有
\[
              T_m=4^m m(F_{m,m+1}-F_{m+1,m}).                     \tag{Z8}
\]
两份原函数均为有理函数。把 Y7 中的原点消去阶数统一取成 \(m\)。对 \(F=F_{p,q}\)，令 \(Q_F\) 为
\((F(u)-F(\infty))/(1-\ell)^m\) 在 \(\ell=0\) 的 \(m-1\) 次 Taylor 多项式，写
\[
 U_F=F(u)-F(\infty)-(1-\ell)^m Q_F,\qquad V_F=\sum_\ell U_F .
\]
两项在零处至少消到 \(m\) 阶，尾端至少衰减 \(m\) 次。由 Y5–Y8，在一个只依赖 \(m\) 与紧段的相对半圆上，先送实现层再送 \(\eta\downarrow0\)，有
\[
 \sup_{\Im\zeta\ge0}(\Im V_F)_+=o(1),\qquad
 V_{T_m}=\sum_{|\ell|>1/2} T_m(u)+o(1).                            \tag{Z9}
\]
第二式也在整个圆盘一致，\(V_{T_m}\) 指按 Z8 作同一线性组合。复核如下。在 \(|\ell|\le1/2\) 时，\(U_F=O_a(\eta^m|\ell|^m)\)，在 \(|\ell|>1/2\) 时修正项为 \(O_a(\eta^m|1-\ell|^m)\)。Y6 的六次和给总误差 \(O_a(\eta^{m-2B})\)。Z8 中两个无穷端常数精确相消。对上半圆上其余的 \(F\) 项先限制 \(|1-\ell|\ge\delta\)。Y5 极限满足 \(-2\arg\zeta\le\arg u\le0\)，足够窄的半圆内 \(\Im F(u)\le0\)。再在固定 \(\eta,a\) 下送 \(\delta\downarrow0\)，其余项绝对值由 \(O_{\eta,a}(\delta^{m-6})\) 支付。这也说明在 \(|\ell|>1/2\) 的根中
\[
            \sum_\ell(\Re T_m(u))_-=o(1)
                       \quad\text{在整个圆盘一致}.                \tag{Z10}
\]
确实将角度再缩至 \(2m|\arg\zeta|<\pi/3\)，有 \(|\arg(u/(1+u)^2)|\le|\arg u|\)，因为 \(1+u\) 的辐角夹在 \(0,\arg u\) 之间。所用小圆和角度均可先于 \(a\) 选择。式中 \(o(1)\) 都是上述先层号后步长的上极限。

需要一个与 \(a\) 无关的振幅控制。取圆盘实径内部两固定相对端点 \(s_1<x_0<s_2\)。由 [#115 PA5 后的逐对取限](../physical-paudit115/README.md) 得
\[
   \lim_{\eta\downarrow0}\lim_n[V_F(s_1)-V_F(s_2)]
    =\sum_i [F(E_i(s_1)/(as_1))-F(E_i(s_2)/(as_2))]
    \le C_m.                                                       \tag{Z11}
\]
若需指定子列，两端取同一实现列。两根参数之比由 Z5 夹在固定正紧段。每个差的上端为 \(C_m\min(v_i^m,v_i^{-m})\)，其中 \(v_i=E_i(s_1)/(as_1)\)。以 Y27 对 \(E_i\le1\) 分二倍窗，\(E_i\ge1\) 时用短时三点差的 \(O(R^6)\) 计数，得一致可和。从而上端不依赖 \(a\)。这里两端的低能常数按原层同号抵消，靠零误差付 \(O_{\eta,a}(\delta^{m-2})\)，远尾用更短热时间和 \(U_F\) 在 \(\ell=0\) 的 \(m\) 次消去。随后步长趋零时，低段加回共同常数后用 \(O_a(E^m)\)，高段用 \(O_a(E^{-m})\)。同证在单个中心点有
\[
                 \lim_{\eta\downarrow0}\lim_n V_{T_m}(x_0)
                         =\sum_i T_m(E_i(x_0)/(a x_0)).             \tag{Z12}
\]

### 2.3　由实径控制复圆盘

令大圆半径为 \(R\)，可取 \(s_{1,2}=x_0\mp R/4\)。在上半圆周记 \(u_0=-\Im V_F\ge-\delta\)，\(\delta=o(1)\)。关于实径奇反射，Poisson 公式给
\[
 -V'_F(x_0+hR)=\frac{2}{\pi R}\int_0^\pi
      \frac{(1-h^2)\sin\phi}{(1-2h\cos\phi+h^2)^2}
                  u_0(x_0+R e^{i\phi})\,d\phi .
\]
在 \(|h|\le1/2\) 除掉 \(\sin\phi\) 的核有绝对正常数上下界。把 \(u_0+\delta\) 代入再减去误差，对 \(-1/4\le h\le1/4\) 积分，用 Z11 得
\[
        \int_0^\pi |u_0(x_0+Re^{i\phi})|\sin\phi\,d\phi\le C_m+o(1).
\]
对任意复内点 \(|\zeta-x_0|\le R/2\)，普通 Poisson 核在 \(e^{i\phi}, e^{-i\phi}\) 处之差为 \(O(\sin\phi)\)，由两分母均离零得到。故 \(|\Im V_F|\) 在半径 \(R/2\) 上有同类上端。调和内点梯度估计及 Cauchy–Riemann 等式在半径 \(R/4\) 上给
\[
             |V_F(\zeta)-V_F(x_0)|
                 \le (C'_m+o(1))\,|\zeta-x_0|/R.                 \tag{Z13}
\]
这个估计没有把 \(V_F(x_0)\) 本身当有界量。Z8 给 \(V_{T_m}\) 的相同估计。

现在固定一个合格 \(m_0\)，Z11 的二倍窗求和同样给 \(\sum_i T_{m_0}(E_i(x_0)/(a x_0))\le C\)。在 Z6 成立时，把 \(m\) 取大到 \(C\,\operatorname{sech}^{2(m-m_0)}(\sigma/2)<1/8\)。这是因为 \(4v/(1+v)^2=\operatorname{sech}^2((\log v)/2)\)。由 Z12–Z13，在一个与 \(a\) 无关的相对小圆盘内有 \(|V_{T_m}|<1/2\)。若某根 \(|u|=1\)，则 \(|1-\ell|=\eta a|\zeta|\) 保证 \(|\ell|>1/2\)，而 \(T_m(u)=\cos^{-2m}(\arg(u)/2)\ge1\)。Z9–Z10 不允许其余项抵消这一个单位。矛盾。这证明了 Z6 所需的复空窗。

两道这样的无根圆周都是 \(\ell\) 平面中绕一的圆，可用 \((1-\ell)/(\eta\zeta)\) 作统一轮廓坐标。圆环内根数锁定于实中心的有限簇。在实中心先用原层正紧窗收敛及 \(a_n\to0\)，再用 \((1-e^{-\eta E})/\eta\to E\)，即可核对根数。按轮廓积分取此坐标的任意正整数幂和，得到有限层的全纯函数，复模由根数乘 \(a_+^k\) 控制。先取实现层极限，再取步长极限，实径识别可稍缩圆盘、用 Z5 保持两道实空窗。正规族和唯一性给 Z7，Y5 给所需虚部符号。前述 Poisson 导数式在 \(\delta=0\) 时直接给两点导数比较。这一步适用于碰撞和任意重数。


## 3　对角缩短的任意幂小量给出严格体积律

令 \(\mathbf1=(1,1,1)\)。对每一份 Z5 编号，定义
\[
     \nu_i=\lim_{r\downarrow0} f_i(r\mathbf1)
           =\sup_{S>0} f_i(S)\ \in(0,\infty],\qquad
     \mathcal V_G=\{\nu_i:\nu_i<\infty\}.
\]
上确界等式由逐轴非增给出。任意固定正紧空间盒的 \(f_i(rS)\) 都夹在两个对角值之间，故有相同的极限。取任意 \(b>0\)，先取 \([b,2b]\) 内任意有限组 \(\nu_i\)。令 \(r\) 为足够小的固定二进幂，在 Z4 的新表上，这组能量全部落入 \([r^4 b/2,2r^4 b]\)。Y27 给出与组大小及 \(b\) 无关的上端，故 Z2 第一式成立。

在 Z4 的缩放表上写
\[
             e_i(r)=rE_i(r\mathbf1)=r^4 f_i(r\mathbf1).
\]
逐轴用 Y29，对每个固定 \(N\ge1\) 得
\[
 0\le 16e_i(r)-e_i(2r)\le C_N e_i(r)^{N+1}
                                      \qquad(e_i(r)\le 1/4).       \tag{Z14}
\]
中间两步起始能量至多 \(2e_i(r),4e_i(r)\)，最后换时间单位再乘二。反向 Z5 始终给 \(e_i(r)\le4e_i(2r)\)。因此有一个统一小常数 \(\epsilon_0>0\)，只要 \(e_i(1)\le\epsilon_0\)，就可逐次往回推得 \(e_i(2^{-j})\le8^{-j}e_i(1)\)。具体取 \(4\epsilon_0\le1/4,\ 4 C_1\epsilon_0\le8\)。由 Z14 的 \(N=1\) 以及这个几何和，乘积
\(\prod_{j\ge1}(1-C_1 e_i(2^{-j})/16)\) 有统一正下端，故
\[
                  e_i(1)\le\epsilon_0\ \Longrightarrow\
                        \nu_i\le C e_i(1)<\infty .                 \tag{Z15}
\]
对每个已知 \(\nu_i<\infty\) 的编号，Z14 还给
\[
        0\le \nu_i-f_i(r\mathbf1)\le C_{N,\nu_i}r^{4N}
                  \qquad(r\downarrow0\text{ 取二进幂}).           \tag{Z16}
\]
事实上每一步的密度差至多 \(C_N r^{4N}\nu_i^{N+1}/16\)，向下求和即得。

固定 \(\nu\in\mathcal V_G\)，记 \(J_\nu=\{i:\nu_i=\nu\}\)。取 \(b_-<\nu<b_+\) 严格隔开这组与左右邻组，若邻组不存在或为无穷同样可取。由序号单调，只需这组和两个相邻编号的收敛，即知充分小 \(r\) 时，在全部 \(S\in[1/2,2]^3\) 上
\[
   \{i:b_-<f_i(rS)<b_+\}=J_\nu ,
\]
而且两道阈值各有固定相对宽度的空窗。用 Z4 改到单位大小的缩放表上，沿第一轴取 \(a_\pm=r^4 YZ b_\pm\)，其中 \(Y,Z\) 是缩放后的两根旁观边。此时 Z6 正好适用，两圆的相对半径不依赖小 \(r\)。另外两轴也如此。

写
\[
            D(S)=\sum_{i\in J_\nu}(\nu-f_i(S)).
\]
此函数非负逐轴非减。固定另外两坐标在 \([r/2,2r]\)，由 Z7 得 \(\partial_xD\) 在 \([r/2,2r]\) 上任意两点的值满足两向固定倍数比较。因归一后只是把 \(-L'_1\) 乘同一正常数，全段至多需要固定数目的重叠圆盘。这里的比较常数允许依赖 \(G,\nu\) 及两道空窗，**与 \(r\) 无关**。故
\[
 \begin{split}
 D(2r,Y',Z')-D(r,Y',Z')
    &\le C[D(r,Y',Z')-D(r/2,Y',Z')]\\
    &\le C D(r,Y',Z').
 \end{split}
\]
将三根坐标各做一次得 \(D(2r\mathbf1)\le C_*D(r\mathbf1)\)。取固定的 \(N\) 使 \(2^{4N}>C_*\)，由 Z16 对任何充分小的二进 \(r\) 有
\[
        0\le D(r\mathbf1)\le C_*^j D(2^{-j}r\mathbf1)
                      \le C_{N,\nu} r^{4N}(C_*2^{-4N})^j .
\]
令 \(j\to\infty\) 得零。由非负性和单调性，得到一个开立方内部的严格等式
\[
            E_i(S)=\nu V \qquad(i\in J_\nu,\ 0<x,y,z<r_0(\nu,G)).
                                                                     \tag{Z17}
\]
这里先由空窗固定 \(C_*\)，再在独立的 Y29 中任选幂。直接让 Y3 的有理核阶数同时决定 Harnack 常数和尾幂，无法从上式读出同样的结论。

## 4　传到所有空间并除去全零标记

### 4.1　延拓的是重数条件

先固定一根可变轴 \(x\) 及其余两边。在任意 \(x_*>0\)，取两道严格空窗包围候选能量 \(\nu x_*YZ>0\)，允许其中没有根。Z7 的各次幂和及 Newton 恒等式给出这个有限簇的局部首一多项式，变量取 \(E/x\)。沿实径，候选点 \(E/x=\nu YZ\) 的重数至少为 \(k=|J_\nu|\)，等价于多项式及前 \(k-1\) 次变量导数在该点全为零。局部簇大小不足 \(k\) 时这个条件处处不成立。因此由实解析唯一性，只要在一段开区间成立，便在整条正轴成立。具体地，已成立开段若有有限正端点，在这个端点取局部多项式即可越过。依次沿三轴将 Z17 延拓到整个正空间。这里得到的是多重集包含，不要求按序号的根在越过别的根后仍保持原公式。

要把这 \(k\) 份完全留在三维零标记中，先固定任一空间轴为纵轴，记为 \(x\)。固定 \(Y,Z\)，对每个整数 \(d\ge2\) 和每个纵非零余类 \(j\bmod d\)，其在时间 \(t>0\) 上的热和是
\[
         H_j(t;x)=d^{-1}\sum_{a=0}^{d-1}
                        e^{-2\pi i ja/d} G^{a/d}(t;x,Y,Z).
\]
由 [K3–K6](../physical-cone110/README.md)，对每个固定步长 \(\eta>0\)，\(H_j(n\eta;x)\) 在复 \(x\) 右半平面全纯，内紧集上至多按 \(n\) 多项式增长。这里先约分角度，换轴后时间为 \(x/q\)，新空间为 \(qn\eta\)，\(q\mid d\)。共同常数在非零余类中消掉。实轴上该行无原子减项，按 [K42](../physical-cone110/EUCLIDEAN.md) 的 \(2\pi/x\) 下端为通常正热和。故 [R3](../../2026-12-12/physical-thermal85/ROOTS.md) 的实径阶乘和半矩形延拓直接给
\[
       D_j(w,x)=\exp\left(-\sum_{n\ge1}H_j(n\eta;x) w^n/n\right)
\]
在 \(w=0\) 附近的级数以 \(w\) 整函数延拓，实径为该行的普通行列式。于是
\(D_j(e^{\eta\nu xYZ},x)\) 实解析，而且在 \(x\) 足够小时不为零，因为 \(\nu xYZ<2\pi/x\)。其零点只可能离散。在任一正紧 \(x\) 段，候选处的纵整数由 K42 有界，取一个充分大的 \(d\) 就可分清零与非零。

故对这一纵轴，候选处有纵非零根的形状集沿每条相应坐标线为零测集。该集合可测，例如用各非零余类热和在正时间的矩恢复热加权谱测度，再用连续窄窗由上逼近候选图像。形状上的可测性也由固定标记在正紧窗中的连续配对给出。三轴分别用 Fubini 后，在稠密的满测集上候选 \(k\) 份全可选为三维零标记。用固定正紧窗的保标记连续配对传到每个形状，即得所需重数。在不同 \(\nu\) 间候选点互异，故可一起删去。

### 4.2　剩余谱的统一下端

Z15 只说每个低编号的 \(\nu_i\) 有限。须再核对，较大的体积支会不会穿过早先的低编号，使极小根另有来源。这里不能逐个编号取不同的初始立方后就认定所有低根都有同一个门槛。

由 Z14–Z15 求几何和，再缩小 \(\epsilon_0\) 即有
\[
     E_i(\mathbf1)\le\epsilon_0\quad\Longrightarrow\quad
      0\le \nu_i-f_i(\mathbf1)\le C' f_i(\mathbf1)^2.               \tag{Z18}
\]
取任意小 \(u>0\)。由 Z2 已证的二倍窗上端，能在 \([u/4,u/2]\)、\([2u,4u]\) 各取一个数 \(b_-,b_+\)，使两数与全部 \(\nu_i\) 均隔开至少 \(\delta u\)，其中 \(\delta>0\) 对全部表和 \(u\) 一致。在 \(S\le\mathbf1\) 逐坐标成立时，若 \(f_i(S)\le5u\)，则 \(f_i(\mathbf1)\le5u\)，故
\(0\le\nu_i-f_i(S)\le25 C'u^2\)。对充分小的统一 \(u\) 范围，该差小于 \(\delta u/2\)。于是
\[
        b_-<f_i(S)<b_+\quad\Longleftrightarrow\quad
                          b_-<\nu_i<b_+ .
\]
区间内根数恰等于已证可扣去的候选数，故所有能量在单位立方 \([u,2u]\) 内的根都被扣去。让 \(u\) 逐档缩小即得单位立方的统一下端。任意正紧盒 \(I\) 可取统一的二进 \(r\) 使 \(S/r\le\mathbf1\) 于整个盒。Z4 中新表的候选密度为 \(r^4\mathcal V_G\)，由编号与上确界定义直接得到。若原有小能量 \(E\)，在新表上取 \(u=r E/\operatorname{vol}(S/r)\)，上段论证即能删除。因 \(S/r\) 的体积在盒中有正下端，得到 Z2 最后一式。

### 4.3　常数项与三阶导数

由 Z2 的首行，\(R_G\) 定义的级数在正紧段绝对一致收敛，且 \(R_G(v)=O(1+|\log v|)\)，\(R'_G(v)=O(1/v)\)。按 [#108 (7)](../../2026-12-14/physical-cusp108/README.md) 积分两次，并由 Y31 识别一次项，得 Z3，其中尚需证明常数 \(c_G\) 不依赖 \(S\)。取合格的 \(\eta\) 小于邻近形状剩余谱的共同下端，用 [#108 (68)](../../2026-12-14/physical-cusp108/REAL.md) 的消项式，得
\[
               c_G=C_\eta(S)+
                   \sum_{\nu\in\mathcal V_G}
                          (\mathbf1_{\nu<1}-\mathbf1_{\nu V<\eta}).
\]
有限差在此邻域局部不变，\(C_\eta\) 也局部不变，故由正空间的连通性得结论。每个 \(v=tV\) 的体积项也随任意平移保持，因为删去的全部是零标记。该项在同一面积的比较中精确相消，但对同时层移一般不能逐表忽略。


## 5　有限段谱流与均值

记 \(N_n(e)=\#\{i:w_{ni}(\mathbf1)-a_n(\mathbf1)<e\}\)，沿用开上端。令 \(k\ge0,\ r=2^k\) 为固定数。Z4 和 Z3 直接给
\[
 \boxed{\quad
  \Delta_k=c_G-c_{G^{[r]}}-\#\{\nu\in\mathcal V_G:r^{-4}\le\nu<1\}.
  \quad}                                                          \tag{Z19}
\]
确实 \(R_G(r^4v)-R_{G^{[r]}}(v)=\sum_\nu(\mathbf1_{r^4\nu<1}-\mathbf1_{\nu<1})\)。删去这两份体积项和 \(c\) 后，两张表严格按 Z4 伸缩，三次项以上的正谱及 \(A,\lambda\) 自行缩放。取 \(e\) 低于 Z2 的单位立方统一下端，且 \(e,r^{-4}e\notin\mathcal V_G\)。由 §4.3 的常数公式与 Z19，
\[
 \boxed{\quad
  \lim_j[N_{m_j}(e)-N_{m_j+k}(e)]
           =\#\{\nu\in\mathcal V_G:r^{-4}e\le\nu<e\}. \quad}       \tag{Z20}
\]
两端计数差为整数，故最终取此值。若端点碰根，只能先用合格的内外阈值夹逼。\(N_n(e)\) 同时计入所有负能量和零点，不要求一个随 \(j\) 移动的阈值。以首能归零谱读同一开窗也有相同的差，因为首指数趋零且两端阈值都合格。

\(c_G\) 对整个族一致有界。取一个固定小区间，在其中选合格的 \(\eta\) 低于统一下端，由 [#115 PA1 的第二式](../physical-paudit115/README.md) 的 Taylor 估计和 Z2 首行即可。令 \(\mathcal T\) 表示共同向前移一层，可在包含所有移位和常数的双向轨道闭包上使用，以免同一 \(G\) 的后继没有预先选定。对任何移位不变概率平均，Z19 给
\[
                 \mathbb E\Delta_1
          =-\mathbb E\#(\mathcal V_G\cap[1/16,1))\le0.              \tag{Z21}
\]
可测性可从 Z5 的可数阈值编号取得，\(\nu_i\) 在二进缩放取上确界，\(c_G\) 在可数稠密阈值中选第一个合格者即可。均值为零当且仅当几乎每张表 \(\mathcal V_G\) 为空，因为 Z4 把这一个半开窗搬到覆盖正半轴的整组半开窗。无需概率极限时，对任一轨道的固定前 \(k\) 步，Z19 已直接给 \( \Delta_k/k=-k^{-1}\#(\mathcal V_G\cap[16^{-k},1))+O(1/k)\)。

### 为什么 Z21 不能独自排除 Z1

仅就普通迹、正能整数谱和各个形变比较，取
\[
                  R(v)=\sum_{i\in\mathbb Z}
                      (e^{-16^i v}-\mathbf1_{i<0}).
\]
小端按几何级数、大端按指数级数绝对收敛。\(R(16v)=R(v)-1\)。每个空间的能量 \(E_i=16^i V\) 全为零标记、单位重数，Z5、Y27、Y29 及 Z19–Z21 全部成立，所有同面积差为零。甚至可把这个体积函数直接加给任一已有的形式剩余表，保留所有普通同面积差、标记亏量和二阶原子，层移常数每步减一。若使用原 \(h_n\) 的归一线性条件，则减去一份共同实常数即可恢复该条件。这只检验剩余表的代数，未构造一条原 Wilson 实史，也未保证加入后仍满足原史中所有对所选表的附加要求。

在实际单向层列中 \(h_n\ge1\)，负均值不能维持整条尾段。Z1 给的很长局部段起始热秩可随段增长，允许出现固定步下降。#115 PA13 对上升位置的限制还允许这些段之间由较高压强层补回。因此，若要从 Z1 推得严格初值，尚需对非体积的 \(A_G,\lambda_G,\mathcal E^{\,\rm rem}_G\) 或对回升区间另作限制。Z3 把后一问题与在零端出现无限个体积支的问题分开。

## 6　双长轴的剩余迹与整数动量的两项式

固定 \(G,Y,Z\)，只投影纵向整数 \(m\)，保留全部旁观整数。下文的常数可依赖这一组选择。省略两根旁观边，写
\[
 \begin{split}
 A(x)&=A_G(x,Y,Z)=x^2 B+d(x),\qquad B=B_G(Y,Z),\\
 \lambda(x)&=\lambda_G(x,Y,Z),\\
 H^\alpha(t;x)&=\sum_{E_i\in\mathcal E_G^{\,\rm rem}(x,Y,Z)}
                           e^{-tE_i} e^{2\pi i m_i\alpha},\qquad H=H^0 .
 \end{split}
\]
按 [#108 (10)](../../2026-12-14/physical-cusp108/README.md) 及 C34，\(0\le d(x)\lesssim e^{-c x}\) 于 \(x\ge1\)。所引 C34 可用于这一处，因为 (10) 只计三维非零标记。接下来要对 \(H\) 中的**全部剩余根**证明长轴下端。

### 6.1　纵长趋于无穷时不再有漂移的极小编号

沿一条正紧长度段，去掉 Z2 的体积根后，余下的总有序根仍满足 Z5 的两向倍率。说明这一点是因为只在两端删除若干配对不能直接得到两向界。Z2 在整段上给剩余正谱共同下端。每个正紧窗的有序谱连续，减去一组连续的体积根后仍在合格端点的窗内连续且局部计数恒定。故可从最低根起排序。某个剩余有序根在 \(x_0\) 处为 \(E>0\)，在其附近必落入 \(x_0\) 处**整个**重根簇的延续中。Z5 对这个簇的每一份从 \(x_0\) 起都给出相同的两向倍率。于是沿 \(\log x\)，剩余根对数从每个基点向两侧有局部斜率绝对值上端一。积分右上导数或用首个违反点即得全段比较。有限端点处不可能逃向无穷或零，故有限性亦可延续。

在 (67) 的弦中，按剩余次序取的覆盖与原覆盖几乎处处相等。对每个合格的正阈值 \(v\)，由 ZA4 的总行版本，覆盖等于两个空间在 \(v,rv\) 的相对低端计数之差。Z3 的常数公式给
\[
       C_v(S)=c_G+
         \sum_\nu(\mathbf1_{\nu V<v}-\mathbf1_{\nu<1})
            +\#\{E\in\mathcal E_G^{\,\rm rem}(S):E<v\}.
\]
体积项与常数在这一差中全消，余下正是剩余有序根的覆盖。

用 [#114 C22、C26 的非负弦估计](../physical-cusp114/README.md)，或用 [#115 PA6](../physical-paudit115/README.md) 在两倍伸长上读这一覆盖。置 \(E=E_i^{\rm rem}(x),\ E'=E_i^{\rm rem}(2x)\)。于是对 \(x\ge2\) 有
\[
       e^{-2xE}\big((xE)^2-(xE'/2)^2\big)\le C x^2 e^{-c x}.
\]
实际上在 PA6 的左侧只留一条 \((E'/2,E)\) 并积分 \(v\) 就够了。因 \(xE\ge E_i^{\rm rem}(1)\ge c_0>0\)，若 \(E\le c/4\)，则充分大的 \(x\) 上 \(E'\ge3E/2\)，门槛与编号无关。若 \(E>c/4\)，则 \(E'\ge c/8\)。从一个充分大的固定二倍段出发，其上正下端由 Z2 给出，向前迭代，再补上早段，得
\[
       \inf_{x\ge1,\ i} E_i^{\rm rem}(x)>0,\qquad
             |H^\alpha(t;x)|\le C x^2 e^{-c t}\quad(t,x\ge1).       \tag{Z22}
\]
第二式在时间一用 [#108 (7) 的二阶和](../../2026-12-14/physical-cusp108/README.md) 除以共同下端的平方，逐轴二次上端给 \(O(x^2)\)，再放大时间即可。常数 \(c>0\) 以下允许减小。

对 \(x\le t\le2x\) 用普通换轴及 Z3，得到
\[
        xt\big(\lambda(t)/t-\lambda(x)/x\big)
          =t^2d(x)-x^2d(t)+H(t;x)-H(x;t).
\]
右侧为 \(O(x^2 e^{-c x})\)，沿二进段相加并补齐中间实点，得
\[
        \lambda(x)=\ell x+q(x),\qquad |q(x)|\lesssim e^{-c x}
                   \quad(x\ge1) .                                \tag{Z23}
\]
这里 \(q\) 是一次系数的余项，和原层压强 \(q_n\) 分开。

### 6.2　保留每个实角，指数误差统一

令 \(1\le t\le L,\ A_0=tL\)，\(\alpha\) 为纵向时间缝角，写
\[
       r_{d,b}=(d^2t^2+L^2(d\alpha-b)^2)^{1/2},
       \qquad d\ge1,\ b\in\mathbb Z,\ (d,b)=1.
\]
用 [K49](../physical-cone110/EXACT.md) 和 [O4 前的模不变性](../physical-orderaudit112/README.md)。将最短原始周期 \(r\) 转成空间列，时间为 \(U=A_0/r\)，保留余缝。这里还允许最短列为 \(d=0\) 的原空间。总有 \(t\le r\le C\sqrt{A_0}\)，上端用鸽巢原理在 \(1\le d\le\lceil\sqrt{L/t}\rceil\) 取 \(\|d\alpha\|\le1/\lceil\sqrt{L/t}\rceil\)。由 Z3、Z22–Z23，
\[
 \begin{split}
 G^\alpha(t;L)-R_G(tLYZ)-c_G-B A_0^2-\ell A_0
  &=U^2 d(r)+Uq(r)+O(e^{-c\sqrt{A_0}})\\
  &=\sum_{d,b}^{*}
     \left[\frac{A_0^2}{r_{d,b}^2}d(r_{d,b})
                +\frac{A_0}{r_{d,b}}q(r_{d,b})\right]
                              +O(e^{-c\sqrt{A_0}}).                 \tag{Z24}
 \end{split}
\]
星号指上列 \(d\ge1\) 的原始对，\(d(r)\) 仍表示二次系数余项。第一行的 \(r^2\) 费用吸收入稍慢的指数。任何另一条无向原始周期与最短列的平行四边形面积至少 \(A_0\)，故长度至少 \(A_0/r\gtrsim\sqrt{A_0}\)。在长为 \(M\) 的圆盘内有 \(O((1+M)^2)\) 个周期点，因为其间距至少一。额外项按 Z23 及 \(d\) 的指数上端可和。若最短列本身为原空间，\(L\ge\sqrt{A_0}\) 也容许略去。以上论证对 \(A_0\) 充分大成立，其余 \(1\le t\le L\) 的紧区间可并入常数。没有丢掉短向转轴的余缝坐标，它的全部热和受 Z22 支配。

记 \(K_m(t;L)\) 为 \(H^\alpha(t;L)\) 的第 \(m\) 个 Fourier 系数，\(p=2\pi m/L,\ R_y=\sqrt{t^2+y^2}\)，\(c_d(m)=\sum_{b\bmod d,\,(b,d)=1} e^{-2\pi i mb/d}\)。将 Z24 逐个原始分母展平，取 \(y=L(\alpha-b/d)\)，得
\[
 \boxed{\begin{aligned}
 K_m(t;L)&=L F_m(t,p)+Q_m(t,p)+O(e^{-c\sqrt{tL}}),\\
 F_m(t,p)&=\sum_{d\ge1}\frac{c_d(m)}{d^2}
       \int_{\mathbb R} e^{-ipy}\frac{t^2}{R_y^2}d(dR_y)\,dy,\\
 Q_m(t,p)&=\sum_{d\ge1}\frac{c_d(m)}d
       \int_{\mathbb R} e^{-ipy}\frac t{R_y}q(dR_y)\,dy .
 \end{aligned}}                                                     \tag{Z25}
\]
误差对全部 \(m\in\mathbb Z,\ 1\le t\le L\) 一致。零行还要减掉 \(t^2d(L)+tq(L)\)，已被误差吸收。各级数绝对收敛，用 \(|c_d(m)|\le d\)。这把 [LA1](../physical-lightaudit112/README.md) 在合并所有旁观整数后的首项，补成一个不依赖纵长的修正和指数误差。这里说修正不依赖纵长，是指其自变量 \(m,t,p\) 给定。只有 \(m=0\) 时 \(p=0\) 对一切 \(L\) 同时成立。


## 7　长轴质量平方测度在正谱底至少有平方根量

用 [LA3 及其后 Fourier 反演](../physical-lightaudit112/README.md) 与 [#112 L7](../physical-light112/MEASURE.md)。记 \(\omega=\sum_h\omega_h(Y,Z)\) 为全部旁观整数的长轴质量平方测度。若 \(\omega\ne0\)，令 \(g=\inf\{\sqrt a:a\in\operatorname{supp}\omega\}\)。由 C21 有 \(0<g<\infty\)。本节证明
\[
       \boxed{\qquad \omega([g^2,g^2+\delta])\gtrsim_{G,Y,Z}
                      \sqrt\delta\qquad(0<\delta\ll_{G,Y,Z}1).\qquad} \tag{Z26}
\]
这是正谱底。它与双长轴的零质量平方点或原迹的二阶零原子均不同。该不等式也允许 \(g^2\) 处有原子。

若无严格初值，由 [#108 子列绕数 §3](../../2026-12-14/physical-windcheck108/PRESSURE.md)，Z1 的每张表上都有 \(A_G\not\equiv0\)。此时对任意固定 \(Y,Z\) 都有 \(\omega\ne0\)。否则 L7 给 \(d(t,Y,Z)\equiv0\)，K7 把非零标记沿两根旁观边配回固定这对，代入 [#108 (10)](../../2026-12-14/physical-cusp108/README.md) 可将时间缩短一个固定倍率，得到全部旁观对的 \(d\equiv0\)。由对称性 \(A_G(x,y,z)=c(xyz)^2\)，与 #108 (8) 合用得 \(c=0\)。

### 7.1　从纯纵零行的两个长度得到正测度

用 \(S_d\) 表示 \(a\mapsto d^2a\) 的推前，\(\varphi(d)\) 表示 Euler 函数。由 Z25 及 LA3 中 \(p=0\) 的变换，写
\[
 \begin{aligned}
  \Omega&=\sum_{d\ge1}\frac{\varphi(d)}{d^4}S_d\omega,\\
  \mu(dE)&=4\pi\int
     [\mathbf1_{E\ge\sqrt a}\,dE+\sqrt a\,\delta_{\sqrt a}(dE)]\,d\Omega(a),\\
  F(t)&=F_0(t,0)=\int e^{-tE}\,d\mu(E),\qquad
                     \mu([0,E])=4\pi E\,\Omega([0,E^2]).
 \end{aligned}                                                       \tag{Z27}
\]
这里 \(\omega\) 为质量平方测度，\(\mu\) 为能量上的**单位纵长**计数极限。核对分母，LA3 的 \(H(dt,dy)\) 展平付 \(1/d\)，其零频处 \(f_\omega(0,dt)=d^{-1}f_{S_d\omega}(0,t)\) 再付 \(1/d\)，外面已有 \(1/d^2\)。全零三维标记的谱在 §6 已经保留在 \(K_0\) 中。

令 \(\sigma_L=\sum_{i\ {\rm rem},\, m_i=0}\delta_{E_i(L)}\)，保留全部整数重数。Z25 在 \(m=0\) 给两个关键事实
\[
 \begin{gathered}
     L^{-1}\sigma_L\longrightarrow\mu
                        \quad\text{在连续紧支撑测试下},\\
 \left|\int e^{-tE}\,d(\sigma_{2L}-\sigma_L-L\mu)(E)\right|
                   \le C e^{-c\sqrt{tL}}\qquad(1\le t\le L).
                                                                    \tag{Z28}
 \end{gathered}
\]
第一式只需固定 \(t=1,2,\ldots\)，乘 \(e^{-E}\) 后用 \(e^{-E}\) 的多项式逼近。第二式在两个纵长用同一 \(t\)，故 \(Q_0(t,0)\) 精确抵消。右端的有号差中只有 \(\mu\) 需要正性。直接对单个长度使用首项，未知的一次修正会使以下小窗论证失效。

### 7.2　按副本消去两张离散谱的所有低能点

令 \(0<\epsilon\le\min(1,g/2)\) 先固定，并取 \(g+\epsilon\) 为 \(\mu\) 的连续点。记
\[
         a=e^{-g-\epsilon},\qquad
         k=(\sigma_L+\sigma_{2L})([0,g+\epsilon]).
\]
在 \(y=e^{-E}\) 中，将这 \(k\) 份能级写成 \(y_i\ge a\)。目标是证明
\[
                       k\ge c_1 L\sqrt\epsilon
                     \qquad(L\gg_\epsilon1) .                     \tag{Z29}
\]
常数 \(c_1>0\) 与 \(\epsilon\) 无关。设 \(T_j\) 为第一类 Chebyshev 多项式，\(T_j(\cos\theta)=\cos(j\theta)\)，写
\[
    n=\lceil\epsilon^{-1/2}\rceil,\quad
    b_j(y)=T_j(2y/a-1),\quad
    P(y)= b_M(y)^2\prod_{i=1}^k
       \left(\frac{b_n(y)-b_n(y_i)}{1+b_n(y_i)}\right)^2 .          \tag{Z30}
\]
\(M\) 稍后取为 \(L\) 的一个小固定比例。该多项式在 \([0,a]\) 不超过一且非负，在所有 \(y_i\) 处精确为零。确实 \(b_n(y_i)\ge1\)，且前一区间上 \(|b_j|\le1\)。在 \([0,1]\) 上用单项式系数绝对和范数，有
\[
       \deg P\le2M+2nk,\qquad
       \|P\|_1\le C_0^{\,2M+2nk}                                   \tag{Z31}
\]
其中 \(C_0\ge2\) 只依赖 \(g\)。由 \(a\ge e^{-g-1}\) 和递推 \(b_{j+1}=2(2y/a-1)b_j-b_{j-1}\)，取 \(C_0=3+4 e^{g+1}\) 即够。每个被归一的因子在平方前范数至多 \(\max(1,\|b_n\|_1)\)。

现在考虑 \(E\in J=[g+\epsilon/4,g+\epsilon/2]\)，此时 \(2y/a-1\) 介于 \(1+\epsilon\) 和 \(1+C\epsilon\) 之间。由 \(T_j(\cosh s)=\cosh(js)\)，有
\[
   b_M(y)\ge \tfrac12 e^{c_2 M\sqrt\epsilon},\qquad
     1\le b_n(y)\le C,\qquad
       \left|\frac d{dE} b_n(e^{-E})\right|\ge c_3/\epsilon .
\]
最后一式也可用 \(T'_n(v)\ge n^2\) 于 \(v\ge1\)。每个因子在 \(J\) 上的对数平均满足
\[
    \frac1{|J|}\int_J \log\left|
      \frac{b_n(e^{-E})-b_n(y_i)}{1+b_n(y_i)}\right|\,dE
                          \ge-C_4 .                                \tag{Z32}
\]
若 \(b_n(y_i)>2C+1\)，比值模至少 \(1/2\)。其余情形，归一化后的 \(b_n(e^{-E})\) 在均匀 \(E\) 下有密度上端为绝对常数，用 \(\int_{-1}^1|\log|s||\,ds=2\) 支付即可。特别没有在每个消根因子上损失 \(|\log\epsilon|\)。按 Z27，\(\mu\) 在 \(J\) 上有严格正的 Lebesgue 密度下端 \(4\pi\Omega([0,(g+\epsilon/4)^2])>0\)，它可以依赖 \(\epsilon\)。用积分形式的算术几何平均得
\[
       \int y^s P(y)\,d\mu(E)
        \ \ge\ c_\epsilon
           \exp[-s(g+\epsilon/2)+2 c_2 M\sqrt\epsilon-2C_4 k]
                                                \quad (s\ge1).      \tag{Z33}
\]

### 7.3　同一个测试的指数上端

取 \(s=\lfloor\alpha L\rfloor,\ M=\lfloor\beta L\rfloor\)。先固定充分小的 \(\alpha>0\)，再取充分小的 \(\beta>0\)，使
\[
 \alpha+4\beta<1,\qquad
 c\sqrt{\alpha/2}-4\beta\log C_0>\alpha(g+1),
\]
其中 \(c\) 来自 Z28。若 \(k< c_1 L\sqrt\epsilon\)，取 \(c_1\le\beta/2\) 使 \(2nk\le2\beta L\)，则 Z31 允许对 \(y^s P(y)\) 的每个单项式使用 Z28。两份离散谱在 \(y\ge a\) 的项已被 Z30 消去。其余项至多用时间一热和乘 \(e^{-(s-1)(g+\epsilon)}\) 支付。Z25 在时间一给两份热和之和 \(O(L)\)。于是
\[
   L\int y^s P(y)\,d\mu(E)
       \le C L e^{-s(g+\epsilon)}
               + C C_0^{4\beta L} e^{-c L\sqrt{\alpha/2}}
       \le C' L e^{-s(g+\epsilon)} .                               \tag{Z34}
\]
将 \(c_1\) 再缩到 \(2 C_4 c_1<c_2\beta/2\)。固定 \(\epsilon>0\) 后令 \(L\to\infty\)，Z33 与 Z34 矛盾，故 Z29 成立。

使用 Z28 首式，\(k/L\to3\mu([0,g+\epsilon])\)。这给出 \(\mu([0,g+\epsilon])\gtrsim\sqrt\epsilon\)。对非连续端点可在 \([\epsilon/2,\epsilon)\) 取连续点。因 \(g+\epsilon<2g\)，Z27 只剩 \(d=1\) 一项。代入 \(\delta=(g+\epsilon)^2-g^2\) 即得 Z26。

**适用边界。** 即使不知道 \(\mu\) 在谱底处有无原子，Z32–Z33 的测试区间内仍有密度下端。这一步依赖 Z27 中的连续段。Z29 用到每根至少一份整数重数，若允许任意小实权，仅能给出不同位置的个数下端，不能转成 \(\sigma_L\) 的质量。若测得某一对旁观长度的非零 \(\omega\) 在其正谱底有 \(\liminf_{\delta\downarrow0}\omega([g^2,g^2+\delta])/\sqrt{\delta}=0\)，上述条件已不能共存。Z26 没有排除平方根或更厚的谱底，也没有证明 \(g\) 与 C25 的 \(\gamma\) 相等。

## 8　加强到离开最低点的每一档，计不同能量

上节的平方根下端还可避开最低点处的全部原子。给定固定 \(0<u<v<\infty\)，在 Z26 的条件下有
\[
 \boxed{\quad
       \omega((g^2+u\delta,g^2+v\delta))\gtrsim_{G,Y,Z,u,v}
                                \sqrt\delta\qquad(\delta\downarrow0).
       \quad}                                                       \tag{Z35}
\]
相应地，先固定充分小的 \(\epsilon>0\)，再取纵长 \(L\) 充分大，保留纵整数为零、旁观整数任意的剩余根，则
\[
  \boxed{\quad
    \#\{\text{不同的 }E_i^{\rm rem}(L)\in
                  [g+u\epsilon,g+v\epsilon]:m_i=0\}
         \ \ge c L\sqrt\epsilon\quad(L\ge L_0(\epsilon)).
       \quad}                                                       \tag{Z36}
\]
没有以重数代替不同位置。下文先给 Z36，再传回 Z35。

### 8.1　只用一个长度的根，先删掉极低处

将 Z28 第二式中的 \(L\) 改成 \(L/2\)，减小常数 \(c>0\)。对任意非负多项式 \(P\) 于 \(0\le y\le1\)，\(y=e^{-E}\)，整数 \(s\ge1,\ s+\deg P\le L/2\)，有
\[
  \frac L2\int y^s P(y)\,d\mu(E)
      \le\int y^s P(y)\,d\sigma_L(E)
               + C\|P\|_1 e^{-c\sqrt{sL}} .                       \tag{Z37}
\]
因为 \(\sigma_{L/2}\) 在右端带负号，整项可以略去。这个方向使得只需在 \(\sigma_L\) 一侧消根。

固定 \(\epsilon\) 后，低于 \(g-\epsilon\) 的所有位置数为 \(o_\epsilon(L)\)，由 Z28 的弱收敛及 \(\operatorname{supp}\mu\subset[g,\infty)\) 得到。待删的 \(k\) 个不同位置为这些点与
\(I=[g+u\epsilon,g+v\epsilon]\) 中的全部点，仍记其 \(y\) 坐标为 \(y_i\)。只需排除
\(k<\kappa L\sqrt\epsilon\)，其中 \(\kappa>0\) 与 \(\epsilon\) 无关。

### 8.2　把正测试集中在 \(I\) 内部

置 \(a=e^{-g+\epsilon}\)，在 \(0\le y\le a\) 写
\[
        \cos\theta=2y/a-1,\quad 0\le\theta\le\pi,\qquad
        \theta'(E)=(e^{E-g+\epsilon}-1)^{-1/2}.
\]
以 \(I\) 的中心 \(E_0\) 对应 \(\theta_0\)。在 \(I\) 上 \(\theta\asymp\sqrt\epsilon\)，\(\theta'\asymp\epsilon^{-1/2}\)。因此 \(\theta_0\) 与两端的角距均至少为 \(c_0\sqrt\epsilon\)。对充分大的固定 \(D=D(u,v)\) 取 \(n=\lceil D/\sqrt\epsilon\rceil\)，令
\[
 \begin{aligned}
  K_n(\phi)&=\left(\frac{\sin(n\phi/2)}{n\sin(\phi/2)}\right)^2,\\
  B_n(y)&=\frac12\big(K_n(\theta-\theta_0)+K_n(\theta+\theta_0)\big)
     =\frac1n+\frac2n\sum_{j=1}^{n-1}(1-j/n)
                              \cos(j\theta_0)T_j(2y/a-1).
 \end{aligned}                                                       \tag{Z38}
\]
在 \(2\pi\) 的整数倍处连续补值一。最后一式定义全部实 \(y\) 的多项式。在 \(E\ge g-\epsilon,\ E\notin I\) 上，\(\theta\pm\theta_0\) 与 \(2\pi\mathbb Z\) 的距离均至少为 \(c\sqrt\epsilon\)。故取足够大的 \(D\) 有 \(0\le B_n(y)\le1/16\)。在 \(I\) 内满足 \(|\theta-\theta_0|\le1/n\) 的区间 \(J\) 上，\(B_n\ge1/4,\ |J|\gtrsim\epsilon\)。这里 \(D\) 在选择 \(\epsilon\) 前固定。

再取一个足够小的固定 \(d_*>0\)，令 \(m=\lfloor d_*/\sqrt\epsilon\rfloor\)，使 \(m\theta\) 在 \(I\) 上落入 \((0,\pi/2)\) 的一个固定紧段。写 \(b_m(y)=T_m(2y/a-1)\)。在 \(J\) 上
\[
             \left|\frac d{dE}b_m(e^{-E})\right|
                 =m|\sin(m\theta)|\,\theta'(E)\gtrsim1/\epsilon .
\]
令
\[
      P(y)=B_n(y)^{2M}\prod_{i=1}^k
         \left(\frac{b_m(y)-b_m(y_i)}{1+|b_m(y_i)|}\right)^2.        \tag{Z39}
\]
每个消根因子在 \(0\le y\le a\) 上模至多一。在 \(J\) 上对应的对数平均下端仍为 \(-C_4\)，由 Z32 同一换元得到。此处 \(|b_m(y)|\le1\)，若 \(|b_m(y_i)|>3\) 则比值模至少 \(1/2\)。Z38 的系数在 Chebyshev 基的绝对和不超过一，所以 Z31 的范数估计可直接用 \(\deg P\le2Mn+2mk\) 的这个上端代替。

### 8.3　选择次数，传回正谱底的环形窗

取 \(s=\lfloor\alpha L\rfloor,\ M=\lfloor\beta L\sqrt\epsilon\rfloor\)。先取充分小的 \(\alpha>0\)，再取小的 \(\beta>0\) 和更小的 \(\kappa>0\)，使对 \(C_5=2(D+1)\beta+2d_*\kappa\) 有
\[
 \alpha+C_5<1/2,\quad
 c\sqrt{\alpha/2}-C_5\log C_0>\alpha(g+2),\qquad
                    2C_4\kappa<\beta\log4/2 .
\]
在 \(k<\kappa L\sqrt\epsilon\) 时，\(\deg P\le C_5 L,\ \|P\|_1\le C_0^{C_5L}\)。由 Z37–Z39 及 Z27 在 \(J\) 的严格正密度下端，
\[
 c_\epsilon L e^{-s(g+v\epsilon)}
       4^{-2M}e^{-2C_4 k}
    \ \le\ C L e^{-s(g-\epsilon)}16^{-2M}
                 +C e^{-\alpha(g+2)L}.                            \tag{Z40}
\]
右侧第一项只用尚存的能级均满足 \(E\ge g-\epsilon,\ E\notin I\)，并留出时间一支付热和。第一项与左侧相比，对数差的上端为
\(O_\epsilon(1)+s(1+v)\epsilon-2M\log4+2C_4 k\)，当 \(\epsilon\) 充分小且固定时，随 \(L\) 线性趋于负无穷。第二项也一样，因为除去主项 \(-\alpha gL\)，左边指数至多另损失 \(O(L\sqrt\epsilon)\)。这证明了 \(k\ge\kappa L\sqrt\epsilon\)，扣除极低端的 \(o_\epsilon(L)\) 个位置即得 Z36。

由 Z28 的闭窗上极限和正整数重数，\(\mu(I)\gtrsim\sqrt\epsilon\)。Z27 的 Lebesgue 部分在 \(I\) 内只有 \(O(\epsilon)\)，另一部分在 \(g+v\epsilon<2g\) 时只含 \(d=1\)，每份权 \(4\pi\sqrt a\) 一致有界。因此
\(\omega([(g+u\epsilon)^2,(g+v\epsilon)^2])\gtrsim\sqrt\epsilon\)。为得到 Z35，先在 \((u/(2g),v/(2g))\) 内另取一对严格内点作 Z36 的参数，再取 \(\epsilon=\delta\)。以上顺序不要求对漂移 \(\epsilon_L\) 控制 \(L_0(\epsilon)\)。

Z35 排除了孤立最低质量或最低点之外只有有界密度的情形。即使另有最低点原子，在其右邻域内也必须有额外质量。局部密度 \(c(a-g^2)^{-1/2}\) 可达到这一幂次。这里仅作单测度对照，未给出满足全部换轴和整数条件的表。还有一个直接的否证判据，对任意 \(p\ge1/2\)，Z35 在互不交叠的二进段相加给
\[
           \int_{(g^2,g^2+1)} (a-g^2)^{-p}\,d\omega(a)=+\infty .
\]
积分特意不包括最低点。

## 9　对任意窄的子区间统一，得到测度下端

§8 可以进一步给出一个固定邻域内的**测度不等式**。存在只依赖 \(G,Y,Z\) 的 \(c_*,\eta>0\)，使
\[
       \boxed{\quad
           d\omega(a)\ \ge\ c_*\,\frac{da}{\sqrt{a-g^2}}
                        \qquad(g^2<a<g^2+\eta).
             \quad}                                                \tag{Z41}
\]
这要求绝对连续部分本身达到下端。由 Z35 的逐档常数不能直接读出 Z41。需要在极窄窗中避免 Z40 的 \(s\epsilon\) 费用。

### 9.1　先固定热权，再用非负多项式补回

仍用 Z37，令 \(s=\lfloor\alpha L\rfloor\)，\(\alpha>0\) 稍后固定。令 \(y_*=e^{-g-1}\)，\(N=\lceil4s/y_*\rceil\)，用
\[
        R_s(y)=\sum_{j=0}^N {s+j-2\choose j}(1-y)^j
                          \qquad(s\ge2).
\]
在 \(0\le y\le1\) 有
\[
        0\le y^s R_s(y)\le y,\qquad
        y^s R_s(y)\ge y/2\quad(y\ge y_*),\qquad
        \deg R_s+\log\|R_s\|_1\le C_g s.                            \tag{Z42}
\]
确实 \(y^{s-1}R_s(y)\) 是负二项分布从零到 \(N\) 的质量。其整条分布均值为 \((s-1)(1-y)/y\)，由二项级数求导得到，再用 Markov 不等式。范数用 \({s+j-2\choose j}\le2^{s+j}\) 逐项相加。今后在 Z37 以 \(R_s P\) 代替 \(P\)。取 \(\alpha\) 足够小以留出固定的正比例次数和指数费用，例如
\[
      (1+C_g)\alpha<1/8,\qquad C_g\alpha<c\sqrt{\alpha/2}/4 .
\]

### 9.2　用角宽计可用次数

令 \(0<r<\min(g/2,1/10)\)，取 \(I=[g+r,g+r+h]\)，\(0<h\le r/1000\)。设 \(a=e^{-g+r}\)，角度仍用 Z38 前的公式，把 \(\epsilon\) 换成 \(r\)。令 \(w\) 为 \(I\) 的角宽，\(\theta_0\) 为两端角度的中点。则
\[
        w\asymp h/\sqrt r,\qquad
        \theta_0\asymp\sqrt r,\qquad \theta_0/w\ge1000 .
\]
末式由 \(\theta'\) 非增，左端到 \(g-r\) 的能量距离为 \(2r\)。可缩小 \(r\) 的统一上端使 \(\theta_0<1/10\)。

在 Z38 中取 \(n=\lceil D/w\rceil\)，\(D\) 为充分大的绝对常数。在 \(E\ge g-r\) 且 \(E\notin I\) 时两项的角距均至少为 \(w/2\)，故 \(B_n\le1/16\)。在 \(J\) 由 \(|\theta-\theta_0|\le1/n\) 给出的区间内仍有 \(B_n\ge1/4,\ |J|\gtrsim h\)。另取一个整数
\[
       \frac1{8w}\le m\le\frac1{4w},\qquad
               m\theta_0\bmod\pi\in[\pi/3,2\pi/3].                \tag{Z43}
\]
因为未取整区间乘 \(\theta_0\) 后长度至少为 \(125\)，网格步长不超过 \(1/10\)，必能选到。于是 \(m|\theta-\theta_0|\le1/8\) 在 \(I\) 上成立，故 \(|\frac d{dE}b_m(e^{-E})|\gtrsim 1/h\) 在 \(I\) 上一致。Z32 的对数下端与 \(r,h\) 无关。将 \([0,g-r)\) 以及 \(I\) 内的不同根作为 Z39 的全部 \(k\) 个消根点，取 \(M=\lfloor\beta L w\rfloor\)。

若 \(k<\kappa L w\)，则 Z39 的次数及系数对数合计至多 \(C_{g,D}(\beta+\kappa)L\)。在 \(\alpha\) 后固定小 \(\beta\)，再取足够小的 \(\kappa\)，使 Z37 的次数合格、系数误差至多 \(C e^{-c' L}\)，且 \(2 C_4\kappa<\beta\log4/2\)。由 Z42，Z40 改为
\[
      c_{r,h} L\,4^{-2M} e^{-2C_4 k}
                 \le C L\,16^{-2M}+ C e^{-c' L}.                   \tag{Z44}
\]
其中 \(c_{r,h}>0\) 仍只用 Z27 的连续部分和 \(J\) 的长度。可取 \(c'=c\sqrt{\alpha/2}/2\)。再令 \(\beta,\kappa\) 充分小，使 \(2\beta\log4+2 C_4\kappa<c'/2\)，这里 \(w<1\)。每个 \(r,h\) 先固定后，Z44 在充分大 \(L\) 上不成立。因此 Z36 的不同位置数在 \(I\) 内至少为 \(c L h/\sqrt r\)，常数与 \(r,h\) 无关，层数门槛仍可依赖两者。

### 9.3　从小区间回到测度

按 Z28，\(\mu(I)\ge c h/\sqrt r\)。Z27 的 Lebesgue 部分至多 \(C h\)，其中 \(C\) 只需用 \(\Omega([0,(g+1)^2])\) 支付。再缩小 \(r\) 的共同门槛就能吸收。取 \(g+r+h<2g\)，故
\[
       \omega([(g+r)^2,(g+r+h)^2])\ge c' h/\sqrt r .
\]
在每个能量开区间中先向内缩，得到同样的开窗下端，避免原子重算。对离开 \(g\) 的任意正紧区间，分成足够短的互不相交小开窗，\(h/\sqrt r\) 逐段上控 \(\int_r^{r+h}du/\sqrt u\)。加总后由开集分解和局部有限测度的正则性即得测度序。最后 \(a=(g+r)^2\) 在该邻域内有 \(da\asymp_g dr,\ a-g^2\asymp_g r\)，这证明 Z41。原子和奇异连续部分在下端之外仍可存在。

## 10　衔接、边界与复算

* **正向衔接。** Z2–Z3 可以在每张 Z1 聚点上先扣去纯四体积项，之后在所有固定形状的低窗直接使用有隙余谱。这个隙属于归一后的剩余表。Z22 允许先固定旁观边，在一条无界长轴上也作此处理。Z25 再给 Z28 和 Z37 的正多项式测试。Z41 可供长轴谱底检验使用。特别由 L7 的正核，取 \(0<a-g^2<1/t,\ |p|\le t^{-1/2}\)，有
\[
                 d(t,Y,Z)\gtrsim_{G,Y,Z} t^{-1}e^{-gt}
                           \qquad(t\to\infty).
\]
  因为 \(g>0\)，该段上 \(\sqrt{p^2+a}+1/t\ge g\)，且 \(t(\sqrt{p^2+a}-g)\le1/g\)。质量窗和动量窗各给 \(t^{-1/2}\)。若另证同一张表同一对旁观长度上 \(d(t,Y,Z)=o(t^{-1}e^{-gt})\)，或其非零 \(\omega\) 的谱底右邻域中没有 Z41 所需的绝对连续部分，即可否定这条无严格初值分支。
* **怀疑派核查。** Z9–Z13 使用实径差控制中心化全纯和，靠近倒根一的庞大常数在每一份配对中消去。Z17 延拓的是局部首一多项式的根重数，编号在碰撞后可以改动。Z22 在去掉体积项后重新建立两向倍率。Z24 的实角旋转引用 K49，位移只在时间缝中使用。Z28 中两个长度在同一张表上取，必须先合并全部旁观整数并投影纵整数零。Z41 只约束其总测度，不逐个约束旁观整数。全程保持 \(\epsilon,r,h\) 先固定再令 \(L\to\infty\)，未让这些量和原历史的加细共同移动。
* **反向对照。** §5 的双向几何列使 Z21 有严格负均值。§8 的逆平方根样本满足 Z41 的局部下端，故当前结果没有从同一组不等式自动得出矛盾。另一处核查是 \(D(x)=e^{-1/x}\)，它在零端比任意幂小、非负非减，但 \(D'(2x)/D'(x/2)=e^{3/(2x)}/16\) 无界。这解释 §3 必须证明相对半径统一的复空窗。若单有最高指数消失的子列，亦不能据此断言 \(N_n(e)\) 在原全尾有界。
* **复算入口。** 在项目根运行下列命令。程序只用标准库、内置有理数和浮点样本，读取本文与本地链接位置，不写文件。

~~~sh
python3 -I -B math_tools/handoffs/2026-12-15/physical-zero116/check.py
~~~

本版通过 51,427 项有限检查，涉及 Z8 的两种原函数、单位圆和扇形、Poisson 导数、层移计数、负漂移对照、原始分母展平、阈值与连续段、消根多项式、角度平移、热权补偿与极窄窗频率选择。展平样本的最大归一误差约 \(6.57\times10^{-16}\)，全部浮点样本的最大归一误差约 \(1.06\times10^{-14}\)。有限检查不证明全纯延拓、无穷极限或原 Wilson 历史的费用前提。





