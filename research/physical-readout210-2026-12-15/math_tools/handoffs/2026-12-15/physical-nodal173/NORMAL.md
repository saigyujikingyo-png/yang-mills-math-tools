# 校正后的平方、行列式和逐段同胚

ND11–21。沿 [固定壁](HARMONIC.md) 的 \(C,I,W,T,P,H\) 和权 \(w_e=r/\rho_e\)，\(B_r=1+\log(2r)\)。令 \(B=1+\log\beta\)，盒长 \(2\le r\le\lceil\sqrt\beta\rceil\)，取 \(\varepsilon=B^{-10}\)。四个直和的计数范数合并，常数对长宽比一致。各公式用真的面序。

## 1　核的加权估计

令 \(K=T^{-1}D_I^*\)，\(P_0=\partial(\delta\partial)^{-1}\delta\)。分别把输出视为非壁边量，具体分量在三色上为标量。相应源给 \(p\) 面或 \(e\) 边，重 \(w=r/\rho\)。有
\[
 \begin{aligned}
 &|K(e,p)|\le C(1+\operatorname{dist}(e,p))^{-3},\qquad
 |P_0(e,e')|\le C(1+\operatorname{dist}(e,e'))^{-4},\\
 &\|K b\|_{4,w}\le C B_r^2\|b\|_{2,w},\quad
 \|K b\|_2\le C B_r\|b\|_{4/3},\qquad
 \|P_0 f\|_{4,w}\le C B_r^2\|f\|_{4,w}.
 \end{aligned}
 \tag{ND11}
\]
这里 \(\|u\|_{q,w}^q=\sum w|u|^q\)。核界由 [ND5](HARMONIC.md)，\(K\) 的单差沿横轴，遇横端时用零壁补一项，纯壁面入 \(K\) 为零。点逆核的 \(P_0\) 用全奇延拓和二次差。中间不带权的一式可用 Young 逐档相加，因为 \((1+|x|)^{-3}\) 在每个四维二幂环带的 \(4/3\) 范数有统一上端。

给出另外两式的细节。在距离 \(\lesssim t\) 的一档，用直径 \(O(t)\) 的盒 \(A\) 覆盖输出，输入放在固定倍盒 \(A^+\)，同档重叠有绝对上端。令 \(w_*=\min_{A^+} w\) 并允许对象中心差固定格距。有
\[
       w_*\gtrsim1,\qquad
       \sum_A w\le C B_r t^4 w_* .
 \tag{ND12}
\]
若远离壁且距离大于固定倍 \(t\)，则权可比。否则每一厚度层至多 \(Ct^3\) 个对象，\(\sum_{s\le Ct} r/s\le C r B_r\)，同时 \(w_*\ge c r/t\)。于是 \(K\) 该档的逐点上端为 \(C t^{-1}w_*^{-1/2}\|b\|_{2,w,A^+}\)。代 ND12 后四次和至多 \(C B_r w_*^{-1}\|b\|_{2,w,A^+}^4\)。对 \(P_0\) 逐点上端改为 \(Ct^{-1}w_*^{-1/4}\|f\|_{4,w,A^+}\)，四次和同样可加。同档相加，再对至多 \(CB_r\) 档用三角即 ND11。此处不用权的全域最大值。

## 2　精确吸收三次项

按有向面次序记 \(z_1,z_2,z_3,z_4\)，负边为相应正对数的负值。定义
\[
 B_p(z)=\sum_{i<j} z_i\times z_j
         =\tfrac12\sum_{i<j}[z_i,z_j],\qquad
 (Fz)_I=z_I+K B(z),\qquad (Fz)_W=z_W .
 \tag{ND13}
\]
此处 \(B_p\) 与标量 \(B=1+\log\beta\) 由下标区分，写 \(B(z)\) 表数组。不同面可任选基点，固定后两端不换。按四元数乘法和 \(1-\operatorname{Re}q=|1-q|^2/2\)，正向面在固定小角球上有
\[
   1-\operatorname{Re}\prod_i e^{z_i}
     =\tfrac12 |(Dz)_p|^2+(Dz)_p\cdot B_p(z)
                            +O\!\left(\sum_{i=1}^4|z_i|^4\right).
 \tag{ND14}
\]
因为一次项纯虚，二次项的虚部恰为 \(B_p(z)\)，标量二次项与一次项正交。\(D Fz=Dz+P B(z)\)，\(\delta(Fz)_I=\delta z_I\)。令 \(\mathcal P_C\) 至少含本盒全部触及非壁边的面，任意纯壁面可收可删。\(S_C\) 表示这些面的原 Wilson 作用，尚未乘 \(\beta\)。有
\[
 \begin{aligned}
 S_C(e^z)-\tfrac12\|D Fz\|_{2,\mathcal P_C}^2
  &= \langle H(z_W),B(z)\rangle_{\mathcal P_C}
                  -\tfrac12\|P B(z)\|_2^2+O(\|z\|_4^4),\\
 \left|S_C(e^z)-\tfrac12\|D Fz\|_{2,\mathcal P_C}^2\right|
  &\le C(\sqrt{B_r}\|z\|_{4,w}^{\,3}+\|z\|_{4,w}^{\,4}).
 \end{aligned}
 \tag{ND15}
\]
确实 \(P\) 在纯壁面行列均为零，ND2、ND8–10 在任意保留纯壁子集上仍成立。\(P\) 是二范收缩，\(\|B(z)\|_2\le C\|z\|_4^2\)。这是**每个输入场**的式子。若先直接旋转 \(z\) 后只减去输入的 \(K B(z)\)，输出三次项仍在，无法引用 ND15。实际做法是前后各使用同一个 \(F\)。

## 3　反解和全群延拓

在小域内 \(Q(z)=K B(z)\) 满足
\[
 \begin{split}
 \|Q(z)\|_{4,w}&\le C B_r^2\|z\|_{4,w}^2,\qquad
 \|Q'(z)v\|_{4,w}\le C B_r^2\|z\|_{4,w}\|v\|_{4,w},\\
 \|Q'(z)v\|_2&\le C B_r\|z\|_4\|v\|_2 .
 \end{split}
 \tag{ND16}
\]
各面及其边权可比，用 ND11 和局部 Hölder。四块联合径向截断 \(\xi(\|z\|_{4,w}^4/(A\varepsilon)^4)\) 在范数 \(\le A\varepsilon\) 取一，在 \(\ge 2A\varepsilon\) 取零，\(A\) 为足够大的固定常数。将 \(Q\) 乘此截断并在图外延零。其加权四范导数至多 \(C_A B^2\varepsilon<1/4\)，由 ND16 和截断沿 \(v\) 导数 \(\le C_A\varepsilon^{-1}\|v\|_{4,w}\)。固定壁边后，在全实边坐标上按收缩解 \(z_I=y_I-Q_{\rm cut}(z)\)，有唯一光滑逆。因所有移动都局限于固定小角球的严格内部，在 \(SU(2)^I\) 上延为恒等亦给全域微分同胚。固定阶正逆导数在普通坐标下至多为 \({\rm poly}_j(\beta)\)。确实加权四范与坐标范数只差 \({\rm poly}(\beta)\)，一阶逆用 \(4/3\) 的收缩上端，高阶按隐式求导。此全域延拓也记 \(F\)。

若 \(\|z\|_{4,w}\le\varepsilon\)，对四块每组边施任意正交混合 \(R_e\)，写 \(u=Fz,\ y=F^{-1}R Fz\)，则
\[
     \|u\|_{4,w}\le 2\|z\|_{4,w},\qquad
     \|Ru\|_{4,w}\le 4^{1/4}\|u\|_{4,w},\qquad
     \|y\|_{4,w}\le 4\|z\|_{4,w}.
 \tag{ND17}
\]
四块权相同，中式按 [NV45 之后的四块处理](../physical-stable172/WEDGE.md)。全输入的 \(Q_{\rm cut}\) 也在 \(W\) 输出零，故末式由全范数 \(4/3\) 的逆界。取 \(A>8\) 时两端均在恒一域，ND13–16 精确适用。即使一只大盒只碰到角变化一格，也允许其非壁边全体变动。

## 4　雅可比

令 \(A_z=\partial_{z_I} Q(z)\)。对 ND17 内的两端有
\[
 \operatorname{tr}A_z=0,\quad
 \|A_z\|_{2\to2}\le C B_r\|z\|_4<1/2,\qquad
 \|A_z\|_{\rm HS}^2\le C\sum_{e\in C}|z_e|^2 .
 \tag{ND18}
\]
第一式逐对角边块成立，因为叉积微分的三色矩阵斜对称，\(K\) 在色上是标量，第二式由 ND16。末式按列计算。每条输入边只影响固定多面，每面列经 \(K\) 的平方和至多 \(C\sum_{l\ge1}l^3/l^6\)，乘局部 \(|z|^2\) 再加即可。因此
\[
 |\log\det(I+A_z)|
  \le C\|A_z\|_{\rm HS}^2\le C r^2\|z\|_{4,w}^2 .
 \tag{ND19}
\]
由小算子范数，沿 \(t A_z\) 行列式保持正。对数级数只需二次及以后，\(|\operatorname{tr} A_z^j|\le\|A_z\|_{\rm HS}^2\|A_z\|^{j-2}\)。这里不在截断函数变化处使用迹为零。

## 5　拼接

对最终互不交内点的所有成功盒同时施 \(F\)，其余边原样。全局壁边固定，每只成功盒非壁边仅依本盒全部边，按壁和各非壁块排序是三角形。对数坐标中的全局行列式只需 ND19 的对角块。用 [ES20–21](../physical-spin172/SPIN.md) 的 \(R_{\sigma\theta}\) 和其逐片段全域延拓，加上其余组的硬交换，组成 \(\mathcal R\)。定义
\[
              A_t^{\,g}=F^{-1}\mathcal R_t F .
 \tag{ND20}
\]
这里 \(A_t^{\,g}\) 写在规变后的原群上，真实 \(A_t\) 前后另作用 \(g,g^{-1}\)。成功闭盒内所有组必定走小角，其他组可按 [LY10 前](../physical-layer172/BAND.md) 的光滑二值选取。\(F\) 对各提升逐份使用相同几何，也与两份同时交换对易。角在整只闭盒、整段都为同一端点时，另取精确端点延拓，该盒的 \(A_t^{\,g}\) 就是对应端点。对未接触过渡的整棵树，这点在全域成立。若某组单独以截断延拓的旋转接上下一段，在有效支撑上端点亦相同。所有片段总是从同一个起点一次作用 ND20。

对实际变动的每只成功盒，取其拥有的面，ND15 及 ND17 给
\[
 \begin{split}
 &\left|\beta\Delta S_C-
  \tfrac\beta2\big(\|D\mathcal R u\|_{2,\mathcal P_C}^2
                               -\|Du\|_{2,\mathcal P_C}^2\big)\right|
       \le C\beta,\qquad
 \delta y_I=\delta(\mathcal R u)_I,\quad \delta z_I=\delta u_I,\\
 &\text{该盒的两个非壁行列式及 Haar 对数费用}\ \le C r^2\le C'\beta .
 \end{split}
 \tag{ND21}
\]
最后一项含球面密度 \((\sin |z|/|z|)^2\) 的对数差，按 \(C\sum|z|^2+C\sum|y|^2\) 收。纯壁小角组亦可按相邻成功盒收，重复有界。其余末盒单独处理。固定阶导数和斜率在后页检查。即便 \(R\) 为常角，也无须要求该盒两份的壁值相合。该估计把整个盒总价压在 \(C\beta\)，仅在盒宽 \(\asymp\sqrt\beta\) 时才等于单位体积 \(C/\beta\)。小盒的面积成本须另按真实树计数。
