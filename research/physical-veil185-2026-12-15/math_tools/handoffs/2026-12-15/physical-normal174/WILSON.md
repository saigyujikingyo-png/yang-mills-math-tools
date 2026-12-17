# 从变角矩阵回到真曲率和球面体积

NR19–30。沿 [NR1–18](FLOW.md)，仍在单只成功四维盒上。此页 \(s\) 为该盒尺度，\(s=r\) 的首层盒在无缝时用 \(A,S\) 如 NR3、13。其余细盒用 \(A=R,\ S=R_2\)，其中 \(R\) 可以逐边取不同的正交角。在穿越粗符号缝或提升缝的盒中也用后一种。粗缝附近的每只活动盒另按体积付上端。记 \(\varepsilon=B^{-20}\)，\(w=s/\rho\)，四块合并。

## 1　保壁回填

\(K_0=T^{-1}b_2^*,\ P=b_2 K_0\)。\(K_0\) 是无质量的回填，和 NR13 的 \(K_\mu\) 区别使用。\(P\) 为正交投影，\(\delta K_0=0\)，墙上延零。取实际有序面四元数 \(P_p(z)=\prod_{i=1}^4\exp z_{p,i}\)，反向边对数带负号。按 [XF29–30](../physical-fold173/HODGE.md)，
\[
 {\cal F}_p(z)=\sqrt{\frac{2}{1+\Re P_p(z)}}\Im P_p(z)
 =(Dz)_p+\gamma_p(z),\qquad
 1-\Re P_p(z)=\tfrac12|{\cal F}_p(z)|^2 .
 \tag{NR19}
\]
在固定小角球上
\(\gamma_p(z)=\sum_{i<j}z_{p,i}\times z_{p,j}+O(|z|_p^3)\)，
\(|\gamma_p(z)|\le C |z|_p^2,\ |\gamma'_p(z)|\le C|z|_p\)，\(|z|_p\) 为局部边长和。导数的一次颜色块斜对称。式中的 \(D\) 和曲率读全部非壁面。其余面随后交给[网与刀](RETURN.md)。

取下列隐式变换
\[
 y=A z-J_I K_0 b,\qquad b=\gamma(y)-S\gamma(z).
 \tag{NR20}
\]
于是 \(y_W=R_W z_W,\ \delta y=\delta A z\)。由 [ND11](../physical-nodal173/NORMAL.md) 及 NR18，
\[
 \begin{split}
 \|y\|_{4,w}&\le C\|z\|_{4,w},\qquad \|y\|_2\le C\|z\|_2,\\
 \|y-Az\|_{4,w}&\le CB^2\|z\|_{4,w}^2,\qquad
 \|(y-Az)'_I\|_{4,w\to4,w}\le CB^2\|z\|_{4,w}.
 \end{split}                                                     \tag{NR21}
\]
确实 \(K_0\) 从 \(\ell^2_w\) 至 \(\ell^4_w\) 的范数至多 \(CB^2\)，\(S\) 的加权二范有固定上端。固定 \(\|z\|_{4,w}\le C_1\varepsilon\)，右边在半径 \(C\|z\|_{4,w}\) 的球中收缩。二范另用 \(K_0:4/3\to 2\) 代价 \(CB\)、\(S:4/3\to4/3\) 有界与局部 Hölder，吸收 \(CB\|y\|_4\|y\|_2\)。导数按同一个收缩求逆。\(C_1\) 为任意预定常数，只需令 \(\beta\) 足够大。

## 2　真能量差

写 \(\mathcal H(a)=(1-P)D_Wa\)，则 \((1-P)DAz=\mathcal H(R_W z_W)\)，未作零壁假设。有
\[
 \begin{aligned}
 {\cal F}(y)&=D A z+S\gamma(z)+(1-P)b,\\
 \tfrac12\big(\|{\cal F}(y)\|^2-\|{\cal F}(z)\|^2\big)
   &= \tfrac12(\|D A z\|^2-\|Dz\|^2)
    +\langle (S^*D A-D)z,\gamma(z)\rangle\\
   &\quad+\langle\mathcal H(R_W z_W), b\rangle
      +\tfrac12\big(\|S\gamma(z)+(1-P)b\|^2-\|\gamma(z)\|^2\big).
 \end{aligned}                                                    \tag{NR22}
\]
最末括号的绝对值至多 \(C\|z\|_{4,w}^4\)。即便 \(S^*S\ne I\)，这一步也成立。首层第二项由 NR16 获得 \(C\omega N(z)\|z\|_{4,w}^2\)。细盒以 \(R_2^*D R-D\) 的范数 \(C\omega\) 得同式，改用 \(N(z)=\|z\|\)。这里只在无缝区域使用一阶角差。

壁项拆成
\[
 b_{\rm a}=\gamma(Rz)-R_2\gamma(z),\qquad
 \|b-b_{\rm a}\|_{2,w}\le C B^C
         \big[h^2\omega\|z\|_{4,w}^2+\|z\|_{4,w}^3\big].
 \tag{NR23}
\]
这是 NR18、21 及局部均值定理。细盒的首项可省。由 [ND8–9](../physical-nodal173/HARMONIC.md)
\[
 \|\mathcal H(R_W z_W)\|_{2,1/w}
 \le C\sqrt{B/s}\|z_W\|_2\le C\sqrt B\|z\|_{4,w}.
 \tag{NR24}
\]
故 \(b-b_{\rm a}\) 所乘壁价最多 \(CB^C(h^2\omega\|z\|_{4,w}^3+\|z\|_{4,w}^4)\)。此项允许整盒支付。

对 \(b_{\rm a}\) 只在实际活动面付费。若一面上边矩阵及面矩阵同为恒等或同为交换，则 \(b_{{\rm a},p}=0\)。定义
\[
 u_p=\sum_{e\sim p}(\beta^{-1}+|z_e|^2)^{1/2},\quad
 F_p=C\sum_{e\in W}(1+\operatorname{dist}(p,e))^{-4}
                    (\beta^{-1}+|z_e|^2)^{1/2},\qquad q_p=\beta F_p u_p^2 .
 \tag{NR25}
\]
局部邻接包含面上所有边，四块合并。由 [XF8、37–39](../physical-fold173/HODGE.md)，
\[
 |\mathcal H(R_W z_W)_p|\le F_p,\qquad
 \beta|\langle\mathcal H(R_W z_W),b_{\rm a}\rangle|
       \le C\sum_{\rm 活动面}q_p,\qquad
 \sum_{p\subset C}q_p\le C B \frac{\big(H_C^w\big)^{3/4}}{\sqrt\beta}.
 \tag{NR26}
\]
\(H_C^w=\sum_{e\subset C}w_e(1+\beta|(g\cdot U)_e-1|^2)^2\) 在起点读取。为核对最后一式，固定最近壁距 \(j\) 的一层，层和每张平壁在半径 \(k\) 中至多 \(Ck^3\) 项。四次核在壁和此层之间两侧的和至多 \(C/(1+j)\)。于是
\(\sum w_p^{-1} F_p^2\le CB s^{-1}\sum_{e\in W}(\beta^{-1}+|z_e|^2)\)。
壁上 \(w=s\)，由 Cauchy 得末和 \(\le Cs(H_C^w)^{1/2}/\beta\)。与 \(\sum w_p u_p^4\le C H_C^w/\beta^2\) 合用即得。这里 \(H_C^w\) 包含切向壁。若用整盒标记代替 NR26 的活动面求和，\(r\) 代替 \(d\)，在首层仍会留下 \(\beta^{-1/2}\)。

## 3　雅可比和光滑全域延拓

对固定原壁值，微分 NR20 得
\[
 \det D_{z_I}y_I=(\det A_{II})
 \frac{\det(I+K_0 S\gamma'_I(z) A_{II}^{-1})}
      {\det(I+K_0 \gamma'_I(y))}.
 \tag{NR27}
\]
分子前因子对主流由 NR4 为一，逐边旋转时亦为一。括号中的增量矩阵二范至多 \(CB(\|z\|_4+\|y\|_4)<1/2\)，分子利用 \(S:4/3\to4/3\) 的固定上端。每列 \(K_0\) 的二范有统一上端，因核衰减三次。每列 \(K_0 S\) 同样有界，由 NR18 中无权一范界。故两个增量的 Hilbert–Schmidt 范数平方合计至多 \(C(\|z\|_2^2+\|y\|_2^2)\)。分子最后乘 \(A_{II}^{-1}\) 只用其二范算子界。迹估计不得使用一阶绝对和。每个关于边对数一次的颜色块均为斜对称，\(K_0,S,A_{II}^{-1}\) 在颜色上标量，所以这些块对迹的贡献为零。二次余块每面只含固定多个非零项，通过上述列界与 \(A_{II}^{-1}\) 行界，以 \(C\sum_{e\subset C}(|z_e|^2+|y_e|^2)\) 收迹。二次及以上的对数级数按 Hilbert–Schmidt 平方求和。因此
\[
 |\log|\det D_{z_I}y_I||+
 \sum_{e\in I}\left|\Delta\log\left(\frac{\sin |z_e|}{|z_e|}\right)^2\right|
                       \le C\sum_{e\subset C}|z_e|^2 .
 \tag{NR28}
\]
球面项按每个实际分量分别取值，式中 \(\Delta\) 表输出减输入。未计本盒的壁组雅可比，壁组的动作始终为原基本动作。另一项实际点规的散度行列式在 [GRID](GRID.md) 中给界，另行支付。

先按 [ES20–21](../physical-spin172/SPIN.md) 给所有组的基本动作作逐片段全域延拓，精确端点用字面置换。设该动作的结果在小图内为 \(z'=R z\)，则在闭盒内取 \(z=R^{-1}z'\)。给 \(z'_I\) 添上 \(y_I(z)-(Rz)_I\)。增量先乘通用光滑截断，在 \(\|z\|_{4,w}\le C_1\varepsilon/2\) 为一，超过 \(C_1\varepsilon\) 为零，用四次和定义，并在图外延零。NR18、21 和截断导数界给增量的非壁 Lipschitz 上端
\[
       CB^C h/d+CB^2 C_1\varepsilon=o(1)
 \tag{NR29}
\]
于带权四范。同壁取全实坐标的收缩逆，移动只在固定小图严格内部，延拓为群上微分同胚。所有有效支撑及其邻域都在恒一域。受导数作用的局部概率也只在此闭包计费。给定固定树，全体盒的非壁输出只读本盒非壁及壁，逆也一样，局部闭盒相交处只共享壁。固定阶正逆坐标导数和行程速度皆为 \({\rm poly}_j(\beta)\)，用有限尺寸的范数比较、收缩逆和矩阵指数在 \(|t|\le1\) 的有界变分式。角全为同一端点时 \(C_\alpha=0,\ A=R,\ E=0,\ S=R_2,\ b=0\)，增量全域恒零。

概括无缝成功盒未乘 \(\beta\) 的费用。设 \(a_C=\|z\|_{4,w}\)，\(N_C=N(z)\) 在主层，细层用 \(\|z\|_2\)。从真面差和体散度差各扣各自符号线性项，余项合计有
\[
 CB^C\left(\omega^2 N_C\|z\|_2+\omega N_C a_C^2
       +h^2\omega a_C^3+a_C^4\right)
    + C\beta^{-1}\sum_{\rm 活动面}q_p .
 \tag{NR30}
\]
主层线性项见 NR12，细层由逐组相邻角差的一次 Taylor 项给出，见 [ND44–46](../physical-nodal173/KNIFE.md)。这里 NR30 只用于碰刀的盒。未碰刀的完整闭盒全端点，所有差与线性项严格为零。实际角宽支付于 [RETURN](RETURN.md)。
