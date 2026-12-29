# 三维壁和四维盒的真正散度坐标

2026-12-17，EX 爱因斯坦，XF1–14。沿 [ES1–8](../physical-spin172/FRAME.md) 用商格 \(\Lambda\) 和每物件四块的约定。先只在一个开提升、一份场计算。以下全用计数测度，正边取一次，\(g\cdot U_{xy}=g_xU_{xy}g_y^{-1}\)，\(B=1+\log\beta\)，\(2\le s\le2\sqrt\beta\)。\(C\) 是三维或四维长方整盒，边长在 \([s,2s]\)。三维时只读面内切向边和面内散度。记 \(k=\dim C\)，\(I\) 为严格内点，\(D_1\) 为至少一端在 \(I\) 的边，\(t_e\) 为两端距 \(\partial C\) 的最小格距。定义
\[
 H_e(g)=(1+\beta |(g\cdot U)_e-1|^2)^2,\quad
 \begin{array}{c|ccc}
 k & w_e & \lambda & T_C\\ \hline
 4&s/(1+t_e)&1&\displaystyle\min_{g_I}\sum_{C}w_e H_e(g)\\
 3&1&s&\displaystyle\min_{g_I}\sum_{C}H_e(g)+s\sum_{\partial C}H_e(g)
 \end{array}                                                     \tag{XF1}
\]
这里最小值固定已给壁规，\(C\) 的边和含切向壁边，\(\partial C\) 的边和只取切向壁边。给定壁值的试验规对应的同一表达式记 \(T_C(g)\)。置
\[
 {\cal N}(Z)^4=\lambda\sum_{C} w_e |Z_e|^4,\quad
             Z_e=\log(g\cdot U)_e,\qquad \varepsilon=B^{-16}.     \tag{XF2}
\]
对仅在 \(D_1\) 上给定的量，向其余边延零。四维的权把贴壁的实际四次价保留到输出估计。尤其合格时 \(s\sum_{\partial C}|Z_e|^4\le\varepsilon^4\)。

## 1　任意壁值的带权延拓

给任意 \(a_x\in S^3\) 在壁上的点值，可向内延拓成 \(S^3\) 值，满足
\[
 \sum_{C}w_e|\partial_e a|^4\le
       C_1 B^2 s\sum_{\partial C}|\partial_e a|^4
                   +C_1 B s^k/\beta^2 .                         \tag{XF3}
\]
这是存在性估计，不需要在点规密度中对它求导。先作欧氏延拓。把盒以中心和半边长归一，最大范半径为 \(\rho\)。外半层 \(\rho\ge1/2\) 沿射线取最近壁格点 \(p(x)\)，设
\(b_x=a_*+(2\rho-1)(a_{p(x)}-a_*)\)，\(a_*\) 为固定壁值。内半层置 \(b_x=a_*\)。令 \(E=\sum_{\partial C}|\partial a|^4\)，则
\[
 \operatorname{osc}_{\partial C}(a)^4\le C s^{\,5-k}E .
                                                                    \tag{XF4}
\]
在各 \(k-1\) 维面上取自点至整面的二进盒，逐轴路径的 Poincaré 及 Hölder 给长 \(h\) 一代的均值差至多 \(C h^{1-(k-1)/4}E^{1/4}\)。共边的面通过同一点相接，相对面再经一片相邻面。相邻的外半层点投影落在壁上有界步内。按 \(s(1-\rho)\) 的单位厚层，每条壁边进入这些比较至多有界次，因为切向缩放在 \(1/2\) 与一之间。系数差在一层付 \(Cs^{k-1}s^{-4}\operatorname{osc}^4\le CE\)。在内外层交界也只需该项。该分层深度加一与 \(1+t_e\) 可比，故 \(\sum_C w_e|\partial_e b|^4\le CBs E\)。

仅有欧氏延拓不能直接在零点作单位化。取 \(p\) 在 \(\mathbb R^4\) 半径 \(1/4\) 球内均匀。沿自 \(p\) 过 \(b\) 的射线到单位球面，记此点为 \(F_p(b)\)。它在边界上为恒等，在 \(p\) 处任定。若 \(u=(b-p)/|b-p|\)，则
\(F_p(b)=p+u(\sqrt{1-|p|^2+(p\cdot u)^2}-p\cdot u)\)。
括号及其关于 \(u\) 的导数有绝对界，所以
\[
 E_p|F_p(b)-F_p(c)|^4
       \le C\beta^{-2}+CB|b-c|^4 .                              \tag{XF5}
\]
对 \(|b-p|\le\beta^{-1/2}\) 用弦距二和球体积，其余只积 \(|b-p|^{-4}\) 的截断值。由 \(\sum w_e\le CB s^k\) 取不超过均值的一份得到 XF3。这样三维面也有同一 \(s\) 倍费用。三维盒若直接把射线投影不加修改地用到中心，从二维壁四次差只能得到 \(O(s^2)\) 的粗界。

在壁上取 \(a=g h^{-1}\)，由弦距的双边平移不变性和 XF3，给任一闭盒试验规 \(h\) 有
\[
 T_C\le C B^2\left(\sum_C w_e H_e(h)
                  +s\sum_{\partial C}(H_e(h)+H_e(g))\right).
                                                                    \tag{XF6}
\]
这里 \(h\) 可有不同壁值。首项的常数一已足够吸收 XF3 的附加项。

## 2　双线性估计和有限盒的核

\(\partial\) 为在壁上取零的顶点差（末减首），\(\delta=\partial^*\)，\(\Delta=\delta\partial\)。对固定维数 \(k=3,4\) 有
\[
 \|f\|_4\le C s^{(4-k)/4}\|\partial f\|_2,\quad
 \|f\|_\infty\le C B\,{\cal N}(\partial f),\quad
 \sup_x(\Delta^{-1})_{xx}\le C .                                 \tag{XF7}
\]
首式四维见 [EF2](../physical-fibre171/CHART.md)。三维将 \(f\) 张量乘上一维长 \(s\) 的零端帐篷函数，四范增 \(s^{1/4}\)，梯度二范至多增 \(C s^{1/2}\)，用到 \(\|f\|_2\le Cs\|\partial f\|_2\)。第二式由 XF4 同一二进论证四维每代付常数，三维共付 \(C s^{1/4}\)，整盒均值沿坐标轴与零端比较。第三式由正弦基 \(\phi_n\) 的 \(|\phi_n|^2\le C s^{-k}\)、\(\lambda_n\ge c|n|^2/s^2\) 求和，三维不能仅从首式读出常数。

下文需要绝对核界。令 \(\Pi=\partial\Delta^{-1}\delta\)。四维另记 \(D\) 为从 \(D_1\) 延零后到非壁面的有向和，\(T=D^*D+\partial\delta\)，\(K=T^{-1}D^*\)。有
\[
 \begin{split}
 |\Pi(e,e')|&\le C (1+\operatorname{dist}(e,e'))^{-k},\\
 |K(e,p)|&\le C(1+\operatorname{dist}(e,p))^{-3},\qquad
 |(DK)(p,q)|\le C(1+\operatorname{dist}(p,q))^{-4}.             \tag{XF8}
 \end{split}
\]
距离可取任意端点或基点的最大格距。先按 [EZ43](../physical-einstein170/LOCAL.md) 的张量消交叉项，\(T\) 对每个边方向都是标量 Laplace，沿自身轴在半点作偶延，其他轴在整点壁作奇延。点量全轴奇延，面量沿本面两轴偶延其余奇延。取差和转置差与这些延拓相容，在切向壁上的奇分量为零。不存在需反演的常数模。到边长两倍的周期盒上，每项是 \(\Delta_{\rm per}^{-1}\) 乘一或两个差分，零频取零。二进频环 \(|\xi|\asymp a\gtrsim 1/s\) 上，含 \(j=1,2\) 个差分的乘子之 \(\ell\) 阶导数至多 \(C_\ell a^{j-2-\ell}\)。沿最大位移方向有限求和分部 \(k+2\) 次给该档的核上端
\[
 C a^{k+j-2}\min(1,(a|x|)^{-k-2}).
\]
确实差分步 \(\asymp1/s\)，频点数至多 \(C(sa)^k\)，每次分部所得的周期弦分母至少 \(c|x|/s\)。最低固定几档直接用频点数，最高档在频率环面上光滑截出。相加，再按有限个反射像求和即得 XF8。反射像到原盒内的周期距离不小于原距离减有界格数。

在四维，对任一边 \(y\) 和长 \(h\) 的邻域，按壁层计数有
\[
 \sum_{\operatorname{dist}(x,y)\le h} w_x\le
     C B h^4 w_y\qquad(1\le h\le C s).                           \tag{XF9}
\]
若 \(h<(1+t_y)/2\) 用可比性，否则每层至多 \(Ch^3\) 点并求调和和。三维的 \(w=1\) 直接成立。XF8 逐档求和给行和 \(CB\) 和加权列和 \(CB^2 w_y\)。逐行 Hölder 后求和得
\[
                 {\cal N}(\Pi v)\le C B^2 {\cal N}(v).          \tag{XF10}
\]

## 3　带权延续和真实雅可比

按 [ES6](../physical-spin172/FRAME.md) 令 \(B(Z)\) 为沿严格内点左规速度的对数导数，\(M(Z)=-\delta B(Z)\)，颜色在 \(\Delta\) 中取三份。由
\((B(Z)f)_e=-\partial_e f+O(|Z_e|)(|f_x|+|f_y|)\)
和 XF7，在
\(s^{(4-k)/4}\|Z_{D_1}\|_4<c_0\)
的固定小域有
\[
 \|\Delta^{-1/2}(M-\Delta)\Delta^{-1/2}\|\le1/2,\quad
 \det M>0,\quad
 \left|\log\frac{\det M}{\det\Delta}\right|\le C\|Z_{D_1}\|_2^2 .
                                                                    \tag{XF11}
\]
末式按 [ES96](../physical-spin172/MULTI.md)。一次颜色块是
\(-[Z_e,f_x+f_y]/2\)，故迹为零，二阶迹按 \((\Delta^{-1})_{xy}=O(1)\) 收。整个相对矩阵的 Hilbert–Schmidt 范数平方按 \(\Delta^{-1/2}\delta\) 的二范和同一对角界收 \(C\sum|Z|^2\)，再求对数级数。给壁规后的 \(g_I\mapsto\delta Z\) 在该域单射。两小代表以相对内规 \(h\) 相连时，用 [EF5](../physical-fibre171/CHART.md) 对 \(\partial(h-1)\) 取内积，散度相同消去首项，余项按 XF7 首式吸收。三维此处需要 \(s^{1/4}\) 因子。

给同壁代表 \(Z^0\) 和 \(u\)，令 \(b=\partial\Delta^{-1}u\)。若
\[
 {\cal N}(Z^0)+{\cal N}(b)\le c B^{-3}\varepsilon ,
\]
则存在 \(\delta Z=u\) 且 \({\cal N}(Z)\le\varepsilon/2\)。沿 \((1-t)\delta Z^0+tu\) 取 \(M f=\delta Z^0-u\) 及 \(\dot Z=B(Z)f\)。在 \({\cal N}(Z)\le\varepsilon\) 时 XF10 和 XF7 给
\[
 {\cal N}(\partial f)
 \le C B^2({\cal N}(Z^0)+{\cal N}(b))
          +C B^3\varepsilon\,{\cal N}(\partial f).                \tag{XF12}
\]
吸收后对 \(\dot Z\) 有同阶界，有限内规群紧性及 XF11 给全过程。这一论证控制贴壁权，并未把网移后距离壁一两层的费用放回无权全盒。

四块合起来计算 \(N_I,M,u=\delta Z,{\cal N}^4\)，\(N_I\) 为块点数之和。取 \(\zeta\) 光滑，值在 \([0,1]\)，在 \([0,1/16]\) 为一，在 \([1,\infty)\) 为零。对积概率 Haar 定义
\[
 q_C^1=\zeta({\cal N}(Z)^4/\varepsilon^4)
     h_0^{-N_I}\det M\,(\beta/(2\pi))^{3N_I/2}
                     e^{-\beta\|u\|^2/2},\quad
 q_C^0=1-\int q_C^1dg_I,\qquad h_0=(2\pi^2)^{-1}.                \tag{XF13}
\]
在图外光滑延零。由 XF11 第一行密度积分不超过一，第二项作后续归一实验的质量。概率分析时等价于先抽 \(u\sim N(0,\beta^{-1}I)\)，无小原像或截断未接受即失败。设
\[
 A_C=\min\left(\beta^2\sum_C w_e|b_e|^4,\ \beta^2/\lambda\right).
\]
则对某固定 \(c_1\) 有
\[
 \begin{array}{ll}
 {\rm 失败}&T_C+A_C\ge B^{-c_1}\beta^2/\lambda,\\
 {\rm 成功}&T_C(g)\le B^{c_1}(T_C+A_C),\\
 & E A_C\le C B s^k .
 \end{array}                                                       \tag{XF14}
\]
首行用 XF12 于最小值代表，因小弦与主角可比。成功时小量情形用 XF12 沿途界，否则用支撑和已经给定的三维壁费。常数项由 \(T_C\) 覆盖。末式由正弦基 \(|\partial\phi_n(e)|^2\le C s^{-k}\lambda_n\) 得 \(\sup_e\beta E|b_e|^2\le C\)，再用高斯四次矩。未截断的四次高斯量不取正指数矩。下一页 [网格和内壁](GRID.md) 使用这些条件概率。
