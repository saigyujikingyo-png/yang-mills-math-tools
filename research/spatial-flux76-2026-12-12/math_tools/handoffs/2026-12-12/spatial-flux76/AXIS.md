# 任意背景上的单轴下端和可达到的路径

群 \(G\) 紧连通，李代数简单，度量由一个固定忠实酉表示的归一实迹给出。原空间周期为 \(L_1,L_2,L_3\ge4\)，\(L=\max_i L_i,\ V=\prod_i L_i\)。先假定最大和最小边长之比不超过一固定常数。下文的 \(Z\) 表有限中心。用一格为单位，\(\omega(s)=2\operatorname{asinh}(\sqrt{s}/2)\)，
\[
 \ell(p)=\sum_i(2-2\cos p_i),\qquad
 F_0=(\dim G)\sum_p\omega(\ell(p)),\qquad
 {\cal D}(X)=\operatorname{Tr}\omega(\Delta_X)-F_0,\qquad
 \Delta_X=\sum_i(2-T_i-T_i^*) .
\]
\(T_i\) 是带有 \(\operatorname{Ad}X\) 的空间正向平移，\(p_i=2\pi k_i/L_i\)。三条平移**不要求对易**。\(H_{i,y}(X)\) 为横截点 \(y\) 对应的一条整轴正向绕圈，取轴坐标零为基点。记 \(M_i=V/L_i\)。

## 1　把混合方向的代价下控到一条轴

对单个复色角和真实群元定义
\[
 \Phi_i(\theta)=\sum_p[\omega(\ell(p+\theta e_i/L_i))-\omega(\ell(p))],
 \qquad
 U_i(g)=\sum_{e^{\mathrm i\theta}\in{\rm spec}(\operatorname{Ad}g)}
                                                        \Phi_i(\theta).
                                                                    \tag{1}
\]
特征值均重复计。则对任一方向 \(i\) 和每个空间场 \(X\)，
\[
            {\cal D}(X)\ \ge\
                  \frac1{M_i}\sum_y U_i(H_{i,y}(X)).                 \tag{2}
\]
**三条不等式分别成立，不同时相加。** 当只有沿 \(i\) 的边取同一个群元、另外两向全为单位时取等。

证明。由 [第 71 轮频率式](../small-flat71/SPECTRAL.md) 的对数积分，可将 \(\omega(s)\) 写成 \(1-e^{-ts}\) 对 \(t>0\) 的正测度混合。具体对数项的权为 \(e^{-tu}\,dt/t\)，\(u=2-2\cos p_0\) 按连续 \(p_0\) 平均。将 \(\Delta_X\) 写成轴向 \(A\) 加横向 \(B\)。有限维 Golden–Thompson 不等式给
\[
 \operatorname{Tr}e^{-t\Delta_X}
    \le\operatorname{Tr}e^{-tA}e^{-tB}
    =\sum_v\operatorname{tr}\big(e^{-tA}_{vv}e^{-tB}_{vv}\big).
\]
严格等号那一步由于前一个核只沿轴向非零，后一个核只沿横向非零，两条件同时满足时两端相同。对每个 \(v\)，\(0\le e^{-tB}_{vv}\le H_\perp(t)I\)，\(H_\perp\) 是普通二维横格的回返热核。下端由正定，上端将矩阵指数按有序最近邻步展开，每条路径的正交搬运范数为一。沿每条 \(i\) 轴单独规变，\(A\) 的谱是对应绕圈各角的扭转一维谱。乘回 \(H_\perp\) 恰给普通横向谱和除 \(M_i\)。用普通热迹减去上端再作正积分得 (2)。单轴常边有平移对易和横向普通热核，故两步都取等。

## 2　势在中心的零点

用同一对数积分，先作一维扭转行列式，
\[
 \Phi_i(\theta)=\sum_{p_\perp}\int_{-\pi}^{\pi}
    \log\left(1+
      \frac{\sin^2(\theta/2)}
      {\sinh^2[L_i\omega(\ell_\perp+2-2\cos p_0)/2]}\right)
                                              \frac{dp_0}{2\pi}.     \tag{3}
\]
一维乘积公式由 \(\prod_{k=0}^{n-1}(1-z e^{\mathrm i(2\pi k+\theta)/n})
=1-z^n e^{\mathrm i\theta}\) 对 \(z=e^{-\omega}\) 取模方得到。分母可能为零的单点按瑕积分，\(0\) 角延拓为零。取 \(\theta\in[-\pi,\pi]\)，有
\[
 c|\theta|\le L\Phi_i(\theta)\le C|\theta|,\qquad
                    {\rm Lip}(L\Phi_i)\le C.                        \tag{4}
\]
确实 \(p_\perp=0,\ L_i|p_0|\le|\theta|\) 给下端。零横动量的角导数绝对值乘 \(L_i\) 由
\(C\int_0^\infty |\theta|/(t^2+\theta^2)\,dt\) 控制。其余项以最短频标 \(k_\perp\ne0\) 记，因 \(L_i\omega\ge c(|k_\perp|+L_i|p_0|)\)，乘 \(L_i\) 后的导数受 \(C e^{-c|k_\perp|}\) 控制。函数在零点的连续性也由对数可积支配得到。于是 \(L U_i\) 一致 Lipschitz 且和群到中心的测地距离上下可比。这里用正交矩阵的谱匹配，或在每个局部指数图上沿可微路径以本征角速度控制。具体地，匹配正规矩阵的两套谱，酉本征基间模方给双随机表，其某个置换的弦平方和不大于两矩阵的 Hilbert–Schmidt 差平方。再用 \(\operatorname{Ad}\) 的离散核 \(Z\) 及其在单位处导数单射。

## 3　单轴的有效长度

在 \(G\) 中用
\[
 d_i(g,g')=\inf_{\gamma:g\to g'}
       \frac{\sqrt V}{L_i}\int\sqrt{2U_i(\gamma(l))}
                                         |\dot\gamma(l)|\,dl          \tag{5}
\]
定义距离，取分段光滑路径。中心点权为零，但中心之间的距离一致正，因为零点有限且 (4) 一致。\(d_i\) 在群共轭和中心平移下不变。令 \(a_z\in\mathfrak t\) 满足 \(\exp a_z=z\) 且有最短长度，\(\mathfrak t\) 为一份极大环面代数。若 \(\alpha\) 是实根，取 \(\operatorname{ad}a\) 本征值为 \(\mathrm i\alpha(a)\)，\(C_{\rm ad}|a|^2=\sum_\alpha\alpha(a)^2\)。则
\[
 \boxed{\quad S_i(z)=d_i(1,z)
    = \frac{\sqrt V}{L_i}\frac{\sqrt{C_{\rm ad}}\,|a_z|^2}{4\pi^2}
                                   \int_0^{2\pi}\sqrt{2\Phi_i(t)}\,dt .
      \quad}                                                       \tag{6}
\]
一个最短路为 \(\gamma(s)=\exp(sa_z)\)。空间中取方向 \(i\) 的全部常边为 \(\exp(sa_z/L_i)\)，别的方向为单位。其速度为 \(\sqrt V |a_z|/L_i\)，每张空间面严格平坦，故这条路的 \(\int\sqrt{2{\cal D}}\,|dX|\) 正好等于 (6)。

给出几何证明。沿任一路径将群元提升到单连通覆盖，再取其共轭类的闭仿射 Weyl 室坐标 \(x(l)\)。可以取 \(x(0)=0\)，而 \(x(1)\) 指向中心的一个提升。此投影不增长弧长。确实两共轭类间取最近测地，其初速度在左平凡化后正交于共轭方向，即与起点对易，故可以把起点和速度共轭到一份极大环面内。将对应线段按仿射根超平面折回闭室不增长长度。两类的端坐标由共轭类唯一性给出。由此沿路可用绝对连续的 \(x(l)\) 且 \(|\dot x|\le|\dot\gamma|\)。于是
\[
 \sqrt{2U_i(\gamma)}\,|\dot\gamma|
     \ge \frac1{\sqrt{C_{\rm ad}}}\sum_\alpha
            \sqrt{2\Phi_i(\alpha(x))}\,|\alpha(\dot x)|.
\]
积分后每根至少付 \(|n_\alpha|\) 份角积分，
\(n_\alpha=\alpha(x(1))/(2\pi)\in\mathbb Z\)。在所有指向 \(z\) 的对数上，
\(\sum |n_\alpha|\) 的最小值等于 \(C_{\rm ad}|a_z|^2/(4\pi^2)\)。为见此，若 \(n_\alpha\ge2\)（必要时反根），可从 \(v=x(1)/(2\pi)\) 减一条余根 \(\alpha^\vee\)，指数不变。新点是 \(v\) 与 \(s_\alpha v\) 的严格凸组合，后一权为 \(1/n_\alpha\)。平方长度下降，根绝对值和由凸性不增且在根 \(\alpha\) 处严格下降。端点离散，故有限步后全部根值为 \(0,\pm1\)。此时绝对值和就是平方和，至少为最短对数给出的平方和。反过来最短对数必已满足这条根值条件，其直线同时给每根和 Cauchy 不等式取等。由此证明 (6)，包括非单连通群。
