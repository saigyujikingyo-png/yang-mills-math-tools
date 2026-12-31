# 只让内档弧和配对，外档另付法向通量

沿 [G3–10](Fields.md) 的同一端点、角场和两种深度。以下所有 \(C_p\) 上端是在 G8、G9 上逐场成立。复用 [IA4–13](../physical-wallcap289/Arcs.md)、[IS1–9](../physical-wallcap289/Score.md) 的方向、帽函数和壳计数。写 \(a,\delta\) 为本次的深度和角界，\(\mathcal H=(a/d)^2\)，
\[
 b=\rho E+\delta,\qquad v=\rho m_Q/n^2,\qquad
 \mathcal H\le CH,\quad
 \mathcal H b+\mathcal H\delta+\ell v\le C\sqrt c,\qquad
 \rho\|A\|_2^2/a^2\le C c .                                       \tag{G11}
\]
对于第二次 \(\delta=\gamma\)，须配 \(\mathcal H=1\)。首式小量不能用全域同一最大角与 \((D/d)^2\) 相乘。

## 1　从内档传到外档

第一和第二种角场均可统一写作 \(A=\Phi(\Im g)\)。IA7 的竞争者取 \(\Phi(\Im B_u)\)。由于 \(\Phi\) 共轭等变且不扩张，梯度由 \(\partial_Y B_u\) 支付，质量偏差由 \(|B_u-G_r|\) 支付，不用 \(\Phi(\Im g)=\Im g\)。故 G8 在固定倍 \(d\) 内给
\[
 \sum_{s\le 16d}\bar K_s\le C_p,\qquad
 \sum_{s\le 8d}\bar M_s+\sup_{s\le16d}\bar K_s\le C_p b .
 \tag{G12}
\]
固定倍可调整，均只在所需范围取。第二式为 IA10–11，前几档下端梯度由 G6 给出。这里及下文超出 \(4a\) 的角场无需取。按需可对固定倍数 \(d\) 的普通圆几何检查使用 G8，且 \(a=o(R)\) 保证未遇别层。

对 \(s\ge d\) 的单档，用 IA10 的同一路组，\(H_s\) 指两层切向键搬运差的 \(\sqrt\rho\) 倍，\(J_s\) 指角搬运差的 \(\sqrt\rho/s\) 倍。有
\[
 E_{\rm 路}(H_s^2+J_s^2/\delta^2)\le C_p(s/d)^2
\]
由 G8，角项可直接用该档盘内 \(O(s^2)\) 面及 Cauchy。将 \(\mathcal T X_{r_0}\) 代入 \(Q_r\)（\(r_0\in I_s,\ r\in I_{4s}\)），对梯度与质量组成的直和取二范，再在路上取二范，得
\[
 \sqrt{\bar K_{4s}}\le\sqrt{\bar K_s}+ C_p\delta s/d.
\]
分奇偶二幂递推。于是
\[
 \bar M_s\le\bar K_s\le C_p\big[b+\delta^2(s/d)^2\big]\ (d\le s\le4a),
 \qquad \sum_{d/32\le s\le4a}\bar K_s
        \le C_p[b(1+\log\mathcal H)+\delta^2\mathcal H]\le C_p\sqrt c.
 \tag{G13}
\]
所以 [Fields §4](Fields.md) 中 \(d/32<s\le a/32\) 的段可直接舍作小量。具体沿段比较 \(A_r\) 与 \(X_r\)，按 [IS14](../physical-wallcap289/Score.md) 末段的 \(q^2\) 计数上端，每档归一化的费用至多 \(C\bar K_{8s}\)。所有触及 \(F\) 的段此时整条在 \(Q\) 内。

## 2　速度与一阶混合面

把 IS2 的虚场记为 \(U(p)\)，提及原全场时必写上标 \(\tau\)。记 \(V(p)=\chi U(p)\)，接缝速度例外为 \(\chi A\)。在 \(\max(1,|p|)\asymp s\) 的壳上令
\[
 N_s^2=\rho s^{-2}\sum_{p\asymp s}\|\nabla^{\rm n}V(p)\|_2^2,\qquad
 T_s^2=\rho s^{-2}\sum_{p\asymp s}\|\partial_{Y(p)} V(p)\|_2^2 .
\]
\(N_s\) 是本页的范数，盘内面弦距和另记 \(L_s(i)\)。首档将 \(\rho\|V(0,0)-\chi A\|_2^2\) 加入 \(N_1^2\)。固定倍重叠不影响下式。
\[
 \begin{aligned}
 \sum_{s\le d}(N_s^2+s^{-2}T_s^2)&\le C_p(b+v),&
 \sum_{s\le d}T_s^2&\le C_p(1+\ell v),\\
 N_s^2+T_s^2&\le C_p\big[b+v+\delta^2(s/d)^2\big],&& d\le s\le 2a .
 \end{aligned}                                                     \tag{G14}
\]
内档取 IS3，改用 G12。插入 \(\chi\) 的切向差逐档至多 \(Cv\)，因为各 \(X_{r_0}\) 和搬运后切向二范至多 \(\sqrt{m_Q}\)，每档 \(O(s^2)\) 个法向点。内档数为 \(O(\ell)\)。外档沿 IS3 第一行，对固定帽路沿 \(j\) 精确抵消，沿 \(t\) 以一格窄矩形填充，计 \(C\delta^2\mathcal S(Cs)\)。换帽时以 \(A_{r_0}\) 取代 \(X_{r_0}\) 的代价为固定邻档 \(\bar M\) 和。闭路余项同样由 \(C\delta^2\mathcal S(Cs)\) 支付。切向差由 IS4 的路长和边缘概率，给相邻档 \(\bar K\) 和加 \(C\delta^2\mathcal S(Cs)+Cv\)。G8、G12、G13 即给 G14。

在 [IS6](../physical-wallcap289/Score.md) 的混合面导数中，**仅把系数** \(\zeta_a\) 换成 \(\zeta_d\)。这一步不换真实速度的法向面项。删掉的混合面部分乘 \(\rho\) 后至多
\[
 C_p\sum_{c_2 d\le s\le C a}(s/d) T_s
 \le C_p\big[\sqrt{\mathcal H}\sqrt{b+v}+\delta\mathcal H\big]
 \le C_p c^{1/4}.                                                  \tag{G15}
\]
这里 \(c_2>0\) 为固定几何常数，临界处的有限邻档用 G12 及 IS4 的逐档版，即 G14 末行对这些邻档同样成立。第一步在每档以 G8 对混合面弦距作 Cauchy，下一步只对几何数列求和。若 \(a=d\)，所删部分为零。墙缝混合面以 \(\rho\|\partial_V(\chi A)\|_2^2\le C(\rho E+v)\) 及 G8 首档支付。

因此实际只在 \(O(L)\) 面内用 IS7–9，详见 [两端比较](Proof.md)。同时，纯法向一阶项中，除 \(d\eta\) 的共同轴项以外，协变差的费用同样是 \(O_p(c^{1/4})\)。内档用 G8 在深度 \(O(d)\) 的总上端与 G14 的首行。外档在 G15 中改用 \(N_s\) 即可。同面搬运绕路的误差乘 \(\rho\) 后至多 \(C\delta\mathcal S(a)\le C_p\delta\mathcal H\)，因为不同前缀只差该面环，前缀作用于模至多 \(\delta\) 的虚场。

## 3　把 \(d\eta\) 换成法向矩形

当 \(a=d\)，纯法向的剩项用 G8、G11 作 Cauchy 至多 \(C_p\sqrt c\)。下文给出同时覆盖 \(a=D>d\) 的估计。只需 G9 和 G8。固定一臂、单端和切向点 \(i\)。在该列的有限法向矩形内沿墙 \(j=0\) 的时间树及各行从墙起的 \(j\) 边作坐标标架，以接缝下端为根。这是对冻结导数数值的共同共轭，不在此规下求 Jacobian。标架中所有 \(j\) 边为一，时间键记作 \(V_{j,t}^t\)，且 \(V_{0,t}^t=1\)。正向法向面取先 \(j\) 后 \(t\)，面积矩阵为
\[
 P_{j,t}=V_{j+1,t}^t(V_{j,t}^t)^{-1},\qquad F_{j,t}=\Im P_{j,t}.
\]
正面反向读也不改实作用。固定面首点 \(p\)，以 \(P'(0)P(0)^{-1}\) 表示导数，其与 \(F_{j,t}\) 的欧氏配对正是作用导数。把四条速度均搬回首点，逆边用负的搬回速度。替换成 \(\eta_l V(p)\) 的误差由首点到各正边尾点至多两步的协变差乘 \(C/s\)，另加 \(C\delta |1-P_{j,t}|/s\) 及根缝例外。它们已由上节末段支付。剩下的精确系数
\[
 w_{j,t}=(d\eta)_{j,t}
\]
只在 \(r(p)\asymp a\) 的外带，\(|w|\le C a^{-2}\)。在上述树标架用 \(\chi A_i\) 代替 \(V(p,i)\)。对每个外带 \(p\)，
\[
 \frac{\sqrt\rho}{a}\|V(p)-\chi A\|_2
 \le C_p\big[\sqrt b+\delta\sqrt{\mathcal H}\big] .               \tag{G16}
\]
确实换 \(X_{r_0}\) 为 \(A_{r_0}\) 用 G12、G13 相邻档的 \(\sqrt{\bar M}\)。与树标架相比的固定只数线段闭路由 \(C\delta L_{Ca}(i)\) 支付，其中 \(L_{Ca}\) 是 IA6 的盘内弦距和，\(\rho\|L_{Ca}\|_2^2/a^2\le C_p\mathcal H\)。根路径可过真实墙缝，闭路仍用真面填充。对 \(O(a^2)\) 个 \(p\) 及 \(w\) 作 Cauchy 后，G16 造成的误差至多 \(C_p(\sqrt{\mathcal H b}+\delta\mathcal H)\)。

对固定 \(t_0\le-Ca\)，取前缀 \(B_{j,t}=[0,j+1]\times[t_0,t+1]\)。记 \(M_i\) 为本列检查矩形内的 \(\sum|1-P_{j,t}|\)。有
\[
 \left|\sum_{h=0}^{j}\sum_{v=t_0}^{t}F_{h,v}\right|
 \le |1-P_{B_{j,t},i}|+\tfrac12 M_i^2 .                         \tag{G17}
\]
固定行逆序相乘 \(P_{j,v}\cdots P_{0,v}=V_{j+1,v}^t\)，再按时间正序相乘正是矩形环。对任意单位四元数列 \(Q_b\)，
\[
 \left|\prod Q_b-1-\sum(Q_b-1)\right|
 \le\sum_b\left|\prod_{h<b} Q_h-1\right||Q_b-1|
 \le\tfrac12\left(\sum|Q_b-1|\right)^2 .
\]
取虚部即 G17。此处矩形环与线性和没有直接相等的假设。

还需 \(w\) 的混合差分总变差。由于 \(d(df)=0\)，可从四项的 \(d(\zeta_a df)\) 中减去首点的 \(\zeta_a(p)d(df)\)。余下每项是 \(\zeta_a\) 的一阶差与 \(f\) 的一阶差的乘积。在外带上 \(f,\zeta_a\) 的 \(h\) 阶导数至多 \(C_h a^{-h}\)，包括墙侧的单侧延拓，\(h\le3\)。故
\[
 \sum_{j\ge0,t}|\Delta_j^+\Delta_t^+w_{j,t}|\le C/a^2 .
\]
原点附近 \(w=0\)，墙的接缝速度例外早已单付。对 \(F\) 作两次离散分部，因从 \(0,t_0\) 起取前缀，左端无额外边界项，远端 \(w\) 为零。利用 G9、G17 和 \(\sum_i\rho M_i^2\le C a^2\mathcal S(a)\)，得
\[
 \begin{split}
 \left|\rho\sum_{i,j,t}w_{j,t}\langle F_{j,t}(i),\chi_i A_i\rangle\right|
 &\le C_p\sqrt{\rho}\|A\|_2/a+C_p\delta\mathcal H
 \le C_p\sqrt c .                                                 \tag{G18}
 \end{split}
\]
此处 \(a=D\) 用 G9。若 \(a=d\) 已由本节首句直接支付，不需要把 G9 的 \(D\) 改成 \(d\)。若直接以 G8 在深度 \(D\) 作整盒 Cauchy，第一项会多乘 \(\sqrt{\mathcal H}\)，不能在固定 \(c\) 下闭合。

## 4　单端二阶导数

由 G11、G14 的内外合计，\(\sum_s(N_s^2+T_s^2)\le C_p\)，因为外档总和至多 \(C_p[(b+v)(1+\log\mathcal H)+\delta^2\mathcal H]\)。[RB17](../physical-fourpath286/Interpolation.md) 中 \(M_f^2v_f\) 总费乘 \(\rho\) 后至多 \(C\delta^2\mathcal S(a)\)。\(N_f^2\) 由两类梯度、根点及 \(C\rho\|A\|_2^2/a^2\) 支付。故冻结速度有
\[
              \rho\sup_{|z|\le1}|S_\tau''(z)|\le C_p .            \tag{G19}
\]
G18 只为了降一阶误差，二阶费用并不需要对曲率取对数。
