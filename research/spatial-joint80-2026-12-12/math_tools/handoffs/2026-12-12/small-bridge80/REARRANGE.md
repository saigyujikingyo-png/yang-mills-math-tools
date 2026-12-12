# 任意长宽比的同步最短路与等号分类

## 1　结论

取 [GEODESIC](GEODESIC.md) 的群和势。记 \(I=\{i:z_i\ne1\}\ne\varnothing\)，\(q_i=q_{z_i}=C_{\rm ad}|J_{z_i}|^2\)，\(c_i=V/(C_{\rm ad}L_i^2)\)，其中 \(J_v\) 按 [DIAGONAL](DIAGONAL.md) 定义。用单个根的实际混合势
\[
 \Psi(\theta)=\sum_p
     \left[\Omega\big(p+(\theta_i/L_i)_i\big)-\Omega(p)\right],
\]
未用轴取零。对任意正数向量 \(m=(m_i)_{i\in I}\)，定义
\[
      B_m=\min_{b:0\to\pi\mathbf1_I}
             \int\sqrt{2\Psi(b)}\,\Big(\sum_{i\in I} c_i m_i^2\,db_i^2\Big)^{1/2}.
\]
路径在标量角环面 \((\mathbb R/2\pi\mathbb Z)^I\) 上。最小路可取在 \([0,\pi]^I\)，以下 \(b^{(m)}:[0,T_m]\to[0,\pi]^I\) 表示这条路的零能定时，去掉驻留时间。在该盒内它唯一，每个分量在开段严格递增且严格凸。

这个标量半程给出群作用的下端，并确定何时取等。
\[
 \boxed{\begin{split}
      S(z)&\ge 2 B_{(q_i)},\\
      S(z)=2B_{(q_i)}
       &\quad\Longleftrightarrow\quad
           \exists v\ne1,\quad z_i\in\{v,v^{-1}\}\quad(i\in I).
 \end{split}}                                                       \tag{K12}
\]
当取等时 \(q_i=q_v\) 相同。更具体地，所有最短路在零能定时后，实提升从零出发，恰为
\[
 \begin{split}
 S(z)&=2q_v B_{\mathbf1},\qquad T_z=2T_{\mathbf1},\\
 x_i(t)&=\varepsilon_i J_v\,\theta_i(t),\quad
          z_i=v^{\varepsilon_i},\quad \varepsilon_i=\pm1,\qquad
 x_j(t)=0\quad(j\notin I),\\
 \theta_i(t)&=
   \begin{cases}
     b_i^{(\mathbf1)}(t),&0\le t\le T_{\mathbf1},\\
     2\pi-b_i^{(\mathbf1)}(2T_{\mathbf1}-t),&T_{\mathbf1}\le t\le 2T_{\mathbf1}.
   \end{cases}
 \end{split}                                                        \tag{K13}
\]
其中 \(J_v\) 可取任一同轴最短对数除 \(2\pi\)。所有活跃轴用同一份，允许同时作一个 Weyl 变换。任意二阶、三阶中心都覆盖全部标号，特别包括所有 \(SU(2)\) 矩形盒。一般群中只有 \(q_i\) 相同并不足够，例如 \(D_4\) 三份不同的非单位中心元都给同一 \(q\)。

证明用角变量的重排不等式。先在一个标量根上把联合势由若干一维势从下方相切，再将正交动能分到每个根。这样可在未假设各个根同时启动的情形下追踪等号。

## 2　每个扭转热迹在半圈严格递减

沿用 (K2) 的 \(F_i(r,a)\)，固定 \(i\)。令 \(N=L_i,\ \lambda_j(a)=2-2\cos((2\pi j+a)/N)\)。对 \(s>0\) 有
\[
 \begin{split}
   D(s,a)&=\prod_{j=0}^{N-1}(s+\lambda_j(a))
         =2\{\cosh(N\omega(s))-\cos a\},\\
   \int_0^\infty e^{-s r}\frac{-\partial_a F_i(r,a)}{r}\,dr
      &=\partial_a\log D(s,a)=\frac{2\sin a}{D(s,a)}.
 \end{split}                                                        \tag{K14}
\]
第一式是 [AXIS (3)](../spatial-flux76/AXIS.md) 的一维乘积，第二式由有限和直接积分。对 \(0<a<\pi\)，右端是 \(2\sin a\) 乘 \(N\) 个正函数 \(r\mapsto e^{-r\lambda_j(a)}\) 在正半轴卷积的 Laplace 变换。因此每个 \(r>0\) 都有 \(\partial_a F_i(r,a)<0\)。这里的反演也可只用有限部分分式，两边原函数都是同一组相异指数的线性组合，因为 \(0<a<\pi\) 时各 \(\lambda_j\) 互异。卷积在正时间严格为正。

记 \(U=[0,\pi]^I\)。\(\Psi\) 关于每个分量分别为偶函数且以 \(2\pi\) 为周期，零点只有全零角。最后一条由 (K2) 的单根式和 (K14) 得。它在零点外光滑，在全环面 Lipschitz。若 \(0<a_i<\pi\)，则在 \(U\) 上
\[
 \partial_i\Psi(a)
      =\int_0^\infty (-\partial_{a_i}F_i(r,a_i))
                    \prod_{j\ne i}F_j(r,a_j)\, f(r)\frac{dr}{r}>0 .
\]
固定 \(a_i\) 时，这个导数关于每个其余活跃坐标严格递减。积分式可在 \(a_i\) 的任一内紧区间逐项求导，因大 \(r\) 有该轴严格正的最小频率，小 \(r\) 的导数由有限和为 \(O(r)\)。在 \(a_i=0,\pi\) 且全点不是零时，\(\partial_i\Psi=0\) 由反射对称。

## 3　取到标量半程，并将势分到各轴

在标量环面，\(\Psi\) 近零与 \(|(\theta_i/L_i)_i|\) 可比。事实上零动量项等于此量加三次余项，其他动量光滑且一次项成对抵消。此处只须每个盒的有限常数。用 [GEODESIC §3–5](GEODESIC.md) 的中点法与零点附近的壳积分即可得到取到 \(B_m\) 的零能定时路。具体地，零点附近半径 \(R\) 的球内，最短路的加权长度总和为 \(O(R^{3/2})\)，各 \(R/2\) 至 \(R\) 壳上的时间为 \(O(\sqrt R)\)，故总时间有限。将每个角折到 \(a_i=|\theta_i|_{2\pi}\) 保持势且不增任何速度。端点仍为 \(0,\pi\mathbf1_I\)，所以折后的路 \(b\) 也是全环面上的极小路。

取该路的零能定时。它满足
\[
        c_i m_i^2\ddot b_i=\partial_i\Psi(b),\qquad
        \tfrac12\sum_i c_i m_i^2\dot b_i^2=\Psi(b),\qquad
                        \dot b_i(0)=0 .                            \tag{K15}
\]
确实固定时长的作用极小，(K1) 最后的弱变分给速度 Lipschitz。全零点在开段不可再次出现，故 Euler 方程在开段光滑成立。若在某一内点 \(b_i=0\) 或 \(\pi\)，该分量也有零速度。这个坐标超平面在光滑方程下不变，因为 §2 的边界导数为零。局部唯一性和连通延拓将使该分量在整个开段恒定，与两端值矛盾。于是所有分量都在 \((0,\pi)\)，\(\ddot b_i>0\)，\(\dot b_i>0\)。

定义
\[
   g_i(v)=\dot b_i(b_i^{-1}(v)),\quad 0\le v\le\pi .
\]
它连续，零端为零，其余严格正。对任意 \(a\in U\)，有
\[
      \boxed{\displaystyle
             \Psi(a)\ge \tfrac12\sum_i c_i m_i^2\,g_i(a_i)^2 ,}    \tag{K16}
\]
等号当且仅当 \(a=b(t)\) 对同一个 \(t\in[0,T_m]\) 成立。证明是沿坐标截断的路 \(b(t)\wedge a\) 积分。若 \(a\ne0\)，该路除起点外避开全零点。令 \(t_i=b_i^{-1}(a_i)\)，则
\[
 \Psi(a)=\sum_i\int_0^{t_i}\partial_i\Psi(b(t)\wedge a)\dot b_i(t)\,dt
     \ \ge\ \sum_i\int_0^{t_i}\partial_i\Psi(b(t))\dot b_i(t)\,dt .
\]
右端由 (K15) 等于 (K16) 的右侧。如果某个 \(t_j<t_i\)，在这个开区间中第 \(i\) 项严格变大，由 §2 的严格递减性。若 \(a=0\) 则直接取等。

这也给出半程解的唯一性。对另一条折入 \(U\) 的最短路用零能定时，取 (K16) 及逐轴动能配方，其作用至少
\[
     \sum_i c_i m_i^2\int g_i(a_i)|\dot a_i|\,dt
       \ge\sum_i c_i m_i^2\int_0^\pi g_i(v)\,dv
       =B_m .
\]
故两步均取等。前一步迫使路在 \(b\) 的像内且 \(|\dot a_i|=g_i(a_i)\)，后一步排除回走。按零能定时去掉起点驻留，就只能是同一个 \(b(t)\)。这给出了 (K12) 中使用的唯一标量半程。


## 4　逐根分配动能

回到群，取 (K1) 的零能定时最短路。未用轴在任意最短路中都保持不动。确实将该坐标置零不增势且减去其全部动能，若它曾变动，固定时长的作用严格下降。取从零起的连续实提升，
\[
   y_{\alpha i}(t)=\alpha(x_i(t)),\qquad
   a_{\alpha i}=|y_{\alpha i}|_{2\pi},\qquad
   n_{\alpha i}=y_{\alpha i}(T_z)/(2\pi)\in\mathbb Z .
\]
因 \(\sum_\alpha|\alpha(\dot x_i)|^2=C_{\rm ad}|\dot x_i|^2\)，每一时刻的动能与势恰好是
\[
        \sum_{\alpha}\left[\tfrac12\sum_i c_i\dot y_{\alpha i}^2
                                           +\Psi(a_\alpha)\right].
\]
用 (K16) 及平方配方，对任意 \(m_i>0\) 同时得到
\[
 \begin{split}
  S(z)&\ge\sum_{\alpha,i}c_i m_i
                 \int g_i(a_{\alpha i})|\dot y_{\alpha i}|\,dt\\
      &\ge 2\sum_i c_i m_i \Big(\sum_\alpha|n_{\alpha i}|\Big)
                                             \int_0^\pi g_i(v)\,dv\\
      &\ge 2\sum_i c_i m_i q_i\int_0^\pi g_i(v)\,dv .               \tag{K17}
 \end{split}
\]
第二步把周期非负函数 \(g_i(|u|_{2\pi})\) 在实直线上取原函数，比较总变差和两端差。最后一步由 [AXIS (6)](../spatial-flux76/AXIS.md) 的余根减法。在 \(m_i=q_i\) 取值，末行就是 \(2B_m\)，得 (K12) 的下端。

若所有 \(z_i=v^{\varepsilon_i}\)，则 \(m_i=q_v\) 相同，\(B_{(q_i)}=q_v B_{\mathbf1}\)。用 (K13) 的显式路，恰有 \(q_v\) 根在所有轴同时取值 \(\pm\theta_i\)，其余根全零。每一份非零根的势及各向速度平方都等于标量值。将半程在 \(\pi\mathbf1_I\) 同时反射并反向定时，势由偶性和周期性保持，作用为 \(2q_v B_{\mathbf1}\)。故取到下端。

## 5　为什么各根不能各自等待

反设取到 (K12) 的下端，仍用 \(m_i=q_i\)。因为各项费用非负，(K17) 的三步均取等。先列出其全部约束。

1. 对每轴 \(i\)，都有 \(\sum_\alpha|n_{\alpha i}|=q_i\)，而 \(\int_0^\pi g_i>0\)。若某根有 \(|n_{\alpha i}|\ge2\)，余根减法使绝对值和严格减小，矛盾。故根值都为 \(0,\pm1\)。由平方和等于绝对值和，终点实提升是该中心元的最短对数，写 \(x_i(T_z)=2\pi J_i\)。
2. 每个 \(y_{\alpha i}\) 在实直线上从零单调走向其终值。确实 §4 中的实原函数严格递增，尽管其导数在整圈处为零，变差取等仍强迫其复合函数单调。特别当 \(n_{\alpha i}=0\)，该根在该轴全程实值为零。
3. 对每一根，全部 \(a_{\alpha i}(t)\) 对每个 \(t\) 都在同一向量曲线 \(b^{(m)}\) 的像上，由 (K16) 的取等和连续性。并有
\[
      |\dot y_{\alpha i}|=m_i g_i(a_{\alpha i})
                                 \quad\text{几乎处处}.             \tag{K18}
\]

第二条已经使同一轴的所有非零根被一个共同进度约束。事实上由 [ORBITS §1](../small-bridge79/ORBITS.md)，最短 \(J_i\) 的零根张成 \(J_i^\perp\) 的对偶方向，故 \(x_i(t)=J_i\theta_i(t)\)，\(0\le\theta_i\le2\pi\) 单调。令 \(\mathcal A_i=\{\alpha:n_{\alpha i}\ne0\}\)。对 \(\alpha\in\mathcal A_i\)，根角恰为 \(\pm\theta_i\)。此时尚未假设不同轴或不同根的出发时刻相同。

由 (K7) 和最短路单射性，任何内部时刻都不是完整中心表。故至少有一条轴 \(i\) 满足 \(0<\theta_i<2\pi\)。取任一 \(\alpha\in\mathcal A_i\)，其 \(a_{\alpha i}>0\)。第三条和 §3 的严格递增性迫使每个活跃轴 \(j\) 都有 \(a_{\alpha j}>0\)。于是所有 \(\theta_j\) 此时都在开区间内，且该根属于每个 \(\mathcal A_j\)。再从任何其他轴开始同一论证，得到所有 \(\mathcal A_i\) 相同。故各个 \(J_i^\perp\) 相同，各 \(J_i\) 共线。非零根的值只可能是 \(\pm1\)，所以 \(J_i=\varepsilon_i J_v\)，所有中心值互为同一元或其逆。这个推论对商群中的不同最短提升也作了限制。

最后所有 \(m_i=q_v\)。整体质量倍乘 \(q_v^2\) 只给半程时间倍乘 \(q_v\)，由唯一性
\(b^{(m)}(t)=b^{(\mathbf1)}(t/q_v)\)。于是在 (K18) 中
\(m_i g_i(v)=\dot b_i^{(\mathbf1)}((b_i^{(\mathbf1)})^{-1}(v))\)。
每条轴在开段都未停在端角，且在内角速度严格正。故从零出发积分此速度倒数，每份都在同一个 \(T_{\mathbf1}\) 达到 \(\pi\)，随后按 (K13) 反射。仅凭速度方程在零点可能留有等待，前面关于开段和根支撑的论证正好排除这种自由度。这就完成了等号分类。

## 6　中央化子与起步

在 (K13) 的整个开段，各活跃角严格在 \((0,2\pi)\)。所以共同中央化子始终等于 \(Z_G(J_v)\)，由 [ORBITS (R4)](../small-bridge79/ORBITS.md) 对每一活跃坐标分别应用即可。除未破缺的根外，其余根都有相同的标量角大小向量。该结论不需要根在不同坐标取相同的符号。

给出一份用于端点的局部估计。令 \(u_i(t)=\theta_i(t)/L_i,\ d(t)=|u(t)|\)，本节的 \(u\) 只指实标量角。取 \(\lambda=C_{\rm ad}/V\)。在起点附近有一个单位向量 \(e\) 使
\[
     u(t)=\tfrac12\lambda t^2\{e+O(L^4\lambda t^2)\},\qquad
     \dot u(t)=\lambda t\{e+O(L^4\lambda t^2)\}.                     \tag{K19}
\]
这里 \(e_i>0\) 对每个活跃轴成立，不主张在无界长宽比时有统一正下端。末端用对称性。

为证此，把 \(\Psi\) 用 \(u\) 表示。对 \(0<d\le c/L^4\)，零动量项是 \(d+O(d^3)\)，其梯度为 \(u/d+O(d^2)\)。非零动量项的 Hessian 总和范数至多 \(CL^4\)，因每一项距奇点至少 \(c/L\)，\(\Omega\) 的二阶导数由该距离倒数控制。非零项在原点的总梯度为零。于是
\[
   \ddot u=\lambda(u/d+O(L^4d)),\qquad |\dot u|^2=2\lambda(d+O(L^4d^2)).
\]
径向方程 \(d''=(|\dot u|^2-|d'|^2)/d+\langle u/d,\ddot u\rangle\) 给 \(c\lambda\le d''\le C\lambda\)，故 \(d\asymp\lambda t^2\)。再有
\((u\wedge\dot u)'=O(\lambda L^4 d^2)\)，于是 \(|(u/d)'|\le C\lambda L^4t\)。取极限方向后两次积分即得 (K19)。

由于势逐轴偶，非零动量的第 \(i\) 分量梯度可改用 \(O(L^4 |u_i|)\)，零动量余项可用 \(O(d |u_i|)\)。故 \(f_i=u_i/t^2\) 满足
\((t^4 f_i')'=O(\lambda L^4)t^4 f_i\)，这里表示绝对值不等式。由 (K19)，\(t^4 f_i'\to0\)。若 \(f_i(0)=0\)，两次积分使其在 \([0,t]\) 上的最大模至多自身乘 \(C\lambda L^4t^2\)，小 \(t\) 时只能为零。与 §3 的严格正性矛盾。

