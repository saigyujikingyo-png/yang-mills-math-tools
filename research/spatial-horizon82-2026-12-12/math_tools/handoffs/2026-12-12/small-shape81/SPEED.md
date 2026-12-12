# 原格全部平坦分支的精确动能

用 [COMPONENT (1474)–(1478)](COMPONENT.md) 的一份分支。空间周期 \(4\le L_i\le L=\max_i L_i\)，\(V=\prod_i L_i\)，\(E=3V\)。用 [FIELD (1456)–(1458)](../small-shape80/FIELD.md) 的平坦表集合 \(\mathcal F\)、规作用、边表距离 \(d_E\) 和规商距离 \(d_{\rm orb}\)。记 \(\mathcal F_A\subset\mathcal F\) 为根处三圈积在 \({\cal C}_A\) 中的表。取
\[
  a_i=\frac{\sqrt V}{L_i},\qquad
  |b|_a^2=\sum_i a_i^2|b_i|^2,\qquad b\in\mathfrak a^3 .
\]
赋予 \(K^3\) 这个平坦度量，商 \(K^3/\Gamma_A\) 的商距记为 \(d_{\rm aff}\)。由 (1456) 它也给 \(\mathcal F_A/G^V\) 上的度量。每个 \(t=\exp x\in K^3\) 有一份实际格代表
\[
   Y(x)_{v,i}=\exp(x_i/L_i)\,
                     A_i^{1_{\{v_i=L_i-1\}}}.
                                                                    \tag{1479}
\]
它平坦，根处轴圈恰为 \(A_i t_i\)。走动的环面在其余方向的每根边的中心化子内。

## 1　每条规商路的长度精确保持

对任意 \(X,X'\in\mathcal F_A\)，记 \(B,B'\) 为根处三圈。由 (1457) 及同时选取仿射商的最近代表，
\[
           d_{G,a}^{\,q}(B,B')\le d_{\rm orb}(X,X')
                                         \le d_{\rm aff}(X,X') .
                                                                    \tag{1480}
\]
左端是对 \(G^3\) 同时共轭取最小距离。右端在 (1479) 上令两份 \(x_i\) 相差 \(K\) 内最短的环面对数即可，不要求 \(A_i\in K\)。

还成立 [PATH (1450)](../small-shape80/PATH.md) 的逐点精确等距半径
\[
 \boxed{\quad
  d_{\rm orb}(X,X')<c\min\{\sqrt V/L,\sigma_a(B)\}
    \quad\Longrightarrow\quad
         d_{G,a}^{\,q}(B,B')=d_{\rm orb}(X,X')=d_{\rm aff}(X,X').
 \quad}                                                            \tag{1481}
\]
取共同共轭使 \(B\in S_A\)，再将 \(B'\) 共轭到距 \(B\) 最近，令 \(B'_i=e^{u_i}B_i\)。由最小化及 [SLICE (1445)](../small-shape80/SLICE.md)，各 \(u_i\) 在 \(\operatorname{Lie} Z_G(B)\) 且互相交换。(1475) 保证可以在 \(Z_G(B)^\circ\) 中同时将它们送入 \(\mathfrak a\)。于是所选 \(B'\) 经调整已在 \(S_A\)，乘上三份小指数正好是此仿射环面内的一条长度 \(|u|_a\) 的路。(1476) 说明代表的调整只改变有限群标号，故 (1480) 全取等。

按 [FIELD (1460)](../small-shape80/FIELD.md) 的弧长参数论证，任何连续可求长规商路的每段 \(d_{\rm orb}\) 长度与 \(d_{\rm aff}\) 长度相等。只用每个固定点与充分近点间的等式，加上这两份度量在紧商空间上诱导相同拓扑。因此从任一绝对连续实际平坦表路 \(X(s)\) 出发，先取规商，再由 [LIFT (1472)](../small-shape80/LIFT.md) 提升到 \(K^3\)，并沿时间取实对数，可以得到绝对连续 \(x(s)\in\mathfrak a^3\) 满足
\[
      [X(s)]=[Y(x(s))],\qquad
       |\dot x(s)|_a=|\dot{[X]}(s)|_{\rm orb}
                                      \le |\dot X(s)|_E
                         \quad\text{几乎处处}.
                                                                    \tag{1482}
\]
反过来，每条绝对连续规商路也由同一论证提升到实空间，并由 (1479) 得实际等速代表。另有全尺度粗比较 \(d_{\rm aff}\le C(L/\min_i L_i)\,d_{\rm orb}\)。确实先把两根处三元组共同约到未加权轨道距离最小，在 [DENSITY (1488)](DENSITY.md) 中相接，每段的环面速度与共轭速度正交，故投影的未加权环面总长不增。再用权比和 (1480) 即得。若提升的能量有限，它属于 \(H^1\)。

## 2　指定中心扭转与站点规变

以 \(\zeta\in Z(G)^3\) 的三条末缝中心乘法仍记为 \(\zeta\)。允许终点为
\(X(T)=\zeta\cdot(g\cdot X(0))\)，其中 \(g\in G^V\) 可选择。该条件等价于规商端点相差 \(\zeta\)。在分支 \(\mathcal F_A\) 内先要求 (1477)，再对 (1482) 的实提升要求
\[
             x(T)=\widetilde R_{n,\gamma}(x(0))
                 \quad(n\in N_{A,\zeta}/K,\ \gamma\in\Lambda^3).
                                                                    \tag{1483}
\]
确实由 (1478)，任一提升后的终点均在这个列表中。若 (1477) 不成立，该分支不存在所求路。

反过来，对任一符合 (1483) 的 \(x\)，(1479) 给出一条原表路，且
\[
 \begin{split}
  \dot Y(x)_{v,i}Y(x)_{v,i}^{-1}&=\dot x_i/L_i,\qquad
        |\dot Y(x)|_E^2=|\dot x|_a^2,\\
  Y(\widetilde R_{n,\gamma} x)
           &=\zeta\cdot (g\cdot Y(x)),\qquad
      g_v=\exp\Big(-\sum_i v_i(c_{n,i}+\gamma_i)/L_i\Big)n .
 \end{split}                                                       \tag{1484}
\]
这里 \(v_i\) 是格点坐标 \(0,\ldots,L_i-1\)。在内部边，终点规变相对起点多给 \(\exp((c_{n,i}+\gamma_i)/L_i)\)。在末缝还多给 \(\exp(-(c_{n,i}+\gamma_i))\)，与 (1478) 的移位精确相消。因 \(n\) 正规化 \(K\)，\(n A_i n^{-1}\) 仍与 \(K\) 交换。这说明一整条实路变换后都可使用同一份 \(g\)，而非只在时间端点挑一份临时代表。

(1479) 的速度与全部规方向正交。规速度在边 \(v,i\) 上右平凡化为
\(\nu_v-\operatorname{Ad}_{Y_{v,i}}\nu_{v+e_i}\)。
与 \(\dot x_i/L_i\) 配对时可去掉该伴随，因 \(Y_{v,i}\) 固定 \(\mathfrak a\) 的每个向量。逐站求和恰为零。这一正交性将在原场最优路的正则性中使用。

## 3　作用的精确等式

给定规不变、中心平移不变的连续势 \(\mathcal D\) 于 \(\mathcal F\)，写 \(D_A(x)=\mathcal D(Y(x))\)。以 \(T>0\) 为时间长度，定义
\[
 \boxed{\begin{split}
 \mathcal I_T(\zeta)
  &:=\inf_{X\in H^1([0,T],\mathcal F),\ g\in G^V
              \atop X(T)=\zeta\cdot(g\cdot X(0))}
       \int_0^T\big(\tfrac12|\dot X|_E^2+\mathcal D(X)\big)\,ds\\
  &=\inf_{A,n,\gamma}\ \inf_{x\in H^1([0,T],\mathfrak a^3)
                     \atop x(T)=\widetilde R_{n,\gamma}(x(0))}
       \int_0^T\big(\tfrac12|\dot x|_a^2+D_A(x)\big)\,ds .
 \end{split}}                                                      \tag{1485}
\]
右端仅取保持的分支和 (1483) 的允许标号。第一方向由 (1482)，另一方向由 (1484)，亦可逐分支使用。若 \(K=\{1\}\)，内层只有常路，贡献 \(T\mathcal D(U(A))\)。给定 \(\zeta\) 的单位分支总可行。

给定外部固定的 \(g\) 时，(1482) 及右侧下界仍成立，(1484) 的反向范例需与所给 \(g\) 相符。例如 \(\zeta=1\) 而 \(g\) 在站点上取不同的中心元时，它对某些边作非平凡平移，任何实际路径都有至少 \(c/T\) 的动能费用。可优化 \(g\) 的问题在单位平坦表取常路就无动能开销。因此下文关于最小作用的等式和最优路正则性始终按 (1485) 的端点条件。任意给定可行 \(g\) 的保端点分片逼近另见 [DENSITY](DENSITY.md)。
