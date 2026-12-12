# 周期格上真平坦表的分支、距离和弧长

取三维周期格，三轴 \(4\le L_i\le L=\max_i L_i\)，点数 \(V=\prod_i L_i\)，正边数 \(E=3V\)。\(G\) 固定紧连通，度量双不变，记
\[
 \mathcal F=\{X\in G^E:P_f(X)=1\text{ 对每面 }f\},\qquad
 d_E(X,Y)^2=\sum_e d_G(X_e,Y_e)^2,\qquad
 d_{\rm orb}(X,Y)=\min_{g\in G^V}d_E(X,g\cdot Y).
\]
规变为 \((g\cdot X)_{xy}=g_x X_{xy}g_y^{-1}\)，乘积与 [ROOTS (1019)](../small-flat71/ROOTS.md) 同向。记 \(A_i(X;x)\) 为站 \(x\) 起绕第 \(i\) 轴一圈的积。固定根 \(o\) 时写 \(A(X)=(A_i(X;o))\)。

## 1　树规和真平坦表

将根平移到坐标原点。以 \(g_X(x)\) 记从根沿 \(1,2,3\) 坐标次序到 \(x\) 的积，长度至多 \(3L\)。对任意 \(A\in G^3\)，记 \(U(A)\) 为第 \(i\) 方向边在最后一缝 \(x_i=L_i-1\) 取 \(A_i\)，其余取单位的表。当 \(X\in\mathcal F\)，
\[
       A(X)\in{\cal C}_G(3),\qquad
       g_X\cdot X=U(A(X)),\qquad
       \mathcal F/G^V\simeq {\cal C}_G(3)/G .
                                                                    \tag{1456}
\]
交换两个相邻不同方向的步只差一个面，所以从根按两种次序绕各轴得到相同的积。树规后内部边由重排到同一起点路径得到单位，越缝边先将其方向的整圈移到最前，余下路径正是末点的树路径。反过来，\(U(A)\) 平坦当且仅当 \(A\) 真交换。规变只在根同时共轭三圈，反向共同共轭可用常规变实现。相同论证在任一站给
\(A_i(X;x)=g_X(x)^{-1}A_i(X;o)g_X(x)\)，三个方向用同一份标架。

定义 \(\mathcal F_T=\{X\in\mathcal F:A(X)\in{\cal A}\}\)，其中 \({\cal A}=G\cdot T^3\) 见 [SLICE](SLICE.md)。它是所有环面平坦表的并，按 (1456) 与前页识别为
\(\mathcal F_T/G^V\simeq T^3/W\)。每个中心平坦表均在此分支。以下在 \(G^3\) 和 \(T^3\) 中一律用权
\[
                    a_i=\sqrt V/L_i .
\]

## 2　每站绕圈给出的下端和同一份上端

对任意两份原表，每个站和方向都有
\[
       d_G(A_i(X;x),A_i(Y;x))^2
              \le L_i\sum_{e\text{ 在该圈上}}d_G(X_e,Y_e)^2 .
\]
每条有向边在其方向的全部基圈中恰计 \(L_i\) 次，所以
\[
    \boxed{\quad
       \frac1V\sum_x d_{G,a}\big(A(X;x),A(Y;x)\big)^2
                           \le d_E(X,Y)^2 .
    \quad}                                                         \tag{1457}
\]
这里未丢掉三轴的正交求和。对真平坦表 \(X,Y\)，每个站的两份三元组分别与根处的对同时共轭等价，故 (1457) 给
\(d_{\rm orb}(X,Y)\ge d_{G,a}^{\,q}(A(X),A(Y))\)。
若两表在不同的环面与非环面分支，由 (1447)
\[
        d_E(X,Y)\ \ge\ d_{\rm orb}(X,Y)
                     \ \ge\ c_G\frac{\sqrt V}{L}.
                                                                    \tag{1458}
\]
有多个非环面分支时，同一结论对任意两个不同的连通分支成立。确实 (1446) 给出有限个紧分支，共同共轭因群连通而保持各分支，(1456) 和连续树规说明原表对应分支也连通。

若 \(X,Y\in\mathcal F_T\)，则
\[
 \boxed{\quad
   C^{-1}d_{T,a}^{\,W}(A(X),A(Y))
       \le d_{G,a}^{\,q}(A(X),A(Y))
       \le d_{\rm orb}(X,Y)\le d_{T,a}^{\,W}(A(X),A(Y)).
 \quad}                                                            \tag{1459}
\]
第一式为 [PATH (1451)](PATH.md)。最后一式将两份环面代表在同一最优 Weyl 标号下记为 \(t,s\)，每轴取 \(b_i\in\mathfrak t\) 使 \(s_i=e^{b_i}t_i,\ |b_i|=d_T(t_i,s_i)\)。任选 \(\exp p_i=t_i,\ p_i\in\mathfrak t\)。按轴常边的两张表
\(\exp(p_i/L_i)\) 和 \(\exp((p_i+b_i)/L_i)\)
分别与原表规等价，且 \(d_E^2\) 至多 \(\sum_i V|b_i|^2/L_i^2\)。这一步使用同一份 Weyl 取向。

## 3　规商上的精确长度

以 \(d_{\rm tor}=d_{T,a}^{\,W}\) 记 (1456) 在 \(\mathcal F_T/G^V\) 上诱导的度量。由 (1450)，对每个 \(X\in\mathcal F_T\)，在
\[
  d_{\rm orb}(X,Y)<
             c_G\min\{\sqrt V/L,\sigma_a(A(X))\}
        \quad\text{且}\quad Y\in\mathcal F_T
\]
时，(1459) 中 \(d_{G,a}^{\,q},d_{\rm orb},d_{\rm tor}\) 三个值严格相等。这个**以 \(X\) 为中心**的等式不要求两点共用一个无碰撞邻域。对每条规商上的连续可求长路径 \(\gamma\)，有
\[
         \operatorname{len}_{\rm orb}(\gamma)
                     =\operatorname{len}_{\rm tor}(\gamma).
                                                                    \tag{1460}
\]
一方向由 (1459)。反向将任一子路按 \(d_{\rm orb}\) 弧长参数化，得 \(1\)-Lipschitz 路。在每个固定参数 \(t\) 附近，以上逐点等式给
\(d_{\rm tor}(\gamma(t),\gamma(t'))\le|t-t'|\)，近邻半径可随 \(t\) 变。故整条子路也满足首尾的这一不等式。具体从起点出发，满足不等式的参数集合由连续性闭合，若最大参数不是终点，以上局部估计和三角不等式将它向右推进，矛盾。对任意分割的各子路相加，再取上确界即可。若某个长度无穷，(1459) 说明另一个也无穷。

因而在这份规商内，任意连续非负势的加权弧长对两种度量也相等。两种弧长测度在每一子区间上一致。其内在无权距离恰为 \(d_{\rm tor}\)，上端可将上一节的 \(p_i+s b_i,\ 0\le s\le1\) 置于常边路径，下端取 (1460) 和三角不等式。这里没有将远点间的 \(d_{\rm orb}\) 与内在距离直接认同。

## 4　未取商时的实际路径

对两份实际 \(X,Y\in\mathcal F_T\)，有分片光滑路径 \(\gamma\subset\mathcal F_T\) 满足
\[
      \gamma(0)=X,\qquad\gamma(1)=Y,\qquad
       \operatorname{len}_E(\gamma)\le C\sqrt{VL}\, d_E(X,Y).
                                                                    \tag{1461}
\]
确实
\(d_{G^V}(g_X,g_Y)\le\sqrt{3VL}\,d_E(X,Y)\)
由每条树路径的 Cauchy 得出，且
\(d_{G^3}(A(X),A(Y))\le\sqrt L\,d_E(X,Y)\)
由根处三条圈得出。用 [PATH (1454)](PATH.md) 的等权结论先在 \({\cal A}\) 内取实际路径 \(A(t)\)。在 \(g_X^{-1}\cdot U(A(t))\) 上，末缝重复只给
\(\max_i\sqrt{V/L_i}\) 的长度倍数。再固定 \(U(A(Y))\)，沿 \(G^V\) 内 \(g_X^{-1}\) 到 \(g_Y^{-1}\) 的最短路作规变。每条边的速度至多两端速度之和，每站出现六次，故全部长度至多群路径长度的 \(\sqrt{12}\) 倍。合并即得 (1461)。在 (1454) 中的一次共同共轭可直接作为常站规变，环面线段则保持一份固定环面。这样整条路径只用了环面变化和站点规变。
