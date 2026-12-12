# 全标号定理　每个非共环面分支严格较贵

固定紧连通群 \(G\)，李代数非阿贝尔简单，采用任意固定双不变度量。覆盖比较时上层拉回同一度量。空间三周期 \(L_i\ge4\)，\(m=\min_i L_i,\ L=\max_i L_i,\ V=\prod_iL_i\)，\(T>0\)。逐个指定 \(\zeta\in Z(G)^3\)，末规变自由。令 \(I_{A,\zeta}(T)\) 为在平坦分支 \(A\) 上
\[
 \inf_{\substack{X\in H^1([0,T],\mathcal F_A),\ g\in G^V\\
                   X(T)=\zeta\cdot(g\cdot X(0))}}
       \int_0^T\left\{\tfrac12|\dot X|_E^2+
           \operatorname{Tr}\omega(\Delta_X)-\operatorname{Tr}\omega(\Delta_1)
        \right\}dt,\qquad \omega(s)=2\operatorname{arsinh}(\sqrt s/2).
\]
定义同 [SPEED (1485)](../small-shape81/SPEED.md)。不保持的分支上取 \(+\infty\)。记 \(I^G_\zeta\) 为全部分支的最小值，\(I_{{\rm tor},\zeta}\) 只用单位分支，即三根轴圈可同时共轭入一份固定极大环面的真平坦表。

## 1　总式和长度次数

存在只依 \(G\) 与度量的 \(c_G>0,\ B_G<\infty\)，令
\[
      \eta_G=c_G\frac{V}{L^4}\left(\frac{m}{L}\right)^{B_G}.
\]
对任意 \(T>0\) 与每一份 \(\zeta\)，有
\[
 \boxed{\quad
   I_\zeta^G(T)=I_{{\rm tor},\zeta}(T),\qquad
   I_{A,\zeta}(T)\ge I_{{\rm tor},\zeta}(T)+T\eta_G
                 \quad(A\text{ 为任一非共环面分支}).
 \quad}                                                            \tag{1614}
\]
这里的主项始终是**同一指定三轴标号**的真正共同环面极小值。没有把一条仅在其它共轭型分支可行的静止路用作单位分支上端。以下表列最弱统一下端和比较路，表内常数可按群统一取小。

| 群和分支 | 实现所给末标号的单位分支竞争路 | 严格差下端 |
|---|---|---|
| 所有 \(G\)，\(\zeta=1\) | 全单位静止表，见 [WINDING §1](WINDING.md) | \(c_GT/L\) |
| \(SU(n)/C,\ 1<\#C<n\)，不可提升 | [TYPEA](TYPEA.md) 与 [ATOM (1632)](ATOM.md)，整块改为真正对角路 | \(c_G T/[L(M/m+\log(L/m))]\) |
| \(SO(2l)\)，任一非共环面 | [ORTHOGONAL (1572)–(1573)](ORTHOGONAL.md)，静止实线配对，保留动态平面 | \(c_G T/L\) |
| 两种 \(\operatorname{Spin}(4r)/\langle\omega\rangle,\ r\ge2\)，不可提升 | [HALF](HALF.md)、[BLOCKS](BLOCKS.md) 的单平面静止路，或 [PAIRED (1590)](PAIRED.md) 的保留第三轴运动的真环面路 | \(c_G T/L\) |
| 半旋商群的可提升非共环面，及单连通 Spin 的向量核标号 | [ORTHOGONAL (1575)–(1577)](ORTHOGONAL.md)，单平面静止路 | \(c_G T/L\) |
| 单连通偶维 Spin 的全部其余标号 | [SPIN (1596)–(1601)](SPIN.md)，折角后的动态平面加四个静止平面 | \(c_G T/L\) |
| 单连通 \(E_6,E_7\) | [SIEVE](SIEVE.md)、[EXCEPTION (1608)](EXCEPTION.md)，同一个中心固定群元的三份幂次 | \(c_G VT/m^4\) |

经 [NEAR](NEAR.md) 与 [ATOM](ATOM.md) 的动态加强，所有群统一可取
\[
     B_G=0,\qquad I_{A,\zeta}(T)-I_{{\rm tor},\zeta}(T)\ge c_G T\max\{V/L^4,L^{-2}\}\qquad(A\text{ 非共环面}). \tag{1615}
\]
这里 \(M\) 为中间周期。正交与旋群各行的 \(c_G T/L\) 来自 (1552) 后的奇偶类计数，可用于 (1572) 的整类及其余相应各式。若只用 [CYCLES (1569)](CYCLES.md)，第二行已有只依群的有限幂，在短时及长时可取幂零。
表中每行均有 \(c_G T/[L(M/m+\log(L/m))]\) 下端。由 \(M/m+\log(L/m)\le 2L/m\) 得只依最大周期的统一界 \(c_G T/L^2\)。当三边同阶，最弱界为 \(c_G T/L\)。

## 2　为什么这张表穷尽所有情形

按 [ORBITS §2](../small-bridge79/ORBITS.md) 的中心表，选单连通覆盖。上层三圈的交换子 (1546) 若非平凡，则只要 \(\zeta\ne1\)，恰落在 \(A\) 型或两种 \(D\) 型商的情形，见 [WINDING](WINDING.md)。若交换子全平凡，则三圈在上层真交换。上层共环面会投影为下层共环面。上层非共环面的可能如下。

* 在 \(SU(n)\) 中任何交换三圈都可同时酉对角化。在紧辛群 \(Sp(l)\) 中，同样先按复酉表示同时分解，再用反线性四元数结构 \(J\) 将每份联合本征空间送到其共轭字符空间。非实字符选一侧酉基配上其 \(J\) 像，实字符空间内部因 \(J^2=-1\) 可逐个取正交对 \(v,Jv\)。所得辛标架把三圈同时送到标准极大环面。因此这些上层没有非共环面分支。
* 单连通 Spin 的所有非共环面情形由 (1575) 穷尽。正交商群及半旋商群已经在表内分别处理。\(D_l\) 奇秩中心为四阶循环群，唯一二阶商核是向量核。偶秩中心为 Klein 四群，对应三个可能的二阶商核。
* \(E_6,E_7\) 的非平凡中心阶为素数，带非平凡标号的全局形式只有单连通群本身。\(E_8,F_4,G_2\) 的中心平凡，只需单位标号。低秩同构按任一适用行。

每个比较中，若原路在某一分支只提供动角而不是单位分支的实际端边，最终都按 [SPEED (1479)、(1484)](../small-shape81/SPEED.md) 用共同环面实角构造原格竞争路。每个轴的实际动能带 \(V/L_i^2\) 权，一份共同共轭足以给末规变。所有伴随迹的比较在原格频率和内进行。

## 3　静态极小值与有限中心覆盖

取任一极大环面 \(\mathbb T\) 和格 \(\Lambda=\ker\exp_{\mathbb T}\)。每根中心缝选一份有界环面对数 \(c_i\)。\(F\subset\mathfrak t^3\) 是固定紧基本域。记
\[
 D_{{\rm tor},\zeta}^*=
     \min_{\substack{w\in W,\ \gamma\in\Lambda^3,\ x\in F\\
                        (1-w)x_i=c_i+\gamma_i\ (i=1,2,3)}}
                      {\cal D}\big((\exp x_i)_i\big).                \tag{1616}
\]
三坐标用**同一个** \(w\)。因 \(x,c\) 有界，\(\gamma\) 只有有限份候选，每份在闭仿射集上取紧极小值。集合非空可由 [SHORT (1521)](../small-shape81/SHORT.md) 的无固定向量 Weyl 元得到。这里没有要求每份闭仿射集是孤立点。它就是单位分支上满足扭转闭合的静态最低势。令 \(D_{A,\zeta}^*\) 对其它分支作相应定义，不支持扭转时为 \(+\infty\)。则
\[
 \begin{split}
   D_{A,\zeta}^*&\ge D_{{\rm tor},\zeta}^*+\eta_G
                   \qquad(A\text{ 非共环面}),\\
      I_\zeta^G(T)&=T D_{{\rm tor},\zeta}^*
                          \qquad(0<T\le c_G m^2/L).
 \end{split}                                                       \tag{1617}
\]
这是 (1614) 和 [SHORT (1527)](../small-shape81/SHORT.md) 两边在同一短时段的直接结果。本静态结论中的 \(B_G=0\) 也可仅靠 (1560) 的短时情形得到。

设 \(\pi:\widetilde G\to G\) 为任意有限中心覆盖，覆盖群紧连通，内积按局部等距配平。则对所有时长
\[
 \boxed{\quad
       I_\zeta^{G}(T)=
        \min_{\substack{\widetilde\zeta\in Z(\widetilde G)^3\\
                         \pi\widetilde\zeta=\zeta}}
                                  I_{\widetilde\zeta}^{\widetilde G}(T).
 \quad}                                                            \tag{1618}
\]
一向直接投影实际平坦路，保持动能、势及末端。反向用 (1614) 的单位分支最优路，取 (1479) 的实提升 \(x\)。选中末端的同一个 \(w\)，有 \(x_i(T)=w x_i(0)+c_i+\gamma_i\)。把 \(c_i+\gamma_i\) 在上层作指数，得到一份中心提升 \(\widetilde\zeta_i\)，因为中心元的所有提升均为中心元。两层 Weyl 作用相同，按上层 (1484) 实现该首末关系，动能和势不变。这给所需反向。有限覆盖上真实热迹的相对丢弃见 [TRACE](TRACE.md)。
