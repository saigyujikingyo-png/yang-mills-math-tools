# 六面恒等式改进单片读数的时间

2026-12-17。DK91–96。续 [DK68–79](SLICE.md) 及 [DK80–90](HARD.md)。直接比较原面与原力，保留共面搬运和立方体恒等式。以下两项可以各自替换原构造中的盒宽。

* 在 DK67 的全空间平移版本，可取 \(r=\lfloor\beta^{1/8}\rfloor\)，上端改为 \(C\beta^{-1/8}\)。
* 在 DK80–90 的全部硬号结论，可取 \(r=\lfloor\beta^{1/10}\rfloor\)，误差和窗口公式不变。特别取 \(q=\lceil\log_2 M\rceil,\ M^2 q=o(\beta^{1/10})\) 时，\(m=o(\beta^{1/10}/q^3)\) 给 \(1-\Gamma_m^*=o(1)\)。

仍在 DK53 的真实好壳上。空间片位、真双份核、同史限序、两组号与半周期平移的差别都不变。

## 1　树架中的真实力和真实旋度

沿用 DK74 的扩大盒及树架，以 \(a(x)=r+|x|_1\) 计从原根出发的距离上端。把所有轴向面读入
\[
    B_{ij}(x)=\sqrt\beta\,O_x\operatorname{Im}P_{ij}(x),\quad i<j,
    \qquad g_e^{\rm tr}=O_{x(e)}g_e .
\]
下文 \(d,d^*\) 仍是**无色格差分**，对各色分别做。对任意有关边 \(e\) 和三维单胞 \(c\)，有
\[
 \|g_e^{\rm tr}-(d^*B)_e\|_{2,E}\le C a(x(e))/\sqrt\beta,\qquad
 \|(d B)_c\|_{2,E}\le C a(x(c))/\sqrt\beta .
 \tag{DK91}
\]
第一式在给定场把树规固定。面价沿一根正边的右架导数是带有向关联号的该面虚部，按前缀搬运到该边起点。逆向经过该边时多一个负号，前缀改为经过该边之后的积。任一前缀最多四步。每根树规后的边到单位元的弦距四范至多 \(Ca(x)/\sqrt\beta\)，而 \(\|B_{ij}\|_{4,E}\le C\)。故把搬运换为恒等的误差二范至多上述量。六项相加即证。

核对第二式。写 \(U_i=U_i^{\rm tr}(x)\)，\(P_{ij}\) 为树规后的面，\(P_{ij}^k\) 为其在 \(x+\hat k\) 的平移。对 \(i<j<k\) 恰有
\[
 P_{ij}(U_j P_{ik}^j U_j^{-1}) P_{jk}
       =(U_iP_{jk}^iU_i^{-1})P_{ik}(U_kP_{ij}^kU_k^{-1}).
 \tag{DK92}
\]
左侧沿 \(ijk\to jik\to jki\to kji\) 依次比较三步路径积，右侧沿 \(ijk\to ikj\to kij\to kji\)。两边都等于首条路径积乘末条路径积的逆。取虚部乘 \(\sqrt\beta\)，把三个面之积换为三个虚部之和，误差二范至多 \(C/\sqrt\beta\)，因每个二次余项含至少两个面距，四范各至多 \(C/\sqrt\beta\)。再按上一段舍去有向搬运，余差正是
\[
 B_{jk}(x+\hat i)-B_{jk}(x)
 -B_{ik}(x+\hat j)+B_{ik}(x)
 +B_{ij}(x+\hat k)-B_{ij}(x) .
\]
这证 DK91。若只把边先线性展开如 DK75，误差里会出现两次 \(a(x)\)。

## 2　确定的三形式

令 \(A_0=\tfrac1{16}\sum_{n=0}^{T_0-1}P_0^n,\ T_0=r^3\)，\(W=A_0 d^* b\) 沿用原值。另取 \(C_3=A_0 d b\)。所有格型均有 \(dd^*+d^*d=\Delta\)，这是前差及负后差对易、外乘和收缩的反对易关系。故
\[
 \boxed{\quad b=dW+d^*C_3+P_0^{T_0}b,\qquad
    \sum_x a(x)|C_3(x)|\le Cr^4,\qquad \|P_0^{T_0}b\|_1\le Cr^{-2} .\quad}
 \tag{DK93}
\]
因为 \(b=(r^2\Delta_2^{\rm lat})^4 b_0\)，\(\|b_0\|_1+\|b\|_1\le Cr^2\)，直接用 DK74 的八段卷积即得尾项。对 \(d b\) 再把一阶差放入第九段，给
\[
    \sum_x a(x)|(P_0^n d b)(x)|
       \le C r^2(r+\sqrt n)(1+n)^{-1/2}
                 \min(1,r^8/(1+n)^4).
\]
在 \(n\le r^2\) 和 \(n>r^2\) 分段求和各至多 \(Cr^4\)。路径及热核均在不绕圈的局部提升内，格外微分加的有限层余量始终保留。

## 3　两种读数及与原硬号的关系

用 \(G=\langle b,B\rangle,\ \widetilde F=\langle W,g^{\rm tr}\rangle\)，从 DK93 得
\[
 \begin{aligned}
 G-\widetilde F
    &=\langle W,d^*B-g^{\rm tr}\rangle
          +\langle C_3,dB\rangle+\langle P_0^{T_0} b,B\rangle,\\
 \|G-\widetilde F\|_{2,E}
       &\le C(r^4/\sqrt\beta+r^{-2}) .
 \end{aligned}\tag{DK94}
\]
首项用 DK74 的一次加权，后两项用 DK91、93。没有把 \(B\) 当成严格闭的 Abel 面场。DK75 之后控制 \(\widetilde V_a\widetilde F_a\) 的误差是 \(Cr^4/\sqrt\beta\)，所以 \(r\le\beta^{1/8}\) 仍有 DK73。其余 DK69–70、77 只需 \(r\le\beta^{1/6}\)。代入 DK78 得空间平移读数
\[
     \|z\|_E^2\ge c,\qquad
     \langle z,(1-T)z\rangle_E+\langle h,H_0 h\rangle_\rho
                                      \le C\beta^{-1/8}. \tag{DK95}
\]
而 \(r\le\beta^{1/10}\) 时 DK94 至多 \(C/r\)，DK82 的第二个误差也在该阶以内。DK83–90 可逐行原用。这证明了开头的两项改进。

最后，在普通 S1 无界支上用同一预定 \(M=X+O(1)\)，先在每个物理前缀加细，使 \(M^2 q=o(r)\)。令 \(A'\) 为原 \(A\) 的半周期平移。写 \({\bf A}=(A(U),A(U')),\ {\bf A}^*=(A^*(U),A^*(U'))\)，\(u_M\) 为离散均匀律。DK89 中的附加片可取两份的 \(\mathcal S'\)，所以
\[
 \boxed{\ \int
 \|{\rm Law}_E({\bf A}^*,{\bf A})-
          u_M^{\otimes 2}\otimes{\rm Law}_E({\bf A})\|_{\rm TV}\,dP_E
       \le C(q/r+1/X).\ }\tag{DK96}
\]
确实先用 \({\bf A}'\) 取代 \({\bf A}\)，依 DK85 逐盒提出，坏壳付概率。两侧换回 \({\bf A}\) 时，按副本并集及 [FO1](../physical-fisher159/README.md) 的半周期吻合各付 \(O(1/X)\)。所以这些另造的慢硬号在同壳平均意义下几乎不携带原号信息。未用相同的号数或共同谱窗维数把两个慢子空间认成同一个。
