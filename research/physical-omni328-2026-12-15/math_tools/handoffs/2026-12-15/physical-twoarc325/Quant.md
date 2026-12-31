# 正二差上的平方插值与双缝定量估计

2026-12-31。沿 [Three](Three.md) 的同史、限序与同一层实表。以下写 \(U,S\ge1+\eta\)，\(\eta>0\) 固定，\(P=US\asymp T\)，\(\psi\) 为两根横轴的空间缝，\(\beta\) 为三根时间缝的列系数。\(P\) 在本页表示实际面积。所有角可随层变动。斜空间先限有理周期及相容有理角，周数均按真周期计。普通表中可通过连续性恢复实长和实周数。记
\[
 F^\psi(U,S;\beta)=e^{-aP}\big[Z^\psi(U,S;\beta)-h\big],
 \quad H(U,S)=F^0(U,S;0),\quad
 L=\min\{U\log S,S\log U\}.
\]
记 \(M^\psi(U,S)\) 为该斜空间按全部三个列平移群取的非平凡角色热权之和，已乘 \(e^{-aP}\)。这里 \(a=A(1),\ b=P_{\rm unit}(\infty,\infty,1,1),\ \Delta=a-b\)。未使用极限主项的收敛速度。

**结论。** 有常数 \(C,c>0\)，使得
\[
 |F^\psi(U,S;\beta)|+M^\psi(U,S)
       \le C e^{-c\Delta P}.                                      \tag{Q1}
\]
在 \(\Delta T\le\log^2 T\) 的层，另有
\[
 \begin{aligned}
 M^0(U,S)&\le C e^{-c U\log S},\\
 M^\psi(U,S)+|F^\psi(U,S;\beta)-H(U,S)|
        &\le C e^{-c L}.
 \end{aligned}                                                    \tag{Q2}
\]
特别地，对任意固定 \(A>0\)，可取**一个固定下端** \(D_A>1\)，只要 \(U,S\ge D_A\)，在两类层上一致有
\[
          F^\psi(U,S;\beta)=H(\sqrt P,\sqrt P)+O_A(T^{-A}).       \tag{Q3}
\]
小量与未显式写出的常数可依赖预定的紧段、\(\eta,m\)。不同 \(A\) 不能共用一个 \(D_A\)。若只要求 \(o(1)\) 的极限主项，沿用 Three (3)。

## 1　两类层的公用上端

\(Z^\psi(U,S;0)\) 用 \(S\) 作热时，成为普通空间 \((U,1,1)\) 上的横移。由 [#319 Nodes R3](../physical-coldgap319/Nodes.md) 对任意三坐标并集的版本，
\[
               |F^\psi(U,S;0)|\le C e^{-c\Delta P}.
\]
该式对 \(U\) 的固定小相对邻域仍成立。将 [Three (2)](Three.md) 用在 \(U\) 时，取 \(r=\lceil P\rceil\)。三读数中的 \(h\) 抵消。先取 \(c\) 小到 \(a-c\Delta\ge a_*/2\)。在 \(\nu_i\ge a_* S/8\) 的根上用三读数的正二差直接付，因 \((e^{U\nu_i/(2r)}-1)^2\) 有固定正下端。在其余非平凡根上先以 \((1-\delta)U\) 为热时用 (2)，\(\delta>0\) 固定且足够小，再升至 \(U\)。因多出 \(e^{-\delta a_*P/4}\) 可付 \(O(P^4)\) 因子，得到 \(M^\psi\) 的界。插入任意时间缝的变化至多 \(2M^\psi\)。这证明 (Q1)。

下文先限于 \(\Delta T\le\log^2 T\)，于是 \(b\to a_*>0\)。取 \(u=1+\eta/8\)，写 \(B(x)=A(x)-bx\)。由 [#319 Audit D2](../physical-coldgap319/Audit.md)，
\[
        B(u)\le\Delta^{1+\kappa},\qquad
        T B(u)=o(1)
\]
其中 \(\kappa>0\) 固定。若 \(\Delta=0\) 用 P3。故 D1 的 \(S B(u)=O(1)\) 对全部长度 \(S\le C T\) 成立。按 D1 及 POWER，在 \(S\ge S_0\) 上有
\[
 w_{K+1}(S)\ge c_0\log S,\qquad
 w_i(S)\ge c_0\log S/(K+1)^2\quad(\mathbf k_i\ne0).               \tag{Q4}
\]
\(K\) 是固定整数，\(w_i=A(S)-\mu_i(S)\)。在 \(1+\eta\le S\le S_0\) 上同样可令 \(K\) 更大、\(c_0\) 更小。确实首指数至少为 \(bS\)，由 A277.2 在正紧盒作时长二差，所有大于 \(a_*/4\) 的指数份数有统一上界，非平凡角色则按 POWER 再取该上界加一份不同的幂。已取的 \(K\) 允许大于先前常数。

置
\[
             \delta_i=aP-U\mu_i(S)
             =Uw_i(S)+U(\Delta S-B(S))\ge Uw_i(S).
\]
最后一步用 \(B(S)\le\Delta/S\)。对全部非平凡角色从稍短的热时 \((1-\delta)U\) 的 (Q1) 出发，逐项扣除 \(e^{-\delta\delta_i}\)，即得 (Q2) 首行。在普通表中前 \(K\) 份以外也有定量间隔，但不能将全体零角色的热权乘回上端，后文始终先消去平台。

## 2　无节点间距的计数

取有理 \(s_0<s_1<1\)，均充分靠近一，使 \(s_0U\ge1+\eta/2\)。取 \(d=1/(2\lceil P\rceil)\)，记 \(w(z)=(e^{d(aP-z)}-1)^2\)。在 \(s_0\le s\le1\) 及 \(s+d,s+2d\) 上，无时间缝读数换轴，仅有普通空间 \(sU\) 的真横向标记改变。由 (Q2) 首行，
\[
 |F^\psi(sU,S;0)-H(sU,S)|\le C e^{-c S\log U}\le C e^{-cL}.         \tag{Q5}
\]
对 \(\psi\) 的谱记 \(\delta_i^\psi=aP-U\nu_i\)。三读数按 [Torsion (T4)](Torsion.md) 相减，得到
\[
 Q_\psi(s)=\sum_i w(\delta_i^\psi)e^{-s\delta_i^\psi},
 \qquad 0\le Q_\psi(s)\le C,\qquad
           |Q_\psi(s)-Q_0(s)|\le C e^{-cL}.                         \tag{Q6}
\]
这里 \(F^\psi(sU,S;0)\) 内指数减法为 \(asP\)，二差的两个补因子 \(e^{adP},e^{2adP}\) 一致有界。由 \(Q_\psi(1)\) 得 \(\delta_i^\psi\ge-C\)。普通表由 (Q4) 得 \(\delta_{K+1}\ge c_2 L\)。故对 \(s\in[s_1,1]\)，\(Q_0(s)\) 在前 \(K\) 份以外的尾至多 \(C e^{-c_2(s_1-s_0)L}\)。

**计数引理。** 对某个一致的 \(\epsilon_1>0\)，\(\delta_i^\psi\le\epsilon_1 L\) 的根计重至多 \(K\) 份。以下取 \(L\) 充分大。若有 \(K+1\) 份，选定它们。另取普通谱前 \(K\) 中的 \(\delta_i\le \epsilon_2 L\) 各份，\(\epsilon_2\) 固定充分小，\(\epsilon_1\) 还要更小。若径直做平方插值，须防普通表遗漏的中间项被插值系数放大。为此在有限个普通根之间**先开相对空隙**。

取 \(R>1\) 大，\(c_3\in(0,c_2)\) 小。在 \(K+1\) 个区间
\[
        [\alpha,R\alpha),\qquad
        \alpha=c_3 R^{-i},\quad 1\le i\le K+1
\]
中有一段不含任何普通 \(\delta_i/L\)。取这一段，令
\(\epsilon_1=c_3 R^{-(K+1)}/2\)，用 \(\epsilon_2=\alpha\)。只保留普通表中 \(\delta_i<\alpha L\) 的根，其余贡献从 \(s_0\) 起至 \(s_1\) 后为 \(O(e^{-(s_1-s_0)R\alpha L})\)。这些选择在误差界中只有有限种可能。

在两组保留节点 \(z=e^{-\delta/L}\) 的并上合并完全相同的点，**重数仍在热和中保留**。多项式 \(p\) 在这至多 \(2K+1\) 个不同点插值
\[
        g(z)=\frac{z^{-s_1L/2}}{\exp(d(aP+L\log z))-1}.
\]
取次数至多 \(2K\)。因 \(L/P\le \log(\max(U,S))/\max(U,S)\to0\)，在节点凸包 \([e^{-\alpha},e^{C/L}]\) 分母有固定正下端。到 \(2K\) 阶的各导数有界于
\(C(1+L)^{2K}\exp(s_1\alpha L/2)\)。Newton 差商公式给幂基系数绝对和
\[
             \|p^2\|_1\le C(1+L)^{4K} e^{s_1\alpha L} .
\]
不除以任何最小间距。取 \(s=s_1+j/L,\ 0\le j\le4K\)，按 \(p^2\) 系数合并 (Q6)。联合读数可用实热时。若仅在有理点工作，用连续性，或将 \(L\) 改为上整。对任一保留节点，\(e^{-s_1\delta}w(\delta)p(e^{-\delta/L})^2=1\)。斜表其他项全非负。因此
\[
 K+1\le K+C(1+L)^{4K}e^{s_1\alpha L}
         \left(e^{-cL}+e^{-(s_1-s_0)R\alpha L}\right).
\]
先取 \((s_1-s_0)R>2\)，再取 \(c_3<c/2\)，即矛盾。这一证明在普通根聚成一点、两表错开趋于同一点时也有效。

若某非平凡角色有 \(\delta_i^\psi\le\epsilon_1 L/(2(K+1)^2)\)，相对首根的能差乘 \(U\) 至多为 \(\delta_i^\psi+C\)。由 (Q6) 与 POWER 给出的 \(K+1\) 个相异正幂各有一根处于 \(\delta^\psi\le\epsilon_1 L\)。这里可直接用 \(\delta_1^\psi+j^2(\delta_i^\psi-\delta_1^\psi)\le j^2\delta_i^\psi+(j^2-1)C\)。与计数引理矛盾。由 (Q1) 在 \(s_0U\) 的一致上端回到 \(U\)，全体非平凡角色热权至多 \(C e^{-c'L}\)。结合 (Q5) 得 (Q2) 第二行。没有把 \(e^{-aP}h\) 当成有界量。

## 3　把固定精度从整数倍周长送到同一实际面积

对 \(\Delta T>\log^2 T\)，(Q1) 对左右两边已经足够。以下用 (Q2)。只要短边至少为某个可随 \(A\) 增大的固定常数，
\[
             L=\min(U,S)\log\max(U,S)
                        \ge \tfrac13\min(U,S)\log T
\]
在充分晚层成立。因此两缝可在所要求的幂精度内去掉。这里固定取 \(\eta=1/2\)，不让 (Q2) 的常数随 \(A\) 改动。

先比较无缝普通矩形。对任一整数 \(j\ge2\)，将第一轴的时间缝取为第二轴的 \(1/j\)，沿第二轴重读。整换基与 [Torsion (T6)](Torsion.md) 相同。去缝得
\[
 H(U,S)=H(jU,S/j)+O(T^{-B})
\]
只须四个长度均不小于 \(D_B\)，一切 \(j\) 使用同一个上端。\(B>0\) 可任意预设。交换两轴用此式可把任一形状一次送到
\(U_0/\sqrt P\in[1/2,2]\)，例如让短边乘以 \(\lfloor\sqrt P/\min(U,S)\rfloor\)。

还需把这个紧比段的所有点互相比。先证明对
\(u=U/\sqrt P,\ w=S/\sqrt P\) 在 \([1/4,4]\) 的二变量函数
\[
                 f(u,w)=e^{-aPuw}[Z(u\sqrt P,w\sqrt P)-h]
\]
有任一固定阶的偏导至多 \(C_j P^2\)。在稍宽实段上由 (Q1) 有界。固定实 \(w\)，在复 \(u\) 的固定小盘，记 \(g=e^{aPuw}f\)。以实部为起点，长 \(1/P\) 的实割线与二差分别给
\[
 |g'(\Re u)|\le CP e^{aP w\Re u},\qquad
 |g''(u)|\le g''(\Re u)\le CP^2 e^{aP w\Re u}.
\]
第一项用凸性，第二项对正热和逐根应用 \(2(\cosh t-1)\ge t^2\)，平台已消掉。沿竖线积分两次给 \(|f|\le CP^2\)，另一轴相同。缩小实段作双 Chebyshev 展开，系数由两种次序分别积分给 \(CP^2\rho^{-\max(i,j)}\) 的界，某 \(\rho>1\) 与层无关。故在固定较小联合盘有相同幂上端，偏导断言成立。特别沿 \(w=1/u\) 移动的任意固定阶导数有这个界。

取 \(q=\lfloor P^{1/8}\rfloor\)，\(u_0=U_0/\sqrt P\)。先把第一边除 \(q\)，再分别乘以
\(p_i=\lceil q/u_0\rceil+i,\ 0\le i<J\)。每次操作四个长度仍满足所需下端。由前述整数比较，所有这些 \(u_i'=p_i u_0/q\) 的读数均为
\(f(u_0,1/u_0)+O_J(T^{-B})\)。在一处用相邻 \(J\) 个节点插值到 \(u=1\)，Lagrange 基的绝对和有依赖 \(J\) 的固定上端，余项为
\(O_J(P^2 q^{-J})\)。取 \(B>A,\ J>8(A+2)\) 后得到 (Q3)。这些都是同一物理层上的有限菜单，未对不同面积的极限主项要求任何收敛速度。

## 4　后果与范围

固定任意 \(v\) 有界，设 \(x=1+v/T,\ Y\asymp T\)，在 \(Y\) 轴插入最简 \(p/q\) 周及任意两根横角。在 \(D_A'\le q\le Y/D_A'\) 上，(T6) 双横版将两长变成 \(Y/q,qx\)。故有
\[
 \boxed{\quad e^{-aY}\Big[\sum_i e^{x\mu_i(Y)}
             e(p k_i/q+\omega\cdot\boldsymbol\ell_i)-h\Big]
     = C_{Y,x}+O_A(T^{-A}),\qquad
 C_{Y,x}=e^{a(x-1)Y}H(\sqrt{xY},\sqrt{xY}).\quad}                 \tag{Q7}
\]
可取 \(D_A'=2D_A\)。任意分母、分子及横角共用**同一实际数**。无缝正方形的换轴主项给
\(C_{Y,x}=e^{v\tau a_*}E(\tau)+o(1)\)。末次替换可能只有 \(o(1)\)，不得将它塞回 (Q7) 的幂误差。向实长和实角延伸用 Three 第 4 节的绝对可和与固定周数逼近，长度下端预留余量。

(Q7) 不含所有 \(q=2\) 的读数，也不覆盖任意实 \(\theta\)。在有额外条件时，更强的结论须区分实际零行与相消。没有得到全零近零根的总数上端。
