# 第 122 轮独核　固定时间余项的平方根指数、符号和整数端点

沿用 [Z1–Z5、Z22–Z27](../physical-zero116/README.md)、[ZE5–ZE21](../physical-zedge116/README.md) 和 [CB1–CB7、CB20–CB31](../physical-checkboost117/README.md)。固定同一原群、Wilson 历史、全 Gauss 正转移谱、共同四体积减法、各联合平移和相容实表。先完成每个固定物理前缀的原格加细及扩盒，再在全尾 \(X_nJ_n=O(1)\) 下取每个固定移位 \(b_{n_j+d}\to0\) 的带标记剩余聚点 \(G\)。按 Z3 扣去全零标记体积根。固定 \(G,Y,Z\)，假定长轴测度 \(\omega\ne0\)，于是 \(0<\gamma\le g=\inf\sqrt{\operatorname{supp}\omega}<\infty\)。下文只在这张表上变化时间、实长度和标记。没有把移动分母、时间或谱窗与原格同时放开。

## 1　结论

先将两根旁观角设为零，保留纵整数。记 \(p=2\pi m/L\)，按 ZE6 置
\[
 R_m(t,L)=K_m(t;L)-L F_m(t,p)-Q_m(t,p).
\]
这就是先合并旁观整数的 CB22 余项。取充分大的任一**固定**实时间 \(t\)。

**余项的尺度和变号。** 给定正整数 \(D\) 和 \(0<\varepsilon<1\)，存在 \(c,C>0\)。对每个充分大的 \(X\)，在 \([X,2X]\) 删去 Lebesgue 长度至多 \(\varepsilon X\) 的集合后，其余每个 \(L\) 都有
\[
 \begin{gathered}
 0\le m_0<\dots<m_N\le C L^{3/2},\qquad N\ge c\sqrt L/\log L,\\
 m_i\in q_X\mathbb Z,\qquad D\mid q_X,\qquad q_X\asymp\sqrt X,\\
 R_{m_i}(t,L)R_{m_{i+1}}(t,L)<0,\qquad
 e^{-C\sqrt L}\le |R_{m_i}(t,L)|\le C e^{-c\sqrt L}.
 \end{gathered}                                                     \tag{PQ1}
\]
整段 \([X,2X]\) 共用同一个 \(q_X\)。每个 \(m_i\) 处还可选一个 \(|h_i|\le C\sqrt L\) 的联合行达到同一指数阶和符号。常数可以依赖以上固定数据。尤其对任意 \(A(X)\to\infty\)，满足
\(\sup_{m\in D\mathbb Z}|R_m(t,L)|\le e^{-A(X)\sqrt X}\)
的长度在 \([X,2X]\) 中所占比例趋零。只要求一个固定 \(t\) 就能否定这种候选。没有声称某个固定整数本身要达到下端。§§2–4 的下端使用真实换轴等式和每份离散根至少一份的计数。§6 给出同时通过两行 CB22、实形变 T1 和整数重数、却违反 PQ1 的离散族。

**固定三整数的端点。** 令 \(b=b_{m,h}<\infty,\ v_i=\sqrt{E_i^2-p^2}\)，假定 CB2 中低于 \(b\) 的离散簇仅有限个，按 CB5 去掉它们。记剩余的第一根为 \(v_*(L)\)。则
\[
 |v_*(L)-b|\le C(\log L/L)^2.                                      \tag{PQ2}
\]
若另有 \(\Omega_{h,m}([b^2,b^2+u])\le C\sqrt u\) 于充分小的 \(u>0\)，则
\[
 \begin{aligned}
 |v_*(L)-b|&\le C(\log\log L/L)^2,\\
 \#\{i\text{ 剩余}:v_i\le b+u\}&\le C(L\sqrt u+\log L)\qquad(0<u\ll1),\\
 e^{bt}\Big|T_{m,h}(t)-\sum_{\eta<b}N_{m,h}(\eta)e^{-t\eta}\Big|
             &\le C\log(2+t)\qquad(t\to\infty).
 \end{aligned}                                                    \tag{PQ3}
\]
计数保留整数重数。因而在平方根上端成立的行，不能有超过对数量级的重数堆在 \(O(L^{-2})\) 窗内。若底部累积量与 \(u^\alpha\) 同阶、\(0\le\alpha<1/2\)，则某个固定 \(C\) 的对称窗 \(|v_i-b|\le C/L^2\) 内有 \(\asymp L^{1-2\alpha}\) 份根。这包括底部有原子的情形。§5 直接用逐行 CB26，不用 PQ1。以上没有排除 \(\gamma=g\)。§7 的 PQ36 给出临界密度下进一步压至常数重数的等价判据，只需检查一列平方时刻的单侧修正或一列离散长度的单窗计数。

**增长动量。** 在同样的有限低簇条件下，§8–§9 保持纵整数不变比较两个长度。对固定 \(h\) 和所选的共同约数类型，令 \(P=1+|2\pi m/L|\)。PQ46 把 CB31 在 \(P\log L\le\kappa L\) 上的误差收紧到
\[
                |v_*(L,m)-b_{m,h}|\le C (P\log L/L)^2 .
\]
这里 \(m\) 可随 \(L\) 改变。对 \(h=0\) 可同时取全部 \(m\)。

## 2　整组分母的精确交换

按 ZE21 的实角式，记 \(A=tL\)，\(\mathcal D(t,L;\alpha)\) 为
\[
 G^\alpha(t;L)-R_G(AYZ)-c_G-B A^2-\ell A
 -\sum_{(d,b)}^*
 \left[\frac{A^2}{r_{d,b}^2}D_2(r_{d,b})
            +\frac A{r_{d,b}}q(r_{d,b})\right],
 \qquad r_{d,b}^2=d^2t^2+L^2(d\alpha-b)^2 .                        \tag{PQ4}
\]
星号计每个无向原始周期一次，**包括**原空间列 \((0,1)\)。它恰消去原切口的 \(t^2D_2(L)+tq(L)\)。因此
\(\mathcal D(t,L;\alpha)=\sum_m e(m\alpha)R_m(t,L)\)，其中 \(e(z)=e^{2\pi iz}\)。这是 ZE6 展平的等式，先在旁观零角工作，无须逐个求和 \(q_c\) 的角系数。纵反射使 \(R_m=R_{-m}\) 为实数。

以下取 \(t,L\) 至少为固定常数 \(t_*>2r_1+2\)，其中 \(r_1\) 来自 CB20。由 Z22、ZE6、CB20，有
\[
 |R_m(t,L)|\le C_t(1+L)^2e^{-c_t|m|/L}.
                                                                    \tag{PQ5}
\]
具体地 \(K_m\) 留半时间并用 \(E_i\ge |p|\)。在 \(F_m\) 用 \(|c_j(m)|\le j\)、\(\rho_{j\sqrt a}(p)\ge(|p|+j\sqrt a)/\sqrt2\) 和正热可积性。对 \(Q_m\) 把 ZE6 的 \(y\) 线移到 \(y-i\,\operatorname{sgn}(p)t/2\)，新径实部至少 \(\sqrt{3t^2/4+y^2}\)。CB20 对 \(q_m\) 仍给共同的多项式乘衰减上端，故
\[
 |Q_m(s,p)|+|F_m(s,p)|\le C(1+s)^C e^{-c s(1+|p|)}
                 \quad(s\ge t_*).                                 \tag{PQ6}
\]
这里 \(p\) 可任取实数。以上也给 PQ4 Fourier 级数绝对收敛。固定 \(t\) 后 ZE7 另给 \( |R_m(t,L)|\le C e^{-c\sqrt L}\)，只在这个上端中用到固定时间的原误差。

实际上这里的旁观合并可以逐项核清。CB20 之前的实轴恒等式以 \(X\) 为临时纵长。对其作 \(h\ne0\) 的角投影，两项与角无关的修正消去，留下
\[
 q_h^{\,\wedge}(r)=\frac1X\sum_m K_{m,h}(r;X)-X D_h^{\,\wedge}(r)
                 +O\big(X^{-1}(1+r)^C e^{-cX}\big).
\]
K42 的 \(E_i\ge P_h\) 与 Z22 使首项至多 \(CX e^{-c r(1+P_h)}\)。CB1 的反演给 \(\omega_h=\sum_{j\mid h}j^{-4}S_j\pi_{h/j}\)，故其支撑满足 \(\sqrt a\ge\max(g,P_h)\)。CB17 的正核留半时间，第二项有同一上端。取 \(X=r(1+P_h)\)（必要时乘固定大数），并用 CB20 补零行，得
\[
          |q_h^{\,\wedge}(r)|\le C e^{-c r(1+P_h)}
                       \qquad (r\ge t_*).
\]
代入 CB21，用 \(dP_{h/d}=P_h\)，同一上端适用于 \(q_{m,h}\)，因而在实 \(y\) 线上给 \(Q_{m,h}(t,p)\) 以 \(C e^{-ct(1+P_h)}\) 的上端。另由 CB20 对实角一致，PQ6 的移线也对联合标记一致。两界取几何平均。实际热和用 \(E_i\ge\max(|p|,P_h)\)，模型项用 CB1 的支撑及 \(\Omega_{h,m}\le\sum_d d^{-3}S_d\omega\)，遂得
\[
 \left|\mathcal R_{m,h}(t;L)\right|
     \le C_t(1+L)^2 e^{-c_t(P_h+|m|/L)},\qquad
                   R_m(t,L)=\sum_h\mathcal R_{m,h}(t;L).
\]
最后的等式可在 CB21 的三项中分别绝对求和。对 \(Q\) 项用上述实径界逐角反演。故在 PQ1 的每个 \(m_i\) 处，还能选到 \(|h_i|\le C\sqrt L\) 的联合余项，符号与 \(R_{m_i}\) 相同且模至少 \(e^{-C'\sqrt L}\)。确实窗外总尾取足够大的 \(C\) 即可小于 PQ1 下端的一半，窗内只需分给 \(O(L)\) 个标记。允许 \(h_i\) 逐个变化。

对正整数 \(n\)，记 \(u_n(m)=c_n(m)/\varphi(n)\)，\(\operatorname{rad}(n)=\prod_{\ell\mid n,\ \ell\text{ 素}}\ell\)。定义
\[
 \mathcal A_n(t,L)=\frac1{\varphi(n)}
       \sum_{a\bmod n}^{*}\mathcal D(t,L;a/n)
       =\sum_m u_n(m) R_m(t,L).
\]
\(u_n(0)=1,\ |u_n|\le1\)，且只有 \(n/\operatorname{rad}(n)\mid m\) 才可能非零。此点由 \(c_n(m)=\sum_{j\mid(n,m)}j\mu(n/j)\) 立得。最简缝 \(a/n\) 经 ZE5 换轴得空间 \(nt\)、时间 \(L/n\)、余缝 \(a^{-1}/n\)（允许整体反射）。面积项不变，原始列由整换基置换。因此
\[
                  \mathcal A_n(t,ns)=\mathcal A_n(s,nt)
                              \qquad(s,t\ge t_*).                   \tag{PQ7}
\]
例如对 \(n=2^k,\ k\ge1\)，左侧就是 \(\sum_j(-1)^j R_{jn/2}(t,ns)\)。用单个纵整数代替整组权值，通常没有 PQ7。

还需要一项局部上端。对任意 \(1\le q\le\sqrt L\)、\(a\bmod q\) 和 \(|\theta|\le1/L\) 一致有
\[
            |\mathcal D(t,L;a/q+\theta)|\le C L^C e^{-cL/q}.       \tag{PQ8}
\]
确实先约分到分母 \(d\le q\)，ZE5 的空间长 \(r=d\sqrt{t^2+L^2\theta^2}\) 在 \([t,q\sqrt{1+t^2}]\)，新时间 \(U=tL/r\gtrsim L/q\)。用这个空间列的 PQ4，相应列已与原切口消去。Z22 以 \(Cr^2e^{-cU}\) 控制新热和。其余每条原始列和它张成的面积至少 \(tL\)，长至少 \(U\)。原格距至少 \(\min(t,L)\)，故按 Z23、CB20 求和只需多项式前因子。特别
\[
 \left|\sum_{m\in q\mathbb Z}e(m\theta)R_m(t,L)\right|
       \le C L^C e^{-cL/q}\qquad(|\theta|\le1/L),                 \tag{PQ9}
\]
因为左侧取绝对值前为 PQ8 各角的平均。

## 3　换轴后只需消掉线性多个点

取 \(d=(2D)^k\)。先固定有限多个不同正整数 \(j\)，以后才放 \(k\to\infty\)。取其中 \(i<j\)，定义
\[
 W_{ij,d}(s)=\mathcal A_{id}(t,ids)-\mathcal A_{jd}(t,jds)
            =\mathcal A_{id}(s,idt)-\mathcal A_{jd}(s,jdt).
\]
下标 \(i,j\) 表示倍数。令 \(\mu_0\) 是 Z27 的正测度，
\[
        F_0(s,0)=\int e^{-sE}\,d\mu_0(E),\qquad
 \mu_0([0,E])=4\pi E
       \sum_{\ell\ge1}\frac{\varphi(\ell)}{\ell^4}
                           \omega([0,E^2/\ell^2]).
\]
存在固定的 \(\delta>0\)，使 \(s\ge t_*\) 时
\[
 \boxed{\quad
 W_{ij,d}(s)=(j-i)dt F_0(s,0)
       +\sum_{\ell=1}^{N_d}z_{\ell,d}e^{-sE_{\ell,d}}
       +O\big((1+d+s)^C e^{-(g+3\delta)s}\big),
 \qquad N_d\le C_0d .
 \quad}                                                           \tag{PQ10}
\]
这里 \(E_{\ell,d}\ge0\)，系数为实数，允许重根和异号。所有根与系数都不随 \(s\) 变。常数对选定的有限个倍数一致。

证明如下。在 \(\mathcal A_{jd}(s,jdt)\) 中有 \(m=l jd/B_j,\ p=2\pi l/(B_jt)\)，其中 \(B_j=\operatorname{rad}(2Dj)\) 固定，\(l\in\mathbb Z\)。两端纵零的 \(Q_0(s,0)\) **完全消去**，留下所写的 \(F_0\)。全部非零动量有共同正下端 \(p_*\)。取 \(0<b_0<g\) 避开 ZE1 的支撑，足够接近 \(g\)，再取 \(\delta>0\) 使 \(\rho_{b_0}(p_*)>g+4\delta\)。

* 充分大的 \(|p|\) 部分，\(F_m,Q_m\) 用 PQ6 求和，实际根用 \(K_m(s;jdt)\le C(jdt)^2 e^{-s|p|/2}\)（Z22），全可计入误差。留下的每个倍数只有固定多个 \(l\)。
* 非零的剩余 \(l\) 上，由 ZE6、ZE26，\(F_m\) 从 \(\rho_g(p)\) 才开始。ZE19 把 \(Q_m\) 写成质量 \(<b_0\) 的有限指数和与 \(O((1+s)^C e^{-s\rho_{b_0}(p)})\)。候选个数对 \(m\) 一致，因 ZE1 的 \(N_m\le N_0\)。全程允许 \(\gamma<g\)。
* 每个留下的 \(l\)（含零），ZE7 在时间 \(t_*\)、空间 \(jdt\) 和 PQ6 给 \(K_m(t_*;jdt)=O(d)\)。实际根在 \(E\le g+3\delta\) 的每份贡献至少 \(e^{-t_*(g+3\delta)}\)，因此仅有 \(O(d)\) 份。其余用同一热权付尾。这一步若把整数谱放宽为任意正的小权重测度，就不再有不同点数上端。

**固定分母的读数。** 对同一个固定 \(n\) 及 \(t<u\)，也可直接比较 \(\mathcal A_n(t,ns),\mathcal A_n(u,ns)\)。按同一证明，实际低根是固定的有限集，缩小 \(\delta\) 可把 \(>g\) 的离散根都留给尾。ZE1 的整数性和 Ramanujan 权给出
\[
 \mathcal A_n(t,ns)-\mathcal A_n(u,ns)=
   \sum_{\eta\le g} a_\eta e^{-\eta s}+n(u-t)F_0(s,0)
     +O(e^{-(g+\delta)s}),\qquad
           \varphi(n)a_\eta\in\mathbb Z .                          \tag{PQ11}
\]
这里仍只比较 \(s\to\infty\)。Z41 给
\(F_0(s,0)-\mu_0(\{g\})e^{-gs}\ge c e^{-gs}/\sqrt s\)，而该差为 \(o(e^{-gs})\)。两时间余项差的绝对值乘 \(\sqrt s\,e^{gs}\) 后下极限至少 \(c n(u-t)\)。两者若均为 \(o(e^{-gs})\)，还须 \(\varphi(n)n(u-t)\mu_0(\{g\})\in\mathbb Z\)。因 \(u-t\) 可连续变化，有原子就不可能在一段时间上全都如此。下面处理 \(n\) 增长时，不能在 PQ11 中直接令 \(\delta\) 一致。

**可动分母的下端。** 对 PQ10 的所有点作一份多项式
\[
 P_d(x)=\prod_{\ell=1}^{N_d}(x-e^{-E_{\ell,d}})^2
        =\sum_{\nu=0}^{2N_d}p_\nu x^\nu,\qquad
       \sum|p_\nu|\le 4^{N_d}.
\]
在 \(I=[g+\delta,g+2\delta]\)，\(d\mu_0(E)\ge c_I\,dE\)，因 Z27 中的连续段至少给 \(4\pi\omega([0,(g+\delta)^2])\,dE\)。在该固定段取均匀平均，\(\log|e^{-E}-a|\) 的平均有与 \(a\in[0,1]\) 无关的有限下端，换元后只需 \(\int_0^1|\log x|\,dx<\infty\)。Jensen 不等式遂给
\[
        \int_I P_d(e^{-E})\,d\mu_0(E)\ge c_I' e^{-C_1 d}.
\]
用 \(\sum_\nu p_\nu W_{ij,d}(S+\nu)\) 消去 PQ10 的离散项。主项非负且至少 \(c d\exp(-(g+2\delta)S-C_1d)\)。误差至多
\(C(1+S+d)^C 4^{C_0d}\exp(-(g+3\delta)S)\)。
取足够大的固定 \(K\)，对 \(S\ge Kd\) 即可吸收。故
\[
       \max_{0\le\nu\le 2N_d}
        |W_{ij,d}(S+\nu)|\ge e^{-C_2(S+d)} .                     \tag{PQ12}
\]
取 \(S\asymp d\) 就在 \(L\asymp d^2\) 上得到平方根指数。下端不依赖 \(Q_0\) 在底点有无分数修正，也没有把热和在相反方向上的近似当作恒等式。

## 4　从一点到多数长度，再到多次变号

### 4.1　固定倍数对

对固定 \(s_0\in[Kd,K'd]\)，在 \(|z-s_0|\le s_0/2\) 上，\(W_{ij,d}(z)\) 由 PQ7 的**右侧**给全纯延拓，并有 \(O_{K'}(d^C)\) 上端。为直接核算，固定新空间长 \(x=jdt\) 和任一实角 \(\beta\)，取 PQ4 在原空间列消去后的形式
\[
 H^\beta(z;x)-
 \sum_{\substack{a\ge1,\ l\in\mathbb Z\\ (a,l)=1}}
   \left[\frac{(zx)^2}{r^2}D_2(r)+\frac{zx}{r}q(r)\right],
 \qquad r^2=a^2z^2+x^2(a\beta-l)^2.
\]
热和由 \(H^0(\Re z;x)\) 控制。径取正实部，满足
\(\Re r\ge a\Re z,\ \Re r\ge c\sqrt{a^2s_0^2+x^2(a\beta-l)^2}\)。
后者可由 \(\Re(z^2)\ge s_0^2/4\) 在该圆盘上得到。因此 CB20 使级数正常收敛且有共同上端。没有沿 \(z\) 改变空间根。

设 \(J=[S,S+\lambda S]\)，其中 \(0<\lambda\le1/8\) 固定。取 \(K\ge 2C_0/\lambda\)，\(Kd\le S\le K'd\)。对任意 \(0<\xi<1\)，有常数 \(C_\xi\) 使
\[
  \left|\{s\in J:|W_{ij,d}(s)|<e^{-C_\xi d}\}\right|
                            \le \xi |J| .                          \tag{PQ13}
\]
若坏集更长，取 \(N=\lceil A d\rceil\) 个点，相邻距至少 \(\xi|J|/(3N)\)。逐点删除此半径的邻域即可选足。把点从小到大排列，对实函数作 Lagrange 插值。分母至少为间距的 \(N-1\) 次方乘 \((l-1)!(N-l)!\)，故基函数模在 \(J\) 上的和至多 \((C/\xi)^N\)。余项由实导数插值公式及每个点半径 \(S/2\) 的 Cauchy 估计，至多 \(C d^C(2\lambda)^N\)（圆盘界的 \(K'\) 可放大一倍）。先取 \(A\) 大，再取 \(C_\xi\) 大，便使两项合计小于 PQ12 的下端，矛盾。相同证明适用于固定正下端至 \(1/8\) 间的所有 \(\lambda\)。

### 4.2　换回长度

取足够大的整数 \(J_0\)，倍数为 \(J_0,\ldots,2J_0-1\)。固定它们之后定 \(\delta,C_0\)，再取 \(K\) 足够大。取满足
\[
      (2J_0)K d^2\le X
\]
的最大 \(d=(2D)^k\)。在
\[
           \mathcal I=\left[\frac X{2J_0 d},\frac{2X}{J_0d}\right]
\]
上 \(s\asymp d,\ s\ge Kd\)，全部上端只用固定的 \(K'\)。把 \(\mathcal I\) 等分为 32 段，每段相对宽度在 \(3/128\) 与 \(3/32\) 之间。对所有有限个倍数对用 PQ13，取 \(\xi\) 小于 \(J_0^{-3}\)，掉入任一坏集的总长度至多 \(|\mathcal I|/J_0\)。其余 \(s\) 同时有所有差至少 \(e^{-C d}\)，因此至多一个 \(j\) 满足
\[
                      |\mathcal A_{jd}(t,jds)|<e^{-C d}/3 .
\]
记 \(B_X\) 为 \([X,2X]\) 内所有 \(j\) 都有
\(|\mathcal A_{jd}(t,L)|< e^{-Cd}/3\) 的长度。每个 \(j\) 的换元 \(L=jds\) 都覆盖整个 \([X,2X]\)。积分上式的例外个数，得
\[
   |B_X|\sum_{j=J_0}^{2J_0-1}\frac1{jd}
        \le 2|\mathcal I|,\qquad |B_X|\le 6X/J_0 .                \tag{PQ14}
\]
故可使 \(|B_X|\le\varepsilon X\)。对任何剩余 \(L\)，有某个 \(j\) 给出至少 \(e^{-C'\sqrt L}\) 的模。每个 \(jd/\operatorname{rad}(jd)\) 都被 \(d/\operatorname{rad}(2D)\) 整除。利用 PQ5 删去 \(|m|>M L^{3/2}\) 后的总模至多 \(C L^3 e^{-c_t M\sqrt L}\)。取 \(M\) 大并用偶性，至少有
\[
      m_*\in\frac d{\operatorname{rad}(2D)}\mathbb Z\cap[0,M L^{3/2}],\qquad
           |R_{m_*}(t,L)|\ge e^{-C_3\sqrt L}.                    \tag{PQ15}
\]

### 4.3　小频带的消去迫使符号来回变化

取 \(C_4>C_3+3\)，再取 \(M_1\ge M\) 足够大使 PQ5 在 \(|m|>H=\lceil M_1 L^{3/2}\rceil\) 上的总尾至多 \(e^{-C_4\sqrt L}\)。令 \(q_X=(2D)^{k-l}\)，其中 \(l\ge1\) 固定且足够大。它整除 \(d/\operatorname{rad}(2D)\)，当 \(X\) 大时是 \(D\) 的倍数。因 \(d\asymp\sqrt X\)，可保证 \(q_X\asymp\sqrt X,\ q_X\le\sqrt L\) 且 PQ9 的上端在整个 \([X,2X]\) 上至多 \(e^{-C_4\sqrt L}\)。按顺序列出 \([-H,H]\cap q_X\mathbb Z\) 中所有 \(|R_m|\ge e^{-C_4\sqrt L}\) 的位置。小项和尾合计至多 \(O(H e^{-C_4\sqrt L})\)。若所列项间仅有 \(k'\) 次变号，在各次变号的两个位置间选一个半整数 \(s_l\)。用整体符号使
\[
    P(m)=\pm\prod_{l=1}^{k'}\sin\!\left(\frac{\pi(m-s_l)}{4H}\right)
\]
在所有保留点与 \(R_m\) 同号。其频率模至多 \(k'/(8H)\)，系数绝对和至多一。若 \(k'\le c_1\sqrt L/\log L\)，频率模至多 \(1/L\)。由 PQ9，
\[
 (4H)^{-k'}e^{-C_3\sqrt L}\le
      O(H e^{-C_4\sqrt L}),                                       \tag{PQ16}
\]
因每个正弦在保留点的模至少 \(1/(4H)\)。小取 \(c_1>0\) 则矛盾。负半轴和正半轴对称，零处至多改变两次计数，因此正半轴也有同阶的变号次数。结合 ZE7 即证 PQ1。

## 5　固定标记的端点检验

本节回到固定 \((m,h)\)、\(b=b_{m,h}<\infty\)。在 PQ2 的有限低簇条件下，CB5 匹配并删去这批根，余谱记 \(\sigma_L\)，其支撑坐标为 \(v_i=\sqrt{E_i^2-p^2}\)。则 \(\liminf v_*(L)\ge b\)，空行时先取 \(+\infty\)。CB26 中仍使用同一 \(\Omega_{h,m}\) 和 \(M_p\)，具体为
\[
 dM_p(v)=4\pi\int\left[
   \rho_{\sqrt a}(p)\delta_{\sqrt a}(dv)
       +\mathbf1_{v\ge\sqrt a}\frac{v}{\rho_v(p)}\,dv
   \right]d\Omega_{h,m}(a),\qquad
                  \rho_v(p)=\sqrt{v^2+p^2}.
\]
这里 \(M_0\) 只将核中的动量换为零，仍保留同一对标记，与 §3 的合并测度 \(\mu_0\) 分开。一次修正换成
\[
 T^\circ(t)=T_{m,h}(t)-\sum_{\eta<b}N_{m,h}(\eta)e^{-t\eta}.
\]
删除有限簇的误差于 \(r_1\le t\le L\) 至多 \(C L e^{-cL}\)，可并入 CB26 原误差。若 \(b\) 下有无限簇逼近 \(b\)，本节不声称能同时删去。

### 5.1　从固定起点读线性次数

取 \(s\in[t_*,t_*+1]\)，用 \(x=e^{b-v}\)，下列测度均推到 \(x\) 轴。置
\[
 d\nu_L=x^s d\sigma_L,\qquad d\lambda_p=x^s dM_p,\qquad
 \lambda=\lambda_0,\qquad U(x^k)=e^{b(s+k)}T^\circ(s+k).
\]
\(\nu_L\) 质量 \(O(L)\)，\(\lambda_p\) 质量 \(O(1)\)，后者支撑在 \([0,1]\)。CB27 给
\(\frac12\lambda\le 2\lambda_{p/2}-\lambda_p\le3\lambda\) 于充分大 \(L\)，且 \(\lambda_p\le C\lambda\)。\(U\) 仅以线性方式作用在多项式上。存在固定 \(\epsilon_0,c>0\)，对每个次数 \(\le\epsilon_0 L\) 的 \(P\)，
\[
 \boxed{\qquad
    \nu_L(P)=L\lambda_p(P)+U(P)
        +O(e^{-c\sqrt L}\|P\|_{[0,1]}).
 \qquad}                                                           \tag{PQ17}
\]
这里 \(\|P\|_{[0,1]}\) 为上确界。尤其允许 \(\nu_L\) 的根在 \(x>1\)。

证明令范数为一、次数为 \(n\)，写成 \(T_j(2x-1)\) 的 Chebyshev 展开，角 Fourier 积分给每个系数的模至多二。对 \(1\le k\le j\)，
\[
 |[x^k]T_j(2x-1)|=4^k\frac j{j+k}\binom{j+k}{2k}
                            \le (C n/k)^{2k}.
\]
等式可将 \(T_j(1-2x)\) 代入 Chebyshev 微分方程按幂递推。常数项模一。故第 \(k\) 项的系数除 \(O(n+1)\) 外，指数损失至多 \(C\sqrt{nk}\)，因为 \(u^{1/2}\log(C/u)\) 在 \(0<u\le1\) 有界。再乘 \(e^{b(s+k)}\)，当 \(n\le\epsilon_0 L\) 时小取 \(\epsilon_0\) 即可由 CB26 的 \(e^{-c_*\sqrt{(s+k)L}}\) 吸收。常数项用原固定时间误差。对 \(k\) 求和得 PQ17。全程不曾将固定时间误差替换为 \(e^{-cL}\)。

### 5.2　先限制两侧偏移

记 \(h_L=\max_i \operatorname{arcosh}(\max(1,2x_i-1))\)，空行取零。由下极限有 \(h_L\to0\)。取 \(n=\lfloor\epsilon_0 L/3\rfloor\)，在 \(L,2L\) 上将 PQ17 用于 \(T_n(2x-1)^2\)。该核在 \(x\ge0\) 非负，模型差也非负。在 \(h_L>0\) 时有一份根给至少 \(e^{2nh_L}/4\)，而倍长后的总和至多 \(C L e^{2nh_{2L}}\)。所以
\[
                h_L\le h_{2L}+C\log L/L,\qquad
                h_L\le C'\log L/L.                               \tag{PQ18}
\]
第二式沿倍长求和。因 \(x-1=\sinh^2(h/2)\)，得到 PQ2 的下端。

对 \(r\ge1\) 取归一 Fejér 核
\[
 F_r(x)=\frac{1-T_r(2x-1)}{2r^2(1-x)}
       =\left(\frac{\sin(r\theta/2)}{r\sin(\theta/2)}\right)^2,
 \qquad 2x-1=\cos\theta,\quad F_r(1)=1.                            \tag{PQ19}
\]
本节的 \(F_r\) 仅指多项式，与 ZE6 的双变量热核分开。在 \([0,1]\) 上它至多 \(\min(1,(r^2(1-x))^{-1})\)。在 \(x>1\) 上改用双曲正弦，至少为一。若 \(q,r\ge1\) 为整数、\(qr\le\epsilon_0 L/2\)，PQ17 比较 \(L/2,L\) 后，由 \(\nu_{L/2}\ge0\) 及 CB6，
\[
        \nu_L(F_r^q)\ge c L\lambda(F_r^q)-C e^{-c\sqrt L}
                          \ge c'\frac L{r\sqrt q}.                \tag{PQ20}
\]
最后用 \(0\le1-x\le c/(q r^2)\) 时 \(F_r\ge1-1/(2q)\)，并取小固定 \(c\)。选 \(q=\lceil C_5\log L\rceil\) 和 \(r\asymp L/q\) 满足次数限制。若所有根 \(1-x_i\ge 2/r^2\)，左端至多 \(C L2^{-q}\)，小于右端。这也证明晚段非空，并给 PQ2 的上端。

### 5.3　有符号倍频差和重数

更一般地，假定 \(\lambda([1-u,1])\le C u^\alpha\)，\(0\le\alpha\le1/2,\ 0<u\le1\)。端点附近此条件等价于 \(\Omega_{h,m}([b^2,b^2+u])\le C' u^\alpha\)，由 CB26 前的 \(M_0([0,v])=4\pi v\Omega_{h,m}([0,v^2])\) 和 \(b>0\) 即得。记
\[
 D_r=\frac{F_{2r}-F_r}{r^2}=(x-1)F_r^2,\qquad
                   D_{2r}-D_r\ge0\quad(x\ge0).                    \tag{PQ21}
\]
恒等式由正弦倍角给出。在 \(x<1\) 上 \(F_{2r}\le F_r\)，在 \(x>1\) 上相反，故差在两侧均非负。在模型支撑上
\[
 \lambda(F_r)\le C r^{-2\alpha},\qquad
 0\le\lambda(D_{2r}-D_r)\le C r^{-2-2\alpha}.
\]
确实按 \(w=1-x\) 在 \(r^{-2}\) 两侧及其外的倍增区间求和，用
\(|D_r|\le\min(w,r^{-4}/w)\)，端点值为零。

在 PQ17 取 \(L=K r\)，先固定足够大的 \(K\)。因 \(D_{2r}-D_r\) 对实际谱也非负，
\[
       U(D_{2r})-U(D_r)\ge-Cr^{-1-2\alpha}.                        \tag{PQ22}
\]
并且 \(U(D_r)\to0\)。为核对后者，在 \(x\le1\) 有 \(|D_r|\le r^{-2}\)。对 \(x>1\) 的实际根，用 PQ18 和 \(F_r=(\sinh(rh/2)/(r\sinh(h/2)))^2\le e^{rh}\)，得到
\[
          |D_r|\le C(\log(Kr)/(Kr))^2(Kr)^{C'/K}.
\]
取 \(K>2C'\)，乘 \(O(Kr)\) 的总质量仍趋零。模型项和 PQ17 误差也趋零。将 PQ22 向无穷求和，遂得
\[
 U(F_{2r})-U(F_r)=r^2 U(D_r)\le C r^{1-2\alpha}.
\]
于是对 \(2\) 的整数次幂 \(r\le\epsilon_0 L\)，
\[
 \begin{split}
 H_\alpha(r)&=
 \begin{cases}r^{1-2\alpha},&0\le\alpha<1/2,\\
                 \log(2r),&\alpha=1/2,\end{cases}\\
       \nu_L(F_r)&\le C\big(Lr^{-2\alpha}+H_\alpha(r)\big).
 \end{split}                                                       \tag{PQ23}
\]
这里只需要 \(U(F_r)\) 的上端，\(U(1)\) 一致有界。不能把 \(U\) 当作正测度。

取 \(2\) 的整数次幂 \(r\asymp\min(L,1/\sqrt u)\)，比例足够小使 \(F_r\gtrsim1\) 于 \(1-x\le u\)。结合 \(x^s\) 在该窗内的下端，有
\[
        \#\{v_i\le b+u\}\le C\big(Lu^\alpha+H_\alpha(L)\big)
                                  \quad(0<u\ll1).                 \tag{PQ24}
\]
同样的上端对 \(\nu_L(\{1-x\le u\})\) 成立并可用总质量扩到 \(0<u\le1\)。

当 \(\alpha=1/2\)，取 \(2\) 的整数次幂 \(r\asymp L\)。PQ23 给 \(\nu_L(F_r)=O(\log L)\)，而在 \(x>1,\ rh\ge1\) 有 \(F_r\ge c e^{c rh}\)（用 PQ18 使 \(h\) 小）。故 \(h_L\lesssim(\log\log L)/L\)。另一侧，在 PQ20 取 \(q=\lceil C_6\log\log L\rceil,\ r\asymp L/q\)。若所有 \(1-x_i\ge 2/r^2\)，对 \(1-x\) 从 \(2/r^2\) 开始分倍增区间用 PQ24，有
\(\nu_L(F_r^q)\le C2^{-q}(L/r+\log L)\)。
大取 \(C_6\) 与 PQ20 矛盾。这样得到 PQ3 的前两行。

若 \(0\le\alpha<1/2\) 且 \(\lambda([1-u,1])\ge c u^\alpha\) 也成立，取 \(2\) 的整数次幂 \(r\asymp L\)，使 \(2r\le\epsilon_0 L\)。由 PQ20 第一不等式得 \(\nu_L(F_r)\ge c L^{1-2\alpha}\)。在 \(1-x>A/r^2\) 上，PQ24 分段求和给至多 \(C A^{\alpha-1}L^{1-2\alpha}\)。在 \(x-1>A/r^2\) 上，PQ21 给 \(F_r\le F_{2r}/(1+A)\)，用 PQ23 也可付清。固定大 \(A\)，中间窗保留至少一半，且每份核权至多 \(C_A\)。故有
\[
      \#\{i:|v_i-b|\le C'/L^2\}\asymp L^{1-2\alpha}.              \tag{PQ25}
\]
这是总份数，没有断言它们全是不同的根。

### 5.4　一次修正的实轴速率

仍取 \(\alpha=1/2\)。先得所有整数 \(r\) 上
\[
                         |U(F_r)|\le C\log(2r).                   \tag{PQ26}
\]
在 PQ17 中取 \(L=Kr\)，\(K\) 大且固定。模型项 \(O(1)\)。实际的 \(x\le1\) 部分由 PQ24 和 \(F_r\le\min(1,(r^2(1-x))^{-1})\) 分段求和，得到 \(O(\log(2r))\)。\(x>1\) 上 \(F_r\) 随 \(r\) 非减，故用不小于 \(r\) 的最小 \(2\) 的整数次幂和 PQ23。全程对 \(s\in[t_*,t_*+1]\) 一致。

对整数 \(N\ge1\) 置 \(b_k=4^{-N}\binom{2N}{N+k}\)，窗外取零。由 \(x=\cos^2(\theta/2)\) 的 Fourier 系数和 Fejér 三角权，
\[
 x^N=\sum_{r=1}^{N+1} w_r F_r(x),\qquad
 w_r=r^2(b_{r-1}-2b_r+b_{r+1}),\qquad \sum_r|w_r|\le C .          \tag{PQ27}
\]
恒等式比较系数的二阶差分即可，遂对 \(x>1\) 也成立。对 \(r\le N/2\)，二阶差分除以 \(b_r\) 等于
\((4r^2-2N-2)/((N+1)^2-r^2)\)。用二项分布中心二阶矩 \(N/2\) 和四阶矩 \((3N^2-N)/4\) 即得该部分的上端。其余用 \(O(N^2)\) 乘 \(|k|\ge N/2-1\) 的尾概率，仍由四阶矩支付，小 \(N\) 单列。将任意大实时间写成 \(t=s+N\)，套用 PQ26–PQ27 即得 PQ3 最后一行。

## 6　反向核查　合并同阈值后仍有连续的端点修正

[CB35–CB40、CB54–CB55](../physical-checkboost117/README.md) 的未合并塔通过 T1，短时间 CB22 则被稀疏分母破坏。本节只改变离散求积。它保留相同的长轴测度、整数谱、T1、两行 CB22 和上述高温计数，端点的一次系数可以连续取值。由于违反 PQ1，这些例子没有真实换轴实现。

### 6.1　一族等权节点

固定 \(0<\beta_0<1\)。对 \(0<\beta\le\beta_0\)，定义
\[
 B_\beta(z)=\beta\int_0^1 u^{\beta-1}\cos((1-u)z)\,du,\qquad
 B_0(z)=\cos z .                                                   \tag{PQ28}
\]
令 \(z_{l,\beta}\) 是第 \(l\) 个正零点。每个 \(((l-1)\pi,l\pi)\) 中恰有一个、重数为一。对 \(y\ge1\)，一致有
\[
 \sum_{l\ge1}\frac{2y}{y^2+z_{l,\beta}^2}
       =\frac{d}{dy}\log B_\beta(iy)
       =1-\frac{\beta}{y}+O(e^{-c y}).                            \tag{PQ29}
\]

给出证明。\(a_k=2(-1)^k B_\beta(k\pi)>0\) 于 \(k\ge1\)。当 \(\beta>0\)，其符号由 \(\int_0^1 u^{\beta-1}\cos(k\pi u)\,du\) 给出，分部积分后是正倍数乘 \(\int_0^1u^{\beta-2}\sin(k\pi u)\,du>0\)，逐半波配对即得。将 \(\cos(vz)\) 在 \(0\le v\le1\) 作余弦展开并在 \(v=1-u\) 上平均，得到
\[
 \frac{B_\beta(z)}{z\sin z}=
        \frac1{z^2}+\sum_{k\ge1}\frac{a_k}{z^2-k^2\pi^2}.          \tag{PQ30}
\]
对固定非极点 \(z\)，展开系数为 \(O_z(k^{-2})\)，故可逐项平均。右侧视作 \(z^2\) 的函数，在相邻极点间从正无穷严格降至负无穷，在负实轴恒负，非实点的虚部与变量虚部异号。此即零点断言。

将 PQ30 截至 \(k=N\)，乘 \(z^2\prod_{k=1}^N(1-z^2/(k\pi)^2)\)，得到常数项一、按 \(z^2\) 次数 \(N\) 的多项式。每个前 \(N\) 段各有一个正零点，固定段上趋于上述真零点。虚轴上该多项式趋于 \(B_\beta(iy)\)，因为 \(\prod_{k\ge1}(1+y^2/(k\pi)^2)=\sinh y/y\)。后一式也可直接将 \(\beta=0\) 的 PQ30 在虚轴乘 \(y\) 后积分。各正紧段可逐项取对数导数，零点尾由 \(\sum_{k\ge2}(k-1)^{-2}\) 支付，得 PQ29 的等式。最后将
\[
 B_\beta(iy)-\tfrac12\Gamma(1+\beta)e^y y^{-\beta}
 =\tfrac\beta2\left[
  \int_0^1 u^{\beta-1}e^{-y(1-u)}du
   -\int_1^\infty u^{\beta-1}e^{-y(u-1)}du\right]
\]
及其一阶导数分别界为 \(O(1)\)，即可取对数导数，\(\beta=0\) 直接用 \(\cosh y\)。

### 6.2　热和常数

取 \(r\ge M>0,\ t\ge1,\ A\ge \max(1,2/M^2)\)，置
\[
 f(w)=\exp[-t\sqrt{r^2/2+\sqrt{r^4/4+w}}].
\]
则
\[
 \boxed{\quad
  \sum_{l\ge1} f((z_{l,\beta}/A)^2)
    =\frac A\pi \int_0^\infty f(x^2)\,dx
       -\frac\beta2 f(0)
       +O(A t^{-2} e^{-c A r^2-c t r}).
 \quad}                                                           \tag{PQ31}
\]
两重平方根都取正实部分支。沿 \(w\le-r^4/4\) 的割线用 Cauchy 公式得
\[
 f(w)=\int_{r^2/2}^\infty H(y)\frac{2y}{y^2+w}\,dy,\qquad
 H(y)=-\frac1\pi\Im f(-y^2+i0),\qquad
 |H(y)|\le C e^{-ct(r+\sqrt y)}.
\]
确实在割线上外根实部为 \(\sqrt{(y+r^2/2)/2}\)，大圆上至少为 \(c|w|^{1/4}\)，端点处有界。代入左侧，用 PQ29 得 \(A\int H(y)(1-\beta/(Ay)+O(e^{-cAy}))\,dy\)。绝对换序由同一正有理核之和及上式支付。由 \(\int_0^\infty 2y/(y^2+x^2)\,dx=\pi\) 和 \(2\int H(y)/y\,dy=f(0)\)，得到 PQ31。这里 \(H(y)\) 可以变号。

### 6.3　同一实空间基上的全部整数

取空间 \(S\in GL_3^+(\mathbb R)\)，\(V=\det S\)，联合标记 \(v=(m,h)\) 和 \(Q=2\pi S^{-\mathsf T}v\)。取 \(C_*,M>0\) 及 \(-1/2<\kappa\le0\)，可预取 \(\beta_0\ge -2\kappa\)。对每个 \(n\ge1\) 和每个 \(l\ge1\) 放一份能量
\[
 \begin{gathered}
 D_{n,v}=\sum_{j\mid(n,v)} j^{-4},\qquad
 A_n=4\pi^2 C_* V D_{n,v},\qquad
 \beta_n=-\frac{2\kappa}{n}\mathbf1_{n\mid v},\qquad
 r_n^2=|Q|^2+n^2M^2,\\
       E^2(E^2-r_n^2)=(z_{l,\beta_n}/A_n)^2,\qquad E\ge r_n.
 \end{gathered}                                                     \tag{PQ32}
\]
这是把所有 \(n=jk\) 的 CB54 同阈值份额先加起来再求积。关键是 \(1\le D_{n,v}\le\zeta(4)\)。整换基保留共同整除，旋转保留动量范数。固定 \(n,l,v\) 后，实形变的导数与 CB37 完全相同，因为右侧只是与形变无关的常数乘 \(V^{-2}\)。所以所有实平面 T1 保留。由 PQ28 的节点计数，
\[
 \#\{E_i\le R:\ v_i=v\}=
  4\pi C_* V R\sum_{n\ge1}D_{n,v}
       \sqrt{(R^2-|Q|^2-n^2M^2)_+}+O(R/M).                       \tag{PQ33}
\]
只有 \(|Q|\le R\) 且 \(n\le R/M\) 需要计入，故固定空间的全谱热可积。

在 \(S=\operatorname{diag}(L,Y,Z)\)，\(P_h^2=(2\pi h_1/Y)^2+(2\pi h_2/Z)^2\)。按 \(j\mid(n,v)\) 再展开，得到 CB1 的
\[
 \pi_h([0,a])= C_*YZ\sum_{k\ge1}\sqrt{(a-P_h^2-k^2M^2)_+},
 \quad \omega_h=\sum_{j\mid h} j^{-4} S_j\pi_{h/j},
 \quad b_{m,h}=b_h=\sqrt{P_h^2+M^2}.
\]
\(S_j\) 是质量平方乘 \(j^2\) 的推前。PQ33 主项正是 \(4\pi L R\Omega_{h,m}([0,R^2-p^2])\)。所有低簇为空，\(\gamma=g=M\)，CB6 直接成立。固定质量平方窗只有固定多个 \(n,h\)，每行取整误差 \(O(1)\)，故 CB7 成立。CB54 的测度未变，PQ33 还把 CB55 计数的未归一取整误差降到 \(O(R/M)\)，所以其中的高温极限也不变。

每组用 PQ31。第一项由 PQ33 的连续计数精确给 \(L F_{m,h}(t,p)\)。第二项给
\[
 Q_{m,h}(t,p)=\kappa\sum_{n\mid(m,h)}
             \frac1n e^{-t\sqrt{|Q|^2+n^2M^2}} .                  \tag{PQ34}
\]
它有 CB21 所要求的同一套角系数。用 ZE17 的
\(f_\eta(r)=(2\pi)^{-1}\int_{\mathbb R}e^{-r\sqrt{y^2+\eta^2}}dy\)，取
\[
 q_h^{\,\wedge}(r)=\kappa\sum_{k\mid h}\frac{f_{b_{h/k}}(kr)}{k}.
\]
这些角级数在稍缩右半平面绝对收敛且有 CB20 的上端，因 \(k b_{h/k}=\sqrt{k^2M^2+P_h^2}\)。在 CB21 用
\(\sum_{d\mid n}c_d(m)=n\mathbf1_{n\mid m}\)
及 \(f_\eta(nr)=f_{n\eta}(r)/n\)，经 ZE17 即为 PQ34。因此首分母 \(T_{1,h}(t)=\kappa e^{-b_h t}\) 的端点系数可以非整数，甚至与半整数保持固定距离。此例只检验所列谱条件，未在真实表上给出这种系数。

最后 \(A_n\asymp L\) 对所有 \(n,v\) 一致，故 PQ31 的余项求和给
\[
     |\mathcal R_{m,h}(t;L)|
        \le C L e^{-c L(1+|Q|^2)-c t(M+|Q|)}
                           \qquad(t\ge1).                         \tag{PQ35}
\]
这蕴含 CB22 第一行。对任意固定 \(B_*\)，取充分小的时间比例使 \(t\le6\alpha L\) 时 \(t\rho_{B_*}(p)\le c L(1+|Q|^2)/2\)，也就得到第二行的精度。合并旁观整数后仍有 \(O(L e^{-cL})\) 的固定时间逐行上端，违反 PQ1。因而精确交换 PQ7 或其上游在此不可略去。仅查看 CB40 的失败机制会漏掉这组例子。

可直接定位失败环节。按 CB21 的 Fourier 展平反向求和，在纵零角、旁观角 \(c\) 处，\(L F+Q\) 的总和中，原始对 \((1,0)\) 给 \(L^2D_c(t)+L q_c(t)\)。其余对 \(d\ge1,\ b\ne0,\ (d,b)=1\) 的长度为 \(\sqrt{d^2t^2+b^2L^2}\)，项为 PQ4 的两种系数加旁观角 \(dc\)。对本例的 \(D,q\) 绝对求和只余 \(O_t(e^{-c' L})\)。PQ35 在全部整数上也有这个量级的总尾。因此 \(D_c,q_c\) 确实是本例普通纵角直接读出的二次和一次系数。

若本例还满足 PQ7，取倍数 \(i=1,j=2\)，在 \(S\asymp d\) 的 PQ12 中，固定时间那一侧由 PQ35 在全部行求和至多 \(O(e^{-c d^2})\)。换后另一侧的消根下端仍是 \(e^{-C d}\)。此处可以不用任何原层假设重新检查 PQ10。非零动量的实际根、模型和 PQ34 都从 \(\sqrt{M^2+p_*^2}>M\) 才开始。PQ33 给每个保留动量在固定窗内 \(O(d)\) 个点及时间 \(t_*\) 的 \(O(d)\) 热和上端，对旁观整数求和可用 \(E\ge P_h\)。纵零的 PQ34 消去，连续段为同一个 Z27 正测度。故 PQ12 的矛盾直接否定 PQ7。

## 7　临界密度下，单窗重数和稀疏时刻的判据等价

沿用 §5 的有限低簇假设和平方根上端 \(\alpha=1/2\)，一切根只数删簇后的余谱。固定 \(s\in[t_*,t_*+1]\)，
\[
                  t_r=s+2r^2-1,\qquad r=1,2,\ldots .
\]
有充分大的固定 \(K\)，再有充分大的固定 \(A\)，使下列四项等价。
\[
 \begin{array}{ll}
 \mathrm{(a)} &\displaystyle \sup_{r\ge1}e^{bt_r}T^\circ(t_r)<\infty ,\\[2pt]
 \mathrm{(b)} &\displaystyle \sup_{t\ge t_*}e^{bt}|T^\circ(t)|<\infty ,\\[2pt]
 \mathrm{(c)} &\displaystyle
     \sup_{r\ \text{充分大}}
             \#\{i:v_i(Kr)\le b+A/(Kr)^2\}<\infty ,\\[2pt]
 \mathrm{(d)} &\displaystyle |v_*(L)-b|\le C/L^2,\quad
      \#\{i:v_i(L)\le b+u\}\le C(1+L\sqrt u)
       \quad(L\ \text{充分大},\ 0<u\ll1).
 \end{array}                                                       \tag{PQ36}
\]
(a) 仅取单侧上端。(c) 的一个窗含所有低于底点的剩余根。(d) 遍历全部大实长度。若一次项在该行恰为有限带符号端点质量乘 \(e^{-bt}\)，自动落入这组情形。

### 7.1　先把端点上端归到一个最大值

对上面固定的 \(s\)，沿用 PQ17 的 \(U\)，置
\[
                B(r)=1+\max\big(0,\max_{1\le n\le r}U(F_n)\big).
\]
对全部 \(n\ge1\) 有 \(U(F_n)\ge-C\)，因在 \(L=K n\) 用 PQ17，模型项 \(O(1)\)，实际项非负。以下选 \(L=K r\)，\(K\) 可先取为任一满足 \(\epsilon_0 K>4\) 的充分大常数。若 \(1\le n\le r\)，则
\[
          \nu_L(F_n)\le C(L/n+B(r)).
\]
常数与 \(K,r\) 无关。置 \(Y=r^2(1-x)\)（仅在本节用作积分变量）。如 PQ24，选 \(n\le r\) 得
\(\nu_L(\{0\le Y\le u\})\le C(K\sqrt u+B(r))\) 于 \(u\ge1\)。于是分倍增段求和给
\[
   \int_{Y>J}\frac1Y\,d\nu_L
        \le C\big(K/\sqrt J+B(r)/J\big)\qquad(J\ge1).             \tag{PQ37}
\]
若 \(B(r)\) 无界，可只沿 \(U(F_r)=B(r)-1>0\) 的新最大值处取 \(r\to\infty\)。以下两次均在这些点用 PQ37。

### 7.2　由稀疏时刻读最大值

用 PQ27 的 \(N=2r^2-1\)，此时 \(w_n\le0\) 于 \(n<r\)，\(w_n\ge0\) 于 \(n\ge r\)，由 PQ27 后的差分公式直接得到（末项正）。取大整数 \(H\)，令
\[
       P(x)=\sum_{n\le Hr}w_n F_n(x),\qquad
       \tau=\sum_{n>Hr}w_n\in[0,C/H^2].                           \tag{PQ38}
\]
最后的常数一致。确实二项中心六阶矩为 \(O(N^3)\)，写成 \(2N\) 个独立对称半单位的和再展开，非零项至多出现三个不同下标。对 \(Hr<n\le N/2\)，用
\(|w_n|\le C(n^2/N+n^4/N^2)b_n\)，代入六阶矩即可。对 \(n>N/2\) 用 \(O(N^2)\) 乘 \(|k|\ge N/2-1\) 的概率得 \(O(1/N)\)，而尾非空强迫 \(2r>H\)。小 \(N\) 可直接并入常数。

固定大 \(J\)，再取 \(H\) 使 \(\tau\le e^{-4J}/2=:c_J\)，最后固定 \(K>2H/\epsilon_0\)。在 \(x\ge1\)，\(F_n\) 随 \(n\) 非减，所以每个 \(w_n F_n(x)\ge w_n F_r(x)\)，从而 \(P(x)\ge(1-\tau)F_r(x)\)。在 \(0\le Y\le J,\ r^2\ge2J\)，
\(x^N\ge e^{-4J}\)，故 \(P(x)\ge c_J\ge c_J F_r(x)\)。在 \(Y>J\)，所删尾项至多 \(\tau/Y\)，故 \(P(x)\ge-c_J/Y\)。代入 PQ37，在新最大值处有
\[
 \nu_L(P)\ge c_J\big[B(r)-1-C(K/\sqrt J+B(r)/J)\big]-O(1).
\]
这里用了 \(\nu_L(F_r)\ge U(F_r)-O(1)\) 和 \(F_r\le 1/Y\) 于 \(Y>J\)，括号内的 \(C\) 与 \(J,H,K\) 无关。模型在 \([0,1]\) 上满足 \(P\le x^N\)，所以
\(L\lambda_p(P)\le C L\lambda(x^N)\le CK\)，最后一步对 \(e^{-N(1-x)}\) 用平方根上端。又 \(\|P\|_{[0,1]}\le C\) 且所有 \(U(F_n)\ge-C\)，PQ17 给
\[
 e^{bt_r}T^\circ(t_r)=U(x^N)
       \ge U(P)-C\tau\ge c' B(r)-C' .                           \tag{PQ39}
\]
先取 \(J\) 大到吸收 \(CB(r)/J\)，其余都是固定常数。故 (a) 推出 \(B\) 有界。

### 7.3　由单窗读同一最大值

此处取同一固定 \(K\)。PQ22 后已得 \(U(D_r)\le C/r^2\)。在 PQ17 用 \(r^2 D_r=-YF_r^2\)，模型项非正，核在 \([0,1]\) 上模至多一，故
\[
             \int_{Y<0}|Y|F_r^2\,d\nu_L
                    \le C+\int_{Y\ge0} Y F_r^2\,d\nu_L.           \tag{PQ40}
\]
在 \(Y<-1\)，左边核至少是 \(F_r\)。在 \(-1\le Y\le J\)，每份根的 \(x^s F_r\) 有共同上端，且 \(0\le Y\le J\) 时 \(YF_r^2\le1\)。这批根都满足 \(v_i\le b+2J/r^2\) 于充分大 \(r\)。最后在 \(Y>J\)，两种核 \(F_r,YF_r^2\) 都至多 \(1/Y\)。由 PQ37、PQ40，在新最大值处
\[
 B(r)-1\le C\left(1+\#\{v_i(Kr)\le b+2J/r^2\}
                      +K/\sqrt J+B(r)/J\right).                 \tag{PQ41}
\]
固定大 \(J\) 使最后一项可吸收，再取 \(A\ge2J K^2\)。于是 (c) 也推出 \(B\) 有界。该证明允许有少量根在 \(x>1\) 上，并未先假定最低根达到 \(O(L^{-2})\) 精度。

### 7.4　推广到全部实长度和时间

若 \(B\) 有界，PQ23–PQ24 可把 \(\log(2r),\log(2L)\) 都换为一。在 \(r\asymp L\) 直接由双曲正弦式得 \(h_L\le C/L\)。另一侧在 PQ20 用 \(q=1,\ r\asymp L\)，按 PQ37 的倍增段估计得到 \(1-x>J/r^2\) 的积分至多 \(C/\sqrt J\)，这里的常数允许依赖 \(L/r\) 的固定上端。取大 \(J\) 后不能占满 PQ20 的正下端，遂得 (d)。

反向若有 (d)，在 \(L=Kn\) 用 PQ17，任意起点 \(s'\in[t_*,t_*+1]\) 的实际 \(\nu_L(F_n)\) 都为 \(O(1)\)。确实在 \(x>1\) 仅有有界份数且 \(h_L=O(1/L)\)，在 \(x\le1\) 用 (d) 分段求和。模型项同样有界。故 PQ26 可将对数换成一，PQ27 给 (b)。(b) 蕴含 (a)，(d) 蕴含 (c)，证毕。

### 7.5　最大值的增长速度

PQ36 还保留量级。记 \(N_r\) 为其中 (c) 的计数，起始 \(r_0\) 取到低簇可一致删除以后。对整数 \(R\ge r_0\) 有
\[
 \begin{aligned}
 B(R)&\asymp 1+\max_{1\le r\le R}\big(e^{bt_r}T^\circ(t_r)\big)_+
       \asymp 1+\max_{r_0\le r\le R}N_r\\
     &\asymp 1+\sup_{t_*\le t\le t_R}e^{bt}|T^\circ(t)|.
 \end{aligned}
\]
PQ39 和 PQ41 在历次新最大值处给前两项所需的下端。对 \(N_r\) 的上端，在 \(L=Kr\) 取 \(n\asymp r\) 但比例足够小，使所测窗内 \(F_n\gtrsim1\)，再用 §7.1 的 \(\nu_L(F_n)\) 即可。

为控制最后一项，固定 \(s\) 并取任意 \(n\ge1\)。对 \(n'\le 2n\) 的每个 \(2\) 的整数次幂，按 PQ22 后的倍频上端迭代至 \(n'\le R\) 的段，有
\[
           U(F_{n'})\le B(R)+C\log(2+n/R).
\]
于是 \(L=Kn\) 时，所有这些 \(\nu_L(F_{n'})\) 都至多 \(C(L/n'+B(R)+\log(2+n/R))\)。在 \(x>1\) 用不小于 \(n\) 的最小 \(2\) 的整数次幂。在 \(1/2\le x\le1\) 按 PQ37 的倍增段求和，取段宽对应的 \(2\) 的整数次幂即可。两个区间上把起点换为任意 \(s'\in[t_*,t_*+1]\)，\(x^{s'-s}\le 2e^b\)。在 \(x<1/2\) 用新起点的总质量 \(O(L)\) 和 \(F_n\le2/n^2\)。故对应的 \(|U_{s'}(F_n)|\le C(B(R)+\log(2+n/R))\)。PQ38 的六阶矩计算同样给 PQ27 的全部权满足
\(\sum_n|w_n|(1+n^2/N)\le C\) 于 \(N\ge1\)。在 \(N\le 2R^2\) 时该权足以吸收 \(\log(2+n/R)\)，PQ27 给出最后一项的上端，闭合全部比较。

## 8　固定有界动量带内的统一估计

PQ2 的整数可随实长增长。固定 \(h\)、任意 \(P_*<\infty\)，在 \(h\ne0\) 时取一个或多个固定的共同约数类型，在 \(h=0\) 时允许全部 \(m\)。仍要求所用各行的 \(b=b_{m,h}\) 有限、低于 \(b\) 仅有限个 CB2 簇。则
\[
 \boxed{\qquad
 |v_*(L,m)-b_{m,h}|\le C_{h,P_*}(\log L/L)^2,\qquad
              |2\pi m/L|\le P_* .
 \qquad}                                                          \tag{PQ42}
\]
这里 \(v_*(L,m)\) 仍是删除低簇后的第一份不变质量。\(h\ne0\) 时模型和候选簇只有有限套。\(h=0\) 时 \(b=b_0\)，CB2 的 \(j=1\) 项已含全部 \(n_0\)，其余 \(j\) 若在底下须 \(j\gamma<b_0\)。所以低簇仍只有有限套，且主测度一致包含 \(\pi_0\) 贡献。CB5 对这些低簇给共同的指数配对上端。在本节临时把动量带扩到 \(2P_*+1\)。

直接将 CB26 的固定整数换成增长整数会遇到核中的 \(e^{|p|u}\)。以下只撤去一小段动量平方。对 CB24 的 \(V_z\)，有共同的 \(z_0>0\) 使
\[
          V_z Q_{m,h}(\cdot,p)=
                Q_{m,h}(\cdot,\sqrt{p^2-z})
               \qquad(0\le z\le z_0,\ p^2\ge z).                \tag{PQ43}
\]
确实 CB20 和 CB21 的实 \(y\) 积分使 \(Q_{m,h}(u,p)\) 在 \(p\) 的共同水平条带全纯，稍缩条带内模至多 \(C(1+u)^C e^{-cu}\)。故 \(V_z\) 作用后仍然全纯。固定足够小的 \(z>0\)，在 \(\sqrt z<p\) 且 \(p\) 充分小的开段，CB24–CB25 用 \(V_zV_{-p^2}=V_{z-p^2}\) 即得 PQ43。沿 \(p>\sqrt z\) 作实解析延拓，再用偶性和连续性。这里没有在大 \(p\) 上使用 \(V_{p^2}\) 的无穷级数。

取 \(X=\lambda L\)，常数 \(1<\lambda<2\) 足够接近一。两处保持**同一整数** \(m\)，写 \(p=2\pi m/L,\ q=p/\lambda,\ z=p^2-q^2\)。由有界动量带可统一使 \(z\le z_0\)，并按下步需要继续减小。令
\[
 \sigma_{L,m}=\sum_{i\ \text{剩余}}\delta_{v_i(L,m)},\qquad
                    e_q(v)=\rho_v(q).
\]
在 \(L\) 端对 CB21 用 \(V_z\)，在 \(X\) 端直接用原式。单个热指数变成 \(e^{-t e_q(v)}\)。模型的测度仍是 \(M_p\)，因为
\(F_{m,h}(t,p)=\int e^{-t\rho_v(p)}\,dM_p(v)\)。
由 PQ43，两端的一次项精确相消，低簇在两个新坐标中的差由 CB5 支付。于是
\[
 \int e^{-t e_q(v)}
      d\big(\sigma_{X,m}-\sigma_{L,m}-(X M_q-L M_p)\big)(v)
         = O(e^{-c\sqrt{tL}}),\qquad t_*\le t\le L .             \tag{PQ44}
\]
核对余项时，在 \(u\le L\) 用 CB22 第一行及
\(e^{\sqrt z\,u}\le e^{\sqrt z\sqrt{uL}}\)。在 \(u>L\) 对实际热和、模型和一次项分别用 Z22、CB1 和 PQ6 或其逐 \(h\) 版本，至多 \(C(1+u+L)^C e^{-c u}\)。先将 \(\sqrt z\) 取小于两种速率的一半即可。实际谱有 Z22 及 [C28](../physical-cusp114/README.md) 的共同正不变质量下端，模型有 \(g>0\)，故 CB25 作用于单项和积分的换序也合格。固定时间的 \(K_m(t_*;L)=O(L)\) 由 ZE7 给出，\(E_i-e_q(v_i)\le\sqrt z\)，因此两份实际谱的 \(e^{-t_*e_q(v)}\) 质量皆为 \(O(L)\)。

模型差有共同下端
\[
                      X M_q-L M_p\ge c(X-L)M_0 .                  \tag{PQ45}
\]
对阈值项，\(R\rho_v(2\pi m/R)\) 的导数为 \(v^2/\rho_v(2\pi m/R)\ge c v\)。连续段的 \(R v/\rho_v(2\pi m/R)\) 导数至少 \(v/\rho_v(2\pi m/R)\ge c\)。用 \(v\ge g\) 以及动量有界即得。

现在以 \(x=\exp(e_q(b)-e_q(v))\) 重做 PQ17 的多项式系数估计，只用两端的差式 PQ44。为能连续迭代，改记 \(w_L=\sqrt{(b-v_*(L,m))_+}\)，空行取零。使用 PQ18 的平方核后得到
\[
 H_q(w_L)\le H_q(w_X)+C\log L/L,\qquad
 H_q(w)=\operatorname{arcosh}\big(2e^{e_q(b)-e_q(b-w^2)}-1\big).
\]
在 \(b-w^2\) 不低于共同正下端的区间，\(H_q'\) 有共同严格正下端。零处的右导数为 \(2\sqrt{b/\rho_b(q)}\)，其余由直接求导和紧性。故 \(w_L\le w_X+C'\log L/L\)。每次在同一整数上迭代，动量只缩小。最终使用的是**逐个固定整数**的 \(\lim_{L'\to\infty}w_{L'}=0\)，无需预设统一收敛。求和得 \(w_L\le C''\log L/L\)。

另一侧用较短长度 \(L/\lambda\) 与 \(L\)，动量仍在临时扩大带内。由 PQ45、CB6 和 \(e_q(v)-e_q(b)\asymp v-b\) 在底点右侧的一致比较，PQ20 有同样的下端。取对数量级的幂即得 \(v_*(L,m)\le b+C(\log L/L)^2\)，证毕。下一节在无界动量处改用 CB22 第二行。

## 9　增长动量上把 CB31 的误差平方

仍用 §8 的 \(h\)、共同约数类型和有限低簇，允许 \(h=0\) 时的全部 \(m\)。记 \(P=1+|2\pi m/L|\)。存在固定 \(\kappa,C>0\)，使
\[
 \boxed{\qquad
    |v_*(L,m)-b_{m,h}|\le C\!\left(\frac{P\log L}{L}\right)^2,
            \qquad P\log L\le\kappa L .
 \qquad}                                                          \tag{PQ46}
\]
等价地对去低簇后的最低 \(a_i=E_i^2-p^2\) 和 \(b_{m,h}^2\) 有同阶误差。特别在原 CB31 的无低簇情形，只需原精度的 CB22 两行。未将 PQ3 的重数上端或 PQ36 推到无界动量。

### 9.1　撤去固定比例的动量平方

写
\[
 X=4L/3,\quad p=2\pi m/L,\quad q=3p/4,\quad z=p^2-q^2=7p^2/16.
\]
取固定 \(B_*>\max b_{m,h}\)。在 \(|p|\) 充分大时，\(p,q\) 同属 CB22 第二行的 \(j=1\) 带，设 \(\alpha=\alpha_1\)。并要求 \(\rho_b(q)\le0.8|p|\)。本段所有估计先对 \(P\log L\le\kappa_0 L\) 成立，\(\kappa_0\) 按 CB5、CB22 和下文次数条件取小。

PQ43 对本段的 \(z\) 也成立。确实在 \(u\) 充分大时，PQ6 的移线改成 \(y-i\,0.96\operatorname{sgn}(p)u\)，新径实部至少 \(0.28u\)，由 CB20 仍合格。实际热和用 \(E_i\ge|p|\) 并留 \(0.04u\) 给 Z22，模型用 \(\rho_v(p)\ge0.96|p|+0.28v\)。因此
\[
 |K_{m,h}(u;L)|+L|F_{m,h}(u,p)|+|Q_{m,h}(u,p)|
              \le C(L+u)^C e^{-0.96|p|u}.                        \tag{PQ47}
\]
固定非零 \(p\) 时，CB24 的 \(V_w Q_{m,h}(\cdot,p)\) 因而关于 \(w\) 在 \(|w|<(0.96p)^2\) 内全纯。PQ43 对小 \(w\ge0\) 已成立，沿这个实区间延拓到 \(w=z\) 即可。该延拓只用于 \(Q\)，实际热和与模型仍按单根的 CB25 变换，\(z<p^2\) 保证绝对换序。

令 \(\widehat\sigma_{L,m}\) 暂含本行的**全部**实际根（仍已扣 Z3），\(e_q(v)=\rho_v(q)\)。则
\[
 \begin{split}
 &\left|\int e^{-t e_q(v)}
      d\big(\widehat\sigma_{X,m}-\widehat\sigma_{L,m}
                -X M_q+L M_p\big)(v)\right|
       \le C L^C e^{-t\rho_b(q)-c L/P},\\
 &\hspace{40mm} 1.5\alpha L\le t\le1.75\alpha L .
 \end{split}                                                       \tag{PQ48}
\]
\(X\) 端这个时间带落在 \([\alpha X,6\alpha X]\) 内，直接用 CB22 第二行。\(L\) 端对原余项作用 \(V_z\)。从 \(u=t\) 到 \(6\alpha L\)，由正积分核和 CB22 第二行，以 \(C L^C e^{-c L/P}\) 乘
\[
        V_z(e^{-u\rho_{B_*}(p)})(t)=e^{-t\rho_{B_*}(q)}
\]
作为上端。在 \(u\ge6\alpha L\) 用 PQ47 和 CB24 的核上端 \(C L^C e^{\sqrt z\,u}\)。乘回 \(e^{t\rho_b(q)}\) 后仍有 \(O(L^C e^{-c |p|L})\)，因为
\(6(0.96-\sqrt7/4)>1.75\cdot0.8\)。
两端一次项由 PQ43 的延拓精确消去，得 PQ48。此步若只把 \(V_z\) 的核粗估套在整个时间带，无法保住所需指数。

### 9.2　精确删除低簇

取 \(s=1.5\alpha L\)，定义
\[
        d_q(v)=\rho_b(q)-e_q(v),\qquad x(v)=e^{P d_q(v)} .
\]
在 PQ48 取 \(t=s+\ell P\)，先乘 \(e^{t\rho_b(q)}\) 再组合。由 \([0,1]\) 上范数一、次数 \(n\) 的多项式系数绝对和至多 \(C_1^{n+1}\)（见 PQ17），得
\[
 \left|\int e^{s d_q(v)} T(x(v))
       d(\widehat\sigma_{X,m}-\widehat\sigma_{L,m}
                             -X M_q+L M_p)(v)\right|
             \le e^{-c' L/P}\|T\|_{[0,1]}
 \quad(\deg T\le\epsilon L/P).                                    \tag{PQ49}
\]
先取 \(\epsilon<\alpha/4\) 小到吸收系数，再减小 \(\kappa_0\) 吸收固定 \(L\) 幂。与 §5 不同，这里高次幂的时间步长为 \(P\)。

按 §8 选两道固定阈值，均严格位于最高低簇和 \(b\) 之间（没有低簇时不需选择）。由 CB5，两长度下的低根都在较小阈值以下，其余都大于较大阈值。将
\[
                W(x)=\prod_{\eta\ \text{两端实际低根}}
                                      (x-x(\eta))^2
\]
乘到测试上，空积取一。次数一致有界。在 \(0\le v\le b\) 时 \(x(v)\le C\)，且 \(P\,\partial_v e_q(v)\) 在任意固定正紧段有共同上下正界，所以 \(W\) 在模型和剩余根的位置共同离零，在 \([0,1]\) 有共同上端。如此直接消掉实际低根，无需用 CB5 的配对速率去支付 \(e^{s d_q(\eta)}\)。同时 PQ45 的证明给
\[
               X M_q-L M_p\ \ge\ c(L/P)M_0 .                      \tag{PQ50}
\]

两端在 \(v\le b\) 的实际根数和在 \(v\ge b\) 的 \(e^{s d_q(v)}\) 加权总和均至多 \(C L^C\)。确实在前段实际能量 \(E\le C P\)，在后段
\(e^{s d_q(v)}\le e^{d_q(v)/P}\le C e^{-E/P}\)，因为 \(E-e_q(v)\le |p|\)。用 ZE21 后的 \(H(1/P;R)\lesssim1+(PR)^6\)（\(R=L,X\)）。对低于底点的剩余根，不需要先控制其最大指数权。

### 9.3　两侧定位

取 \(n\asymp\epsilon L/P\)，比例足够小使 \(T=W T_n(2x-1)^2\) 合格。沿用 §8 的 \(w_L,w_X\)，定义
\[
         H_{q,P}(w)=\operatorname{arcosh}
             \big(2 e^{P d_q(b-w^2)}-1\big).
\]
与 §8 同理，\(H_{q,P}'\) 在实际所需范围有共同正下端，因为 \(P v/\rho_v(q)\) 共同离零，且 \(P d_q(b-w^2)\) 有界。若 \(w_L>w_X\)，在 PQ49 中用 PQ50 并保留 \(L\) 端最低根，得
\[
 c e^{s d_q(b-w_L^2)+2n H_{q,P}(w_L)}
       \le C L^C e^{s d_q(b-w_X^2)+2n H_{q,P}(w_X)}
                  +O(e^{-c'L/P}).
\]
因 \(d_q(b-w_L^2)\ge d_q(b-w_X^2)\)，首因子无损消去。故总有
\[
          w_L\le w_{4L/3}+C P\log L/L .
\]
以同一整数沿 \(4/3\) 倍长迭代，动量递减，最终进入 PQ42 固定有界带。用几何级数求和即得 \(w_L\le C'P\log L/L\)。

对另一侧，在 PQ49 取 \(T=W F_r^k\)，\(k=\lceil C_2\log L\rceil\)，\(r\asymp L/(Pk)\) 且总次数合格。先把 \(C_2\) 取得足够大，再取小 \(\kappa_0\) 使 \(r\) 有足够大的固定下端。在
\(0\le v-b\le c_0/(kr^2)\) 取小 \(c_0\)，有 \(F_r^k\ge c\)，且
\[
           e^{s d_q(v)}\ge e^{-C L/(Pkr^2)}\ge e^{-C'Pk/L}\ge c' .
\]
由 CB6、PQ50，\(X\) 端的实际加权和至少 \(c L/(P r\sqrt k)\gtrsim\sqrt k\)，因为 \(L\) 端为非负项。若 \(X\) 端所有剩余根均有 \(v\ge b+C_3/r^2\)，则大取 \(C_3\) 后 \(1-x\ge2/r^2\)，其和至多 \(C L^C 2^{-k}\)，矛盾。这给 \(X\) 端上偏至多 \(C(P\log L/L)^2\)。欲在指定长度得到上偏，先缩至其 \(3/4\) 再比较。此处 \(P\log L/L\) 至多放大 \(16/9\)，最终取 \(\kappa\le\kappa_0/2\) 即可。未达大动量门槛的部分都由 PQ42 处理。

## 10　边界及有限复算

本页是对已取出的谱表的必要条件和纯谱反查。没有验证全尾费用、特定 Wilson 动力学或任何四维正隙。特别是 PQ2–PQ3 不能直接与 CB32 合成 \(b_{m,h}>P_h\)，在 \(L^{-2}\) 量级仍有重合。PQ1 针对**先合并旁观角**的余项，不保证每个固定旁观标记都变号。

为区分适用范围，按 [#118 §8](../physical-cross118/README.md) 的原层控制再列限序。

* 紧圆 \(U(1)\) 在固定物理盒先细化，裸值 \(B_0\log(1/a_{\rm lat})\)、\(B_0>8\) 的一色及三色对照有平坦角集中差与 Haar 边缘。磁分量的时长 1、3 方差 \(\coth(\pi t/32)\) 不同，热和比 \(K(1)K(3)/K(2)^2\) 离一，不能用该高热秩替代本页的全尾前提。
* 三色 Maxwell 按 C36–C38 保留整数通量，时间 \(t=\rho x\)。\(x=Y\to\infty,\ Z\) 固定给 \(X_{\rm heat}\asymp x^3\)，而 \(Y,Z\) 固定只放 \(x\) 时 \(X_{\rm heat}\) 有界，纵光子能 \(2\pi/x\)。两者的 \(Y(2\pi/x)\) 分别为 \(2\pi\) 和趋零。若时间固定，两个极限中 \(\log X_{\rm heat}\) 和热和比的对数各按 \(x^2,x\) 增长。不能把本页先取 \(G\) 后的固定 \(Y,Z\) 结论移到第一种限序。
* 四维共形窗口若固定形状同放大后得到含正能和零能的有限热迹，热秩有界、热和比由严格对数凸性大于一。这不排除全尾有界，也未验证 Z1、\(\omega\ne0\) 或具体味数的共形极限。
* 三维 Ising 热临界按 C39 固定短向 \(2s,\ s\ge6\) 放大横边 \(R\)，任意固定 \(0<\beta<\infty\) 已有两片联合与边缘积的亲和度 \(\alpha_R\le e^{-c_{\beta,s}^2R^2/72}\)。这不能区分临界值，亦不给同放大极限或四维真空的结论。

在项目根运行 [check.py](check.py)，仅用标准库，不写文件。

~~~sh
python3 -I -B math_tools/handoffs/2026-12-15/physical-quant122/check.py
~~~

有限复算逐项覆盖以下内容。

* 按最简角换基检查 64,878 条原始周期的长度和互素性、6,560 个 Ramanujan 权及 1,152 组稀疏子格。另用分数试验 12 组消根、12 组插值和 14 份有符号二项序列。
* 在 \(x<1,x=1,x>1\) 分别检查 Chebyshev 系数与 PQ21，共 280 组。对 PQ27 前 150 次幂重建全部 Fourier 系数，另以分数检查 159 份 PQ38–PQ40 峰值测试。
* 用 480 节点 Gauss–Legendre 求积求三套各 112 个零点。\(r=3,t=8,A=8\) 时，PQ31 的格点和减连续项再除 \(e^{-tr}\)，在 \(\beta=0,1/2,1/3\) 时分别距 \(0,-1/4,-1/6\) 小于 \(2\cdot10^{-8}\)。另核 320 组同阈值系数、PQ29 的有理核尾和割线积分。
* 数值积分 CB24 的正核，72 个小位移和 27 个大位移的归一误差均小于 \(2\cdot10^{-11}\)。这些数值检验只检查公式的有限实例，未把任何浮点求和当作无限族的证明。
