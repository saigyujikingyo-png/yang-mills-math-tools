# 加入同轮局部标架输入，可再省半个幂次至对数

2026-12-17。TT72–80。**本页增加输入。** 使用同轮 [NV7](../physical-stable172/TILT.md)、[NV18–19、21–22](../physical-stable172/BOARD.md) 的原对数档。只要首面和首次标架失败的联合尾，无需 NV17 的三次费用、NV39 的全格四次矩或它们的倾斜版。以下明确列出所用假设，因而可以单独审查。前文 TT1–63 无此依赖。

## 1　只用一种网格上的联合尾

记
\[
 J=1+\log\beta,\qquad b_0=J^4,\quad
 r=32[\sqrt\beta\,b_0^{-10000}]_2^\downarrow,\qquad
 h_*=\beta^{-1/2}b_0^{30},\qquad
 d_{\rm fr}=\frac{J b_0^{20000}}{\beta^2}.
 \tag{TT72}
\]
方括号向下取二幂。幂次来自 NV7，只用于表明固定对数损失，不表示数值上合适。特别 \(r\gg\beta^{1/4}\)、\(rh_*=o(1)\)、\(d_{\rm fr}=o(\beta^{-3/2})\)。

每轴用 \(n=\lceil4L/r\rceil\) 个点 \(\lfloor jL/n\rfloor\) 为心，四轴作积。对每个心的格宽 \(r\) 闭立方 \(A\)，记
\[
   a_{A,p}=\min_g\left\|\big(|1-g_xU_eg_y^{-1}|\big)_{e=xy\subset A}
                   \right\|_{\ell^p},\quad p=4,\infty .
\]
点规可随盒独立选择。所用输入恰为，任意这张网上的不同闭块集合 \(S\)，
\[
         \Pr\{a_{A,\infty}>h_*\ \text{对所有 }A\in S\}
                               \le e^{-c b_0^{10}|S|}.            \tag{TT73}
\]
NV22 的末级整盒若无该精度标架必属坏块，故该式只是其较弱后果。没有用每个小盒的边缘尾自行乘起来。**仅**给 \(\min_g\sum_e(1+\beta|1-g_xU_e g_y^{-1}|^2)^2\le K V\) 一类全格上端时，马尔可夫计数在这里不够替换 TT73。

## 2　盒内 Hessian 的确定性下端

若 \(a_{A,4}\le a\)（\(a>0\) 固定充分小），则对分量在离壁至少三层的 \(A\) 内的任意 \(v\)，逐场有
\[
         (v,M v)\ge c\,|\partial v^g|^2-C|G^*v|^2 .              \tag{TT74}
\]
右边 \(g\) 是取到该四范上端的任一点规，\(v^g_e={\rm Ad}(g_x)v_e\)，\(\partial\) 是四轴普通格差，延零求和。只在此确定性估计中转架，未对选规求导。下文省略上标。

在该架写 \(A_e=\operatorname{Im}U_e,\ e_e=|1-U_e|\)，\(E_p=\sum_{e\in p}e_e,\ V_p=\sum_{e\in p}|v_e|\)。用 [WF21](../physical-forms162/README.md) 的真实有向速度和有序括号。上标零表示把所有搬运取平坦值，\(d_0\) 是普通有向格旋度。由四因子展开
\[
 \begin{gathered}
 |C_p-d_0v(p)|\le C E_pV_p,\qquad
 |J_p-J_p^0|\le C E_p V_p^2,\qquad
 |\operatorname{Im}U_p-d_0 A(p)|\le C E_p^2,\qquad
 |1-\operatorname{Re}U_p|\le C E_p^2 .
 \end{gathered}                                                   \tag{TT75}
\]
逆边保留负号；\(\operatorname{Re}U_e-1=-e_e^2/2\)。四维 Sobolev 给 \(\|v\|_4\le C|\partial v|\)。故 \(\|(E_p V_p)_p\|_2\le C a|\partial v|\)。第一项 \(\sum c_p|C_p|^2\) 与 \(|d_0v|^2\) 相差至多 \(C(a+a^2)|\partial v|^2\)。第二项只剩 \(\sum_p d_0 A(p)\cdot J_p^0(v)\)，余项至多 \(C a^2|\partial v|^2\)。

对剩下的这份**线性**面曲率按格点分部。\(J^0_{ij}(v)(x)\) 是若干有序的 \([v_\mu(x+z),v_\nu(x+z')]\) 带固定符号相加，偏移固定。\(d_0^* J^0\) 的每项都是相邻基点的整份差，由乘积差和 Hölder，
\[
 |\langle A,d_0^* J^0\rangle|
       \le C\|A\|_4\|v\|_4|\partial v|\le Ca |\partial v|^2 .
\]
可先把 \(A\) 在盒外置零，非零的括号和其邻层都在盒内。另一方面
\(\|(G-G_0)^*v\|_2\le C a\|v\|_4\)，而
\(|d_0v|^2=|\partial v|^2-|G_0^*v|^2\)。
保留 \(-2|G^*v|^2\)，余项选 \(a\) 充分小后吸收。这证 TT74。对矩阵槽逐列使用即可，无需联合对角化。

## 3　配置截断取四范，计数取最大范

在各闭块内取空间帽 \(\xi_A\)，中心半径 \(r/6\) 内为一，超过 \(r/4\) 为零；\(\xi_A^+\) 在 \(r/3\) 内为一，超过 \(3r/8\) 为零。各自以同点平方和开根归一化。最近心距至多 \(r/8+1\)，每处的固定邻层均有绝对重叠和单步 \(C/r\) 上端。令 \(\chi_A=1\) 于 \(a_{A,4}\le a/2\)，于 \(a_{A,4}\ge a\) 为零，中间取固定 Lipschitz 截断。对任一固定点规，边弦距四范相对积球二范距离为一 Lipschitz，对点规取下确界仍然如此。故
\[
       |D\chi_A|^2\le C/\beta\quad\text{几乎处处}.                \tag{TT76}
\]
型分部只需弱一阶导数；固定有限格上 Lipschitz 函数在该域内，可先对局部坐标卷积逼近再取极限。若改以最大范在阈值 \(h_*\) 过渡，导数平方只得到 \(C/(\beta h_*^2)\)，不能用于下面的费用。

称一根边好，若其支撑可能用到的所有帽（含加宽帽和固定邻层）均有 \(a_{A,\infty}\le 2h_*\)。则 \(a_{A,4}\le C r h_*\le a/2\)，两个归一化乘子族均满足 [TT54](LAYER.md) 的好边条件。逐边坏率至多 \(Ce^{-c b_0^{10}}\)。在 TT19 中改用 \(a_{A,\infty}/h_*\) 的平滑单调截断计数，至一为零，自二为一；最小值的弱导数仍有多项式上端。每个大盒及邻层限失败帽数为 \(O(v/\beta^8)\)，由 TT73，对指定数目的子集求并，选择数的对数至多 \(C(v/\beta^8)\log\beta\)，于是仍有
\[
 \Pr(\Xi\ne1)\le e^{-cV/\beta^{24}},\qquad
 \#\{\text{坏边在每一大盒}\}\le C v/\beta^6
                         \quad\text{在 }\operatorname{supp}\Xi .
 \tag{TT77}
\]
乘入旧 RT131 对力和面数的截断。这里每个坏帽覆盖至多 \(C\beta^2\) 根边。

对原律或分层律的 \(u\) 均按 TT5 的一槽证明，改用 TT74–76，不需要 TT7 的二槽估计。在分层律按 TT54 合并乘子后处理秩一项，\(l=t^{-1/2}\)。有
\[
 \sum_{i,j}\mathbb E {\bf1}_{i\ {\rm 好}} |H_{ij}|^2
       \le C(r^{-2}+l)P_* .                                     \tag{TT78}
\]
原律慢力试验 \(u=e^{-tH_1}v,\ \|v\|=1\) 则改为 \(l=t^{-1},\ P_*=1\)。确实 \(\langle P_A^2 u,H_1u\rangle\) 的总和只付 \(ClP_*\)，微分截断付 \(C P_*/\beta\)，空间差和点规项各付 \(C P_*/r^2\)。好边上 \(\chi_A=1\)，平方和为一。未转到标架下去计算参与分部的 \(H=Du\)。

## 4　局部 Green 元与两个抵消

在任一好根位置 \(x\)，取离其最近的帽提供的最大范标架。在该帽内 \(\sup|1-U_e|\le2h_*\)。令 \(\widetilde U\) 在该帽内等于此标架，外部全部为一。原场也在全格作相同点规（帽外任意延拓）。对距 \(x\) 固定格步的行列，TT18 和预解恒等式给
\[
 |(R-\widetilde R)_{ij}|
     \le C\beta^C e^{-c r/\beta^{1/4}},\qquad
 |(\widetilde R-R^0 I)_{ij}|\le C h_*\sqrt J .                    \tag{TT79}
\]
首式中两个 \(\Delta\) 的差仅在远处，按 TT18 的行尾二范和固定算子上端，无体积因子。第二式记四轴差分直和为 \(B_U\)，有
\(\widetilde\Delta-\Delta_0=\widetilde B^*(\widetilde B-B_0)+(\widetilde B-B_0)^*B_0\)。
\(\|\widetilde B-B_0\|_{\rm op}\le C h_*\)，而 \(\|B_U R e_i\|^2\le R_{ii}\le C\)、\(\|R e_i\|^2\le C J\)，平坦核同样成立。这样在两侧只用一份对数的平方根。

在此固定架用 [TT14](ROTATE.md) 的颜色抵消，\(\zeta,\sigma,\gamma\) 的均方至多 \(C b_0^{60}J/\beta^2\)，坏位置按 TT77 或逐边坏率，逐行上端 \(C/\sqrt\beta\)。与 TT16 相同，\(R\zeta\) 均方再乘 \(\beta\)，逐行至多常数。\(E R\zeta\) 仍在通常面付 \(C J/\beta\)，大面按旧 RT131。因此 \(q\) 的均方至多 \(C b_0^{60}J^2/\beta^2\le C d_{\rm fr}\)。TT17 对全部带相加给 \(\mathcal A\) 的均方 \(C J/\beta\)，坏行单独按 TT77 的数量与 TT17 逐行上端，均方至多 \(C\beta^{-4}\)。

在 TT11 及其分层式中，将 \(H,\mathcal A\) 直接分好行和坏行。好行按 TT78 再作 Cauchy 或 TT25，所需平方系数为
\[
               C (J/\beta)(r^{-2}+l)\le C'(d_{\rm fr}+l^2).
\]
坏行用全局 \(\|H\|\) 即可。分层式的 TT57–60 用 TT77 替代 TT19，零频的秩一项仍非正，现在不需要吸收 \(Y_*\) 的反馈。得到
\[
 \boxed{\quad
 V^{-1}\|D e^{-tH_0}Y\|^2\le C(t^{-2}+d_{\rm fr}),\qquad
 X_*\le C L^2(d_{\rm fr}+t^{-1})P_*,
 \qquad
 1-\Gamma_{m_A}^{(n)}\ge
      \frac{c}{1+m_A d_{\rm fr}/N}.
 \quad}                                                         \tag{TT80}
\]
第二项按 TT51 或 TT69 的各自定义和时长，第三项按 TT32–36。若在 TT33 的动中心版本单独复证，可取 \(t=\beta/b_0^{10000}\)，使 \(t^{-2}\le d_{\rm fr}\)，同时 \(t=o(\log L)\) 仍能用 TT35。TT61、62、66–71 中的 \(d_*\) 也可换成 \(d_{\rm fr}\)。总之，在新增 TT73 的范围内，真 \(m_A\) 的充分份数降至 \(C m_A\beta^{-2}(1+\log\beta)^{80001}\)。这里写出大指数只是标明上游尺度。在未取渐近极限时应与 TT36 等档择小。这个改进没有把单份标架的均方上端冒充每个盒的联合尾。
