# 对同一片作两次分部，增大横盒

本节沿用 [U1–7](Law.md) 的剖分，仍取小胞两边都在 \([d,2d]\)，\(d=\lfloor\beta\rfloor\)。以下改取 \(n\) 为不超过 \(\beta^{1/6}\) 的最大奇数，\(L=\lfloor n/32\rfloor\)。\(r=a/\beta,s=b/\beta\)，设 \(r+s\le n^{1/4}\)。则 U1、U4–7 以此 \(n\) 仍然成立。特别
\[
 \tau=b/\beta\to\infty,\qquad \tau=o(\beta^{1/24})
 \quad\Longrightarrow\quad
 E\Re H_{b,b}=e^{-6g\tau}\big[1+O(\tau^4\beta^{-1/6})\big].          \tag{D1}
\]
[W1–2](Window.md) 的临界窗口也可放宽至同一范围。证明不依赖对大矩形作传递轴凸性外推。

## 1　截断对数的条件中心化

按 [Rows §1](../physical-tube288/Rows.md) 定规，取半宽 \(\asymp n\) 的截面。横盒只涉及单位宽、长 \(O(n)\) 的窄条。由 [Time §1](../physical-tube288/Time.md) 的双曲余弦界，任一树规键 \(h\) 有
\(\||h-1|\|_k\le C\sqrt{nk/\beta}\) 于所有 \(k\ge1\)。在 R2 中把邻接给定量的线性项取成相同的光滑截断对数。于是 \(R_x^i\) 是局部有限个键的光滑函数，在全一处值和一阶导数均为零。\(G=(6I-\operatorname{Adj}_D)^{-1}\)，\(E_o\) 是给记录后的平均，\(F^\circ=F-E_oF\)。则
\[
 E_o[X_z^i F]=\sum_x G_{zx}
    \{\beta^{-1}E_o\partial_{x,i}F+E_o[(R_x^i)^\circ F]\},
 \qquad X_z^i=(A_z^i)^\circ.                                      \tag{D2}
\]
此式由 R2 乘 \(F^\circ\) 分部，记录在片内积分中固定。所有下述范数对原律取。

先取 \(F=(X_z^i)^{2p-1}\)，\(p\) 正整数。\(\|R_x^i\|_{2p}\le Cnp/\beta\)，\(G_{zz}\le g\)，行和至多 \(Cn^2\)。写 \(A=\|X_z^i\|_{2p}\)。绝对值和 Hölder 给
\[
 A^{2p}\le (Cp/\beta)A^{2p-2}+(Cn^3p/\beta)A^{2p-1}.
\]
解二次式，插到任一实阶 \(k\ge1\)，得
\[
 \|X_z^i\|_k\le C(\sqrt{k/\beta}+n^3k/\beta)
             \le Ck/\sqrt\beta.                                  \tag{D3}
\]
这一行用 \(n^6\le\beta\)。给同一记录重抽一份截面。由 \(h=1+A_h+O(|h-1|^2)\) 及 D3，两份同址键之差的 \(L^k\) 范至多 \(Ck/\sqrt\beta\)。光滑且二阶消失的 \(R_x\) 满足
\[
 |R_x(H)-R_x(H')|\le C (|H-1|+|H'-1|)|H-H'|
\]
于局部键元组上，紧集外离全一有固定下端时由全局 Lipschitz 得同式。因此条件 Jensen 和 Hölder 给
\[
 \|(R_x^i)^\circ\|_k\le C\sqrt n\, k^{3/2}/\beta,\qquad
 \|\partial_{y,l}R_x^i\|_k\le C\sqrt{nk/\beta}\,\mathbf1_{|y-x|_1\le1}.
                                                                         \tag{D4}
\]

## 2　再分部一次

先在 D2 中取 \(F=X_w^l\)，再将 \(E_o[(R_x^i)^\circ X_w^l]\) 以 \(F=R_x^i\) 代回 D2。精确得到
\[
 \begin{aligned}
 E_o[X_z^i X_w^l]
 &= \beta^{-1}G_{zw} E_o\partial_{w,i} A_w^l \\
 &\quad+\sum_{x,y}G_{zx}G_{wy}
 \{\beta^{-1}E_o\partial_{y,l} R_x^i
             +E_o[(R_y^l)^\circ(R_x^i)^\circ]\}.
 \end{aligned}                                                     \tag{D5}
\]
由 \(0\le G_{zx}\le C/(1+|z-x|)\)，有 \(\sum_x G_{zx}^2\le C n\)。对有限种 \(y-x\) 平移用 Cauchy，第一种双和只付 \(O(n)\)，第二种双和仍付 \(O(n^4)\)。D4 与对数导数给
\[
 \left\|E_o[X_z^i X_w^l]-\beta^{-1}G_{zw}\delta_{il}\right\|_k
 \le C\left(n^{3/2}\sqrt{k}\,\beta^{-3/2}+n^5 k^3\beta^{-2}\right)
 \le C k^3/(n\beta).                                              \tag{D6}
\]
保留上式的两份 \(R^\circ\) 至关重要。用未中心化的 \(R\) 会多付一阶盒宽。

按 R4–5 对固定表示作原二阶展开，三次余项、截断例外均至多 \(C_j(nk/\beta)^{3/2}\)，也被 D6 右端吸收。单点与双点的逐步误差均至多 \(C_j k^3/(n\beta)\) 于 \(L^k\)。固定热时间时取 \(k=1\)，累计至多 \(C_j/n\)。

## 3　小胞中把电流路长度在求导时平均

这里核验 [Transport T5–7](../physical-tube288/Transport.md)、[Reset C1–7](../physical-tube288/Reset.md) 对新 \(n\) 的适用，只需热时间在固定正紧区间的小胞。T5 中只需 T6 的两条偏移路在端面给出的连接路，固定路长 \(O(n)\)。T1 两种电流的路径分解均记作 \(\gamma\)，\(p_e\) 为边占用概率，\(\ell\) 为电流盒内路长。则
\[
 \sum_e p_e^2\le C,\qquad
 E_{\gamma}\ell=\sum_e p_e\le C n^{3/2},\qquad
 \sum_{e\in\gamma}p_e\le C\quad\text{逐路}.                       \tag{D7}
\]
第一式是 T1，第二式是 Cauchy 与盒边数。第三式中电流路沿电势单调下降，\(p_e\) 是相应正电势差，故和恰为首末电势差。开盒 Neumann 伪逆任意对角元一致有界。确实余弦基三维平方至多 \(Cn^{-3}\)，特征值下端 \(c|k|^2/n^2\)，故对角元至多 \(Cn^{-1}\sum_{0<|k|\le Cn}|k|^{-2}\le C\)。非对角由 Cauchy。两种源汇的总变差均至多二。双端盒时将两条路长和占用和相加，D7 仍成立。只在求统一导数界时用逐路 \(\ell=O(n^3)\)。

在所有待更换的短段上作同盒树规。每根原键及带环境噪声的归一延拓键离平坦值的二范均为 \(O(\sqrt{n/\beta})\)，单键导数差同阶。零偏归一的逐路上端 \(c_\beta^{-O(n^3)}\le C\)。换掉一条盒内电流路及长 \(O(n)\) 的固定或更新段，二范误差至多 \(C(\ell+n)\sqrt{n/\beta}\)。求路平均得
\[
 C E_\gamma(\ell+n)\sqrt{n/\beta}\le C n^2/\sqrt\beta\le C/n.        \tag{D8}
\]
对盒内边 \(e\) 作带命中指标的同一比较，或对过 \(e\) 的路在该边求噪声导数后比较，误差在二范中至多
\[
 a_e=C\sqrt{n/\beta}\ E_\gamma[\mathbf1_{e\in\gamma}(\ell+n)],
 \qquad \sum_e p_e a_e\le C/n                                      \tag{D9}
\]
由 D7–8。导数前后两组在该边的范均至多 \(C p_e\)，故平方差可按 \(C p_e a_e\) 累计。路径端点框架只在给原场后作正交坐标变换。求导保持这些框架固定。

在 T5 中，流平均与固定路的二范差现在由 D8 给 \(O(1/n)\)。故 \(Q_F(0)=1+O(1/n)\)。平坦导数平方和仍为 \(3\sum_e p_e^2\)，由 D9 得 \(2\beta V\le6(g-G(z))+O(1/n)\)。T2 及换回固定路给 T5，误差 \(O(1/n)\) 对所有 \(h=O(\beta)\) 一致。T6 只另用 D6 的双列积、\(G(z)\) 的二维偏移平均及正交投影，故 \(\|C_x-F_n\|_2\le C/\sqrt n\)。T7 仍取放宽半径 \(R\asymp d^{2/3}\)，因为 \(\sqrt{R/\beta}\log^2(2R)=O(n^{-1/2})\) 且 \(d/R^2=O(1/n)\)。

在 Reset C2 的端盒路后先独立更新。C3 的换路用 D8，得 \(\|F-C_x\|_2\le C/\sqrt n, U\ge c>0\)。按 C4 的独立抽样，换路后带原命中指标的平均恰为 \(p_eF'\)。所以
\[
 \|F_e-p_e F\|_2\le a_e+C p_e/n,\qquad
 \sum_{e\in D_*}E|F_e|^2\le (2g+O(1/n))U+C/n .
\]
C5 的盒内求导用 D9，盒外照原 C2，得 \(2\beta V\le6gU+C/n\)。C6–7 和末段投影只需长度 \(O(\beta)\) 的基本表示误差 \(O(1/n)\)，已由 D6 保证，留白 \(O(n/\beta)\) 可吸收。故对新半宽的小胞仍有 U5 的 \(E|1-M_C|^2\le C/n\)。

## 4　大环与好集

把 U4 中 \(D\) 的矩改成
\[
                  \|D\|_k\le C_j (r+s) k^3/n .
\]
取 \(k=K_j n^{1/4}\)。除概率 \(e^{-K_j n^{1/4}}\) 外，\(D\le C'_j(r+s)n^{-1/4}\le C'_j\)。于是好集上 \(e^D-1\le C''_jD\)，取均值时改用 \(k=1\)，仍只付 \(O_j((r+s)/n)\)。坏集乘 \(e^{C_j(r+s)}\) 后仍可忽略，只需 \(K_j>C_j+2\)。这给 U4。U5–7 的换序计数原样适用。若 \(\tau=o(n^{1/4})\)，在 W3 的全边好集上逐边相对系数误差 \(O_j(\tau n^{-1/4})=o(1)\)，坏概率 \(e^{-c n^{1/4}}\) 仍压住 \(V=e^{O(\tau)}\)，其余临界论证不变。

只声称小胞为 \(\asymp\beta\) 时的加强。此处未证明把原任意短热时间、任意长接头的整套 T5 直接换成新截断。
