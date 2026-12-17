# 切向三维面上的半阶范数

本页给 [NR76](LOW.md) 的证明。只处理合用的首层四维盒，取任一新增三维壁 \(F\)。沿 [NR64–75](LOW.md) 记 \(b=gh^{-1}-1\)，用下标 \(F\) 表该面自身的星、梯度和调和延拓。法向宽度记 \(m\asymp r\)。所有比较常数对边长在 \([r,2r]\) 的整盒一致。写 \(B=1+\log\beta,\ \sigma_0=0.054,\ n_3=n/r\)。下文每个关于 \(F\) 的和只在合用三维面上取，各面最多重计固定次。

分解
\[
 b|_F=a_F+w_F,\quad a_F=H_F b,\qquad
 w_F=\mathscr D_F v-\Delta_F^{-1}u+\mathscr D_F\mathcal E,\qquad
 [w]_F^2=\langle w,\sqrt{\Delta_F}\,w\rangle.
\]
\(w_F\) 在二维边界为零。证明下面两式，
\[
 \sum_F [w_F]_F^2\le K(n/\beta)\beta^{-2\sigma_0},\qquad
 \sum_F\left(t\|\partial_F a_F\|^2+t^{-1}\|a_F\|^2\right)
       \le K(n/\beta)t/r .
 \tag{A}
\]
第二式由 NR67 及 \(\|a_F\|\le C\sqrt r\|b\|_{\partial F}\) 直接得零阶项，梯度用调和极小性及 \(\sum_F\|\partial_F b\|^2\le K n_3/\beta\)。梯度读整个闭面，二维边界上固定的差也计入。\(t/r=O(\beta^{-0.113})\)。

## 一　有限盒的频带估计

对零壁点列 \(w\)、非壁边列 \(f\) 及无边界条件的闭面点列 \(a\)，有
\[
 \begin{split}
 \|w\|_3&\le C\sqrt B [w]_F,\qquad
 [\mathscr D_F f]_F\le C\sqrt B\|f\|_{3/2},\\
 \|a\|_3^2 &\le CB\left(r^{-1}\|a\|_2^2+\|a\|_2\|\partial_F a\|_2\right).
 \end{split}                                                    \tag{B}
\]
前两式取 Dirichlet 正弦基，第三式取全闭面点图的 Neumann 余弦基。按 \(\sqrt\lambda\sim q\) 分为 \(O(B)\) 个二进档，最低档 \(q\asymp r^{-1}\) 并入常数模。每档基数 \(\le C(rq)^3\)，归一基向量逐点上端 \(C r^{-3/2}\)，正弦基的梯度逐边上端 \(C q r^{-3/2}\)。故在一档上直接用 Cauchy 得 \(2\to\infty\) 上端 \(C q^{3/2}\)。对正弦梯度除以相应 \(\sqrt\lambda\) 也成立，所得边向量两两正交归一。插入 \(\|f\|_3\le\|f\|_2^{2/3}\|f\|_\infty^{1/3}\)，即得 \(2\to3\) 上端 \(Cq^{1/2}\)。各档求和一次 Cauchy，给第一式和 \(\|\partial_F\Delta_F^{-3/4}\|_{2\to3}\le C\sqrt B\)，后者对偶为第二式。余弦基按同样步骤得到 \(CB\) 乘 \(r^{-1}\|a\|^2+\sum\sqrt\lambda|\widehat a|^2\)，再作 Cauchy 即末式。由 (A) 的第二式和 \(t\le r\)，\(\sum_F\|a_F\|_3^2\le K(n/\beta)t/r\)。

## 二　线性读数和非线性吸收

取 \(q_*=\beta^{2\sigma_0}/r\)，\(P_*\) 投到 \(0<\sqrt\lambda\le q_*\)。按 [NR7](FLOW.md) 减去 \(l_-\) 平均，
\[
 \|P_*\Delta_F^{-1/2}\delta_F v\|
   \le C\left(\|\mathcal A_{l_-}v_I\|+\|v\|_{2,V_{l_-}}
                                     +l_-q_*\|v\|\right).
\]
确实单位点测试列送到 \(\partial_F\Delta_F^{-1/2}P_*\) 后二范至多一，相邻差二范至多 \(Cq_*\)，由奇偶延拓或 \(T^{1/2}\) 乘子得。于是
\[
 \sum_F[\mathscr D_F v]_F^2
 \le \sum_F\Big(Cr\|P_*\Delta_F^{-1/2}\delta_F v\|^2+
                          q_*^{-1}\|v\|^2\Big)
 \le K(n/\beta)\beta^{-2\sigma_0}
\]
由 NR68 及 \(l_- q_*=O(\beta^{-0.293})\)。对实际成功读数，\(\|\partial_F\Delta_F^{-1}u\|\le\|Z_I\|\)，故
\[
 \sum_F [\Delta_F^{-1}u]_F^2
 \le\left(\sum_F\|\Delta_F^{-1}u\|^2\sum_F\|Z_I\|^2\right)^{1/2}
 \le K(n/\beta)r^{-1/2}
\]
由 NR72 和三维面总数 \(O(n/r^4)\)。

记 \(A_F=\|U^h-1\|_{4,F}+\|Z\|_{4,F}\)，则 \(\sum_F A_F^4\le K n_3/\beta^2\)。由 NR70、(B)、Hölder 及逐边端点重数有界，
\[
 [\mathscr D_F\mathcal E]_F\le
 C\sqrt B\,r^{1/2}A_F^2+
 C\sqrt B\,r^{1/4}A_F(\|a_F\|_3+C\sqrt B [w_F]_F).
\]
二次项用 \(\ell^2\to\ell^{3/2}\) 的有限体积因子 \(Cr^{1/2}\)。含 \(b\) 项把边因子由四范降到三范，损 \(Cr^{1/4}\)。按 NR50、65，\(r^{1/4} A_F\le B^{-3}+\varepsilon\)，最后一项可逐面吸收。其余平方求和至多 \(K(n/\beta)(\beta^{-1}+t/r)\)。这证明 (A)。若直接用 NR73 给 \(\|b\|_2\) 再配未减弱的梯度二范，只能得 \(\beta^{-\sigma_0}\)。

## 三　把各面接到同一只盒

各 \(w_F\) 沿法向单独延拓。对正弦基值 \(\lambda\) 取法向系数
\[
       (1-j/k_\lambda)_+,\qquad
       k_\lambda=\min(m,\max(1,\lceil\lambda^{-1/2}\rceil)).
\]
对面为零，所有邻面为零。法向和横向差的能量和每个基模至多 \(C(k_\lambda^{-1}+\lambda k_\lambda)|\widehat w|^2\le C\sqrt\lambda|\widehat w|^2\)，因为 \(\lambda\in[c/r^2,12]\)。各盒面数固定，交叠有限。

剩余壁值在新增面为 \(a_F\)，在旧壁为零。二维交界上 \(w_F=0\)，各面壁值相合。按 [OR9](../physical-orbit173/ANCHOR.md) 的外薄层欧氏延拓，从边界向零插入厚 \(Ct\) 的薄层。逐层径向投影对邻点的影像距离及原像重数以固定数为界，跨棱用沿两张面的固定步数连接，系数差 \(O(1/t)\)。总梯度平方由 (A) 第二式控制。与法向延拓相加后壁值正是 \(b\)，四维调和延拓使梯度能最小，遂得 NR76。全程只对欧氏四元数列取线性延拓，实际群元仍用 [GRID](GRID.md) 的归一概率。

