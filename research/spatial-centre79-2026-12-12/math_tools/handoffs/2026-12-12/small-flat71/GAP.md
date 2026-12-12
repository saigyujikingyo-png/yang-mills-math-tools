# 远离中心平坦井的真实支架上端

采用 [TRANSFER (1002)–(1003)](TRANSFER.md) 的逐根电归一和 [ROOTS (1019)](ROOTS.md) 的加权中心距离。三条空间周期 \(L_i\ge4\) 任意，\(L=\max L_i,\ V=\prod_i L_i,\ r=\beta^{-1/3}\)。常数 \(c,C\) 仅依固定紧连通简单群和给定忠实酉表示。若 \(\beta\ge C L^9\)，在未投影全空间和物理投影上均有
\[
 \boxed{\qquad
   \frac{\langle f,B_\beta f\rangle}{\lambda_{\rm osc}},\
   \frac{\langle f,T_\beta f\rangle}{\lambda_{\rm osc}}
         \ \le\int_{\cal X}
         \left(1+C L^3 r-\frac{c}{L}D_1(X)\right)|f(X)|^2 dX .
       \qquad}                                                     \tag{1032}
\]
特别地，对于任意 \(0<\rho\le1\)，若 \(\Omega\) 为可测支架且 \(D(X)\ge\rho\) 几乎处处在 \(\Omega\) 上，则
\[
 \boxed{\begin{gathered}
       \beta\ge C L^{12}\rho^{-3}
          \quad\Longrightarrow\quad
    \max\big(\|1_\Omega B_\beta1_\Omega\|,
                 \|1_\Omega T_\beta1_\Omega\|\big)
                     \le \lambda_{\rm osc} e^{-c\rho/L}.
 \end{gathered}}                                                    \tag{1033}
\]
固定空间只需预给中心井的任一开邻域，取其补集上 \(D_1\) 的正最小值。由 (1020)，若以整轴 \(\Theta\ge\rho\) 指定支架，可调整常数后使用同一结论。两侧夹支架是 Rayleigh 商上端。若只在输入端限支架，则由 \(0\preceq B_\beta^2\preceq\lambda_0 B_\beta\) 及对应的 \(T_\beta\) 式，把 (1033) 的 \(C\) 增大、\(c\) 减小后也得同形的单侧范数上端。

## 1　逐图合并

按 (1004) 逐边直径 \(r\) 作乘积定位。先证所有图有共同上端
\[
         \log\|1_{\rm chart}B_\beta1_{\rm chart}\|
             \le -F_0+C L^3 r-c D_1(U)/L,                          \tag{1034}
\]
其中 \(U\) 为本图闭支架内的磁极小点。若 \(S(U)>C_2 V/\beta\)，[ROOTS §2](ROOTS.md) 给出的 \(e^{-C_2 V}\) 足够。否则由 (1022) 可用 [SPECTRAL (1018)](SPECTRAL.md)。由 (1014)、(1020) 可得
\[
             \mathcal D(U)\ge c D_1(U)/L-C L^2 q(U).
\]
若 \(r\ge\eta_1/L^6\)，则 \(\sqrt r\le\eta_1^{-1/2} L^3r\)，代入 (1018) 直接给 (1034)。若 \(r<\eta_1/L^6\) 但 \(\Theta(U)\ge\eta_0/L^2\)，则
\(\mathcal D(U)\ge c\eta_0/L^3\)。
先固定 (1023) 与 [SOFT](SOFT.md) 所需的充分小 \(\eta_0\)，再取 \(\eta_1\) 充分小，\(C\sqrt r\le C\sqrt{\eta_1}/L^3\) 可由这项的一半吸收。余下一半给 (1034)。最后两者均小的情形正是 [SOFT (1025)](SOFT.md)。上述估计只涉及固定小邻域和三个 \(L_i\) 的大小，不要求长宽比有统一下端。

从 \(U\) 到同一图各点，\(D_1/L\) 的变动至多 \(r\)。取 \(\beta\ge C L^9\) 中的常数足够大，使 \(C' L^3r\le1\)。对 (1034) 指数化，在有界区间用 \(e^{-u}\le1-c' u\) 得逐图 Rayleigh 商上端
\(\lambda_{\rm osc}(1+C L^3 r-c D_1(X)/L)\)，对该图每点 \(X\) 都成立。给非负单位向量 \(f\)，若 \(R_f<\lambda_{\rm osc}/2\) 则 (1032) 直接成立。其余用 (1005) 和 \(\sum\chi_\alpha^2=1\) 积分，除去 \(1-CV/(\beta r^2)=1-C V r\) 时至多再付 \(C V r\) 的相对费用，得到 (1032) 第一式。一般 \(f\) 对正核先取模。由于右侧的非负权是规范不变量，乘法与 \(P\) 可交换且 \(P\) 为正交投影，对 \(P f\) 使用第一式即得第二式。用 \(C L^3r\le c\rho/(2L)\) 即得 (1033)。若只需固定远井的定性结论，(1018)、(1020)、(1005) 及固定图半径趋零已经足够。

## 2　首值双边估计

对于 \(\beta\ge C L^9\)，
\[
               -C V r\le\log(\lambda_0/\lambda_{\rm osc})
                                                   \le C L^3 r .    \tag{1035}
\]
上端由 (1032)。下端保留全部规方向。取单位元附近指数坐标，令
\(H=C_I^* C_I,\ H_r=H+r^2\operatorname{proj}_{\ker H}\)。
考虑 \(k_{\beta,n}\) 两侧以 \(H_r\) 作二次磁半权的欧氏算子，取其正归一本征函数 \(\phi\)。由 (1008)、(1017)，
\[
      \lambda_r=\exp[-\tfrac12\operatorname{Tr}\omega(H_r)]
                   \ge\lambda_{\rm osc}e^{-C V r}.
\]
以 \(\phi(x)\phi(y)\) 乘该核再除以 \(\lambda_r\)，得到两端联合高斯律，每端边缘均为 \(\phi^2 dx\)。在 \(H_r\) 的本征值 \(u\) 方向，端点方差为
\(1/(2\beta\sqrt{u+u^2/4})\)。
由于 \(H\) 的正谱下端为 \(c/L^2\) 而 \(r\le C L^{-3}\)，协方差至多 \(C/(\beta r)=C r^2\) 倍恒等。

以很小的固定常数 \(a_0\) 截断每根边 \(|x_e|\le a_0\)，除以局部 Haar 密度的平方根搬回原空间，其范数至多一。在两端同时截断的事件 \({\cal A}\) 上，\(P({\cal A}^c)\le C V e^{-c/r^2}\)，由高斯尾和并集。由 (1006)，电部分可从下端用真实 \(\beta\) 的欧氏核，密度及常数损失至多
\(C V/\beta+C(\|x\|_2^2+\|y\|_2^2)\) 的对数。单端磁作用满足
\[
      S(e^x)\le \tfrac12\langle x,H_r x\rangle+
                      P_3(x)+C\sum_e |x_e|^4 ,
\]
其中 \(P_3\) 是真三次齐次项，因每张面只涉及四边且重叠有界，余项常数与格大小无关。条件于 \({\cal A}\) 后仍有整体反号对称，所以两端三次项的条件均值都为零。用 Jensen 估 Rayleigh 商的对数下端，另两项条件代价至多 \(C V r^2+C\beta V r^4\le C' V r\)，并且 \(-\log P({\cal A})\) 更小。由 \(\|B_\beta\|=\lambda_0\) 得下端。没有要求所用欧氏试函数预先满足 Gauss 约束。

## 3　固定空间上的精确局部极限

若空间固定，记 \(\mathcal F_0\) 为所有平坦连接，即 \(q=0\)。对任意可测 \(\Omega\)，设空集的上确界为零，则
\[
 \begin{split}
 \sup_{U\in\Omega^\circ\cap\mathcal F_0}
                   e^{-\operatorname{Tr}\omega(\Delta_U)}
   &\le\liminf_{\beta\to\infty}\|1_\Omega B_\beta1_\Omega\|\\
   &\le\limsup_{\beta\to\infty}\|1_\Omega B_\beta1_\Omega\|
       \le\sup_{U\in\overline\Omega\cap\mathcal F_0}
                      e^{-\operatorname{Tr}\omega(\Delta_U)} .
 \end{split}                                                       \tag{1036}
\]
若 \(\Omega\) 规范不变，\(T_\beta\) 具有同一结论。其压缩与 \(B_\beta\) 的压缩范数相同，因后者在正测度支架上的正首态仍唯一且规范不变。零测度支架直接成立。

下端固定内部一点 \(U\)，在该点左侧以 \(\beta^{-1/2}\) 缩放。任意固定紧支撑的欧氏测试函数等距搬回后，归一核在测试支架上一致收敛到 (1008) 的 \(H=C_U^*C_U,\ \gamma=\beta=1\) 版本，由 (1006) 和 \(U\) 平坦得出。取紧支撑测试的上确界，用 (1017) 即得。上端若沿子列有正下限，可在该子列对近极大非负单位向量使用 (1005)，将其中 \(\lambda_{\rm osc}/2\) 改成这个正下限的一半。选一张相交支架的图，局部范数至少为近极大值的 \(1-o(1)\) 倍。图中心改取图支架与 \(\overline\Omega\) 之交的磁极小点。电收缩迫使该点 \(S=O(1/\beta)\)，故 \(q=O(\beta^{-1/2})\)。取收敛子列，极限属于 \(\overline\Omega\cap\mathcal F_0\)。用 (1018) 和有限维谱连续性即证。若交集为空，紧性亦直接给出指数小量。
