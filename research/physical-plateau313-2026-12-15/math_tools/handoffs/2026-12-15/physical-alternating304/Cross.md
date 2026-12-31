# 预定号序的独立复核

复核 [Alternating](Alternating.md) 的第 1 至 5 节。原场与路按 [Single](../physical-order293/Single.md) 和 [Order](../physical-order293/Order.md)。用 [Joint](../physical-tube288/Joint.md) 的 A4、A6 和第 6 节满秩总变差极限，[Long](../physical-order293/Long.md) 的原切片表示，以及 [TwoWords](../physical-order293/TwoWords.md) 的 TW1、TW5、TW9。此次核查这些输入的适用条件，未独立重证 Joint。

**结论。** 在 \(\beta\to\infty\)、各周期满足 S4、纵周期 \(N\) 偶、\(d\le N\)、\(d/\beta^2\to u\in(0,\infty)\)、横距固定且号序预定的条件下，未发现 (A) 至 (G) 的致命缺口。建议把 \(\beta\to\infty\) 和周期下界在定理首句重申。关于极值序列的必要条件，应写成沿达到上端的同一子列，同号邻对数为 \(o(d)\)。若只知道上极限达到上端，整个序列可能交错插入其它号序。

## 1　几何核对与独立下界

两条带的带符号面流分别支撑在 \(y=-h,\ldots,-1\) 和 \(0,\ldots,h'-1\)，符号相反。位移只在 \(x\) 轴，故 \(r\ge1\) 时常数乘子的 Fourier 系数消失，余下 \(-C_r\) 的 Gram 权几乎处处严格为正。非零线性组合的三角多项式不能几乎处处为零，故行列式的矩表示严格正。对角项只在号序比较时抵消。式 (B) 的常数可取
\[
 \min\left\{4\int v(1-v)^2\,d\nu,\quad
 2\int v(1-v^2)/(1+v)^2\,d\nu\right\}>0 .
\]
第二项因偶 \(d\ge2\) 时 \(1-v^d\ge1-v^2\)，奇 \(d\) 时 \(1+v^d\ge1\)。

另有几何证明 \(D_{\rm alt}\ge1/36\)，独立于 TW1。设 \(K\) 是 \(2d\) 个流 \(J_{a,j}\) 的单色 Gram 阵。给实系数 \(t_{a,j}\)，置 \(J=\sum t_{a,j} J_{a,j}\)，用 \(L\) 表示仅在两条外侧纵线的私键上取相应 \(t_{a,j}\) 的一链。以 \(\mathrm d\) 表示格外差。各私键无共面，每根恰有六个邻面，因此
\[
 \|t\|^2=\langle J,L\rangle
 =\langle \mathrm dG_4J,\mathrm dL\rangle
 \le \langle J,G_4J\rangle^{1/2}\sqrt6\,\|t\| .
\]
等号用 \(\mathrm d^*J=0\) 及 Hodge 恒等式。A6 保证有限闭流的 \(G_4J\in\ell^2\)。因此 \(K\succeq I/6\)。取 \(B=\bigoplus_a\sigma_a\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)\)，叉积的任一分量就是两个独立颜色的双线性型。于是
\[
 2E_d(\sigma)=\operatorname{Tr}(KBKB^*)\ge\|B\|_{\rm HS}^2/36=2d/36 .
\]
取交替号序再除以 \(2d\) 即得。反向换片将 \(Y_\pm\) 变成 \(Y_\mp^{-1}\)，故带颜色的两步核是 \(K_+ K_+^*\)。用 \(N\) 偶及 \(2m<N\) 可直接沿 L12 展开正矩权。满周先删末两步，奇长删末一步，弦距均值变化 \(O(\beta^{-1})\)。

有限核对另用有理数 \(v=1/4,2/3,9/10\)，逐一枚举 \(1\le d\le9\) 的 3066 个参数与号序组合，逐个核验交替能量公式和 \(4v(1-v)^2\) 的邻对罚项。取 \(d=11\)，横距 \((1,1),(1,2),(3,4)\) 各检查 132 张私键相邻面互异。以上核对均通过。

## 2　盒子信息与矩极限

外层图包含 \(B_l^+\setminus B_l\) 上的整张连通外壳。每个有外层边的内顶点都在盒边界，且有相邻外壳点。保留的两端横键在此图中。每张接触放开键的作用面所用其它键均在扩大一层的盒中。因而给其余所有键的条件核只读外层。分盒后相邻两个扩大盒即使重叠，交集也只含保留键。

用外层树路 \(H\) 闭合以后，矩阵 \(U\) 只读全树的根圈。令 \(\mathcal L\) 是外层原键信息，\(T\) 是外层非根顶点的树运输，\(Y\) 是外层非树边的缩放对数。逐顶点点规平均给 \(T\) 与所有根圈独立。精确地，若 \(W_H=D_i(H)\otimes\overline{D_i(H)}\)，则
\[
 E[U^{\rm raw}\mid\mathcal L]=E[U\mid Y] W_H,\qquad
 \mathcal L=\sigma(Y,T)\quad\text{模零测集}.
\]
这里 Joint 只用于无条件的固定盒根圈向量，未把紧邻的外层当成远场。每条根圈有唯一非树边，故满足满秩条件。

记根圈坐标联合律为 \(\rho_\beta\)，极限高斯为 \(\gamma\)，给多项式 \(p\) 置 \(g(y)=E_\gamma[p\mid Y=y]\)。高斯回归使 \(g\) 为多项式。由总变差与两律的高阶矩，
\[
 \big\|E_{\rho_\beta}[p\mid Y]-g(Y)\big\|_{L^1(\rho_\beta)}
 \le \int |p-g(Y)|\,d|\rho_\beta-\gamma|\longrightarrow0 .
\]
条件矩之积也可处理，将收敛与 Jensen 给的高阶矩界插值到 \(L^2\)，再作 Cauchy。展开时放大的是 \((U-I)R_\beta\)。单态列恰为 \(\beta\,\operatorname{vec}(D_i(G_\sigma G_{-\sigma}^{-1})-I)/\sqrt{N_i}\)，故只剩二次叉积。其余列的一阶流包含闭合路 \(-H\)。这给 \(S_\beta=S(Y)+o_{L^1}(1)\)，右边的 \(Y\) 按当前原律取值。

## 3　最大奇异值损失与截断

共同流减去任一外层圈流后仍保留每步两根外侧纵键。\(G_4\succeq I/16\) 已足以给 \(\tau\ge l/16\)。共同表示在 \(Q\) 上的最小 Casimir 为 \(8\)。设 \(a_\beta,b_\beta,C_\beta\) 分别是 \(S_\beta\) 的 \(00,0Q,QQ\) 块，\(t_\beta=\beta^2(1-m_\beta^2)\)。有 \(0\le t_\beta\le a_\beta=O_P(1)\)。以趋一概率 \(C_\beta\succeq lI/4\) 且 \(t_\beta<\beta l/4\)，于是
\[
 t_\beta=a_\beta-b_\beta(C_\beta-t_\beta I/\beta)^{-1}b_\beta^* .
\]
逆矩阵中去掉 \(t_\beta I/\beta\) 只产生 \(o_P(1)\)。由此得到 (F)，最后的 \(1/2\) 来自 \(1+m_\beta\to2\)。

外层投影界 (G) 的壳层平方和由 \(\sum_{r\gtrsim s_a}r^3 r^{-8}=O(s_a^{-4})\) 给出，截断差分项在过渡环带同阶。余高斯与外层独立，协方差保留颜色单位阵，二次叉积条件中心为零，且与所有剩余线性项正交。因此 Schur 补消不掉 \(Z(W_R)\)。由 \(\sum_a s_a^{-2}=O(1)\) 得误差常数与 \(l\) 无关。固定 \(l\) 后 (E) 的测试函数在非负半轴连续有界，无需对增长盒假定矩收敛。

## 4　整段与满周

分盒条件独立后，比较因子 \(b_B=\exp[-(4c_iE_l(\sigma_B)-C_*)_+/\beta^2]\) 满足
\[
 (m_{\beta,B}-b_B)_+
 \le \beta^{-2}\big(4c_iE_l(\sigma_B)-C_*-\beta^2(1-m_{\beta,B})\big)_+ .
\]
故乘积误差可直接求和。每个切口的跨项和至多 \(2\sum r\delta_r\)，删步数 \(O(d/l+l)\)。先固定 \(l\)，再过 \(\beta\) 极限，最后 \(l\to\infty\)。

满周同步前缀时，弦距恒等式是 \(E|G_\sigma-G_{-\sigma}|^2=2(1-q_1)\)。分为固定 \(l\) 小段后，\(m=\lfloor A\beta\rfloor\) 的总替换均值误差上极限为 \(O(A/\sqrt l)\)。给全部非私键，前缀与后缀仍各用自己的私键，同步旋转保持 \(Q\)。TW1 的单步中心平均给 \(r_2(6\beta)^m\to e^{-2A/3}\)。先取固定 \(A\) 的替换极限，再让 \(A\to\infty\)。同步共轭使联合对角块与单态投影对易，故只剩 \(q_i\Omega\Omega^*\)。反演所乘因子为 \(N_i^2\)，投影的矩阵系数为 \(\chi_i(xy^{-1})/N_i\)，恰与相对反演一致。

最后 \(d/(1+6\beta)^2\to u/36>0\)。TW9 的单列首段由 \(N_i^2 e^{-c(u)c_i}\) 控制，中段和远段分别有 \(O((1+6\beta)^3 e^{-cd})\) 与 \(O((1+6\beta)^3 2^{-d/2})\) 上界。联合双列与相对单列均可一致截断。无需把细条件核的第二奇异值估计传给原场平均矩阵。
