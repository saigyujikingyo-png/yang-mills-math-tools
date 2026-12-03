# 同时交换长短圆的两端片并平移

采用主控 [thermal-return 固定稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/91cfbddfe82773e841d9646e6a78745022d98023/research/thermal-return-2026-12-03/math_tools/handoffs/2026-12-03/thermal-return/AFFINITY.md)的原空间、普通周期、同一裸耦合、同一末端规范投影。时间 t 和 N 均为偶格，\(0<t<N\)。这里不要求短热圆接近纯态。

## 同一有界读数

取 \(f_j=T^{j/2}/\sqrt{Z_j}\)，端片对 \(z=(x,y)\)，\(gz=(x,U_g y)\) 仅平移第二张片。令
\[
 H_g=\langle f_t,U_g f_N\rangle=\frac{Z_{(N+t)/2}(g)}{\sqrt{Z_t Z_N}},
 \quad \Lambda_g=1-H_g^2,\quad D=1-H_0^2,\quad \delta_N(g)=1-Z_N(g)/Z_N.
\]
\(0<H_g\le H_0\le1\) 来自原正核及平移的酉性与同谱迹。只在本节用 D 表示三圆亏量。

独立抽一条真实 t 圆和一条真实 N 圆，分别给相对端片 z,w。两种接法在相同四端坐标的密度为
\[
 P(z,w)=f_t(z)^2 f_N(w)^2,\quad Q(z,w)=f_t(g^{-1}w)^2 f_N(gz)^2 .
\]
换标是 \((z,w)\mapsto(g^{-1}w,gz)\) 的保 Haar 对合。每个长度留在自己的内场，故一共四个物理半圆，长短两组的自由度可以不同。沿每组各自的两端目标改权，内部空间边和时间边全部可动，反向按真实伴随倒走。若另选框架须计入换元并恢复原端片标签。两种完整配分同为 \(Z_t Z_N\)。正反路径亲和度不超过 \(\int\sqrt{PQ}=H_g^2\)。这次已经用了两圆，不要再把亲和度平方一次。

公平换标后保持真实完整状态。固定同一位移、四端坐标、完整起点和共用框架，各臂条件独立分叉，置换分支时保持每臂的长度和端点顺序。先把四臂的有符号功求和，再对总功取有符号后验 \(d=-X\tanh(\ell/2)\)。单次路径的平均费用是 \(E\Phi(d)\)，\(\Phi(d)=1-\sqrt{1-d^2}\)。按[四臂置换证明](../seam-resolvent/WILSON.md)对后验平均再取 \(\Phi\)，记为 \(S_{\times,g}\)。给定端片，后验均值为标签条件均值，故
\[
       D\le\Lambda_g\le E S_{\times,g}\le E\Phi(d).                  \tag{1}
\]
四端固定指共同参数坐标；端片上的实际作用随接法改变。不可把原短圆两份副本的旧数字放入不同长度实验。

## 带动量的精确比较

将时间和空间平移同时对角化。记热权 \(p_i=\gamma_N(i), q_i=\gamma_t(i)\)，\(c_i=\Re\chi_i(g)\)。则
\(H_g=\sum\sqrt{p_i q_i}\,c_i\)。用 \(c_i\le(1+c_i)/2\) 和 Cauchy，
\[
 H_g^2\le\sum_i p_i ((1+c_i)/2)^2\le1-\delta_N(g)/2 .
\]
交换 p,q 同样成立。反向用单位向量 \(f_t,f_N,U_gf_N\) 间的球面角距离，得
\[
 \max\{D,\delta_N(g)/2,\delta_t(g)/2\}\le\Lambda_g
 \le \big(\sqrt D+\sqrt{\delta_N(g)(2-\delta_N(g))}\big)^2
 \le3(D+\delta_N(g)).                                                \tag{2}
\]
若两段角度和超过半圆周角的一半，两个正弦的和已经至少一。单个固定物理轴移若有 \(\Lambda_g\le Q^{-b+o(1)}\)，\(b>0\)，上游式 (19) 给 \(\Delta\ge[b+\min(3,3b/2)]/C\)。若 D 与动量项的幂次相差较大，分开估仍可能更有利。

## 对很多位移只估一个平均

在固定物理步距的粗群 \(G=(\mathbb Z/Q)^3\) 上事先选择任意移位概率 \(\mu\)。取 \(L=\sum_g\mu(g)\Lambda_g\)，\(J=\sum_g\mu(g)^2\)。一次样本只须按 \(\mu\) 随机取一个 g，全体分支共用。以相同分布取平均，令 \(\widehat\mu(\chi)=\sum_g\mu(g)\chi(g)\)，则
\[
 1-L=\sum_g\mu(g)H_g^2\le\sum_g\mu(g)H_g
 \le\left(\sum_i p_i|\widehat\mu(\chi_i)|^2\right)^{1/2}.
\]
取 \(\mathcal A=\{\chi:|\widehat\mu(\chi)|\ge1/2\}\)。由 Parseval 与上式，
\[
 |\mathcal A|\le4Q^3J,\quad
 w=\gamma_N(\mathcal A^c)\le\tfrac43(2L-L^2)\le8L/3,\quad D\le L.       \tag{3}
\]
若在全粗群均匀抽样，甚至 \(w\le L\)。确实写 \(a_c=\sum_{\chi_i=c}\sqrt{p_i q_i}\)，则 \(1-L=\sum_c a_c^2\le\sum_c p_c q_c\le p_0\)，因为 \(p_c=\gamma_N(c)\le p_0\) 由各平移配分非负和 Fourier 反演得到。这里下标 0 是零字符，保留其中的全部热态。

**条件推论。** 按[上游式 (18)](../thermal-return/AFFINITY.md) 的四词、热端截取、固定正分离和支撑相假设，先细化再取物理边长，\(at\sim C\log Q\)。若
\[
                L=o(1),\qquad LJ\le Q^{-\eta+o(1)},\quad \eta>0 ,
\]
则同一局域谱的 \(\Delta\ge\eta/C\)。可用 (1) 的路径期望上端替代 L。证明中将 (3) 与 \(\mathcal K=O(Q^{-3}),\mathcal F=O(1)\) 代入上游，固定 \(0<\epsilon<E\) 的谱权上端成为
\(O(\sqrt L)+O(e^{atE/2}\sqrt{LJ})\)，在 \(E<\eta/C\) 时消失。这里使用的是相同热圆上的有向能差和四词，未假定能差的反向项逐格为零。

因此若在 \(Q^\alpha\) 个不同粗群位移上均匀抽样，只要平均真实亏量趋零便给 \(\alpha/C\)；全粗群对应 \(3/C\)。若另有 \(L\le Q^{-b+o(1)}\)，则给 \((b+\alpha)/C\)。这是**足够条件**。真实阵列上尚无这一平均的渐近上端。全群时，零字符的热权须趋于一，条件可能相当强。

[正循环矩阵复算](merge.json)含闭式的两端片积分、平移、非均匀支撑大小及高度简并的近冻结对照。在同一特征基上 D 可很小而均匀平移的 L 很大。该反例只区分两种统计量。
