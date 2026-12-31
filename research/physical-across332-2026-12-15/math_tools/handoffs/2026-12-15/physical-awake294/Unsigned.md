# 去掉管外符号的一段无条件下侧

使用 [Long LQ1–2](../physical-tube288/Long.md) 的普通四维周期基本表示 \(SU(2)\) Wilson 原场、粗网与 \(g=G_3(0)\)。\(P_Y\) 为原粗边表的边际，\(Q_Y\) 为独立 Haar。每个粗方环 \(i\) 的两条边长为 \(x_i,y_i=b+o(b)\)，误差对全表一致。本页只用原场真实矩形和乐，不给观测者其余变量。

**结论。** 对固定 \(0<\epsilon<1\)，若
\[
 1\ll\tau=b/\beta=o(\beta^{1/24}),\qquad
 \tau\le(1-\epsilon)\frac{d\log M}{12g},
 \tag{U1}
\]
则 \(\|P_Y-Q_Y\|_{\rm TV}\to1\)。顶点不交的 \(J\asymp M^d\) 个同向方环实部的**普通和**已经足够。上侧保持 LQ2 原来的全部范围。这里的附加限制只用于本页的无记录下侧。

## 1　换一份仅用于证明的条件记录

取 \(h=\lfloor\beta\rfloor,\ r=\lfloor\beta^{1/12}\rfloor\)，考虑边长 \(h\le x,y\le 2b\) 的一只坐标矩形，实际只需 \(x,y\in\{h,2h,x_i,y_i\}\)。取角部各 \(2r+4\) 步留在记录内，其余每步放开三维半宽 \(r\) 的全部平行纵键。对所选的全部顶点不交粗方环可以同时这样做，记记录为 \(\mathcal A\)。不同环的各活动管及其邻面互不接触，对每只环单独条件与共同条件给出的条件均值相同。这份辅助记录只用来分析观测的分布，和 LQ6 使用长端段的记录不同。

令 \(H(x,y)\) 为环积，定义
\[
 C=E[\Re H(x,y)\mid\mathcal A],\qquad
 \rho=\exp[-3g(x+y)/\beta],\qquad t=(x+y)/\beta .
\]
先证对 \(t=O(\beta^{1/24})\)
\[
 E(|C|/\rho-1)_+\le C_0 t\beta^{-1/12}.
 \tag{U2}
\]
以下常数与位置、周期、网格点数无关。单个截面下片横盒内所有单位横面的弦距不超过 \(\beta^{-5/12}\) 时，中心坐标树规下各内横边满足
\(|1-V_{ij}|\le C_1 r\beta^{-5/12}\)。一根单位步只需移过其后的至多两个坐标段。跨盒壁的面有 \(\phi_i\phi_j=0\)，不需此估计。按 [LQ3](../physical-tube288/Long.md) 的二阶变分，得分矩阵上端为
\[
 \beta\left[G_{D_r}(0,0)^{-1}+C_2 r^4\beta^{-5/12}\right]I
 \preceq \beta\left[g^{-1}+C_3\beta^{-1/12}\right]I .
\]
这里仅用了 \(|\phi|\le1\)、内横边数 \(O(r^3)\) 与 [Rows R3 后](../physical-tube288/Rows.md) 的 Dirichlet 核误差。故在好步上，基本表示的单步条件均值模长至多
\[
 (1+3(g-C_4\beta^{-1/12})/\beta)^{-1/2}
 \le \exp[-3g/(2\beta)+C_5\beta^{-13/12}].
\]
将全环 \(2(x+y)-O(r)\) 步相乘，在该环全部好时有 \(|C|/\rho\le \exp(C_6 t\beta^{-1/12})\)，其中 \(r/\beta\) 已吸收。[Local L1](../physical-tube288/Local.md) 是原面矩母函数估计，逐四个实分量取 Chernoff 再并集，故该环存在坏步的概率
\[
 \le C_7(x+y)r^3 \exp(-c\beta^{1/6}).
\]
乘 \(\rho^{-1}=e^{3gt}\) 仍比每个固定负幂小。坏步上用 \(|C|\le1\)，得 U2。只在指定一只环上取并集，没有对 \(M^d\) 份环取并集。

## 2　逐轴外推真实矩形的一阶矩

记
\[
 f(x,y)=\log E\Re H(x,y)+3g(x+y)/\beta,\qquad a=\beta^{-1/12}.
\]
在同一只有限格，固定 \(y\)，用长 \(y\) 的片内直路作 [Transport T2](../physical-tube288/Transport.md) 的 \(F\)。在 \(T,P\) 共同本征基中，\(E\Re H(x,y)\) 是非负权的 \(\lambda_m^{N-x}\lambda_n^x\) 之和。\(1\le x<N\) 时零本征值项消失，非零项正。只要一个内点正，其余内点也正。锚点正性见下，先对 \(y=h,2h\) 延展，再对每个 \(x\) 沿另一轴延展。由 Cauchy，\(f\) 在每个坐标上离散凸。这里用全部真实谱权和真实余弧投影，未假设两个方向共用一个谱分解。

由 U2，\(f(x,y)\le C_8 t a\)。另一方面，四个锚点 \(x,y\in\{h,2h\}\) 上 [Reset C1](../physical-tube288/Reset.md) 给
\[
 E\Re H(x,y)\ge \rho-O(a),\qquad f(x,y)\ge-C_9 a .
\]
C1 只在长边至多 \(2\beta\)、短边至少 \(h\) 的四个锚点调用，\(\rho\) 在这里有固定正下界，所需原周期至少 \(8h\) 已满足。取 \(X=x/h,\ Y=y/h\)。若 \(x\ge2h\)，逐轴外推为
\[
 \begin{split}
 f(x,2h)&\ge (X-1) f(2h,2h)-(X-2) f(h,2h)
              \ge -C_{10} X a,\\
 f(x,h)&\le C_{11} X a .
 \end{split}
\]
于是 \(x,y\ge2h\) 时
\[
 f(x,y)\ge (Y-1) f(x,2h)-(Y-2) f(x,h)\ge -C_{12}XY a .
 \tag{U3}
\]
取整长度使用两相邻锚点之间的割线斜率，无需整倍数。上界用于带负号的项。仅有 C1 的单侧下端不够外推。U3 也不需要给大矩形直接套用固定热时间估计。

## 3　消去条件记录

对选定的第 \(i\) 只环用 \(C_i,\rho_i\) 表示上述量。由 \(E C_i=E\Re H_i\)、U2–3 和实数恒等式 \(|u-1|=1-u+2(u-1)_+\)，
\[
 E|C_i/\rho_i-1|
 \le 1-e^{-C_{12}X_iY_i a}+2C_0 t_i a
 \le C_{13}\tau^2\beta^{-1/12}=o(1).
 \tag{U4}
\]
因此 \(R=\sum_i\rho_i\) 满足
\[
 E\left|R^{-1}\sum_i C_i-1\right|=o(1),\qquad
 R^2/J\ \ge J\exp[-(12g+o(1))\tau]\ \longrightarrow\ \infty .
\]
第一步以实际 \(\rho_i/R\) 加权，允许 \(o(b)/\beta\) 不趋零。给 \(\mathcal A\) 后，\(Z=\sum_i\Re H_i\) 条件独立求和，条件均值 \(\sum_i C_i\)，条件方差至多 \(J\)。在 \(Q_Y\) 下均值零、方差至多 \(J\)。用 \(Z>R/2\) 检验，原律错率至多
\(4C_{13}\tau^2\beta^{-1/12}+16J/R^2\)，比较律错率至多 \(4J/R^2\)。这给 U1。阈值 \(R/2\) 仅由预先已知的边长、\(\beta\) 和 \(g\) 算出。

## 4　长端段本身为何需要符号

在 LQ6 的原记录中保留半段 \(S\) 的长度 \(\ell\asymp\sqrt{b\beta}\)。给 \(S\) 以外全部原键，\(|C_i|=\alpha |\Re(ASB)|\)，其中 \(\alpha\in[0,1]\) 是四个条件均值模长之积，\(A,B\) 为固定单位四元数，\(S\) 此处亦指按序路积。[CQ4](../physical-tube288/Cycles.md) 给 \(S\) 的条件密度与一之差 \(q_S\le C e^{-c\sqrt{\tau}}\)。因此
\[
 |E C_i|\le q_S E\alpha,\qquad E|C_i|\ge(1-q_S)\frac4{3\pi}E\alpha .
\]
这里用了 Haar 的 \(\int|\Re h|dh=4/(3\pi)\)。LQ6 的绝对值下端本身不能给同阶有符号均值。该损失是次指数，不能据此否定无记录下侧。U3 付出的 \(XYa\) 在一般长边上可能发散，故 U1 之外本页不作结论。
