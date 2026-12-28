# 附核　依赖原场的面插入与较小的周期条件

本页专核 [FIELD](../physical-bend104/FIELD.md)、[FILTER](../physical-bend104/FILTER.md)、[FRAME](../physical-bend104/FRAME.md)、[COMPARE](../physical-bend104/COMPARE.md) 和 [SYMBOL](../physical-bend104/SYMBOL.md)。沿用这些页的原场、坐标树及记号。此处 \(B_p=\epsilon^{-1}\pi U_p^o\) 是原面搬至根后的读数，\(\epsilon=\beta^{-1/2}\)。它与[固定盒皮](README.md)的确定背景含义不同。

**结论。** 在给定群、表示、试表固定、四周期均为偶数的条件下，(3) 的二阶矩和联合高斯极限、(4) 的替换、(5) 的响应公式仍成立于
\[
              \epsilon R^4\le1,\qquad \min_a L_a/R\to\infty.       \tag{I}
\]
这包括原稿的范围。可先在每盒取时间真空。下文使用 [单面矩](../../2026-12-12/variance69/TRANSFER.md) 及 [FILTER (6)–(10)](../physical-bend104/FILTER.md)，这些有限格局部估计在 (I) 下原样成立。没有采用对全周期的谱隙假设。

投影版本的均值对一般紧连通群也恰为零。根处同时共轭不变性使其均值落在中心。对中心色，任何搬运和附加点规变都不改变单面投影配对。沿该面的一轴反射再平移可将其送到同一面的逆，至多相差共轭，故期望为零。对小图内的 (4)，中心投影按局部乘法对数逐项相消，图外置零的规则也保留共轭不变性。

## 1　只需一次镜面差

令 \(U_R\) 为所有单取向、各边长至多 \(R\) 的轴向矩形 \(\mathcal R\) 的
\[
        \left\|R^{-4}\sum_{p\in\mathcal R} B_p\right\|_p
\]
上确界。将根置于矩形低角，所有矩形沿相同坐标顺序建树。可取任一固定 \(p\ge2\)，非偶阶可由较大偶阶取得。由单面矩 \(U_R\le C_p\)。

取 \(z=R^{-4}1_{\mathcal R}\)。沿面内一轴用 \(h\asymp R\) 的错开平移，令两矩形面中心的中面过站点。给定这一切口和对径切口的切向边，两个半圆独立同律，反射改变相应面的取向。把两边都搬到镜面同一点，只改动 \(O(R^2)\) 张面。单面矩和换路界使总 \(L^p\) 误差至多 \(C_p\epsilon R^2\)。两份条件独立同律向量 \(V,V'\) 满足
\(\|V\|_p\le(3/2)\|V+V'\|_p\)，由两次条件 Jensen 得到。换回共同坐标树后有
\[
 \|\langle z,B\rangle\|_p
 \le \tfrac32\|\langle z-\tau_h z,B\rangle\|_p+C_p\epsilon R^2.      \tag{II}
\]

设 \(M=A R\)，\(A\) 为稍后选定的大整数，\(w=z-\tau_hz\)，
\(g_M,r_M\) 为 [FILTER (9)](../physical-bend104/FILTER.md) 的核。在该页 (10) 取 \(\eta=d^*(g_M*w)\)。由 \(\|\nabla g_M\|_1\le CM\) 得
\[
 \|d\eta\|_2\le C R^{-2},\quad \|\eta\|_\infty\le CM R^{-4},\quad
 \|d\eta\|_1+\|\eta\|_1+\|d(g_M*w)\|_1\le CM .
\]
故 (10) 前两项的 \(L^p\) 范数合计至多
\(C_p(R^{-2}+\sqrt{\epsilon M^3R^{-4}}+\epsilon M^2)\le C_{p,A}R^{-2}\)。

最后一项记 \(u=r_M*w\)。利用一次平移差和 (9)，
\[
 \|\nabla_0\nabla_1\nabla_2\nabla_3 u\|_\infty\le C h M^{-9},
                  \quad {\rm diam}(\operatorname{supp}u)\le CM .
\]
四次望远镜可把它写成边长 \(O(M)\) 的矩形指示线性组合，系数绝对值和至多 \(Ch M^{-5}\)。每个矩形再分成至多 \(C(M/R)^4\) 个边长 \(\le R\) 的矩形。把每份移到自己的低角根，原路径与新路径的差由 \(C_p\epsilon M^2\) 支付。对向量值读数，各份共同的正交搬运不改变范数。由此
\[
    \|\langle u,B\rangle\|_p
       \le C(h/M)(U_R+C_p\epsilon M^2).
\]
乘 \(U_R\) 的常数与 \(A\) 无关。代入 (II)，取固定 \(A\) 充分大使 \(U_R\) 系数小于 \(1/2\)，得到 \(U_R\le C_p R^{-2}\)。所有盒只需是 \(R\) 的固定倍数，(I) 足以保证嵌入。对一般光滑权按同样的矩形分解，便得 [FILTER (11)、(12)](../physical-bend104/FILTER.md)。

## 2　任意确定系数及树边

对任一支撑在固定倍数 \(R\) 盒内的确定二形式 \(v\)，有
\[
                       \|\langle v,B\rangle\|_p\le C_p\|v\|_2.      \tag{III}
\]
在 FILTER (10) 取 \(M=R\)。用 \(\|\nabla g_R\|_2\le C\)，
\(\|\eta\|_\infty\le C\|v\|_2\)，\(\|d\eta\|_1\le CR^2\|v\|_2\)，并有
\(\|\eta\|_1+\|d(g_R*v)\|_1\le CR\|v\|_1\)。前两项由 (6)–(8) 控制为
\(C_p[(1+\sqrt{\epsilon R^3})\|v\|_2+\epsilon R^2\|v\|_1]\)。
把末项的 \(r_R\) 卷到 \(B\) 上，用 §1 得 \(C_pR^{-2}\|v\|_1\)。由支撑体积得 (III)。各盒换根造成的 \(O_{L^p}(\epsilon R^2\|v\|_1)\) 在同一上界内。

坐标树边对数 \(\alpha=\epsilon^{-1}\log U^o\) 在树枝上为零，故严格有 \(\alpha=\mathcal H d\alpha\)，其中 \(\mathcal H\) 取 [FRAME §1](../physical-bend104/FRAME.md) 的带向线段公式，应用于任意二形式时也沿同一公式定义。每行至多三段，总长 \(O(R)\)。以该页 (13) 的初步 \(O_{L^p}(\epsilon R^2)\) 误差及 (III) 得 \(\|\alpha_e\|_p\le C_p(\sqrt R+\epsilon R^3)\le C_p\sqrt R\)。再作一次乘积 Taylor 展开即有
\[
   \|d\alpha-B\|_{p,\infty}\le C_p\epsilon R,\qquad
   \|\alpha-\mathcal H B\|_{p,\infty}\le C_p\epsilon R^2 .            \tag{IV}
\]
初步小图的越界概率可用任意固定高阶单面矩控制。任一 \(O(R)\) 盒内至多 \(O(R^4)\) 根边，最粗 \(\epsilon R\le R^{-3}\) 已足以在截断后支付任意固定次数的 \(\epsilon^{-1}\) 及 \(R\) 因子。

由 (III) 直接得 [FRAME (15)](../physical-bend104/FRAME.md) 的单边和矩形部分和界，核系数二范数分别为 \(O(1)\)、\(O(R^3)\)。由 (IV) 得 \(A'-A=O_{L^p}(\epsilon R^2)\)，且 (14) 仍成立。原构造的 \(\theta=\phi-\sqrt{\xi}Z\) 有
\(\|\theta\|_{p,\infty}\le C_p R^{3/2}\)，
\(\|d\theta\|_{p,\infty}\le C_p\sqrt R\)。
在 \(\epsilon^{-1}\log(e^{\epsilon\theta_x}e^{\epsilon\alpha_e}e^{-\epsilon\theta_y})\) 中，令 \(\theta_y=\theta_x+d\theta_e\)。当 \(\alpha_e=d\theta_e=0\) 时整式恒为零，故减去线性项的局部余量至多
\[
 C\epsilon(|\alpha_e|+|d\theta_e|)
              (|\theta_x|+|\alpha_e|+|d\theta_e|).
\]
一次对 \((\alpha_e,d\theta_e)\) 的线段积分即可得到此界。因此 (16) 的误差可取 \(O_{L^p}(\epsilon R^2)\)。四边括号按 \(\sum|w_R|\le CR^2\) 累积，总误差 \(O_{L^p}(\epsilon R^4)\le C_p\)。平滑余量 \(L\) 的交叉仍按四次分部，代价 \(CR^4R^{-7}R^3=O(1)\)。因此 [FRAME (17)](../physical-bend104/FRAME.md) 保持原结论。特别地，四个定向速度的线性项逐场由 \(d^*w_R=0\) 消失。

## 3　带一条树路的二次型

下面估计 [COMPARE](../physical-bend104/COMPARE.md) 分部积分中的首误差。用 \(x,y\) 兼记位置、面方向、颜色。考虑实矩阵 \(M\)，其每行支撑在有界条坐标线段上，系数绝对值至多 \(C(1+|x-i|)^{-2}\)，支撑直径 \(O(R)\)，其中 \(i\) 是固定位置。由计数
\[
 \sum_{xy}|M_{xy}|\le CR^3,\qquad
           \|M\|_{\rm HS}^2\le CR\log(2R).
\]
令 \(Q=\sum M_{xy}B_x B_y\)。则对任意固定 \(p\)
\[
                          \|Q\|_p\le C_p R^2.                       \tag{V}
\]

为证此，取 \(\eta_x=d^*(g_R*\delta_x)\)，\(D_x=D_{\eta_x}\) 为 [FILTER (7)](../physical-bend104/FILTER.md) 的无散度向量场。因 \(\|\eta_x\|_1\le CR,\|\eta_x\|_\infty\le C\)，由 (6)、(7)、(10) 和 §1，
\[
 D_x(\beta S)=B_x+O_{L^p}(R^{-2}),\qquad
 D_x B_u=P_{ux}+O_{L^p}(\epsilon R),\quad P_{ux}=(d\eta_x)_u .
\]
二阶差核给 \(|P_{ux}|\le C(1+|u-x|)^{-4}\)，从而每一列二范数有界。每行的坐标线段上该核绝对值和也有界，故
\(\sum_{xy}|M_{xy}P_{yx}|\le CR^2\)。
又由 (III) 对 \(D_xQ\) 的两个线性主项分别用二范数，得到
\[
 \|D_xQ\|_p
 \le C_p\big(\|M\|_{\rm HS}\|P_{\cdot x}\|_2+
                   \epsilon R\sum |M_{uv}|\big)
 \le C_p(\sqrt{R\log(2R)}+1).
\]
取偶数 \(p\ge2\)。在 \(E Q^p=\sum M_{xy}E[B_x B_y Q^{p-1}]\) 中，将首个 \(B_x\) 换成 \(D_x(\beta S)\) 并分部。替换误差至多 \(C_pR\|Q\|_p^{p-1}\)。作用于 \(B_y\) 的导数用上述坐标线核和及 \(\epsilon R\sum|M_{xy}|\le C\)。作用于 \(Q^{p-1}\) 的导数用 Hölder。合计
\[
 \|Q\|_p^p\le C_p R^2\|Q\|_p^{p-1}
              +C_p R^3(1+\sqrt{R\log(2R)})\|Q\|_p^{p-2}.
\]
解二次不等式得 (V)。此处无须把沿路诸面当作独立变量。

## 4　整表比较的误差

现令 \(\eta_i=g_R*\delta_i\) 作用于一根边一种颜色，\(A_i=\langle d\eta_i,B\rangle\)，
\(C_{ij}=\langle d\eta_i,d\eta_j\rangle\)。保留 [COMPARE (18)](../physical-bend104/COMPARE.md) 的 \(E_i,E_{ij}\)。在 (I) 下可用
\[
 \sup_i\|E_i\|_p\le C_p\epsilon R^2,\qquad
 \sup_{ij}\|E_{ij}\|_p\le C_p\epsilon R^2,\qquad
 \sup_j\sum_i\|E_{ij}\|_p\le C_p\epsilon R^4 .                       \tag{VI}
\]
给出首尾两项的证明。求 \(D_{\eta_i}(\beta S)\) 时，若送回速度的路径读了本边，绕单个邻面改路，偏差为 \(O_{L^p}(\epsilon)\) 乘相应系数，求和花费 \(O_{L^p}(\epsilon R^2)\)。余下各次插入都在树规中经至多三根边的前缀运输。精确公式为此搬运后的速度与 \(B_p\) 的有符号配对。零次项给 \(A_i\)。伴随运输的一次项是 \(\epsilon\) 乘有向前缀边 \(\alpha_e\) 的交换子。由 (IV) 二次以上运输余项为 \(O_{L^p}(\epsilon^2 R)\) 乘系数，\(\sum|\eta_i|\le CR^2\)。以 \(\mathcal H B\) 代替 \(\alpha_e\) 再付 \(O_{L^p}(\epsilon^2 R^4)\)。于是一次修正仅余固定有限个 \(\epsilon Q\)，每个 \(Q\) 正是 §3 的类型。它的行指标是面 \(p\)，列是前缀边的树路线段，系数由距面一步的 \(g_R\) 给出。用 (V) 即得第一项。

最后一项重读 FILTER (7) 的逐面估计。对固定原面，四条直接插入的误差至多 \(C_p\epsilon R\) 乘这些边上的 \(|\eta_i|\)。根路径导数的误差至多 \(C_p\epsilon\) 乘整条 \(O(R)\) 路径上的 \(|\eta_i|\) 之和。对任一固定边 \(e\)，\(\sum_i|\eta_i(e)|\le CR^2\)。故面误差按 \(i\) 求和至多 \(C_p\epsilon R^3\)，再乘 \(\|d\eta_j\|_1\le CR\) 即得。中间一项直接由 (7) 得到。

## 5　二矩与联合极限

沿用 [COMPARE (19)](../physical-bend104/COMPARE.md) 的插值 \(a(t)\) 和任一固定实线性组合 \(W(a(t))\)。记 \(H=\sup_{0\le t\le1}\|W(a(t))\|_2\)，它在每个有限格上有限。固定阶矩下 \(\|\partial_iW\|_p\le C_p R^{-2}\)，\(|\partial_{ij}W|\le CR^{-2}\) 且只在近邻非零。取 \(F=W^2\)。一次导数项用 (VI) 首界，二次导数的两份一阶导数乘积用列和界，含 \(W\partial_{ij}W\) 的稀疏项用逐项界。对任意插值子区间积分后，
\[
 |E W(a(t))^2-E W(a(0))^2|\le C\epsilon R^4(1+H).
\]
由 [SYMBOL](../physical-bend104/SYMBOL.md) 高斯端二矩 \(O(\log(2R))\)，故 \(H^2\le C\log(2R)+C(1+H)\)，即 \(H\le C\sqrt{\log(2R)}\)。误差为 \(O(\sqrt{\log(2R)})\)。对于特征函数取 \(F=\exp(i b W/\sqrt{\log R})\)，同一计算给 \(O_b(\epsilon R^4/\sqrt{\log R})=o(1)\)。

高斯端核的角平均也可直接核对。两张表共享纵向噪声时 \(u=\sqrt{\xi\xi'}\)。在二形式上，\(P=I+(u-1)\theta\theta^{\mathsf t}\) 的外平方没有秩一平方项，两个线性项的球均值各给 \((u-1)/4\)。故均值为 \((1+u)/2\) 倍单位算子。再乘 \(S^3\) 面积因子 \(1/(8\pi^2)\) 和色收缩 \(\kappa(c,c')\)，得到 (3)。[SYMBOL (22)、(23)](../physical-bend104/SYMBOL.md) 的错位核误差是 \(O(\log(2+|x|)/(1+|x|)^5)\)，四维可和。白化二次型的谱范数 \(O(1)\)，高阶累积量经归一后趋零。与上述比较及 §2 的 \(O_{L^2}(1)\) 残差合并即得 (I) 下的联合结论。

对插入 \(\exp(-t w_R c)V_p^\xi\)，**未归一权重**的对数一阶导数是 \(X_R^\xi\)，负对数积分的一阶导数是 \(-E X_R^\xi\)。二阶恰为接触项减方差。接触项的误差在乘 \(\beta\) 后为 \(O(1)\)，仍须保持格上的 \(\|w_R\|_2^2\)。若两表分别用独立纵向噪声，交叉的 \(u\) 变为零。这项对照表明可调系数取决于所选读数。即使 (I) 放宽，也只覆盖微观宽度，不能替代固定物理尺度的热圆估计。
