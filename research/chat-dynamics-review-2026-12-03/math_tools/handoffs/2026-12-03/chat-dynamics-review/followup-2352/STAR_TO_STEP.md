# 从全部面迹的切向得分到固定物理时间损失

输入冻结：2026-12-03 23:52:04 UTC。整理于 2026-12-04 UTC。

**性质：这是对三个上游包的条件组合与显式成本预算，不是质量间隙证明。** 四臂切场及其常数来自 [STAR](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/1e59238356907f24bf07adcb818929eeb8799218/research/trace-star-2026-12-03/math_tools/handoffs/2026-12-03/trace-star/STAR.md)；交替得分定价来自 [PRICE](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/cd7ef2164a38262058fd1603d562dbc63474b4f2/research/net-time-2026-12-03/math_tools/handoffs/2026-12-03/net-time/PRICE.md)；粗步判据来自 [net-step](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/660a0073367f7b90f165d92e3e223367b1960f4a/research/net-step-2026-12-03/math_tools/handoffs/2026-12-03/net-step/README.md)。本文新增的工作是核实三者使用同一种合法得分，明确全部联合旧信息的范围，给出可直接代入的空间覆盖成本，并列出会使连接失效的接口。

## 1. 共同对象和条件

在同一纯 SU(2) 普通 Wilson 时间真空中工作，空间有限周期各至少8，或在保持同一 DLR、平稳性、转移与局部恒等式的无限空间极限中工作。物理转移满足 $0\le P\le I$。有限热圆只能先做带绕圈修正的独立版本，不能直接使用下列无限时间交替和。

令 $\mathcal B=\sigma(\text{中央所有空间基本面半迹})$。这是全部联合可测信息，不限于单面函数的加性闭包。对固定四臂星和简单六环 $g$，STAR 给全局多项式场 $V$，使每张中央基本面 $B_p$ 都满足 $VB_p=0$，且 $\operatorname{div}_{\mathrm{Haar}}V=0$。取

\[
a_g=(Vg)V,\qquad
S_g=-\rho^{-1}\operatorname{div}(\rho a_g)
=-V^2g-\beta(Vg)\sum_{\text{两侧时间面}}VB_p.
\]

这里 $\rho$ 是原 Wilson 的局部条件密度，不需要配分函数。$S_g$ 是完整双臂得分；$V$ 本身的 Haar 散度为零，不能把它和 $a_g$ 的加权散度混淆。

积分分部给出 $E[S_g\mid\text{全场除四条活动中央空间边}]=0$。对由所有中央基本面和全部非中央空间链接生成的 $\mathcal A_{\rm path}$，亦有 $E[S_g\mid\mathcal A_{\rm path}]=0$。

令有限得分列映射为 $S$，$Y=E[S\mid X_0]$，其中 $X_0$ 为完整中央切片。由于 $\mathcal B\subset\sigma(X_0)\cap\mathcal A_{\rm path}$，

\[
E[Y\mid\mathcal B]=0.                                                   \tag{1}
\]

一般不能推出 $E[Y\mid\mathcal A_{\rm path}]=0$，因为后者还读其他时间层。$S$ 的路径支架有限，$Y$ 的中央条件像却未必局域。下文成本始终由 $S$ 计算，不要求 $Y$ 有有限支架。

## 2. 为什么它能接交替时间定价

完整 $S_0$ 只读时层 $-1,0,1$ 及相连时间边。对任何合法切片函数 $f$，逐星条件均值为零给出

\[
E[S_0^*f(X_i)]={\bf1}_{i=0}Y^*f,
\qquad G_i=E[S_0^*S_i]=0\quad (|i|\ge2).                              \tag{2}
\]

这里是普通双侧时间真空，所有列间带符号交叉均保留。对得分和切片函数取同一个长度 $n$ 的归一交替和，联合 Gram 的得分块趋于

\[
B_\pi=G_0-G_1-G_1^*,
\]

函数块的谱乘子为

\[
1+\frac2n\sum_{j=1}^{n-1}(n-j)(-x)^j
=\frac{1-x}{1+x}+\frac{2x(1-(-x)^n)}{n(1+x)^2},\quad 0\le x\le1.
\]

余项介于0和 $1/n$。联合正定性先在 $\ker(I-P)$ 上给 $Y\perp\ker(I-P)$，再在正谱截断上取对偶并单调放开，得到

\[
2Y^*(I-P)^{-1}Y-K\preceq B_\pi,\qquad K=Y^*Y.                       \tag{3}
\]

因此

\[
0\preceq Y^*P(I-P)^{-1}Y\preceq
J_*:=\tfrac12(B_\pi-K).                                              \tag{4}
\]

这一步没有假定物理质量隙，也没有将核上置零的伪逆偷当成全空间有界逆。

## 3. 一个显式、全空间覆盖而无需预除体积的成本

沿用 STAR 单个完整得分归一，单得分有

\[
|S_g|\le C_\beta:=96(15+4\beta).
\]

每个中心至多48个方向、每星至多132个简单六环。完全重复列先选择一个代表元合并，系数矩阵按代表元重新定义，不能又将代表列乘以重复次数。中心周期 $\ell^\infty$ 距离大于4时，$G_0$ 的对应交叉为零。每一行的可能非零数至多

\[
\chi=48\cdot9^3\cdot132=4\,618\,944.
\]

有限环面更精确的空间数是 $\prod_i\min(9,L_i)\le9^3$；$L_i=8$ 也合法。必须用周期距离，不能用未绕圈坐标差判零。由 Schur 行和界，

\[
G_0\preceq\chi C_\beta^2 I.
\]

平稳性和 Cauchy–Schwarz 给 $|u^*G_1u|\le u^*G_0u$，所以

\[
\boxed{\quad
J_*\preceq\tfrac32G_0-\tfrac12K
\preceq\tfrac32\chi C_\beta^2I.
\quad}                                                               \tag{5}
\]

这里没有空间体积或总列数因子。它是很保守的存在性预算，常数巨大；实际研究应优先保留测得或解析计算的 $G_0,G_1,K$，利用完整矩阵交叉缩小成本。体积一致的原系数成本也不自动成为晚态范数归一后的成本。

## 4. 固定物理步只要求线性额外预算

对整数 $b\ge1$，

\[
\frac{x^b}{1-x^b}\le\frac{x}{b(1-x)}\quad(0\le x<1)
\]

给出

\[
Y^*(I-P^b)^{-1}Y\preceq K+J_*/b.                                    \tag{6}
\]

设目标有限表为 $W$，$A=W^*W$、$E=Y^*W$，保留所有混合方向，允许 $A$ 奇异。对一个预先冻结的系数矩阵 $X$，要求

\[
R:=E^*X+X^*E-X^*KX\succeq\eta A,\quad0<\eta\le1,                    \tag{7}
\]

\[
X^*J_*X\preceq\alpha b A,\quad0\le\alpha<\infty.                    \tag{8}
\]

(7) 等价于 $\|Wp-YXp\|^2\le(1-\eta)\|Wp\|^2$ 对所有系数 $p$ 成立。由变分式，任意 $0\le t\le1$ 有

\[
W^*(I-P^b)W\succeq
2t\operatorname{Re}(E^*X)-t^2X^*(K+J_*/b)X.
\]

记 $u=1-\sqrt{1-\eta}$；(7) 给 $X^*KX\succeq u^2A$。因此右端至少为

\[
[t\eta+t(1-t)u^2-t^2\alpha]A.
\]

优化 $t$，得到上游 net-step 的明确常数

\[
\boxed{\ W^*(I-P^b)W\succeq\gamma(\eta,\alpha)A\ },
\]

\[
\gamma(\eta,\alpha)=
\begin{cases}
\eta-\alpha,&\alpha\le u(1-u),\\[2pt]
\dfrac{u^2}{u^2+\alpha},&\alpha>u(1-u).
\end{cases}                                                         \tag{9}
\]

用(5)，一个直接可验收的充分系数预算是

\[
\boxed{\quad X^*X\preceq\frac{2\alpha b}{3\chi C_\beta^2}\,A.\quad}    \tag{10}
\]

若另有同一匹配轨迹 $ba\to h>0$、$\beta=O(\log b)$，此预算允许相对系数平方为 $O(b/(\log b)^2)$。这不同于单边四路径工具的 $O(b/\log b)$；不能混用常数。这里只是条件尺度推论，并未证明真实晚态满足(7)、(8)或该耦合关系。

## 5. 如何接到谱底，哪里仍未付清

(9) 对一张有限表成立，不足以给源隙。可采用 [height-table/HEIGHT](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d2d141694a21e324c2a2597394e36ab5e9055151/research/height-table-2026-12-03/math_tools/handoffs/2026-12-03/height-table/HEIGHT.md) 的同源覆盖：同一非零源 $v_r=e^{-rH}v$，去真空，实际互异高度 $0<r_i\le L$、逐表 $\sum_i r_i\to\infty$，零附近范数至多幂增长。先把每个固定布局匹配到同一物理极限，再增长表。如果(7)、(8)在这些正确覆盖的表上具有同一 $\eta>0,\alpha<\infty$，且 $0<\gamma<1$，则

\[
1-e^{-hm}\ge\gamma,\qquad m\ge-h^{-1}\log(1-\gamma)>0.               \tag{11}
\]

$m$ 是该源能看见的谱底。推广为全物理谱仍须独立支付原 Ward 通道、同相和稠密源/支撑条件。

当前 STAR 给的是六环的静态条件方差与小耦合固定表响应。它没有给指定 Ward 晚态的(7)。小耦合三面立方体六环 H 在“每立方体六面系数之和为零”的源上会消失，零动量两取向总和之差是明确例子。必须先过这项源几何核检查，不能把 H 的 $\Theta((\beta/4)^8)$ 收益直接移给静止剪切。

## 6. 下一项应计算什么

在同一固定物理目标上，冻结源、去旧方式、星/环几何、反射约定和系数 $X$，共同取得 $A,E,K,G_0,G_1$，以原波 $A$ 为分母验收(7)、(8)。训练所得 $X$ 用独立留出数据或严格区间核验带号线性见证；不要在同一噪声矩阵上反复挑最小特征方向后直接报正号。

有一项容易使实验全无响应：完整双臂得分满足 $E[S_0^*f(X_j)]=0$（$j\ne0$），不能直接拿它乘未来原读数当 $Y^*P^jv$。响应要使用上游证明的单侧反射/倍过去臂表示或合法条件独立副本；定价仍使用完整双臂 $S$。条件平均后平方与完整得分平方也不是同一个成本。

针对 H 的静止剪切盲核，合理的下一轮符号搜索是：在正确立方表示与零动量投影后，计算六环响应矩阵的完整核；再让八边、十边及相邻立方体组合竞争填核。仍用切向场净化全部旧面迹，惩罚实际 $\chi(d)C_\beta(d)^2$ 和相对系数成本。尚未证明其中某族能成功。这是有验收标准的待研究构造，不是新定理。

## 7. 独立有限控制

`check.py` 仅使用 Python 标准库与有理数。它核查：AR 完整得分定价及非正交矩阵交叉；粗步收益与超线性成本反例；加性旧域和联合旧信息的差别；三环面切场加权散度的精确响应。它不检查真实 Wilson 采样、STAR 全部几何常数、无限维分析或连续极限。上游几何复算与阅读范围另列于 `trace_star/REPLAY.json` 和三份独立审阅。

这条连接给出了新的共同研究对象：**对全部旧面信息不可预测、能耦合真实晚态、且固定物理步成本可负担的一族切向得分。** 前两项中的“不可预测”与第三项的通用成本已有构造；真实晚态的共同响应仍是主缺口。
