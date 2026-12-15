# 原 Wilson 作用上的局部门槛和全算子比较

固定 [HARDY](HARDY.md) 的群、给定表示及颜色内积。
四维周期格每根轴至少三步，原测度为
\[
  d\mu=Z^{-1} e^{-\beta S}\prod_e dU_e,\qquad
  S=\sum_p (1-\Re\operatorname{Tr} U_p/q),\qquad \beta\ge1.
\]
每张几何面只在作用中计一次。允许任意一组自由边 \(J\)，其余先按任意给定值固定，以下用相应的真条件律。
唯一几何条件是每根 \(e\in J\) 可预选 \(3\le m\le6\) 张不同的邻面，它们与 \(e\) 相对的平行边
\(e_1,\ldots,e_m\) 也属于 \(J\)。可逐边取不同 \(m\)。完整四维周期可用六张。
固定两张空间端片后的整条桥，时间边可用六张，空间边至少可用四张空间面。
只更新内部空间片、连全部时间键也固定时也可用这四张。

令 \(P_{ej}\) 为以 \(e\) 的起点为基点、第一步沿 \(e\) 正向走的相应面环积，
\(L_e,K_e\) 为 [HARDY (N1)](HARDY.md) 中以这些 \(P_{ej}\) 代入的矩阵。
在真条件律上取正扩散
\[
 D_e=\beta^{-1/2}\nabla_e,\qquad
 A=\sum_{e\in J} D_e^*D_e=-\beta^{-1}\Delta_J+\nabla_J S\cdot\nabla_J .
\]
将切向量记在起点，\(X_e=\dot U_e U_e^{-1}\)。下列三个非负算子以光滑函数上的二次型闭包定义，
\[
 \begin{split}
  M_\eta &=\sum_e D_e^* K_e(K_e+\eta \beta^{-1}I)^{-1}D_e,\qquad \eta>0,\\
  M_{\rm raw}&=\sum_e D_e^* K_e D_e,\qquad
  C_{\rm all}=\sum_{p,x\in p}(C_{p,x}D)^*(C_{p,x}D).
 \end{split}
\]
\(C_{p,x}\) 对**同一张**面环的矩阵在基点 \(x\) 作左乘速度微分，冻结边速度置零。此处求和含每张面的四个基点。
换向只给正交因子，作用及测度均不随之改变。有限图上各型均是有限个光滑一阶实导数的平方和，
可闭，常数在核内，对实标量截断不增，故相应半群为保 \(\mu\) 的自伴 Markov 半群。
面对角所用 \(M_\eta\) 可用下文 (N6) 分解成光滑平方和，故不需要对零本征值取不光滑平方根。

**结论。** 对真实条件律的全部 \(L^2\) 读数，常数与体积、\(\beta\)、冻结值一致，
\[
 \boxed{\begin{aligned}
  \frac{A}{1+\eta(h_0+h_1 A)} &\preceq M_\eta\preceq A,\\
  \frac{A}{h_0+h_1 A} &\preceq \beta M_{\rm raw}
                    \preceq 4\beta C_{\rm all},\qquad C_{\rm all}\preceq 96 A .
 \end{aligned}}                                                      \tag{N5}
\]
算子序按二次型理解。基本 \(SU(2)\) 统一用 \(m\) 张面时可取
\[
 u_m=\frac{m-1}{2(m-2)^2},\qquad
 h_1=u_m,\quad h_0=(24+9m)u_m+\frac{2m}{(m-2)\beta}.
\]
六张时为 \(5/32\) 和 \(195/16+3/\beta\)，四张时为 \(3/8\) 和 \(45/2+4/\beta\)。
一般群只需 \(h_0,h_1<\infty\)。如群不连通，扩散不能跨分支，此处的零谱投影自动保留这些信息。

## 1　只用真实面环的两个基点

对相邻基点 \(x,y\) 及第一步 \(e=(x,y)\)，写环为 \(U_e V\)，循环移位后为 \(V U_e\)。
两种导数相减，余下三边完全消去，
\[
 C_{p,x}X-\operatorname{Ad}U_e\, C_{p,y}X
       =(I-\operatorname{Ad}P_{ej})X_e,\qquad
 K_e(K_e+\eta\beta^{-1}I)^{-1}
       =L_e^*(L_e L_e^*+\eta\beta^{-1}I)^{-1}L_e .                  \tag{N6}
\]
第二式由奇异值分解得到。因此 \(M_\eta\) 只用两基点面导数之差及一个至多 \(6\dim G\) 的实对称逆。
对每张面，每个基点在相邻两边的差中至多出现两次，第一式给 \(M_{\rm raw}\preceq4 C_{\rm all}\)。
每个单基点导数的平方至多为四边平方和的四倍，每边最多六面，故 \(C_{\rm all}\preceq96A\)。
若只取一个固定基点的 \(C_p\)，不能以此证明 (N5) 的下端。对此另见 [单基点](CUBE.md)。

## 2　三根以上平行边上的 Hardy 估计

固定除 \(e_1,\ldots,e_m\) 外的全部原边，**包括 \(e\) 本身**。
各 \(P_{ej}\) 由一条私有的 \(e_j\) 经左右乘及取逆得到。因而积 Haar 仍是积 Haar，
各方向导数长度保持。真实条件密度 \(\rho\) 仍按全部接触面给出，并未断言条件独立。
对 \(Z\) 的各分量应用 (N1) 于 \(Z\sqrt\rho\)。对任一被用的坐标集 \(I\)，有
\[
 \int |\nabla_I(Z\sqrt\rho)|^2
 =\int \left(|\nabla_I Z|^2+\left[\frac\beta2\Delta_I S
                 -\frac{\beta^2}4|\nabla_I S|^2\right]|Z|^2\right)\rho .
\]
由每边只在至多六张面内，\(\Delta_I S\le C_G|I|\)。取完外部平均便得
\[
  E\langle Z,K_e^{-1}Z\rangle
       \le c_1 E\sum_{j=1}^m|\nabla_{e_j}Z|^2+
                     (c_2\beta+c_3)E|Z|^2 .                        \tag{N7}
\]
基本 \(SU(2)\) 中，单边 Laplace 作用于面价至多为 \(3\)，故每边上端 \(18\)。
使用 (N2) 前的单项估计，每次可先固定其 \(g_i\)，只对其余 \(m-1\) 根平行边按真条件密度
积分。于是 \(c_1=u_m,\ c_2=9m u_m,\ c_3=2m/(m-2)\)。

## 3　对偶消去导数损失

取光滑 \(v\)，在 (N7) 代 \(Z=D_e v\)，对 \(e\) 求和。所有
\((e,e_j)\) 均为不同的有序边对，其混合二阶导数计入全 Hessian 平方且不重算。
积分 Bochner 等式给
\[
 \|Av\|^2=\beta^{-2}E|\nabla_J^2 v|^2
      +E\langle Dv,(\beta^{-1}\operatorname{Ric}+\nabla_J^2 S) Dv\rangle .
\]
各因子取双不变度量，Ricci 非负。由每面四边和紧性，\(\nabla_J^2 S\succeq-C_G I\)。
基本 \(SU(2)\) 中，单面沿测地线二阶绝对值至多四个速率之和的平方，
每边至多六面，故取 \(24\)。因此
\[
 \boxed{\quad \beta^{-1}E\sum_e\langle D_e v,K_e^{-1}D_e v\rangle
       \le h_0\langle v,A v\rangle+h_1\|A v\|^2 .\quad}             \tag{N8}
\]
左端无需选小场、舍弃坏团或作低秩修正。给任意光滑 \(f\)，以 \(M_\eta\) 的局部矩阵及其逆作 Cauchy，
\[
 |\langle f,A v\rangle|^2
   \le \langle f,M_\eta f\rangle
       \langle v,A[1+\eta(h_0+h_1 A)]v\rangle .
\]
取 \(v=[1+\eta(h_0+h_1 A)]^{-1}f\)，消去相同因子。用 \(\beta K_e\) 及其逆同理。
\(A\) 在固定条件的紧乘积上是椭圆算子，可先取有限本征展开或对光滑输入用光滑预解式。
在左侧有界函数演算，闭包后得到 (N5)。条件核可对任意外部概率再取直积分。

## 4　时间和低谱

对 \(t>0\) 记 \(Q_t(X)=tX/(1+tX)\)。正算子的逆序给
\[
 \begin{split}
  [1+\eta\max(h_0,h_1/t)]^{-1}\,Q_t(A)
       &\preceq Q_t(M_\eta)\preceq Q_t(A),\\
  [\max(h_0,1+h_1/t)]^{-1}\,Q_t(A)
       &\preceq Q_t(\beta M_{\rm raw}) .                           \tag{N9}
 \end{split}
\]
例如首行下端在 \(A=x\) 的谱上比较分母 \(1+\eta h_0+(t+\eta h_1)x\) 与 \(1+t x\)。
故 \(M_\eta\) 与 \(A\) 核相同，且任何 \(t\ge1\) 的预解式亏量在 \(\eta\downarrow0\) 时
对全体积、所有桥端、所有读数作相对一致逼近。标量不等式
\(x/(1+x)\le 1-e^{-x}\le 2x/(1+x)\)
也给半群亏量的双边固定倍数比较。若需半群本身的算子范数逼近，可将
\(z\mapsto e^{1-1/z},\ 0\mapsto0\) 在 \([0,1]\) 上一致多项式逼近，代入各自
\((1+tX)^{-1}\)。逐项望远镜及 (N9) 给误差随 \(\eta\to0\) 一致消失。

在有限格，若 \(N_X(u)\) 计 \((0,u]\) 中谱投影的维数，则
\[
 N_A(u)\le N_{M_\eta}(u)
    \le N_A\left(\frac{(1+\eta h_0)u}{1-\eta h_1 u}\right),
                   \qquad 0<u<(\eta h_1)^{-1}.                    \tag{N10}
\]
由共同核上的正交补及极小极大即可。没有假定 \(M_\eta\) 的整个半群迹类。
这些比较适用十月 \(\beta\asymp\log(1/a)\)，也适用任意其它 \(\beta\ge1\)。
若只用未经归一的 \(M_{\rm raw}\)，(N9) 下行支付的是 \(\beta t\) 的人工时长。

**与目标的区别。** (N8) 控制的是三张以上真实面构成的退化度量。
它不把 \(\nabla_J^2 S\) 置为正定，也不给 \(A\) 在 \(a^2\) 尺度的下端。
[开桥](BRIDGE.md) 说明如何直接用于原对数热迹。
