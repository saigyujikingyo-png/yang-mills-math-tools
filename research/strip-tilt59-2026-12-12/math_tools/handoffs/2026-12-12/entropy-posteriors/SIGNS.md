# 从普通原场产生符号，直接检验三维计数条件

本节把[两片熵不等式 (11)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/af18cdde175647541ebc8c4ebacf5e808d2e5ec9/research/entropy-innovation-2026-12-12/math_tools/handoffs/2026-12-12/entropy-innovation/PROOF.md)的额外前提化为普通原场上的观察试验。目标是去掉对罕见全同号外场的依赖。只在一个空间层放标记，时间差词本身占用固定的物理时间带。

## 1. 有界词、同一两片和辅助读数

在固定的原周期、格距及裸参数上，令 \(\Omega\) 包含完整原路径，也可连同从它按一个共同正核生成的一份粗层配置。令 \(V_i\in[-1,1]\) 为 \(M\) 个有界实读数。允许不同位置有依赖。第一种用法直接取原格的 \(U_i=V_i\)。第二种取 \(U_i=E[V_i\mid\text{原路径}]\)。令 \(E\) 为前稿 (1) 的两片，取
\[
          F_i=E[U_i\mid E]/\sqrt D,\qquad D=E|E[U_i\mid E]|^2 .
\]
这里端片记号 \(E\) 与期望符号用位置区分。各 \(U_i\) 中心化并由平移得到，\(D>0\) 共用。给定 \(\Omega\)，独立生成两组读数
\[
 Y_i=F_i+\tau Z_i,\qquad
 \Pr(B_i=b\mid\Omega)=(1+\sqrt r\, b V_i)/2,\quad b=\pm1 .
 \tag{1}
\]
\(Z_i\) 是独立标准高斯，\(\tau>0,\ 0<r<1\)。\(r\) 是符号偏置的平方。\(Y\) 仅用于证明，实测只生成 \(B\)。

设
\[
 \nu={1\over M}\sum_i E\,\mathrm{Var}(F_i\mid Y_{<i}),\qquad
 Q_{<}(r)={1\over M}\sum_i E|E[V_i\mid B_{<i}]|^2,\qquad
 Q(r)={1\over M}\sum_i E|E[V_i\mid B]|^2.
\]
最后一项同时用了本位置和未来位置，对所有顺序都是上端。有
\[
 \boxed{\quad D(1-\nu)\le Q_{<}(r)+{1\over r\tau^2}
                         \le Q(r)+{1\over r\tau^2} .\quad}  \tag{2}
\]

证明。给定原两片，\(Y\) 对原场条件独立，故
\(\sqrt D\,E[F_i\mid Y_{<i}]=E[V_i\mid Y_{<i}]\)。
将后者的预测域扩大到 \(B_{<i},Y\)，再以原 \(B_{<i}\) 做正交分解。新添的平方为
\[
 E|E[V_i\mid B_{<i},Y]-E[V_i\mid B_{<i}]|^2
       \le(2/r)\,I(B_i;Y\mid B_{<i}) .
\]
这是对两个二点条件律用 Pinsker，二者均值差恰为方括号内的差乘 \(\sqrt r\)。链式求和得 \(I(B;Y)\le I(\Omega;Y)\le M/(2\tau^2)\)。末步以 \(N(0,\tau^2 I)\) 为参照并用 \(\sum E F_i^2=M\)。从而 (2) 成立。右边的 \(Q\) 与原两片具体在什么位置无关。

若 \(U_i=\sum_j c_j E[V_{ij}\mid\text{原路径}]\)，各 \(V_{ij}\) 保持上述有界性，则**每个词单独发符号**，不要求系数随格固定。用直和范数的三角不等式，
\[
      \sqrt{D(1-\nu)}\le\sum_j |c_j|
                  \sqrt{Q_j(r)+1/(r\tau^2)}.
 \tag{3}
\]
这里的 \(D,F,Y\) 都属于原组合，未把某个单词的分母代入组合。所需数量是每个位置的完整条件均值，不能由两点协方差的线性预测下端替代。

## 2. 有界粗层代理与支撑相

取[原有界代理第 5 节](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/2b672016df9d3f885dc0aa5091b8de0029455426/research/two-cut-gap-2026-12-12/math_tools/handoffs/2026-12-12/uv53/README.md)中一个固定粗层 \(k\) 和一组有限图上的有界连续词。\(SU(2)\) 可取单条闭走线的半迹，其他紧矩阵群用规范平均后的实、虚矩阵元多项式，先作固定缩放。按同一核的条件期望取得原格源，不把粗层律认作另一个 Wilson 律。两片几何仍用原细格。取固定时间差，另在三个空间方向各做一次固定平移差，所有格距均对齐。可以选充分小的固定 \(h=a_j\le1/8\) 作空间差。经 Lorentz 轨道与稠密性传递，正能窗不被这三个乘子删去，见[第 54 轮第 1 节](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/94234b23ef0afc8e517051a7aa1ead2fdede31cb/research/thermal-entropy-2026-12-12/math_tools/handoffs/2026-12-12/thermal-entropy/ENTROPY.md)。单差足以用于本稿的零强度估计。所有测量 \(Q_j\) 只用同一粗层同一空间层的 \(M=(R/2)^3\) 个平移。

在实际粗层律上计算 (1) 的符号预测。固定 \(R,k\) 后，原细格推送律按全变差收敛。给定有限个符号的分母至少 \([(1-\sqrt r)/2]^M\)，故每个 \(Q_j(r)\) 可先在固定 \(R\) 上取细化极限。该分母没有跨体积的统一常数。未构造粗层时也可以在原格上直接使用 (2)，但必须核实所用源在两个分离时距上的匹配。

## 3. 热熵幂、符号强度和物理结论

假定短圆 \(t_R\sim C\log R\)，同一群、同一原空间和裸参数，普通真空归一的热迹 \(Z\) 及 \(S_2(t)=2\log Z(t)-\log Z(2t)\) 满足
\[
      \liminf_R\liminf_{a\to0}\frac{\log(1+S_2(t_R))}{\log R}\le\delta .
\]
固定 \(0\le\rho<3-\delta\)。若每个所需的固定粗层词沿同一子列都能取
\(r_R\to0,\ -\log r_R/\log R\to\rho\)，且 \(Q_j(r_R)\to0\)，则
\[
                   \boxed{\quad\Delta_\xi\ge(3-\delta-\rho)/C.\quad}
 \tag{4}
\]
所覆盖的每个相分别适用。若各词强度不同，在有限组合中取最小值；降强度只需给原符号再独立翻转，故不会提高 \(Q_j\)。

证明。若某支撑相低于右端，取 \(\Delta_\xi<g<(3-\delta-\rho)/C\)。原代理在固定分离距 \(0,4\) 留正余量。选一个有界实组合使所有充分大 \(R\) 及其充分细格、对每个固定大物理 \(A\) 均有 \(D\ge q_*e^{-2gA}\)，有限组系数绝对和有固定上端。仍先固定 \(A\) 再取两极限。令 \(\tau^2=(\log R)/r_R\)，所以 \(1/(r_R\tau^2)=1/\log R\)。由 (3) 得 \(\bar\nu\to1\)。选
\[
                   Cg+\rho<\gamma<3-\delta ,
          \qquad \epsilon^2=R^{-\gamma}.
\]
在前稿 (10) 中 \(\mathcal I/\log R\to\gamma-\rho\)，因为 \(\epsilon^2\tau^2\to0\)，\(D\) 下端在固定 \(A\) 时为常数。前稿 (11) 的时间费用除 \(\log R\) 后可通过小 \(\zeta\) 和大而固定的 \(A\) 压至严格小于 \(\gamma-\rho\)。故 \(\log Z(t_R)\ge c R^{3-\gamma}\log R\)，矛盾。与此前相同，秩尾只在固定 \(R\) 先细化时丢去。

首选 \(r_R=1/\log R\)，此时 \(\rho=0\)。若只能对 \(r_R=R^{-\rho}\) 做到，且 \(\rho<2\delta\)，则在旧判据也适用的 \(0\le\delta<1\) 内能提高其数值。对于 \(1\le\delta<3\)，新条件仍允许正数。这里的热熵幂上端与新符号预测上端都尚未在实际连续格族支付。

## 4. 反向信号

固定满足热熵预算的子列，若出现违反 (4) 的低窗，则有一个固定词沿进一步子列保留 \(Q_j(r_R)\ge c>0\)。这个结论也可直接从 (3) 和前稿 (11) 算出带 \(q_*\) 的常数。它表示每个位置所获偏置信息趋零时，合起来仍能从同一张空间表恢复正比例的信号。在[积分核查](SUSCEPTIBILITY.md)中，这会迫使后验平方协方差和的平均值至少达到 \(c/r_R\)，即使零强度的相同平方和小于 \(1.001\)。实际要排除的是这个随观察改变的效应。
