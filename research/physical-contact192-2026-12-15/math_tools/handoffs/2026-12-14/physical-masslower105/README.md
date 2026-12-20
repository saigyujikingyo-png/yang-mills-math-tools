# 第 105 轮　单个普通短圆的原作用、压强与热秩增长

本卷给出同一张实表上的必要约束和几种充分条件。原面作用的闭合方程见 [CURVATURE (75)–(82)](CURVATURE.md)，一次积分检验见 [SUM (83)–(89)](SUM.md)，长期检验见 [TRIANGLE (65)–(74)](TRIANGLE.md)。所有冷端验收都还是条件。没有在实际四维运行上得到共同正质量隙。

## 可直接读的量

固定物理长度 \(u_0>0\)，记 \(u=u_0e^x\)，空间 \(u^3\)。三个普通时长为 \(u/2,3u/4,u\)。写 \(Z_t=Z(tu/2;u^3)\)，保留整个 Gauss 迹，计全部重数。令
\[
 X=Z_1^2/Z_2,\qquad Q=\frac{Z_{3/2}^2}{Z_1 Z_2},\quad
 \delta=1-Q,\quad U=X\delta,\quad
 A_0(Y)=\int_0^Y \delta(x)\,dx .
\]
共同体积项和该空间的首根都精确相消。只看一只普通短圆也能读出它们。以两张对径片的联合密度的逐点平方根为算子核 \(A\)，有
\(X=1/\operatorname{Tr}A^4,\ Q=X(\operatorname{Tr}A^3)^2\)。核定义在完整片上，数据压缩一般会损失所需信息。

在同一原格上令 \(n a\to u_0/2,\ V=(2n)^3\)，裸参数统一用 \(B_{N,p}-c_G x,\ c_G=11C_A/(24\pi^2)>0\)。取短臂中点一个顶点的四条正向出边，令 \(L\) 为四份六邻面价总和的平均。给定两片后短臂内部的 Wilson 律与另一臂长度无关。于是
\[
   C=c_G nV(\mathbb E_{3/2}L-\mathbb E_1 L),\qquad
   I=(c_G nV)^2\operatorname{Cov}_1(L,\vartheta L),\qquad
   (\log(X/Q))'=-3C .
\]
\(\vartheta\) 是关于两片的反射。\(I\) 也可用单层空间平均。单一正 Casimir 时 \(C\) 恰是**短圆减较长圆**的星形邻域力平方差乘正系数，面价则取**较长圆减短圆**。多 Casimir 或分支群须用 [LOCAL (11)](LOCAL.md) 的双线性型和零 Casimir 修正。上式是逐格恒等式，实表上 \(C\) 的含义是 [PROJECTION (17)](PROJECTION.md) 的弱极限。所有该类前缀均先固定有限 \(Y\)，细格与大盒按原限序取出，最后才放大 \(Y\)。

## 只看时间二差的原作用

写 \(C=C_{3/2}\)，\(C_2\) 则把较长圆取为 \(u\)。将短圆核 \(A\) 和归一化的 \(A^2\) 互相正交投影。两个余项各自给出一只正的密度算子。对应的原作用差为
\[
   \eta_0=\frac Q\delta(2C_{3/2}-C_2),\qquad
   \eta_1=\frac{2Q C_{3/2}-C_2}{\delta}.
\]
两条实尺度方程闭合为
\[
       (Q X^{-1/4})'=\tfrac32 X^{-1/4}\delta\eta_0,\qquad
       \big((4Q-3)/X\big)'=6X^{-1}\delta\eta_1 .
\]
若从某处起 \(\eta_0\ge0\) 且 \(\int^\infty\eta_0=\infty\)，则所有指定支撑相有共同正隙。允许反号的条件见 [CURVATURE §4](CURVATURE.md)。在现有热端前提下确有 \(\eta_0>0,\eta_1<0\) 于充分小的盒上。

将两条方程的右端分别从小盒端积分至 \(x\)，记结果为 \(R,P\)。原函数在小盒端消失，故有 \(R=Q X^{-1/4},\ P=(4Q-3)/X\)。[SUM (87)](SUM.md) 给一个固定尺度的检验
\[
       0<R^4-P\le 2^{-316}R^{60}
       \quad\Longrightarrow\quad
       \delta\le 2^{-159}X^{-7}
       \quad\Longrightarrow\quad
       \Delta_\xi\ge\frac3{2^{19}u}
\]
对全部指定支撑相成立。中间的三时长条件可直接使用，免读小盒导数与作用积分。

## 若原指定支撑相没有共同正隙

沿用 [第 85 轮的共同压强](../../2026-12-12/physical-thermal85/PRESSURE.md)、[有序根比较](../../2026-12-12/physical-thermal85/ROOTS.md)、[矩形换轴](../../2026-12-12/physical-thermal85/RECTANGLES.md)、[第 103 轮的方形比较](../physical-extremal103/README.md) 和 [第 89 轮 LINEAR](../../2026-12-13/physical-seed89/LINEAR.md)、[原相接口](../physical-roofaudit100/BRIDGE.md) 的全部上游前提。原作用的解释另用 [第 91 轮同裸位移律](../../2026-12-13/physical-renorm91/SCALING.md)。在这些前提下，若各指定相下端的下确界为零，则下列各项都必须成立。

1. **不读热秩的下界**为
   \[
          A_0(Y)\ge\frac{\log\log Y}{2895\log 30}-O(1).
   \]
   \(\delta\) 总在 \([0,1)\)。这条只需 [TRIANGLE §1–2](TRIANGLE.md)、[RECORD §1](RECORD.md) 和第 89 轮单点反推，不需第 104 轮整数收缩。\(Y\) 本身是物理长度的对数。

2. **乘热秩后的代价**满足
   \[
          \liminf_{Y\to\infty}\frac{\log Y}{Y}\int_0^Y U\ge 2^{-151}.
   \]
   [有限区间条件 (70)](TRIANGLE.md) 允许只在一段上验收，不需要预给热秩上端。证明在整个有限区间作一个相同的辅助体积减法，用冷却后的熵将所有近方盒的配分锁在同一整数附近，再按 [BLOCKS (52)](BLOCKS.md) 消掉前部的两个阶次，误差逐步乘 \(9/10\)。最后回到原压强与原相接口。

3. **一次原作用的有符号检验**为
   \[
   \lim_{\rm orig}\sup_{0\le z\le Y}\int_0^z
     (\theta\delta_{\rm raw}-3C_{\rm raw})\,dx
        \ge \log Y+\left(\frac{\theta}{2895\log30}-1\right)\log\log Y-O_\theta(1)
   \]
   对每个固定 \(\theta>0\) 成立。特别取 \(\theta=10000\)，沿一列上控为 \(\log Y+O(1)\) 即足以反推共同隙。积分保留每个前缀中的符号。

4. **分离协方差的检验**中，令
   \[
      J_0(Y)=\underline{\lim}\int_0^Y I_{\rm raw}/Q_{\rm raw}.
   \]
   若某列 \(Y\to\infty\) 有 \(A_0(Y)=O(\log Y)\)，在该列上必有
   \[
          3\sqrt{A_0(Y)J_0(Y)}\ge\log Y-\log\log Y-O(1).
   \]
   可将 \(J_0\) 换成更小的实表投影量 \(\int_0^Y C^2/\delta\)，其中 \(C\) 先作平均再平方。无需知道反射协方差的接触项，见 [TRIANGLE §5](TRIANGLE.md)。

## 证明与旁路

| 文件 | 用途 |
|---|---|
| [CUBE (1)–(7)](CUBE.md) | 用 \(D=Z_1Z_3/Z_2^2-1\) 得任意热秩的压强上端 \(u^4P(\infty,u,u,u)\le1764\log(1+\sqrt{XD})\)。三次伸轴均在较短时刻估计高能尾。 |
| [LOCAL (8)–(15)](LOCAL.md) | 普通短圆的内积、局部原作用与 Haar 分部。平方误差给压强的积分上端。 |
| [PROJECTION (16)–(25)](PROJECTION.md) | 已有形状条件下，全部时长可辨的响应范数等于有序无量纲能量速度的热方差，且有统一上端。在第 104 轮小盒导数输入下另得实际热端主系数。 |
| [GRID (26)–(32)](GRID.md)、[DISSIPATION (33)–(36)](DISSIPATION.md) | 这两页改用时间单位 \(u/3\)。每个晚处二进区间任选一个合格点即够。局部作用版用热秩跨整数的代价。 |
| [ENDPOINT (37)–(42)](ENDPOINT.md)、[AVERAGE (43)–(45)](AVERAGE.md) | 回到时间 \(u/2\)。立方配分对数满足 \(F'=4(F-H)\)，其中 \(H\) 是时间 \(u\) 的热熵。移动平均也给第 104 轮的整数收敛，采用该轮全部条件。 |
| [BLOCKS (46)–(52)](BLOCKS.md)、[RESPONSE (53)–(56)](RESPONSE.md) | 一个有限区间上的完整反推，及可有符号相消的原作用代价。此路直接回传 LINEAR，免用第 104 轮的整数定理。 |
| [RECORD (57)–(64)](RECORD.md) | 对达到新热秩所需的截断误差作下估，作用差用 \(t=2\)。 |
| [TRIANGLE (65)–(74)](TRIANGLE.md) | 只计较近三时长 \(1,3/2,2\)，作用差只需 \(t=3/2\)。给出单片对径读数、原作用和协方差三类检验。 |
| [CURVATURE (75)–(82)](CURVATURE.md) | 同一短圆的两个正余项密度、闭合导数、力平方时间二差和小盒端的相反符号。 |
| [SUM (83)–(89)](SUM.md) | 两个累计原作用的四次上界、一次检验，以及上界取等极限中的共同整数。 |

## 已付和未付的动力学输入

采用 [同群折叠](../physical-bend104/FOLD.md)、[导数回传](../physical-bend104/RETURN.md) 及 [小盒稿的纸面条件](../physical-firstaudit104/README.md)，\(h=\log(1/u)\to\infty\) 时 \(h C\to d_G/6\)，方向是放大时 \(H_{3/2}=\log(X/Q)\) 下降。用多个时长分辨原作用时，先对每组有限有理时间取热端，再取组的上确界，得到 [PROJECTION (23)](PROJECTION.md) 的条件方差。\(d_G=3\) 时其系数 \(J_3>0.04103\)。这些结论依赖上游原表存在和短盒展开。

冷端仍缺长期约束。若尺度不变的热表有 \(Q<1\)，则 \(C=0\) 且 \(A_0\) 线性增长。即使 \(I>0\) 也可令所有热响应都为零，见 [LOCAL §5](LOCAL.md) 的正转移共轭例。小盒严格下降与非零冷端可以共存，见同轮 [FORK](../physical-irfork105/FORK.md)。这些例子检验推理方向，不满足原单一 Wilson 面作用的全部假设。

从项目根运行

~~~sh
python3 -I -B math_tools/handoffs/2026-12-14/physical-masslower105/check.py
~~~

只用 Python 3 标准库，不写文件。脚本核对压强和各次伸盒常数、有限段收缩、热秩增长系数、三时长方差、\(1+1\) 维 \(S_3\) Wilson 有限格的 25 个 Gram 项与 5 个局部响应、基本 \(SU(2)\) 条件单边的 100 项 Ward 递推，并以有理区间核验 \(J_3\) 下界。有限群和单边算例仅用于核对恒等式。程序没有模拟四维生产格，也没有验证连续提取或冷端动力学条件。
