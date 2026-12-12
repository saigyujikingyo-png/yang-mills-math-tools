# 第 55 轮　Wilson 切口梯度在原格上能看到哪些场

四维 Wilson 的短时间噪声给出了一个局部极限问题。用高斯切口函数的梯度平方作权，平移一条边到原点。即使函数随面积及截止一起变，任何不超过格距量级的总噪声代价，在无限细格坐标的极限中也只能看到很特殊的经典场。本文证明这些场的作用量在空间中如何分布。文中格步从未与物理长度混用。

## 1　主结论

采用[原双切口](math_tools/handoffs/2026-12-12/seam-order/NECESSITY.md)，先固定物理周期 \(R\) 和传播长度 \(A\)，再取细格距 \(a\to0\)。以下暂以 \(S=\sum_p(1-\operatorname{Re}U_p)\) 表示不含 \(\beta\) 的作用，群为基本 \(SU(2)\)，半迹约定。给定两条切口上配对的和 \(w=X+Y\)，标准高斯 \(\xi\)，取任意有界函数
\[
 h(w)=E_\xi H(\sqrt\beta\, w+\xi),\qquad
 \|H\|_\infty\le C,\qquad
 E\,\operatorname{Var}_\xi H(\sqrt\beta\, w+\xi)\le Ca .
\]
允许复值，方差用模平方。将每条空间边及所在时间切口移到第零层原点，按
\[
               {1\over a\beta}\,|\partial_e h(w)|^2
\]
乘以原 Wilson 律，对边求和。此为总质量有界的有限测度。若一阶费用太小，极限允许为零。每个弱极限几乎处处满足以下条件。

* [有限替换](math_tools/handoffs/2026-12-12/curvature54/FORCE.md)给原四维驻点方程，总作用不超过 \(12\pi^2/11\)，两条时间半臂是同一个钉扎问题的极小解。改变切口要付和变量差的半平方。没有钉扎时[四维壳重填](math_tools/handoffs/2026-12-12/shell-extension/CONE.md)足以证明平坦，该项适用于一般紧矩阵群。
* 定义六个开路差 \(F_{ij}(x)=U_i(x)U_j(x+i)-U_j(x)U_i(x+j)\)，\(u(x)=|F(x)|\)，则 \(\sum u^2=2S\)。任何非平坦根有 \(\sup u>10^{-10}\)。[独立审计](math_tools/handoffs/2026-12-12/shell-audit55/README.md)进一步给出 \(10^{-7}/\sqrt 6\) 的下限。若在没有切口限制的有限作用非平坦驻点列中 \(\sup u\to0\)，则 \(\liminf S\ge 2\pi^2\)。后一个结论有两条证明，分别见[局部放大](math_tools/handoffs/2026-12-12/shell-extension/BUBBLE.md)与[格点权法](math_tools/handoffs/2026-12-12/shell-audit55/WEIGHT.md)。没有用非平坦驻点必具有整数拓扑荷的假设。
* 令 \(\mathcal C=\{u\ge5\cdot10^{-11}\}\)。其大小至多 \(2S/(5\cdot10^{-11})^2\)。对非平坦根它非空。所有核心到切口的时间距离有共同的有限上端，核心之间的空间距离可任意大。若 \(r(x)\) 是到这些核心的格点欧氏距离，则存在与场无关的有限 \(C_0\)，使
\[
 u(x)\le C_0(1+r(x))^{-4},\qquad
 \sum_{r(x)\ge b}u(x)^2\le C_0(1+b)^{-4}.
\]
  证明先用[环带紧性](math_tools/handoffs/2026-12-12/shell-extension/NECK.md)得出 \(r^2u\to0\) 及作用的紧性。再用[Maxwell 极限](math_tools/handoffs/2026-12-12/shell-audit55/MAXWELL.md)或[多尺度估计](math_tools/handoffs/2026-12-12/curvature-extra55/TAIL.md)取得近四次衰减，最后用[定量调和逼近](math_tools/handoffs/2026-12-12/shell-audit55/ENDPOINT.md)消除指数损失。除时间位置上端需要有限替换条件外，衰减证明适用于所有 \(S\le M<2\pi^2\) 的四维格点驻点，峰值截断按 \(M\) 选。
* [半臂磁力和面角](math_tools/handoffs/2026-12-12/curvature54/ANGLE.md)保留时间的方向。合用[跨缝立方体](math_tools/handoffs/2026-12-12/curvature-extra55/PAIR.md)可知全格至多有两张面角达到或超过 \(\pi-1/100\)。若有两张，它们须跨缝且共享一条时间边，空间方向垂直。[八邻居矩阵](math_tools/handoffs/2026-12-12/curvature-extra55/STAR.md)在任一驻点上不改变三次项主系数，也无需把相邻点的曲率模长视作相同。

有界源、多位置表和裁剪以前的量词见[原物理极限](math_tools/handoffs/2026-12-12/seam-order/DENSITY.md)与[来源核对](math_tools/handoffs/2026-12-12/shell-extension/SOURCES.md)。允许先固定每个 \(A,R\) 的常数。对事先改变的物理体积、真实量子场的每张切片、无权 Gibbs 分布的总作用均未断言上述尾界。

## 2　证明能带到哪里

[四片条件积分](math_tools/handoffs/2026-12-12/curvature54/COMPRESSION.md)允许同时把大量边的差变量压掉，代价只用单边前四阶平方。全片的一阶损失比较有趋于一的常数。试图再用任意点态曲率下界和固定有限维修正会遇到[原格负方向](math_tools/handoffs/2026-12-12/curvature54/NEGATIVE.md)。该项发生在概率趋一的事件上，负方向随场选取。它不能否证积分后的谱估计。

本轮的极小化论证也保留必要限制。一个原格链接为 \(-1\)，其余全为 \(1\) 时是一阶驻点，作用为 12，单边改变即可减小作用。把“驻点”换成“任意有限改动的极小场”会错误地排除它。另有有限圆的均匀磁通可有比 \(2\pi^2\) 更低的作用。它的空间和时间尺度与本文无限格假设不同。

余下的动力学难点有两个。首先要控制仍可能钉在原两片上的有限核心及真实传递的贡献。其次，即使每个局部弱极限都平坦，集体长波仍能有很小的代价。这一层需要给原来的有界读数证明在固定物理长度下有共同的正损失或足够小的例外维数。没有得到该统一估计，也没有从经典作用阈值推得量子质量隙。

## 3　复算

发布包根目录运行下面的入口。脚本只需 Python 标准库，单项核对的内容见各目录说明。

~~~sh
python3 -B replay-all.py
~~~

工作区可分别运行下列脚本。

~~~sh
cd math_tools/handoffs/2026-12-12
python3 -B shell-extension/check.py
python3 -B curvature54/check.py
python3 -B curvature54/force_check.py
python3 -B curvature-extra55/check.py
python3 -B curvature-extra55/pair_check.py
python3 -B shell-audit55/check.py
~~~

主脚本在 \(4^4\) 格上分别用非交换、平坦和中心反例做整四元数计算，逐项核对曲率、端点、Hodge 恒等式、投影常数及插值余量。其余入口覆盖条件权、作用与几何边界、离散算子和单壳几何。极限、紧性与积分不等式均由正文论证，不在有限核验的范围内。
