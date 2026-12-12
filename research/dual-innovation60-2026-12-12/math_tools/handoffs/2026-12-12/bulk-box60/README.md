# 自由盒 Coulomb 规与原面条件矩

在四维偶周期原 Wilson 律、\(\beta\asymp\log L\) 下，取固定紧连通矩阵群和忠实酉表示。记 \(\Pi\) 为到 Lie 代数的正交投影。这里的半径均为格步数。

1. 在任一固定倍的 \(\beta^\alpha\) 盒，\(0<\alpha<1/2\)，对任意固定 \(\epsilon>0\)，存在同一顶点框架使全部边到单位元距离至多 \(\beta^{-1/2+\epsilon}\)，失效概率小于任意固定逆幂。没有对指数体积的全部盒作联合断言。
2. 对任一原面 \(p\)，给定半宽 \(\lceil\sqrt\beta\rceil\) 的盒外原边，\(\beta\Pi(U_p-I)^{\otimes2}\) 的条件均值到 \(I_g/2\) 的每个固定矩范数至多 \(C_\epsilon\beta^{-1+\epsilon}\)。同样的精度适用于 \(\beta s(U_p)\) 到 \(g/4\)。半单群特征标的中心化条件均值为 \(O(\beta^{-2+\epsilon})\)。
3. 依据 [UNIFORM](../heat-variance59/UNIFORM.md) 的真实后验结果，对任意固定 \(\eta<2\)，在 \(N e^{-4ct}\le\beta^{2+\eta}\) 的原边热观测上，所有规范不变平方可积读数的后验预测平方和角梯度能量相对原方差一致趋零。原边子图需 \(N\ge L^{\epsilon_0}\)，\(\epsilon_0>0\) 固定。这个 \(t\) 是观测附加噪声时间。

## 证明索引

* [PROJECTION (159)–(161)](PROJECTION.md) 有限自由盒的反射核与原条件平方。最后一节核对直接延零会漏算的盒壁项。
* [GAUGE (162)–(170)](GAUGE.md) 小 Coulomb 规存在性、唯一性、逐边核导数、局部框架对齐和直段部分和。自由盒只用于求规范。
* [CUTOFF (171)–(182)](CUTOFF.md) 原边方向在盒内平滑截断，有限次修正之后给出作用、散度、导数和接触项界。
* [WINDOW (183)–(192)](WINDOW.md) 用 [PRODUCT (9)](../strip-tilt59/PRODUCT.md) 递推盒尺度，并按原场分部积分。该页只需 [SHELL](../bulk-soft59/SHELL.md) 中的标量核和 [RECTANGLE](../bulk-soft59/RECTANGLE.md) 中的逐面二阶比较，无须调用上一轮的条件矩递推结论。
* [POSTERIOR (193)–(197)](POSTERIOR.md) 在任一给定热输出上作位置平均，用 [PRODUCT](../strip-tilt59/PRODUCT.md) 的联合版本和 [UNIFORM](../heat-variance59/UNIFORM.md) 转至整个二范数空间。给出了真实物理传播块必须达到的放大下界，尚未给出排除它的上界。

## 有限复算

从工作区根目录运行以下命令，需要 Python 及 NumPy。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/bulk-box60/check.py
~~~

复算包括反射核的 Hodge 恒等式、有限盒中心对角、四元数 Coulomb 条件与锚点切换、导数的同色主项、截断环的内区消去、非交换群上有散度方向的条件平方公式、尺度选择的有理数不等式。测试使用确定随机种子和有限格，不能替代一致极限证明。
