# 版本、外部结果与复算范围

## 原件与内部前提

本稿使用 Yang–Mills 组的 [2026 年 10 月固定提交](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)。沿用[同日六份源码与校验清单的核对](../pressure55/SOURCES.md)。对本稿最相关的是下列三项。

- [MatrixGroup.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L104-L141) 使用给定表示的归一实迹。对应的 Lie 代数内积也用归一 Frobenius 范数，因而 \(\beta s(e^{X/\sqrt\beta})\) 的二次主项为 \(|X|^2/2\)。
- [Law.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L22-L87) 和 [PublicWilson.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L19-L90) 使用每个正向面一次的作用和积概率 Haar，先在每个适用物理盒细化，再依体积提取。矩形热圆只用于同一耦合上的有限积分。
- [RawAxis.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Pert/Asymptotics/RawAxis.lean#L13-L44) 的正斜率比较覆盖最细端，故固定群后 \(\beta\) 与 \(\log(1/a)\) 同阶。这个代入仅在最后讨论体积余项时使用。本文没有重新编译十月全部 Lean 代码。

[原短圆计算](../../../../scalar/weak_thermal_pressure.md) 给基本 \(SU(2)\) 空间开盒、两个极化及热圆行列式的推导。本文改变规范固定与上界中的背景比较，保留每个横向边的轴线均值，用有曲率和接缝的行列式下界取得新误差。对[动能倾斜](../../2026-12-10/least-response/KINETIC.md) 和[原圆单切口估计](../../2026-12-10/charge-window/CIRCLE.md)，另用给定表示与共轭的最小张量次数作一般群的有限截断。基本 \(SU(2)\) 可沿用[已有总荷](../../2026-12-10/charge-window/WINDOW.md) 的较小保留块。低能子空间与保留块的整个线性空间须区分。

## 外部原文对照

- [S. Chatterjee，The leading term of the Yang-Mills free energy，定理 2.1 与 2.3](https://arxiv.org/pdf/1602.01222v6#page=4) 对 \(U(N)\) 开边方盒和弱耦合极限给自由能主项。可迁移的是在小尺度比较格点高斯并控制块壁。仅有每站 \(o(1)\) 对增长热圆不足以识别 \(O(n^{-4})\) 的差值。本稿的最小检验是两种时间周期 \(n,2n\) 必须保留同一个空间盒和相同的前导常数。
- [C. Brennecke，On the Leading Order Term of the Lattice Yang-Mills Free Energy，2026，定理 2 与式 (14)](https://link.springer.com/article/10.1007/s10955-026-03649-4#Sec1) 用轴规范与周期谱比较给出 \(d-2\) 份标量自由场常数。在本文 \(d=4\) 的平背景下可核对两个横向极化和轴向因子。对非平背景，不能直接假设协变差分对易。[分块稿第 3 节](BLOCKS.md) 保留了曲率交换子、接缝秩和同一带背景标量行列式的抵消。
- [M. Lüscher，DESY-76-054](https://bib-pubdb1.desy.de/record/396349?ln=en) 给物理转移正性背景。本稿直接用原紧群实迹的正定展开。最小检验是单面改权后只在转移方向作算子序比较，移回配置核用点态比较，两种序不能互换。
- [M. Caselle、A. Nada、M. Panero，式 (2.14)](https://arxiv.org/pdf/1505.01106v3#page=6) 给压力与面期望差的关系。其有限温度数据没有作为上界输入。本文早期圆长满足 \(an\to0\) 时可以看见热行列式项，固定正物理时距时仍有格点体积误差。

## 复算与反例

从项目根运行，使用 Python 3 标准库，不联网、不写文件、无需其他数据。

    python3 -B math_tools/handoffs/2026-12-12/charge-pressure56/check.py

1. 在 \(3^3\) 横向周期上取 \(SU(2)\) 伴随表示的一个颜色。链接为 \(1\) 或四元数 \(\mathrm i\)，在垂直于 \(\mathrm i\) 的一个颜色上作用为正负号。普通背景和整缝平背景使协变旋度乘梯度为零，单条非平链接使该乘积的 Hilbert–Schmidt 范数平方为 **16**。在 \(s=1,3\) 两处，分别以整数消元验证标量行列式比较和[分块稿 (8)](BLOCKS.md) 中消去梯度的行列式不等式。单条非平链接使 \(\det(sI+L_B)<\det(sI+\Delta_B)^3\)，从而严格排除把无曲率公式用于所有背景的捷径。该例专检验恒等式，未将大曲率场称为良好小场。
2. 18 个轴向长度核对 Neumann、周期两个非零特征值乘积。72 个正质量行列式核对时间模乘积。三种实际开边空间、闭合时间的格子逐边枚举，确认被积活动边每条都接到六张盒内面。
3. 磁面为单个方格的 \(\mathbb Z_2\) 小图有两个规范态，记 \(t=\tanh\beta\)，则相差正常数的动能对称矩阵为 \(\left(\begin{smallmatrix}1&t^3\\t^3&t^4\end{smallmatrix}\right)\)。对三档 \(t\) 和十六个时间步数，逐项检查最小张量次数截断的单切口和闭圆热权。这仅验证截断算法，不代替三维空间的计数。
4. 72 个不对易有理正矩阵算例，先选有限块的两个幂迹，再将幂阈值清分母，精确核对[热迹稿 (9)–(11)](README.md) 中的秩、尾迹、半圆重叠步骤。

复算没有求出一般群的 \(C_G\)。全体积、一切充分大耦合及无穷热谱的论证见正文。即使有限块能复现归一迹，也仍需对其低能部分取得比本稿体积余项更小的上界。
