# 版本、外部参照与复算

## 指定原律

* 本轮以 [OpenAI-YM-20261028 固定提交](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464) 为本地核对对象。依 [SOURCES.sha256](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/SOURCES.sha256) 核对十一份文件通过。未重新编译上游 Lean 工程。新增估计是有限格数学论证，未宣称获得额外的形式核验。
* [PublicWilson.lean 第 19–90 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L19-L90)、[YM/Wilson/Law.lean 第 22–87 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L22-L87) 确定各正边上的乘积概率 Haar 和每张几何面一次的 Wilson 价。结合 [MatrixGroup.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L104-L141) 与 [Colors.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Colors.lean#L36-L184)，本文用给定酉表示的归一实 Frobenius 度量。辅助长方体保持相同裸参数、局部面作用及周期边界。所有切面上的低模和共同根变量都计入原积分。
* 另外七份是 [YM/Lattice/Scale.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L28-L124)、[YM/RG/History.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L79-L233)、[YM/Pert/Asymptotics/RawAxis.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Pert/Asymptotics/RawAxis.lean#L13-L44)、[YM/Source/Construction.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Construction.lean#L38)、[WilsonBridge.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/WilsonBridge.lean#L20)、[YM/Nonperturbative/Continuum.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L25-L43)、[YM/Push/GRID_APPROXIMATION/KernelLocal.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/GRID_APPROXIMATION/KernelLocal.lean#L119-L166)。在给定对数裸耦合轨迹上 \(m=O(\sqrt\beta)\) 的长度只到 \(a_{\rm lat}m\to0\)。本文没有将真实整片标签等同于固定物理低窗的历史源，没用有限盒热熵密度代替全谱的总热迹。向逐相正谱传递的额外条件见[第 61 轮连续接口](../relative-pressure61/INPUT.md)。

## 前轮依赖和外部对照

* 第 66 轮 [投影、周长及短圆](../spatial-maxwell66/README.md) 的逐项审计和文件摘要见 [AUDIT](AUDIT.md)。本轮 [PATHS](PATHS.md) 处理每条路内重复用边的情况，[CHART](CHART.md) 保留小胞纵向坐标以控制全盒 Jacobian。原树的最大边长乘最大对数会产生额外损失。
* 第 62 轮 [固定图高模及扭转 Fourier](../variance62/README.md) 提供积分公式、核及截面正交分解。第 66 轮 [REFINED](../spatial-maxwell66/REFINED.md) 和 [SHARP](../spatial-maxwell66/SHARP.md) 给改进半径和余项。本轮在 [DET](DET.md)、[LOW](LOW.md) 中重算体积和低模，在 [MASS](MASS.md) 中对零背景常值协方差作独立变分，再以 [COVER](COVER.md) 至 [BUDGET](BUDGET.md) 的原概率论证控制首值。仅有原有上端无法代替这些步骤。
* P. Austing 与 J. F. Wheater，[Convergent Yang-Mills Matrix Theories，玻色模型的式 (2.36)–(2.42)](https://arxiv.org/pdf/hep-th/0103159#page=10) 和 [式 (3.9)–(3.14)](https://arxiv.org/pdf/hep-th/0103159#page=13)，[DOI 10.1088/1126-6708/2001/04/019](https://doi.org/10.1088/1126-6708/2001/04/019)。本轮定向核对原文的四矩阵截断与 \(SU(2)\) 对数例外。原文研究降维矩阵积分，未直接给出四维格距及各扭转图的 Haar 体积。这里 [ZERO](ZERO.md) 对有限半径、中心和每个三维简单因子给出自含的双向分层证明。无限体积格规的自由能首项与本项目问题的区别参见[第 66 轮文献表](../spatial-maxwell66/SOURCES.md)。本轮沿用该表同日的 48 小时公开扫描窗口。
* 余下关键前提均为相应页面中的有限维推导。没有以外部模拟、非公开运行记录或短圆现象充当质量隙证据。

## 复算

从项目根运行

    python3 -B math_tools/handoffs/2026-12-12/current-audit67/check.py

仅用 Python 标准库，开启断言，不联网、不读取样本、不写文件。文件的 SHA-256 为
8cb5cc6b1614b1babcdc928dcbeb73ff2938b27e662f9ebb61fa0c8352b1809e。

| 核对项 | 本次结果与反向检验 |
|---|---|
| 有限端点投影与桥 | 23 元循环群的有理系数至四阶一致，十阶不相等。162 组有理指数参数区分 Dirichlet 分母的正负号。 |
| 路径与截面 | 逐层枚举开盒路径，最大层尺度乘平方和为 \(179231/202500\)。同噪声反向重边给 1，独立标号则为 \(9/25\)。四点 \(SU(2)\) 截面 Jacobian 约 8.0000341401，两种矩阵列消元的数值误差小于 \(10^{-9}\)。 |
| 低模体积 | 固定根 Gram 行列式及商因子以有理运算核实。57 组非交换矩阵的四次迹等式精确成立。\(m=4,6,8,12,16\) 时标量零频与平移网格对数差扣去 \(2\log m\)，余项由约 −.97155 变为 −.86615。改成相反符号会多出 \(4\log m\)。 |
| 高模和标签 | 九组有限 Gaussian 精度矩阵的二阶变分检查必须减去均值平方。三组共轭旋转的幅度减半，根部共同旋转后的余项比约 4.00025，未处理时约 1.99900。\(SU(2)\) 不同稳定子下的奇异值与时间 Gaussian 因子另作数值检验。 |
| 热预算 | 23 点非均匀正 Gram 核按五块用有理数核对联合小球的行 Cauchy。三个有限热谱检查凸割线、首值上端和保留的平方质量。 |

另外单独运行 [第 66 轮检查入口](../spatial-maxwell66/check.py) 全部通过。该程序还需 NumPy。数值复算只用于排查符号、计数、例外和实现差错，渐近结论由正文证明承担。
