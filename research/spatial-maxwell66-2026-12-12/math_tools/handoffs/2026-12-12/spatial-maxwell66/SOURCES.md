# 本轮依据与外部核查

复核日期为 2026 年 12 月 12 日。取[十月版本的原构造](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)及[其检查记录](https://github.com/yang-mills-group/YM/blob/main/submissions/openai-20261028/docs/checks.md)为给定研究背景。这里新增的估计是纸面证明及数值或有理复算，未把上游的核验范围扩大到新增定理。用到的连续极限前提列于[逐相接口](../relative-pressure61/INPUT.md)和[本轮源词回拉](../bulk-six66/SOURCE.md)。空间热浴计算、(49)、(52)、(62) 只用有限格 Wilson 作用。

## 本项目的独立输入

* [第 65 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/a36cbed8c0bf3cb6b920ff019b747f6845f38f57/research/spatial-ward65-2026-12-12)的真实条件方差和固定交替限制给 [TRIAL](TRIAL.md) 的起点。分析侧提出释放未来共面弦的局部测试。本轮改用整张原片的正则化 Schur 矩阵，经局部有限支撑逼近再对全部消元枢轴取行列式。结论保留固定更新核限制。
* 工具侧[逐端归一电核](../replica-shift/TILT.md)和分析侧[逐表示的六钉费用](../temporal-tilt/PRIVATE.md)分别用于开路涨落和反向收缩。新的有限端点等型投影只保留 Taylor 系数，不对带符号投影主张点态序。[矩形几何](PERIMETER.md)用固定路径平均的逐边占用平方。读入带磁权的有限环时，须检验未投影臂与 Gauss 补臂的次序。
* [第 62 轮](../variance62/README.md)的高模分析沿用固定扭转图和同一组符号。本轮的半径、直段矩、截断和对数次数另作验证。特别是 [SHARP](SHARP.md) 把同一三次顶点的一阶差留到收缩后。独立审计也给出了这处改进，并纠正了 [FAR §3](FAR.md) 的 Dirichlet 协方差展开。
* [Chat 研究 PR](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1)在本次核查时返回 125 条评论，最后可见的为 [ETD44-NVLB](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1#issuecomment-7559888707)。该讨论不承担任何动力学下界。项目公开信息源按既有的 48 小时窗口读取。与[上轮来源](../spatial-ward65/SOURCES.md)和[本轮微盒文献表](../innovations66/SOURCES.md)合对，没有采用新的外部质量隙假设或不可复核的内部日志。

## 文献与可移用范围

* Sourav Chatterjee 的 [The leading term of the Yang–Mills free energy](https://arxiv.org/abs/1602.01222) 给出 \(U(N)\) 的自由能首项，并包含四维弱耦合情形。Christian Brennecke 的 [On the Leading Order Term of the Lattice Yang–Mills Free Energy](https://arxiv.org/abs/2511.07297) 处理轴规下的 Maxwell 贡献。本项目的对径问题要将两个不同时间周期的体积项相减。独立检查是直接在开盒树规组装带时间绕圈的旋度精度，核对横向重数和行列式。首项的存在本身不给出所需差的相对误差。
* [Wilson loops in Ising lattice gauge theory](https://arxiv.org/abs/1811.09770) 和 Sky Cao 的 [Wilson loop expectations in lattice gauge theories with finite gauge groups](https://arxiv.org/abs/2001.05627) 分析弱耦合有限群的环。有限群的稀有缺陷机制不提供本页正维连通群上的六钉 Casimir 下端。这里的有限循环群例子只检查切口方向、投影和正迹。
* [A probabilistic mechanism for quark confinement](https://arxiv.org/abs/2006.16229) 讨论中心对称与禁闭。本文的 (57) 只给矩形期望的两向不等式，其中单位面积的结论是弦张力上端。没有将它解释为禁闭、振幅的物理极限或[克雷问题](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf)的解答。
