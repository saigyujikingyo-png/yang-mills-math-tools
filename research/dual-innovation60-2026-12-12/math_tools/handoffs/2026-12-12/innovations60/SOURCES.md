# 本轮原件和复算

## 固定的源码范围

按[十月公开版本 3456e5e](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)的 [SOURCES.sha256](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/SOURCES.sha256) 于 2026-12-12 复验以下七份原件，全部匹配。沿用该版本的构造前提。此次核对未重新编译 Lean 项目。

* [PublicWilson.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L19-L90)、[Law.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L22-L87)、[MatrixGroup.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L104-L141) 指定周期 Wilson 作用、正面权、积 Haar 和矩阵表示。闭带按完整片切开时保留原规范投影。只有切开的临时熵参照用开弧，所有探针、数据边缘、四点费用均按原热圆。
* [Scale.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L28-L100)、[RawAxis.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Pert/Asymptotics/RawAxis.lean#L13-L44)、[Continuum.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L25-L43) 用于物理整数周期、原格距分母、所选裸参数和细化顺序。将 \(t_R\) 向上取至 \(2a\) 对齐只用谱迹单调。
* [KernelLocal.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/GRID_APPROXIMATION/KernelLocal.lean#L119-L166) 用于[固定粗层代理](../uv53/README.md)的回拉锥。近壁两侧的条件独立来自真实局部支架的分离。相邻原格平移的回拉可以相交，本文把它们当作同一样本上的函数，不主张相交回拉仍相乘。

## 理论接口与文献

* [原有界词](../thermal-entropy/ENTROPY.md)和[此前的两轴费用](../innovations59/THERMAL.md)提供 \(Q_0,Q_4\) 的固定谱余量。这里用负谱上端和保留一次时间差得到正向紧窗。单有 \(Q_4/Q_0\) 不足，常数词已经否定这种推断。[两片开链参照](../innovations59/FOLD.md)启发本文按单弧费用分配的式 (17)。[等体积斜环](../innovations59/DIAGONAL.md)给 \(\Gamma\) 的定义和与轴向迹的关系。
* [CROSS](../dual-innovation60/CROSS.md)给四点费用。这项使用原空间轴和对角轴反射及周期处理。[SHIFT](../dual-innovation60/SHIFT.md)给带重合密度的离散三片恒等式、核比的小分母估计和全部换端误差。把 \(Q^+_0\) 换成未经桥平均的插入核会改变式 (20)。复算脚本在整个有限状态空间逐项核对真实桥条件矩。
* [Polyanskiy 与 Wu，MIT 6.441，2016 年第 2 章](https://ocw.mit.edu/courses/6-441-information-theory-spring-2016/184197ca5d5418da2415d37e929860b9_MIT6_441S16_chapter_2.pdf#page=2)给经典相对熵链式法则、条件互信息及条件独立。按此校验本文 (17)、(23) 的方向和终点计数。本文 (16) 额外要求相邻两片转移的谱非负。一般反向链没有这一条件，确定性翻号在零条件信息时给最大 Hellinger 距离。
* [Fröhlich、Israel、Lieb 与 Simon，Commun. Math. Phys. 62 (1978), 1–34](https://www.math.caltech.edu/SimonPapers/93.pdf)是反射正性和棋盘估计的一般背景。这里穿镜面的具体许可、对角闭合的切向平移和斜环费用另按上列两份原格稿检验。一般反射正性没有直接给出 (26) 的两条上端。

## 可复算的正反对照

从项目根运行

    python3 -B math_tools/handoffs/2026-12-12/innovations60/check.py

仅用 Python 3.10 或更新版本的标准库，不写文件，无需网络和输入数据。脚本 SHA-256 为 b89303bd66c4a9ecbd7bef2c636c23c52113a25041c51345968b5603cd8f2cff。

1. 在 24 步三状态实对称正转移上计算全部居中距离的三片原律、反向律、两端条件信息和双空弧端点的改进热界。Hellinger 平方和约 0.0221552636，对应的条件信息和约 0.0577409687。含根号与自然对数处为浮点核查，绝对容差 \(10^{-14}\)。
2. 在 48 组定向切法上以有理数重算正负臂条件一、二矩，原配对、对角抵消、重合密度换端、式 (21) 的两个相反符号以及无噪标记的均值差。KL 下界另按原条件概率的对数核查。末组配对差约 0.0371993002，原非重合残差之差约 0.000326573279，远端配对 \(W_y\) 约 0.0012199168。这两个后项在有限盒均不恒为零。
3. 对 300 组阶数与起始移位，用整数核算外推滤子的常数项、支架空段、一范数和所有低阶矩的消失。
4. 检查确定性相邻翻号和完全常数模式。前者破坏相邻核的谱正性而保持可逆性，后者验证时间差的必要性。

以上有限转移例只检验概率与算子等式。未从例子的数值估计真实 Wilson 原格的 \(\Gamma\) 或短圆热迹。
