# 第 86 轮的输入、对照与边界

## 同一原见证

十月采用 [固定提交 3456e5e7](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)。[原格和历史接口](../../2026-12-12/physical-rg83/INPUT.md) 列出一个运行同时给出的公理、粗层、时间时钟和相。主要依赖如下。

* [ConstructionRun](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Independent/ConstructionRun.lean#L14-L31)、[Funded](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/R2I/Campaign/Accepted.lean#L60-L73) 固定同一历史。[原格](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L28-L81) 的整数周期和奇数细分在 (63) 保留。
* [相内公理](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/HeadlineSpec.lean#L49-L81)、[相混合](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Phase/Mixture.lean#L80-L116)、[平移荷](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Charge.lean#L11-L49) 是 (46)–(51) 的物理端。[同一组层级指纹](../physical-block86/sources.sha256) 用于核对所引源码。十月原件沿用上游许可，包内没有重发 Lean 树。
* 热迹的定量估计依赖本项目的[第 83 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/23298b4fcc064bab4033843230c6a04c2b120d12/research/physical-cone83-2026-12-12)、[第 84 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/96feca4698ab0d9e57f5c0ffef6a44db8cfaee83/research/physical-density84-2026-12-12)、[第 85 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12) 纸面推导。分离标签的非零窗口、同格体积压强、各形状共同实谱和沿轴单调性都不可省略。新扭缝的处理先在有限格严格换基，极限只用普通表和有限平移标号。

## 可借用的方法和限制

1. Giusti 与 Meyer 的[平移边界与热动量分布](https://arxiv.org/abs/1011.2727)给出按空间平移读取热谱的思路，其[后续工作](https://arxiv.org/abs/1110.3136)详述标量场下的热力学导数。本轮直接用原 Wilson 路径积分的离散换基，借用的是问题设置。没有把无穷体积的连续旋转公式当作普通有限盒上的输入。
2. Allameh 与 Shaghoulian 的[环面变换与热有效理论](https://arxiv.org/abs/2402.13337)提供在一张表上交换周期和动量的比较。这里的群、形状与 \(t_R\) 都按 Wilson 提取给定，不设共形不变性、有效自由能展开或未知的有限体积连续旋转。
3. Borwein、Erdélyi 与 Zhang 的 [Müntz 系统](https://doi.org/10.1090/S0002-9947-1994-1227091-4)提供变指数的正交化思路。[本文证明](MUNTZ.md)在半直线上用 Laplace 留数，包括任意近节点的外点平方和极限。没有用精确数值求逆来验证近奇异矩阵的谱隙。
4. Bisognano 与 Wichmann 的[楔域定理](https://doi.org/10.1063/1.522898)用于[应力旋度到全域](../../../../scalar/shear_gap_transfer.md)中的解析延拓。该步骤与物理盒上的时空运动量检验 (46) 分开，(46) 的全局版本只需局域循环、谱锥、协变性与混合。
5. 各独立部分另见[平移与短时反例](../physical-dimension86/README.md)、[原场与分层支撑](../physical-block86/SOURCES.md)、[磁通与中心支路](../physical-confinement86/README.md)。已公开的有限模型、符号代数及代码只检验相应有限计算。文中的新无限维比较和两个物理极限均须独立审稿。
