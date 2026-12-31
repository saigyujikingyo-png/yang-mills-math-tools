# 研究依赖和外部方法

## 指定对象

研究对象沿用十月 [Wilson 构造固定版本](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)、
[存在性命题](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/HeadlineSpec.lean#L142-L157)
和[公开挑战定义](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/ChallengeSpec.lean)。
使用的动力学输入和存在性输入分开。这里没有整体复编十月工程。
作用在相上的正隙结论引用[第 92 轮普通全迹条件](../physical-spectral92/ROOF.md)，
其中[实矩形](../physical-roofaudit92/INPUT.md)和[逐相解释](../physical-roofaudit92/PHASE.md)
的假设全部保留。正性、反射、逐个有限格的 Perron 性本身不推出跨尺度充分门槛。

原计算的分母约定见[第 92 轮来源表](../physical-balance92/SOURCES.md)。
[第 89 轮分析侧](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/8a84b03cbdc1f67f648201378f8cbafd5e94d1ec/research/bridge-spectrum-analysis-2026-12-13)
的粗带末噪声和[遗漏量核查](../physical-superlinear90/POSTERIOR.md)
进入 (12)–(17) 及 (51)–(54)，没有再用不同提取的热迹拼补。
[第 91 轮整臂测试](../physical-stein91/ARM.md)的同根平均仍可另用，
本次校准单半臂恰好给出纯度的一半。
第 265 阶段的原空间弦检查沿用[先前独立审计](../../2026-12-10/audit51/README.md)。
认证所需的整个弦表预算不能用几根短弦的单步误差上端代替。
第 89 轮[公开资料记录](../physical-elimination89/readings.json)和此前审阅的
[项目 PR](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1)用于方法对照。

## 两种已公开的取样设计

1. [van den Oord、Li 和 Vinyals 的对比预测编码](https://arxiv.org/pdf/1807.03748)
   在式 (5)–(6) 讨论一份同源样本与若干边缘样本中的正确编号。
   (1)–(2) 采用同类后验。这里观察独立终点的相等概率，(4)、(7)、(18)–(22)
   从该概率给逐项开根的首奇异值和整条候选数曲线。没有用训练好的分类器正确率下控热迹首根。
2. [Cullina、Mittal、Kiyavash 的数据库对齐工作](https://arxiv.org/pdf/1805.03829)
   给出逐项开根、行列式以外的循环量与错配计数。相对置换分解为环和按奇异值幂求和
   是 (39)–(43) 的已有数学背景。本轮用真实热核解释这些迹，
   对共用未报路径的条件平稳更新单独控制二阶交叉，并把只换一条回程的热浴、
   多个物理周期和任删小批真根的预算分别证出。

## 复算和实际边界

[FIELD](FIELD.md) 逐项区分有理计算、严格区间、组合计数和理想条件重抽。
主目录用 Python 和 NumPy，包含第 92 轮所需的两个整数核文件。
解包后可用发行物根下的总入口。通用证明、极限传递和四维 Wilson 的压力估计没有整体形式化。
本轮没有新增生产链，外部方法均未提供所缺的真实场正下界。
