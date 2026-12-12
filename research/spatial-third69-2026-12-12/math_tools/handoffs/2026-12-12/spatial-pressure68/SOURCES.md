# 本轮对照与核验范围

* [指定 October 构造的固定提交](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464) 用于确认原群、表示、物理几何和极限顺序。源文件及适用接口见[同轮核对表](../bulk-eight68/SOURCE.md)。短圆热迹部分用普通各向同性 Wilson 作用，在有限原格独立推导。本轮定理未由十月代码形式化。
* Sourav Chatterjee 的 [The leading term of the Yang–Mills free energy](https://arxiv.org/abs/1602.01222) 研究 \(U(N)\) 的自由能主项，含四维弱耦合。这里要在同一真实空间盒扣除真空首值，要求有限形状项和余量。检验是 [BULK](BULK.md) 中保持同一 \(\beta\) 的两倍时间比较。先分别估每格自由能首项无法推出该差。
* Austing 与 Wheater 的[玻色矩阵积分](https://arxiv.org/abs/hep-th/0103159)与[同轮的离散环面来源记录](../pressure-ghost68/SOURCES.md)用于对照平坦背景的积分和形状项。此处的有限截断、\(\mathfrak{su}(2)\) 的对数系数及不连通中心的计数均另给推导。
* [紧化方向固定磁通的 SU(2) 工作](https://arxiv.org/abs/2612.00849) 保留紧化方向的格点数并用扭曲消去伴随零模。本稿所有物理结论都保留普通周期与零模。[HORIZON](HORIZON.md) 给检验两种情形差异的谱计数。
* 2026 年 12 月 12 日重跑公开源列表，结果与[第 67 轮记录](../spatial-perimeter67/SOURCES.md)一致，复用其中 OpenAI、Anthropic 与 DeepMind 的固定公开版本。复查 [PR 1](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1) 的 133 项会话记录，末项仍为 [ETD44-NVLB](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1#issuecomment-7559888707)。保留有符号 Gram 的做法在 [WICK (6)](WICK.md) 中体现为整组速度、梯度及矩阵平方的联合检验。模型公开说明未作为任何低温估计的假设。
