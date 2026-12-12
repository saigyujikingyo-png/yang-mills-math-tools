# 来源筛选与可核查范围

2026 年 12 月 12 日沿用同一项目的 48 小时来源刷新窗口，复用 [第 54 轮版本清单](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/94234b23ef0afc8e517051a7aa1ead2fdede31cb/research/thermal-entropy-2026-12-12/math_tools/handoffs/2026-12-12/thermal-entropy/SOURCES.md)，另定向核对以下原件。本轮的有限不等式和组合由本稿给出。以下资料只用于标出的环节。

| 资料 | 可用的事实和在本稿中的用途 | 仍须核验的环节 |
|---|---|---|
| [十月源码固定树](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)，[分离域推送](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/GRID_APPROXIMATION/KernelLocal.lean#L141-L160) | 以用户指定的存在性构造为输入。单室回拉要求每个中间层作用域分离。跨室只用同一核的 Jensen | 同一族、同相、原时间差以及全变差极限。没有借用未证的粗层局域 Gibbs 表示 |
| [Lieb 与 Ruskai，强次可加性](https://doi.org/10.1063/1.1666274)，[量子信息处理不等式](https://arxiv.org/pdf/1209.5545#page=2) | 有限维寄存器的条件熵可用带有更多信息的经典前缀下控 | 信道从经典带噪标记到寄存器的方向不能颠倒。脚本分别算后验小本征值和整个寄存器的熵 |
| [Kolesnikov 与 Milman，局部凸边界的 Neumann 型估计](https://arxiv.org/pdf/1310.2526#page=5) | 欧氏凸球上的强凸势给 Poincaré 隙。把真实群条件律置于指数坐标，Haar 密度的对数凹性另证 | 不可跳过球的观测条件和未标记区域。脚本检验三球的一阶角模、径向及零场等号 |
| [Biskup，棋盘估计定理 5.8](https://arxiv.org/pdf/math-ph/0610025#page=44) | 原作用的反射正性可把同一空间层任意符号外场的上端交给两个全反射布局 | 不假定 粗层的每一种重叠支架仍反射正。交错反射的时间差必须保持方向 |
| [SU(2) 的谱界与连续判据，第 186 页](https://arxiv.org/pdf/2611.11534#page=186) | 以该文分开的固定截止、弱耦合和全波协方差余项作负向审计 | 该处使用空间 Hamiltonian 的真空。等时弱极限或有限盒密度正不能支付本稿的完整热圆压力，未将不同模型的常数互换 |

## 公开模型工作中可迁移的步骤

* [Anthropic 对 ζ 函数工作的说明](https://www.anthropic.com/research/riemann-zeta) 将含不同符号的全空间二次型与独立复查、形式化分开说明。本稿把这一步改为完整高低谱分割、保留两种端点方向，以及用完全相同的二点 Gram 对照故意破坏高阶预测。没有引用 ζ 函数的数值结论来估计规范场。
* [OpenAI 的十项数学成果](https://openai.com/index/ten-advances-in-mathematics/)列有编码、几何和算子代数问题。本稿对编码方向只采纳“固定可检查量、构造保留该量的另一模型”的验证任务。熵不等式的依据是上表的量子信息引理与本稿推导。
* [OpenAI 对标准模型格点方案的研究说明](https://openai.com/index/step-toward-defining-the-standard-model/)讨论带有手征物质的另一模型。它提醒我们在上端保留原投影和全部扇区。未把其候选离散化当作本项目的普通纯 Wilson 律。

这些记录针对公开论文、源码和作者说明。没有访问未发布模型的内部推理、权重或运行日志。固定算术对照、计算机辅助核验和完整形式化分别标注，本包没有对全部分析证明做形式化。
