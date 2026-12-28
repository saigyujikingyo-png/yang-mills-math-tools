# 输入、旁证和使用范围

截至本轮复算，十月源码取 [OpenAI-YM-20261028 固定提交](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)。[复算](check.py) 逐文件比较[上轮 SHA-256 表](../physical-rg83/sources.sha256)的 32 个散列。源码只供给历史、参数、模型和表示，以下新不等式均为纸面推导。

| 原始输入 | 在本稿的用途 |
|---|---|
| [History.lean 第 165–250 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L165-L250)、[Request.lean 第 12–34 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/OPE/Therm/Request.lean#L12-L34) | 各层裸强度、一步推前及 Poetry 对增长量的控制，与[选择顺序](../physical-rg83/INPUT.md)相同。 |
| [Law.lean 第 29–87 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L29-L87)、[Block.lean 第 30–205 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Block.lean#L30-L205) | 真实正边 Wilson 权及粗输出的独立噪声。固定层的边缘连续性来自噪声对输出的比较，未把标签权假设成光滑。 |
| [Activities.lean 第 37–140 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Activities.lean#L37-L140)、[Masks.lean 第 29–168 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Masks.lean#L29-L168)、[Support.lean 第 43–76 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Support.lean#L43-L76) | 强制清单非空、支集冲突、覆盖长度与逐点预算。标记和贯通分支只在本稿展开时引入。 |

对早稿的依赖逐项放在各证明入口。主要是 [第 83 轮输入和局部估计](../physical-rg83/README.md)、[四分之一时距熵比较](../physical-cone83/ENTROPY.md)、[边界提升](../physical-cone83/LIFT.md)、[同圆桥分解](../relative-pressure61/PRESSURE.md)。[本目录的短圆附录](AXIS.md) 与[同轮短圆稿](../physical-axis84/README.md)共用早期局部构造，后者另有适用全部群的拓扑论证。原方体的 (C1)、(Q1)、(V1) 不需该拓扑论证。

## 外部文献辨析

* M. M. Wolf、F. Verstraete、M. B. Hastings、J. I. Cirac，[Area laws in quantum systems: mutual information and correlations](https://arxiv.org/pdf/0704.3906)，第 2 页式 (2)。经典有限程场可借分割边界收费。该法直接数裸边会随精细化丢失物理面积常数，且投影后须重新核查 Markov 性。
* N. Read，[Complexity as information in spin-glass Gibbs states and metastates](https://arxiv.org/pdf/2108.11849)，摘要及第 15 页附近的表面界。其上端控制窗口中的相标号信息。四维体窗的表面量级容许三维片上的正密度，故本文 [尾条件](TAIL.md) 另写成关于片的要求。
* P. Rebeschini、R. van Handel，[Comparison Theorems for Gibbs Measures](https://arxiv.org/pdf/1308.4117)，推论 2.6。单点影响矩阵的比较是 [W1](FINITE.md) 的参照。本文对有限紧群格的耦合、常数和 KL 转换直接给出证明。
* 同作者，[Phase Transitions in Nonlinear Filtering](https://arxiv.org/pdf/1401.6450)，第 4.2、5.3 节，尤其定理 4.5 及 5.12。过滤时的条件熵率、单调条件场的唯一性各有额外结构。本文没有取得相应的 Wilson 单调性，未交换无穷远尾与条件域的并。
* A. van Enter、S. Shlosman，[The Schonmann projection as a g-measure](https://arxiv.org/abs/2102.10622)。二维 Ising 极端相的线投影能表现出单侧和双侧条件概率不同的连续性。此处的时间带读数仍与该投影有别，未引用该文来断言尾域平凡。
* Y. Zhang、S. Gopalakrishnan，[Conditional Mutual Information and Information-Theoretic Phases of Decohered Gibbs States](https://arxiv.org/abs/2502.13210)。局部噪声作用后需要对隐藏场的条件信息重新论证。[双副本估计](PAIR.md) 具体使用十月轨迹的旗和支集预算，未依赖通道保持 Markov 性的假定。
* R. Liu、L. van Luijk，[An entropic characterization of Haag duality](https://arxiv.org/pdf/2609.13550)，定理 2.2。平移不变纯量子链的零熵密度涉及半链 Haag 对偶。四维欧氏场的带读数不直接满足这个框架，本文没有把纯相当作零熵密度定理。

上述外部文献只作方法、假设和结论范围的对照。各数值例的证明及复算无需联网。
