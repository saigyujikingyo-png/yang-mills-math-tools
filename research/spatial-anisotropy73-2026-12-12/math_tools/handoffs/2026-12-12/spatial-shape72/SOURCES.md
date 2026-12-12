# 本轮的原件与审计范围

1. 原格定义沿用项目指定的 [Wilson/Law.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean)。在[第 71 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/b3de947ae6129476862cee7b9d63b64a9a232535/research/spatial-well71-2026-12-12) 原空间有限格的谱计数和根图上推进。仅使用指定作用和此处说明的极限次序，不在本轮审定整个存在性项目。
2. 小体积背景取 [Lüscher 1983](https://www.sciencedirect.com/science/article/pii/0550321383904364)、[Lüscher–Münster 1984](https://www.sciencedirect.com/science/article/pii/0550321384900385) 及 [van Baal 有限体积综述](https://arxiv.org/pdf/hep-ph/0008206#page=11)。常值模式、分数幂、形状势和数值对照均有早期文献。这里要控制的是各向同性原格、有 Gauss 投影时的有序真谱，以及严格计算误差。见 [LUSCHER](../small-shape72/LUSCHER.md) 对一些项作解析归一和末位检查。
3. [van Baal 1988 表 2](https://www.lorentz.leidenuniv.nl/research/vanbaal/DECEASED/HOME/JOUR/NPB307_274.pdf#page=10) 列有最低标量、第二标量和两种立方张量的首阶近似值。这里只对照首阶。该表的示例取三个味，不能用其余列直接代纯规范系数。
4. [rStation 小体积波谱稿](https://rstation.ai/problems/yang_mills/papers/7) 提供对约化标量算子的独立比较目标。主结论的计数、整数波、检验残差、严格半径和对接原格均在此包计算。未把该稿的连续桥假设作为可用动力学。所用群、作用、截断、中心区分各自可检查。
5. 12 月 12 日复跑项目来源检查，输出 SHA-256 为 0315f964b4e7c0be01de5d7bfb09222fef940373bc94e2cdc50066b852d7ea40，与第 71 轮一致。另核对[讨论 PR 1](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1#issuecomment-7559888707)。没有从讨论引入重整化耦合、正的连续极限下界或对电通量的额外假设。

## 可独立挑错处

* 对 (5)，必须有相对于 \(\Lambda\) 的范数上端，指数小的裸核误差未必够。对 (9)，先作用在离开快基态的分量上，再用整个补空间的预解式。
* 对 (15)，非交换常背景的全势并非标量协变 Laplace 行列式。二次项用反射和共线限制足够，四次项不可沿用此步。
* 对计数，角动能的球谐不是原算子的守恒标签。用逐球面的型下界只给负指数上端，还要靠三个试探波和旋转重数给下端。两个同自旋 \(0^+\) 之间的屏障不能抬到 6.4。
* 对物理极限，原格二阶项若沿 \(L\sim1/a\) 使用，需要全新的一致误差。固定阶的形式展开不保证同时去掉截断和取得正的物理隙。
