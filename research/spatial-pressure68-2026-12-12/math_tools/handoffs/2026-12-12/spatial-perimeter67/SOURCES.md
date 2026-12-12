# 来源与适用范围

## 原理论和本轮输入

本项目沿用[十月 OpenAI 版本](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)给出的 Wilson 格族及提取次序。上游状态以[公开核验记录](https://github.com/yang-mills-group/YM/blob/main/submissions/openai-20261028/docs/checks.md)为准。与各个支撑相直接有关的回拉见 [SOURCE](../bulk-seven67/SOURCE.md)。本目录 (1)–(47) 只用普通 Wilson 周期有限格及明示的增长序列，独立于连续存在性主张。本文没有把上游形式化的范围扩到新增证明。

* 传播一格的高斯特征取自[工具侧逐端构造](../replica-shift/TILT.md)。[第 66 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/38c2a011d17c698539193cd76de1ff75fbbf78a0/research/spatial-maxwell66-2026-12-12)用它控制带端点的传播矩。本轮对一份环境噪声直接作二次 Gram，再保留端点导数前后的整段矩阵。最小反验是 [seamcheck.py](seamcheck.py) 中两根平行边，错误的中间规范投影会给严格的零。
* 分析侧的[紧群六钉](../temporal-tilt/PRIVATE.md)和[条件卷积](../one-way-cut/BRIDGE64.md)提供固定端点后的高表示尾控制。在本轮只控制每个指定横管的粗边密度，整格的规范平均和盒间边仍由 [NETWORK](NETWORK.md) 单独处理。
* [热压力复核](../current-audit67/SOURCES.md)记录首个体积系数与小盒低模的依赖和审计。复算时令 \(G_D\) 是出盒杀死的逆，\(\Lambda_B^\dagger\) 是开盒零和空间上的逆。把这两种边界条件换用会破坏有限流能量。

## 同题文献

* Anthony J. Guttmann 的 [Lattice Green functions in all dimensions](https://arxiv.org/abs/1004.1435)讨论简单立方格等格林函数的生成函数。本轮按三维六邻居拉普拉斯归一，独立以三次 Bessel 乘积的微分方程和带符号的有理尾界夹住常数。一个交叉检验是 \(6[\mathscr G(0)-\mathscr G(e_1)]=1\)，另一个为 [flowcheck.py](flowcheck.py) 中两个不同的开盒右端向量。
* [Wilson loops in Ising lattice gauge theory](https://arxiv.org/abs/1811.09770) 和 [Wilson loops in finite Abelian lattice gauge theories](https://arxiv.org/abs/2001.07453) 研究有限群的弱耦合环期望。本文要求正维连通紧群，需要原连续李方向的分部积分。有限群在 [seamcheck.py](seamcheck.py) 只用于检查开路的 Gauss 次序与共边读法。
* [A short proof of confinement in three-dimensional lattice gauge theories with a central U(1)](https://arxiv.org/abs/2602.00436)讨论三维、有中心圆的格规范群。本轮处理四维普通 Wilson 格，横向电流在三维简单立方格上有有限能量。关键的对照是横向二维的同一积分在原点对数发散。这里不引入该文的维数或中心圆前提。

## 公开来源复读

2026 年 12 月 12 日按项目来源表复读公开记录，包含 [OpenAI 数学稿](https://github.com/openai/math/commit/231fff3d84657fd4e36282e32c099d048bbe6b68)、[Anthropic 不变子空间项目](https://github.com/anthropics/formal-math/commit/6bb031d7ecd6f25331359cd20e5d4333f389da9b)与 [DeepMind 数学稿](https://github.com/google-deepmind/superhuman/commit/cec5818b73529a492d37c2cdc09e45d21dd368a0)。与[上轮来源记录](../spatial-maxwell66/SOURCES.md)合对，沿用[研究 PR](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1)及[最后一次核过的意见](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1#issuecomment-7559888707)。仅使用可追踪的公开说明和可检验的数学步骤。没有从这些来源假设本项目的任何低温热迹估计或正动力学率。
