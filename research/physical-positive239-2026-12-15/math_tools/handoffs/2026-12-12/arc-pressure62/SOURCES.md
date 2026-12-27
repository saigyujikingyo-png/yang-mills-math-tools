# 资料核对与适用范围

本轮按[克雷原题第 6 页](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf#page=6)区分连续构造与质量间隙。采用研究任务指定的[十月 Wilson 构造固定源码](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)和[构造的核验记录](https://github.com/yang-mills-group/YM/blob/main/submissions/openai-20261028/docs/checks.md)作为输入。新论证是待独立评审的研究稿。来源审核只说明使用的接口，不将先前核验引申到这些新命题。

## 热圆、时间反射与压力

* You、Li、Gu 的[混态保真度式 (14)–(16)](https://arxiv.org/pdf/quant-ph/0701077#page=4)给同一哈密顿量两种逆温下的配分比与热容量。文中的逆温在本稿是物理时间 \(R\)，与裸 Wilson 耦合 \(\beta\) 区分。这里用普通空间片核给同一比值作完整对径片的概率解释，再用真实低能跃迁和 Schatten 费用得 [BAND (17)–(23)](BAND.md)。有限例直接比较谱与两片的平方根内积。
* Caselle 等人的[格点规范理论自由能计算](https://arxiv.org/pdf/1604.05544)用作用参数变化和非平衡路径取得配分比。此处 [LAYER (24)–(29)](LAYER.md) 用保留真时间链接的删除、两臂的平衡联合律及反射交叉。任意 \(s\) 的相对方差和动态范围仍须估计，不能从配分比的表示直接得到严格上端。复算包括同一原配分的两条不同插值路径。
* Giusti 与 Meyer 的[移动边界热动量分布](https://arxiv.org/pdf/1011.2727)使用总动量分布和移位配分。这里的 \(\mathcal L\) 使用普通圆，改变时间**长度**。斜向切口费用只在 [WINDOW (13)–(14)](WINDOW.md) 的空间计数分支中出现，必须保留真实的半周期扭转。核对[双带位移审计](../innovations62/SOURCES.md)。
* 工具侧[独立复核和相关反例](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/96657f01d69b27e65110445c3e5c5822c7a2d363/research/strip-continuation-2026-12-12)的 SPECTRAL、PATH、SEWING、UPPER 涉及同一正窗、端点交叉及压力同中心控制。三片截断估计和等权二点的锐比较、[公共公平号对照](CHECKS.md)吸收了工具侧回件。该对照只满足所列的时间输入。分析侧[沿行的频权方法](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/d72a5580ae3df872cf0bd5697596c55e3fa62c4c/research/row-momentum-2026-12-12)与[空间电流](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/d2de7b459e17442f17cd71121e577960bd600c3c/research/gaussian-currents-2026-12-12)均把新增空间计数与实际热上端分别计费。

## 源、相和公开方法

1. [低窗代理](../thermal-entropy/ENTROPY.md)、[有限带的两个反射配对](../innovations60/README.md)、[原构造回拉](../uv53/README.md)和[第 61 轮接口](../relative-pressure61/INPUT.md)共同确定连续相的量词。先给定相及其开窗，再取有界词。未指定的零测边界条件需另证匹配。若换代理或换群，只可继承已逐项核验的假设。
2. 本轮再次核对[研究 PR](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1) 可见的最新交接[ETD44-NVLB](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1#issuecomment-7559888707)。按研究工具的 48 小时缓存复查至 2026 年 12 月 12 日，[OpenAI 数学稿](https://github.com/openai/math/tree/231fff3d84657fd4e36282e32c099d048bbe6b68)、[Anthropic 公开形式化](https://github.com/anthropics/formal-math/tree/6bb031d7ecd6f25331359cd20e5d4333f389da9b)、[DeepMind 公开核对](https://github.com/google-deepmind/alphaproof-nexus-results/tree/0647711a71183c1ea492ad60860776617ce1ea88)延续上次来源记录。本轮移用逐层固定输入、保留对称盲向及独立反向核验的方法。没有从这些材料引入附加的红外物理假设。
3. 本轮最短独立复查是从 (15) 起单独重算两次 Hölder 的幂、两种 \(t-R\) 符号、两个真实臂上的 Haar 约去，以及对固定 \(R\) 才选细化阈值的顺序。较长复查是[高模积分](../variance62/PARITY.md)和[原推送核](../bulk-two62/CALENDAR.md)。代码检查有限例、离散计数和来源对应，不代替无穷维证明。
