# 原件、局部依赖及证据边界

## 固定历史与对象

本页的定位沿用仓库内已记录的固定提交，不声称重新编译十月工程。参照[第 89 轮原件逐项表](../physical-real89/SOURCES.md)与[第 91 轮原轨道归一](../physical-stein91/SOURCES.md)。

* [十月原树](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)、[Independent/ConstructionRun.lean 第 11–31 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Independent/ConstructionRun.lean#L11-L31)、[Wilson/Law.lean 第 29–77 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L29-L77)、[EveryPhase/Extension.lean 第 51–74 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Extension.lean#L51-L74)。两个辅助圆必须共用原来同一裸参数、物理格距、原空间及原转移归一。这里只处理基本表示 \(SU(2)\) 这一特例，以乘单位四元数实部的系数为 \(\beta\)，固定常数的换算要先做。
* [第 92 轮实矩形输入](../physical-roofaudit92/INPUT.md)、[逐相量词](../physical-roofaudit92/PHASE.md)、[普通全迹的充分条件](../physical-spectral92/ROOF.md)。本分工使用的门槛是 \(\rho<3\pi/\mathrm B(1/2,1/4)\)。所有实际相与实表的前提原样保留。有限格的同一圆上作辅助换元不改动原提取。由有限格量向各相传递仍需上述输入。对实格、非整步时长先在原细化取能容纳偶周期的整步子列或逼近，并按原实表的连续性传递。任何需要真正偶周期的论断均先在偶周期上使用。
* [第 93 轮关于测度与整数谱的反向比较](../physical-measure93/README.md)说明只留热测度时需要谨慎。本目录未把连续谱代理当成实际整圆。主控第 96 轮的理想换号下端由委派给定，只用来解释 (12) 的条件推论。本目录所有有限格换元及反向定理不需该下端。

## 数学依赖

| 资料 | 所用部分和边界 |
|---|---|
| [91 轮整臂](../physical-stein91/ARM.md)、[93 轮半臂](../physical-partner93/HALF.md) | 保留原端片、理想换号率与实际重抽须区分。此处切两处时间步，第一圆只留指定补弧，负票多一段 \(s\)。 |
| [12 月 3 日单臂成本](../../2026-12-03/arm-transport/WORK.md)、[截面积杂合估计](../../2026-12-03/seam-resolvent/WILSON.md) | 已有最坏面价乘截面积的原场热浴估计。(11) 改用多项式面张量构造双向连续门，比较的是制备规模的指数，两个算法求的量不同。 |
| [第 52 轮四面边估计](../../2026-12-12/ramanujan52/README.md)及[独立核查](../../2026-12-12/verify52/README.md) | (18) 直接引用二、三、四根活动边的条件隙与双边最大相关界。其外场范围、四元数归一及该稿所列文献依赖均保留。只在 \(0\le\beta\le1/2\) 使用。不同面至多共一边，冻结更多边不增外场上端。 |
| [原 Wilson 逆一步](../../../../scalar/shear_charged_inverse.md) | (22) 用第 1 节的 Gaussian Gram 和 Schur 结构，只用于有限整步与面半迹。未在小裸参数下套用后续大参数近似。 |
| [第 91 轮棋盘](../physical-stein91/OBSTRUCTION.md)、[第 93 轮两磁片](../physical-gauge93/PROBE.md) | (27) 的反射、树规与未钉整圆小面矩。此处用一对标量高斯读数、保体积树导数、带荷矩形和修正散度重作检测器，不需要重建整个伴随标架。两个检测任务的量词不同。 |

[STAR](STAR.md) 与 [ORBIT](ORBIT.md) 的奇点加权、局部树架对合、空间片码数及森林矩形比较均为本稿推导，使用 (27) 的同一真面联合矩。其余是本稿纸面推导。球上插值流采用 Moser 体积形式变换的连续方程，三角条件变换采用 Rosenblatt 的条件分布函数思路，(3)–(5)、(12) 已写出具体构造与 Jacobian。带电矩形的转移式 (38) 在本稿给出逐层短证。未从数值退火、混合实验或外部论文抽取任何指定历史的大裸参数衰减率。

## 复算及登记

本页与 [README](README.md) 构成独立稿的来源和交接说明。[check.py](check.py) 的原始输入都在源码中，整数与有理复算和浮点回归分列。程序无网络、无外部数据需求，按给定命令运行不写文件。本分工未执行外部扫描、目录登记、发布或发送。整轮按[研究周期](../../../RESEARCH_CYCLE.md)由主控统一处理。


