# 第 103 轮　来源、核查和适用范围

## 1　原问题

[Clay 的问题页](https://www.claymath.org/millennium/yang-mills-the-maths-gap/) 区分存在性与正质量隙。本项目沿用十月原构造的物理提取。[独立审核记录](https://github.com/yang-mills-group/YM/tree/319ecd5274241200b27bb5b143a59133fd670ea6) 与 [OpenAI 公开成果历史](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/history.md) 只用于锁定版本与评阅范围。关于热圆的实边长延拓、相容读数和严格初值，另见项目内的[压力比较](../../2026-12-12/physical-thermal85/PRESSURE.md)、[有序根](../../2026-12-12/physical-thermal85/ROOTS.md)、[斜向转移](../../2026-12-13/physical-shift87/DIAGONAL.md) 和[逐相回传](../physical-roofaudit100/BRIDGE.md)。这些纸面环节和目标输入没有在本轮 Lean 文件内证明。

2026 年 12 月 14 日在第 102 轮后继续复查官方记录。[Anthropic 公开形式化仓](https://github.com/anthropics/formal-math/tree/6bb031d7ecd6f25331359cd20e5d4333f389da9b) 与 [Google DeepMind 公开竞赛题仓](https://github.com/google-deepmind/superhuman/tree/40c1a885f5c9a8fee7fd857fce1d661ceb8210d9) 用于对照形式化边界和独立验算。本轮把已证的实变量推理迁移为带显式前提的 [Lean 文件](../physical-bridgelean103/VerifiedCore/Round102Interface.lean)，另将[整数闭路计数](../physical-diaaudit103/PathTrace.lean) 与实周期解析延拓分开。两处都能直接检查所用公理。近期论文题录和上述公开仓未提供能直接付清半移累计预算的证明。没有以其他问题的模型表现作为数学推理依据。

## 2　外部数学材料

* [Brasco、De Philippis、Velichkov](https://arxiv.org/abs/1306.0392) 的量化 Faber–Krahn 理论中，本轮只用欧氏球最小化给定体积的第一 Dirichlet 特征值。三维单位半径的常数为 \(\pi^2\)。[从离散试词转入连续不等式](LIFSHITZ.md) 时同时控制插值支撑与能量，未使用随机系数独立假设。
* [Greensite 等人](https://arxiv.org/abs/hep-lat/0504008) 研究过格点协变拉普拉斯低模的局域化。这里只用作问题背景。非平凡的低模计数不等同于波函数局域化，也没有把带电探针的性质用于真空中性谱隙。
* [余弦和比较表](../physical-idemaudit103/SOURCES.md) 记录此前各个指数、文献版本以及反例。与 [Shankar 的论文](https://arxiv.org/abs/2611.11144) 比较时本轮只声称给出了一个不同的待审推导。最终常数见[英文稿](../physical-chowla103/chowla.pdf)。对乘法封闭、整动量和尾项放宽的反例在[独立核查](../physical-cosineaudit103/README.md)中。

## 3　原场与失败条件

本轮不新增生产样本。带电背景、低阶压缩、有限正核与积分对照只检验各自的公式。把原两张整片改成局部报告会使亲和度变大。把物理时长换成缓增格步，或用模型间任意切换的真空归一，不能执行第一节的回传。第 265 阶段的旧空间预算另见[第 94 轮复核](../../2026-12-13/physical-speed94/LEGACY.md)，没有作为已过线的正数使用。
