# 外部方法筛选与本轮所用证据

审阅日为 2026-12-13。本轮沿用项目当日的公开源快照，并针对张量幂、核压缩与形式化边界作定向核对。项目入口 `python3 -B math_tools/tool.py feeds` 读取 GitHub、INSPIRE 和 arXiv 的候选。候选本身不作数学输入。本目录不分发他人论文或模型输出。

## 与用户所给 12 月材料的关系

* [OpenAI 数学仓固定目录](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/CONTENTS.md#family-382)和[说明](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/README.md)。官方将稿件归于其内部模型，并逐列区分验证情况。[算术张量几何第 1 节](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf)同时跟踪张量幂放大后的两种误差。我们移用提问方式，分别追踪条件 KL 与首热权，再求给定精度指数的最坏情形。原稿的线性限制、可除性与数域没有在 Wilson 片上建立，故 [CAPACITY](CAPACITY.md) 独立证明概率表结论。最小试验为可按二元错位数求和的 \(2\times2\) 表。
* 对照官方 [382](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/382.md)、[383](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/383.md)、[384](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/384.md) 的形式化范围。提取的是区分显式有限界、抽象存在和证书实际覆盖的做法。没有在这里重编这些项目，也未以其数论结论作质量隙前提。最小试验是让 `gate.py` 在同一压缩结果上分别接受单时与双时费用，确认未证的物理假设无法由算术自动补入。
* [Anthropic 的独立 Lean 项目组织](https://github.com/anthropics/formal-math/blob/6bb031d7ecd6f25331359cd20e5d4333f389da9b/README.md)和[费马大定理库的证明路径](https://github.com/anthropics/fermats-last-theorem/blob/6e837e75355538c7f80bab5b956861e86c4eacc2/README.md)。可移用点是固定工具链、独立陈述与验证路径。最小试验是删去一个层的 Gram 或改小熵上端，确认相应输入被拒收。一般不变子空间的存在性并不支付指定正转移的归一热迹。这里没有使用该仓任何定理作 Wilson 输入。
* [Google DeepMind 的 AlphaProof Nexus 结果](https://github.com/google-deepmind/alphaproof-nexus-results/blob/0647711a71183c1ea492ad60860776617ce1ea88/README.md)把形式与非形式结果分开。此处把数值搜索、分数证书和纸面推导分列。最小试验为不启动优化器，只以 `python3 -B boundcore.py witnesses.json` 核对原始整数见证。

以上是从公开研究材料抽取的可观察步骤。对模型的内部注意力、隐藏推理轨迹和实耗算力不作推断。

## 对应的数学工具

| 来源 | 可接步骤与原始前提 | 本轮缺口与最小对照 |
|---|---|---|
| [Gao 的顺序投影概率界](https://arxiv.org/abs/1410.5688) 与 [O’Donnell、Venkateswaran 的短证](https://arxiv.org/abs/2103.07827) | 顺序测量的累计损失。将望远镜估计移到纯化向量上，得到 (D1) 的顶点 | 热传播带有非酉实时间，需另行插值。128 个交替直线的系数接近 2 |
| [Sutter、Berta、Tomamichel 的多矩阵迹不等式](https://arxiv.org/abs/1604.03023) | 在条带边界处理多个矩阵的复幂 | 本文用二因子移动逐次移到时间单纯形的顶点。插入零步和核空间的例子必须严格区分 |
| [Jha 等的树张量格点实验](https://arxiv.org/abs/2612.04479) | 规范约束下构造局域基。在截断 Hamiltonian 加交错费米子下作数值优化 | 没有同一纯 Wilson 原迹归一、完整荷尾和指定真空匹配。先在有限群检验所有中心扇区是否都进入迹 |
| [项目第 84 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/96feca4698ab0d9e57f5c0ffef6a44db8cfaee83/research/physical-density84-2026-12-12/math_tools/handoffs/2026-12-12/physical-axis84/RECTANGLE.md)和[第 85 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12/math_tools/handoffs/2026-12-12/physical-cooling85/PREFIX.md) | 同一调参历史下的粗带条件信息与谱角 | 双臂读数需保同层旧胞，反向要扣 \(Z_{s-4h}/Z_s\)。先跑 `bands.verify()` |
| [项目第 89 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/b28a1ef956a6e784145f0cd4689b4fbb8700b548/research/physical-elimination89-2026-12-13) | 普通真空归一全迹与指定相的条件传递，有平台时的体积展开，给定插值的漏读反证 | 对真实四维原族，仍需上端。区分正谱计数和源配对，复算 `odd.py`、`matching.py` 及 [TWOCUT](TWOCUT.md) |

## 版本与复核范围

外部论断按链接对应的作者和发布状态记录。新增 (A1)–(A5)、(C1)–(C3)、(D1)–(D5)、(E1)–(E2)、(T1)–(T4)、(U1)–(U4) 及本轮的其它推导是项目研究稿，未作首创性判断。[Scalars.lean](Scalars.lean) 的 30 个定理只覆盖指定算术和有限列传递。[REPORT.json](REPORT.json) 是工具复算输出。文献没有提供缺少的实际 Wilson 低温上端。
