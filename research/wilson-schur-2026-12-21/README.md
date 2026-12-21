# WS434–451 · 共享电面、局部校正与真实源的剩余传递

2026-12-21 · **PROVED-DRAFT / CONDITIONAL** · 物理质量间隙 **OPEN**。

[完整工作稿](Wilson_Schur_20261221.md) · [标准库复算](verify_wilson_schur.py) · [正文与复算固定提交](https://github.com/saigyujikingyo-png/yang-mills-math-tools/commit/2e9530ab1603dc1c797a5ba3363803e9e7b5cc3d)

此分支接 [physical-pairing199 的 PA1](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e8fd1eee0e93b495fc29b12ab26aa0572af75ccc/research/physical-pairing199-2026-12-15/README.md)。解析门为同一短臂指定源的 WS433 稳定传递。已核对主线 [协作入口](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/c405a2a3e3aa0c7f2a4576520ba44f5e3c173ab3/AGENTS.md)、[整合分支与 ETD44-NVLB](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/539aeb5cf4480bf82a47393fb4cbb0ee3328f478/research/convergence-airy-gccr-20261206) 及该分支的能力链索引。未合并整合分支，未改发布证书、全局导航或其他研究历史。这里的编号承接同一课题的工作稿，不假定 PA1 本身含有这些编号。

## 阅读与复算

1. 正文第 1–3 节给出指定源方程、费用归一化、矩阵校正与精确下确界。附录 A、R 处理局部极限及零槽。
2. 第 4 节和附录 B、P 给出第一步可实现的扣除量、路径与有限窗口。第 5 节的（449）是下一项可直接检验的有符号远距配对。
3. 附录 S、F、T 区分静态分支、磁通驻点与真实短臂源。附录 V 的附加输入为首层多项式下界（V3）、（V1）的费用比较以及增长体积时的（V9）。使用 V 时可直接把（V3）当作假设，本包未重新证明首层抽取引理。
4. 还需排除在每个固定小实预解参数上远端信号已经由标量余项承载的情形。此前称其为（426），即先对格子取下极限，再让 ε 降至零时，(0,ε/τ] 上指定源的 Qτ 质量与 dₘ 之比至少为 1。正文所有“谱”均须按具体算子辨认，不能当作物理真空能谱。

在本目录运行

```bash
python3 -B verify_wilson_schur.py
```

未使用第三方包。120 组精确多项式与逆响应测试通过。640 个电面、160 个立方体、160 项时间 Jacobi 检验中，B10 最大绝对差约 1.45e-15，B14 约 3.56e-14。9×9×4×4 周期格的 7776 面复算得到法向稳定余量 0.1208319，去掉可变平方后的单位费用为 1 至浮点精度。14 组有理三对角及条件投影通过，另 6 组增长差分通过。T7 数值积分约 0.289402，严格性由解析上界 0.780967 以下给出。测试没有对研究所需的 Wilson 热窗进行后验采样。没有运行 Lean 或进行外部独立审稿。

## 同一传递门的五次文献回查与重算

按本支工作记录计五项。计数指以下不同障碍的实质性再处理，非独立审稿或跨库首创声明。公开资料只提供列明的机制。各项的 SU(2) 结论与误差由正文自行推导。

| 编号 | 原估计的障碍与阅读范围 | 回到同一门后的结果 | 剩余问题 |
|---|---|---|---|
| WS-E1 | 单个有限规则矩阵的逆没有一致界。查阅 [离散电网络有效算子](https://arxiv.org/abs/2210.05761) 摘要和有效算子讨论，提取先变分后处理核的做法。 | （439）–（441）、B6。在有限格扣除源外方程，取极限后用局部多项式达成逆平方根的型下确界。 | 仍需实际指定向量的低谱质量。 |
| WS-E2 | 按根平方加权会漏掉零槽，不能直接使用普通平移不变性。查阅 [Lyons–Peres 第 8 章](https://www.stat.berkeley.edu/~aldous/206-SNET/Papers/lyons_peres.pdf#page=319) 的质量输运原理和有限集分配。 | R2–R5。先截断双边比值，再按输入平方分配正型。即使响应中心只在标记里可见，具有可测时间原点的部分也全部被扣除。 | 双侧无原点的分量仍在。 |
| WS-E3 | 统计时间分布没有提供单一构型上的路径。查阅 [Biskup 第 3 节](https://www.math.ucla.edu/~biskup/PDFs/papers/CSnotes-final.pdf#page=37) 的梯度闭包与正交投影。 | P1–P6。先在有符号问题中开放可测校正，再删负项得到正图投影与双向速度。中点层号改进质量常数。 | 有限窗口尚无宏观线性长度。 |
| WS-E4 | 逐路径估计会对指数多路径重复计费。查阅 [Lyons–Peres 的 Varopoulos–Carne 证明](https://www.iam.uni-bonn.de/fileadmin/WT/Inhalt/people/Patrik_Ferrari/Lectures/SS14Hauptseminar/book.pdf#page=471) 的 Chebyshev 递推，并对照 [Jacobi 传播](https://arxiv.org/abs/1603.01173) 的摘要。 | （445）–（449）。对固定阶数的相位变换作二阶变分，合并全部符号，再用 Fourier 乘子剥离近层。用有绕行与无绕行的链作精确复算。 | 尚缺同源远距配对上界。 |
| WS-E5 | 非零磁曲率未必使校正有效。查阅 [Dirac sheet 稳定性](https://arxiv.org/abs/hep-lat/0402020) 中有限体积 holonomy 依赖的讨论。 | S、F、T、V。重新分开磁面和电面，直接复算非平坦例，检验其在实际响应权下的资格。以柱条件概率及局部可降低作用证明有界费用下的剔除条件，单独处理实际平坦短臂源。 | T 不符合原长尺度，增长空间中绝对极小背景的分类和源权仍开放。 |

另按仓库工作流程核对公开材料的证明范围，以下仅算方法与版本检查，不计新增回合，不作物理定理引用。[OpenAI 381 形式化范围](https://github.com/openai/math/blob/14ea6cac63e09eabec378c78c21b8c106640cc33/lean/docs/381.md) 用于区分形式化范围与全命题，[Anthropic formal-math](https://github.com/anthropics/formal-math/blob/6bb031d7ecd6f25331359cd20e5d4333f389da9b/README.md) 用于区分声明与具体可执行检查，[DeepMind Aletheia](https://github.com/google-deepmind/superhuman/blob/cec5818b73529a492d37c2cdc09e45d21dd368a0/aletheia/README.md) 和 [社区修订入口](https://github.com/mathcommunity/oai-math-revised/blob/a6ec047dee309f5e1348a0815e3249617edf8870/README.md) 用于来源与复核边界。这些核对没有调用外部模型。

## 下一项判否条件

在原 PA1 和物理角带的同一可行速度与同一权下，先证明 V1、V3 和适用的增长界。若传递没有全进入超低谱，取一个非零积分宏观测试，按（449）选择 ε。在紧支改动绝对极小的剩余部分上，只要同源远距配对在某阶低于（449）右侧，即发生矛盾。若取真实有限格数据，必须另付极限误差。静态平行色分量对矩阵校正的增益严格为零，不能以调节矩阵系数代替对其源权的估计。
