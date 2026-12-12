# 使用的连续理论接口和外部比对

问题取[克雷原题第 6 页](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf#page=6)。本轮使用用户指定的[十月 Wilson 构造](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)，只在其给出的序列和相上陈述条件结果。[构造检查记录](https://github.com/yang-mills-group/YM/blob/main/submissions/openai-20261028/docs/checks.md)与新增论证分开。新增论证仍是纸面证明。

## 1　传递到指定相所需的输入

1. 每个原群保留原酉矩阵表示、空间、热圆与调参。原周期是 4 的整数倍，允许物理单位在原格对齐。先固定 \(R\) 及每个有限布局按原轨迹细化，再按原大体积抽取；在一个盒上的有限个组合可取共同阈值。[原一步和核的源文件](../bulk-loop61/SOURCE.md)列出实际回拉。
2. 对上述构造的任一支撑相，若有开窗正谱权，按[低能探针和稠密性](../thermal-entropy/ENTROPY.md)与[原格实现](../innovations60/README.md)，可在任意严格放宽的开窗内取有贡献的局域正时间词。通过原相连续性和支持集进入正权的混合读数。对每个固定反射距离先取有界代理，作真实的空间或时间平移和所需的有限差。反射平方只有同一相的非负贡献。选代理只用有限多个**固定**时距，不要求随 \(R\) 的指数精度，也没有从单个基本两点函数推断整个谱。
3. 具体用到两件事。短段用第 60 轮 (29)–(31) 给固定幅界、平移 Lipschitz 界及任一固定对数时间范围内的 (22)。长段用第 54 轮 (5)–(8) 的单簇空间差给有界带核、真空对角零和逐项 \(C/R^3\) 上端。两套见证在同一提取取交集。实场词足够，复杂见证先分解实虚部。相的范围不从混合几乎处处径自扩大到任意抽选的边界真空。

## 2　相关工作、来源和适用差异

* [Fröhlich、Israel、Lieb、Simon](https://www.math.caltech.edu/SimonPapers/93.pdf)的反射正性工作给出了通过格面分割的背景。[实际斜向两层切口](../innovations59/DIAGONAL.md)需保留切向扭转。[第 60 轮](../dual-innovation60/README.md)将原双臂方差和热信息量连接。工具侧提出用普通时间 KMS 在斜向延拓后压低中缝费用，本轮将它与沿横轴插值矩阶及原两片条件信息合用。对照[整行动量法](../row-momentum/MOMENTUM.md)和[不同周期格的反例](../replica-shift/BRIDGE60.md)。
* [Giusti 与 Pepe 的移动边界工作](https://arxiv.org/pdf/1311.1012)和[高温热力学计算](https://arxiv.org/pdf/1612.00265)使用移动边界研究 SU(3) 热量。这里四个最终周期均为普通周期，裸格不变，严格需要低温上端。相关数值及其连续外推不提供所需的估计。
* [Chat 在研究 PR 的最近可见评论](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1#issuecomment-7559888707)仍为 ETD44-NVLB。已核对 [PR](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1) 可见记录。另见[同轮创新方差的外部审计](../innovations61/SOURCES.md)。所需的同轨迹温度依赖没有从外部结果取得。
