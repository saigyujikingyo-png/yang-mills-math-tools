# 原文和本轮的独立检验

目标按 Jaffe 与 Witten 的[克雷原题第 6 页](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf#page=6)区分连续存在性和谱隙。作为研究假设采用[十月构造固定源码](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)。其公开检查进度见[核验记录](https://github.com/yang-mills-group/YM/blob/main/submissions/openai-20261028/docs/checks.md)。本轮没有重编整个外部构造。物理推论须经[支撑相接口](../relative-pressure61/INPUT.md)。对原格真迹的有限估计可以单独审核。

| 原件 | 本轮使用 | 需要另验的条件和最小测试 |
|---|---|---|
| Lüscher，[欧氏格点规范理论的正转移矩阵](https://doi.org/10.1007/BF01614090) | 普通周期的核约定及 [WARD (48)](WARD.md) 中的单面插入 | 原始出处见 [DESY 记录](https://bib-pubdb1.desy.de/record/396349?ln=en)。此处独立以电层正型核重建相应论证。换轴时保留全部中心扇区。按两个不相同的时间长度检查共同体积项 |
| Sakai 与 Iwata，[不同正阶的 Rényi 熵锐界](https://arxiv.org/pdf/1605.00019) | 对有限概率向量比较不同幂和。取二态极值受用的一段 | [PROOF (2)](PROOF.md) 给可数谱直接证明。横向未知谱另需旧立方记录与 (6) 两端，只有一个正幂下端时，页末稀尾对照使增益消失 |
| Bayer 与 Teichmann，[Tchakaloff 存在定理的证明](https://arxiv.org/pdf/math/0502473) | 在紧群实矩阵坐标上保留有限阶矩的正权节点 | 只给存在性。[CUBATURE](CUBATURE.md) 给实际四元数节点及误差。正权和矩阶不足以保证更新后自动保持原配分 |
| NIST DLMF 的[求积规则 §3.5](https://dlmf.nist.gov/3.5)、[Bessel 导数 §10.29](https://dlmf.nist.gov/10.29)、[积分 §10.32](https://dlmf.nist.gov/10.32)和[角展开 §10.35](https://dlmf.nist.gov/10.35) | 校验球面半迹、正余弦展开和 Gauss 节点的归一 | 另以有理级数核对尾项。用有限概率核测试重权方向，再在 16 份原构型上对比原作用之差。两类测试都不提供目标纯度 |
| [第 265 阶段原案](../../../../scalar/mixed_paired_spatial_affinity.md)与[第 51 轮核验](../../2026-12-10/audit51/README.md) | 原平衡根、旧前缀、真实弦数、逐根工作区间 | 24 根、72 个档案不是 72 份独立链。新旋转表及新估计器分别要求其自身的真实条件律 |
| [第 55 轮 SU(2) 配对展开](../pressure55/SU2.md)、[同参逐格增长](../../2026-12-03/adaptive-seed/GROWTH.md) | 有符号绕数表和整数伸长的起点 | 独立检查 [22 个顶点、四轴与旋转](../record-review64/README.md)。所有原场估计仍需识别是不是在同一裸耦合上使用 |

## 交接与来源筛选

分析侧给出公平报告 (19) 及连续旋转后揭的方法。其球根核用两端各五钉的积分。本文 [ROTATIONS](ROTATIONS.md) 与 [ONELAW](ONELAW.md) 用直接六钉，独立检查角矩及方差，保留两种不同的条件化。该侧的距离二障碍及正反扫促使我们检查 [FROZEN](FROZEN.md) 的同片邻面和 [WARD](WARD.md) 的任意时间跨度。式 (52) 的二次多项式上端由该侧复核时补入。工具侧[第 62–63 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/f567c8e15846298d44bd451ec648a16f24fa8676/research/count-sewing-2026-12-12)的共同报告、删片热矩与双分支约定仍使用各自的真实律。

2026 年 12 月 12 日按 48 小时缓存核验公开来源。沿用[第 63 轮的官方版本表](../conditional-layer63/SOURCES.md)与[研究 PR](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1#issuecomment-7559888707)。OpenAI、Anthropic 与 Google DeepMind 的公开数学方法在这里用于分离候选、独立重写核验程序和构造反例。具体测试为 Decimal 区间对有向整数区间、四元数角展开对对称幂矩阵元、全轴逐项求和对历史前缀和。没有从模型的研究说明引入新的物理前提。正文、数值回放和外部形式化各自保留证明范围。
