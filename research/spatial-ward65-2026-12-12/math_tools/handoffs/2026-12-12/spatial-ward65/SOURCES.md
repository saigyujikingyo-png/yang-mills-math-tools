# 本轮依据、交叉核验及适用范围

## 真实作用与起始判据

* [第64轮固定公开稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/92a063006a655cfbe2ac96a8b706c3cb84593304/research/spatial-record64-2026-12-12) 给出普通 Wilson 迹及同参数扩盒。新起点使用 [UNIFORM](../spatial-record64/UNIFORM.md) 的 \(L_0=4\) 行和[第55轮 (1)–(3)](../pressure55/README.md) 的 .94924896 行。第 265 阶段旧测量的具体覆盖见 [PREFIX](../spatial-record64/PREFIX.md)。新试验没有把两批位置做成一个统计样本。
* [十月轨迹的输入及核对位置](../bulk-five65/SOURCE.md) 与[原群依据](../innovations65/SOURCES.md)列出该两条路线使用的上游声明。这里把给定的存在性构造、极限顺序和支撑相接口作为研究输入。强耦合格点定理只用 Wilson 转移，不依赖连续构造的其他声明。
* 复查 [Chat 研究讨论的最新公开回件](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1#issuecomment-7559888707) 时，PR 共有 125 条评论。非高斯真空及长时返回需对真实联合律检查。此处按条件代价保留两支共根的相关，没有使用该讨论作为质量隙前提。

## 同行计算

[分析侧第 63–64 轮独立稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/a63b7d1a2e2c3d7a5a39114dbe12c20ed5d30631/research/one-way-cut-2026-12-12) 的公开报告已在共享项目以独立入口核对 17 份。第一弦、单面导数、活动量、变核例、绕向符号和一位见证吸收了两侧推导。三点衰减、逐点优化正密度及 24 个 60 根独用边的前缀来自后续回件。本轮另作完整有理核对。最大二矩的条件平均、同向协方差及 (50) 给出了任意树的 (51)。旧版球表小阶数的修正见 [AUDIT](AUDIT.md)。

## 外部对照

* 球面卷积所用的修正 Bessel 函数按 [NIST DLMF §10.25](https://dlmf.nist.gov/10.25)、[§10.29](https://dlmf.nist.gov/10.29) 与[球积分 §10.32](https://dlmf.nist.gov/10.32) 的归一。有限系数均在程序中从正级数重算。
* Osterwalder 和 Seiler 在 [Gauge field theories on a lattice](https://doi.org/10.1016/0003-4916(78)90039-8) 研究强耦合格规范场。这里的数值端点完全由小盒正核和同参压力比较产生。没有移用文献中的体积或耦合常数，也不作最优性声称。
* 旧 16 份场只作固定背景。[bridge.py](bridge.py) 自行按原作用重建每次条件提议并同球谐积分核对。公开附本不含账号、外部消息、推理日志或新的外场链。
