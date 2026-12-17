# 第 87 轮　来源和交叉核对

2026 年 12 月 13 日，沿用[十月固定树](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)及[原给定运行](../../2026-12-12/physical-rg83/INPUT.md)。第 83 至 86 轮的纸面输入见[上一轮来源表](../physical-shear86/SOURCES.md)及本轮各页的逐式链接。尤其保留同一原始三维空间周期、Gauss 投影和所有热扇区。原盒上的两个限序应用于 [FIXED](FIXED.md) 和 [COARSE](COARSE.md) 时，采用 [EveryPhase/Extension](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Extension.lean#L50-L74) 的同一批相、[第 52 轮的有界回拉](../../2026-12-12/uv53/README.md) 以及[第 61 轮有限格镜对](../../2026-12-12/relative-pressure61/MIRROR.md)。手稿中的新不等式没有并入十月的 Lean 证明。

## 针对本轮的核验

* [Giusti 与 Meyer 的热动量路径积分](https://arxiv.org/abs/1011.2727)和[有限体积的时空对称](https://arxiv.org/abs/1211.6669)以接缝配分生成动量矩。[后续综述](https://arxiv.org/abs/1310.7818)讨论这一方式和热力学量。这里要从只保证离散格规变和置换反射的历史推出实平移标记。不能把连续 Poincaré 变换预先当作有限扭盒的对称。有限方向的检验在 [stagger.py](stagger.py) 用真实三维有限群面展开与斜层核比较，另读一遍漏缝的结果。
* [Kolountzakis 与 Révész 的支集约束问题](https://arxiv.org/abs/math/0302193) 提供正定函数与非负三角多项式之间的比较。[一维紧支自相关的平方根及高维限制](https://pure.psu.edu/en/publications/convolution-roots-of-radial-positive-definite-functions-with-comp/) 用于核对 [MOMENTS](MOMENTS.md) 的维数范围。本文直接证明所用的一维版，且给出二阶、四阶的取等检验。仅凭归一化、正定性和消失频带得出的界在这些例上不能加强。
* [分析侧的九倍长宽比、原点合并与实伸缩稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/43a48e44d42d51eb86ef63a1a98934e884632afe/research/six-questions-2026-12-13) 改进第 85 轮的有限纯度种子。前提是同一张第二层形状表上的**全热迹**。不以小盒经验纯度代替。已核对该 ZIP 散列并另行解包，带 16 份旧场重跑 31 项及 35 条 Lean 标量检查，两套程序分别核过 56 个区间与 11,501 个终止小矩形。本轮自己的两片判据不依赖该改进。实伸缩另需无界阶系数费用，不能把实正几何上的几项采样当作伸缩预算。
* 原物理应力、整图商、热斑块的书目与接口分别见 [AUDIT](../physical-stress87/AUDIT.md)、[THERMAL](../physical-transport87/THERMAL.md) 与[逐面强度](../physical-plaquette87/ANISOTROPY.md)。层级仪器保留真实推送，商群结论中的附带标签不向一般可观测量免费删除。

* [单立方体充分条件 v7，定义 42](https://hexagonmath.org/pdf/2610.00341v7#page=25) 固定所有外侧活动边，按二周期平移分组计算 Wasserstein 影响。本轮 [FOREST](FOREST.md) 独立分析该输入的可达性。论文的充分性推论仍保留。

## 公开动态

本轮调用共享工具箱的公开源入口，沿用 48 小时缓存及前轮模型方法核查。研究 [PR 1](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1) 当前可见最新研究评论仍为 ETD44-NVLB。对外部的模型成果只取公开论文、代码和形式化接口。实际迁移的方法是先固定一张数量有限的读法表，用正投影挑出一项，再允许体积和截止变化。特意保留单独的反向测试，检查丢掉接缝、偷换支架、把奇异 Gram 当可逆等做法。此轮没有从新的模型声明或预印本取得任何未证明的 Wilson 大时距上端。
