# 可复查依据和原场边界

采用[十月构造固定源码](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)和[该构造的检查记录](https://github.com/yang-mills-group/YM/blob/main/submissions/openai-20261028/docs/checks.md)作为本项研究的起点。依照[克雷原题第 6 页](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf#page=6)，连续场存在及各向同性物理质量间隙分开审核。新论证尚待独立评审。低窗到带词的依赖及相的量词见[上轮来源与接口](../arc-pressure62/SOURCES.md)。

## 方法来源

| 原始资料 | 本轮如何使用 | 需要另验的差异 |
|---|---|---|
| Hastings、González、Kallin、Melko [两副本交换算子，式 (5)](https://arxiv.org/pdf/1001.2335#page=2) | 根据两个副本换接的四因子积，检查 [PURITY (31)](PURITY.md) 的平方根与迹 | 原文讨论量子纯态分区。这里使用普通热圆的两个端片，新的反向比较须证明 (21)，从交换等式本身推不出 |
| Hasenbusch [交换簇的构造与更新](https://arxiv.org/pdf/1512.02491#page=4) | 在给定无向双片时显式保留二元相对取向，逐段核对条件票价 | 交换更新未必遍历。这里有限步只作条件估计，真正独立的是给共同真根后的随机种子 |
| Lüscher、Weisz [局域作用的多层平均](https://arxiv.org/pdf/hep-lat/0108014#page=5) | 在给定原边界后独立运行内部路径，复算粗分段积 | 仍需对共同边界取真正联合期望。对照检验直接去掉该条件的偏差 |
| Reid、Williamson [二元实验信息与损失的积分表示，第 5 节](https://www.jmlr.org/papers/volume12/reid11a/reid11a.pdf) | 对同一实验改变先验，独立用 Euler 积分核查 [PRIORS (24)](PRIORS.md) | 本文的有界前瞻、几何权和末端项使用原格的移动切口。原文未给出这些动力学估计 |

## 交接与版本

* 工具侧[第 62–63 轮合订](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/f567c8e15846298d44bd451ec648a16f24fa8676/research/count-sewing-2026-12-12)中的三端、双臂相对取向、几何选层、前瞻修正和双报告读法为本轮输入。复跑八个模块，另查 MATCH (33)、REPORT (39)–(44)、LAYER (49)。共同层号及取三片时保留的两个同向起点都影响归一。
* 分析侧[真实层得分](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/84789753a0978fc522e1a8b06570307b96e4d38a/research/layer-score-2026-12-12)的三个程序已复跑。旧场只在其给定参数取样。该侧后续回件给出 [SINGLE (34)–(35)、(39)](SINGLE.md) 的单向相对熵和先验校准思路。这里只用公开公式与独立有限例，不赋予它们实测的红外上端。
* [第 265 阶段的原设计](../../../../scalar/mixed_paired_spatial_affinity.md)和[复算入口](../../2026-12-10/audit51/README.md)已按原根及档案重读。本稿的检验仍需另测实际的移动报告。先验、层号和真圆时间不能由旧的删片样本代填。
* 2026 年 12 月 12 日按 48 小时缓存运行资料筛选，并核对[研究 PR 最新可见回件](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1#issuecomment-7559888707)。[OpenAI 数学稿](https://github.com/openai/math/tree/231fff3d84657fd4e36282e32c099d048bbe6b68)、[Anthropic 的形式化项目](https://github.com/anthropics/formal-math/tree/6bb031d7ecd6f25331359cd20e5d4333f389da9b)和 [DeepMind 公开核验](https://github.com/google-deepmind/alphaproof-nexus-results/tree/0647711a71183c1ea492ad60860776617ce1ea88)沿用已登记的版本。这里移用的方法是先冻结可否证的数学陈述，再通过独立实现寻找反例。特别测试了共用层号与独立层号、真实乘积与平均值乘积，以及 \(\zeta\) 在格距平方归一前后的代价。没有引入额外的质量估计或借用未公开的推理日志。

最小复核可从 (3)、(23)、(36) 三处开始。先在一个严格正三态核上重建两个布局的共同起点，再验证有限几何和中每个增量的净系数，最后用均值为零、取两种值的后验验证 (36) 的极值。
