# 第 54 轮的来源及测试边界

2026 年 12 月 12 日重新运行项目公开源追踪，GitHub、INSPIRE 与 arXiv 结果逐字节等于本日第 53 轮缓存。沿用[同日清单](../sources52/README.md)对于 OpenAI、Anthropic、Google DeepMind 公开方法和代码的版本核查。本次定向检索补看了格点热压与面自旋简并。只采用以下可复核环节。

| 原件 | 采用的步骤 | 不足及最小核查 |
|---|---|---|
| [原四维 Wilson 的格点与尺度](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean)和[作用](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean) | 轴向核正性、物理边长整除及同一反射圆。与[有界代理](../uv53/README.md)合用 | 借用构造输入。没有从存在性假设推出热压界。在 many54 入口另传 --source-root 可复核五个源文件 |
| [Osterwalder 与 Seiler](https://doi.org/10.1016/0003-4916(78)90039-8)及[重复反射](https://doi.org/10.1007/BF01940327) | 对每次真实站点反射分别用常数 1 作比较 | 不要求二幂整分空间圆。用 13 个整除失败的布局核验 |
| [Caselle 等的 SU(2) 低温热压](https://arxiv.org/abs/1505.01106) | 比较 (9) 的物理含义及应预期的低温衰减 | 数值和有效气体描述不能支付沿原构造的统一上端。优先查两圆具有相同空间、裸耦合和截面规范投影 |
| [三维方格 Ising 模型的平面翻转](https://arxiv.org/pdf/1507.05784#page=2)和[简并综述](https://arxiv.org/abs/1612.00060) | 逐平面的自由度能按边长而非体积计数。与多位置表的轴向重排做比较 | 论文讨论三维自旋和相变。这里另构造四维带键、带标签的严格正模型并算带源反射谱，检验 2,048 个陪集的不等式 |
| [旧的固定簇推导](../../../../scalar/thermal_multicluster_rank.md) | 多位置平均和小时间带的构造 | 当 \(k\) 随 \(R\) 增长，早先差分次数及常数均需替换。检验高能初端被忽略时错误的幂乘法 |

搜索中另见若干以已解决质量隙为标题的预稿。本轮未从其声称的结论抽取假设。新计数只需正文中的概率、谱和复分析步骤，最终原作用预算仍开放。
