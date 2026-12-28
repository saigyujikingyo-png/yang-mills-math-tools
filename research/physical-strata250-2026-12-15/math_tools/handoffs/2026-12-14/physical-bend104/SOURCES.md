# 第 104 轮的来源与复核边界

2026 年 12 月 14 日。以[第 91 轮的原运行、纸面假设和版本](../../2026-12-13/physical-renorm91/SOURCES.md)、[第 100 轮的相与共同形状接口](../physical-roofaudit100/BRIDGE.md)为起点。完整的指定相结论要求这两层都成立。物理存在性背景见[十月构造核验组的报告索引](https://github.com/yang-mills-group/YM)。关于质量隙的要求按 [Clay 的问题说明](https://www.claymath.org/millennium/yang-mills-the-maths-gap/) 保留。

## 逐项对照

* [Lüscher、Narayanan、Weisz、Wolff，Schrödinger 泛函](https://arxiv.org/abs/hep-lat/9207009)。同样从边界响应读耦合。该文用空间周期、时间端值。这里的格盒固定四个方向盒皮的全部切边，须重算鬼场、法向及切向边条件和接触项。见 [SLICE](SLICE.md)、[HESSIAN](HESSIAN.md) 及[独立重算](../physical-boxaudit104/README.md)。
* [十月源树](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM)内的 [Gauge/Colors](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Colors.lean#L179-L184) 固定度量，Push/LOOP_COEFFICIENT 的 ContinuumTrace 与 OneLoop 区分合并符号与极限输入。RG/History 中的实运行条件另见[覆盖审计](../physical-coveraudit104/README.md)。本轮对数系数从有边界的有限和重算。系数吻合不足以转移有限误差。
* [OpenAI，Sharp mass bounds for the two-dimensional O(4) model，固定稿](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Sharp-mass-bounds-for-the-two-dimensional-O4-model-September-23-2026/paper.pdf#page=12) 的第三节，特别是命题 3.4 及其在尺度迭代中的用法，提示在公共输入上比较相邻两层的刚度。本地读件 SHA256 为 `e87f407df77777cadabcce10347533a68e7744be365ecd40c9602acc1129baac`。二维标量的对数来自不同的积分。四维本轮分别用两次有序插入及单次闭路插入，见 [SPIN](SPIN.md)。
* 近期文献另核 [张量重整化路线](https://arxiv.org/abs/2612.06189)、[量子场论构造的讨论](https://arxiv.org/abs/2612.00046)、[格规场上的李导数](https://arxiv.org/abs/2608.05415)、[不同方向耦合的情形](https://arxiv.org/abs/2611.39042)及[三维圆群](https://arxiv.org/abs/2611.38488)。本轮未从其中引入四维各向同性物理厚度的谱上端。挑选标准为同群、同标度及能保留未约去的全部谱重数。
* 以项目读源脚本复查 11 路记录，含 [OpenAI math 的 PR 8](https://github.com/openai/math/pull/8)、[Yang–Mills 核验组的说明](https://github.com/yang-mills-group/YM/commit/319ecd5274241200b27bb5b143a59133fd670ea6)。本轮检索到的公司形式化工作用于区分带前提声明与逐项重放。未将其他问题的形式化范围并入本轮。

## 计数、正式接口与旧样本

[第 103 轮的条件桥](../physical-bridgelean103/README.md)与本轮的物理估计分别核算。另在项目的独立 P0 包中核对了 Round102Interface 的量词与常数。固定件 SHA256 为 `74c420b01a3181c71167dc9a50495e6d097f32aa284dfe3874cce5408ab6f869`，独立 ZIP 哈希为 `aeaabc1ec8e52fae73939af5fa21e8a1c00f663829123257c70991bb496f2f81`。隔离解包重编并从空核重放项目及依赖，24 模块、2308 个声明、1595 个定理常量。P0 属于独立交付，未随本包分发。本轮的新推导均须按纸面证明审阅。

沿用 [LEGACY](../../2026-12-13/physical-speed94/LEGACY.md) 和 [audit51 的原数据](../../2026-12-10/audit51/data.json)。用 [check.py](check.py) 先核原件哈希，逐根保留两支。24 根、3457 项的均账读数约 0.000164473，为旧目标均账的 20.91 倍。它针对旧读取器的上端，无法判定同一原场是否达到目标。没有新增生产链，也没有把一个样本拆作两个独立事件。
