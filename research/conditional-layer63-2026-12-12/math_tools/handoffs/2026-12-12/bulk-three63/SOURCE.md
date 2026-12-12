# 来源和论证接口

本目录以 [十月构造的指定提交](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464) 为准。原模型与时间日历使用 [uv53 §2](../uv53/README.md) 的同一 Run。以下为依赖关系。新推导均属有限格纸面论证，未在 Lean 内形式化。

## 原 Wilson 场与实际粗化

* [SOURCE (215)–(217)](../bulk-loop61/SOURCE.md) 列出 Patch、Block、History、MatrixGroup 与 backTo 等原定义的提交行段。实际共同站点、惩罚参数和末步轨道条件分布全部沿用这些定义。
* [CALENDAR (331)–(334)](../bulk-two62/CALENDAR.md) 给实际倍率的收据与量词核查。[第 62 轮入口](../bulk-two62/README.md) 记录 32 处行段与 26 份指定提交文件的 Git blob 核查，可由 [verify.py](../bulk-two62/verify.py) 的 --source-root 参数重做。本目录没有引入新的 Lean 源假设。
* 协方差和固定墙的基本切片由 [LOG](../bulk-loop61/LOG.md)、[DIRICHLET](../bulk-loop61/DIRICHLET.md)、[ENTROPY](../bulk-loop61/ENTROPY.md)、[WALL](../bulk-loop61/WALL.md) 提供。周期核上端用 [PROJECTION](../bulk-box60/PROJECTION.md) 和 [HODGE](../variance61/HODGE.md)。长方形原格的小规扩展在 [TRACE §1](TRACE.md) 另作，包含 [LINEAR](../strip-tilt59/LINEAR.md) 和 [PRODUCT](../strip-tilt59/PRODUCT.md) 所需真实正整步的迹比。
* 多层站点读取用 [FRAME](../bulk-loop61/FRAME.md)、[REPLICA](../bulk-loop61/REPLICA.md)、[TRAIN](../bulk-two62/TRAIN.md) 与 [SIGNAL](../bulk-two62/SIGNAL.md)。全图双边主项的下端是 [BROAD (365)](../bulk-two62/BROAD.md)，新增的是在 (406) 范围内的上端。末步参考测度和整数熵用 [DENSITY (285)–(287)](../bulk-loop61/DENSITY.md)。

## 时间方向和压力

* [relative-pressure61](../relative-pressure61/PRESSURE.md) 和 [arc-pressure62](../arc-pressure62/BAND.md) 提供完整 Gauss 正转移与双缝比较的起点。本文对两个独立抽取的臂长标签按条件核构造混合，所有实际分支均为真实整数步的 Wilson 周期律。为估计斜率允许使用同一算子的正实谱幂，未给非整数步赋予真实时间路径含义。
* [variance62](../variance62/README.md) 是 [AUDIT](AUDIT.md) 与 [AUDIT2](AUDIT2.md) 的独立核查对象。本文的新上端没有借用该目录中从短圆到正物理时间的任何外推。
* [innovations62](../innovations62/README.md) 及 [DOUBLE](../innovations62/DOUBLE.md) 给有条件的低谱排除。把 (465) 与该接口相接时仍须验证其中要求的方差条件，且要在同一提取上取得相应上端。本文没有假定 (465) 成立。

## 计算的用途

[check.py](check.py) 和 [geometry_check.py](geometry_check.py) 只使用固定模拟矩阵、有限格差分与线性代数。它们验证公式、归一化和实现中容易混淆的端点方向，不能核证全部不等式的统一常数，不能代替有限格分析证明或原构造证明。除 Python 3 与 NumPy 外不需额外依赖，核查相对链接时需保留相邻交接目录。
