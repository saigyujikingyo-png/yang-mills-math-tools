# 来源与复核范围

本轮为 2026 年 12 月 3 日的非编号工具补卡，依赖 [短圆纯度](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/slow-bridge-purity-2026-12-03)、[物理厚桥](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/slow-bridge-transfer-2026-12-03)及[上游遗漏热权](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/53ff73d49c336eab4c7fb8245515601847be753b/research/propagated-inner-arms-2026-12-03/scalar/shear_omitted_floor.md)。本卡没有把理论对照模型的结果作为原场输入。

| 外部来源 | 取用的步骤 | 前提和最小复核 |
|---|---|---|
| [Della Morte 与 Giusti，arXiv:1012.2562](https://arxiv.org/pdf/1012.2562#page=9) | 转移与对称投影，中心电通量和旋转、平移分别处理 | 原文数值实施为 SU(3)。本卡只用对称分解，SU(2) 的短圆判据另由特征标推出。十二态模型直接核实三循环迹。 |
| [Blossier 等，arXiv:0902.1265，式 (2.2)](https://arxiv.org/pdf/0902.1265#page=4) | 两个时距的相关矩阵组成广义特征值问题 | 本卡只需正算子的变分方向，无需大时间渐近拟合。反例把剪切权冒充另外类型将产生误报。 |
| [Anderson 与 Trapp，Shorted Operators II](https://doi.org/10.1137/0128007) | 对照正算子在子空间的极值和正补全 | 只取方法背景。有限秩补全的因式分解、秩容量和有理二分都在本卡独立给出。 |
| [Zhou，导数再生性质](https://doi.org/10.1016/j.cam.2007.08.023) | 以核特征的参数导数插入多项式 | 所需指数核在环境空间解析。直接用幂级数和混合导数上界 \(1,2,7,34\) 核查，不引用一般核的误差结论。 |

本轮运行项目公开源扫描，复用 48 小时内的成功记录。12 月 3 日 04 时 UTC 覆盖 [YM 公开审阅库 319ecd52](https://github.com/yang-mills-group/YM/commit/319ecd5274241200b27bb5b143a59133fd670ea6)、[Gaugefields.jl 556d63fd](https://github.com/akio-tomiya/Gaugefields.jl/commit/556d63fde9e7cdd75d015dcb3a5f92117a6a5d6a)及 arXiv 数学物理、格点。12 月 2 日 16 时 UTC 的缓存包括 INSPIRE、SDPB d1877a06、[OpenAI 数学 3344da59](https://github.com/openai/math/commit/3344da59991ed94f9ba711217b29c1d760badfa6)、[Anthropic 形式化 487d5598](https://github.com/anthropics/formal-math/commit/487d55985d80f85f6b749248c513ec43eae38336)、[Anthropic 费马 6e837e75](https://github.com/anthropics/fermats-last-theorem/commit/6e837e75355538c7f80bab5b956861e86c4eacc2)、[DeepMind Superhuman 9b620a92](https://github.com/google-deepmind/superhuman/commit/9b620a92886b3a7655b30ddcfe36e725e9596509)和 [AlphaProof Nexus 0647711a](https://github.com/google-deepmind/alphaproof-nexus-results/commit/0647711a71183c1ea492ad60860776617ce1ea88)。这些版本只作覆盖标记。本轮没有据此增加动力学前提，也没有从公开文章推断内部模型的隐私过程。
