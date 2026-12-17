# 输入、复核和边界

## 1　从裸格到同一张实表

沿用 [OpenAI-YM-20261028 的 3456e5e7 原件](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM) 所指历史。
项目从构造输入到实形状表的衔接见[第 91 轮来源表](../../2026-12-13/physical-renorm91/SOURCES.md)
和[第 100 轮回传](../physical-roofaudit100/BRIDGE.md)。本卷各定理均以相应上游命题为前提。
保留固定紧群、裸参数和原历史，先固定有限的物理长度、形状、缝和精度。
充分晚的外盒各自给充分细的格，格距门槛可依赖外盒。
在同一提取上先细化再扩盒，逐个有限前缀共同实现。跨尺度优化用得到的相容实表。
指定支撑相与混合态之间的传递须保留 BRIDGE 的相内低窗、原提取及计数假设。
没有用热迹中有限格真空的唯一性替代这一步。

* [第 85 轮 PRESSURE](../../2026-12-12/physical-thermal85/PRESSURE.md)
  和 [ROOTS](../../2026-12-12/physical-thermal85/ROOTS.md) 给形状和有序根输入。
  [第 86 轮 SEAM](../../2026-12-13/physical-shear86/SEAM.md) 给真实换轴，
  [第 87 轮 INTEGER](../../2026-12-13/physical-shift87/INTEGER.md) 给整动量，
  [第 89 轮 PLANES](../../2026-12-13/physical-seed89/PLANES.md) 给保标记实支。
* [第 102 轮](../physical-stiff102/README.md)、[第 103 轮 ANGLE](../physical-affinex103/ANGLE.md)、
  [TRIANGLE](../physical-flataudit103/TRIANGLE.md) 和[第 104 轮整数恢复](../physical-integer104/README.md)
  用于热秩、有符号组合和标记上端。第 102 轮已有的 Lean 接口不覆盖本轮的新式子。
  [第 105 轮](../physical-segments105/README.md) 的小空间谱仅供分支、电型和热导数部分使用。
* [第 92 轮 ROOF](../../2026-12-13/physical-spectral92/ROOF.md) 用于 FILTER 的纯幂版本。
  [逐层计数](../physical-exaudit106/README.md) 舍去这项额外输入，
  改用 BRIDGE 的三次幂验收。热流与中性卷各自保留它们列明的上游命题。
  不能把同一层的中性投影、所有电荷和总动量零副本换成同一个分母。

## 2　外部文献与更新

[Kaidi 与 Perlmutter](https://arxiv.org/abs/2008.02190) 研究二维共形场论中离散谱和整数性的约束。
这里依靠各实形状的热迹、整数标记和逐根重数，未借用共形对称性。
[二维热场两点函数的相对论 KMS 条件](https://arxiv.org/abs/math-ph/0609088)
及其[多点扩展](https://arxiv.org/abs/1103.3609) 可供比较延拓的范围。
本卷没有假设有限环面的斜轴谱满足无限体积能动量锥。

[二维 Heisenberg 的小各向异性](https://arxiv.org/abs/2611.01532) 和
[张量重整化群路线](https://arxiv.org/abs/2612.06189) 用于方法筛查。
前者不提供四维双缩放估计，后者提出了研究路径。
两篇均未作为这里的 Wilson 冷端费用界。12 月 14 日复查本仓及两份上游仓的拉取请求，
本仓[第 1 号请求](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1)
仍单列。未从更新摘要补入低温假设。

## 3　离线证据

[主脚本](check.py) 锁定第 265 阶段的 [24 根原诊断](../../2026-12-10/audit51/data.json)。
它包含整数和分数恒等式、浮点积分及带解析余界的有限对照。
同轮各卷的独立脚本列在本轮卡片。完整离线复算见发行包根的 replay-all.py。
没有新增生产链，没有从有限样本给热迹冷端背书。
