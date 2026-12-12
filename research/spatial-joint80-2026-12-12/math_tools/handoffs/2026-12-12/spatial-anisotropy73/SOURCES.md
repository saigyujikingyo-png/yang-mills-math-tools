# 归一、原件与可反驳的检查

本轮从[第 72 轮固定包](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/2f89fde868002bf37bbe9656e75df47a438bbe08/research/spatial-shape72-2026-12-12)继续。作用、Haar 及相选择接口沿用该轮 [SOURCES](../spatial-shape72/SOURCES.md)。实质输入是第 71 轮的真谱簇计数和第 72 轮的有统一余项的逐阶约化。这里按所给原格构造研究谱，未重审整个存在性论证。

## 文献中的同一斜率

* [Lüscher 1983，式 (67)–(72b)](https://www.sciencedirect.com/science/article/pii/0550321383904364) 的小空间环面计算给出有效 Hamiltonian 的对数项。[BLOCK (1131)](../small-shape73/BLOCK.md) 比较了慢表示相差的伸缩对易子。在本征空间上对易子的整个压缩为零，包括非对角项。
* [van Baal 1989，原刊第 400–401 页](https://lorentz.leidenuniv.nl/research/vanbaal/DECEASED/HOME/JOUR/PLB224_397.pdf#page=4) 直接处理格子转移对数及离散时间。式 (13) 中裸 \(1/g_0^2\) 的对数减项为 \(11\log L/(12\pi^2)\)。本轮 (26) 从真格能级得到同一数。文中用 \(N\) 表格点边长，本轮 \(L\) 即相应的 \(N\)。原刊图及有限体积 Rayleigh–Ritz 结果均未拿来界本轮谱的余项。
* 原刊表 1 把 \(\alpha_2\) 列为 \(7.5714590\cdot10^{-2}\)，[同作者后来的综述式 (11)](https://arxiv.org/pdf/hep-ph/0008206#page=11) 用 \(7.5714590\cdot10^{-3}\)。这里的 \(\alpha_2\) 是势系数，与本轮的裸小参数 \(\alpha\) 不同。若换算 \(4(\widetilde\alpha_2-2\widetilde\alpha_1)\)，两表造成 \(0.272572524\) 的差。复核时应查原件。原刊 PDF 的 SHA-256 为 6d649b13eb809fa8bc29cc7c54e0c3814cb30edafab6db998d2af3445e170b9f。两数均未作为 (20)–(32) 的输入。
* 第 72 轮的 [整数区间](../small-shape72/CERTIFICATE.md) 和 [本轮整数波](../small-numeric73/README.md) 分别给出 (31) 两个独立因子，不以刊物的小数作精度证据。图像、文献及试算所得的方向须另以真谱簇与原格检验。
* 12 月 12 日重新运行工具来源扫描，输出 SHA-256 0315f964b4e7c0be01de5d7bfb09222fef940373bc94e2cdc50066b852d7ea40 未变。[PR 1](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1#issuecomment-7559888707) 核读到第 133 条讨论。未据此额外假定长期相关的指数衰减或固定物理体积的重整化收敛。

## 审稿优先级

1. 在 \(U_h\) 中非交换常背景并非磁作用的驻点。若把固定切片的磁 Hessian 无条件换成协变切空间的压缩，(1124) 会少去 \(2\mathcal C/3\) 的一项。该错误在共线检验中不可见。
2. 跨步回返须在真实半步算子的另一侧求二次 Hermite 频率。仅用端点基态的导数模方，或单用归一电卷积的矩，均不能复得 (1109)。
3. (19) 的指数误差依赖首个五维簇之外的谱隔离和簇内的严格对称性。在允许任意混入两种表示的数据上，不得按 \(1/\kappa\) 的时间尺度直接分离相差 \(O(\kappa^3)\) 的两根。
4. (24) 的三个 \(\beta\) 共用同一对格长，(27) 的五组同一 \(\beta\) 需用逐格权。先用 \(d_\infty\) 替换 \(d_L\) 会在四阶目标内留下更大的误差。真空精确比值和有限统计采样也须分开。
