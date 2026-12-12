# 版本、来源与独立复算

## 交接内容

* [外界推进](FRONTIER.md) (3) 是逐有限格的原场上界，(4) 是尚待证明的路径条件，(5) 是条件成立后的相一致质量下界。固定 \(h,L\) 先去截止再扩盒。[方差版](VARIANCE.md)只读原场前缀，不给远片赋值，输出有界源的协方差衰减。两者分别使用真实混合壳边缘与真实单份壳边缘，不能混同。
* [八块判据](README.md)只需在固定物理周期的辅助环面上使用八次边缘平均。辅助环面用原裸耦合，没有假定它与原方盒有相同的极限态。[熵分摊](ENTROPY.md)、[分数矩与低秩近似](TILT.md)允许先考虑简并。[原盒例外判据](SCREEN.md)和[分层判据](LAYERS.md)各有自己的条件，未将它们当成无条件输入。
* 反向核验先看[四边环](ENTROPY.md)第 3 节及[无钉方差限制](FRONTIER.md)第 6 节。局部规范冗余能让所有无钉单胞读数完全消失，带钉时仍可传递环路。该反例保留普通 Wilson 法则，维数和群有变化，故只能用于否证这种抽象推理。

## 原稿和本地衔接

采用 Yang–Mills 组 [2026 年十月固定提交](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)。2026-12-12 按该提交的 [SOURCES.sha256](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/SOURCES.sha256) 在本地重新校验以下六件，结果均为 OK。所用原构造是本轮前提，此处没有重编译 Lean。

* [PublicWilson.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L19-L90) 与 [Law.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L22-L87) 给普通面权、积 Haar 和原几何。核对胞图时只列面内链接起点，同一正方形只涉及三个可能的起点。将四个方向正负差全部列出得到 20 个邻居。
* [Scale.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L28-L100) 给原物理周期是 4 的倍数和格距倒数为整数。[Continuum.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L25-L43) 给家族量词。因此胞数取 \(4\lceil R/(4h)\rceil\) 而非假定 \(h\mid R\)。
* [MatrixGroup.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L104-L141) 给原实迹归一。[RawAxis.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Pert/Asymptotics/RawAxis.lean#L13-L44) 的原轴斜率和误差说明固定强耦合段的核查无法覆盖最终端点。
* [正转移和两态整数扩盒](../pressure55/README.md)第 2、4 节给沿任一轴含规范投影的正转移以及非整数阶二态极值。[对片纯度](../../../../scalar/opposite_slice_purity.md)用半圆核的平方。[有界带源](../uv53/README.md)和[低能窗下界](../thermal-entropy/ENTROPY.md)第 1 节提供从原场到支撑相的接口。最小核验是有界差分源在两个固定反射间距保持正读数及其比值，再由同一有限热圆的正谱展开传到大间距。

## 外部结果及边界

* [P. Rebeschini、R. van Handel，arXiv:1308.4117v1，定理 2.4 和推论 2.6](https://arxiv.org/pdf/1308.4117v1#page=8) 提供 Gibbs 比较及分块更新的背景。经典比较依赖影响矩阵的衰减条件。此处在强耦合演示中逐链接直接耦合，核对每条链接六个面和每面三个其他链接，总和至多 \(18\beta\)。[外界推进](FRONTIER.md)用的原场前缀方差矩没有从该文自动得到。
* [Y. Polyanskiy、Y. Wu，2022-10-20 讲义稿，定理 33.6](https://people.lids.mit.edu/yp/homepage/data/itbook-2022.pdf#page=570) 给多种强数据处理系数和最大相关的联系。本文[双层推进](LAYERS.md)第 2 节直接证明在指定两输入平均律下可用的方差比，避免把对所有输入的上确界与当前输入混用。核验二值输出时方差比等于条件成功概率的方差除以边缘 Bernoulli 方差。
* [C. Daskalakis、Q. Pan，arXiv:1612.03164，定理 2.1 和推论 2.4](https://arxiv.org/pdf/1612.03164#page=5) 的平方 Hellinger 次可加性涉及同一有向无环图的邻域边缘。此处实际使用一侧真实前缀下的条件律链式上界。主文用 \(G(t)=(t-1)^2/[2(1+t)]\) 逐步证明系数 4，复算在 256 叶自适应树上同时检查各步密度比、归一和终端距离。不能简单相加无条件的单块距离，四边 Wilson 环给直接否证。

## 复算

在项目根目录用 Python 3.10 以上标准库执行以下命令，无需联网和外部数据，不写文件。

    python3 -B math_tools/handoffs/2026-12-12/pressure-bridge57/check.py

脚本 SHA-256 为 47912f6c9297535e38679be847387cb954b78463ca2d27c16d292995aa633a25。

1. 八块阈值比较为 \(29986576/31640625>1297/1369\)，增长余量为 \(258289/2048000>1/10\)。指数上下界用正项级数和几何尾。枚举薄环面 12288 面、十六核心覆盖和强耦合尾界。
2. 逐邻居展开首五层四维球，基数为 \(1,21,131,471,1251,2751\)，再由五元组组合式核对 \(1\le L\le250\) 的三次壳数和染色常数。对 16 条带非空交的抬升路径从实际边界重新构表，检查钉与内部、壳、旧区域和外界的相交，以及每次候选数递推。一般的无界长度结论由文中累积和计数证明。
3. 直接积分四条时间链接，核对 15 个近片真子集与远片独立而 \(Z(4)=65537/65536>1\)。对同一个二维 Wilson 模型的空间环路过程，在时间周期 16 上逐条积分完整前缀，检查同核收缩、外界数据处理和总路径矩上界。最后用精确有理数核对近钉后的方差下界。输出中的小数仅供阅读，所有断言均用整数或有理数。复算没有验证四维弱耦合端。
