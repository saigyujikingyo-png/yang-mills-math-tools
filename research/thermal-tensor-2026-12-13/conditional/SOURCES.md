# 本轮外部方法和上游适用范围

2026 年 12 月 13 日。沿用 [上一轮十一组来源的轮询记录](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/3c08efe850cf5df22933fcb324a3ac000b31f617/research/thermal-tensor-2026-12-13/feeds.json)
及[张量几何筛选](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/3c08efe850cf5df22933fcb324a3ac000b31f617/research/thermal-tensor-2026-12-13/SOURCES.md)。同日没有重复进行全库扫描。
针对当前换序问题另外核读下列公开资料。下面的编号指本包的手工推导，
列举文献给出方法来源与比较范围。没有据此判断优先权或声称公开了私人推理。

* [欧氏张量工作的引言](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex#L21-L116) 把切割中的共享成本显式化。
  这里据此比较“全局先混合”和“局部先混合”。[BARRIER](BARRIER.md) §3 给相同更新量、不同辅助测度的严格对照。
  [算术张量工作](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L391-L480) 提示将整数证据和实数余量分开。
  [CIRCLE](CIRCLE.md) 将整群轨道和有序对计数保持到最终开根时才舍入。
  它没有直接引用算术张量推论来控制真实 Wilson 核。
* [van Opheusden、Acerbi 与 Ma](https://doi.org/10.1371/journal.pcbi.1008483)
  的逆二项估计对命中前的失败数取调和和。[VOTES](VOTES.md) 以第一票作目标，
  并另导出平方根及一族幂分数。[COINS](COINS.md) 将成功率正负分数幂分别读出，
  只在每个因子已有真实可重试的试投器时使用。
* [Watrous 的纯化定理](https://cs.uwaterloo.ca/~watrous/TQI/TQI.double.pdf#page=80)
  和 [Szegedy 的反射乘积](https://arxiv.org/abs/quant-ph/0401053)
  提供比较语言。[ENERGY](ENERGY.md) 的算子始终在经典条件根上。
  反射允许负系数，未将其当作 Markov 更新。
* [Neal 的多温度转移](https://glizen.com/radfordneal/ttrans.abstract.html)、
  [Nilmeier 等的非平衡路径](https://arxiv.org/abs/1105.2278)
  与 [Sivak、Crooks 的热力学度量](https://arxiv.org/abs/1201.4166)
  用于选择正反顺序和方向费用。[TEMPER](TEMPER.md) 直接用有限步望远镜证明主界。
  慢变化极限只在该节的固定有限模型条件下陈述。
* [Sengupta 的二维规范场综述](https://arxiv.org/abs/0707.4136)
  用于对照圆柱的群乘顺序。[CYLINDER](CYLINDER.md) 实际使用单面 Wilson 密度。
  所有群积分在离散有限格上逐层换元，未把单面替换为连续热核。
* 项目上游 [第 65 轮 TWIST](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/a36cbed8c0bf3cb6b920ff019b747f6845f38f57/research/spatial-ward65-2026-12-12/math_tools/handoffs/2026-12-12/spatial-ward65/TWIST.md) 负责紧群桥双票。
  [第 96 轮五端](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b061c13930eaa1c58499adcccc5bbd5bd0e6180e/research/physical-sheet96-2026-12-13/math_tools/handoffs/2026-12-13/physical-sheet96/GENERATOR.md) 与[温度报告](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b061c13930eaa1c58499adcccc5bbd5bd0e6180e/research/physical-sheet96-2026-12-13/math_tools/handoffs/2026-12-13/physical-sheet96/MIXED.md)
  确定目标与分母。[第 97 轮 LOCK](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/eae00aba0424af54cbf105bd3c5993a643361627/research/physical-positive97-2026-12-13/math_tools/handoffs/2026-12-13/physical-positive97/LOCK.md) 将星障碍推进到随场选位。
  后者基于原链接的读数。先积分或变换紧邻时间键后须重新证明任何阻断结论。
