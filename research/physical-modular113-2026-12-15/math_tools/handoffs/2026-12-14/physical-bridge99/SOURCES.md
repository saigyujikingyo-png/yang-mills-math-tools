# 来源、固定版本和可重复检查

2026 年 12 月 13–14 日 UTC。按委托只做定向原文复核。
本轮一般源巡检沿用[上一轮的 12 月 13 日记录](../../2026-12-13/physical-source98/SOURCES.md)，
没有另外登记阶段、发布或向外投递。
本文中 (1)–(69) 为本地研究推导，外部依赖具体列在下面。
阅读代码与运行证明助理是不同证据，本次未重编外部 Lean。

## 一　原对象

在十月固定提交 [3456e5e](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)
实际读取以下五个文件。

| 原文 | 本文使用与限制 |
|---|---|
| [Gauge/Lie 178–182](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Lie.lean#L178-L182) | 实李代数非阿贝尔且单，未要求群连通。(30) 另计分支平移，(28) 只需恒等分支没有不动向量。圆群不在此列。 |
| [Gauge/MatrixGroup 107–117](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L107-L117) | 原表示实迹与 Frobenius 弦距归一。用于 (3) 的 \(1/2\) 及 (29) 的单边 Hessian。 |
| [Wilson/Law 29–82](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L29-L82) | 面积作用逐面计一次，底为正边积概率 Haar。原条件盒在任意共同钉值处按全部触及内部的面权积分。 |
| [RG/Block 53–72](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Block.lean#L53-L72) 及 [146–163](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Block.lean#L146-L163) | 预测标签的和、给标签后的独立噪声及归一。(2) 发生在最后一次 \(m+1\to m\) 转移。 |
| [RG/History 120–128](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L120-L128) 及 [223–248](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L223-L248) | 同步规变及平移、原裸顶层、逐层推前与 Running 的下标。它们本身不提供 (5) 的相对熵余量。 |

使用 [第 83 轮原核说明](../../2026-12-12/physical-rg83/INPUT.md)、
[第 84 轮 (B7)–(B9)](../../2026-12-12/physical-axis84/RECURSION.md)
及其 [局部估计](../../2026-12-12/physical-axis84/LOCAL.md)、
[群几何](../../2026-12-12/physical-axis84/TOPOLOGY.md)，
[第 94 轮同方盒 (C3)](../../2026-12-13/physical-poweraudit94/COARSE3.md)。
只在长圆原参数上逐带使用，再按 (4) 另接，不要求粗层具有 Wilson 最近邻作用。
[第 95 轮闭路标架](../../2026-12-13/physical-coarse95/FRAMES.md)
只进 (9)–(10) 的可选输入，不用于 (3)、(38) 或 (39)。
支撑相传递依赖[第 97 轮 WINDOW](../../2026-12-13/physical-thick97/WINDOW.md)
的固定正窗、同栏矩母函数及其上游原格局域代理，
或按 [第 98 轮 OPEN](../../2026-12-13/physical-innovate98/OPEN.md) 的条件式用 (3)。
这些前提的角色在各页分开注明。

[LIFT](LIFT.md) 的 (61) 使用[第 86 轮 SPARSE (16)–(17)](../../2026-12-13/physical-confinement86/SPARSE.md)，
补盒与有基绕圈的几何用 [FINITE §1–2](../../2026-12-13/physical-confinement86/FINITE.md)
和 [COMPONENTS §1–2](../../2026-12-13/physical-confinement86/COMPONENTS.md)。
[第 89 轮一般分支](../../2026-12-13/physical-real89/BRANCH.md) 与
[有限因子](../../2026-12-13/physical-real89/DISCRETE.md) 用于核对允许的群和静态轨道。
本卷 (62)–(63) 的局部补平规则、失败标签和原密度换元不依赖该轮的无额外提取结论。
最小核验是 check.py 中的 branch_extension，对非分裂有限扩张做 15,552 次换元。

[MIRROR](MIRROR.md) 的实格反射取自[第 97 轮 CHESS §1–2](../../2026-12-13/physical-thick97/CHESS.md)
和 [ANALYTIC §1](../../2026-12-13/physical-thick97/ANALYTIC.md)。
它只在普通正转移上用[第 84 轮矩形上端](../../2026-12-12/physical-density84/RECTANGLE.md) 的逐盒半长有界性。
第 91 轮 [OBSTRUCTION](../../2026-12-13/physical-stein91/OBSTRUCTION.md) 为精确整除的原胞对照。
未取这一热迹输入时，(53) 及 (64) 两个入口都不依赖 (66)。

## 二　两组 OpenAI 公开数学稿

本次取 [OpenAI/math 0a7d702](https://github.com/openai/math/tree/0a7d702ba75db81ba09de7600adeefcd637588c1)
的文件。两文均按原仓署名 OpenAI。
下列迁移只涉及稿件可见的论证步骤，未使用公开材料以外的推理记录。

* [第 215 组的 Lean 范围](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/215.md) 给的是每个 \(n\ge3\)
  及有限正强度上界的二维方格自由边界自旋二点相关指数衰减。
  读 [rotation.tex](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Exponential-decay-in-two-dimensional-classical-On-models-September-23-2026/build/sections/rotation.tex#L126-L240)
  的不同轴变换、四阶恒等式和非负平方，
  以及 [annulus.tex](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Exponential-decay-in-two-dimensional-classical-On-models-September-23-2026/build/sections/annulus.tex#L1-L140)
  的钉住内外圈与多尺度模态。
  本文 (29) 把有限旋转用于原链接内一组实际探针，(30)–(32)
  用隐藏边的交换子在原 Haar 中扣除不涉及中心边缘的项。
  二维的环带对数收益及符号簇推断没有直接迁移。
  最小核验是 check.py 的 bracket_check，精确比较校正前后平方代价。
* [第 379 组 Lean 范围](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/379.md)
  与[欧氏张量稿引言](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex#L21-L130)
  给出共享对角指标的平均宽度及切割平均的直和反例。
  此处只给有限位置的实际正网络按该价格收费，
  (34)–(37) 用条件独立的原弧后验作逐边随机求积。
  数据是近似概率测度，未把原稿的精确谱点公理延伸成总变差连续性。
  最小核验是 check.py 的 network，独立核对共同标签及相邻三条弧的所有乘积。

分析侧采用 [磁面卷固定提交 55f89ae](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/55f89ae11c46c29888d1422bd838ff66a3277918/research/thermal-tensor-2026-12-13/magnetic/README.md)。
[MAGNETIC](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/55f89ae11c46c29888d1422bd838ff66a3277918/research/thermal-tensor-2026-12-13/magnetic/MAGNETIC.md) 的 (M1)–(M4) 为 (44) 提供真两片和单端积的差异事件，
[PACKET](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/55f89ae11c46c29888d1422bd838ff66a3277918/research/thermal-tensor-2026-12-13/magnetic/PACKET.md) 的换元用旧框架改链接再重算新框架，
[WIDTH](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/55f89ae11c46c29888d1422bd838ff66a3277918/research/thermal-tensor-2026-12-13/magnetic/WIDTH.md) 的短距下端依赖具体 \(r,\beta\) 尺度，
[ELECTRIC](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/55f89ae11c46c29888d1422bd838ff66a3277918/research/thermal-tensor-2026-12-13/magnetic/ELECTRIC.md) 及 [FLAT](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/55f89ae11c46c29888d1422bd838ff66a3277918/research/thermal-tensor-2026-12-13/magnetic/FLAT.md)
保留协变传输并揭示二维和三维价格的差别。
本卷的积分、时距和几何价格之间没有沿用短距范围以外的结论。

## 三　独立的概率和规范场材料

* J. van den Berg、C. Maes，
  [Disagreement Percolation in the Study of Markov Fields，1994，定理 1](https://ir.cwi.nl/pub/1472/1472D.pdf#page=5)。
  对有限状态局部马尔可夫场构造沿失配传播的耦合，使用单点条件 TV 参数。
  [LOCAL](LOCAL.md) 的扩展在指定图步隔距做查询，另计两份真场的失败测试和共同标签。
  (41) 用单个到达事件换回真实外壳边缘，(42) 在目标附近才收这一项。
  原文没有十月连续群的物理条件概率估计。最小复核用 adaptive_cycle 的全部历史。
  [REVEAL](REVEAL.md) 的风险预报、即时揭壳、单起点停止估计及原场上的异常聚集条件
  在本卷给出证明。两个停止上端只用有限步条件期望和指数函数。
* P. Rebeschini、R. van Handel，
  [Comparison Theorems for Gibbs Measures，1308.4117v1](https://arxiv.org/pdf/1308.4117v1#page=3)
  给 Gibbs 比较中的分块思路。这里对任一边界与只在原场抽样两件事分开计费，
  尤其不能把独立边界抽样直接换成适应性选择的后验乘积。
  沿用本项目的[第 57 轮 FRONTIER](../../2026-12-12/pressure-bridge57/FRONTIER.md)
  及[第 86 轮 PATCH](../../2026-12-13/physical-block86/PATCH.md) 作条件边界对照。
* Y. Polyanskiy、Y. Wu，
  [Wasserstein continuity of entropy and outer bounds for interference channels，1504.04419v2，命题 1–2](https://arxiv.org/pdf/1504.04419v2#page=3)。
  欧氏光滑密度的熵比较提示用一个联合实现估对数比。
  (3) 另由紧群末噪声精确推导，不用欧氏高斯扰动替换 Block 的实际噪声。
  复核 Q8 的 25 个轨道对。
* A. Saumard、J. A. Wellner，
  [Log-concavity and strong log-concavity，定理 3.3](https://arxiv.org/pdf/1404.5886#page=13)
  及 [命题 10.1](https://arxiv.org/pdf/1404.5886#page=47)，分别给边缘对数凹及
  Brascamp–Lieb 方差界。I. Gentil，
  [Logarithmic Sobolev inequality for diffusion semigroups，定理 2.7](https://arxiv.org/pdf/1009.3421v1#page=5)
  给标准高斯对数 Sobolev 归一。
  (24)–(25) 只将这些结论用于实线性子空间上的凸延拓。
  原 Wilson 角度的分支、磁通及总变差费用另证。
* B. K. Driver，
  [Convergence of the \(U(1)_4\) Lattice Gauge Theory to Its Continuum Limit，1987](https://mathweb.ucsd.edu/~bdriver/DRIVER/Papers/Drivers_Papers/A1-U%281%29_4-Lattice.pdf#page=1)
  讨论电流扇区的重整化自由场。C. Garban、A. Sepúlveda，
  [Improved spin-wave estimate for Wilson loops in \(U(1)\) lattice gauge theory，2107.04021](https://arxiv.org/pdf/2107.04021#page=1)
  聚焦 Villain 相互作用的回路及拓扑缺陷。
  两者作为对照，未被调用来推出任意裸斜率或原周期两片 Shannon 费用。
  [ABEL](ABEL.md) 的 \(B>8\) 由主角和六面闭合自行确定。
  最小复核为 13,062 张通量面及 990 个时间协方差比。
* 本卷高斯支撑价与字典抽样的直接项目输入为
  [第 98 轮 TRADE (24)–(32)](../../2026-12-13/physical-source98/TRADE.md)。
  [该卷来源页](../../2026-12-13/physical-source98/SOURCES.md)
  分列 Sula–Gastpar 的高斯共同信息、Carlen–Cordero-Erausquin 的投影熵不等式、
  Cuff 的随机字典及原论证范围。此处 (35) 重新证明有限样本上端，
  以 \(L\log L-L+1\) 控制尾部。

## 四　复查时读取的本地版本

以下为 SHA-256。磁面两份与其公开回执相符。

~~~text
41ef2a29a3b63ded0a6a2f300924682f33800b1f28b79190d901ccd5a445229a  math_tools/handoffs/2026-12-13/physical-source98/README.md
fe4ffd9fbd2612a326408a9294884493606c83eec5f5ccae2e1c1764ceae6410  math_tools/handoffs/2026-12-13/physical-source98/check.py
b978a7bfda3a368f1a196aa290812338eac4031b1ed245c772c3d38cafed21ff  math_tools/handoffs/2026-12-13/physical-innovate98/README.md
6a752e690ded9dcf28f4262a63c4ee11ed89f39b3021f5e78a21183d79ab5741  math_tools/handoffs/2026-12-13/physical-innovate98/check.py
167217496ecdb5cebece1e02a6820628194baeceea4bcf0918402da4b606c41d  research/thermal-tensor-2026-12-13/magnetic/PACKET.md
7ac977639855de348ac51b7b87d34976dbd58949d9804d41574b5a085444e394  research/thermal-tensor-2026-12-13/magnetic/WIDTH.md
~~~

另行复跑的两卷脚本均通过，摘要见 [AUDIT](AUDIT.md)。
本卷 check.py 自带有限模型与全部参数，不依赖这些脚本或上述网页。
