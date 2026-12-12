# 依据、独立复核与反例范围

## 1　指定构造

十月轨迹按 [OpenAI-YM-20261028 固定提交](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)。本目录只用真原概率，在离散格上证明纸面结论，未宣称该提交已形式验证 (839)–(928)。三处原定义在本轮按文件 SHA-256 重验。

* [MatrixGroup.lean 87–119](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L87-L119) 给忠实矩阵、归一价格和弦长关系。颜色与表示的归一分开。全文实正交李基用忠实表示的度量，\(\pi\) 的矩阵范数另按其自身维数归一。
* [Wilson/Law.lean 32–102](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L32-L102) 给出 Wilson 权和原归一。原四维周期格仅用正向边和每张几何面一次。热浴每根原边独立速率一，扩散正算子取 \(-\beta^{-1}\Delta+\nabla S\cdot\nabla\)。这两种时间均为人工动力学。
* [Scale.lean 28–117](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L28-L117) 给嵌套格距和周期整数性。在轨迹应用时另写明用到 \(L\ge\beta^2,\ \log L=O(\beta)\) 或 \(a^2\beta\to0\)。这些关系无需作为原定义的内容。即使不使用任何粗层，满足正文各自条件的普通 Wilson 格也适用。

## 2　独立审计的上游

复核 [SECTORS](../spatial-maxwell66/SECTORS.md)、[PERIMETER](../spatial-maxwell66/PERIMETER.md) 及 [COST](../spatial-perimeter67/COST.md)、[FLOW](../spatial-perimeter67/FLOW.md)、[TUBES](../spatial-perimeter67/TUBES.md)、[WIDE](../spatial-perimeter67/WIDE.md)、[MOMENTS](../spatial-perimeter67/MOMENTS.md)、[NETWORK](../spatial-perimeter67/NETWORK.md)、[RATE](../spatial-perimeter67/RATE.md)。截至本轮读取的版本，未发现需要撤回结论的缺口。重点是以下细节。

* 两端用同一份真实时间规沿开放弧传递，补弧保留 Gauss 投影。环境延拓的独立噪声只按**一条路径中不重复的无向边**使用。不同路径之间会共享边，先按同一环境导数合并，再平方。
* 二进流的最后一级从 \(r/2\) 到 \(r\)。开盒内电势流的路径分解按电势严格下降，抵消不会把带符号流的平方项偷偷换成命中率平方。外部使用命中率上端时按每级的边集和截面宽度计。固定开盒后送体积，才放开开盒。
* 长管的条件矩和密度是在真实外部上先取平均，分离的管才在共同外部下条件独立。对 \(u/\beta\to0\) 的小范数比较，(24)–(31) 保留真实管内方差和 \(o(u/\beta)\)。小概率内管偏移不能只付一次无尺度的常数误差。
* [RATE](../spatial-perimeter67/RATE.md) 中 (44) 的线性 Young 费用使用 \(D_0=C H^5\) 和参数 \(D_0/(\beta^{3/2}\sqrt{\log\beta})\)。之前的 Hölder 已将系数总量收进 \(D_0\)，不再额外乘 \(H^3\)。(45) 是对未归一双中心权表逐对转移，近对总量按 \(C H^5/r^2\) 收取。先把每一行归一后用其最小行质量支付会丢失此幂次。

本轮直接依赖 [矩形周长 (52)](../spatial-maxwell66/PERIMETER.md)、[环境核和单步上端 (1)–(6)](../spatial-perimeter67/COST.md)、[有限开盒流 (7)](../spatial-perimeter67/FLOW.md)、[偶周期任意面集 (32)](../bulk-next58/SKELETON.md)、[任意周期删面 (168)](../variance64/CENTER.md)。[MOMENTS (33)–(34)](../spatial-perimeter67/MOMENTS.md) 为三维有限域条件协方差的直接前身。本轮 (878)–(883) 补足条件熵、外部锚点、对数与多层乘积。未把这些有限域结论直接用于随格距增长的域。

## 3　易误用的方向

* 给定两片后的 \(H\) 不是绝对可恢复的表。非平凡中心上有整层共同的精确均匀变量，给定额外一根精确垂直边还会删除连续信息。只有商群的最近中心配真实标架才直接给 (884)。若群有连续中心，伴随微分有核，本轮的恢复证明不能覆盖它。
* \(B_i\) 的非平凡中心字符谱 (911) 与 \(B\) 的 (874) 在同一场上同时成立。因此只更新一轴产生的极慢模式不能直接作为全热浴的慢模式。对全规范不变子空间，(875) 右端完全消失。精确系数 (869) 对有界端点向量使用局部平滑，未承诺对任意发散幅值仍锐。
* 稠密条件相对熵 (893) 控的是每站的单向相对熵，实际比较律保持报告和外部的全部真实分布。不能由此给整截面的总变差、反向相对熵或异常条件值的一致下端。按站的 \(o(1)\) 也不足以在 \(V\asymp a^{-3}\) 后改写成物理时间的统一常数。
* (898) 和 (906) 对先后极限有严格区别。即使 \(n\) 已随原格发散，(898) 只给每站信息消失。无共同 \(n^{-3}\) 误差时，乘以站点总数会重新放大未知量。本文未建立规范不变真激发的正质量隙。

## 4　复算边界

[check.py](check.py) 逐项检查 90 个连续公式号、括号、本地链接和可选三份原文件 SHA-256。运行依赖 Python 3 和 NumPy。无外部数据和新软件安装。

[cycles_check.py](cycles_check.py) 在 324 根正边上验证外差、Hodge、端点电阻和平行掩码，另对一个四维开盒的 16 根森林边、80 维正定精度和 10 个被读圈坐标核验 (903) 的上下端。上端在测试中用足够大的有限周期 Green，闭流的整体方向和为零。还复算 318 组时间行列式、标记正系数和 (906) 的径向积分。

[rotations_check.py](rotations_check.py) 以实四元数直接核 1360 组逐层乘积方向、1020 个球壳边的中心对数与作用弦差、2048 个星形前缀。再对 \(3\times3\) 两方向二元周期模型的 262144 个配置精确枚举，验证根编号的独立性和 (897) 的条件信息次序。这个二元模型只用于有限身份式。脚本的浮点核验没有代替解析极限和对真原群的证明。

上游另以 [spatial-perimeter67/check.py](../spatial-perimeter67/check.py) 冷复算通过，包括其三维 Green、12 份有限开盒与 200 组带电检查。没有改动上游目录、统一登记或外部发布。
