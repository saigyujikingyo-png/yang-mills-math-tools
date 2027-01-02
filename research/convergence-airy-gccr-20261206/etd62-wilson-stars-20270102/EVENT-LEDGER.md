# ETD62 · 逐项来源与返回记录

2027-01-02 · [起点 ETD61](https://github.com/saigyujikingyo-png/yang-mills-math-tools/commit/776932de9f7feb4ed930a50393e92bfda1d6f661)。P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING 仍 OPEN。按遇到的不同障碍记录 20/20。双路独立发现的低源星只计一次，重放、修复、同一不等式的不同常数及合流不另计。以下为公开证明机制的适用范围和本轮重新推导，文献不为新结论背书。

## 先判断原判据是否可能

1. **NR1–2**　弱耦合稀有源会否被体积消灭。回查 [Jaffe–Janssens §IX](https://arxiv.org/pdf/1607.07126#page=41) 和 [CR3](../etd58-wilson-information-20270102/CORNER.md)，在同一时间切口同时删六面，保留镜像核。得 [低源星下界](NEAR.md)，尚须检查水平投影。
2. **NR3–4**　源过小会放大伪逆项。读[球面二阶矩](https://www.mdpi.com/2075-1680/14/10/743) 和 [SP3](../etd61-wilson-response-20270102/SPACE.md) 的规范导数，改用两根倾斜源和外部读数定向。水平径向仍大，覆盖等号。[near.py](near.py) 检验。不是远端响应下界。
3. **GS1–2**　大旋转本身可否先支付。读 [von Mises–Fisher 矩](https://arxiv.org/abs/2503.09851)，联合反射对不等耦合逐面使用。按 [同色星分组](GAUGE.md) 使组内尾费用趋零，组间残余未付。
4. **GS3–4**　单色平均是否足够。把 [NR](NEAR.md) 的读数条件律与 [CR3](../etd58-wilson-information-20270102/CORNER.md) 的缺面变化结合，在异色坏星上另外五边仍强，证明单色残余发散。[gauge.py](gauge.py) 检查重叠与投影。
5. **OB**　给定完整共同轨道后不能再用轨道内部的方差。读 [Meckes 的紧流形分部积分](https://arxiv.org/abs/0902.0333)，用球面 Laplacian 构造可测测试量，沿抵消源管积分。得 [共同轨道障碍](ORBIT.md)，不覆盖独立变换。[orbit.py](orbit.py)。
6. **DU**　独立两片旋转破坏 OB 的剩余时间权。回看 [NS1](../etd60-wilson-cubes-20270102/NOISE.md) 的投影余弧和[球面矩](https://arxiv.org/abs/2503.09851)。去整道跨面权，用两次 Laplacian 的交叉项相消，控制大补偿端的平方力。[DU](DUAL.md) 排除独立两轨道的无权谱和，严格不等号。[dual.py](dual.py)。
7. **CL**　只从 (3.9) 无法判断强度中段是否落入反例。追到 [Pei (3.6)、(3.8)](https://hexagonmath.org/pdf/2701.01119v1#page=13) 和 [定理 F.2 的延迟调度](https://hexagonmath.org/pdf/2701.01119v1#page=102)。按实际步长加权误差，跨越任意长停留阶段得[条件极限斜率](CLOCK.md)。仍以原始局部假设为条件。

## 用实际空间结构重做远场

8. **FR1**　直接积分掉全部时间层后缺少空间条件独立性。读 [Montanari–Semerjian](https://arxiv.org/abs/cond-mat/0603018) 的点对集合机制，留完整时间绕圈，构造 [双薄壳正块](FAR.md)。尚需控制许多盒对的求和。
9. **FR2**　逐远键求和重复收费。用 [Hackbusch 分层分块](https://dml.cz/bitstream/handle/10338.dmlcz/700313/Equadiff_10-2001-1_12.pdf#page=9)，在周期上不交截块并逐块截奇异值。保留末端短盒。阈值还需分配。
10. **FR3–4**　远层的绝对阈值会乘以盒数。读[最大相关与条件方差比](https://arxiv.org/abs/1304.6133)，只对线性信号检验相对收缩，压缩谱和可吸收。目标轨道未证该收缩。
11. **FR5**　任意 z 下的真实壳可否直接检验。回读 [Bhattacharjee 等 v4 定理 125](https://hexagonmath.org/pdf/2610.00341v4#page=64) 的弦距界与 [Bessel 零点乘积](https://dlmf.nist.gov/10.21.E15)。定规后十四个伙伴给 $\beta<2/7$，不依赖锐常数的版本只到 $1/7$。没有外推。
12. **FR6**　NR 排除了 FR3 所回到的原始近场费用。由 [信道 Hessian](https://arxiv.org/pdf/0903.1945#page=11) 负项重新开始，保留实际响应权，将各层超限与更外壳的增益同样本相乘。这个乘积仍须界住。
13. **FR7**　近场加权仍未知。用 [SC1](../etd60-wilson-cubes-20270102/SCORE.md) 的噪声表示和 [Hsu 等高斯尾](https://www.cs.columbia.edu/~djhsu/papers/quadratic-ecp.pdf#page=1)，按条件噪声截断后先积分真实总信息，近场最多损失一对数。[far.py](far.py) 核分块和壳。
14. **LY**　远尺度各自强但方向不同，直接相加方差比例仍可能发散。读 [Biskup 区域 Markov 分解](https://www.math.ucla.edu/~biskup/PDFs/papers/PIMS-notes-4-Oren.pdf#page=34) 和 [Cotlar–Stein 机制](https://terrytao.wordpress.com/2011/05/25/the-cotlar-stein-lemma/)，用同一条件场逐层去墙，建立[增量重叠判据](LAYERS.md)。末整盒必须保留。[layers.py](layers.py)。

## 时间边界及近场残余

15. **SL1–2**　把所有规范自由度积分掉仍有 DU，须积分有厚度的物理层。读 [Mercer 谱展开](https://warwick.ac.uk/fac/sci/maths/research/grants/equip/grouplunch/ma4k0_notes_r21_ch11--13.pdf#page=2) 和[最大泄露包络](https://arxiv.org/abs/1807.07878)。变换两端参照，定向 Cauchy 给[无秩倍数算子界](SLAB.md)。尚需控制参照律的后验最大根。
16. **SL3**　新参照律失去普通周期归一化。回到 [NS1](../etd60-wilson-cubes-20270102/NOISE.md) 的未投影步，取两个独立对角参照，消去边界密度。由 [I–MMSE](https://arxiv.org/abs/cs/0412108) 得迹积分上界，需额外时间余量。[slab.py](slab.py)。
17. **FL1–2**　逐时积分的一阶矩无法与噪声极值相乘。参考 [Venkat–Weissman](https://arxiv.org/abs/1110.6654)，在原周期两条边界上建立真实信息密度的双侧矩，创新鞅再作适应投影，得[累计总量二阶矩](FLOW.md)。未保证各键均分。
18. **FL3–4**　逐时取最大值损失对数。读 [Russo–Zou 的适应选择偏差](https://arxiv.org/abs/1511.05219)，先沿同一路径累计再选键，以单键 $L\log L$ 取代逐时最大值。平移对称本身不够。[flow.py](flow.py)。
19. **LT1**　完整路径选键熵可能过强。用[二阶 Stein 积分](https://web.math.princeton.edu/~rvan/APC550.pdf#page=303) 只保留噪声能量的二阶分量，得到[固定预测器的方差微扰检验](LOCALTEST.md)。带符号总和仍须估计。
20. **LT2**　固定比例端带若无归一谱界无法直接传播。重读[积分型 Grönwall](https://people.math.sc.edu/howard/Notes/gronwall.pdf#page=1) 和 [EX2](../etd61-wilson-response-20270102/EXTEND.md)，使用未缩放系数与长度一的附加读数，按热迹余量允许幂次放大。只覆盖满足条件的高端子带。[localtest.py](localtest.py)。

公开 [openai/math](https://github.com/openai/math/tree/a2bbc6fd79ca59f967fa6599169d1e688ca75185) 的 main 与既有固定提交相同。复核[同后验抽样](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Posterior-replicas-and-conditional-information-in-Gaussian-regression-September-27-2026/build/sections/02-replicas.tex#L1-L23)和[同一数据上的高斯检验](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Posterior-replicas-and-conditional-information-in-Gaussian-regression-September-27-2026/build/sections/03-gaussian.tex#L1-L23)，用于 LT1 现场副本方案，不计额外事件。沿用 [ETD61](../etd61-wilson-response-20270102/EVENT-LEDGER.md) 对第三方有限秩和冻结维度的边界，不借未公开结果。未访问内部模型。以上为同组推导与有限检验，没有独立外审。
