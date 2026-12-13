# 热谱张量的独立工具卡

复算命令从本目录运行。卡片中的正向结论以各自的输入为前提。

### character-cuts · 单字符上的有界乘积秩障碍

**性质**　条件命题，配有限例复核

**所需假设**　第 94 轮扩散和逐相输入，同一非零平移字符下的有界规范不变读数。

**可得结论**　若指定低窗非空，(F6) 排除低秩且在有界乘积上过准的近似。

**正向衔接**　用一个字符中可计算的秩上端和误差反证低窗。

**怀疑派核查**　区分配置扩散与物理欧氏时间，所有方向用同一个截断事件。

**反例或否证条件**　按不同列分别截断会损坏零空间和逐场范数控制。

**复算入口**　python3 -B fiber.py

**待补或适用边界**　上游格极限与实际拟合误差尚须支付。

原稿　[FIBER.md](FIBER.md)

代码与证书　[fiber.py](fiber.py) · [fiber.json](fiber.json)

对照　[第 94 轮单字符](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/7fe2a01c2ba2ccf8fcf1222d108d16ddce8d0075/research/physical-speed94-2026-12-13/math_tools/handoffs/2026-12-13/physical-dir94/FIBER.md) · [Krivine 舍入](https://arxiv.org/abs/1103.6161)

### frozen-neighbours · 保留相邻信息的原作用障碍

**性质**　条件命题，配有限例复核

**所需假设**　普通四维原 Wilson，按各式给定的群、几何和不变坐标。

**可得结论**　同色星、短路森林或非树边两侧电钉和给交换得分上端。

**正向衔接**　先筛掉冻结过多的换元，再试实际改变相邻臂的方案。

**怀疑派核查**　裸片与树规片分开，保留的路径或总钉须逐值相同。

**反例或否证条件**　若运输实际改变 W_e 或有重用超支的面，本费用不能沿用。

**复算入口**　python3 -B star.py 及 python3 -B controls.py

**待补或适用边界**　上端只排除指定运输，对端点理想亲和度无否定结论。

原稿　[WARD.md](WARD.md) · [FOREST.md](FOREST.md) · [QUOTIENT.md](QUOTIENT.md)

代码与证书　[star.py](star.py) · [star.json](star.json) · [controls.py](controls.py) · [controls.json](controls.json)

对照　[Jarzynski](https://arxiv.org/abs/cond-mat/0109461) · [第 96 轮生成片](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b061c13930eaa1c58499adcccc5bbd5bd0e6180e/research/physical-sheet96-2026-12-13/math_tools/handoffs/2026-12-13/physical-sheet96/GENERATOR.md)

### mixed-minors · 互素模数和实残差联合验秩

**性质**　条件命题，配有限例复核

**所需假设**　同一清分母整数矩阵，互素模、给定模分解与实秩一展开。

**可得结论**　(A1) 通过整数乘积严格排除高秩，示例上端为四。

**正向衔接**　给 (G1) 的每个切割准备可查的秩上端。

**怀疑派核查**　合数模只验分解。残差用完整 Frobenius 平方。

**反例或否证条件**　对角矩阵 diag(1,2^b) 在有限模上降秩。等号或不可控实误差均不能过线。

**复算入口**　python3 -B mixed.py

**待补或适用边界**　实 Wilson 矩有测量误差时需另记。

原稿　[MIXED.md](MIXED.md)

代码与证书　[mixed.py](mixed.py) · [mixed-input.json](mixed-input.json) · [mixed.json](mixed.json)

对照　[算术张量几何](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L391-L480)

### open-arc · 倒序开链及真实长圆生成片

**性质**　条件命题，配有限例复核

**所需假设**　正自伴转移，首根归一。同空间真短圆与独立长圆。

**可得结论**　开链给单片 Rayleigh 商，保留长补弧后 (L3) 的两端亲和度平方有真实三片信息下端。

**正向衔接**　接五片报告和 (W3)，或按正反双射付内臂损失。

**怀疑派核查**　补弧、短圆对径和两布局共同底测度不能删，T 不是自由采样器。

**反例或否证条件**　有隙自旋的固定薄带最优值随体积指数下降。非恒首态会检出丢掉的三片校正。

**复算入口**　python3 -B arcs.py

**待补或适用边界**　真实互换的条件运输仍缺体积一致预算。

原稿　[OPEN.md](OPEN.md) · [FLOW.md](FLOW.md)

代码与证书　[controls.py](controls.py) · [arcs.py](arcs.py) · [arcs.json](arcs.json)

对照　[第 96 轮生成片](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b061c13930eaa1c58499adcccc5bbd5bd0e6180e/research/physical-sheet96-2026-12-13/math_tools/handoffs/2026-12-13/physical-sheet96/GENERATOR.md) · [Jarzynski](https://arxiv.org/abs/cond-mat/0109461)

### positive-delay · 同距带符号近似与双倍时间正生成

**性质**　条件命题，配有限例复核

**所需假设**　同一原圆，自伴半群，实际两边缘和对径桥。

**可得结论**　(R1) 控制高似然尾，(R5) 反向给双倍时距的正混合字典。

**正向衔接**　用同一时距的秩或事件送第 95 轮。反向构造另核倍距。

**怀疑派核查**　不得令截断核与原转移对易，正分量的两边可异。

**反例或否证条件**　独立二态乘积把同距正生成对数秩与带符号近似的体积幂分开。

**复算入口**　python3 -B rank.py

**待补或适用边界**　双倍时距的方向不能收回原时距的谱常数。

原稿　[RANK.md](RANK.md) · [SHARP.md](SHARP.md)

代码与证书　[rank.py](rank.py) · [rank.json](rank.json) · [controls.py](controls.py)

对照　[第 95 轮双臂](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/2ad0bdd9a4abf936573ecaf1963f2dbf2c29b631/research/physical-order95-2026-12-13/math_tools/handoffs/2026-12-13/physical-order95/TWOARMS.md) · [Yu 与 Tan](https://arxiv.org/abs/1709.02168)

### quaternion-anchors · 固定盒近似秩与四元数群的八个中心锚点

**性质**　条件命题，配有限例复核

**所需假设**　(E1) 要求固定谱、单首态和有界本征函数比。数例为单空间点四元数模型。

**可得结论**　四个有限布局在所列一范数误差门槛下，近似秩与非负混合最少项数均恰为四。

**正向衔接**　用真实桥的中心投影设计非负单形，再用同表四词 Gram 卡下界。

**怀疑派核查**　校验原权、群轨道、全表非负、误差范数及时间比。

**反例或否证条件**　同为 b=12 时，把 R=48 改为 24，四项误差升到约 .3512。

**复算入口**　python3 -B quaternion.py 及 python3 -B anchors.py

**待补或适用边界**　有限群和固定空间不能替代连续紧单群的扩盒。

原稿　[LEVELS.md](LEVELS.md)

代码与证书　[quaternion.py](quaternion.py) · [anchors.py](anchors.py) · [q8.json](q8.json) · [anchors.json](anchors.json)

对照　[第 92 轮热谱门槛](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e81305ce408ff339f900e746acb04b5505656c11/research/physical-balance92-2026-12-13/math_tools/handoffs/2026-12-13/physical-balance92/README.md) · [第 95 轮双臂](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/2ad0bdd9a4abf936573ecaf1963f2dbf2c29b631/research/physical-order95-2026-12-13/math_tools/handoffs/2026-12-13/physical-order95/TWOARMS.md)

### sine-generation · 标签正弦生成和两臂条件残余

**性质**　条件命题，配有限例复核

**所需假设**　有限实半正定标签 Gram，对角至多 1/4。真臂方案另有条件独立要求。

**可得结论**　(S4) 给 Wyner 共同信息的一阶项与四倍二次余量，(S6) 严控截断。

**正向衔接**　用有界私有输出计费，再对照真臂条件协方差和 (H8)。

**怀疑派核查**　两套腿的奇阶符号相反，给报告后余项先平方再平均。

**反例或否证条件**　把反双曲正弦改成反正弦，非零相关的绝对值一般增大。取同号张量腿可检出此误差。

**复算入口**　python3 -B ticket.py

**待补或适用边界**　高斯辅助量的数学存在不等于低成本原场采样。

原稿　[SINE.md](SINE.md) · [BRIDGE.md](BRIDGE.md)

代码与证书　[ticket.py](ticket.py) · [ticket-input.json](ticket-input.json) · [ticket.json](ticket.json) · [capacity.py](capacity.py)

对照　[Krivine 舍入](https://arxiv.org/abs/1103.6161) · [Yu 与 Tan](https://arxiv.org/abs/1709.02168)

### swap-posterior · 后验熵、亲和度与最优罚价

**性质**　条件命题，配有限例复核

**所需假设**　公平换序，共同解码的平均 KL 上端，同一几何的独立真父场和完整配对密度。

**可得结论**　(W3) 线性付费，(W6) 不改原分数时用锐平方根系数。

**正向衔接**　若下端达到 m^(−7/4)，核对第 92 轮形状后送入全迹门槛。

**怀疑派核查**　核对同层旧胞、父场末噪声、换序两栏全密度、未交换端及误差联合事件。

**反例或否证条件**　两种镜像报告在真端完全揭示标签，用原亲和分减线性误差可给假正号。

**复算入口**　python3 -B swap.py 及 python3 -B posterior.py

**待补或适用边界**　无实际生产父场或共同 KL 数值上端。

原稿　[SWAP.md](SWAP.md)

代码与证书　[swap.py](swap.py) · [swap.json](swap.json) · [posterior.py](posterior.py) · [posterior-input.json](posterior-input.json) · [posterior.json](posterior.json)

对照　[第 96 轮生成片](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b061c13930eaa1c58499adcccc5bbd5bd0e6180e/research/physical-sheet96-2026-12-13/math_tools/handoffs/2026-12-13/physical-sheet96/GENERATOR.md) · [第 96 轮温度混合](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b061c13930eaa1c58499adcccc5bbd5bd0e6180e/research/physical-sheet96-2026-12-13/math_tools/handoffs/2026-12-13/physical-sheet96/MIXED.md)

### tagged-cost · 带标签的正谱底与单份代价

**性质**　条件命题，配有限例复核

**所需假设**　消去零能、固定各源归一、前缀最终含每个固定标签。

**可得结论**　用 (C3) 的正混合率或 (H1) 的单份优化，按 (H7) 读可见正谱底。

**正向衔接**　尝试给同一生成律的标记信息及剩余相关作独立上端。

**怀疑派核查**　两侧标签独立，给定标记后先保留整列过去。零谱与相选择必须单列。

**反例或否证条件**　若标签权任意随晚时缩减，最低模可消失。免费共享标记会使有信号的表报零。

**复算入口**　python3 -B capacity.py

**待补或适用边界**　未证稠密物理源的统一低费用。

原稿　[CAPACITY.md](CAPACITY.md) · [OVERLAP.md](OVERLAP.md)

代码与证书　[capacity.py](capacity.py) · [capacity.json](capacity.json) · [ticket.py](ticket.py)

对照　[Yu 与 Tan](https://arxiv.org/abs/1709.02168) · [第 95 轮双臂](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/2ad0bdd9a4abf936573ecaf1963f2dbf2c29b631/research/physical-order95-2026-12-13/math_tools/handoffs/2026-12-13/physical-order95/TWOARMS.md)

### thermal-cuts · 层状切割和单片生成

**性质**　条件命题，配有限例复核

**所需假设**　每条独立边有共享谱表，每组切割可定向成层状族。

**可得结论**　按 (G1) 用切割权分摊秩，(G6) 把三角候选压回单片非负函数。

**正向衔接**　把秩费用和同一试量的完整范数送入 (O1)。

**怀疑派核查**　保留复系数交叉、切割朝向、全部扇区与重数。

**反例或否证条件**　漏掉的负交叉可让归一得分变大。若均匀谱块上超过 (G1)，原比较失效。

**复算入口**　python3 -B controls.py

**待补或适用边界**　候选可能依赖未知本征基。

原稿　[GEOMETRY.md](GEOMETRY.md)

代码与证书　[controls.py](controls.py) · [controls.json](controls.json)

对照　[欧氏张量几何](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex#L21-L116) · [第 92 轮热谱门槛](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e81305ce408ff339f900e746acb04b5505656c11/research/physical-balance92-2026-12-13/math_tools/handoffs/2026-12-13/physical-balance92/README.md)
