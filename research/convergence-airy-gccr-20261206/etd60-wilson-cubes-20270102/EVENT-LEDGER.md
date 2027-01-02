# ETD60 · 按障碍合并的回攻记录

2027-01-02，从 [ETD59 头](https://github.com/saigyujikingyo-png/yang-mills-math-tools/commit/b03c38a65979de8ff21f32f785dc69f5fb911b34) 继续 P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING。目标为同参数跨立方盒及同步中高信噪比的两个界。合并重复后 **12/20，缺 8**。主要缺口是共同截断下真实单步估计的认证、非弱缝整段以及同步观测下的空间后验尾概率。没有把常数调整、重放或合流当作独立回攻。

## 同一裸作用的两立方盒

1. **CH2**　换空间后大盒的本征重置集合会改变。读 [Pei，附录 B.1–B.3、B.9 和 C.5](https://hexagonmath.org/pdf/2701.01119v1#page=50)。[CH2](CHART.md) 分出可装入共同图窗、却不能作仿射扣除的一圈标签。按最小包围盒对齐全体贡献，包括零次项。核对 1051 次改变规则而仍可装盒的判定。超出图窗的继承项留下。
2. **CH3–4**　对大盒超窗部分不能假设小支撑 Hessian 消去。读 [B.6](https://hexagonmath.org/pdf/2701.01119v1#page=56)、[C.4–6](https://hexagonmath.org/pdf/2701.01119v1#page=69)、[F.2](https://hexagonmath.org/pdf/2701.01119v1#page=102)。对超窗簇保留整项，以支撑指数支付。参考边下限改为对数三次。[chart.py](chart.py) 检验阈值、旗标和覆盖。仍须确认 Hypothesis 2.2(iii) 下 (CH-A) 对修改后的输入成立。没有把原长圆定理按轴套四次。
3. **CU1–2**　[旧 CR2](../etd48-fixed-buffer-20270101/CROSS.md) 遇总角长限制。读 [Bercher 定理 9](https://perso.esiee.fr/~bercherj/New/pubs/SimpleModelPhysARevised.pdf#page=5) 及 [Baez 的热熵割线](https://math.ucr.edu/home/baez/renyi.pdf#page=4)。[CU](CUBE.md) 在 3 至 4 阶先作热熵平均，保留非对易项。任一统一有限长度足以控制终点。对角多重态检验排除了交换积分次序。
4. **CU3**　非整数幂无法直接测周期场。读 [D’Hoker、Dong、Wu](https://arxiv.org/abs/2008.10076v1)。对带两个插入的迹建立偶数圆的多项式上下控制，显式保留小分母。[cube.py](cube.py) 检查 360 个导数与截断估计。固定截止有效，未证统一截断。
5. **CU4**　开口附近导数上界直接带体积。回查 [Lehner 第八章](https://homepages.uni-regensburg.de/~lec17310/teaching/wise2526/chapter8.pdf#page=1)。在任意体内耦合保留真实 Haar 时间键，无叶分量至少四边。以秩一扰动支付 $O(V^{-1/4})$ 弱缝并核 18337 个支撑。强缝仍未知。

## 一根键及完整带噪切片

6. **NS1–2、HB**　用整个通道的高斯体积直接比较会丢掉剩余信息的小量。读 [van Erven–Harremoës，例 3](https://arxiv.org/pdf/1206.2459#page=16)，计算共标架下两份端片的条件律。由逆重叠矩得 $D_\beta\le2\Delta$，用高斯方差比在 [NS2](NOISE.md) 取得窄带，再于 [HB](BAND.md) 用高阶矩将常数放宽到 $c<4$，合计一次。核对非对称先验，未覆盖固定比例带。
7. **NS3**　固定比例改变噪声的似然矩指数增长。读 [Liu 随机局部化讲义 Lemma 3.2](https://kuikuiliu.github.io/files/au2023/6S891-lec21.pdf#page=8)、[El Alaoui–Montanari](https://arxiv.org/pdf/2109.00709)。改在真实单侧读数过滤下对纯态投影作停时，保留尾概率的指数代价。缺累计协方差的尾界。
8. **NS4**　两段弧对应的乘积不等于纯态密度。复读 [Shirokov 连续系综](https://arxiv.org/pdf/1106.3297#page=11) 及 [EH2](../etd58-wilson-information-20270102/ENTROPY.md)。构造含首态的两个方向律，其几何平均恰为带质量系数的真实律，从投影方差回到信息。核对 [120 个正矩阵](noise.py)。不能省去异常质量或余谱。
9. **SC1–2**　积分有界不控制同步尖峰。读 [互信息热流导数](https://arxiv.org/abs/1801.06968)、[Beigi 范数插值](https://arxiv.org/abs/1306.5920) 和 [Guo 等向量恒等式](https://arxiv.org/abs/cs/0412108v1)。[SC](SCORE.md) 以二次噪声得分乘信息密度，谱坐标中从二范数插到无穷范数。得到正强度逐点界、较短时间余量及满强度一格增益。72 个端点消项和 216 个谱矩检查。仍有平方根损失。
10. **SW1**　同步单根的平方根损失不能整段累加。核 [OpenAI 140](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Replacing-Gaussian-observations-in-memory-constrained-inference-September-27-2026/build/sections/05-hybrids.tex#L176-L215) 的条件行替换及 [平行信道 Hessian](https://arxiv.org/pdf/0903.1945#page=11)。[SW1](SWEEP.md) 在任意区间改逐根加噪，保留同步积分，给末点外的速率。末点分母为零。
11. **SW2–3**　为处理闭区间末点，读 [Gaussian empirical Bayes 稿 Lemmas 6–8](https://arxiv.org/abs/2605.02070)。改用多维加权分部积分控制后验预测差，以均摊 KL 支付逐根轮次的两个端点。[sweep.py](sweep.py) 检验导数、次序及奇偶反例。同步版仍需单根删除信息。
12. **JT2**　只有等比例立方谱的判据，还缺真实裸作用的可核区域。回读 [Ospina 操作 Claude 的公开稿 Lemma 4.5](https://rstation.ai/problems/yang_mills/papers/4) 的冻结维度及 [Bhattacharjee 等表 III](https://hexagonmath.org/pdf/2610.00341v4#page=58)。[JT](JOIN.md) 对混合截面的接缝分别放入局部森林，用截面实际体积回到立方差，再经含完整端片的信息给含零点的全轴控制。[join.py](join.py) 复算方向权和三重低态。只在小裸参数成立。

## 证据边界

[openai/math](https://github.com/openai/math/tree/a2bbc6fd79ca59f967fa6599169d1e688ca75185) 的 main 与所用提交比较相同。另查 [215 单一参考盒](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-canonical-massive-continuum-limit-of-the-two-dimensional-O3-model-October-4-2026/build/sections/trace.tex#L33-L82)、[273 熵截断](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-entropy-photon-number-inequality-September-24-2026/build/sections/01-preliminaries.tex#L23-L79)、[OpenAI 非正式稿说明](https://github.com/yang-mills-group/OpenAI-informal-20261115/tree/6ca21d98b4022263fd7f2a3de5b5913b8495ee02) 与 [Google DeepMind Aletheia 附录 C 有限秩判断](https://arxiv.org/pdf/2602.21201#page=27)。这些复核不计回攻，不用有限秩试验代替谱尾。未访问内部模型。三线同组并行，未声称外部审稿。

保留 [DL5](../etd56-wilson-dilation-20270102/DILATION.md) 无质量 U(1)、正质量高斯、稀有慢态和 [WM](../etd59-wilson-thermal-20270102/WIND.md) 中心态反例。[SH](../etd59-wilson-thermal-20270102/SHAPE.md) 继续约束由长时间倒推的主张。没有把强耦合常数移植到生产轨道。解析证明等级为 PROVED-DRAFT，含外来输入处为 CONDITIONAL。未核完 1147 页文稿、未作 Lean 核验或生产抽样。
