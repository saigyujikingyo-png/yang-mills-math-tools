# ETD61 · 障碍、来源与重新尝试

2027-01-02 · 从 [ETD60](https://github.com/saigyujikingyo-png/yang-mills-math-tools/commit/5d8ce2d2f696aaacf92bdf9166756963fd2a86fe) 继续。按障碍合并 **14/20，缺 6**。常数调整、二次复核、脚本数和发布不单计。原始来源定位、推导和待证输入见各文。

## 同参数跨盒

1. **LC1–2**　CH-A 是否偷用了目标外的仿射条件。回查 [1147 页长稿](https://github.com/yang-mills-group/OpenAI-informal-20261115/blob/6ca21d98b4022263fd7f2a3de5b5913b8495ee02/continuum-yang-mills-theory.pdf) pp.44、130–131、149–166，特别 (13.11) 后。按短、长分开核对，短支撑进入共同重置。见 [LC](LOCAL.md)。未独立认证逐场解析估计。
2. **LC3–4**　超窗尾单用支撑支付会多一个对数。回到 [Pei C.4–6](https://hexagonmath.org/pdf/2701.01119v1#page=71) 和原稿 (10.30)。把线性单项按锚点保留小量，其余项按标记树计。恢复参考边下限的对数平方，条件见 LC4。[local_check.py](local_check.py) 核验计数与变协方差微分。
3. **SM1**　实幂热矩在生产圆上不易读。参考 [Dechant–Sasa](https://arxiv.org/abs/1804.08250)。[整数圆](SEAM.md) 只留两相邻切口，密度比二阶矩可用六段迹上界。单向桥均值高矩仍须支付。
4. **SM2**　固定矩阶的微分估计有长度门槛。读 [Bihari](https://wzf2000.top/wp-content/uploads/------/Bihari-Inequality.pdf#page=2)。按当前自由能选择阶数，先积分双对数，核对简并态不能只读二阶。未证矩包络的截止一致积分。
5. **SM3–4**　接缝配分比含大量自能。读 [Kotecký–Preiss](https://www.math.ucla.edu/~biskup/290k.1.24w/PDFs/Kotecky-Preiss.pdf#page=2) 与[连通展开](https://arxiv.org/abs/0710.0512)。先积缝键再只交换一缝，逐项丢掉单侧量，首项为两片基本面乘积。只在小缝耦合展开。
6. **SM5**　即便首项四阶仍有截面体积。回查 [CR3 缺面反射](../etd58-wilson-information-20270102/CORNER.md) 的 Haar 矩与 [Wilson 反射正性](https://arxiv.org/pdf/1607.07126#page=41)。两片分别树规，二加二阶 Taylor 保住两份曲率小量。入口宽度增大，强缝仍未付。[seam.py](seam.py) 含四次 Haar 积分。

## 同步单键

7. **SP1**　[Wilson 正核](https://arxiv.org/pdf/1607.07126#page=41) 启发保留带源的两片。给定远端后对剩余跨面权再作高斯分解，得[本切口消去等式](SPACE.md)。中段交叉项无法丢掉而保持等号。
8. **SP2**　逐个方向取上界会乘以秩。读 [Hammersley–Chapman–Robbins](https://www.mdpi.com/1099-4300/24/2/188)。先积规范轨道，再将密度比投影到标准化正交系，得到总重数界。仍缺加权轨道协方差估计。
9. **SP3–4**　全观测历史停时尾难控。读 [信道 Hessian](https://arxiv.org/pdf/0903.1945#page=11) 与 [Ward 变换](https://s3.cern.ch/inspire-prod-files-9/9080f1a1fa422e67650e966c927519e5#page=23)。按源的局部对称性正交投影，再由确定时间谱尾反向传播。[space.py](space.py) 验带源微分。谱尾有待证明。
10. **KT1**　得分乘子用 Cauchy 只得端点平方根。读 [二次型尾](https://www.cs.columbia.edu/~djhsu/papers/quadratic-ecp.pdf#page=1) 和[熵响应](https://arxiv.org/abs/1804.08250)。先对远端积分，按非负相对熵倾斜噪声能量，得到[新端点阶](TILT.md)。未到体积倒数。
11. **KT2–3**　旧预测器的剩余量不能直接给真预测器的二阶矩。回查 [Rényi 换测度](https://arxiv.org/pdf/1206.2459#page=16) 和 [HB](../etd60-wilson-cubes-20270102/BAND.md)。用实数阶矩优化，保留负尾和真预测器修正。逐点收缩带仍不能覆盖固定比例。[tilt.py](tilt.py) 以非对称先验核验。
12. **PK1–2**　简并谱的抽象尖峰未必拥有规范对称和全部键等价。回查 [RC1 核平方](../etd59-wilson-thermal-20270102/RECORD.md) 和 [Gaussian 向量观测](https://arxiv.org/abs/cs/0412108)。在 [PK](SPIKE.md) 用 SU(2) 中心面和完整空间群像构造二态传递，界住不同布局的交叉质量。全局字表不局域。
13. **PK3–4**　需在一个固定正强度附近证明尖峰。读 [Cuff](https://arxiv.org/abs/1605.06396) 与 [Polyanskiy–Poor–Verdú](https://people.lids.mit.edu/yp/homepage/data/finite_block.pdf#page=5)。在相距常数乘根号倒数的两处比较信息，覆盖和解码同时选同一字表。[spike.py](spike.py) 有限核验，不是大格证明。此反例只排除缺少实际空间局域性的推导。
14. **EX1–3**　SP4 从区间内部倒推会在右端留下一个未证输入。读 [Higham 对称锥投影](https://doi.org/10.1016/0024-3795(88)90223-6)、[向量 I–MMSE](https://arxiv.org/abs/cs/0412108) 并重查 [NS1](../etd60-wilson-cubes-20270102/NOISE.md)。[EX](EXTEND.md) 在协方差微分保留条件均值平方，向上延长相对一格的观测强度，用剩余信息替代端点。超出满强度不使用交叉矩正性。[extend.py](extend.py) 验证负耦合和空间分解。仍需超阈值平方和一致可积。

## 未计数的交叉检查

[openai/math](https://github.com/openai/math/tree/a2bbc6fd79ca59f967fa6599169d1e688ca75185) 的公开 main 已核对。查阅[条件副本](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Posterior-replicas-and-conditional-information-in-Gaussian-regression-September-27-2026/build/sections/02-replicas.tex#L1-L23)、[高斯化](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Posterior-replicas-and-conditional-information-in-Gaussian-regression-September-27-2026/build/sections/03-gaussian.tex#L1-L23) 和[似然截断](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Localization-costs-and-information-growth-for-exact-Gaussian-observations-September-27-2026/build/sections/drafts/likelihood-truncation/likelihood-truncation.tex#L1-L23) 的设定，未把其独立性移植到 Wilson 场。另对读 [Ospina 的 Claude 辅助稿](https://rstation.ai/problems/yang_mills/papers/4) 与 [Google DeepMind 附录 C](https://arxiv.org/pdf/2602.21201#page=27)，不以有限维检验替代全谱控制。保留 [DL5](../etd56-wilson-dilation-20270102/DILATION.md) 及 [WM](../etd59-wilson-thermal-20270102/WIND.md) 的慢态、无质量及中心通量对照。未调用私有模型、独立外审、Lean 或现场生产抽样。
