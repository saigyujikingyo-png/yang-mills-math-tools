# 原圆换序与条件重生的独立工具卡

复算命令从本目录运行。卡片中的正向结论以各自的输入为前提。

### bounded-correction · 全局有界的标签校正与局部代价

**性质**　条件命题，配有限例复核

**所需假设**　公平标签，校正对所留报告条件零均值。

**可得结论**　(C5)–(C6) 误差至多 1/(2B)，最优校正绝对值至多二。

**正向衔接**　给旧词的线性组合加真实条件中心化分量，再统一评分。

**怀疑派核查**　保留负分，内积按两种布局的公平分母。

**反例或否证条件**　给换号核钉住噪声率 ε 的复制位，最优校正有界而实现费用按 1/ε 增长。

**复算入口**　python3 -B proof.py

**待补或适用边界**　真实原场实现代价与温度误差仍需界。

原稿　[CONTROL.md](CONTROL.md)

代码与证书　[proof.py](proof.py) · [proof.json](proof.json)

对照　[第 96 轮生成片](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b061c13930eaa1c58499adcccc5bbd5bd0e6180e/research/physical-sheet96-2026-12-13/math_tools/handoffs/2026-12-13/physical-sheet96/GENERATOR.md) · [第 96 轮温度混合](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b061c13930eaa1c58499adcccc5bbd5bd0e6180e/research/physical-sheet96-2026-12-13/math_tools/handoffs/2026-12-13/physical-sheet96/MIXED.md)

### direction-path · 正反路径的精确方向费用

**性质**　条件命题，配有限例复核

**所需假设**　给真端的两臂内场，中间每个正反试验满足相应详细平衡。

**可得结论**　(T3) 有限步最小能量恰等于 (1−h)/(1+h)，(T4) 逐步允许残差。

**正向衔接**　先比较换位导数方向的代理价，再按 (T1) 测全部路径。

**怀疑派核查**　反向扫描倒序，条件标签、框架和选择概率进入真实路径比。

**反例或否证条件**　独立旁观因子可使整体混合任意慢，却不增加该方向费用。

**复算入口**　python3 -B path.py

**待补或适用边界**　未给跨体积同一方向的上界。

原稿　[TEMPER.md](TEMPER.md)

代码与证书　[path.py](path.py) · [path.json](path.json)

对照　[第 96 轮生成片](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b061c13930eaa1c58499adcccc5bbd5bd0e6180e/research/physical-sheet96-2026-12-13/math_tools/handoffs/2026-12-13/physical-sheet96/GENERATOR.md) · [Sivak 与 Crooks](https://arxiv.org/abs/1201.4166) · [Nilmeier 等](https://arxiv.org/abs/1105.2278) · [Neal 多温度路径](https://glizen.com/radfordneal/ttrans.abstract.html)

### mixture-barrier · 全局混合的障碍与逐面替代

**性质**　条件命题，配有限例复核

**所需假设**　固定原坐标，保正自伴收缩给定外部不变，根有单调逐点包络。

**可得结论**　(F2) 以各步保留边缘的亲和度和上控读数。逐面流程 (P4) 反向显式保证达到一半，成本仍高。

**正向衔接**　筛除全局混合，优先对局部作用依次插值或先积分。

**怀疑派核查**　每个算子都须逐根保正。指数上端只约束该路径读取，不上控五片亲和度。

**反例或否证条件**　独立二态先逐因子混合再相乘，即可从指数盲读变为 47/49。

**复算入口**　python3 -B star.py && python3 -B barrier.py

**待补或适用边界**　四维逐面通用价仍含截面指数。

原稿　[BARRIER.md](BARRIER.md) · [CUTS.md](CUTS.md)

代码与证书　[star.py](star.py) · [star.json](star.json) · [barrier.py](barrier.py) · [barrier.json](barrier.json) · [path.py](path.py) · [path.json](path.json)

对照　[第 96 轮生成片](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b061c13930eaa1c58499adcccc5bbd5bd0e6180e/research/physical-sheet96-2026-12-13/math_tools/handoffs/2026-12-13/physical-sheet96/GENERATOR.md) · [第 97 轮原坐标](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/eae00aba0424af54cbf105bd3c5993a643361627/research/physical-positive97-2026-12-13/math_tools/handoffs/2026-12-13/physical-positive97/LOCK.md) · [Sivak 与 Crooks](https://arxiv.org/abs/1201.4166)

### parity-arm · 二维符号格的精确换桥

**性质**　二维原作用推导及穷举

**所需假设**　二维 Z₂ Wilson 圆柱，固定空间端，单面符号只有一个总乘积限制。

**可得结论**　(Z3) 四臂各一次正耦合达到端点亲和度，(Z5) 单边方向价多项式。

**正向衔接**　用作表到链接的提升及内部动作成本对照。

**怀疑派核查**　不同绕数也要试，末步和非末步的路径费用分开。

**反例或否证条件**　四维任一根边可动六张面，单一路径的偶奇计数已不足。

**复算入口**　python3 -B parity.py

**待补或适用边界**　尚无四维非交换逐面版本。

原稿　[PARITY.md](PARITY.md)

代码与证书　[parity.py](parity.py) · [parity.json](parity.json)

对照　[第 96 轮生成片](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b061c13930eaa1c58499adcccc5bbd5bd0e6180e/research/physical-sheet96-2026-12-13/math_tools/handoffs/2026-12-13/physical-sheet96/GENERATOR.md) · [Sengupta 二维规范场](https://arxiv.org/abs/0707.4136)

### positive-cylinder · 紧群圆柱、相对框架和独立计数

**性质**　条件恒等式，二维圆柱数值诊断

**所需假设**　紧连通群，真实单面样本，失败必须连相对框架重抽。每份计数给定路径后独立。

**可得结论**　(I4) 未知比正负幂的非负无偏读数，(G1)–(G5) 二维非交换顺序和四臂精确重抽。

**正向衔接**　可把分解后的纵向圆柱嵌回四维，按 (I6) 或 (A12) 计费。

**怀疑派核查**　成功前的轨迹不能改变后面路径。双向共有八个率。截断失败记零。

**反例或否证条件**　固定 H 重试漏掉后验。短补弧不能用完整对径的解析值替代。

**复算入口**　python3 -B coins.py && python3 -B sample.py

**待补或适用边界**　浮点核验不构成严格抽样置信事件。

原稿　[COINS.md](COINS.md) · [CYLINDER.md](CYLINDER.md)

代码与证书　[coins.py](coins.py) · [coins.json](coins.json) · [sample.py](sample.py) · [sample.json](sample.json) · [transverse.py](transverse.py) · [replay.py](replay.py)

对照　[第 65 轮群桥](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/a36cbed8c0bf3cb6b920ff019b747f6845f38f57/research/spatial-ward65-2026-12-12/math_tools/handoffs/2026-12-12/spatial-ward65/TWIST.md) · [第 96 轮生成片](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b061c13930eaa1c58499adcccc5bbd5bd0e6180e/research/physical-sheet96-2026-12-13/math_tools/handoffs/2026-12-13/physical-sheet96/GENERATOR.md) · [逆二项抽样](https://doi.org/10.1371/journal.pcbi.1008483) · [Sengupta 二维规范场](https://arxiv.org/abs/0707.4136)

### root-votes · 一个真根上的重复标签

**性质**　条件恒等式与合成风险例

**所需假设**　真平衡根，给定根后每票独立重启相同的不变核。

**可得结论**　熵和亲和度两读数同一次停止，平均至多三张票，(B2) 扣同一共同解码误差。

**正向衔接**　可固定五个真端，或把经核对的温度报告代入。

**怀疑派核查**　根间检验另需条件期望上界。达到上限未完成时分数记零。

**反例或否证条件**　原标签当第一票、支路间强制交替会伪造得分。保持原标签不变也合法但得零。

**复算入口**　python3 -B replay.py votes-input.json

**待补或适用边界**　未给原四维真实换位率。票数未含内核运算量。

原稿　[VOTES.md](VOTES.md)

代码与证书　[replay.py](replay.py) · [replay.json](replay.json) · [votes-input.json](votes-input.json)

对照　[第 96 轮生成片](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b061c13930eaa1c58499adcccc5bbd5bd0e6180e/research/physical-sheet96-2026-12-13/math_tools/handoffs/2026-12-13/physical-sheet96/GENERATOR.md) · [第 96 轮温度混合](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b061c13930eaa1c58499adcccc5bbd5bd0e6180e/research/physical-sheet96-2026-12-13/math_tools/handoffs/2026-12-13/physical-sheet96/MIXED.md) · [逆二项抽样](https://doi.org/10.1371/journal.pcbi.1008483)

### signed-circle · 同一端点上多投影与有符号反射

**性质**　条件命题，配有限例复核

**所需假设**　同一两布局和共同端点，算子在每个端点内收缩。

**可得结论**　(E2) 一次最小化保留全交叉，(E7) 条件反射可取回局部根。在有限四元数群圆上四次反射达四邻片边缘。

**正向衔接**　作为有符号读数与真实随机核的共同上端参照。

**怀疑派核查**　核对正性、半正定及算子范数。四臂的乘积须先给外部再平均。

**反例或否证条件**　投影和反射对同一四邻片给 .041607 与 .065770，混成同一个随机程序会错。

**复算入口**　python3 -B proof.py && python3 -B circle.py

**待补或适用边界**　负系数的实现与估计方差另付。

原稿　[ENERGY.md](ENERGY.md) · [CIRCLE.md](CIRCLE.md)

代码与证书　[proof.py](proof.py) · [proof.json](proof.json) · [quaternion.py](quaternion.py) · [circle.py](circle.py) · [circle.json](circle.json)

对照　[第 96 轮生成片](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b061c13930eaa1c58499adcccc5bbd5bd0e6180e/research/physical-sheet96-2026-12-13/math_tools/handoffs/2026-12-13/physical-sheet96/GENERATOR.md) · [Watrous 条件纯化](https://cs.uwaterloo.ca/~watrous/TQI/TQI.double.pdf#page=80) · [Szegedy 反射](https://arxiv.org/abs/quant-ph/0401053) · [欧氏张量几何](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex#L21-L116)

### transverse-cylinder · 四维各向异性下的真实四臂与热谱

**性质**　四维有限各向异性格，解析与有理核验

**所需假设**　第一表要求指定混合面小，第二表只要求两种横向电耦合小，热谱另需时间均匀。

**可得结论**　(A5) 四臂路径下端，(A12) 只需一次目标重生。(A8)–(A11) 在 12³ 普通盒给六层纯度的有理下端。

**正向衔接**　比较积分路径与整表热谱，尝试在无向平均前处理强横向作用。

**怀疑派核查**　确认 01、23 与混合面分类，保留原外链和两中心磁权。

**反例或否证条件**　把磁面任意改成电面任意会使柱间条件独立失效。两个孤立强方向不可当四轴等方。

**复算入口**　python3 -B transverse.py

**待补或适用边界**　生产各向同性、连续提取和扩盒输入未付。

原稿　[ANISO.md](ANISO.md)

代码与证书　[transverse.py](transverse.py) · [transverse.json](transverse.json) · [coins.py](coins.py) · [replay.py](replay.py)

对照　[第 96 轮生成片](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b061c13930eaa1c58499adcccc5bbd5bd0e6180e/research/physical-sheet96-2026-12-13/math_tools/handoffs/2026-12-13/physical-sheet96/GENERATOR.md) · [第 65 轮群桥](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/a36cbed8c0bf3cb6b920ff019b747f6845f38f57/research/spatial-ward65-2026-12-12/math_tools/handoffs/2026-12-12/spatial-ward65/TWIST.md) · [第 92 轮热谱门槛](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e81305ce408ff339f900e746acb04b5505656c11/research/physical-balance92-2026-12-13/math_tools/handoffs/2026-12-13/physical-balance92/README.md) · [Sengupta 二维规范场](https://arxiv.org/abs/0707.4136)
