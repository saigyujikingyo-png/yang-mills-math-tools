# 第十九轮独立复核　镜奇词、真实时间块和空间宽度

2026 年 12 月 3 日，工具卡 `mirror-width`。复核[主控固定版 c4e6da85](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/c4e6da85b88489c665ac2520fbe6a6a4f96969c5/research/mirror-state-2026-12-03/math_tools/handoffs/2026-12-03/mirror-state/README.md)中的 [ODD (1)–(5)](math_tools/handoffs/2026-12-03/mirror-width/../mirror-state/ODD.md)。以下是可审阅的推导。接受主控给定的普通轴整片 Markov 性、时间规高斯键墙、斜反射正性和同一态的动量锥。本卡没有独立重证这些上游定理。先固定有限 β 取无限格平移不变 Gibbs 律。所有时距及宽度均按格步或格点计。

## 本轮三项结果

1. **旧半空间可以更近。** [有符号频率证明](math_tools/handoffs/2026-12-03/mirror-width/ODD.md)按 W 抽取奇法向的每第 W 个 Fourier 系数。负尾使折叠中心弧质量至多等于其 Haar 长度。普通轴按过去逐层正交分解，得到新的密度上端。保留二重覆盖、两条时间尾和零转移项，原四频、三频、逆矩常数从 658464、48013、994555 分别降到 **648、243、810**。交换 x,y 为奇且 z 为旧半空间法向时，隔 \(4W\) 的旧预测平方小于原词平方的 **.082**。任意普通法向隔 \(5W\) 时小于 **.071**。若试词已在同源总量上逼近至 1% 平方误差，含试词盒和旧域的新增投影平方大于 **.84D**。这要求旧域实际与试词盒隔开。
2. **符号剪切 \(Pv,P^2v\) 的同一最弱时间组合有显式宽度。** 取 \(v=\operatorname{sgn}(p_{xz}-p_{yz})\)，两面同起点，\(2\le\beta\le3\)。[跳跃检验](math_tools/handoffs/2026-12-03/mirror-width/GRAM.md)给真实两列 Gram 最小特征值下端 \(2^{-2^{25}}\)。[整块拼接](math_tools/handoffs/2026-12-03/mirror-width/BLOCKS.md)给中央立方半径 R 的预测平方误差。对固定时间表 1 至 J 的每一列，上端为 \((2J+3)R^{-1/2^{7J+4}}\)，起效条件见正文 (5)。对 J=2 的任意复相消，\(W=2^{3023656976385}\) 已足以让相对**范数**误差小于 1%。该充分宽度极大，无法按此数值实际模拟。保留[相邻片版](math_tools/handoffs/2026-12-03/mirror-width/WIDTH.md)以查阅局部反演、有限多项式与误差细节，实际采用较强的整块版。未对跨 β 系数作统一数值选择。
3. **无隙也能在小盒过线。** [同表与反例](math_tools/handoffs/2026-12-03/mirror-width/TEST.md)在四维无质量格自由场上换成交换奇的标量差符号。读中央立方的全部信息，最坏两时间相对平方误差在半径 4 为 2.0475% 至 2.0477%，半径 5 为 0.7279% 至 0.7282%。1% 平方门槛的最小整数半径恰为 **5**。用 458 个无限格 Green 元的有向区间和两组全矩阵残差复算。这不是 Wilson 的半径估计。六态严格正转移另给二步差正、四步差负的精确反例。

## 主控可接的量

* 对同一源、时间表和选定盒，尽量直接收集 \(D=Z^*Z,\ L=G^*Z,\ A=G^*G\)，\(Z=(Pv,P^2v)\)。试词表 G 只读中央片，在训练外固定系数 B，检验[完整的 2×2 误差行](math_tools/handoffs/2026-12-03/mirror-width/TEST.md)。不要用早晚两列各自的通过率代替最坏相消。
* 若有真实两步块的完整边缘，给定接缝小盒后分别向两侧接出独立真实块。[式 (8)](math_tools/handoffs/2026-12-03/mirror-width/BLOCKS.md)给同一小盒的全预测 Gram。逐步重复接一格的局部条件矩阵只给另一个量。
* 再审请首先核对 [BLOCKS §二、三](math_tools/handoffs/2026-12-03/mirror-width/BLOCKS.md) 内同一中心的全相位熵预算、最后一轮在接缝上的反演与局部次数增长，以及 [GRAM §一](math_tools/handoffs/2026-12-03/mirror-width/GRAM.md) 的单边跳跃检验。普通幂的缓增时间推论仅覆盖单列。还缺任意增长表的相对分母、固定物理厚度、先细化的连续相匹配和质量间隙。

## 来源与可复算范围

[Kuik 原文第 2 节](https://www.academia.edu/60873009/The_global_Markov_property_for_equilibrium_states_which_are_determined_by_correlations_in_a_strip)给条带拼接和变分方法，原有的可区分性条件不能省去。[Israel 的反例](https://www.academia.edu/49961483/Some_examples_concerning_the_global_Markov_property)限制从极端性直接断言整墙 Markov 性。本卡用的是已给出的真 Wilson 整片性质和**有限**比较链。验算保留真实块与逐步接片的差异。

[Aizenman 与 Duminil-Copin 第 5.3 节](https://arxiv.org/pdf/1912.07973v4#page=26)用于核对单轴 Poisson 表示和斜子格两支，另留[期刊勘误](https://annals.math.princeton.edu/2024/199-1/p07)。未用铁磁逐点正性。[Qiu 定理 B](https://arxiv.org/html/2611.35889v1#S1.SS4)及[固定 Lean 接口](https://github.com/whyihaveyou/rp-rotation-lean/blob/371626b2359e5b23be0e87f1473fa389364db8a7/MathlibProbe/AbstractKernelPointwise.lean#L24-L40)对三维标量核含逐点非负等条件。此处镜奇相关可为负，故单独检查折叠的条件谱。未运行该外部 Lean 工程。无质量对照专门检验从早段推断谱底的风险。

12 月 3 日重读两日公开跟踪缓存，SHA256 为 2ae20b349b1bd4c8c0f7f8e4a836d9c0d113ab916c050684265a2a155b05ebbd。OpenAI math 3344da59、Anthropic formal-math 487d5598、DeepMind superhuman 9b620a92、AlphaProof Nexus 0647711a 沿用[既有来源记录](math_tools/handoffs/2026-12-03/mirror-width/../corner-team/seed18-sources.md)。未找到可直接补齐连续动力学下端的新外部输入。

[原 50 项 ZIP](https://raw.githubusercontent.com/saigyujikingyo-png/yang-mills-math-tools/c4e6da85b88489c665ac2520fbe6a6a4f96969c5/research/mirror-state-2026-12-03/wilson-mirror-state-2026-12-03.zip) 的 SHA256 为 `3f94987757381c9c00ef07e92b14ceef9b31fb8edfe597f2270327909c3dfeeb`。[输入清单](math_tools/handoffs/2026-12-03/mirror-width/inputs.json)逐文件对应。上游主检查和 14 条 Lean 标量重放通过。未新增 Wilson 链。第 265 阶段原工作上端仍约为原预算的 20.91 倍，不移作本卡的数据依据。

## 复算

在解压根目录运行，需 Python 3、NumPy、SciPy 与 [Lean 工具链](math_tools/handoffs/2026-12-03/mirror-width/lean-toolchain)。默认只读，七份报告均逐字节比较。第二条另复核上游程序。50 条本地 Lean 声明限于标量及有理数，未形式化 Gibbs 测度、调和分析、区间算法或完整定理。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/mirror-width/check.py --lean
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/mirror-width/check.py --lean --upstream
~~~

[奇镜](math_tools/handoffs/2026-12-03/mirror-width/odd.json) · [跳跃](math_tools/handoffs/2026-12-03/mirror-width/gram.json) · [相邻片](math_tools/handoffs/2026-12-03/mirror-width/width.json) · [真实块](math_tools/handoffs/2026-12-03/mirror-width/blocks.json) · [有限反例](math_tools/handoffs/2026-12-03/mirror-width/finite.json) · [热核](math_tools/handoffs/2026-12-03/mirror-width/heat.json) · [自由场半径](math_tools/handoffs/2026-12-03/mirror-width/free.json)
