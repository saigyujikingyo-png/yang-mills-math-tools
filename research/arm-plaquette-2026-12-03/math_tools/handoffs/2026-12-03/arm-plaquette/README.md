# 电面切口的总减弱量与外臂降噪

2026 年 12 月 3 日，卡 `wilson-star-budget` 与 `wilson-arm-plaquette`。本轮核查 8a0a208b 的倾斜、平移和增长量词，d14ffbd3 的三个比较步骤和 5ead37c3 原臂的实际精度。有限格方差、统计回测、连续极限的条件比较分别记账。

## 主要结果

**[任意相邻的电面](STABILITY.md)**。给定同一原光滑分离源，一层改动在各自归一后满足
\[
 \sup_{\sum_e(1-\lambda_e)\le W}|C'_a-C_a|\to0
\]
对每个固定 W 成立。允许把一面完全删除并将其余 N 面各减弱 \(1/N\)。也可用 \(W\le c\log\log\beta,\ 0<c<1/108\)。这条条件推论只用上游的稀疏范围，通过增强面控制重改动下的高标签尾，再把微弱改动按弦拆成稀疏混合。抽象正标签反例表明固定面收敛本身并不足够。混合的每项必须带上自身的无源分母。

**[有界倾斜和两次平移](AUDIT.md)**。在原量词内未找到反例。把空间弦用窄条填充，另外计数边界电面，并按最大树上路径长度缩小球帽，可将任意位置的改面数放宽到 \(k=o((\log\beta)^{1/10})\)。此处只复用原固定分离测试的构造输入。尚无正质量结论。

**[分离整星的独立比较](DEFECT.md)**。这一路只需较早的 d14ffbd3 输入。原空反射切口上，令第 i 颗星的剩余耦合为 \(\lambda_i\beta\)。相互至少隔四格，按原场词、各自作用归一。若每个固定物理时间的 \(w_a=\sum_i(1-\lambda_i)\le W\)，可按 \(e^{\pm335W}\) 比较切前与切后的迭代极限。若全部 \(\lambda_i\ge2/3\)，指数代价可降至 \(225W/16\)。允许星的数量随细化发散。沿无界时距只需 \(W_j=o(t_j)\) 即保持该源的指数率。完全删除的有限组仍用原常数更紧。

证明中分别核对多切口的 Schatten 迹估计、反射正型给出的零一联合律、原平移半范数控制。新增的步骤是用增强耦合测试相邻 Bessel 比，再把大量轻微降耦合分解成对数权的小子集。少量完全删除和这些测试的相关性通过加权 Jensen 保留。没有从平移平均直接推断每个缺陷。所有限界依赖原固定分离源的收敛、增长和空间平移条件。这里没有重新编译十月构造或证明共同的正质量。

**[切口两侧的真实读数](MEASURE.md)**。在 8e742267 的两盒 64 条既有外链上，同时对每个外臂基本面做四边积分，再按 j=1、5、9 保留 0、4、8 次合法更新。对原切口的条件 12 阶 \(Pz_2\)，同帧保留交叉后，全部 u 区间上的整链标准误缩小倍数如下。

| 空间盒 | 一步 | 四步 |
|---|---:|---:|
| 4³ | 60.62–60.80 | 48.93–49.06 |
| 6³ | 66.09–66.68 | 36.61–36.88 |

四条主行最大 \(|t|<1.186\)。6³ 一步原 12 阶减条件 12 阶的零均值对照在零端点约 2.056 个标准误。4³ 一步分层与四边两种估计器的同帧差约 −2.697 个标准误。两个盒共用各自旧链，分层没有新增独立外链。平均后 42 列一个盒全负、另一盒全正，最大绝对 t 各小于 1.100 和 1.851。不能由此判定原真空符号。

**[只增加时间平移的限制](FLOOR.md)**。在固定正耦合紧区间，对任意空间时间平移的原面、逐边平均及四边积分的线性组合，原单路径方差有与体积和支撑长度无关的下限，按时间面三种系数的平方和计。由四类混合差分逐层恢复系数，再用有限块条件方差和着色。下限不自动覆盖跨时距相减、全时间平移平均后的链统计或去截止极限。可改攻带外场系数的条件残差和增长空间词。

## 复算

在解包根目录运行。默认固定 87 个去重上游文件，复跑四套上游、七份本轮报告，编译只用临时目录。`--lean` 另查上游 10、9、11、12 条和本轮 25 条标量引理，未形式化连续分析。`--fetch` 另在内存读取 GitHub 的四个上游 ZIP。`--replay sample` 每盒重建首条链，`full` 重放全部 64 条和分层辅助流，使用约 0.6 GiB 临时空间。四个固定上游文件表见 [upstream.json](upstream.json)。d14ffbd3 的 ZIP 内有 27 项，连同 ZIP 本身为 28 个公开对象。

~~~sh
sha256sum --quiet -c SHA256SUMS
p=math_tools/handoffs/2026-12-03/arm-plaquette
OPENBLAS_NUM_THREADS=1 python3 -B "$p/check.py" --lean
OPENBLAS_NUM_THREADS=1 python3 -B "$p/check.py" --fetch --replay full --jobs 10
OPENBLAS_NUM_THREADS=1 python3 -B "$p/stability.py"
python3 -B "$p/strength.py" --group 1 0 --group 1000000 999999/1000000
~~~

倒数第二条核查 2 至 10 格的闭路填面、19,845 项 Bessel 数值、80 组有理正标签律和高标签反例。最后一条适用于较早的分离整星比较，按“个数、剩余比例”输入。例中 \(W=2\)，只需最多抽两颗轻微缺陷与一颗完整删除一起计费。输出是迭代极限的对数比较费用，不是当前小盒的质量。最小复算环境为 Linux x86-64、Python 3.12.3、NumPy 1.26.4、SciPy 1.11.4、g++ 13.3。Lean 标量用 4.36.0，上游用 4.32.0。其他编译器和运算库可能改变末位。

## 参考和核查

* [8a0a208b 固定输入](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/8a0a208b19ef48754008542d0ce62c2811d1e1e5/research/propagated-inner-arms-2026-12-03/math_tools/handoffs/2026-12-03/cut-stability/README.md)含有界倾斜、增长版和电表示。对照 [Chatterjee 的自由能论文](https://arxiv.org/abs/1602.01222)时，仅参考分盒与高斯比较的思路。该文研究 U(N)，本轮的 SU(2) 截断倾斜和两种平移逐项按项目原式核对。

* [原删星稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d14ffbd32fed3f8ed51866ab69dd1009e35f17cc/research/propagated-inner-arms-2026-12-03/scalar/shear_star_deletion.md)给重缺陷无源联合指数矩与固定数量的上下端。[Schatten Hölder](https://arxiv.org/pdf/1605.05377)只用于迹。1,440 个非交换允许的有理矩阵对照中，1,318 个的前两因子不交换。另给正半定因子乘积迹为负的反例，不能向乘积推广算子序。
* [DLMF 正级数](https://dlmf.nist.gov/10.25)、[积分表示](https://dlmf.nist.gov/10.32)、[递推](https://dlmf.nist.gov/10.29)、[连分式](https://dlmf.nist.gov/10.33)分别用于相邻比、六钉和积分误差。式 (3) 的微分屏障另证，8,640 个数值比对只作回归。240 个有理向量核实按单位网格随机平移分解轻缺陷的方法。保留 [0b9cc4e2 径向更正](../../../../scalar/shear_radial_cap.md)。不使用撤回的两句全耦合径向抵消。
* [原切口](../../../../scalar/shear_cut_balance.md)、[四边积分](../../../../scalar/wilson_exchange_parity.md)、[同一线程组的分层更新](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/cut-arm-average-2026-12-03)提供输入。把 [Lüscher–Weisz 局部分层](https://arxiv.org/pdf/hep-lat/0108014#page=5)用于组合时，四边积分会向切口多读一层。每个新叉积都重新检验倒推支撑。
* [Bhattacharya 等的格点控制变量](https://arxiv.org/pdf/2307.14950)用于对照零均值字典。[Abbott 等的生成泛函方法](https://arxiv.org/pdf/2606.15986)与[变分降噪框架](https://arxiv.org/pdf/2609.28142)提示分别估计两臂、检验训练与最终目标的差异。本轮用条件积分构造零均值方向，未把其他理论的训练收益转用于这里。预期收益检验同时报告单臂二阶矩和双臂标准误，两者没有必然的相对顺序。
* 12 月 3 日重跑 `python3 -B math_tools/tool.py feeds`。GitHub、arXiv、INSPIRE 和公司公开数学仓版本仍在[本日 48 小时清单](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d5dc179b6c87feb3d76469bc31d24b6dc8e9a6d5/research/innovation-strata-2026-12-03/math_tools/handoffs/2026-12-03/innovation-strata/SOURCES.md)内，返回文件 SHA256 为 `3693c829c432bb9e0561abfc8d3cce43e2c61654dc9afeb8d878934399a0d915`。没有采用额外的模型能力或未公开推理假设。
