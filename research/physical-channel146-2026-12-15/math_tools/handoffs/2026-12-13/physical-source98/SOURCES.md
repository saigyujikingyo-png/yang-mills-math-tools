# 第 98 轮原文、版本和可复核操作

2026 年 12 月 13 日 UTC。按[研究循环](../../../RESEARCH_CYCLE.md)
运行 \(\texttt{python3 -B math_tools/tool.py feeds}\)，复用当日缓存。
公开核验仓和 Gaugefields.jl 为 19:24，arXiv 的 math-ph、hep-lat 为 19:25，
INSPIRE、SDPB、OpenAI、Anthropic 与 Google DeepMind 为 07:24。
本轮另查具体原稿、提交和 PR。没有以搜索页面或官方新闻代替数学前提。
所有本文独立证明以本目录正文为准，未重编外部 Lean 工程。

## 1　原对象和上游纸面结果

* 十月原工程 [3456e5e75cf8d4cd558955a5c7638fba2d68f464](https://github.com/yang-mills-group/OpenAI-YM-20261028/commit/3456e5e75cf8d4cd558955a5c7638fba2d68f464)。
  本轮重读了 [Gauge/Lie 的 Simple](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Lie.lean#L178-L182)
  和 [Wilson/Law 的能量、Haar 与配分](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L29-L82)。
  前者对实 Lie 代数取非阿贝尔单性，并未额外写入群连通。
  后者的每个面只计一次，价格另见
  [MatrixGroup](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L107-L117)。
  原群、表示、整时钟和指定提取的其它接口沿
  [第 83 轮 INPUT](../../2026-12-12/physical-rg83/INPUT.md)、
  [第 89 轮 SOURCES](../physical-seed89/SOURCES.md)。
* 首次按 GitHub 仓库的 pulls 集合读取上述仓和
  [YM 核验仓](https://github.com/yang-mills-group/YM/commit/319ecd5274241200b27bb5b143a59133fd670ea6)
  时接口返回 404。随后用公开 GitHub 搜索分别以
  \(\texttt{repo:yang-mills-group/OpenAI-YM-20261028 is:pr}\)、
  \(\texttt{repo:yang-mills-group/YM is:pr}\) 复查，各返回 0 条，均标完整。
  23:35 两仓提交头与上列链接一致。没有据此断言其它公开仓也没有相关变更。
* [LAW](LAW.md) 的 \(h_t\) 和尺度边界取自
  [第 84 轮 (A36)–(A37)](../../2026-12-12/physical-audit84/DROP.md)，
  三圆恒等式取自[第 93 轮 (G47)](../physical-gauge93/THREE.md)。
  [TRACE](TRACE.md) 与既有[热步数更长的估计](../../2026-12-12/variance62/THIN.md)
  只比对结果。本轮切开空间的奇异值换元、固定壁平均 KL 及两种分割的组合
  未要求该热步数估计。单面正系数论证对照
  [第 69 轮 TRANSFER](../../2026-12-12/variance69/TRANSFER.md)。
* [PHYSICAL 第 3 节](PHYSICAL.md) 实际借用了第 91 轮对十月构造的额外拆解。
  [CLOCK](../physical-renorm91/CLOCK.md) 提供同一份辅助历史上的可数次选列。
  [SCALING](../physical-renorm91/SCALING.md) 所比较的是热谱和参数。
  [MULTI](../physical-renorm91/MULTI.md) 的实际短矩形推前、
  [SHAPE](../physical-renorm91/SHAPE.md) 的主图、
  [BOSON](../physical-renorm91/BOSON.md) 的实横向模以及
  [THERMODYNAMICS](../physical-renorm91/THERMODYNAMICS.md) 的固定形状首项
  分别用于 (41)–(43) 和 (52)–(54)。这些是明确的条件。
  不从热谱尺度律直接推出完整片律的尺度律。
  只使用本目录有限格独立结果时，可停在 [LIMIT](LIMIT.md)。

## 2　新查的数学原稿

* Flavio P. Calmon、Ali Makhdoumi、Muriel Médard、Mayank Varia、
  Mark Christiansen、Ken R. Duffy，
  [Principal Inertia Components and Applications，1704.00820v1，第 3–5 页](https://arxiv.org/pdf/1704.00820v1#page=3)。
  离散联合律标准化后，条件期望的非常数奇异值平方和给卡方相关。
  本轮在 (47) 用两张远盖作条件变量，将平方和改为两个原格镜像报告的同标号概率和。
  再用高斯极限上的迹范数对任意固定有限分割统一上控。
  原文没有原格条件反射、测量锥或低温估计。
  最小复核为 [check.py](check.py) 的 circles，逐项检查 350 个镜像等式求和项。
* Markus Schröfl、Stefan Floerchinger，
  [Relative Entropy and Mutual Information in Gaussian Statistical Field Theory，2307.15548v2，式 (105)–(109)](https://arxiv.org/pdf/2307.15548v2#page=46)。
  这部分对标量场的边界熵相消给出形式论证，原文专门标出其中面积律缺少严格证明。
  此处在真实离散格只给两张完整盖片和沿壁链接。
  (14) 删除重复连续坐标，(17) 的均值保留边界偏置，(22) 只算横向模。
  将沿壁边计入条件信息两侧可能造成无限值。最小核对用 hodge 与 bridges_and_modes。
* Ivan Gentil，
  [Logarithmic Sobolev inequality for diffusion semigroups，1009.3421v1，定理 2.7](https://arxiv.org/pdf/1009.3421v1#page=5)。
  取标准高斯及非负光滑密度。这给 (20) 的 \(1/2\)。
  真实密度在紧群上，不可直接使用，须先按胞换元、平方截断及按录取概率平均。
  脚本的 gauge 逐个核对树路没有把壁的坐标读入其余未给变量。
* Lei Yu，
  [Exact Common Information and Exact Channel Synthesis for Correlated Gaussian Sources，2608.26012v1，定理 1、2 及命题 1](https://arxiv.org/pdf/2608.26012v1#page=5)。
  其固定高斯源无误差、离散共同标号熵率的答案有额外的
  \(\rho/(1+\rho)\) 项。该项不能加到 (44)。
  本页精确连续标号计互信息，离散字典允许固定正总变差。
  例如 \(\rho=1/2\) 时混用两目标相差 \(1/3\)，
  按独立高斯对重复将直接改变首项。
  [TRADE](TRADE.md) 的强下界在改变后的重合律上重做。

## 3　与第 97 轮衔接的原理

* Erixhen Sula、Michael Gastpar，
  [1912.07083v2，定理 7、8](https://arxiv.org/pdf/1912.07083v2#page=9)
  给固定联合高斯向量的放松共同信息和按典型相关分配预算的公式。
  (24) 对任意偏离正态的联合律保留可计的相对熵余项，
  (26) 再用参考后验给反向。899 对有理参数检验两方向的方差比和随机项系数。
* Eric A. Carlen、Dario Cordero-Erausquin，
  [0710.0870v2，第 3 节](https://arxiv.org/pdf/0710.0870v2#page=13)。
  只用熵不等式与投影 Fisher 信息的热流方法，
  此处两个单位方向的常数按夹角重新计算。
  Paul Cuff 的 [1208.4415v3，定理 VII.1、推论 VII.2](https://arxiv.org/pdf/1208.4415v3#page=16)
  给一般信道的随机字典总变差界。
  本轮对 (31)、(45) 和 (58) 各自先控信息密度的上尾。
  若只已有均值，截断后通常会多付一个依赖误差的倍数。

## 4　近期公开方法与 PR

以下区分研究者陈述、原稿和本站的可验收做法。
各人的工作分工沿用原仓说明，没有独立重跑其证明助理。

* OpenAI 数学稿 [PR 8](https://github.com/openai/math/pull/8)
  于 12 月 12 日并入 [0a7d702](https://github.com/openai/math/commit/0a7d702ba75db81ba09de7600adeefcd637588c1)。
  核了 [Lean 覆盖范围 382](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/382.md) 和署名 OpenAI 的
  [Adelic comparison，定义 A.2 前后](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Adelic-comparison-for-tensors-and-Hodge-filtrations-December-11-2026/build/main.tex#L571-L610)。
  此处另取它对两轮分块可能接通所有位置的防范。
  一列偶邻对和一列错位奇邻对各长二，合并后能覆盖任意长链。
  对应本卷 (14) 固定一次壁分割，(28) 从同一对核心补壁，
  并要求失败胞费用按相同分割相加。
  数域中两类误差和有符号映射不提供概率混合界。
* Anthropic 的 [PR 72](https://github.com/anthropics/formal-math/pull/72)
  已并入 [6bb031d](https://github.com/anthropics/formal-math/commit/6bb031d7ecd6f25331359cd20e5d4333f389da9b)。
  署名 Claude (Anthropic) 的[原稿引理 3.2](https://github.com/anthropics/formal-math/blob/6bb031d7ecd6f25331359cd20e5d4333f389da9b/isp-hilbert-spaces/paper.tex#L60-L84)
  在有限块上同时要求小扰动和近似分离作用。
  [原稿的 AI 说明](https://github.com/anthropics/formal-math/blob/6bb031d7ecd6f25331359cd20e5d4333f389da9b/isp-hilbert-spaces/paper.tex#L128-L134)
  及 [Lean 与原稿差异表](https://github.com/anthropics/formal-math/blob/6bb031d7ecd6f25331359cd20e5d4333f389da9b/isp-hilbert-spaces/DEVIATIONS.md)
  区分内部模型发现、写作和人员复核。该反例使用非正规算子，
  不可套给正自伴转移。此处落实为 (11) 独立检查导数算子范数与行列式误差，
  如 \(I+n^{-1/2}I_n\) 的扰动范数趋零，但对数行列式发散。
  同仓 [PR 79](https://github.com/anthropics/formal-math/pull/79)
  读到的提交为 e8c1626c8b73ccbcf4b39412127afe6b717e9b88，关闭且未合并，
  提案说明明确把比较器和数值区间重算分开。
* [SDPB PR 364](https://github.com/davidsd/sdpb/pull/364)
  本轮读到的头为 41d55db61ff282d299191b7b1a1205af802c3868，仍开放。
  提案说明标注由 David Simmons-Duffin 组的 AI 代理撰写、待人工复核，
  涉及按抵消规模调整终止残差。
  [PR 362](https://github.com/davidsd/sdpb/pull/362) 的头为
  f03f3b6109804300cceb4f3b7691894b88e07e93，同样开放，涉及 Cholesky 失败后的精度回退。
  两者均未作为本文数值证明。谱矩及有理协方差均用整数重算，浮点行另列。
* Google DeepMind [40c1a88 的原说明](https://github.com/google-deepmind/superhuman/blob/40c1a885f5c9a8fee7fd857fce1d661ceb8210d9/cohen_lenstra/README.md)
  记录 Cogentic、Carlo Pagano 和 Aletheia 2 在类群计数上的分工及形式化范围。
  本次只对照先找到特例、抽出可迁移的共同限制、再独立核验的流程。
  (40) 同一预算先给出两项的和，(43) 再分别验证两个方向。
  未用其算术结论或作者关于形式化的说明替代任何格场估计。
