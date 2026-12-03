# 12 月 3 日第十六轮复核记录

## 上游、独立验证和边界

* [line-transfer 固定稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/02e66f4aab1845c6cc8a652315e453259ebc6f57/research/line-transfer-2026-12-03/math_tools/handoffs/2026-12-03/line-transfer/README.md)的[原包](https://raw.githubusercontent.com/saigyujikingyo-png/yang-mills-math-tools/02e66f4aab1845c6cc8a652315e453259ebc6f57/research/line-transfer-2026-12-03/wilson-line-transfer-2026-12-03.zip) SHA256 为 61a03de81acd147ac64ccc8a6ae67b3c8faf5cb5a215618916788afc1c5fdba5。独立解包后复跑完整入口、三份附录及 21 条 Lean 标量。两个上游复矩阵短流组共 320 项，最大绝对差 \(5.21\cdot10^{-16}\) 内。第 265 阶段仍为旧预算约 20.911742 倍，和空间带无关。
* [输入清单](inputs.json)的 27 项在包内逐一比过原始字节。随附上游文内其他引用可按固定提交访问。上游两盒 7168 帧用于 [FFT、纯度和重数](orbit.json)，每盒 0、1、62、63 号四链共 448 帧逐位重放。原两份纯度梯只读取其工作摘要，未再次抽样。新验收另见 [DATA](DATA.md)。
* [接触计算](contact.json)独立取 58 项 Bessel 正级数和 105 项指数级数，每一尾以首漏项起的几何级数上控。两档六字符系数、J 和充分偶周期用分数外包。对有符号极值另做 84 个高精度复算，离散分组另作 12078 次浮点检查。资料侧 line-window 在相同归一得到同一有符号极值并另换五字符。此处保持主稿的原六字符输入，不把两个缩短比例相乘。
* [STRIP 的反射账](strip.json)含 1248 个有限双墙谱对、156 个有理等号、270 组复矩阵及 525 组前缀。近等能时在投影前精确扣掉共同常数 \(1+z^N\)，使用 \(-(1-z^j)(1-z^{N-j})\)。直接浮点相减在 \(M=d=1,\ z=.999999\) 上会把上端 .2 读成约 .200018。
* [PAIRS 的几何](pairs.json)逐个检查 42000 个中心面对和所有共面冲突，另有 65790 个周期位置、801 个有理标量、121 个球面积分数值和 4072 张短带支撑。覆盖所有周期靠纸面染色及条件积分。四维位置包含 y 和原时间 t。
* [ESCAPE 的检验](escape.json)用正谱构造 64 个完整有符号同侧成本矩阵，456 个尾部角度等号及四条有理下端。与主控并行稿 casimir-plane 的接口只用 [ESCAPE](ESCAPE.md) 明列的两个条件。所参阅的 UNIFORM.md SHA256 为 1b7f6552eb29d16442a36ec360dfc1170b19e4757e5dc81064b5d4ba1d403300，未将其余稿件或数据作为新证明的输入。
* [LineInnovation.lean](LineInnovation.lean) 的 30 条算术包含谱窗多项式、热谱有理比较、条件协方差系数和主子式。逐条打印公理，拒绝 sorryAx。群积分、正转移、条件投影、谱极限和统计模型仍须按正文审查。

## 公开来源和可移用的步骤

12 月 3 日复查 GitHub、INSPIRE、arXiv 的两日候选快照，SHA256 2ae20b349b1bd4c8c0f7f8e4a836d9c0d113ab916c050684265a2a155b05ebbd。公开方法版本仍沿用 [OpenAI 数学稿](https://github.com/openai/math/commit/3344da59991ed94f9ba711217b29c1d760badfa6)、[Anthropic formal-math](https://github.com/anthropics/formal-math/commit/487d55985d80f85f6b749248c513ec43eae38336) 和 [DeepMind AlphaProof](https://github.com/google-deepmind/alphaproof-nexus-results/commit/0647711a71183c1ea492ad60860776617ce1ea88)。采用分开检查标量、整体矩阵、原读数和反例的办法，不使用有关模型内部思维的猜测或外来质量假设。

* [Lüscher 的正转移构造](https://bib-pubdb1.desy.de/record/396349?ln=en)支持使用普通格上的正谱展开。两方向反射及真实圆权必须另外核查。本轮用一对反向热比、两个不同墙距和逼近等能的二态例检验 [STRIP](STRIP.md)。
* [NIST 的修正 Bessel 级数](https://dlmf.nist.gov/10.25#E2)及[递推和导数](https://dlmf.nist.gov/10.29)用于 [FILTER](FILTER.md) 及 [PAIRS](PAIRS.md) 的横向矩。需要补单边球面分部积分和同面双边几何，检查零场极限及两份原场系数。
* [Lüscher 与 Weisz](https://arxiv.org/abs/hep-lat/0108014)的多层方法提供分开处理固定边界下子区积分的背景。有限扫在这里另需真实条件平稳起点和正确的跨段交乘。保留未分层同帧对照、两类起步、完整交叉与两张对径片。[独立读法](independent.json)核对实际位置的合成结果。
* [Beckermann 与 Townsend](https://arxiv.org/abs/1609.09494)处理具有位移结构的矩阵奇异值。此处只借区分逼近误差与系数成本的做法。最小漏项用固定极点、无穷端归一和交错重新推导，另付权绝对和。
