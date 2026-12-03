# 输入版本、外部资料与证伪清单

2026 年 12 月 3 日复跑 `python3 -B math_tools/tool.py feeds`，按项目 48 小时窗口共用缓存，返回文件 SHA256 为 `3693c829c432bb9e0561abfc8d3cce43e2c61654dc9afeb8d878934399a0d915`。覆盖 GitHub、arXiv 数学物理与格点以及 INSPIRE。此处只记录会改变本轮检验设计的条目。

## 原稿和材料

* [prefix-force 固定发行](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/prefix-force-2026-12-03) 的 99 项 ZIP 散列为 `95e4ba5b3dab42045639a6c88999427aaf9ff6b17a6c75794d32f3ef25ccebad`。本机独立执行 `check.py --full --lean`，16 组检查、34 条原卡加 29 条上游 Lean 标量通过。该选项未启动 224 层的 40 链逐种子重建。这一批不进入本卡数值。288 层 64 链另外按本卡两套新增行逐种子重建。
* 用 [50ab41f5 的勘误](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/50ab41f504efc107ef05ef11df9b7ed7fd4af856/research/propagated-inner-arms-2026-12-03/math_tools/handoffs/2026-12-03/inverse-colour/ERRATUM.md) 和 [staple-fix 43 项包](https://raw.githubusercontent.com/saigyujikingyo-png/yang-mills-math-tools/50ab41f504efc107ef05ef11df9b7ed7fd4af856/research/propagated-inner-arms-2026-12-03/wilson-staple-fix-2026-12-03.zip)，散列 `9165352486584fd9f50a713de244ba4455bdab9fe6475bff6bd1e190ad8cc37f`。旧同目录的 inverse-colour 压缩包并未改名覆盖。独立复跑 `check.py --archive --lean` 验过 23 条标量和 8 链 16 场含规范变换。修正成本给 \(\mathcal R/379\) 时须包含修正试词。本卡不使用失效的全边抵消假设。
* 原[第三热权电卷积](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d25e9fe0a86c4e842f270d6fe990d74a8882276d/research/shear-third-floor-2026-12-03/math_tools/handoffs/2026-12-03/shear-third-floor/WILSON.md)在每边调和级上估计带乘法算子的逆谱成本。这里直接投影正半步在高斯空间的像，保留同一源低阶和高阶的全交叉。两条路线的分母和传出量不同。逆谱估计不提供 \(Pz_2\) 的新原场正号。

## 原文留用步骤

* [NIST DLMF 18.12.16](https://dlmf.nist.gov/18.12#E16) 固定概率型 Hermite 的生成式。它适用标准高斯测度。物理 G 的边际须先除以平方根密度。独立测试取非均匀四点先验，在 84 及 120 阶高斯求积下直接算响应、成本和余量，误差小于 \(10^{-10}\)。只对标准高斯作正交投影。
* [Montanari 的高斯观测过程 A.1](https://arxiv.org/html/2305.10690v2) 用于核对后验。Wilson 真空两端条件独立同律另依赖原转移因子分解。用 [Ordentlich–Polyanskiy 的两输入归约](https://arxiv.org/pdf/2010.01987) 对照强数据处理的量词，本卡通过成对亲和度直接证明箱内估计，避免假设全空间先验独立。2,744 个有理二点案例核对后验归一与亲和度。不能把标签两两差的上界当成真实前缀的同一条件方差。
* [OpenAI 公开数学工作](https://openai.com/index/sharing-ai-progress-in-mathematics/) 和 [Anthropic 不变子空间论文](https://hexagonmath.org/2612.00240v1) 只用于对照组织方式。重点核读了 [Lean 与纸面路线差异表](https://github.com/anthropics/formal-math/blob/6bb031d7ecd6f25331359cd20e5d4333f389da9b/isp-hilbert-spaces/DEVIATIONS.md)。本卡把截断后算子的半正定性、核的点态非负、平方误差的极限顺序和数值验收分别列出。原文的一般有界算子不能给 Wilson 正转移提供低能谱输入。没有从公开文字推断未公开的内部注意力。
* 版本覆盖包括 [OpenAI math](https://github.com/openai/math/commit/3344da59991ed94f9ba711217b29c1d760badfa6)、[Anthropic formal-math](https://github.com/anthropics/formal-math/commit/487d55985d80f85f6b749248c513ec43eae38336)、[Anthropic FLT](https://github.com/anthropics/fermats-last-theorem/commit/6e837e75355538c7f80bab5b956861e86c4eacc2) 和 [DeepMind AlphaProof Nexus](https://github.com/google-deepmind/alphaproof-nexus-results/commit/0647711a71183c1ea492ad60860776617ce1ea88)。没有用外部版本变化增强原统计条件。
