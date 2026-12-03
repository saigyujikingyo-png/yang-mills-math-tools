# 输入、复算与证据范围

2026 年 12 月 3 日。按固定提交和匿名下载件核对，不使用同名未发行草稿。

* [angular-pairs 固定稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/7c10900eb0c30fb8883a5a6d6410e0087637689e/research/angular-pairs-2026-12-03/math_tools/handoffs/2026-12-03/angular-pairs/README.md) 的 [168 项包](https://raw.githubusercontent.com/saigyujikingyo-png/yang-mills-math-tools/7c10900eb0c30fb8883a5a6d6410e0087637689e/research/angular-pairs-2026-12-03/wilson-angular-pairs-2026-12-03.zip) SHA256 为 8f8805c752f7344245a5a2a20a73d1d9faa7319df4c1f364bde556e58e1c5de3。重放三份附录、两盒复矩阵、16 条 Lean 标量以及第 265 阶段旧表。旧工作上端仍为旧预算 20.911742 倍。未重跑上游 4608 帧。
* [near-pair 固定稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/8cb360f07fd76f4bda95e6993193f4d4e276ef2e/research/near-pair-2026-12-03/math_tools/handoffs/2026-12-03/near-pair/README.md) 的 [12 项包](https://raw.githubusercontent.com/saigyujikingyo-png/yang-mills-math-tools/8cb360f07fd76f4bda95e6993193f4d4e276ef2e/research/near-pair-2026-12-03/wilson-near-pair-2026-12-03.zip) SHA256 为 35601d503a21b201e84eb71ab66a8779a9e937937ce050c93a6288b37f747214。重放正反跃迁的分数核及原两盒回溯下端 \(1.48083544\,10^{-10}\) 和 \(2.85657472\,10^{-10}\)。热折返可伪造普通 Hankel 秩。这一检查没有独立确认真空激发数。本轮的 J 只指 [GAIN](GAIN.md) 中的线性行。
* [mirror-cone 的四词](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/a987138da70c029ed7db8e8005ee47fc1e9b5f25/research/mirror-cone-2026-12-03/math_tools/handoffs/2026-12-03/mirror-cone/FOUR.md) 和[上游低带](../corner-team/seed13-explore.md)用于固定小耦合。继承原稿假设和误差控制，未在本卡重证强耦合展开。[19 份输入](inputs.json)与三个已读回的发行版本逐一比较。只附本卡所需文件。上游稿件中的跨目录链接可在各自完整包查阅。

## 独立检验

* [angle.py](angle.py) 以分数核实 1875 组条件独立读法和 1575 组旋转。带噪负半侧要付条件方差。同正侧代替可在真波为零时造出响应一。
* [width.py](width.py) 有 4080 组离散核与尾和、5310 组正部比较、135 组高精度导数、290 个角荷偏转对照和 9 个绕回积分。式 (21) 两个端点另用 32 阶整数卷积和分数指数界。没有用浮点积分证明不等号。
* [volume.py](volume.py) 核对三维权重的严格形状下端，另用 25 个有限 Ising 例子按条件概率枚举自适应揭示和停止的方差和。例子没有提供 Wilson 的低带前提。[packet.py](packet.py) 核对 25 个谱核、9 个有符号混合差和 6 组质量混合模型。单个质量极点的结论不可移给任意物理源。
* [预置指纹](frozen.sha256) SHA256 为 031b81b73f918067682628881eeb17d6b26cc59ce0e2d8f3397ae24ef8e54d00。本机在新链前留存，没有第三方预注册。两个新种子段的生成器各重放两次，数据包各自逐字节相同。统计样本总数仍为 128 条外链、6144 帧。旧档参与设计，未加入验收。[原始读数](measure.json)与[独立有理系数复算](audit.json)包含 245760 个原始量和 196608 个变换后读数的检查。独立生成每个试词的时空支撑，再按时间平移和反射求收缩。每个符号都先在同一帧相加，方差按整链计算。
* [独立复矩阵](fixture.py) 用上游基础面的复矩阵实现，另写截面、三格位移和完整热圆多项式。320 项最大差 \(5.14\,10^{-16}\) 以下，直接原场乘积与化简式的 128 项最大差 \(1.39\,10^{-17}\) 以下。短流只作程序检查。
* [AngularResidual.lean](AngularResidual.lean) 核实 31 条有理、整数及有限求和命题，逐条打印公理并拒绝 sorryAx。未形式化 Wilson 重构、谱极限、空间混合或抽样覆盖。本机使用 G++ 13.3.0、Python 3.12.3、NumPy 1.26.4、SciPy 1.11.4、mpmath 1.2.1，Lean 版本由 [lean-toolchain](lean-toolchain) 指定。

## 外部对照

12 月 3 日读取项目的 GitHub、INSPIRE 与 arXiv 跟踪记录，快照 SHA256 为 2ae20b349b1bd4c8c0f7f8e4a836d9c0d113ab916c050684265a2a155b05ebbd。公开方法索引包括 [OpenAI 数学稿](https://github.com/openai/math/commit/3344da59991ed94f9ba711217b29c1d760badfa6)、[Anthropic formal-math](https://github.com/anthropics/formal-math/commit/487d55985d80f85f6b749248c513ec43eae38336)及 [DeepMind AlphaProof](https://github.com/google-deepmind/alphaproof-nexus-results/commit/0647711a71183c1ea492ad60860776617ce1ea88)。本轮没有从这些项目引入新物理前提。未用公开论文推断内部模型的私人推理过程。

* [Rebeschini 与 van Handel 的比较定理，推论 2.6](https://arxiv.org/pdf/1308.4117#page=8) 提供逐点影响的比较框架。[VOLUME](VOLUME.md) 自行对冻结边后的 Wilson 热浴证明收缩并按自适应次序求和。生产耦合不满足这里用的充分条件。最小检查是固定已有记录、只变一根边，算余下观测的条件振幅。
* [Lüscher 与 Weisz 的多层估计](https://arxiv.org/pdf/hep-lat/0108014)提供固定边界下分开积分的思路。这里直接检查两张切片未变、内部场更新和跨臂乘积。有限次条件扫的无偏性仍要求真实平稳起点。两组起步差须保留。
* [Osterwalder 与 Seiler 的格点规范场研究](https://doi.org/10.1016/0003-4916(78)90039-8)用于反射正性与强耦合背景核对。物理两轴的同一相覆盖、指定极限及所用低带差商不是从该引用自动推出。对应最小反向检查为保留同侧方差，并以同正臂重用的反例验证其不可省。
