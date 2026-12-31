# 第 281 轮输入、来源和复算

2026-12-29。直接前件为 [#280](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/796f09c08ba66e47b73621791c307bbd37fe4715/research/physical-allspin280-2026-12-15) 的 [U3](../physical-allspin280/Uniform.md)、[T1](../physical-allspin280/Three.md)、[A1](../physical-allspin280/Local.md)、[O1](../physical-allspin280/Orbit.md)，联合输出按 [#278 WB](../physical-spingate278/Batch.md)。T1 的外部近似群律递推来源为 [Yehuda](https://arxiv.org/abs/2607.15811)。本轮没有新增外部数学前提。复查公开登记源、[OpenAI 数学历史](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/history.md)与[六个 Wilson 分支](../physical-incidence258/INPUT.md)，未见可直接支付原温度上端的新增输入。

在本目录执行

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean
~~~

使用 Python、NumPy、Lean 4.32 与已有 mathlib 缓存。去掉末参数只执行四份程序。所有校验共 59,260 项有限测试与 42 条 Lean 声明。

* [Haar](check_haar.py) 4,238 项，含右移、拆成两只 Haar、森林、单层转轴积分等。脚本中的 R2–17 项为独立穿面与真空校准，和本包 Route 的 R 编号无关。
* [小面](check_shift.py) 5,515 项，含退化横向的原条件权、私键、定序路与低自旋例。
* [拆图](check_forest.py) 38,190 项，含 22,620 张图、逐层积分和低自旋合并。
* [共轭和幂](check_route.py) 11,317 项，P5 的 4,047 组及 3,630 组有符号矩阵消元为整数或有理数，另有 134 项整数频率。四元数微分、相反幂漏向、轴共轭、有限态旋转和类平均用浮点核。程序未抽取生产场。
* [Lean](Audit.lean) 核对标量界、最高四阶行列式、两个方向的旋转交乘、条件方差与系数、Casimir 求和等。逐条核公理白名单。表示论、解析小球、原概率联合事件、主定理和物理极限未整体形式化。

同头端同时放开两只私键时，条件化次序是核查重点。正负幂在 [固定第二面](High.md) 上有精确反例，必须对同一个输入向量积分。轴共轭可把条件角当作一维频率，需先去掉随角度变化的公共正倍率。[独核](Axis.md) 还检验了逐点取有限份候选时的额外点集并界。
