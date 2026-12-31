# 第 265 轮输入、交叉审计和复算

2026-12-28。沿用 [第 264 轮](../physical-glide264/README.md) 的[固定公开版本](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/65ed0dc0591988909df2e3ab4d66a20afca31013/research/physical-glide264-2026-12-15)。同一原裸史、普通全尾 S1 有界支、正物理长、各自另列的输入。

* [LZG1–35](README.md) 依序理想与保持非负的投影分解，给出每个整数动量上的整列复制、中心号换切、严格正与恒零二选一以及负贡献下限。额外复核中心号在斜层上的位置，直接用整排高斯反号实现。[程序](check.py) 及 [39 条有限引理](Audit.lean)。
* [CBR1–41](../physical-crossbar265/README.md) 双向交叉给定的秩增加，区分给定前后的布局，保留两套投影在给定前可能不对易的情形。[程序](../physical-crossbar265/check.py) 及 [52 条有限引理](../physical-crossbar265/Audit.lean)。
* [SMM1–39](../physical-summit265/README.md) 补部及两中心号的最高根为偶动量。奇步比较先固定偶盒再变分母，任意短弧测共轭对时要保留算子读法。[程序](../physical-summit265/check.py) 及 [44 条有限引理](../physical-summit265/Audit.lean)。
* [TFL1–40](../physical-torusfoil265/README.md) 局部二维反例经独核修订 TFL13 本征函数相位，原半周负迹结论保持。群秩变化，有额外场。[程序](../physical-torusfoil265/check.py) 及 [37 条有限引理](../physical-torusfoil265/Audit.lean)。

每个目录运行 `OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean`。Lean 只验证相应有限引理。脚本不生成新样本。未改三座冻结库。未取得排除补投影或原四维正隙所需的物理上界。

核对十一组登记源与[公开分支](../physical-incidence258/INPUT.md)，沿用 [OpenAI 数学历史](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/history.md) 与[方法比较](../physical-relay228/WATCH.md)。本轮没有新增外部定理输入。
