# 来源、先后顺序与检验范围

2026 年 12 月 3 日。公开 GitHub、INSPIRE、arXiv 和模型方法来源索引沿用 48 小时覆盖，输出 SHA256 为 b71e20bdfda07edd564dabe5806dc7616fb2344bcc40a232b0d765f577ab7413。未以任何模型成果为本轮定理前提。这里的物理结论只在所引项目构造和传递假设成立时使用。

## 外部原始方法

* [Nilmeier、Crooks、Minh、Chodera](https://arxiv.org/pdf/1105.2278) 给出交替扰动、传播和反向路径详细平衡。本文固定全部端片与顺序币，反转确定扫描时使用平稳伴随。最小复核是 [三态逐路核算](paired_test.py)。此方法没有保证面积一致的接受率。
* [Caselle 等](https://arxiv.org/pdf/1604.05544) 在格点规范理论上使用逐步换作用和非平衡工作。要求真实的初始平衡，不能从有限冷热预热宣称成立。本文以两个同归一化的方向开方相乘，读数有界。最小检查是 [七处中间权](fixture.py)。四片纤维的归一因子和两对半弧改向另在 [本轮推导](PATHS.md) 处理。

## 同一项目的上游

逐份核本机固定 ZIP 摘要，运行各自完整及 Lean 检查。各包中直接入卡的文件按字节对照，另见 [22 份输入](inputs.json)。没有把这些程序检查解释为一般证明的机械验证。

|上游|固定版本与 ZIP 摘要|用于本卡|
|---|---|---|
|[face-library](https://github.com/saigyujikingyo-png/yang-mills-math-tools/commit/c25a3bbfcae2cf6540a560e5477b49b515cff49f)|bd4043eedcc5728a93019471abdd91168d1d18a80a3601cec9368ff3bb8b153c|短圆 (7) 后验与长圆 (8) 的异组项|
|[face-matching](https://github.com/saigyujikingyo-png/yang-mills-math-tools/commit/2b9b580658c07ea699cfef64ad2e4b2431b3c164)|88732dd0ea12deccd2e3e40c4111807ea5d178444e7412f3894d714954004b37|[同组质量](../face-matching/SHORT.md)及[长表](../face-matching/LONG.md)|
|[real-crossing](https://github.com/saigyujikingyo-png/yang-mills-math-tools/commit/ae01741badc3fb8bdd9f1b03b487f3edff442ba3)|73340ac0e54283003c5b15a73585f228b6aecba16bddcec4fb45d9263c98c29b|复核 (16)，沿用增长转谱结论作为条件|
|[rank-shift](https://github.com/saigyujikingyo-png/yang-mills-math-tools/commit/e2c617d29aff02b4fd3e1e716840210550b139c7)|121579b90be438b962fad18985b9e005e9ece68d3cf7bb169a36308630fcdfd6|序号异常事件的定义和条件传递|
|[paired-seams](https://github.com/saigyujikingyo-png/yang-mills-math-tools/commit/281757a11a654a8df4a04ee657558ba6e7e0438f)|9b06d2c20d79ea763cf497edf88c6754b2b1aeb77788a6cbfcd6bd20007e83b1|[保留互补弧的 Barker 行](../paired-seams/BARKER.md)、[冻结层限制](../paired-seams/COLLAR.md)、[单列误差](../paired-seams/MIX.md)，接本卡 (11)|
|[shape-balance](https://github.com/saigyujikingyo-png/yang-mills-math-tools/commit/a222bc8ae151d26878b8b15f5fc1022c3300bb5e)|8444c5c54d4ec8169ed2eb5f86ee42e575f9911ec0109466a4329cd0ce27bdd0|配准、固定四片与公开种子重放|

## 仍需独立反查

1. 把中圆第二对弧的顺序币错误改为独立重抽时，相对公式 (3) 会错多少。单独检验接近均值不能检出这个差别。
2. 先固定端片取平稳中间律，检查 (4) 的余项对步数是否可积。面积与步数同阶时 (6) 只控制理想项。
3. 对删格上端，先控制删格联合概率，再控制余下表的闭链。高权单点且总质量消失的例子应通过序号测试，同时不能通过未删的三圆测试。
