# 第 248 轮　四份入口和核对边界

2026-12-28。路径日期沿用主干归档日。

| 入口 | 结论 | 可复算范围 |
|---|---|---|
| [ARC](README.md) | 全簇滤波、反射缝换轴与超半周读数，ARC13、16、17 | [脚本](check.py) 561 组阈值及四次尾、21,844 个 Newton 表、5,310 个秩预算、60 个两向自旋收缩、16,641 个决策与496 个碰撞对照。[Lean](Audit.lean) 23 条 |
| [CTZ](../physical-centers248/README.md) | 反射在中心轨道之外的余项，原格薄路与中心中性检验 | 群置换、环网、分量、交叉读数及奇迹。56 条 |
| [FC](../physical-fibercut248/README.md) | 任意双隙移动，两列自成一组时半墙分解与长条条件纯度 | 极分解、两列、群作用及信息读数。62 条 |
| [HLF](../physical-halflink248/README.md) | 同一个真实折回框的两行匹配和重接代价 | 稀疏块、真边缘与有限匹配。67 条 |

在项目根逐一运行

~~~sh
for name in arcade centers fibercut halflink
do
    OPENBLAS_NUM_THREADS=1 python3 -IB math_tools/handoffs/2026-12-15/physical-$name'248'/check.py --lean
done
~~~

Lean 4.32.0 及只读 Mathlib 缓存，共 208 条声明。省略末参数可复算各有限脚本。未形式化四维积分、谱岛延拓与同史极限。ARC 的两向自旋收缩以 \(2\cdot10^{-11}\) 相对容差验算，两端重复片各付半磁权。没有新生产链。共同输入见 [TRN](../physical-turning247/README.md)、[BU](../physical-bulk201/README.md)、[EA](../physical-arms204/README.md) 与 [M](../../2026-12-14/physical-mark107/README.md) 的固定物理盒条件。正峰上使用 [RLY](../physical-relay247/README.md) 时保留其信号消失假设。SLT 的同一底行不能改为独立重抽。

外部来源沿用 [跟踪口径](../physical-relay228/WATCH.md)、[更新记录](../physical-shelter246/INPUT.md) 及 [OpenAI 数学稿历史](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/history.md)。本轮反射缝、滤波和反例为项目内推导，未依赖新外部定理。
