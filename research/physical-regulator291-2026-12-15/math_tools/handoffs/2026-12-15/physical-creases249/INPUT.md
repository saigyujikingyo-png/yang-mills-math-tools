# 第 249 轮　输入与复算

2026-12-28。沿用主干日期目录。五份入口在同一个项目根运行。

~~~sh
for name in creases aliastight branch crosscap lattice
do
    OPENBLAS_NUM_THREADS=1 python3 -IB math_tools/handoffs/2026-12-15/physical-$name'249'/check.py --lean
done
~~~

| 入口 | 独立核查 | Lean 4.32.0 声明数 |
|---|---|---:|
| [CRS](README.md) | [脚本](check.py) 直接对 54 套非恒首根格网的 450 条桥算信息，18,528 个混合差，59,049 张有向表，1,026 个居中核，1,392 个奇异投影与 4,092 个奇偶组态 | [29](Audit.lean) |
| [ALS](../physical-aliastight249/README.md) | 20,800 网格、500 组同时复位、两类缝与频率计数 | 39 |
| [BR](../physical-branch249/README.md) | 逐段导数、近投影、有符号重数与相交反例 | 28 |
| [XCP](../physical-crosscap249/README.md) | 半圈分组、同边界、中心扭转及谱预算 | 40 |
| [LAT](../physical-lattice249/README.md) | 正模型、时间与横向换轴、退化参数与开缺口 | 43 |

共 179 条有限及标量声明。省略末参数只跑有限检验。只读三套既有底库。主稿正矩阵的数值对比容差用 \(2\cdot10^{-10}(1+|a|+|b|)\)，组合计数为逐项检查。这些验证未覆盖四维连续积分、同史极限、任意正隙下的 TV 一致性、解析根延拓或长轴条件律。无新生产链。

共同输入见 [#107](../../2026-12-14/physical-mark107/README.md)、[BU](../physical-bulk201/README.md)、[TRN](../physical-turning247/README.md) 与 [ARC](../physical-arcade248/README.md)。CRS26–27 另按 [EA](../physical-arms204/README.md) 逐分量使用单片消失。CRS2–24 不使用后一个动力学前提。LAT 给有限模型边界，未将其作用替换原 Wilson 作用。

外部跟踪沿用 [公开源口径](../physical-relay228/WATCH.md)、[补充](../physical-prefix229/WATCH.md)、[上次记录](../physical-shelter246/INPUT.md) 与 [OpenAI 固定历史](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/history.md)。本轮再次对照时该公开头未变。上述五篇是项目独立推导，不借外部证明填补未证的物理上端。
