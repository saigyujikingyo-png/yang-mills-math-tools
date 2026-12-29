# 第 251 轮　输入与复算

2026-12-28。沿用主干的日期目录。在项目根运行五份独立入口。

~~~sh
for name in tracecut cocycle flow shutter triads
do
    OPENBLAS_NUM_THREADS=1 python3 -IB math_tools/handoffs/2026-12-15/physical-$name'251'/check.py --lean
done
~~~

| 入口 | 有限检验 | Lean 4.32.0 声明数 |
|---|---|---:|
| [TCU](README.md) | [程序](check.py) 核 931 组闭环与 11,364 取向、352 个无序配对、140 次条件比较、5,328 批交错条、偶周位移及 480 棵停止树 | [28](Audit.lean) |
| [COC](../physical-cocycle251/README.md) | 同底臂差、支点、有限环面的非加性例 | 29 |
| [FLO](../physical-flow251/README.md) | 三片改时、换接、长短圆比较 | 41 |
| [SHU](../physical-shutter251/README.md) | 四边配对、矩形覆盖及相应反例 | 37 |
| [TRI](../physical-triads251/README.md) | 三色重数、分离横窗和动量下端 | 64 |

共 199 条有限或标量声明。逐个核公理输出，省略末参数只作有限检验。TCU 闭环式用分数检验，遗漏分母时有 836 个读数不符。两室和停止树另用固定种子浮点对照，不证明无限维极限。原三座底库保持只读。没有新生产样本。

共同输入见 [#107](../../2026-12-14/physical-mark107/README.md)、[BU](../physical-bulk201/README.md)、[TRN](../physical-turning247/README.md)、[FC](../physical-fibercut248/README.md)、[CRS](../physical-creases249/README.md)、[STA](../physical-strata250/README.md)。TCU3 需要固定正形状的真能量窗动量有界，引用 [ALIAS](../../2026-12-13/physical-shift87/ALIAS.md)，未断言其对增长横长的一致性。

外部跟踪沿用 [公开源口径](../physical-relay228/WATCH.md)、[补充](../physical-prefix229/WATCH.md)、[前次记录](../physical-creases249/INPUT.md) 与 [OpenAI 固定历史](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/history.md)。本轮未用未审稿消息作物理动力学输入。
