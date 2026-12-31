# 第 253 轮　输入与复算

2026-12-28。沿用主干手稿日期目录。项目根运行以下七个入口。

~~~sh
for name in needle filter integer junction mirror stencil triptych
do
    OPENBLAS_NUM_THREADS=1 python3 -IB math_tools/handoffs/2026-12-15/physical-$name'253'/check.py --lean
done
~~~

| 入口 | 复算内容 | Lean 4.32.0 声明 |
|---|---|---:|
| [NDL](README.md) | [程序](check.py) 核 1600 组菜单、777 组有符号行、6561 组两端与后验、16382 个占据串、1080 份振幅和三个后验反查 | [21](Audit.lean) |
| [FLT](../physical-filter253/README.md) | 单墙必要费、横轴可逆反例及四轴对照 | 20 |
| [INT](../physical-integer253/README.md) | 整数真动量、双斜移、任意横长 | 45 |
| [JUN](../physical-junction253/README.md) | 相接窄臂与远处补全的条件信息 | 39 |
| [MRR](../physical-mirror253/README.md) | 错位横墙、缝内桥与反射限制 | 28 |
| [STN 补编](../physical-stencil253/README.md) | 横移解析与贴边时的条件代价 | 94 |
| [TGL 补编](../physical-triptych253/README.md) | 多切口、同侧费用及三色热长检验 | 53 |

共核对 300 条有限或标量声明及其公理输出。STN、TGL 两个补编各含上轮的 74、38 条，故相对上轮增加 188 条。两个补编保留完整上下文供独立重放，未改已发布前件。NDL 有符号行、两端与后验用有理数，菜单和振幅用浮点数核对。脚本不加末参数只作有限核验。没有形式化 Wilson 连续积分或两极限，未改三座底库，未启动生产链。

沿用 [BU](../physical-bulk201/README.md)、[TRN](../physical-turning247/README.md)、[FC](../physical-fibercut248/README.md)、[CRS](../physical-creases249/README.md)、[TRI](../physical-triads251/README.md)、[STC](../physical-stretch252/README.md) 的限序和输入。JUN、STN 的反射辨向检验有各自额外前提，NDL 不要求反射在组间互换。

外部材料跟踪沿用 [范围](../physical-relay228/WATCH.md)、[补充](../physical-prefix229/WATCH.md)、[本日六分支核对](../physical-stretch252/INPUT.md) 与 [OpenAI 数学仓记录](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/history.md)。NDL 对普通分离秩直接用有限维行空间体积最大基，未假设外部张量几何结论可直接用于 Wilson 核。
