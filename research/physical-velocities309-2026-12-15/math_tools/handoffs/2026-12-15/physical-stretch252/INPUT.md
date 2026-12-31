# 第 252 轮　输入与复算

2026-12-28，沿用主干的日期目录。在项目根运行以下五个入口。

~~~sh
for name in stretch stencil shear sliver triangle
do
    OPENBLAS_NUM_THREADS=1 python3 -IB math_tools/handoffs/2026-12-15/physical-$name'252'/check.py --lean
done
~~~

| 入口 | 有限核查 | Lean 4.32.0 声明 |
|---|---|---:|
| [STC](README.md) | [程序](check.py) 核 6,528 个周期、8,694 组双移与 1,287 张扭转表，正宽交集与相接空段 123,224 组，局部条件 3,136 组，后验表 6,435 组，奇偶读数 72,818 项 | [29](Audit.lean) |
| [STN](../physical-stencil252/README.md) | 有限回传、接触两批及同谱反例 | 74 |
| [SHR](../physical-shear252/README.md) | 真实移动顶点、双窗、整数折回与余数 | 53 |
| [SLV](../physical-sliver252/README.md) | 短段配对、中心投影和有限群反查 | 58 |
| [TGL](../physical-triangle252/README.md) | 对角配对、三色及两臂估计 | 38 |

共 252 条有限或标量声明，核对各自公理输出。脚本省略末参数只作有限检验。STC 中几何、奇偶次数为整数，复界为有理数，后验表的对数采用浮点对照。没有将全纯族极限、Wilson 迹或物理结论形式化，不改三座底库，不启动生产链。

沿用 [BU](../physical-bulk201/README.md)、[TRN](../physical-turning247/README.md)、[FC](../physical-fibercut248/README.md)、[CRS](../physical-creases249/README.md)、[TRI](../physical-triads251/README.md)、[TCU](../physical-tracecut251/README.md) 的输入和顺序。

外部跟踪沿用 [范围](../physical-relay228/WATCH.md)、[补充](../physical-prefix229/WATCH.md)、[上次记录](../physical-creases249/INPUT.md)。本轮再次查询 [OpenAI 公共数学仓](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/history.md) 及已追踪的六个 Wilson 分支，头提交与上次相同。项目分支名按 wilson、astra、2026-12-2、2026122 查询，各为 14、0、6、0 条，无新增命中。分支命名不能判断作者身份和未公开工作。未采用未经核对的外部结论。
