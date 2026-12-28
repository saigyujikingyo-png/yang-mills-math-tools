# 第 246 轮　复算、依赖和资料筛查

2026-12-28。目录日沿用主干同批归档日。

| 入口 | 本轮新结论与适用条件 | 离线核查 |
|---|---|---|
| [SLT](README.md) | 同一首标记上，单向两口的有限分只可能落在长短单行分数的一次下降处。不同端墙先同向延长后再对换 | [程序](check.py) 精确边缘化 16,384 个严格正原子，65,536 个含随机通道的前缀和 9,216 个两行换序原子，8,074 组反射宽度，256 组尺度和。 [Lean](Audit.lean) 30 条 |
| [CRN](../physical-curtain246/README.md) | 由同号的两只短框提出四周分开的反向检验，保留首分量权和短弧两端 | 分隔、位移、三状态可逆表和反查。38 条 |
| [SPL](../physical-spline246/README.md) | 真圆同向移动的模量，有一阶矩输入时在正余量内控制最大变化。另给原单面补口的积分界 | 196,608 个路原子和补口、特征标等校验。50 条 |
| [MAT](../physical-matrix246/README.md) | 同给整行时的双端选址、开段与圆的转接和正核反例 | 整数分割、隐藏路投影、报告核与闭圆测试。46 条 |

从项目根运行

~~~sh
for name in shelter curtain spline matrix
do
  OPENBLAS_NUM_THREADS=1 python3 -IB "math_tools/handoffs/2026-12-15/physical-${name}246/check.py" --lean || exit 1
done
~~~

默认不加最后一个参数也能重跑全部有限程序。Lean 4.32.0 从本地只读 Mathlib 缓存复编，四模块共 164 条标量或有限和结果，核对逐声明公理清单。没有将任何一篇的完整格场论证、极限、热圆接缝或外部输入算成机证。

**本轮依赖。** [CAN](../physical-canopy245/README.md) 的起端保护与同给整行的内缩链，[HNG](../physical-hinge244/README.md) 的三口比较，[RCT](../physical-rowcut243/README.md) 的异时刻链式和标记并，[STR](../physical-strain242/README.md) 与 [LCT](../physical-contiguity242/README.md) 的双行发散和同史比较，[PA](../physical-path213/README.md) 的换墙，[EC](../physical-gap208/README.md) 的有隙真热迹。SLT9、10 的起点是本轮 CRN8 的单侧精确式。各条都在原稿假设下引用。没有新生产链。

**外部复查。** 12 月 28 日 03 时段按 [公开检索记录](../physical-relay228/WATCH.md) 与 [固定分支表](../physical-prefix229/WATCH.md) 重查官方 [OpenAI math 历史](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/history.md) 及已追踪的 Wilson 研究分支。可见官方主线仍停在该对象，已筛的第 387 批及第 386 批订正未见新版本。项目库按 Wilson、Astra 与日期匹配检查，已跟踪分支头未见新变化。这个检查只覆盖可见的仓库与名称，不能据此排除未公开成果或其它命名的更新。本轮无新增的外部定理依赖。
