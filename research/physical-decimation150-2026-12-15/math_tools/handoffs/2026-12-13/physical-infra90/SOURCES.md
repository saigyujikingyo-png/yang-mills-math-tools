# 核查范围和本轮工具卡

核查日为 2026 年 12 月 13 日。数学对象是 [十月指定提交](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464) 的真实 Wilson 构造。使用本地 `OpenAI-YM-20261028-3456e5e75cf8d4cd558955a5c7638fba2d68f464` 快照。`SOURCES.sha256` 自身的 SHA-256 为 `7b4aefb2b7554495342c87ae9123e3e4137d02f0c03a08ed3eefe5988f4d9329`。本轮没有采用外部预印本的未决弱耦合条件，亦不把其他模型的压力或质量隙主张当成十月定理。

## 1　实际来源

| 入口 | 本轮使用范围 |
|---|---|
| [Independent/ConstructionRun 14–31](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Independent/ConstructionRun.lean#L14-L31)、[R2I/Campaign/Accepted 60–100](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/R2I/Campaign/Accepted.lean#L60-L100) | 同一次选择给 Run、Campaign、Pillars 与 Funded。正惩罚和原群表示均先固定。 |
| [Wilson/Law 29–87](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L29-L87)、[RG/History 165–250](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L165-L250) | 原裸作用、带宽、精确推前与同一历程。辅助矩形只用同一原作用和原核。 |
| [Gauge/Colors 96–115](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Colors.lean#L96-L115)、[Gauge/Curvature 49–95](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Curvature.lean#L49-L95)、[RG/PathActions 138–246](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/PathActions.lean#L138-L246) | 曲率的一阶导、伴随平移、路径行、原直接项和 `metric_zero`。非对易绕行的近似在 [TURNS](TURNS.md) 中另证。 |
| [Org/Input 42–76](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Org/Input.lean#L42-L76)、[Roost/Foundry 26–59](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Roost/Foundry.lean#L26-L59) | 正向上移计价时，[REBASE](REBASE.md) 拆分实际单步输入与全程标量支出。此处是纸面复原，文本锚点不能替代 Lean 证明。 |
| [第 83 轮原核表](../../2026-12-12/physical-rg83/INPUT.md)、[CELLS](../../2026-12-12/physical-rg83/CELLS.md)、[PIN](../../2026-12-12/physical-rg83/PIN.md)、[FILL](../../2026-12-12/physical-rg83/FILL.md)、[LIFT](../../2026-12-12/physical-cone83/LIFT.md) | 标量剥离、独立噪声、真核反射、完整胞、局部 Hessian 和盒皮处理。这里及以下条目都是项目纸面输入。 |
| [第 84 轮 RECTANGLE](../../2026-12-12/physical-axis84/RECTANGLE.md)、[AREA](../../2026-12-12/physical-axis84/AREA.md)、[UV](../../2026-12-12/physical-axis84/UV.md)、[DROP](../../2026-12-12/physical-audit84/DROP.md) | 原矩形、任意钉胞、稀疏分支费用、几何、单弧凸性。高层条件估计以其 (Q6)–(Q11) 与 (V1) 成立为前提。 |
| [第 85 轮 PRESSURE](../../2026-12-12/physical-thermal85/PRESSURE.md)、[第 86 轮 WEAK](../physical-dimension86/WEAK.md) | 至少一根横轴无限时的二次单调、实形状换轴恒等式、弱场高斯分块及去根行列式。 |
| [第 89 轮来源](../physical-real89/SOURCES.md)、[FLIGHT](../physical-real89/FLIGHT.md)、[AR](../physical-real89/AR.md)、[LIMIT](../physical-real89/LIMIT.md)、[PLANES](../physical-real89/PLANES.md)、[WINDOW](../physical-real89/WINDOW.md) | 真射击值、单步的逐点准入、解析束、跨盒裸位移和热表联合极限。 |
| [第 89 轮 ENDPOINT](../physical-seed89/ENDPOINT.md)、[第 90 轮 AVERAGE](../physical-uniform90/AVERAGE.md) | 只在将条件压强上端送回原支撑相时使用。 |
| 第 91 轮待核的 SCALING 定长尺度律 | 仅在 [FIXED §2](FIXED.md) 的加强、[DISCRETE §3–5](DISCRETE.md) 的定长负位移分支和相关说明中使用。基础结论及定长负向的 (V6) 不用它。 |

[DISCRETE](DISCRETE.md) 还以 [ENVELOPE](../physical-uniform90/ENVELOPE.md) 第三项为独立充分性输入。

## 2　工具卡

| 推导和类型 | 正向衔接 | 怀疑派核查与反向对照 |
|---|---|---|
| [SCREEN](SCREEN.md)、[UNFOLD](UNFOLD.md)、[ONE](ONE.md) 为基于既有纸面输入的上界 | 给三轴 \(B_h(t)\) 的单原盒读数。前一时间的反馈按整数归纳消去。 | 必须读交叉带的较宽部分。检验 (SC4) 的条件方向以及另一端壁在纵向的距离。独立小盒和全部锁定小盒具有相同单盒边缘，却给不同的 (O4)。 |
| [HOT](HOT.md)、[SHORT](SHORT.md)、[RATE](RATE.md)、[WEYL](WEYL.md) 为短时和高能渐近 | 单轴自由场首项、二三轴上端、同一真热表的有序重数增长。 | 先在固定 \(N\) 放大 \(R_p\)，共同标量在同裸格抵消。多圈不能逐根当作无代价中性列，必须计 [TURNS §4](TURNS.md) 的 Schur 补。四个短周期时 \(\sum |z|^{-4}\) 发散。 |
| [SINGULAR](SINGULAR.md)、[CURVE](CURVE.md)、[COMPARE](COMPARE.md) 为初值比较和障碍 | 压强可通过单层实际试验律比较。 | 裸条件律会在细化中分离，因此整张原格直接改权有体积代价。粗读数连续不能推出整张场律接近。 |
| [FIXED](FIXED.md)、[END](END.md)、[COPY](COPY.md) 为条件归约 | 一列负向初值，或三张真实矩形的排列计数，可各自提供压强充分条件。 | 不能用正向位移的弱场结论覆盖负向冷尾。单份边缘、少量重复抽样和置换平均不自动给稀有事件上端。 |

最值得独立重核的是 (SC2) 的读层顺序、(SC4) 在两次增宽后的交、(U3') 的初始壁及接缝量级、(S12) 中相邻重叠弧的双向收费，以及正向上移时 `Stock.Priced` 的传递依赖。在无条件红外证明中还缺 (O6) 或具有同等效力的估计。

## 3　复算入口和证据边界

在项目根执行。`audit.py` 用 Python 标准库，可另传十月源码快照根目录。其余使用 Python 3、NumPy、SciPy，本地版本分别为 NumPy 1.26.4、SciPy 1.11.4。四个脚本都不写文件。`check.py` 的末步会核对当前目录和同工作区依赖文稿的相对链接。

~~~sh
base=math_tools/handoffs/2026-12-13/physical-infra90
python3 -B "$base/audit.py"
python3 -B "$base/check.py"
OPENBLAS_NUM_THREADS=1 python3 -B "$base/tiles.py"
OPENBLAS_NUM_THREADS=1 python3 -B "$base/modes.py"
~~~

* [audit.py](audit.py) 逐个核对清单列出的 9,457 个 `YM/` Lean 文件，26 份定点文件和 111 个文本锚点。直接搜索 `Stock.consumes` 的显式出现不能排除别名或传递依赖。
* [check.py](check.py) 枚举 \(\mathbb Z_2\) Wilson 空间 \(2\times1\times1\) 的全部 64 张片和时间边。它是有限群方向对照，分离于十月简单李代数的实际应用。另按真实 \(SU(2)\) Haar 对六个平坦钉值的单边方差作积分。在非平移不变的 16,384 条离散路径上，删减壁资料的熵差约 0.019013，(SC4) 上端约 0.217071。还核算 322,560 次排列与 104 组 (V10) 参考权，以及 1,048 点的两套网格最小值递推。
* [tiles.py](tiles.py) 以有限近邻隐变量格对正负相互作用、不同观测强度、两轴各 2 或 3 次复制，共 30 组直接算出高层条件熵、开条配分和根次。它只验证有限熵恒等式和费用的方向。
* [modes.py](modes.py) 独立组装扭曲顶点、边、面差分与树约束，实测商行列式的最大对数残差 \(3.84\times10^{-13}\)。再用 Bessel 积分检查 Laplace 系数，用 theta 积分与正项立方和对照 \(c_k/d\)。单、双、三轴数值约为 \(0.219324542246,0.610643729451,1.675073821392\)。数值误差不是连续极限的严格残差证书，确切常数由 [TURNS (W4')–(W5')](TURNS.md) 的解析式定义。
