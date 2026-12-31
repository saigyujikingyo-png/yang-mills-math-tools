# 第 250 轮　输入与复算

2026-12-28。沿用主干日期目录。在项目根运行四份入口。

~~~sh
for name in strata secret braid passage
do
    OPENBLAS_NUM_THREADS=1 python3 -IB math_tools/handoffs/2026-12-15/physical-$name'250'/check.py --lean
done
~~~

| 入口 | 有限检验 | Lean 4.32.0 声明数 |
|---|---|---:|
| [STA](README.md) | [程序](check.py) 核 2,277 组比较律、4,419 支点、375 组片间联合表的 3,000 个投影、1,160 块、16,807 个非负向量、三色竞赛及 750 个删口计算 | [31](Audit.lean) |
| [SCR](../physical-secret250/README.md) | 错位缺口、真实桥的单臂、固定矩形两端的换接下界 | 27 |
| [BRD](../physical-braid250/README.md) | 奇偶换接、分段缩短及单片反例 | 28 |
| [PSG](../physical-passage250/README.md) | 变间距点与真实三片密度的尾部 | 33 |

共 119 条有限及标量声明。省略末参数只跑有限检验。主稿的整数计数与分数恒等式精确核，随机矩阵对照误差门槛 \(10^{-11}\) 或更严，固定种子。三套既有底库保持只读。未机证热核无限维压缩、四维极限与谱重数解释。没有开生产链。

共同输入见 [#107](../../2026-12-14/physical-mark107/README.md)、[BU](../physical-bulk201/README.md)、[TRN](../physical-turning247/README.md)、[FC](../physical-fibercut248/README.md)、[CRS](../physical-creases249/README.md)。涉及删口的段落另按 [EA](../physical-arms204/README.md) 使用逐分量单片消失。三臂是先在普通真圆读完整对径两片，在该同底上独立重生三条同向半桥。三条桥核相乘后重新全局归一会改底。

外部跟踪沿用 [公开源口径](../physical-relay228/WATCH.md)、[补充](../physical-prefix229/WATCH.md)、[前次记录](../physical-creases249/INPUT.md) 与 [OpenAI 固定历史](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/history.md)。本轮四篇均为项目内独立推导，未用外部结论替换物理动力学输入。
