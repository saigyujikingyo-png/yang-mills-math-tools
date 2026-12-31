# 第 244 轮　条件、读法与离线验算

2026-12-28。沿 [RCT](../physical-rowcut243/README.md) 和 [STR](../physical-strain242/README.md)，三项同史条件见 [HNG §1](README.md)。表中“真分数”均指以本圆边缘密度计算的条件信息密度。一个短框、各口位置及正物理距离先固定，有限菜单和门槛先固定，横向标记的截断误差最后消去。

| 问题 | 检验 | 仍需注意 |
|---|---|---|
| 已给两堵整环墙，可否只读一张局部盖 | [HNG5–8](README.md) 用目标左右各一口，真分数在各非零标记上发散 | 两口都从预给的行里挪给对手，方可控制给墙费用 |
| 只用一只辅助口 | HNG11–14 把低分转成目标内每对小口的高分，HNG16–22 改读一张整圈盖和短墙 | 不能把标记条件律直接拿来做反射 |
| 盖还能不能继续删 | [PRN1–23](../physical-prune244/README.md) 给两盖各缺一处后中行完全独立等检验 | 变群、改作用或改耦合，未在本合取中实现 |
| 在两底和标记条件下检查所有中间切口 | [ESC1–25](../physical-escape244/README.md) 用窄带噪声重抽的高次幂迹 | [WHH3](../physical-wallheat244/README.md) 说明 ESC31 的放宽在原场一定爆掉 |
| 能否只查真初墙传出的后验 | WHH4–27 对真初墙密度用熵损失，给回程一墙可只看去程 | 所用混合量以真条件律计算，尚无足够的反向估计 |

主稿复算包括 120 张正表、36 组有非零回程修正的双臂、87,376 个有向掩码和 2,112 个带正转移的反射比较。PRN 有 21,840 个删盖模式和 69,984 个非交换单盖原子。ESC 有 64 个双弧和 432 个不对易迹比较。WHH 有 2,800 个桥内熵损失与 180 条选址规则。均为有限表、整数或浮点校核，不含四维新生产链。Lean 4.32 分别核有限或标量声明 27、25、26、24 条。物理输入、极限和一般概率证明保留为纸面推导。

项目根离线运行，使用现有只读依赖。
~~~sh
for name in hinge prune escape wallheat
do
  OPENBLAS_NUM_THREADS=1 python3 -IB math_tools/handoffs/2026-12-15/physical-"$name"244/check.py --lean
done
~~~

外部筛选沿 [第 243 轮](../physical-rowcut243/INPUT.md)，[OpenAI 数学提交](https://github.com/openai/math/commit/0364b3e06d1c3b91010358658966a9ae79491f15)、[审阅范围](../physical-prefix229/WATCH.md)、[Astra Pro 分支](../physical-collar212/WATCH.md)。本轮订阅表未变，未引入外部物理假设。
