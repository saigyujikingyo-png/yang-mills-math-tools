# 只在对齐列重抽中央边

2026 年 12 月 3 日。见 [主稿和完整假设](../../../../scalar/shear_aligned_columns.md)、[有理检查](shear_aligned_columns.json) 和 [卡片](card.json)。根目录运行 `python3 -B -m scalar.shear_aligned_columns`，仅用 Python 标准库，结果写到标准输出。程序的 aligned 输入是已平行输运的单位钉和四钉和。场与方向须沿原时间列对齐。

**三种不同的结论。**

1. 固定相容有限空间格、无限时间、β≥20000，合格列上的 2/3 刷新用单片热浴保留至少 91% 整列方差，物理步系数 8d。若合格列全抽，可直接用 16d/3。这里未假设有隙。对生产点只保留其适用范围内的旧比较。
2. 若此前的原场掩码要单独支付四分之一，指定格族中至少 .05073196 的归一份额必须处于中间阶并至多使用一条合格列。这个必要条件同时使用新界与[上轮相邻先验](../../../../scalar/shear_prior_step.md)。未证该现象发生。
3. 等时裸剪切的六钉外积下端适用于两档生产耦合及所有相容空间体积。大耦合下，合格掩码给出严格的 β 的负二次幂量级。此结论不涉及时间平滑后的归一投影态。

**核验和反例。** 243 种随时间变化的非对易 Gram、512 个掩码阶数、4096 种六钉配置和两档有理 Bessel 下端已复算。加入故意错误的统一时间下界和活跃集追随稀有失败列的对照。连续估计依赖主稿证明。没有新增原场链或 Lean 声明。

**外部来源。** 已复查 [Kolesnikov–Milman 定理 1.2(1)](https://arxiv.org/pdf/1310.2526) 的 Neumann 条件，应用在每个单独的光滑球帽。受限链、去帽、时间 Gram 和六钉方差需另证。本轮 48 小时公开目录快照与 prior-step 相同，SHA256 3693c829c432bb9e0561abfc8d3cce43e2c61654dc9afeb8d878934399a0d915。参考上游 [field-order](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/c632d92937bf381529f2e0f737d733b6ab1f44a7/research/field-order-2026-12-03)。新交接 [joint-arm-return](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/1ea8e0ee2e3465d2f41df62d2050c84251203401/research/joint-arm-return-2026-12-03) 涉及生产点的四步外场与双端桥，不能将其多列增益再次加到本稿已计的同一损失上。
