# 遗漏热权的容量预检与第三个方向

**结论。** 三个有效方向用于原有短圆纯度放宽，纯度下端必须严格超过 \(57/340\)。第三个方向可选三个基本面排序的奇偶号。它和剪切双重态分属两个不同表示，因此无需为假设的双重态丢掉这一项。两盒真空下已经能严格证明三项遗漏热权为正。数值下端很小，现阶段没有改善原有工作上端的显示精度。

[容量、分类型与三循环判据](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/rank-floor-2026-12-03/research/rank-floor-2026-12-03/math_tools/handoffs/2026-12-03/rank-floor/PROOF.md) · [原 Wilson 三方向证明](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/rank-floor-2026-12-03/research/rank-floor-2026-12-03/math_tools/handoffs/2026-12-03/rank-floor/WILSON.md) · [逐梯核查和测量合同](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/rank-floor-2026-12-03/research/rank-floor-2026-12-03/math_tools/handoffs/2026-12-03/rank-floor/MEASURE.md) · [来源](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/rank-floor-2026-12-03/research/rank-floor-2026-12-03/math_tools/handoffs/2026-12-03/rank-floor/SOURCES.md) · [工具卡](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/rank-floor-2026-12-03/research/rank-floor-2026-12-03/math_tools/handoffs/2026-12-03/rank-floor/card.json)

## 先选路

1. 已有两盒各自的 .025 中性工作事件均超过空字典 \(57/169\)，各自已通过。32 梯没有分取向的真空传播矩。新排序词的等时 Gram 精确为 \(I_3\)，另外两矩只有确定性区间。
2. 若将来纯度下端只有 .12，原放宽至少需六个有效方向。继续补到三个也无法过关。
3. 若将来同一事件能给 \(p_0=.30\)，交替词只需验 \(G_2-.18G_1>0\) 就能排除剪切慢双重态。另一路只需新测中性三轴循环接缝比 \(R\ge .14\)，可把门槛降至 \(53537/180000<.30\)，不需要真空三矩。这些是条件示例。
4. 对只满足遗漏压缩块界的方案，须继续联合检验保留块和交叉块。短圆遗漏上端不能直接取 \(4/3\) 次幂。

## 使用和复算

从解压根运行。快速模式只需要 Python 3 标准库。完整模式还需要 NumPy、SciPy，Lean 核查使用 4.36 的 Std。复算只读档案。

```sh
p=math_tools/handoffs/2026-12-03/rank-floor
python3 -B "$p/check.py"
OPENBLAS_NUM_THREADS=1 python3 -B "$p/check.py" --full --lean
```

完整模式重放 32 梯 98,304 行，复核三份上游与三份本轮给定结果。27 条新增 Lean 标量引理和上游 19 条算术分开统计。算子、真空、概率和极限论证仍由数学文稿承担。

在本目录导入 capacity。preflight(r) 输出当前秩最低门槛的有理夹逼，first_possible(p0) 返回第一个尚可能通过的秩。若另有独立的外部下限表，先核对反向列表可行，再用 outside_preflight 检查扩充后的必要门槛。protected(s,c,u,g,other,same) 接受其他类型和目标类型的两份下限。cycle_cap(R) 用中性短圆的三轴循环比下端，seam_cap(b) 用等先验混合中两种非恒等缝的合计标签概率下端。gram_scalar 接收同一事件的 \(G_1,G_2\) 上下端。分数参数使用整数、分数字符串或 Fraction。wilson 中的 faces 和 plane_means 分别对应局部及零动量版本。

新增检验含 5,940 次分类型上界对照、336 次三循环谱对照、一个可逆十二态例和错误重用方向的反例。未生成新 Wilson 生产链，没有为细格冷热分歧补发统计覆盖率，没有取得无界阶、扩盒或去格距下的共同质量下界。
