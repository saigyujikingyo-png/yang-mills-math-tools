# 一步热浴与双臂多列项

2026 年 12 月 3 日。见[推导与反向检查](../../../../scalar/shear_joint_pins.md)、[两档有理结果](report.json)和[工具卡](card.json)。在解压根目录用 Python 3 运行 `python3 -B -m scalar.shear_joint_pins`。只需标准库，保留断言。输出应与 report.json 逐字节相同。

在同一无限时间真空和同一中央函数上，式 (6) 替换四步能量下界，式 (7) 替换完整双端桥下界。两项各自已含全部多列基线。将它们用于[余项测量式](../joint-arm-return/MEASURE.md)时，保留该式的原系数、时间力扣除和分母。真实波函数的两次独立估计须交乘。没有新增样本或重算旧统计区间。

每档核验 6144 个单钉区间、993 个径向区间及其自适应矩形覆盖，另有 256 个代数检查。有限代数例只检查实现，连续参数证明见正文。高条件阶数的上端另接 [field-order](../field-order/PROOF.md)，门槛为 28 和 45。它约束的是阶数尾对归一目标的贡献，未给中间阶任何统一正下界。

主控核准[工具侧上游 1ea8e0ee](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/joint-arm-return-2026-12-03) 的原包散列 3092cd79d526d32ae1001b0559dba3f4abb31f1a145cb6512b149817afe29fd5，复算四个入口及上游 28 条 Lean 算术。新增证明采用纸面推导与有理区间，尚未形式化。

外部检索沿用 48 小时目录快照 3693c829c432bb9e0561abfc8d3cce43e2c61654dc9afeb8d878934399a0d915。对照[二元输入化简](https://arxiv.org/abs/2010.01987)与[正核的 Hilbert 度量](https://arxiv.org/abs/2309.02413)。前者提示拆分先验，后者对应单列交比。这里在真实单列条件律上直接给出二点配对和可计算的热浴重叠。仍需在指定真空支付传播态的整墙相对份额。
