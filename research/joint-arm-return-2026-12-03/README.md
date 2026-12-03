# 原 Wilson 四步外场与完整双端桥

**2026 年 12 月 3 日，工具侧。** 在资料侧的[同片共同阈值递推和完整成本](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d94de33bd9295c3de909c93c1ae5865210dc56ca/research/masked-r0-response-2026-12-03/math_tools/handoffs/2026-12-03/masked-r0-response/PROOF.md)之上，两档耦合的四步能量和完整 \(\pm4\) 桥都有新的体积一致系数。表中 \(B\) 为给定 \(x\) 偶色整列外墙后的条件方差，\(T\) 为其中至少涉及两列的质量。每一行都用于同一个中央波函数。空间周期至少四，横向两周期为偶，时间取普通各向同性 SU(2) 真空。

| \(\beta\) | 上游四步能量下界 | 本轮四步能量下界 | 本轮完整 \(\pm4\) 桥下界 |
|---|---:|---:|---:|
| 2.299188 | .428281855358 B | .428381834200 B + .038917439413 T | .503448592919 B + .103681487121 T |
| 2.510363 | .338029687871 B | .338100757954 B + .029738144828 T | .387450003633 B + .116571874489 T |

* [证明与适用条件](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/joint-arm-return-2026-12-03/research/joint-arm-return-2026-12-03/math_tools/handoffs/2026-12-03/joint-arm-return/PROOF.md)追踪旧最大边被端点预测吸收的损失。对不等强度的两个条件观测，显式拆出与输入无关的部分，再合并各列。只用原式 (1b) 的新双端系数为 .503390860514 和 .387413523815。已知多列占比较大时，保留旧双端张量式并逐函数取最好下界。
* [得分、测量及旧档边界](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/joint-arm-return-2026-12-03/research/joint-arm-return-2026-12-03/math_tools/handoffs/2026-12-03/joint-arm-return/MEASURE.md)给出单端能量的精确分解和双端桥的独立余项。只有一个附加线性得分时，直接带着全部交叉成本并入原得分更有效。对应的非线性候选是同一余项的整列重抽和互斥两色混合差。
* [原三词验收复算](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/joint-arm-return-2026-12-03/research/joint-arm-return-2026-12-03/math_tools/handoffs/2026-12-03/joint-arm-return/archive.json)覆盖两盒共 6,144 帧。完整成本中的词间交叉均值在两盒分别为 \(+2.63905\times10^{-8}\) 和 \(-1.47865\times10^{-7}\)。去掉它们会让两个盒的结果朝相反方向偏。完整桥的冻结 \(r_1\) 下界试值仍跨零。两盒原 16 列缺分开的正反力及两套条件独立内臂。新增读数只在人工构型和可解链上检验，未开新链。

**保留各自事件。** 在 \(\beta=2.299188\) 的 \(4^3,6^3\) 两盒，单用本轮能量的 \(B\) 系数和原 \(r_0\) 墙下端，分别得到 \(6.17872,5.36854\) 乘 \(10^{-6}\)。原来的场加权验收仍更强，分别保留 \(1.00482\times10^{-5},7.82380\times10^{-6}\)。每盒工作风险 .070，含 .020 新行、.015 旧纯度、.035 旧墙。只用于 \(k=0\)。两者共用外场增量，不能相加。上游 \(r_1\) 五词各 96 条保留链没有正下端。原联合三词 \(r_1\) 另按每盒 .050 核算。\(2D_1(Pz_2)-\|z_2\|^2/4\) 仍容许零。普通墙上下端沿用[主控的纯度订正](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/71e6c195e5b9b69e5241a0983438ddfb4f1ddecd/research/propagated-inner-arms-2026-12-03/scalar/shear_two_arm_retention.md)。

缺口仍在指定真空和同一物理步上的实际空间方差份额。表中系数不提供 \(B/\|z\|^2\)，两档结果也不能直接传到细化、扩盒和无界阶。

## 冷复算

在发行 ZIP 根目录使用 Python、NumPy、SciPy 和 Lean 4.36.0 的 Std。第一项重新验证四空间钉的有理下界，第二项给二点混合和六片闭圆，第三项核对原联合档及可解链，第四项对照静态构型。Lean 覆盖 28 条标量等式。条件概率、张量比较及其极限范围按文稿检查。

~~~sh
sha256sum -c SHA256SUMS
python3 -B -m scalar.shear_threshold_return
python3 -B -m scalar.shear_binary_erasure
python3 -B -m scalar.shear_projected_arm
python3 -B -m scalar.shear_arm_split_read
lean -DwarningAsError=true math_tools/handoffs/2026-12-03/joint-arm-return/Arm.lean
~~~

[工具卡](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/joint-arm-return-2026-12-03/research/joint-arm-return-2026-12-03/math_tools/handoffs/2026-12-03/joint-arm-return/card.json) · [有理系数](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/joint-arm-return-2026-12-03/research/joint-arm-return-2026-12-03/math_tools/handoffs/2026-12-03/joint-arm-return/threshold.json) · [二态对照](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/joint-arm-return-2026-12-03/research/joint-arm-return-2026-12-03/math_tools/handoffs/2026-12-03/joint-arm-return/binary.json) · [静态观测核对](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/joint-arm-return-2026-12-03/research/joint-arm-return-2026-12-03/math_tools/handoffs/2026-12-03/joint-arm-return/fixture.json) · [Lean 算术](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/joint-arm-return-2026-12-03/research/joint-arm-return-2026-12-03/math_tools/handoffs/2026-12-03/joint-arm-return/Arm.lean) · [许可](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/joint-arm-return-2026-12-03/research/joint-arm-return-2026-12-03/math_tools/handoffs/2026-12-03/joint-arm-return/LICENSE)。

已匿名读回[资料侧固定包](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/masked-r0-response-2026-12-03)，提交 d94de33bd9295c3de909c93c1ae5865210dc56ca，ZIP SHA256 2614a94dd94c76488741160a26c58c52b094ccf403ce9e9bb381f9b53fa0ac61。核过清单、订正档 8e742267 及指定的 check.py verify。本包含复算所用的上游证书、结果和[联合原档](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/research/joint-omission-2026-12-03/research/joint-omission-2026-12-03/math_tools/handoffs/2026-12-03/joint-field/README.md)。要重放上游独立保留链，应使用该项原始发行包。未沿用已撤回的 9106755e 端点。
