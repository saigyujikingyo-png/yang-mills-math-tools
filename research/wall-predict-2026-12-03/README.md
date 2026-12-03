# 原核交换、局部墙预测与四阶矩

**固定两端时，整条交换链至多一键的优配率低于一半。** 在原取向压力和曲墙比较成立的范围内，丢掉该键后仍能控制真实局部墙预测。另有不要求大 β 的双桥非负积分下界。尚缺不同墙对同一传播态的预测差，或直接给出实际方差下界。

[推导和适用范围](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/wall-predict-2026-12-03/research/wall-predict-2026-12-03/math_tools/handoffs/2026-12-03/wall-predict/PROOF.md) · [三向成本和实测](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/wall-predict-2026-12-03/research/wall-predict-2026-12-03/math_tools/handoffs/2026-12-03/wall-predict/MEASURE.md) · [有理计算器](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/wall-predict-2026-12-03/research/wall-predict-2026-12-03/math_tools/handoffs/2026-12-03/wall-predict/predict.py) · [工具卡](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/wall-predict-2026-12-03/research/wall-predict-2026-12-03/math_tools/handoffs/2026-12-03/wall-predict/card.json)

| 可用量 | 输入 | 输出 |
|---|---|---|
| 式 (5)–(7) | 真实局部墙边缘、左右各 \(n\) 步、共同源 | 双端奇偶修正，预测误差不付 \(e^{8\beta m}\)，有限方差时有逐样本非负的桥下界 |
| 式 (8) | 有限段自由 Haar 端权 | 有界词的 \(L^1\) 误差至多 \(4p\|F\|_\infty\)，保留端点费 |
| 式 (9) | 真实传播态 \(f=P^dz\)，若可用则输入 \(\sqrt{M_0}\) | 在原 \(4p\|z\|^2\) 和 \(\sqrt{2M} b_2\|f\|_4^2\) 之间取小 |
| 式 (10) | 同态多张墙的局部预测、真实预测误差 | 用预测差下控加权墙方差，保留全部交叉项 |
| 式 (11) | 平衡原场、固定局部墙的有限次更新、两支独立随机数 | 无需完全混合的半差下界，或保留符号及全部试词成本的线性下界 |

指数率沿用[原稿 757b7b76](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/757b7b76dc5944b5bcf16704f7b46eea0d41f847/research/propagated-inner-arms-2026-12-03/scalar/shear_exchange_energy.md)的充分大 \(\beta\) 假设。该指数估计在现有生产点的起效条件还未验证。原一格三向配对重得 \((1.760\pm16.677)10^{-9}\)。四格的原分层 \(W-c\bar A_1\) 在两盒中心值为正，但两次相同切面的内流给出不同符号。等时和延时四阶矩均未通过。没有新开链或合并工作事件。

## 计算器

在本目录导入 predict。所有概率和权重接受整数、十进制字符串或 Fraction。center 接收两侧逐键同配、交配正权对以及两端排序号。retention 默认返回乘积下界，打开 enumerate_signs 后以指数时间精确求 \(1-\kappa\)。positive_row 接收各单元偏置和一个副本差向量，返回式 (6) 的单次积分量。contrast 接收同一主场的两份独立无偏预测，按墙、分量排列，结果允许为负。invert 接收精确范数平方、总体差的已证下界及总误差上界，保守取整反解式 (10)。finite_step 给式 (11) 扣局部误差前的带符号试词行。不能把一帧的读数直接当成总体界。

## 冷复算

从发行包根目录以 Python 3.11、NumPy 和 Lean 4.36 的 Std 运行。无需重新生成格点场。

```sh
sha256sum -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/wall-predict/check.py --lean
```

包内保留逐链全矩阵、两次内流、五份本轮报告及三份上游报告。25 条 Lean 定理只覆盖有理恒等式、单键例外的排他性和数值门槛。概率分解、压力、条件核和极限推理未形式化。

若要从原帧再抽取，在[三向反射发行](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/reflected-fourth-2026-12-03)的解压根找到同时包含 reflected-fourth 和 joint-field 的目录。给上述命令追加 --sources 和这个目录路径。脚本校验七个输入散列，逐帧核对所有迹以及同帧范数，重建本包的两份逐链数组。原 [62ad18a2 双端桥](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/joint-omission-2026-12-03)的验证档也可用于交叉比对。

未证明墙上传播的正下端、同源无界阶控制、去格距与扩盒一致性或质量间隙。
