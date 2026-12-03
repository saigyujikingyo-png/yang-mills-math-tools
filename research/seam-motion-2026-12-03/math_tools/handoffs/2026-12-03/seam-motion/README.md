# 普通 Wilson 双圆换接的面积界和四分支路径估计

2026 年 12 月 3 日 · 工具侧。核对 [net-orbit 固定稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e6ab2e4c43456717d80861120f9b2c5d53270356/research/net-orbit-2026-12-03/math_tools/handoffs/2026-12-03/net-orbit/README.md)。本卡研究有限热圆的测量与误差。**原粗格净损失尚未过线。**

## 哪些结论可以使用

| 结论 | 适用条件 | 下一项检验 |
|---|---|---|
| [一色积分的有序 Hölder 上界](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/seam-motion-2026-12-03/research/seam-motion-2026-12-03/math_tools/handoffs/2026-12-03/seam-motion/COLOUR.md) | 错接第一副本的六钉星，保留其余坐标不变。最末一个邻点免计，指数从 jL³/24 增至 j(4L−1)L²/80 | 粗格一切口等先验直接接受率严格小于 9.51×10⁻¹⁰，两切口虽配分相等仍小于 9.04×10⁻¹⁹ |
| [四次分叉与有界后验](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/seam-motion-2026-12-03/research/seam-motion-2026-12-03/math_tools/handoffs/2026-12-03/seam-motion/PATH.md) | 真实平衡两普通圆，公平重排，完整内部起点，给定起点四次独立提议。倒程用伴随 | 原 V₂ 可作两矩改进。另一个有界量 S₄ 的期望也上控 1−p，可用同一系数扣掉空间得分 |
| [路径损失的估计](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/seam-motion-2026-12-03/research/seam-motion-2026-12-03/math_tools/handoffs/2026-12-03/seam-motion/PATH.md) | 在归一的中间权空间计算。只对换接增量方向付正逆扫费用，允许无关的冻结因子 | 式 (3) 至 (5) 给有限阶余项和热浴分块代价。生产点还缺相对费用 |
| [完整旧场的实际对照](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/seam-motion-2026-12-03/research/seam-motion-2026-12-03/math_tools/handoffs/2026-12-03/seam-motion/AUDIT.md) | 同盒 16 份旧场，8 个配对起点，两次读数共享链。未增加平衡外链 | 同八起点 256 段，热浴平均对数比 −72.66，反射交替 −38.44。最长 4096 段只取两根，S₄ 净均值 .57344，V₂ 净均值 .69372，目标 .0611654072 |

单个物理提议先加四个半圆的对数比，最后只抽一次标签。四次提议都从同一完整状态出发。丢掉内部场、用单轨迹连续四次读数或用相同正扫代替伴随，都可能改错目标。两种净读数不可在数据上逐点择小。换接不动只能限制当前采样方法，不能据此判断纯度或质量隙。

## 离线复算

从项目根或发行包解压根执行。需要 Python 3、NumPy、SciPy、G++ 和可选的 Lean 4.32.0。原环境 G++ 13.3，逐字节重放对编译器、数学库和浮点求值有要求。检查只在临时目录生成中间文件。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/seam-motion/check.py --lean
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/seam-motion/check.py --lean --replay --jobs 2
~~~

首条验证 27 项输入指纹、4 份报告和 22 条 Lean 有理标量。第二条按记录种子重建 736 行，保持旧外场不动。[输入表](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/seam-motion-2026-12-03/research/seam-motion-2026-12-03/math_tools/handoffs/2026-12-03/seam-motion/inputs.json) · [四臂结果](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/seam-motion-2026-12-03/research/seam-motion-2026-12-03/math_tools/handoffs/2026-12-03/seam-motion/reading.json) · [有限反例](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/seam-motion-2026-12-03/research/seam-motion-2026-12-03/math_tools/handoffs/2026-12-03/seam-motion/transport.json) · [Lean 范围](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/seam-motion-2026-12-03/research/seam-motion-2026-12-03/math_tools/handoffs/2026-12-03/seam-motion/SeamMotion.lean) · [发行包](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/seam-motion-2026-12-03)。积分、路径测度、算子不等式和统计解释在正文中论证，未做完整形式化。
