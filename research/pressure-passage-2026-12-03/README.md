# 普通 Wilson 压力余项与长短圆联合读数

工具卡 pressure-passage，2026 年 12 月 3 日。普通周期 SU(2)，保留末端规范投影。固定物理边长先细化，再扩盒。下述判据还缺生产点的共同上端。

## 结论和下一项检验

**加性余项。** 若主控 [CLOCK](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/8f5723536f97bf1b46df15692ff1c6c0debdc027/research/seed-envelope-2026-12-03/math_tools/handoffs/2026-12-03/seed-envelope/CLOCK.md) 的 H 沿指定提取无界，就有越来越多连续倍距，纯度在同一段重标耦合区间内从高值降到阈值以下，区间长度趋零。这允许每个盒的纯度在其它参数处反复波动。正向可只选固定 M 段，每段只看一个尺寸。

|文稿|已推导的结果|保留条件|
|---|---|---|
|[压力与过线](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/pressure-passage-2026-12-03/research/pressure-passage-2026-12-03/math_tools/handoffs/2026-12-03/pressure-passage/PASSAGE.md)|普通行每段隔五个倍距，合法损失各不超过 .0209078，就有 \(H\le5(M-1)+13/2\)。细格另有十四个倍距和 .02923 的一行。|各物理盒使用同一 M 上限，以各自充分细的格判定。|
|[双路径比较](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/pressure-passage-2026-12-03/research/pressure-passage-2026-12-03/math_tools/handoffs/2026-12-03/pressure-passage/OVERLAP.md)|两条相反的真实平衡路径消掉配分比，Schatten 四范数的角度控制纯度。|端片需要分别等距提升。任意打乱两片的联合坐标会失败。|
|[端片树](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/pressure-passage-2026-12-03/research/pressure-passage-2026-12-03/math_tools/handoffs/2026-12-03/pressure-passage/FOREST.md)|零耦合到 2.299188，10×12³ 中只保留两片的 3432 面之和，亲和度平方已小于 \(10^{-415}\)。|只排除该跨耦合运输。相同耦合下的换接不受此界限制。|
|[同盒两轴](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/pressure-passage-2026-12-03/research/pressure-passage-2026-12-03/math_tools/handoffs/2026-12-03/pressure-passage/THREE.md)|用两条独立普通圆读三张片，短轴取上端，长轴取下端。短轴费用单独至多 .00198597 也足够。|保留第二圆的完整回返弧，条件校正 b 只能看两张指定片。|
|[长短圆交换和平移](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/pressure-passage-2026-12-03/research/pressure-passage-2026-12-03/math_tools/handoffs/2026-12-03/pressure-passage/MERGE.md)|同一有界读数上控三圆亏量和长圆平移亏量的一半。每次只抽一个位移。|要保留长短两个完整普通圆、相同耦合、共同框架及真实反向路径。|

**另一条直接进入指定相的条件路线。** 记 L 为交换加位移的平均亏量，\(J=\sum_g\mu(g)^2\)。在[主控三圆式 (18)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/91cfbddfe82773e841d9646e6a78745022d98023/research/thermal-return-2026-12-03/math_tools/handoffs/2026-12-03/thermal-return/AFFINITY.md)的四词、原限序、支撑相等前提下，若 \(at\sim C\log Q,\ L=o(1),\ LJ\le Q^{-\eta+o(1)}\)，就有 \(\Delta\ge\eta/C\)。全粗群均匀抽样时 \(J=Q^{-3}\)，因而只需证 L 趋零即可取 \(3/C\)。近冻结的有限矩阵有未移位亏量约 .000027 而均匀位移亏量约 .8571，须测到实际动量信息。

## 原档能说明多少

同一 10×12³、β=2.299188，重建[公开旧档](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/pressure-tail-2026-12-03)的 16 条链各 96 帧，两次逐项核回原 18432 个值，新增 3072 个二矩值也逐项相同。长轴式 (4) 回溯选择 λ=3/400，得到 \(2.973\times10^{-5}\)，整链标准误 \(5.232\times10^{-5}\)。正号尚未分辨。短轴 \(S_{10}\) 缺测，不能验收 \(1-P_1-.89(1-U_1)\le.003968\)。上一轮 12³×6 的 .0611654072 另计。没有新链、联合验收或物理谱隙结论。

最省读数的下一项试验是同耦合 10×12³ 真实平衡圆对。对短轴只保留 x、y、z 三张端片，第二圆只钉一片。长轴共帧读 F 和逐项平方，预先冻结两侧系数，以独立整链验收有符号差。若回到跨耦合比较，优先验证端片运输通过 [FOREST 式 (3)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/pressure-passage-2026-12-03/research/pressure-passage-2026-12-03/math_tools/handoffs/2026-12-03/pressure-passage/FOREST.md) 的必要条件，再增加内部扫描。

## 复算

从发行包顶层运行。快速检查使用 Python 标准库及 Lean 4.32.0，重放另需 Linux 的 g++、C++17 和 nice。原始浮点列逐字节核验，工具链差异可能影响末位。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/pressure-passage/check.py --lean
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/pressure-passage/check.py --lean --replay --jobs 2
~~~

[输入清单](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/pressure-passage-2026-12-03/research/pressure-passage-2026-12-03/math_tools/handoffs/2026-12-03/pressure-passage/inputs.json)锁定 20 项上游文件。五份报告含 61328 个有序路径与间距比较、五个阈值、两项树矩上界、三端片和非分离换元反例、672 个平移配对与 336 个字符筛选。25 条 Lean 声明验证标量步骤。谱论、原场转移和极限推导仍需独立审阅。

## 方法来源

[正反路径](https://arxiv.org/abs/1105.2278)提供有向平衡构造，[格点中的可逆与随机步骤](https://arxiv.org/abs/2412.00200)提供运输参考，[NIST 的积分式](https://dlmf.nist.gov/10.32)用于 Bessel 比较。上游压力、两轴与热返回文稿按输入清单随包保存。12 月 3 日另核对 OpenAI math 3344da59、Anthropic formal-math 487d5598 与费马工程 6e837e75、DeepMind Superhuman 9b620a92 和 AlphaProof Nexus 0647711a 的公开记录。本轮没有借用这些项目中未经独立核验的动力学命题。
