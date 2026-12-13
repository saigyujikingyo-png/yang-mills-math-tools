# 91 轮来源、复算和证明边界

## 1　十月原件

直接按本机 [OpenAI-YM-20261028 固定提交的 YM 目录](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM) 的原始字节检查。提交为 3456e5e75cf8d4cd558955a5c7638fba2d68f464，根清单 SOURCES.sha256 的 SHA-256 为 7b4aefb2b7554495342c87ae9123e3e4137d02f0c03a08ed3eefe5988f4d9329。全表 9507 项，YM/ 下 9457 个 Lean 文件。[sources.sha256](sources.sha256) 另列本轮定位文件与单步生产所涉含 Alloy 字样的 Repeat 文件，均相对原件根目录。

| 十月原件中的位置 | 用途 |
|---|---|
| [Independent/ConstructionRun 14–31](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Independent/ConstructionRun.lean#L14-L31)、[Accepted 41–91](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/R2I/Campaign/Accepted.lean#L41-L91) | 结论针对原选择。另取辅助历史时，要在原存在证明内保留等级对象，不能更改已经选定的原历史。 |
| [Bardo 24](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/R2I/Campaign/Bardo.lean#L24)、[Clock 55–120](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/R2I/Campaign/Clock.lean#L55-L120) | 对每一个合法 Rolls、每一份达到等候要求的 Wait、每一份满足 Paid 与 AsDivisors 的 Levels 的量词次序及 \(B.a=a\)。 |
| Price/Intent 26–163、Price/Length 41–128、Repeat/Pane/Divisors 20–136 | 奇长度可任取充分大，首阶段、阶段过渡、等候窗口和周期整除。 |
| [RG/History 120–240](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L120-L240)、RG/Block 32–205、RG/Patch 29–185 | 精确传递、统一运行斜率、代表共用的真实量词、标签与边噪声。 |
| [Gauge/Lie 178–182](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Lie.lean#L178-L182)、Gauge/Colors 41–185、Gauge/Casimir 160–176、Gauge/Curvature 53–85 | 实 Lie 单性与非阿贝尔性、颜色度量、曲率、原 \(c_G\) 的正性。Simple 不另含群连通性。 |
| RG/PathActions 138–244、RG/Activities、RG/Masks、Lattice/Path、Lattice/Support | 六个正面方向的低频矩阵、路径宽度、支集及仿射消失。 |
| [Org/Input 37–77](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Org/Input.lean#L37-L77)、[Overlay/Schedule 90–129](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Overlay/Schedule.lean#L90-L129)、Overlay/Prior 15–18、Vac/Treasury 111–113 | 辨别全程标量价格与实际使用的 Tabs。PRICE 给第二种改写。 |
| Repeat/Roost/Foundry 26–59、Repeat/Rain/Glazing、Repeat/Venue、Repeat/Roof、V9/Calendar、V9/Psalm、V9/Heir、AnalyticBridge/VERIFIED_RESET_STEP/Downstream | 从实际购买的单步字段到 Directed.Program。每项复用及新时钟变化的判断见 [SUFFIX §3–5](SUFFIX.md)。 |
| FullVolume/Fares/Oz 18–43、V9/Heir/Fusion 56–62、Planned/ATOM_REGULAR_ESTIMATE/Geometry 47–54、Repeat/Trio/Reps 20–28 | 由 Sky.fee 约束目标邻域，再计算所需体积。 |
| PCalc/Band 23–86、PCalc/Loop、PREC/Stacks、Shoot/Criteria、FullVolume/Gain/Motion、FullVolume/Rise/Yes、FullVolume/Rise/Lemon、PhysicalNext/SERVICE/Mixer、UVNext/COUPLING_RESET/Prices | 局部启动、宽带准入次序和复位费用。 |

上表 Repeat/ 指 PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/，V9/ 指 PhysicalNext/V9_JOINT_ENDPOINT_LOAD/。包含其他逐条定位的完整行号、关键词和路径见 [audit.py](audit.py) 的 ANCHORS。该脚本用固定哈希核对原件，再作文本检查。静态 import 搜索从 Roost/Foundry 等五个入口得到 3238 个模块，其中含 Alloy 字样的 34 个，位于 Repeat/ 的 20 个。这 20 个里按同名变量词法获得的额外 sights、allowance 两字段来自 Pane/Thrills 第 25 行的局部 Paintings.Supply。名字相同的变量、隐含参数和类型类展开不能用正则表达式作形式证明。

## 2　依赖的前轮纸面输入

* [第 89 轮 AR](../physical-real89/AR.md)、[DYNAMICS](../physical-real89/DYNAMICS.md)、[LIMIT](../physical-real89/LIMIT.md) 给实弧的收缩与平坦 Hessian 温度读数、固定原盒至联合极限的裸差。所需的前轮引文按该轮 [来源表](../physical-real89/SOURCES.md) 追溯。
* [第 90 轮 OFFSET](../physical-infra90/OFFSET.md) 第一节给 \(b_i\ge200(1+|h|)\) 的高层准入，[THERMAL](../physical-infra90/THERMAL.md) 第一节给固定实位移的热表和联合极限。[REBASE](../physical-infra90/REBASE.md) 给原全程价格拆分的先行证明，本轮在原固定周期重验温度识别和局部尺寸。
* 第 83 轮 [INPUT](../../2026-12-12/physical-rg83/INPUT.md)、[CELLS](../../2026-12-12/physical-rg83/CELLS.md)、[GAS](../../2026-12-12/physical-rg83/GAS.md)、[FILL](../../2026-12-12/physical-rg83/FILL.md)、[LIFT](../../2026-12-12/physical-cone83/LIFT.md)、[PIN](../../2026-12-12/physical-rg83/PIN.md)、[SWAP](../../2026-12-12/physical-rg83/SWAP.md) 给局部核、坏胞、气体与条件密度估计。对数幂距离的强凸性数值也见 [SPARSITY §3](../physical-infra90/SPARSITY.md)。短矩形没有另行假设原有效表示。
* 第 84 轮 [UV](../../2026-12-12/physical-axis84/UV.md) 的初始幂上端，第 85 轮 [PRESSURE](../../2026-12-12/physical-thermal85/PRESSURE.md) 的真空差、单调和压强导数。双对数幂可用 [第 90 轮 FOUR](../physical-infra90/FOUR.md) 或本轮 [SEAM](SEAM.md)。带互信息副路线还用 [ENTROPY](../../2026-12-12/physical-cone83/ENTROPY.md) 及 [DROP](../../2026-12-12/physical-audit84/DROP.md)。

[paper.sha256](paper.sha256) 记录本目录各推导页直接链接到的前轮 Markdown 文件，按相对本目录的路径。前轮内部的再引用按相应轮次来源表追溯。没有引入外部计算结果、随机物理样本或未公开模拟数据。

## 3　复算

在本目录执行下列命令，默认原件位于 /tmp/ym-column-october-audit/ 下。也可在 audit.py、price.py、extract.py 后加原件根目录参数，所给目录内应同时有 YM/ 和 SOURCES.sha256。数值检查需要 Python 3.10 以上及 NumPy，其他三个脚本只用标准库。均无网络读取、原件修改或长任务。

    python3 -B audit.py
    python3 -B check.py
    python3 -B price.py
    python3 -B extract.py
    sha256sum -c SELF.sha256

[check.py](check.py) 在固定种子下检验时钟网格、跨锚点符号、原弧算子不等式、拼接混合差、树与旋度、时间乘积、矩形四轴对称、格点真空和收敛、三维 Lie 系数及接缝分箱。空间格和与独立的高斯分解求和比较。浮点结果可能随数值库在末位不同。

[price.py](price.py) 和 [extract.py](extract.py) 为相互独立的两个候选源码变换。默认只检查原件、打印摘要，加 --diff 可在标准输出得到对应补丁。两个补丁只在本机用 git apply --check 作只读检查，没有应用。前者只改 Overlay/Schedule，后者增加一个平行结构，目标限于单步 Roost/Foundry。它们都没有重新编译所需的十月 import 链。因而源码检查、有限维数值检查与纸面证明应分别评估。

本轮所有新增结论均属于纸面推导，特别是 SUFFIX 的字段转移、WIRING 的条件拼接、SLICE 的图和 Jacobian、REVERSAL 的全变差及 COMPRESSION 的反向。原件哈希一致不能替代对这些步骤的独立审读。
