# 同一原电步的积分梯度与相邻联合散度

**工具卡 pin-overlap，2026 年 12 月 12 日。** 对普通 Wilson 原场，内臂同一个源的双片预测为 \(f_i\)，在 \(m\) 步中的损失为 \(D=\|f_0\|^2-\|f_m\|^2\)。[合并行 (43)](math_tools/handoffs/2026-12-12/pin-overlap/JOINT.md) 把联合散度的解释量、可扣除的条件方差和未解释的连续梯度放在一次费用中。未获得指定连续相的共同正质量下端。

## 先用这三步

1. **按缝拆开试场。** 给定外端，内侧条件散度与外侧中心化电面力相减，得 \(a_j\)。两者须取在同一缝。见 [COMBINE (31)–(32)](math_tools/handoffs/2026-12-12/pin-overlap/COMBINE.md)。
2. **先去掉信号不可能读取的方向。** 对 \(Z_t=(1-t)Y+tX+\sqrt{t(1-t)/\beta}\,\xi\)，记 \({\cal G}_q=\beta^{-1/2}\nabla_ZE[q\mid Z_t,Y]\)。信号梯度只读 \(Z_t\)。把 \({\cal G}_a\) 投影到同样的信息后，所有原响应保持，任意非零的整段内部试场序列成本严格减小。保留每缝两项的交叉。见 [COMBINE (33)](math_tools/handoffs/2026-12-12/pin-overlap/COMBINE.md)。
3. **只在残余上使用角模。** 将上述投影再限到可读标量梯度的闭包，记 \(P\)。在基本 \(SU(2)\) 有限格上取 \(\chi=2\rho_\beta\cos(\pi/m)\)，\(\rho_\beta=1-(3/2+\sqrt{25/4+49\beta^2+4\beta})^{-1}\)，试场取 \((J^*J+\chi)^{-1}D_i f_i\)，其中 \(D_i=\nabla_i/\sqrt\beta\)。于是
\[
 D\ge4R_\chi+4\|(I-P){\cal G}_a\|^2_{\rm int}
                    +\|{\cal G}_s-2P{\cal G}_a\|^2_{\rm int}.
\]
末项是同一有符号残余的全阶积分，才可用 [CHANNEL (26)](math_tools/handoffs/2026-12-12/pin-overlap/CHANNEL.md)。有限势可用 [COMBINE (35)](math_tools/handoffs/2026-12-12/pin-overlap/COMBINE.md) 扣误差。对于局部非平坦掩码，改用 [JOINT (42)–(43)](math_tools/handoffs/2026-12-12/pin-overlap/JOINT.md) 的逐边势，须另收绝对误差。未投成梯度时可保留向量 Hermite 费用。

## 选用表

| 文稿 | 可核内容 | 限制 |
|---|---|---|
| [IDENTITY](math_tools/handoffs/2026-12-12/pin-overlap/IDENTITY.md) 和 [PARALLEL](math_tools/handoffs/2026-12-12/pin-overlap/PARALLEL.md) | 原散度、互补的两个正平方、无附加势的并联和 | 切场只读本片，真时间键保留 |
| [PRESSURE](math_tools/handoffs/2026-12-12/pin-overlap/PRESSURE.md) 和 [GLUE](math_tools/handoffs/2026-12-12/pin-overlap/GLUE.md) | 标量预解、两个不同钉的臂竞争、有限补丁转整臂 | 平方截断后才可付稀有事件，固定盒后取极限 |
| [MASK](math_tools/handoffs/2026-12-12/pin-overlap/MASK.md) 和 [TABLE](math_tools/handoffs/2026-12-12/pin-overlap/TABLE.md) | 每边势、同表反向归一、允许低秩例外 | 低方向数上端为尚待核实的输入 |
| [ANGULAR](math_tools/handoffs/2026-12-12/pin-overlap/ANGULAR.md) 和 [CHANNEL](math_tools/handoffs/2026-12-12/pin-overlap/CHANNEL.md) | 倾斜三球的严格有理上下界、异强度双侧全阶成本 | 场强门槛须和真实分量共同发生 |
| [COMBINE](math_tools/handoffs/2026-12-12/pin-overlap/COMBINE.md) 和 [JOINT](math_tools/handoffs/2026-12-12/pin-overlap/JOINT.md) | 逐缝创新、条件压缩、实际剩余费用 | 只付一次同源损失 |
| [GROUPS](math_tools/handoffs/2026-12-12/pin-overlap/GROUPS.md) | 有限李代数词给条件协方差下端 | 常数随紧连通群和表示变化 |
| [FLAT](math_tools/handoffs/2026-12-12/pin-overlap/FLAT.md) 和 [AUDIT](math_tools/handoffs/2026-12-12/pin-overlap/AUDIT.md) | 相邻收缩、平坦对照、原曲率、单缝与有磁钉的数值积分 | 无新增生产格采样，无四维真空统计下端 |
| [UPSTREAM](math_tools/handoffs/2026-12-12/pin-overlap/UPSTREAM.md) 和 [SOURCES](math_tools/handoffs/2026-12-12/pin-overlap/SOURCES.md) | 七个上游离线包和分析侧角模复核、文献与公开代码 | 脚本复算不代替解析证明 |

**边界对照。** 单电缝在 \(\beta=2.299188\) 的两列积分中，同一有符号响应的解释份额从 .9660063 升为 .9968346。开放电链比例 \(4R^\circ/D\) 可趋一。因此残余平方的严格正性不足以给与格距无关的比例。两种对照都没有传入连续谱结论。

## 离线复算

从解压根目录运行

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/pin-overlap/verify.py --lean
python3 -B math_tools/handoffs/2026-12-12/pin-overlap/angular.py 9.196752 --degree 128 --bits 120
~~~

测试环境为 Python 3.12.3、NumPy 1.26.4、SciPy 1.11.4、SymPy 1.12、Lean 4.32.0。去掉 --lean 可只跑七项 Python 入口。脚本不联网，不写结果。若用 elan，须事先装好所列工具链。--json 把全表打印到标准输出。报告中有理数和符号项逐值比较，浮点报告按显示位容差比较，积分还按两套节点交叉验证。[PinOverlap.lean](math_tools/handoffs/2026-12-12/pin-overlap/PinOverlap.lean) 仅覆盖 30 条标量恒等式和有理比较。[report.json](math_tools/handoffs/2026-12-12/pin-overlap/report.json) 为固定输出。
