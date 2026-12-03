# Wilson 双圆的有限路径余项、正逆扫描矩和同源净损失

2026 年 12 月 3 日。工具卡 seam-resolvent。普通 SU(2) 热圆。**生产点的八组旧场净均值为 .03243378，总体上端仍未知。** 本卡没有建立四维真空质量隙。

## 结论以及各自的输入

| 结果 | 可用范围 |
|---|---|
| [原方向费用 \(W\)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/seam-resolvent-2026-12-03/research/seam-resolvent-2026-12-03/math_tools/handoffs/2026-12-03/seam-resolvent/WILSON.md) | 合并七次反射后，固定三格半圆，任意相容端片可用截面大小给 \(W/D\) 上端。12³、β=2.299188 的粗界达 \(10^{8688}\)，没有实际判别力。β≤.053、12³×6 的解析对照给 \(E S_\times<.057356\)，空间试函数取一。 |
| [有限路径余量](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/seam-resolvent-2026-12-03/research/seam-resolvent-2026-12-03/math_tools/handoffs/2026-12-03/seam-resolvent/DIRECTION.md) | 把最大前缀的损失与移位逆算子配对。2048 个区间、移位 1/2048 时，真实 128 阶矩给移位费用的上下包络比 <1.014079。改用 1/63 时，一个长度 129 的非负平方可以覆盖全部移位余量。原 \(W\) 的无穷尾另需动力学输入。 |
| [运输记录](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/seam-resolvent-2026-12-03/research/seam-resolvent-2026-12-03/math_tools/handoffs/2026-12-03/seam-resolvent/AUDIT.md) | 旧场 16 份，四对链各读两次。65536 段全部同源净均值 .03243378，追加六组 .04115919，一对链均值 .08785990。段数经过探索，无独立总体上端。真实中间权只在 16384 段抽查五点。 |
| [跨尺度压力](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/seam-resolvent-2026-12-03/research/seam-resolvent-2026-12-03/math_tools/handoffs/2026-12-03/seam-resolvent/PRESSURE.md) | 采用主控的逐轴冷却。截断对数最多有三个活跃尺度，真权总和 <88.568。若原尺度的普通路径误差不超过 .014，首次过线后第五个倍距及以后可免去代理上端的尾费。没有测出跨物理体积的共同上界。 |
| [Chat 审阅稿的应用](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/seam-resolvent-2026-12-03/research/seam-resolvent-2026-12-03/math_tools/handoffs/2026-12-03/seam-resolvent/SOURCE.md) | 在同一径向旋度源、指定相及 Ward 假设下，沿无界子列若二阶与一阶空间差分比至少 δ>0，则 \(h\Delta>4\delta/(48-5\delta)\)。实际 δ 未取得。 |

### 最小复算

从发行压缩包根目录运行。仅需 Python 3、NumPy 和兼容随包版本的 Lean 4。默认不写回数据。加上第二条命令会在临时目录编译，重放 160 条半圆和 20640 个探针值，需要 GCC、支持 x86-64-v3 的处理器和较多 CPU 时间。逐字节对照使用原浮点环境，不同数学库可能有末位差异。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/seam-resolvent/check.py --lean
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/seam-resolvent/check.py --lean --replay --jobs 2
~~~

[清单](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/seam-resolvent-2026-12-03/research/seam-resolvent-2026-12-03/math_tools/handoffs/2026-12-03/seam-resolvent/inputs.json)固定 36 个上游文件。七份报告分开复算。29 条 Lean 验算覆盖标量恒等式和有理比较，算子、条件概率、无限体积极限仍须阅读证明。发行根目录与卡目录共用本说明，离线材料在 math_tools/handoffs/2026-12-03/seam-resolvent/。上游文件中的进一步引用可从对应公开版本查阅。

### 验收约束

保留同一完整双圆、共同四端及真实内部路径。固定四分支的交叉后验平均，再扣同帧两圆的原平移得分。不能拿另一批的得分下端、常数试函数或另一条较小的事后读数替换主行。下一步应在事先固定的独立平衡链对上，对净损失期望 \(\le .0611654072\) 取单侧上端。若检验方向费用，还须按实际路径网格覆盖全部节点并计入条件分母误差。

前一轮 [seam-motion](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/seam-motion-2026-12-03) 给出同起点四次分叉和有限功的基本归一。本轮的 4096 段比较只用前两组同一旧场。
