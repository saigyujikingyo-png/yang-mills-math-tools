# 原 Wilson 两端非加性响应的扩盒复核

在同一裸耦合 \(\beta=2.299188\)、时间圆 288 上，固定原立方体、磁剪切和旧层，分别在空间边长 4、6、8 测量。两个独立设计各用 48 条新外链，第一批取 \(h=a\)，第二批取 \(h=4a\)。每一时步内，端点、空间支架和源系数在扩盒时完全对应。四格时步给较长的有限格检验。连续尺度和指定相的红外阈值仍开放。[一格预注册](math_tools/handoffs/2026-12-04/local-endpoint-cross/design.json) · [四格预注册](math_tools/handoffs/2026-12-04/local-endpoint-cross/four-step-design.json)

**已能排除的试词。** 在各自的一格时步工作事件上，把预定乘积词以冻结系数加到单端预测，会使局域立方体的均方误差至少增加 \(6.77\,10^{-4},\,7.95\,10^{-4},\,8.44\,10^{-4}\)。较长时步在六格、八格也观察到增加。双端真实互作 \(\Gamma\) 的所有可用工作区间仍含零。较长时步的四格联合事件与一个方差恒等式冲突，整盒两个通道的联合结论撤下。[全部分盒结果和风险](math_tools/handoffs/2026-12-04/local-endpoint-cross/DATA.md) · [异常行的复测](math_tools/handoffs/2026-12-04/local-endpoint-cross/DIAGNOSTIC.md)

**可继续使用的估计。** 独立重抽正负臂，在原对径片和真实补弧仍在场时，能同时读有符号交乘、母波范数、源采样误差、双端与单端误差。式 (4) 直接包围全体加性单端函数都扣除后的交乘。对旧平面另有两份独立分支的有符号 Gram。用四格原一格时步的历史分母上端后，半宽 96 的方向费用上端为 \(7.1761\,10^{-4}\)，目标为 \(2\,10^{-5}\)。已有历史二选一与完整旧层的条件推论仍依赖原事件。单独付清方向费用或得到指定真空物理质量下界仍需更强输入。[双端推导](math_tools/handoffs/2026-12-04/local-endpoint-cross/PROJECTIONS.md) · [方向位与上端](math_tools/handoffs/2026-12-04/local-endpoint-cross/ORIENTATION.md)

### 复算与输入

在解包根目录运行以下命令。默认读固定原档并逐行核对。三个开关分别重放 59 项上游包、检查 14 条 Lean 标量、重建两批全部外链和同母场诊断。依赖 Python、NumPy、SciPy、SymPy、G++ 和 Lean 4.32.0。采样器使用系统的 GCC 随机分布实现，逐字节复演使用与生成时相同的工具链。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-04/local-endpoint-cross/verify.py --upstream --lean --seeds --jobs 8
~~~

研究卡为 **local-endpoint-cross**。14 条 Lean 检查覆盖有理配方、常数和时间差因子。概率投影、真实 Wilson 条件律及统计判断的推导分别见两篇正文与数据说明。独立的有理路径枚举包括 972 个带符号包围、36 个旧层锥比较、四个真实远端方向费用以及 39 点 Maxwell 表。[完整结果](math_tools/handoffs/2026-12-04/local-endpoint-cross/report.json) · [有理算例](math_tools/handoffs/2026-12-04/local-endpoint-cross/audit.py)
