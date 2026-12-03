# 12 月 3 日来源核对与采纳边界

项目索引 `python3 -B math_tools/tool.py feeds` 的输出 SHA256 为 `b71e20bdfda07edd564dabe5806dc7616fb2344bcc40a232b0d765f577ab7413`。GitHub、INSPIRE、arXiv 的批量索引仍在同一 48 小时窗口。本轮另按正反向自由能、可逆运输、条件路径误差做定向核查。

* [Bennett 的两侧接受率估计](https://doi.org/10.1016/0021-9991(76)90078-4)及[论文原文](https://www2.stat.duke.edu/~scs/Courses/Stat376/Papers/NormConstants/FreeEnergy/BennettJCompPhys1976.pdf)提供两态归一常数比的基本方法。这里固定 logistic 偏置为零。真正额外使用的是三个普通周期的半弧几何，给反向总体均值 $b\le1/2$。若两个方向的样本都几乎无重叠，代入估计可严重失真。[旧场重放](MEASURE.md)直接给出这一情形。
* [Jarzynski 的定向换元](https://arxiv.org/abs/cond-mat/0109461)和[带运输的自由能切换](https://arxiv.org/abs/1101.2612)要求把可逆换元的体积因子计入功。[整片交换](WHOLE.md)分开原 Haar 保体积、一般条件运输和扩充一维参考变量。有限五格枚举检查排序上端和子耦合下端。引用文献不提供 Wilson 条件桥。
* [Nilmeier 等的非平衡路径提议](https://arxiv.org/abs/1105.2278)将提议路径及其反向一起处理。本轮用平稳伴随，对每次改权和更新逐项约消。三态定向环流故意破坏可逆性，校验了误用同向核的后果。路径密度比的成立不要求中间平衡，控制路径损失另需[误差界](MIX.md)等独立输入。
* [二维 SU(N) 的面抽样、和乐量与角权重](https://arxiv.org/abs/2610.09147)提供在保留闭合约束时做换元的实例。四维磁面有额外相容条件。只借用局部树和整体闭合分开处理的想法。先在原场检验生成树配准，非树部分仍造成很大的功差。
* 模型公开成果和版本沿用[同日来源表](../cycle-entropy/SOURCES.md)。沿用已记录的全迹有限体积分析和独立形式化复查流程。本轮新增有限路径、原作用和标量推导由本组独立给出。未发现能直接支付指定四维格族逆幂条件的外部结果。

[real-crossing 固定稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/ae01741badc3fb8bdd9f1b03b487f3edff442ba3/research/real-crossing-2026-12-03/math_tools/handoffs/2026-12-03/real-crossing/README.md)的[原 36 项 ZIP](https://raw.githubusercontent.com/saigyujikingyo-png/yang-mills-math-tools/ae01741badc3fb8bdd9f1b03b487f3edff442ba3/research/real-crossing-2026-12-03/wilson-real-crossing-2026-12-03.zip)已按 SHA256 `73340ac0e54283003c5b15a73585f228b6aecba16bddcec4fb45d9263c98c29b` 解包比对。三组附录和 13 条 Lean 标量通过。[SEAMS 固定文件](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/ae01741badc3fb8bdd9f1b03b487f3edff442ba3/research/real-crossing-2026-12-03/math_tools/handoffs/2026-12-03/real-crossing/SEAMS.md)另经 GitHub 读取。采用上游的谱隙蕴涵时，仍需实轴交叉、原混合相匹配和两极限前提。复算附录不能认证整个理论链条。

[上一轮发行](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/face-matching-2026-12-03)固定 `2b9b580658c07ea699cfef64ad2e4b2431b3c164`，ZIP SHA256 `88732dd0ea12deccd2e3e40c4111807ea5d178444e7412f3894d714954004b37`。[本轮依赖表](inputs.sha256)按内容去重后含 221 项，覆盖旧场生成器、旧报告、当前上游及[两缝原证明](../net-orbit/SEAM.md)。同一参数的短长圆和两根中圆按原种子重建。第 265 阶段两张根表的统计预算不能移用。
