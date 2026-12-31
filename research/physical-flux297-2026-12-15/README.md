# 第 297 轮　交叉墙、贴壁消息和整批条件总相关

2026-12-30。条件归约，独立反查与严格限制。**尚未给出真实四维 Wilson 贴壁信息的上界。** 本轮未改三座底库，未新开生产链。

## 1　可直接使用的结果

沿 [#277](math_tools/handoffs/2026-12-15/physical-peakrelay277/README.md)、[#290 SR12–15](math_tools/handoffs/2026-12-15/physical-relay290/Grid.md) 与[原场设置](math_tools/handoffs/2026-12-15/physical-flux297/Flux.md)。先固定有限形状、位置、分母和余量，经原史相容整数加细、同提取扩外盒，最后增物理层。取普通全尾 S1 及固定正紧盒的全零动量低根堆积反设。\(X\) 现在取单位立方峰，\(L=\log X\)，墙分数用未筛选普通峰圆并截到 \(b=L^2\)。\(M\ge4\) 为固定二幂，\(N=4M,\ w=1/M\)。

* [FX10–16](math_tools/handoffs/2026-12-15/physical-flux297/Collar.md) 排除留缝网读取峰号字的固定比例，保留全部时间和定宽正缝。交线处仍可泄漏。
* [FX24–27](math_tools/handoffs/2026-12-15/physical-flux297/Exchange.md) 和 [FP1–6](math_tools/handoffs/2026-12-15/physical-flux297/Parity.md) 将 \(s_2,s_3\) 压到当前墙的贴壁试验 \(e_j\)。给先前全部侧壁和当前墙内区，仅交换贴壁区与两邻整墙。三向原先需另付的角部费用被距旧墙固定正距 \(r\) 的两向读数控制。[柱角式 (2)](math_tools/handoffs/2026-12-15/physical-flux297/Corner.md) 又将其归到有限个标准二幂网格，允许较细的一组网。只控同一粗距有风险。
* [FP7–9](math_tools/handoffs/2026-12-15/physical-flux297/Parity.md) 区分了单墙与整批两种费用。对单墙，邻接条件独立下需要 \(e_j(b)+e_j(2b)\)，仅取同一上截时系数三一般可达。对整柱，给全部内区后奇偶两组贴壁条的条件互信息，恰为逐墙相加多付的量。先按实得对数比逐点扣除再截断，可直接用于 SR13。没有给每个样本的互信息密度强加非负性。
* [FS1–5](math_tools/handoffs/2026-12-15/physical-flux297/Shared.md) 同时给整排柱的全部内区，先前的每堵墙整排只付一次，所需仍仅为贴壁试验。抵掉首组再迭代，母报告对数大小至多 \(3b\) 时费用上截降为 \(9b\)，三向整网的 \(J\) 余量由 \(1/4\) 提高到 \(27/64\)。单一缺柱的余量再除 \(M^3\)。

具体地，任选固定 \(0<\delta<1/(8M)\) 和 \(r=1/(4^{k+1}M)<\delta\)。若当前三向贴壁均值与 \(M,4M,\ldots,4^kM\) 上的二向贴壁均值都是 \(o(L^2)\)，即可消去这组 SR12 的墙费用。较细每档另取合法的固定正贴壁宽。若要对所有固定网格使用此结论，验收量词亦须逐个固定。不能以随细化消失的宽度代替固定的物理宽度。

## 2　排除仅靠普通热表与墙上正性的证明

[FX1–9](math_tools/handoffs/2026-12-15/physical-flux297/Model.md)、[FX17–23](math_tools/handoffs/2026-12-15/physical-flux297/Peak.md) 给同一组普通热表的两种近邻局部模型。普通热表、时空换轴、低根计数及峰投影不能确定正交两墙的消息。原流的二向费用为 \(O(L)\)，增广流为 \(L^2-o(L^2)\)。[独核第 4 节](math_tools/handoffs/2026-12-15/physical-flux297/Review.md) 还证明固定前缀让表细化时，增广流的二向和三向贴壁试验均可满分。证明使用辅助表的私有输入，避免把可被旧墙读出的总通量再次记账。

这排掉了以普通热表与正投影独推交线小量的方案。两步成一粗格时才取正半定转移。增广模型改变了面变量、作用和局部容量，没有实现同一原裸史、基本表示单面 Wilson 作用或跨层上升。对应紧 \(U(1)\)、三色 Maxwell 的方盒与固定横截面纵模、共形窗口和固定 \(Z_c\) 的临界对照见 [Flux 第 3 节](math_tools/handoffs/2026-12-15/physical-flux297/Flux.md)。原四维所需的控制还应包含作用的定量平滑性或测量后的稳定性。下一步沿原测度估计共享边的可见代价和条件退相干。

## 3　复算与范围

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B check.py --lean
~~~

[置换与译码](math_tools/handoffs/2026-12-15/physical-flux297/first.py)、[反射与条件矩](math_tools/handoffs/2026-12-15/physical-flux297/review.py)、[柱角二元模型](math_tools/handoffs/2026-12-15/physical-flux297/corner.py) 及 [奇偶恒等式](math_tools/handoffs/2026-12-15/physical-flux297/parity.py) 独立执行。末项用正有理表逐点在乘法域检验，5,632 个样本、91,136 个子集实例、174,752 个覆盖和 5,080 个锐系数检验。四个脚本不读取生产链。[Lean 4.32](math_tools/handoffs/2026-12-15/physical-flux297/Audit.lean) 核 56 条截断、有限求和、奇偶预算和参数代数，未形式化无限极限、DLR、译码或质量隙。独核和原推导的具体分界见 [Review](math_tools/handoffs/2026-12-15/physical-flux297/Review.md) 与 [Corner](math_tools/handoffs/2026-12-15/physical-flux297/Corner.md)。
