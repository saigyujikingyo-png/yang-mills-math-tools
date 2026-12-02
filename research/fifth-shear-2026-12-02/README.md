# 原 Wilson 的联合环、中点与同源扩盒

研究对象是同一裸耦合的两个有限空间盒。515 个环在近端给出五条精确行和四个有理约束见证。带符号的 64 项空间总和给慢窗单侧 95% 工作上端 0.011359，三块逐项平方预算显示出显著的剩余量。远端同源单步谱在两盒较大值的 95% 工作上端为 0.795388418。严格有限维结论、原作用条件不等式、统计端点及仍缺的极限估计均附原数据。[研究卡](math_tools/CARD-joint515-volume.md) · [复现与原档](math_tools/handoffs/2026-12-02/joint515-volume/README.md)

~~~sh
sha256sum --quiet --check SHA256SUMS
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-02/joint515-volume/verify.py
lean -DwarningAsError=true math_tools/frontier_2026/Joint515Volume.lean
~~~

## 57 个空间位移的剪切配对与单副本首返

普通各向同性 SU(2) Wilson 固定盒的 57 行配对及三批从种子重放的独立读数均收入本包。12 个可同点放置的三步分量给严格正扣除。加入时间反射奇通道后，两类冻结尺规在共同留出的 16 条链上有正的统计下端。包内含有理 Wilson 环行、仍跨零的逐环确定性界以及可输入新盒谱端的首返筛选器。对角位移上的交叉第五距与原试词严格正交，能分开两份短距配对相同的对照谱。相应的 166 项原环目标和独立 24 链验收也收入本包，验收区间跨零。有限盒的慢窗门槛与统一的物理谱隙仍待证明。[研究结果](scalar/shear_displaced_result.md) · [57 项配对表](math_tools/handoffs/2026-12-02/spatial57-return/pairs57.csv) · [复算与原种子](math_tools/handoffs/2026-12-02/spatial57-return/README.md)

~~~sh
sha256sum --quiet --check SHA256SUMS
python3 -B math_tools/tool.py show spatial57-return
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-02/spatial57-return/verify.py
lean -DwarningAsError=true math_tools/frontier_2026/Spatial57Return.lean
~~~

## 前版的无限真空与有限 Wilson 块

这一版合入主控公开的三张谱窗卡，增加原 Wilson 空间场条件积分、极端磁面事件的概率界、无限体积的局域上下界和同源远时距的回推恒等式。周期 SU(2) 测试盒为 4³×12，三个空间方向与时间方向共用同一个耦合 2.299188。其余空间场的积分符号、扩盒和去截止后的物理质量隙仍待求解。

[单副本首返检验与运行命令](math_tools/CARD-wilson-two-ends-return.md) · [本轮工具卡和命令](math_tools/CARD-wilson-two-ends.md) · [详细推导及适用假设](scalar/shear_spatial_two_ends.md) · [首返压缩与不交谱窗](scalar/shear_renewal_transfer.md) · [四条 Lean 代数引理](math_tools/frontier_2026/WilsonTwoEnds.lean) · [主控的三张原卡](math_tools/handoffs/2026-12-02/wilson-window-scale/README.md) · [三卡固定上游](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/a2e7fb4cee22ad780850d996e1de689bab309f56/research/math_tools/handoffs/2026-12-02)

在本目录运行 `sha256sum --check SHA256SUMS` 检查全部材料，运行 `python3 -B math_tools/tool.py show wilson-two-ends` 调用新卡。脚本依赖见 requirements-computations.txt；四条 Lean 引理只用标准库。

## 上一版的原 Wilson 剪切中点、双周期纯度与同源真空倍距

本版在 2026 年 12 月 2 日第五时距公开基线上增加了三批独立数据、两个各向同性 Haar 积分任务、一个小磁耦合严格区间及六条 Lean 代数引理。固定盒为周期空间 4³，规范群为 SU(2)。各向同性的两个目标符号仍有待确定性求值。

[本轮工具卡与运行命令](math_tools/CARD-midpoint-purity.md) · [推导、工作区间和反例](scalar/midpoint_purity_closure.md) · [原作用有理积分](scalar/midpoint_purity_haar.md) · [独立短圆交叉核验](scalar/isotropic_purity_doubling.md)

解压后可先运行 `sha256sum --check SHA256SUMS`。下文保留第五时距基线的用法。

## 上一轮的第五时距

2026 年 12 月 2 日。本文档对应工具卡 340 和 341，涵盖周期空间格 \(4^3\) 的纯 \(SU(2)\) Wilson 作用。每个相关函数都使用同一个空间平均、去迹的对角剪切插入。时间差分源另外固定一格缓冲和一阶差分。[工具卡](math_tools/CARDS-340-341.md)

## 研究结果

- **第五时距的原环不等式。** 在 12 层热圆有 \(15787961W_5\ge18582720W_3-7023616W_2\)。两份候选谱的共同精确校准下，右侧给出 \(W_5/W_1\ge176792/33831345\)。此行已接入 105,704 条原环等式的双通道字典，两份修复后的有理赋值都通过。[解析推导](scalar/ir_fifth_results.md) · [原环证书](scalar/ward_overlap_attack/fifth_thermal_row.md)
- **能分开两谱的量。** 用原剪切对 \(W_1\) 的贡献归一，考察转移本征值之比 \(x\in[5/9,1]\) 的总权。上限 \(1/64\) 位于两份有理谱的 0.00927215、0.01802036 之间。在各向同性 \(\beta=2.299188\) 的 16 条独立验收链上，相应原读数对比的 95% 整链工作区间为 \([-3.06742,-0.31439]\times10^{-5}\)。小磁耦合区中该窗有严格上界 0.002793。[窗口推导和与中点的关系](scalar/ir_fifth_results.md) · [独立验收档案](math_tools/frontier_2026/fifth-window.json)
- **真实有限体积的完整目标。** 对应原字典的同一格盒上，24 条预登记确认链的第五读数低于两个候选预测。在另 32 条新链上，完整 \(L=(3W_2-30W_3+83W_4-88W_5+32W_6)/12\) 的双侧 95% 整链工作区间为 \([0.92271,1.32112]\times10^{-4}\)。整链推断依赖平衡和近似正态。[统计定义和逐帧归档](scalar/ir_fifth_results.md)
- **同源倍距。** 在 \(\beta_t=2.299188,\ 0\le\beta_s\le1/200000\) 的固定空间盒，时间真空中的归一剪切源对每个 \(s>0\) 满足 \(c(s)^2/c(2s)>0.8615382\)。在各向同性点，24 与 48 格热圆使用相同统计事件、热核单调性和差值后，第三级 \(s=4\) 的工作下界分别为 \(1.55798\times10^{-7}\)、\(9.98491\times10^{-7}\)。后两级来自解析传播。推广到无界物理时距、无限体积和连续极限仍需动力学估计。[严格证明与待合龙的条件](scalar/ir_fifth_overlap.md) · [热核差值](scalar/thermal_overlap_monotone.md)

## 复算

在本目录下运行。数值复算所用的 Python 包版本见 requirements-computations.txt。形式化使用 Lean 4.32.0 及标准库。程序默认读取归档。完整的原环证书核验需要比前三项更多的运行内存。

~~~sh
sha256sum --check SHA256SUMS
python3 -B -m scalar.ir_fifth_fold
python3 -B -m scalar.ir_fifth_transfer
python3 -B -m scalar.ir_fifth_chains
python3 -B -m scalar.ir_fifth_window
python3 -B -m scalar.thermal_overlap_monotone
OPENBLAS_NUM_THREADS=1 python3 -B -m scalar.ward_overlap_attack.fifth_thermal_row --verify
lean -DwarningAsError=true math_tools/frontier_2026/FifthFold.lean
~~~

以下命令从种子开始编译 C++ 观测器，重放两项逐帧归档。各命令使用单独的新目录。相同编译器和处理器设置下可做字节比较，跨平台可对比逐帧数值。

~~~sh
python3 -B -m scalar.ir_fifth_chains --replay-to ./replay-baseline --workers 8
python3 -B -m scalar.ir_fifth_window --replay-to ./replay-window --workers 8
cmp replay-baseline/fifth-chains.npz math_tools/frontier_2026/fifth-chains.npz
cmp replay-window/fifth-window.npz math_tools/frontier_2026/fifth-window.npz
~~~

首次使用完整数据可从 zip 解压后进入本目录。范围涵盖本轮六组共 116 条链、四份独立验收设计、原环证书及六项 Lean 代数核验。旧阶段原稿中的交叉引用可由同一研究仓库的历史发布追溯。[标准 Wilson 转移](https://bib-pubdb1.desy.de/record/396349) · [分层读数的原始论文](https://arxiv.org/abs/hep-lat/0108014) · [Clay 问题定义](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf)
