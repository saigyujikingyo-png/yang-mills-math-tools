# Wilson 同源空间块上端和热圆角度求积

2026 年 12 月 3 日。对应卡 `wilson-midpoint-block-upper`。上游为 [ab9e6672 的原稿 (8)–(9)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/ab9e667290387d81f5742f636cb7df0c87d11117/research/propagated-inner-arms-2026-12-03/scalar/shear_midpoint_cells.md)。本包独立核验其 16 个文件，保留同一时间真空和普通热圆的区别。

## 哪些量已经得到

| 结论 | 适用条件 | 能传给下一步的量 |
|---|---|---|
| [四片插值](CELLS.md) | 普通 SU(2) 热圆，空间各周期至少四，半圈至少两步 | 原 (9) 的 \(3\beta r^2\) 与 \(2\beta^2\sum r_i^2/(1-3\beta r^2)\) 通过。用空间生成树后，12³ 的 5,184 根边变成 3,457 根弦，保持完整纯度。弦直径至多 1/6046 时，新表的 .947308 足以过原目标。没有测得该表。 |
| [同源空间块](SOURCE.md) | 原时间真空，两外臂只在端片接中段 | 试词只看中段，\(C_{2k+b}\le C_{2k}-E[(F_L-F_R)T]+E T^2/2\)。差值恰为非负平方。可直接上控原 (8) 的完整平方和。对固定个数的平移和词，每帧只须线性扫描空间。 |
| [解析角度](QUADRATURE.md) | 有符号局部环，选中两根边条件独立，其他场真实积分 | 小角表上控同源协方差。若可读真密度，\(\beta=2.299188\) 时每角 383 个内点，四角对数求积误差小于 \(6.39\,10^{-20}\)。样本误差另计。 |
| [同源回测](MEASURE.md) | 4³、6³ 各 32 条既有链，每条 96 帧，时间周期 288 | 两盒 \(W_3\) 的回溯工作上端分别 .00053451 和 .00119177。\(Pz_2\) 的六词四组回测仍跨零。另用 12³×6 的 16 个旧场做角度量级诊断。 |

**优先使用局部差值。** 同一源要在一列越来越晚的时刻保留固定比例的扣除，必须另证 \(L(T_j)\ge\delta C_{2jb}\) 且物理块长固定。若只算了部分高斯标签，局部差值还可和粗标签预测的下端配对，直接限制剩余平方和。当前回测只覆盖早期传播。对晚阶，先固定相、物理块和源，使用随阶增长的空间词，把 \(L(T_j)-\delta C_{2jb}\) 作为一条带符号原行，预先冻结系数后另取独立链。

## 怀疑派核查和反向对照

* 四张端片的磁作用各取一份。两种箱内后验外部可以不同。删去生成树时也要变换入射时间边。局部块若切开磁面，必须计入跨界项。一个局部块的高亲和度没有给整圆纯度下界。
* 时间中段的试词若读取外臂噪声，完成平方失去依据。不得把辅助矩阵的幂当作真实相隔多步的联合律。上游保留四个第 16 步反号案例。只用早期时距不能排除无限小的无隙谱尾。
* 两端各随机选一格的独立二态链反例中，源相关趋一，所选读数的交换亲和度也趋一。乘回的体积因子不能省。用角度表控制的是角读数对应的协方差，计算整片和时必须包括全部交叉。四角的解析误差不覆盖总体密度估计和浮点舍入。
* 两个 288 层盒与 12³×6 热圆分列。前者有补弧预算，尺规系回溯选择，后一组只有 8 条链。没有新独立的统计确认，没有扩盒或去截止结论。

## 复算

从离线包的根目录运行。默认只读，固定 43 个输入和本轮 `blocks.npz`，核上游报告，再逐字节比较本轮四份 JSON。`--fetch` 另读 GitHub 固定 ZIP。`--replay sample` 与 `--replay full` 分别在临时目录编译一套观察器并重放 2 条和 64 条原链，不写原档。全重放核旧值 374,784 个、新值 841,728 个。`--lean` 验本卡 14 条与上游 12 条标量引理及公理依赖，其余解析论证见正文。

~~~sh
sha256sum --quiet -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/midpoint-block-upper/check.py --lean
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/midpoint-block-upper/check.py --fetch --replay full --jobs 12
~~~

逐位参考环境为 Linux x86-64，Python 3.12.3、NumPy 1.26.4、SciPy 1.11.4、GCC 13.3，Lean 4.36.0 和上游工具链 4.32.0。其他数值库或编译器可能导致末位差异。本包的 SHA256SUMS 在包根。原始输入路径见 [inputs.sha256](inputs.sha256)，完整统计口径见 [MEASURE.md](MEASURE.md)。

## 本轮来源筛选

12 月 3 日重读 `python3 -B math_tools/tool.py feeds`。GitHub、arXiv 和 INSPIRE 候选沿用 48 小时窗口，返回文件 SHA256 为 `3693c829c432bb9e0561abfc8d3cce43e2c61654dc9afeb8d878934399a0d915`。公司公开数学仓的版本和复核动作沿用[上一轮固定清单](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d5dc179b6c87feb3d76469bc31d24b6dc8e9a6d5/research/innovation-strata-2026-12-03/math_tools/handoffs/2026-12-03/innovation-strata/SOURCES.md)。没有找到可直接承担 Wilson 晚阶相对扣除的外部定理。

* [Lüscher–Weisz 第 3 节](https://arxiv.org/pdf/hep-lat/0108014#page=5) 的时间分层使用固定边界的条件独立。借用这一切割来定义外臂和中段，额外的同源差值恒等式在本卡单独证明。用旧帧 17 个矩和有符号交叉检查时间方向。
* [Trefethen–Weideman 的周期梯形公式](https://people.maths.ox.ac.uk/trefethen/publication/PDF/2014_149.pdf#page=12) 提供解析带内的傅里叶误差方法。Wilson 混合密度开平方的无零带、相对上界、正权顺次替换须另证。用 95、191、383、511 个内点交叉检查。
* [DLMF 贝塞尔生成式](https://dlmf.nist.gov/10.35) 与 [第二类 Chebyshev 公式](https://dlmf.nist.gov/18.5#E2) 对照原热浴角核。规范群球面平均和余项另算，横向积分和字符展开在 2,464 个点相核。
* [Ordentlich–Polyanskiy](https://arxiv.org/pdf/2010.01987) 的二输入归约只用来审查缩小字典的量词。这里的反对称双副本不等式直接在真实联合律上建立。用公平二态乘积对照排除把局部读数当成全片源的推断。
