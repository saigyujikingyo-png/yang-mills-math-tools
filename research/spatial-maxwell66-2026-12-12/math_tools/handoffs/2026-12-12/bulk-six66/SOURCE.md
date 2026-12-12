# 来源、归一与核验范围

## 原始接口

沿用 [OpenAI-YM-20261028 的指定提交](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)。原作用、矩阵范数、Haar、正轴序和物理提取按 [第 64 轮核对表](../innovations64/SOURCES.md)、[第 61 轮输入](../relative-pressure61/INPUT.md) 及 [第 62 轮日历](../bulk-two62/CALENDAR.md)。实内积为归一迹实部，基本表示 \(SU(2)\) 即单位四元数的实四维范数。原面价格 \(1-\operatorname{Re}\operatorname{tr}U_p/q\) 按每个几何面一次。本文未重新编译十月 Lean 源码，(605)–(684) 是纸面推导和有限核验，未将这些新命题归于该提交。

本轮复用本地已固定提交载荷，重验 [verify.py](../bulk-two62/verify.py) 的 26 个 Git blob 和 32 处源码段。重点沿用 [Scale 第 28–124 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L28-L124) 的原格尺度及 [History 第 79–233 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L79-L233) 的真实历史。已固定版本的原律和颜色约定另见上一轮核对表中所列的 [Law 第 22–87 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L22-L87) 和 [Colors 第 36–184 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Colors.lean#L36-L184)。未把 26 个 blob 的复验扩张为对所有原始文件的新复验。验证入口为

    OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/bulk-two62/verify.py --source-root /path/to/OpenAI-YM-20261028

本目录的数值检查无需该额外源码。

## 数学来源和新工作

* [ONELAW](../spatial-record64/ONELAW.md)、[FROZEN](../spatial-record64/FROZEN.md)、[WARD](../spatial-record64/WARD.md) 是[独立审计](AUDIT.md)对象。(605) 的投影取自六钉 law 的同面结构，(662) 使用其中 (45) 的一维下端。本轮另证了带退化权的球面不等式，未从单片冻结互信息推断动力学。
* [REFRESH (595)–(598)](../bulk-five65/REFRESH.md)、[CIRCLE (599)–(604)](../bulk-five65/CIRCLE.md) 给上一轮盒更新、物理速率和两片真实圆。验收式 (615) 再用 [DIRICHLET (258)–(264)](../bulk-loop61/DIRICHLET.md) 与 [ENTROPY (265)](../bulk-loop61/ENTROPY.md)。无验收的原单边更新及正谱比较独立于十月回拉的末层噪声。
* [SHELL (N1)–(N9)](../innovations64/SHELL.md)、[BRIDGE (P1)–(P8)](../innovations64/BRIDGE.md)、[DERIVATIVES (M5)](../innovations64/DERIVATIVES.md) 给原报告、中间桥、Hermite 正交与指定试词。本轮保持这些权，(620) 消去不截端时的二阶对数，(639) 用二边局部比较消去二阶损失，(643) 对全部有序更新作分量计数。
* [带词 (15)](../arc-pressure62/BAND.md) 的 \(q,\epsilon,g_1\) 是指定提取上的实际热圆正窗输入。由 [真实带差源](../innovations60/README.md) 有 (668)。[FOLDED (D2)–(D4)](../innovations64/FOLDED.md) 已用 Chebyshev 多项式与有限传播检验布局奇函数。本轮用同一普通圆上真实原更新的正低谱、镜像源和两时间自相关，并按距离能否独立选择区分 (672) 与 (674)。
* [ACTIVE (A1)–(A8)](../innovations65/ACTIVE.md)、[PHYSICAL (B1)–(B5)](../innovations65/PHYSICAL.md)、[TEST (F1)–(F6)](../innovations65/TEST.md) 的工作稿给 (658)–(667) 所用的精度报告、轨道条件及上尾目标。三页的定义在本目录 [OBSERVE](OBSERVE.md)、[BOX](BOX.md) 已按使用范围重述。这里的核先在固定 \(C,Y_s\) 后操作，没有把 \(s<\beta\) 时的两侧当成独立。另见[两端规范散度](../innovations65/BRIDGE.md) 对 (P3) 常数的改进，(621) 只需第 64 轮的系数二。改用同一原权的较小系数时二阶证明不变。对任何统一有界的步内非负权，也可在 (620) 里换权并在右端乘权上界的平方。
* [定量球面](EXPLICIT.md)、[最优多项式](ABEL.md)、[匹配链](SHARP.md)、[饱和联合谱](DISPERSION.md) 的特定估计在各页直接推导。用到的基本工具为 Haar 分部积分、正算子谱定理、有限维 Hermite 展开、圆盘对数模的 Poisson 上界与实正交多项式三项递推。没有添加外部动力学假设。外部扫描沿用 [本日第 62 轮公开来源记录](../arc-pressure62/SOURCES.md) 的覆盖。本目录没有新增外部结果、发布或登记操作。

## 独立复算

在项目根目录运行

    OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/bulk-six66/check.py

需要 Python 3 和 NumPy。程序只读正文及两个本地 Python 文件，不下载、不取样本、不写文件。源码段复验有独立入口。若单独移出本目录，正文中的相邻目录链接须随源保留，或直接运行只依赖 NumPy 的 [kinetic_check.py](kinetic_check.py) 复核新增的动力学部分。

[check.py](check.py) 以有理数复核 Bessel 正级数余量、两档冻结阈值、Ward 残平方和 (656) 的保守常数。以复步微分核对 500 个球面散度，非对易四元数核对同面投影。另检验正算子对偶、5460 个真实条件投影有序词的首末估计、两种带反射符号和真实周期高斯链的后验。

[kinetic_check.py](kinetic_check.py) 枚举 \(6^4\) 周期的四类矩形壳，检查换框、端点、标记重数和可用伙伴。用三球的第二类 Gauss–Chebyshev 积分核对 48 组两边条件 Fisher 等式。时间奇偶更新另用二态整周期及 120 个联合频率检查。三组 Abel 斜率表核对最优截点和两种积分。有限极值网格用对偶插值穷取节点，成对升为 12 维反射 Jacobi 精度，检查两色真实重抽、镜像矩及有界正弦。最后核对齐次 Gaussian 的两色系数。数值例没有代替任何尺度极限，匹配例也不是对真实 Wilson 质量的数值测量。
