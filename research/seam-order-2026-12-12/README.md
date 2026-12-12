# 第 53 轮　真实 Wilson 切口上需要多少个慢方向

对十月[存在性构造](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)的每个指定真空相，本轮有一项允许遗漏方向的**定隙判据**和两项原格上的**局部正结果**。仍缺不受限空间结构上的实际下界。每个群分别取常数。

## 从反向计数到正向证明

设 \(R\) 为物理周期，\(A\) 为切口向外移动的物理长度，\(a\) 为格距。先在固定 \(A,R\) 的各向同性 Wilson 原圆上计算，再依次取 \(a\downarrow0,\ R\to\infty,\ A\to\infty\)。保留原体积抽取。每层用两排电面上的群矩阵和、原高斯因子化和全部规定阶导数成本，见[第 52 轮原核](math_tools/handoffs/2026-12-12/two-cut-gap/CUT.md)。

* [计数定理 (3)–(4)](math_tools/handoffs/2026-12-12/seam-order/NECESSITY.md) 说明正能谱若在某阈值下有权，空间平移可生成任意多个低成本方向。沿同一组输入追踪预测 Gram 的行列式，不要求不同层慢方向对齐。可丢弃每层任意给定的固定数目，或只依赖 \(A\) 的数目。
* [随空间体积增长的版本 (D1)–(D2)](math_tools/handoffs/2026-12-12/seam-order/DENSITY.md) 进一步允许每层各施加 \(o(R^{3l})\) 个连续奇约束，\(l=1,2,4,\ldots\) 固定。只在零集内检验中心化单位二范数多项式的代价下界 \(\lambda_j\)。如果对至少 \(\theta\) 比例的层有 \(\lambda_j\ge ca\)，就得到所有支撑相 \(\Delta\ge 2c\theta/l\)。也可直接累计 \(\log(1+2\lambda_j)\)。这里使用原多簇反射与空间平移，先控制源及预测的振幅，再用球面奇映射求零点。多项式的逐边次数增长约为切口边数对数的平方，不能只测逐边一次或少量总阶。另有[拓扑及双截断审计](math_tools/handoffs/2026-12-12/bridge53/DENSITY_AUDIT.md)。
* 允许排除的方向数按物理体积计。允许依赖 \(A\) 的小概率损失须先在内两次极限消失。丢弃方向数随裸格点任意增长、逐表选择趋零的 \(c\)、只验某个有限前缀，都不能给 (D2)。

## 原作用上已控制的范围

1. [单尺度证明 (B)、(C)、(R)](math_tools/handoffs/2026-12-12/pair53audit/README.md) 控制任意位置、任意项数的有界和，每项最多占 \(\lfloor\beta^\delta\rfloor\) 个半宽 \(\lfloor\beta^{1/512}\rfloor\) 的小空间盒，\(0\le\delta<3/5120\)。在四维原格上，给定远外部后的均值趋向常数，估计不含整盒边数。原核在固定层上的切片代价为 \(CR_b D/\beta\)，\(R_b\) 是该证明的微观盒宽，\(D\) 为裸一阶导数平方和。沿实际轨迹，所有小成本单位方向与这种有界和的配对都趋零。因而它们不能独力覆盖物理慢信号。
2. [多尺度构造与第二种适用域](math_tools/handoffs/2026-12-12/pair53/README.md) 中，基本表示 \(SU(2)\) 上的一个任意联合函数可读任意位置的 \(k\le c\beta\) 条边，有弱方差估计。这里要求总支撑小。另有[双球条件界](math_tools/handoffs/2026-12-12/pair53/PAIR.md)与[正的小磁耦合](math_tools/handoffs/2026-12-12/pair53/COLUMNS.md)对照，后者保留有限圆扭转。
3. [任意字母表的稀疏改动](math_tools/handoffs/2026-12-12/seam-order/SPARSE.md) 将 [Aaronson–Ambainis 工作](https://arxiv.org/html/2611.09773v1#S6) 中的分数证书插值改成对每个群链接输出概率，容许同一基点有不同的改动目标。每项读至多 \(d\) 个坐标而每一坐标的改动概率至多 \(\epsilon\) 时，读数的平均绝对改变量至多 \(\pi^2d^2\epsilon\) 倍的上确界。没有把均匀布尔律假设加到 Wilson 场上。

## 反例与复算

[完整圆上的两支模型](math_tools/handoffs/2026-12-12/pair53/NEAR.md) 只在一层扰动部分磁面，逐面量可降到 \(a\beta\log\beta\)，但混合后逐边二次读数仍能有正方差、全导数费用 \(o(a)\)。共同潜变量改变了原作用。另有[单切口反例](math_tools/handoffs/2026-12-12/bridge53/README.md)，一般的正核即使保持对称、正转移、两条完整弧，逐步增量也可趋近一。两个反例不涉及原各向同性极限的反证。

本目录的 [check.py](math_tools/handoffs/2026-12-12/seam-order/check.py) 检查 243 个冲突目标插值、96 步正转移上的 20 份双端条件量、非对易矩阵及 616 次有序特征乘积、7,044 个布局和一个删方向失败对照。另三个目录各有自己的 check.py。原始输入全为解析式或固定整数，无新增蒙特卡洛工作事件。完整离线包解压后运行

    OPENBLAS_NUM_THREADS=1 python3 -B replay-all.py

项目内从各目录分别运行。需 Python 与 SymPy 及各脚本所列科学计算包。有限复核不能代替连续证明，新增结论未做全形式化。

[外部原文和本轮迁移](math_tools/handoffs/2026-12-12/seam-order/SOURCES.md) 列出可直接核查的版本。下一步优先检验允许例外量后的真场能量下界，以及对数时间上的多位置热迹。
