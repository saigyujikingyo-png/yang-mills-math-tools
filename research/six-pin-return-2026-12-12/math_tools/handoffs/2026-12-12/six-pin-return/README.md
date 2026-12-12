# 六钉热浴、两套闭圈与全树平均更新数

本卡接[主控第 65 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/a36cbed8c0bf3cb6b920ff019b747f6845f38f57/research/spatial-ward65-2026-12-12)和[本侧上一包](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/a63b7d1a2e2c3d7a5a39114dbe12c20ed5d30631/research/one-way-cut-2026-12-12)。各时间核都是模拟条件更新。**以下数字衡量一种热纯度上端所需的更新量。没有把模拟的迭代率当成物理时间谱隙。** 未新增外链。

## 可复用内容

|入口|能接哪一步|担忧与反查|复算|
|---|---|---|---|
|[同减六面](ENVELOPE.md)|真实 SU(2) 单弦热浴保留平方两档大于 .658454519644、.694184383757|六个面须在同一电层取迹。各边缘不必相同，把指标独立化会改变分母|[63 项有理数与两种对照](VERIFY.txt)|
|[同根两端](ENDPOINTS.md)|两套布局的固定交替下端与整组重抽上端|核须保给定远片和前缀后的原律。已给的真字母不得充当两支的共同内噪|[18 管和 24 圈](TUBES.txt)|
|[主控 OPTIMAL 复核](OPTIMAL-AUDIT.md)|完整检验 (49)–(52)，另减一项标量费用|先给 x 计算方向二阶矩，最后才用真实平均。先换成 Haar 方向可以得到假常数|[618 个 Bernstein 系数与六个工作量端点](OPT.txt)|
|[全树计算](MAXWELL.md)|任意树序、指定同核方法若总费用有界，平均更新数除以 \(\log L\) 的下极限大于 2.0386。时间周长也增长时大于 2.0522|保留三个常数方向、生成树数分母和树的近零部分。辅助频率只用于下端测试|[12 项行列式及有理积分](TREE.txt)|

第 265 阶段的 .033 仅为充分预算的放宽值。普通 \(12^3\times6\) 原圆上，24 条闭圈选出的首段同时重抽各自 60 根私边，费用在两档分别小于 .0001281 和 .0004148。**余下 3433 根单独待付。** 用同一固定次核交替且平均次数至多 9 和 10 时，仅该首段费用已越过 .033。两类日程保持的信息不同。

## 失败边界与下一步

前提为同一真实热圆、预定树与次序、逐位置固定次核和预定循环数、未另加条件控制变量。容许逐轮更换次核时，[高斯条件热浴反例](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/a63b7d1a2e2c3d7a5a39114dbe12c20ed5d30631/research/one-way-cut-2026-12-12/math_tools/handoffs/2026-12-12/one-way-cut/SCHEDULE.md)可使终点独立。改变当前弦及其余私边的联合重抽也绕过固定次核下端。前缀后段应另找不要求大量私边的联合收缩估计，再算同一全表总额。只要这一步未完成，不能由首段推断整体，也不能由一种估计器超支推出真纯度低。

## 复算

从解包目录执行以下命令。只用 Python 3.12 标准库。脚本把四项输出与原表逐字节比较，未对分析证明作全形式化。

```bash
sha256sum -c SHA256SUMS
python3 -I -B math_tools/handoffs/2026-12-12/six-pin-return/check.py
```

## 方法来源

第 65 轮的同时转电层、18 管、正函数逐点最优、双电面试场和一层 Maxwell 行列式由主控提出。三点与积分上包络、24 圈、带两端条件的标量加强、随裸耦合缩放的有界相位试验、树的正则化误差及多层常数在此列出独立推导。上游直接交流的计算与固定版本 [OPTIMAL](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/a36cbed8c0bf3cb6b920ff019b747f6845f38f57/research/spatial-ward65-2026-12-12/math_tools/handoffs/2026-12-12/spatial-ward65/OPTIMAL.md) 分列。

[Qin 的两投影分析](https://arxiv.org/abs/2201.12500)用于核对固定两块 Gibbs 核与逐步变核的区分。[Rahimi 与 Recht 的随机 Fourier 特征](https://papers.nips.cc/paper/2007/hash/013a006f03dbc5392effeb8f18fda755-Abstract.html)只用环境欧氏空间的高斯特征函数。[二维角点重加权研究](https://arxiv.org/abs/2610.09147)讨论二维全局约束，不能直接当作这里三维截面的独立抽样。[LatticeGaugeTheories](https://github.com/GennaroCalandriello/LatticeGaugeTheories)用于比对热浴与混合日程的实现口径，未移用其链或统计值。外部方法没有给未控制弦的上端。
