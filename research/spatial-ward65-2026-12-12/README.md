# 第 65 轮　原 Wilson 热迹、同片预测与条件重抽

本轮的格点结论与第 265 阶段的判据分开。固定普通周期，使用原 Wilson 作用，空间树定规不固定中心扇区。

## 已证明的格点区间

基本 \(SU(2)\) 各向同性作用，每个正向面权为 \(\exp(\beta\operatorname{ReTr}U_p/2)\)。令 \(a\Delta_L\) 是空间 \(L^3\) 上真转移第二与第一本征值比的负对数。只有一个正本征值时取 \(+\infty\)。

| \(\beta\) | 普通 \(4^3\) 上 \(Z(4)/Z(2)^2\) 严格下界 | 同裸参数下的格点间隙 |
|---:|---:|---|
| \(0\le\beta\le .773\) | .94455748 | 所有 \(L\ge4\) 有 \(a\Delta_L>.0385\) |
| \(0\le\beta\le .770\) | .95075411 | 所有 \(L\ge64\) 有 \(a\Delta_L>.14\) |

[证明与计算表](math_tools/handoffs/2026-12-12/variance65/README.md)先用对称投影消去原电图的立即返回。对有重复访问的闭路，用删点和删边得到的整数矩付费。最后对共用原边的面用四元数梯度控制整个条件均值。先验由原作用给出，数值来自有理比较。

## 第 265 阶段的实际范围

普通 \(12^3\times6\) 圆的[一个充分条件](math_tools/handoffs/2026-12-12/spatial-record64/PREFIX.md)是两对径片的全 3457 根弦累计前缀损失不超过 .03243。走互信息路线，累计 KL 上端 .0329 足够。下表每一行固定同一组弦和真实平稳母律。改变的是内层更新和由它可认证的代价。所有数字均为确定性界，不含样本标准误。

| \(\beta\) | 固定交替更新的平均次数至多 | 前 24 根的该类费用下界 | 联合重抽前 24 根的可行上界 |
|---:|---:|---:|---:|
| 2.299188 | 9 | .03390 | .0001281 |
| 2.510363 | 10 | .04447 | .0004148 |

[OPTIMAL (43)–(52)](math_tools/handoffs/2026-12-12/spatial-ward65/OPTIMAL.md) 给出六面衰减、在同一条件分母上优化、两种树的检验与有理程序。对任意事前指定的树和读序，三次模二绕向升秩位置平均至多 5 轮和 6 轮时，该类费用分别已超过 .04037 和 .03451。下界只约束指定 (21) 的估计方法。即使允许对未报环境作完全重抽，先后更新仍可能比联合改变当前弦与未报路径更昂贵。

**余下 3433 根弦的总费用仍未控制。** 新前缀与旧 24 个观测位置不能拼接。第一档按 .0329 剩 .0327719，第二档剩 .0324852。[SIX](math_tools/handoffs/2026-12-12/spatial-ward65/SIX.md) 和 [EIGHTEEN](math_tools/handoffs/2026-12-12/spatial-ward65/EIGHTEEN.md) 还给出不用三点衰减的独立二次矩核查。

## 适用于一般紧群的结果

* [局域规范恒等式](math_tools/handoffs/2026-12-12/spatial-ward65/GROUP.md)与[同片一位](math_tools/handoffs/2026-12-12/spatial-ward65/BIT.md)适用于固定忠实酉表示的非平凡紧连通矩阵群。每种预定树和弦序都有至少 \(L^3+1\) 步，在给定旧弦后从同片未来弦中能提取一位，使保留这位的该类估计受到正成本约束。[第一弦](math_tools/handoffs/2026-12-12/spatial-ward65/FIRST.md)给出单个面三边预测及基本 \(SU(2)\) 常数。
* [长圈](math_tools/handoffs/2026-12-12/spatial-ward65/LONG.md)给出有许多独用边时的峰值、熵和分箱下界。[活动量](math_tools/handoffs/2026-12-12/spatial-ward65/ACTIVITY.md)分析改动这类输入的实际步数。[固定交替定理](math_tools/handoffs/2026-12-12/spatial-ward65/PERIOD.md)在 \(\beta\to\infty,\ \log\beta=o(\log L)\) 时，构造 \(L^{3-o(1)}\) 个位置，证明该类更新要有有界总费用，平均循环数的最小首项恰为 \(9\beta\log L/\lambda_G\)。\(\lambda_G\) 用归一实迹度量的 Haar 谱隙。基本 \(SU(2)\) 的首项为 \(3\beta\log L\)。
* [给定总乘积的抽样](math_tools/handoffs/2026-12-12/spatial-ward65/TWIST.md)只需两份路径的相对权重，保留真实条件律。若给定其余原场后允许共同改变整组独用边，同一批位置的一轮总费用趋零。两项均未支付全片的其余弦。
* [可数报告与真桥](math_tools/handoffs/2026-12-12/bulk-five65/README.md)给出按报告重生切片的方法、短时熵下端与真实回拉的整图重抽上端。[规范轨道与电缝](math_tools/handoffs/2026-12-12/innovations65/README.md)处理原紧群的任意多面指数矩、弱精度观测的两侧量级与逐相检验。

## 尚需支付的物理量

[同参扩盒判据](math_tools/handoffs/2026-12-12/spatial-record64/UNIFORM.md)需要随裸耦合增长的起点。比如起点 \(L_0\ge10^6\) 为偶数，同一原参数普通圆的 \(Z(L_0)/Z(L_0/2)^2\ge.93672\) 可把 \(aL_0\Delta_L>.00130\) 保到所有 \(L\ge L_0\)。若指定构造在所需限序有这样的起点且 \(aL_0\le B\) 一致，则[逐相接口](math_tools/handoffs/2026-12-12/relative-pressure61/INPUT.md)给共同物理下界 \(.00130/B\)。目前缺少无界裸参数上的起点或同等强度的真实动力学上端。有限裸参数与可重抽性各自都不推出克雷问题的质量隙。

## 离线复核

解压后在根目录执行。需要 Python 3.10 或以上、NumPy、SciPy，启用断言。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B replay-all.py
~~~

单独重跑本目录可用

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/spatial-ward65/check.py
~~~

[审计与反例](math_tools/handoffs/2026-12-12/spatial-ward65/AUDIT.md)列出上一轮球表低阶勘误及更换次核后的 Gaussian 反例。[来源](math_tools/handoffs/2026-12-12/spatial-ward65/SOURCES.md)注明同行交接与原样本。没有新开生产链。
