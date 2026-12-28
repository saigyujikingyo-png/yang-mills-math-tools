# 提升周期、热低群与绕圈能量

本目录对连通紧单规范群工作。沿指定历史先细化、再扩盒，同时保留普通和扭曲作用。所有谱都在原作用的等变提升上核算。扭曲积分、辅助谱、物理真空谱各有用途。没有假定扭曲扇区中的全部谱都能由普通局域观测激发。**以下物理短迹条件尚未证得。**

## 从普通圆可以检验什么

| 数据 | 结论与条件 |
|---|---|
| 同一原短圆的对径片、背景和提升标签 | [ENDPOINTS (50)–(55)](ENDPOINTS.md) 在正确加权和闭合下，联合密度逐点开根的奇异值平方给出无相位辅助表的完整热概率谱。\(m=T/s=12\) 时，若按式中真实律核算的完整前缀费用至多 \(1/3\)，则可接 [COOLING (77)](COOLING.md) 给 \(T\Delta_\xi>3.116\)。压缩掉未付的前缀无效。 |
| 原普通全迹，中心二阶元无二阶提升 | [MAGNET](MAGNET.md)、[PHASE](PHASE.md)、[CUBE](CUBE.md)、[EIGHT](EIGHT.md) 给真实磁平移重数和普通全迹纯度的有限上端。\(m\ge9\) 时上端小于 \(0.17532\)，\(m\ge128\) 时小于 \(1/8+2.19\cdot10^{-8}\)。例如 \(SO(6)\) 适用，\(SU(2)\) 不具备这个提升障碍。 |
| \(m\to\infty\) 时有界的短热迹 | [COVER](COVER.md) 与 [ISOTROPIC (33)](ISOTROPIC.md) 使全部正的重标热权都有非负整数的 Lagrange 子群分解。[LIMIT](LIMIT.md) 给出八重的独立证明。单连通覆盖的中心 \(C\) 为循环群、核为 \(A\) 时，普通重数都被 \(\gcd(|A|,|C/A|)^3\) 整除。 |
| \(C=\mathbb Z/4,\ |A|=2\) | [SELECT](SELECT.md)、[QUANTIZED (43)](QUANTIZED.md) 在同一第二层表上 \(m\ge5120\)，普通热迹至多 \(17/2\) 或普通纯度至少 \(2/17\)，即给 \(T\Delta_\xi>3.8\)。该门槛只选辅助谱，无需把高普通纯度误加给另一扇区。 |

## 有界秩条件的后果

采用 [PLATEAU (66)](../physical-scale88/PLATEAU.md)，\(C\) 为循环群或 Klein 四元群。[FROZEN (46)](FROZEN.md) 把分解固定在一张实形状表上。每个空间方向带有穿过垂直二面的磁周期和该方向的电角色。如果有一对不属于任何活跃的 Lagrange 子群，则 [TRANSVERSE](TRANSVERSE.md)、[THIN](THIN.md) 和 [TENSION (65)](TENSION.md) 给出相应能量至少为该方向周长的正倍数。方法是保留两个正方向的完整热迹，余下两轴用有号的有限低根递推和统一正尾隙。[RATE (79)](RATE.md) 给出最坏横向宽度的面积指数 \(\Sigma_a\) 和同阶的抽象例子。并行的 [WIDE](../physical-twist88/WIDE.md) 与 [SHARP](../physical-twist88/SHARP.md) 将能量下界扩至任意横向宽度。

只剩一个活跃子群时，[MULTIPLETS (72)–(76)](MULTIPLETS.md) 在固定能窗内逐号比较允许的各块，误差 \(O((\log R)/R^2)\)，不要求根互异。在原普通低态都没有给定中心电荷的条件下，另有[有限厚矩形的两次取迹](../physical-loop88/README.md)。没有证明实际历史的低根属于哪种分配。

## 独立核算

运行本目录的 [check.py](check.py)，只用 Python 标准库。它逐一运行 [constants.py](constants.py)、[orbit.py](orbit.py)、[cooling.py](cooling.py)、[endpoint.py](endpoint.py) 和 [tension.py](tension.py)，检查有限阈值、群轨道与分母、冷却步、端片谱及长度外推。面积振子的浮点例只检验算式。物理输入的来源和本轮判断边界见[总说明](../physical-scale88/SOURCES.md)。
