# 原件、外部对照与第 265 阶段

## 1　输入与证明层级

以[十月原件 3456e5e7](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM) 所指的原紧群、表示、裸参数、时钟和所选相容提取为基础。第 107 轮采用[原运行核对](../../2026-12-13/physical-roofaudit92/INPUT.md)和[原相条件](../physical-roofaudit100/BRIDGE.md)。凡用实表的结论，都以前述桥及其所列纸面输入为条件。先固定每个有限物理前缀、允许误差及有限组辅助长度与缝。对充分晚的每个外盒，取该盒下的充分细格。辅助形状在同一格距和裸参数下实现。先作各盒细化，再按同一选定历史扩盒。随后才在同一张实表上选移动窗、巨大倍数、功率和子列。不替换群，不把一张表上的最优编号借给另一张表。

- 第 85 轮[压强](../../2026-12-12/physical-thermal85/PRESSURE.md)、[有序根](../../2026-12-12/physical-thermal85/ROOTS.md)，第 86 轮[半缝](../../2026-12-13/physical-shear86/SEAM.md)、第 87 轮[整动量](../../2026-12-13/physical-shift87/INTEGER.md)与第 89 轮[联合标记](../../2026-12-13/physical-seed89/PLANES.md)给实际表的形状输入。第 103 轮[方形比较](../physical-extremal103/README.md)和[非零动量热权](../physical-flataudit103/TRIANGLE.md)使用原有限格的正性，含真实斜截面。
- 第 106 轮[等体积稿](../physical-dilate106/README.md)固定于[26ce6afb](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/26ce6afb48228441a98f7267477c9728050a3e52/research/physical-dilate106-2026-12-14)。沿用的[热流证书](../physical-thermalflow106/GEO.md)及其[前缀分解](../physical-thermalflow106/PREFIX.md)只在注明处使用。
- 第 102 轮的 Lean 接口锁定既有条件和量词。本轮没有把新的移动窗、带缝或段长证明放进该接口。第 107 轮的有理算术、有限热核和负对照是逐步复核，未替代渐近论证。
- 在 \(SU(2)\) 窄带分箱中只用同一表示的真实面权。中性八份投影先在各自的原时间核上定义。按中心共轭对称丢去全部提升号会改变普通圆读数。三色独立交换群的伴随场没有同一局部标架，见[反查](../physical-wilson107/README.md)。

## 2　外部扫描

12 月 14 日再次读取公开仓、INSPIRE 和 arXiv 候选，沿用两日缓存。本仓及两份上游的拉取请求筛查同[第 106 轮来源](../physical-dilate106/SOURCES.md)。[公开评阅索引](https://github.com/yang-mills-group/YM/commit/319ecd5274241200b27bb5b143a59133fd670ea6)、[OpenAI 公开数学仓](https://github.com/openai/math/commit/0a7d702ba75db81ba09de7600adeefcd637588c1) 和 [Anthropic 形式化仓](https://github.com/anthropics/fermats-last-theorem/commit/6e837e75355538c7f80bab5b956861e86c4eacc2) 仍按各自版本记账，未从更新摘要补充四维低温输入。

[Kaidi 与 Perlmutter](https://arxiv.org/abs/2008.02190) 的正系数和离散性结果针对模函数及共形场论。这里的格基互换只在适用的原作用切法下使用。未假定某一轴的实表按比例缩放后不变，未将模函数的结论当成此处的无隙排除定理。最小检验是在[有限正模型](../physical-mark107/check.py)上保留换向余缝、验证两种取迹和整数幂恒等式。真正热谱的实支和紧性另依上游。

## 3　第 265 阶段的读数仍未达到预算

按[原根审计表](../../2026-12-10/audit51/data.json)的四份输入和 24 根对齐，空间 \(12^3\)、时间 6、\(\beta=2.299188\)。先在每根上以两份前缀平均 \(M_2/2+\) 余项。仅这 24 个原根进入均值与整根标准误。三个压缩库的 72 个文件已在原工作区按组重新核过。此处归档的是原审计表及由它复算的量，未把压缩库复制进本卷。
\[
 \begin{array}{ll}
 \text{均值}&4.24075043316\,10^{-5}\\
 \text{整根标准误}&7.12220045535\,10^{-5}\\
 \text{单侧 95\% 工作上端}&0.000164472870085\\
 \text{逐弦预算}&(1-\sqrt{0.94636})/3457=0.00000786509639\ldots\\
 \text{上端与预算之比}&20.91174246\ldots
 \end{array}
\]
整片工作上端约 \(0.56858\)。这是旧方案的训练与工作误差诊断。没有把工作上端当成总体下端，也没有用新伴随报告替换原条件重抽律。旧卡的下一步、质疑、反查和复算四个字段已在项目目录补齐，旧数据未改。

## 4　离线复算

主稿 [check.py](check.py) 使用 Python 标准库。检验 792 份含重根及零本征值的热谱、10,240 个位置折扣、15,360 个覆盖和 59,049 个分段。用十进制定点评估第 265 阶段的工作上端。各分稿附自己的复算脚本与证据边界。发行包根目录运行 `python3 -B replay-all.py` 会逐一执行本轮入口。没有新开生产链。
