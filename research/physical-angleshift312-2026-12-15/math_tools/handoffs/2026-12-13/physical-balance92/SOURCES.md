# 依赖、公开资料与复核范围

## 原形状与本轮新增步骤

* 固定 [OpenAI-YM-20261028](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)。
  目标存在性输入按 [HeadlineSpec](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/HeadlineSpec.lean#L142-L157) 理解。
  本轮采用同一真实运行、同一热时和同一提取。未重编完整上游工程。
* [上游逐项来源](../physical-entropy91/SOURCES.md) 列出第 84 轮实矩形、85 轮时间核和相传递、
  86 至 88 轮缝的标号及 89 轮显式充分条件。本轮提高的是条件中 \(K\) 允许的增长幂。
  [实表输入](../physical-roofaudit92/INPUT.md) 与 [原相转移](../physical-roofaudit92/PHASE.md) 需同读。
  第一层格距极限与第二层体积提取的顺序不交换。用一次有限几何时，该几何包含在同一张相容表内。
* [分析侧 8a84b03c](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/8a84b03cbdc1f67f648201378f8cbafd5e94d1ec/research/bridge-spectrum-analysis-2026-12-13)
  的 [BRIDGE](../bridge-spectrum-analysis/BRIDGE.md)、
  [TANGENT](../bridge-spectrum-analysis/TANGENT.md) 和 [ENVELOPE](../bridge-spectrum-analysis/ENVELOPE.md)
  是末层报告与条件余量的来源。前次[同层历史核查](../physical-superlinear90/POSTERIOR.md)仍适用。
  本次保留最后一份噪声前的真条件密度，另从两只普通圆起步给不需先算报告的办法。
* 对第 265 阶段的空间亲和度，沿用 [第 51 轮逐项审计](../../2026-12-10/audit51/README.md)。
  读取少数弦的单步误差不等于全表的条件信息上端。25 个短迹的结果计的是
  给定局部报告后被舍弃的预测量，仍需对已保留报告另作检验。
* 第 89 轮收集的[公开数学手稿](../physical-elimination89/readings.json)、
  [前轮方法归属](../physical-entropy91/SOURCES.md)和[项目 PR](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1)
  继续提供算术搜索与交叉核验的参照。此次复查未见改变当前假设的新增 PR。
  所有证明只依赖列明的公开资料、上游条件及文内推导。

## 方法背景

1. [Dürre、Tyler、Vogel 的空间符号协方差](https://arxiv.org/abs/1512.02863) 研究
   随机向量除以自身长度后的本征值关系。[高斯调整投影测度](https://arxiv.org/abs/0805.3102)
   讨论另一种热态取样。本轮 [EVEN](EVEN.md) 的两次高斯均按原高斯概率取，
   分母由两次实际读数相加，不作长度加权。[VARIANCE](VARIANCE.md) 自证相对方差界。
2. [Schatten 幂估计的高斯压缩](https://arxiv.org/abs/2410.16455) 与
   [有限系统中的随机态估计](https://arxiv.org/abs/2002.00411) 是方差核查的背景。
   [PHASES](PHASES.md) 逐项保留有符号相位，[RINGS](RINGS.md) 统计共用原场的实际相交组，
   均未把独立同分布简化扩大到一条重复使用的闭路。
3. [Aldous 与 Fill 的诱导链](https://www.stat.berkeley.edu/~aldous/RWG/Book_Ralph/Ch4.S6.html)
   给出只记录回到指定集合时状态的框架。[RETURN](RETURN.md) 直接对两种符号分块求和，
   即使更新有不访问正号的其他分量仍可用下端。[DURATION](DURATION.md) 的波动式另用可逆与 Poisson 方程可解。
4. [二维热谱的模变换](https://arxiv.org/abs/1405.5137) 仅作比较。
   [ROOF](../physical-spectral92/ROOF.md) 保留三根实际空间边和普通中心扇区，
   不采用二维共形理论的动力学输入。一般紧群和局部曲率的文献另列在[分册](../physical-nonabelian92/SOURCES.md)。

## 复算边界

从解出的发行目录运行以下命令，可依次执行本轮各册的检查。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B replay-all.py
~~~

主目录的 [check.py](check.py) 使用 Python 与 NumPy，在子进程逐份重算九表，并交叉核对分母、尾界和严格改进。
[可选搜索](matrix_search.py) 另需 SciPy，不参与冻结证书判定。检查需保留 Python 断言。
审计用的上游文件散列标明固定输入，未把上游 Lean 工程整体复制到发行包。
取样有限群用于验证规范轨道、计算比例和反例。本轮没有新开四维生产链。
三角形映射、整函数的根、多维极限传递和一般群的局部可逆性未整体形式化。
