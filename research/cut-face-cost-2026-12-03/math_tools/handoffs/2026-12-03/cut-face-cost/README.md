# 原 Wilson 切口的零标签、整层微调与同源配对

2026 年 12 月 3 日 · 工具卡 cut-face-cost · [公开复算包](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/cut-face-cost-2026-12-03)

**优先复核的结果。** 两颗相邻星，删外围十面与删全部十一面，在原有限格上给出完全相同的联合零标签事件和重新归一化的带源读数。只剩一条边时，Gauss 条件迫使这条边也是平凡表示。原文提醒十面不能直接沿用 35 是必要的，合并后 Gram 行列式为 10。共同主子式和 Haar 积分给出可以传递首项常数的额外证明。

| 项目 | 可用结果 | 仍需的输入 |
|---|---|---|
| [FLUX 审核与游走提速](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/cut-face-cost-2026-12-03/research/cut-face-cost-2026-12-03/math_tools/handoffs/2026-12-03/cut-face-cost/FLUX-AUDIT.md) | 2048 种删法的自由方向数及原 192 步端点复出。两星共同系数收至 [23087.45310080185437, 23087.45310116881348] | 有限格等价无须取极限。解释为 β 的渐近系数沿用原局部极限和一致可积性 |
| [有限热圆正部和零投影](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/cut-face-cost-2026-12-03/research/cut-face-cost-2026-12-03/math_tools/handoffs/2026-12-03/cut-face-cost/THERMAL.md) | 裸 M 的未重标 12/14 阶配对比在 V≥64 时分别 ≥.289957650827/.358988447357。完全删星、重新归一化的同档 64³/96³ 下端 ≥.001328760639/.000859925099 | 只对裸磁剪切一步，不能移到传播剪切或质量间隙 |
| [整层微小减弱](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/cut-face-cost-2026-12-03/research/cut-face-cost-2026-12-03/math_tools/handoffs/2026-12-03/cut-face-cost/DENSE.md) | 在原固定张数稳定性的假设下，一层任意位置的正耦合 \(b_e\le\beta\)，若 \(\sum_e(\beta/b_e-1)\) 有界，归一化配对差仍趋零 | 固定光滑分离词、同一物理时间、空切口和原先的极限顺序。这里不能带零耦合 |
| [同一差分源的上下界](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/cut-face-cost-2026-12-03/research/cut-face-cost-2026-12-03/math_tools/handoffs/2026-12-03/cut-face-cost/SOURCE-PAIR.md) | 正 Markov 真空中 \(J_\tau\) 由真实配对平方和倍距配对夹住，免受无关慢模改变理想指数。有限圆另有同作用双支上端 | 仍缺真实有限更新、归一成本、无界物理时间的统一估计 |

## 口径、原档及负对照

独立匿名核对 [star-deletion](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d14ffbd32fed3f8ed51866ab69dd1009e35f17cc/research/propagated-inner-arms-2026-12-03/math_tools/handoffs/2026-12-03/star-deletion/README.md) 的 27 个内容文件与 ZIP，和 [cut-stability](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/8a0a208b19ef48754008542d0ce62c2811d1e1e5/research/propagated-inner-arms-2026-12-03/math_tools/handoffs/2026-12-03/cut-stability/README.md) 的 24 个内容文件与 ZIP。原两包散列分别为 711ab0edfe5781165de72a95f547985a5fd5b76ca47db3d96b592ac98aa00b4a、88d27ced4bf22bd81bbc5711c68f37c47726b1e40af1a8deb5d45e28c3235ff3。上游各自的复核命令已在分开的干净目录运行，包括 11 与 12 条 Lean 标量。本轮没有独立证明主控全套压力和十月构造，也没有把这些输入当成无条件连续定理。

有限热圆的统计重读以 [5ead37c3](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/5ead37c354f12075db11eb07569b8319a85907d4/research/propagated-inner-arms-2026-12-03/math_tools/handoffs/2026-12-03/cut-balance/README.md) 的 6144 帧为准，均为 β=2.299188，时间周期 288，每盒 32 条外链各 96 帧。只使用 8e742267 确认流的派生档。以已有二进制数的精确分数先作逐链求和，误差以整条链为单位，最后取均值之比。

| 盒 | \(A_0/W_1\) | 原 M 的六边零标签概率 | 恒等词的六边零标签概率 | \(W'_1/W_1\) |
|---|---:|---:|---:|---:|
| 4³ | .0051662051 | .1899131988 | .1996003903 | .9514670717 |
| 6³ | .0056079337 | .2061514401 | .2099049367 | .9821181118 |

上游 6³ 删星读数的整链标准误若末尾一次舍入为 .0001354595855，先舍入线性化分子再除均值为 .0001354595856。两种次序均复出，不影响原报告展示精度。所有旧读数仅作回溯，不计入解析下端。详见 [frames.json](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/cut-face-cost-2026-12-03/research/cut-face-cost-2026-12-03/math_tools/handoffs/2026-12-03/cut-face-cost/frames.json)。不能把两个谱扇区的概率当成独立事件或将重新归一化的比值与未重标次数比相加。

另据独立的 midpoint-remainder 评审重查 [ca0e74b8](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/ca0e74b8c46df4ea2592eeae2c5af698618ce014/research/midpoint-remainder-2026-12-03/math_tools/handoffs/2026-12-03/midpoint-remainder/README.md) 的六报告与 32 条 Lean 标量。评审的三态模型暴露出完整条件化可能引入源本身看不见的慢模。使用谱分解重新计算并增加两端差分、条件归一和非法分支分母对照。评审资料仅作方法来源，公开包提供本轮独立实现。没有新增原作用生产链。

## 复算与后续

从 ZIP 包根运行。依赖 Python 3 和 NumPy。Lean 4.36 的 Std 可选。无需联网，无需安装其他数学库。各项以相对路径读取包中固定输入，不修改工作文件。

~~~sh
sha256sum --quiet -c SHA256SUMS
p=math_tools/handoffs/2026-12-03/cut-face-cost
OPENBLAS_NUM_THREADS=1 python3 -B "$p/check.py" --lean
python3 -B "$p/walk.py"
~~~

[入口](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/cut-face-cost-2026-12-03/research/cut-face-cost-2026-12-03/math_tools/handoffs/2026-12-03/cut-face-cost/check.py)逐字节核对六份报告、十项输入、原热圆十二个端点。52 条 Lean 只覆盖标量恒等式和有理比较。整数游走上端用多项式误差、正主元和有理外包，非数值外推。近似展示的外场标准误单列。

**下一步。** 在同一作用上冻结 D 的两支和共同起点分母，先测原乘积、完整平方和有限更新误差。无论用固定张数删面还是整层微调，先取每一个固定物理时距的极限，保留同一校准、差分源与双端符号。空切口稳定性只允许换一种积分法，未给 \(-C'(t)-mC(t)\) 的统一正号。

12 月 3 日按项目缓存核对 11 组公开来源，含 arXiv、INSPIRE、GitHub、OpenAI 数学手稿 3344da59、Anthropic formal-math 487d5598 和 DeepMind Superhuman 9b620a92。直接对照 [Bessel 方程](https://dlmf.nist.gov/10.25)、[Chebyshev 恒等式](https://dlmf.nist.gov/18.5)和[图上的 Gauss 不变性](https://arxiv.org/abs/gr-qc/9411007)。外部索引没有提供本卡需要的 Wilson 长距动力学前提。
