# 第 54 轮分析侧补篇　按原场实现的截断电核

本稿沿用[第 54 轮的有界低窗代理](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/94234b23ef0afc8e517051a7aa1ead2fdede31cb/research/thermal-entropy-2026-12-12)。[整行动量稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/d72a5580ae3df872cf0bd5697596c55e3fa62c4c/research/row-momentum-2026-12-12)对短圆热熵上端增长幂 \(\delta<2\) 给出推论。这里另列一条允许 \(\delta<3\) 的路线。多出的物理条件见 [PREDICTION (5)](PREDICTION.md)，尚无真实弱裸耦合的共同估计。

## 研究问题

原圆切口的导数费用有时被极少数场构型主导。能否先在一个端点上决定是否支付高阶校正，再用真实路径中的有界量核查总费用？可在有限格做到。

1. [KERNEL (1)–(3)](KERNEL.md)给普通紧矩阵群 Wilson 热圆的两个半核。单端决定是否停用，并收取相应归一费。积掉 Gauss 规范投影后保留完整同侧核和所有中心扇区。每一步的原作用没有按此规则重抽。
2. [KERNEL (4)](KERNEL.md)用观察者能获取的互信息和 \(E\min(D_\lambda,1)\) 控制任意非线性预测。允许极端路径的原导数均值发散。截断只比不截断多收 \(\log2\) 的信息费。参数固定后期望按完整原律取。
3. [PREDICTION (5)–(8)](PREDICTION.md)把同一反射平方的逼近误差与该路径费用并列。若能同时付清，在 \(t_0\le t\le R/4\) 得到 \(L(t)\ge c_gR^3 t e^{-gt}\)。因此在 \(t_R\sim C\log R\) 时，同一提取的短圆热熵增长幂 \(\delta<3\) 给所有被覆盖支撑相 \(\Delta_\xi\ge(3-\delta)/C\)。[两片和四片热熵上端读法](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/f006d4cbb377687b24a34f70720548eb6d775ec7/research/entropy-forces-2026-12-12)仍需单独的原场控制。
4. [BORDER](BORDER.md)给一个非平凡时间差，其导数均值发散但截断费一致可付。相反，原 \(SU(2)\) 裸长环的截断费依然饱和。另直接检查第 54 轮轴反射对照的负斜向与 Nyquist 频带，说明为什么无法从一般轴反射正性推出整行动量估计。

## 核验与复算

从包根运行以下命令。程序要求 Python 3.10 或更高版本及 NumPy。第一项完全离线。第二项可读本地原档，也可按聚合 SHA-256 从[固定公开版](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/2b672016df9d3f885dc0aa5091b8de0029455426/research/two-cut-gap-2026-12-12/scalar/mixed_paired_cover_probe_data)读入内存。

~~~sh
sha256sum -c SHA256SUMS
cd math_tools/handoffs/2026-12-12/stopped-tilt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -I -B check.py
python3 -I -B fields.py --published
~~~

有本地原档时，末行替换为 `python3 -I -B fields.py --fields /path/to/mixed_paired_cover_probe_data`。

| 项目 | 内容与范围 |
|---|---|
| [check.py](check.py) 和 [RESULTS](RESULTS.txt) | 1936 个有理选择核对、4 个阈值恒等式、5 个精确 Hamming 求和、15 个有理 Nyquist 恒等式。另在二元群和非交换四元数群上作 162 项带 Gauss 投影、磁权和两支架的浮点热圆比较，以及 216 项观测通道检验 |
| [fields.py](fields.py) 和 [FIELDS](FIELDS.txt) | 旧普通 \(SU(2)\) 原格 \(12^3\times6,\ \beta=2.299188\)，8 条链各 2 份。216 个不共边的双面词，6 个时间起点，8 个参数，合计 165888 项。逐对使用真实时间链接对齐并保留所有导数交叉。原始场不随本包重复分发 |
| [card.json](card.json) | 条件、反驳、费用和下一步，供独立工具库登记 |

命令行输出中 \(\lambda\) 的八档按顺序为 \(1/128,1/32,1/16,1/8,1/4,.35,.4,.5\)，输出表首列为三位小数。括号内为链间一标准误。实际响应与成本未取共同置信上端，无新增生产链。有限对照和原场脚本不替代解析证明，证明也未整体形式化。

## 使用限制

不得根据同一后验观测重配支架、缩短真实步数或漏掉补弧。允许后验系数逐项选择，原因是先对每个固定系数应用同一上端，再对观测积分。若先在某子事件内筛去费用高的路径，则 (3) 中原圆的归一不再适用。跨群、跨相与跨物理时距只能使用逐个已校准的上端。

数理参考包括[两端预测试态](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/af18cdde175647541ebc8c4ebacf5e808d2e5ec9/research/entropy-innovation-2026-12-12)、[常系数电核与长路径费用](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/ed01b0baa4f0f59ee65014c831713ccef650ee56/research/temporal-tilt-2026-12-12)及寄存器熵论证所需的[强次可加性](https://doi.org/10.1063/1.1666274)。文献没有提供本稿所缺的 (5) 或四维热熵上端。
