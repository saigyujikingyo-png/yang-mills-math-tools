# 依据、适用范围与独立复算

## 原模型和前轮输入

本轮仍以 [OpenAI-YM-20261028 固定提交](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464) 的原表示及 [Wilson 价与概率](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L22-L87) 为背景。对应 [PublicWilson.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L19-L90) 的每几何面一次和概率 Haar 归一。沿用[第 67 轮同日的十一份原件校验与外部扫描记录](../current-audit67/SOURCES.md)。以下新计算只用有限格约定和前轮数学证明，未使用外部模拟或新增上游 Lean 证明。

* [FOURIER (8)–(16)](../variance62/FOURIER.md) 给出 \(R,H_b\) 及扭转频率和固定图上的统一估计。文件 SHA-256 为 35dc059112dd9af8f6e8834f3df5a6e5890aa10564b04b9a328bbf7abdf394b8。
* [VOLUME (28)–(30)](../variance62/VOLUME.md) 给原规范方阵的体积因子与线性延拓。[GAUGE §2](../variance62/GAUGE.md) 区分实际常值末列与简化列。[TAYLOR (78)–(81)](../variance62/TAYLOR.md) 的旧四阶上端使用奇异值四次矩。本轮直接对相同高模矩阵平方后作 Wick 配对。VOLUME 的 SHA-256 为 2510c34c057811a5fc1f55305610143b9d1e68b47635a2aa45a2e6ee958f0a89。
* [第 67 轮 MASS (H4)](../current-audit67/MASS.md) 在单一平坦背景上求出常值协方差变分，其 SHA-256 为 7e1493fa3af20a290fc93e6e3d7d5a7742036c869a524f05b33e6eb4d9cb116d。[DET (E2)](../current-audit67/DET.md) 给标量网格的固定方向二次导数总和 \(O(m^2)\)。本轮 WARD 附录把该零频极限转成含真实小背景和非平凡扭转的有限动量上端。
* [OUTPUT (1)–(4)](../spatial-pressure68/OUTPUT.md) 的高频速度满足所需的等变性和 \(Y=Rv\) 逐点矩。按 [REMAINDER (8)](../spatial-pressure68/REMAINDER.md) 使用时，梯度作用在未加权的余项上。[WICK (6)](../spatial-pressure68/WICK.md) 还须保留外腿速度方差，不能仅凭 \(\mathfrak W_b(0)=0\) 断言已控制整个变换。

## 固定形状推导的额外输入

* [ZERO](../current-audit67/ZERO.md)、[DET](../current-audit67/DET.md) 和 [LOW](../current-audit67/LOW.md) 分别提供半单四矩阵积分可积性、非交换行列式以及商图体积的前轮估计。[REFINED](../spatial-maxwell66/REFINED.md) 和 [SHARP](../spatial-maxwell66/SHARP.md) 处理覆盖及小于 \(\beta^{1/4}\) 的高模范围。这里对固定任意长宽比重核细节，给出精确 \(\mathfrak{su}(2)\) 系数、全部中心体积和真中心化子严格损失。
* [ASPECT](../spatial-pressure68/ASPECT.md) 和 [INTERCEPT (B1)](../spatial-pressure68/INTERCEPT.md) 给真空首值识别需要的截距下端。主稿可单独用粗配分上下端证明该输入，(C7) 也可以直接给其所需的配分下端。(C7) 的证明不使用 (B1)，无循环。
* 外部对照包括 Austing 与 Wheater 的[一般群玻色矩阵积分](https://arxiv.org/abs/hep-th/0103159)和 Chinta、Jorgenson、Karlsson 的[离散环面热核与行列式](https://arxiv.org/abs/0806.2014)。前者的分层结果另有前轮自含证明，后者的四维固定长宽比形状项在 [VACUUM §1](VACUUM.md) 中以时间乘积和三维 Fourier 系数直接算出。这两条文献均未充当原 Wilson 余项或首值下端的证明。

## 独立复算

从项目根运行

    python3 -B math_tools/handoffs/2026-12-12/pressure-ghost68/check.py

脚本 SHA-256 为 4463ef955a8666d8a975c389332f54292f193f5b6e818472adf020970929716d。只用 Python 标准库，不联网、不读外部样本、不写文件。计算含义见 [ORDER §3](ORDER.md)。

| 核对项 | 本地读数 |
|---|---|
| 有理矩阵的两个四次量 | 先平方为 \(1632/343\)，奇异值四次矩为 \(19776/2401\) |
| 去常值模前后 | 五点循环去常值后的三次梯度均方为 \(216/5\)，三阶张量平方为 \(12/5\)。未去常值时梯度均方为 135 |
| 四维周期标量对照 | \(m=64\) 时两种四次量除以 \(N\) 约为 0.068460124 与 1.110370153。对数的存在由整数壳证明，未用有限读数拟合 |
| \(SU(2)\) 平坦单轴扭转 | 2295 个块的直接横向 Hessian 与顶点符号的对数差最大值小于 \(9\cdot10^{-16}\) |
| 零背景标量方向二阶导 | \(m=4,8,16,32\) 时除以 \(m^2\) 的和依次约为 −0.05352、−0.12585、−0.13717、−0.13966 |

额外的形状检查采用同一个脚本。

| 核对项 | 本地读数 |
|---|---|
| [CONSTANT (C1)](CONSTANT.md) | 第三个斜率变量解析积分，其余用 Simpson。斜率积分约 2.467401100183，标准表示 \(SU(2)\) 的 \(e^{C_G}\) 约 0.0249338925。中心和半单列的体积幂另用有理数检查。 |
| [VACUUM (C11)–(C12)](VACUUM.md) | 小格直接逐频率取对数与四种时间乘积相符。两份同体积对数行列式差在 \(m=12,24,48\) 时约 0.587272、0.573204、0.569863。由独立分段 theta 积分计算的形状差极限约 0.568763。 |
| 一短三长 (C14) | \(\Lambda_0\) 约 1.675073821509，\(c_*\) 约 1.453846688017，\(A=8\) 时两份直接热和与渐近式之差均小于 \(10^{-8}\)。 |
| [SPECTRUM (C15)–(C16)](SPECTRUM.md) | 取 \(d=2\) 与第一动量壳共 24 个指标。计数的指数积分约 1.045881976219，几何级数乘积约 1.045881976227。 |

有理运算可逐项重放。浮点例子只测试符号、列方向和尺度位置，一般群及任意大格的界由推导给出。
