# 从公开手稿提炼的可执行问题

本轮以 [12 月 12 日的提交记录](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/history.md#december-12-2026) 和[该提交的说明](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/README.md) 为准。公开手稿的校核程度各异。[readings.json](readings.json) 列出十二份新稿及一份前序手稿的 PDF 路径、Git 对象号、SHA256 和页数。本次取回逐份核过对象，新稿合计 1249 页。下面是定向阅读和本项目内的数学试验。没有取得内部推理日志，也没有逐页验完外部证明。新结论均可独立于这些手稿使用。

## 一　读哪些段落，如何安排试验

1. [Euclidean geometry in the asymptotic spectrum of tensors](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/paper.pdf) 的引言与 [Arithmetic tensor geometry](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf) §1 把一个共同标号在多个地点出现的费用视为同一对象，并区分不同误差。这里先把四个时向的标号保存在同一有限向量空间。只用三张转置表的缺失项，可以恢复第四张表多少信息，成为 [FOURIER (3)](FOURIER.md) 的精确核问题。它依赖有限辛配对，不调用关于算术张量费用的定理。
2. [Adelic comparison for tensors and Hodge filtrations](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Adelic-comparison-for-tensors-and-Hodge-filtrations-December-11-2026/paper.pdf) 的总量与局部读数比较促使我们保留各个方向的误差来源。具体做法是只把实际重叠的支撑放在同一行，按三个方向的平均解原问题与对偶问题。在 [PRICE (9)](PRICE.md) 中，求解器只提出等号集合，最后恢复到全部原整数行。误差乘上幂次以前还要在 (14) 检查第二张表的分母。
3. [The extended Riemann hypothesis for Dedekind zeta functions](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/paper.pdf) §§2.4、2.6、2.7 中，保留更精细的整数标号后需要寻找看得见新增区分的量。这里遇到的具体难点是长时矩很准，但极小的能级间距会使根的编号不稳定。改为先读累计数，再在比能窗更短的形状区间上强制它为同一整数。随后才用固定次多项式回到代数原点。[INTEGER (32)–(33)](INTEGER.md) 的证明只用热谱与插值，没有借用数域或零点断言。

## 二　计算要留下哪些可反驳的对象

* 把 \(\mathcal A\) 当作输入，程序从群法构造三元组轨道。按给定 \(C\)，检查每个候选 \(H\) 在所有活跃子集下的支撑条件，并对选定子集从独立的 Fourier 矩阵重算秩。见 [rank.py](rank.py)。别把这一步当成真实低根的出现性。
* 由 [discover.py](discover.py) 探索紧的正线性比较。保留正向量和对偶向量，不保存不可复验的求解器最优值。把小例中的规律提炼为一般命题后，反过来在不同中心的直积上检验。素数阶的常数张量对所有活跃数均给等号，合数 14 的例子推翻这一模式。
* 找到核向量后，先问它能否有真实的整数热谱。用[中心交换子和带相位标量](DETECTOR.md) 将同一个有限场扩充为四方向局域例子。[detector.py](detector.py) 的比较逐个振子电荷成立，绕数取向的错误会直接显现。
* 用 [gap.py](gap.py) 把谱窗尺度、展开次数、热矩精度及代数外推费用分开。保留精度不足的失败检查和不要求原点时的反例。大整数只支付证书计算，真实输入仍要由动力学提供。

## 三　未完成的转接

核心缺口仍是在十月固定构造的同一物理尺度和同一真空历史上建立一次足够的热迹上端。几何换轴、整数重数、正矩和算术可靠性在不同层上使用。若一张判据只接触共同形状表，应另保留代表局域场词的原两极限。若用机器找到小字典或固定阶截断，应另核对其余量对体积、格距及物理时长的依赖。仅有算法的有限格完备性不提供这个统一性。
