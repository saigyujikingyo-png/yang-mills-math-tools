# 输入来源与独立核查

## 研究输入

1. [固定十月提交](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464) 的 [MatrixGroup.lean 第 107–120 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L107-L120) 与 [Wilson/Law.lean 第 22–87 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L22-L87)。概率 Haar、正边与几何面价格同 [第 73 轮来源](../small-coulomb73/SOURCES.md)。每时间步各边除原电单边积分。
2. [FRAME (1086)–(1090)](../small-shape73/FRAME.md)、[COVARIANT (C19)–(C25)](../small-coulomb72/COVARIANT.md) 给真实商 Hessian 和对易场移频。[AXIS (E35)](../small-coulomb73/AXIS.md) 与 [MOMENT (E28)](../small-coulomb73/MOMENT.md) 给真电端点矩及慢常系数动能，两文 SHA-256 分别为 2b95d4271f11877e065fb651d2a5926f36bc5ae14da9c1739e097c3a23926b4c、b053d96c0154928c24f4372d6b9e144c55d330e46b2ba63313ddd96bc5aaa8a6。
3. [第 73 轮 FINITE (20)–(23)](../spatial-anisotropy73/FINITE.md)、[BREAK (30)](../spatial-anisotropy73/BREAK.md) 定义本轮核对的两个有限项和谱用法。本轮以有限 Laurent 多项式求 \(f_Q\)，再用独立的整数周期估计对有限项整体夹逼。

## 外部数表

* P. van Baal，[The size of SU(2) lattice artifacts](https://lorentz.leidenuniv.nl/research/vanbaal/DECEASED/HOME/JOUR/PLB224_397.pdf#page=4)，Phys. Lett. B 224 (1989) 397，核对第 400–401 页表 1、式 (13)–(16)。本地期刊扫描件 SHA-256 为 6d649b13eb809fa8bc29cc7c54e0c3814cb30edafab6db998d2af3445e170b9f。
* P. van Baal，[QCD in a finite volume，式 (9)–(11)](https://arxiv.org/pdf/hep-ph/0008206#page=10) 给慢坐标、对易形状势和 \(\alpha_1,\alpha_2\) 的后期数表。另比对本地 CERN-TH.5359/89 稿第 13 页表 I，PDF 的 SHA-256 为 10e4d3e3f4985443031b03be69cd9a630d411b40c98874a6c28feee1e8fb8d53。两者均取 \(\alpha_2=7.5714590\cdot10^{-3}\)。
* M. Lüscher 和 P. Weisz，[式 (1.2)、(2.1)–(2.3)](https://arxiv.org/pdf/hep-lat/9502001#page=4) 给 Wilson 格与 \(\overline{\rm MS}\) 之间的耦合换算。另可对照 [0709.3239 式 (25)](https://arxiv.org/pdf/0709.3239#page=6) 的较低精度 \(k_1/(4\pi)\)。[MATCH](MATCH.md) 说明改用 \({\rm MS}\) 所加的常数。

以上外部数表只用于结果交叉核对。未将扫描件、外部程序或第三方数据库附入本包。

## 离线脚本

从本目录按 [README](README.md) 逐个运行。前两份脚本不读附加数据，均只用 Python 3 标准库，优化模式也执行通过判断。

| 文件 | SHA-256 |
|---|---|
| [check.py](check.py) | ef47572c188f8f0878d567c5c191f7c8c05f49c0800cae98a617a66f37afd5f0 |
| [certificate.py](certificate.py) | 6c2b98a61aa00cf39e90d0d6d605cf944ca6a71d89cb2b6f438efd4003027860 |
| [crosscheck.py](crosscheck.py) | 37771c11edd53ad22c41a35fa7232afd9fbaeaf53054835e2de2c4c4a06a9b87 |

* 第一份以整数和公共分母对每个 Laurent 单项式作比较。五份非零单项式数依次为 127、93、85、53、9，公共分母为 6、1、1、1、3。末项限制到两份横极化后才取迹。
* 第二份同时验证 23 个权重的矩恒等式、解析误差上端和取整误差。\(L=256\) 时未扣对数的 \((V^{-1}\sum f_Q,V^{-1}\sum f_K)\) 约为 \((0.3850721985506393,1.1387728207482943)\)。显示用浮点数不参与判断。
* 第三份另用 NumPy 和 [magnetic.py](../small-shape73/magnetic.py)，运行前核验该文件 SHA-256 为 55bdf35f45deb65ba4156375793a3b240284eda16152210aebde0cfe84789e87。两套独立代码分别计算 (Q1) 的两轴对比和 (Q3) 的一般三轴背景。后者对同一动量的八种符号取平均消去奇项。15 组动量含坐标轴、Brillouin 区角和小动量。用 NumPy 1.26.4，最大误差除以一加目标绝对值后分别为 \(1.17\cdot10^{-15},1.26\cdot10^{-15}\)，通过门槛均为 \(10^{-10}\)。这一步是数值交叉检验，未用作证书前提。
