# 原模型、前轮依赖和离线复算

按 [OpenAI-YM-20261028 固定提交](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464) 及 [Wilson 价与概率](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L22-L87) 的实内积、正边概率 Haar 与每几何面一次的约定。来源核对沿用 [第 67 轮清单](../current-audit67/SOURCES.md) 和 [第 68 轮依据](../pressure-ghost68/SOURCES.md)。本轮是自含的有限阶算子与 Gaussian 收缩计算，未重新编译或扩充上游 Lean 证明。

* [FOURIER](../variance62/FOURIER.md) 给固定图的真实高模、精度和核估计。[VOLUME (29)](../variance62/VOLUME.md) 给简化列的相对对数体积。更一般的 [ASPECT (A2)–(A4)](../spatial-pressure68/ASPECT.md) 只用其固定形状的几何比较。
* [第 68 轮 SQUARE](../pressure-ghost68/SQUARE.md) 的 \(L_1(Z)^2\) Hilbert–Schmidt 矩用于控制非正规矩阵的循环迹，文件 SHA-256 为 8e191940af0f8df632f6e0c37625e70c422dca0b55bef04e079bf80c055e451e。[GHOST](../pressure-ghost68/GHOST.md) 的第一阶粗余项现由本轮 (G12) 细化。
* [OUTPUT (1)–(4)](../spatial-pressure68/OUTPUT.md) 给试速度、输出方差和六次算子矩，文件 SHA-256 为 a627e1305ab8bdab9418bf7658ee5a2fcae8942a96a3af9451ddc24996bc4da1。[ORDER](../spatial-third69/ORDER.md) 的共轭组排序保留原上端。对同一试分布，本轮 [DENSITY](DENSITY.md) 以所需三个局部矩直接求和，不需要另用 [LOCAL](../spatial-third69/LOCAL.md) 的一般有限模板定理。
* 本轮未借用外部模拟、新的经验参数或未核对的行列式渐近。所用矩阵 Gaussian 界由分部积分推导，混合二次与四次矩由配对计算，等频附近的估计直接按角变量和实卷积验证。

## 标准库复算

从项目根运行

    python3 -B math_tools/handoffs/2026-12-12/pressure-ghost69/check.py

脚本 SHA-256 为 811fe2ec4aa12803cbb7dc7ecf39d828d6d5784affd4adc9ef540626d6afa2a6。程序不联网、不读样本、不写文件。所有核对使用显式异常，不依赖 Python 断言开关。

| 项目 | 核对内容 |
|---|---|
| (G1) | 对 \((e^x-1)/x\) 以有理级数求倒数和对数，四次系数分别为 \(-1/720\)、\(-1/2880\)。 |
| (G6)、(G12) | \(2^4\) 周期格上逐边使用标准 \(SU(2)\) 的伴随叉积、精确指数微分和 \((\sin r/r)^2\) 的 Haar 密度。随机种子固定，取两个确定无散度边场查验 \(y=tZ+t^2Y\) 的多项式代数。原对数减四次展开的奇、偶部分在末次步长减半时分别缩小约 32.13 与 64.15 倍。该处仅检验代数，不把小格当极限样本。 |
| (G3) | 一个带扭转的带荷输入与中性颜色相乘，检查横向投影的分子。\(m=4,8,16\) 的固定小输入列平方和分别约 0.01579、0.02166、0.02816。去掉横向约束改为约 0.703、2.931、11.859。 |
| (G10) | 五点一维反周期标量输入配周期输出，三点正交求积给两个四阶矩 0.88844582472、0.23628602055，均与含两份交叉配对的频率求和一致。此处为检验相位与重数的有限模型。 |
| (G14) | 四维等长普通网格以三份弦距平方做直方图卷积，核对总组数 \(m^8\)。\(m=4,6,8\) 时最高两项之差小于 \(1/(8m)\) 的归一加权和乘 \(m\) 后约 0.00345、0.00339、0.00286。分量平方按 \(10^{-12}\) 舍入，只用于有限格复算。 |

有限读数检查符号、幂次及实复表示重数，不替代任意格大小上的解析界。
