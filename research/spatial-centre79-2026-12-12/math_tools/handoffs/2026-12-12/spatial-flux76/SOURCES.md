# 出处、限序和独立检验

本轮沿用[第 75 轮的固定版](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/9b7253b0c76bf8c41c74b1305e17f7e6277ff674/research/spatial-jet75-2026-12-12)区分中心商和局域谱。本轮最宽范围的实际前提是[第 71 轮逐边核和粗定位](../small-flat71/README.md)，尤其 (1002)–(1018)、(1032)、(1035)，不以第 72–75 轮的高阶系数证明任何隧穿下端。

* [AXIS](AXIS.md) 中的有限维矩阵指数迹不等式见 [Golden–Thompson 的历史与证明综述](https://arxiv.org/pdf/1408.2008)。轴与横算子一般不交换。使用该式之后，只有乘积热核迹才可按相同顶点分解。
* [CENTRES](../small-shape76/CENTRES.md) 给实际紧群的余权格约定和外部讲义链接。[GEODESIC](../small-shape76/GEODESIC.md) 提供与闭室路径独立的长度核对。[根系程序](../small-shape76/roots.py) 按有限 Cartan 数据及中心商表复算。中心平凡群不向程序中虚加一个非平凡通量。
* [原刊及综述逐式对照](../small-coulomb76/LITERATURE.md) 给 [Ann. Phys. 174, 299](https://www.ilorentz.org/research/vanbaal/DECEASED/HOME/JOUR/APNY174_299.pdf#page=34) 第 7 节的参数、公式和校验值。[整数积分](../small-coulomb76/NUMBERS.md) 没有把印刷近似当区间端点。有限格的形状效应分别由 [Fourier 系数](../small-coulomb76/SHAPE.md) 和 [角表示](../small-shape76/LIMIT.md) 推导。
* 2026 年 12 月 12 日重读 [GitHub PR 1](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1#issuecomment-7559888707) 的最新讨论，仍为 133 条。未据此增加真空相、热迹或动力学假设。延续前两轮同日来源扫描。

## 检验覆盖

[主程序](check.py) 在 \(4^3,4\times5\times6,7\times4\times5\) 的三类确定种子场上检查 (2)，含严格取等和非对易场。计算中零本征值取平方根有数值放大，等号按 \(10^{-6}\) 容差检查。另检验共动振子的归一、变维角度的正定矩阵、同一表的 Schur 导数、二阶误差、中心 Fourier 号和扭转迹。用的是人工有限模型，保留了井内与井外自由度。没有将这些模型的数值外推为原作用的前因子。对 (27) 的幂次在两端点作有理仿射检查。

[共动块检验](../small-bridge76/check.py) 另用整块两端为零的行列式、方差及实际面矩阵核验。几何组和积分组的脚本分别见 [形状组](../small-shape76/README.md) 和 [积分组](../small-coulomb76/README.md)。区间数值的整数证明、浮点模型检查和手写的无穷格序列推导有不同效力。

## 建议优先质疑

1. 真能级用 Gauss 投影后的固定中心特征，原核用全部边积分。规范平均要留到核的两个真正端点。不得只在平坦连接上替代真转移。
2. 三条单轴势不能相加为势下端。[SCHUR](SCHUR.md) 先把三份权的梯度按不重边分开，再让系数的**平方**和为一。井外逆只用实部定位。直接叠加三条势会高估多轴穿越的代价。
3. [SIXTH](SIXTH.md) 的好根要同时控制三个绕圈、三个交换子和全表偏差。近对易调整后须另付到中心的平坦尾段。总时长不可与另一轴上最小作用粗配。
4. 有界格中的对数率、不同特征的能量比、固定时刻过渡律分别用到了不同层数的估计。仅由对数率不能给出 \(t\Delta=1\) 的精确格时间，更不能外推连续相的中性物理质量。
