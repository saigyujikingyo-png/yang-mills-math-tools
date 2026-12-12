# 第 73 轮　立方分裂与原环读数

在 [第 72 轮](../small-numeric72/README.md) 的单位叉积 \(SU(2)\) 算子
\(h=-\Delta/2+Q,\ Q=\frac12\sum_{i<j}|y_i\times y_j|^2\) 上，首个色单态激发为自旋二。将其限制到立方群，取对角无迹的 \(E^+\) 与非对角的 \(T_2^+\) 两个不可约分量。下表用 \(\mathcal A\) 表示 [VIRIAL (V1)](VIRIAL.md) 的 \(1/6\) 组合，用 \(\Delta U\) 表示 \(\sum_i|y_i|^4\) 在 \(E^+\) 上的期望减去在 \(T_2^+\) 上的期望。

| 量 | 严格下端 | 严格上端 |
|---|---:|---:|
| \(\mathcal A_0\) | −1.79621702 | −1.79621689 |
| \(\mathcal A_E\) | −3.834263 | −3.834248 |
| \(\mathcal A_T\) | −2.733931 | −2.733916 |
| \(\mathcal A_E-\mathcal A_T\) | −1.100337 | −1.100327 |
| \(\Delta U\) | 5.621068 | 5.621120 |

## 接用范围

* [VIRIAL (V1)–(V9)](VIRIAL.md) 给出三次向量场的精确恒等式、试探波到真波的投影误差和三阶系数。仅需符号时 (V7) 不用辅助波。
* [ALGEBRA (A1)–(A9)](ALGEBRA.md) 给出一阶导数平方与二阶算子旋转压缩两种独立整数算法。两个方向取自同一个等变主波、使用相同范数。
* [FOURTH (F1)–(F5)](FOURTH.md) 计算四次列矩差，(F5) 无需辅助波。其余四阶项和外部系数另计。
* [LARGE (L1)–(L8)](LARGE.md) 在基本 \(SU(2)\) 原 Wilson 立方盒、\(L=\beta^{o(1)}\) 上给出两种不可约型的整轴交换子读数。由 [本轮三阶分离](../spatial-anisotropy73/SPLIT.md)，五维簇的其余三阶项是共同标量，故 \(E^+\) 在先、\(T_2^+\) 在后，二者相对真空的负对数差 \(\delta_T-\delta_E\) 首项为 \(\kappa^3(\mathcal A_T-\mathcal A_E)\)。全时间归一相关的对数比保留真实转移指数后误差一致趋零。

**反向核对。** 各自的 \(\mathcal A\) 不含三阶共同项。换回 \(x_i=2^{-1/3}y_i\) 的四次矩还需乘 \(2^{-4/3}\)。三阶 (V1) 已分别处理角动量和六次齐次项的坐标缩放。单根未作符号平均的群交换子在坐标翻转后会出现额外共轭，直接将其虚部点积当作精确 \(T_2^+\) 源可被原群反例否定。环的支撑跨完整周期，时间比式也没有给无限体积的正隙。

## 冷复算

从项目根运行

~~~sh
python3 -B math_tools/handoffs/2026-12-12/small-numeric73/check.py
~~~

只用 Python 3 标准库。程序读 [上一轮试探波](../small-numeric72/vectors.txt) 和 [上一轮矩引擎](../small-numeric72/trials.py)，另读本目录四份辅助整数文件。该轮以已经证明的第 72 轮谱屏障为输入，需要从头复核时先运行 [第 72 轮脚本](../small-numeric72/check.py)。均不写文件。当前机器本轮检查约 9 秒，末行应为 `small-numeric73 checks passed`。

主程序 [check.py](check.py) 核对 48 个有符号置换和未平均的反例。[cartesian.py](cartesian.py) 核对原始九坐标、非本征 virial、两方向高斯矩和归一。[sphere.py](sphere.py)、[moments.py](moments.py) 生成一阶平方的球面积分，[signed.py](signed.py)、[isotropic.py](isotropic.py) 给二阶算子，[quartic.py](quartic.py) 给四次矩。[dual.py](dual.py) 验收辅助方程的实际残差。

在本目录可逐一重作提议并作字节比较

~~~sh
python3 -B dual.py 44 signed | cmp - dual.txt
python3 -B dual.py 44 isotropic | cmp - isotropic.txt
python3 -B dual.py 32 ground | cmp - ground.txt
python3 -B dual.py 40 quartic | cmp - quartic.txt
~~~

提议使用定点数消元，搜索精度不作为证明条件。最后一项按 \(49T\) 保存，生成器向标准错误流打印的辅助误差、配对和范数也都扩大了 49 倍。
