# 第 57 轮　原 Wilson 电步内的连续预测和时间管

**已付的动力学费用。** 同一原场、两道切口、任意有界规范不变内臂源。令 \(f_j\) 是从第 \(j\) 对边界片得到的预测，\(C_j=E|f_j|^2\)。取一段 \(b\to\infty,\ ab\to0\) 的时间步，格距 \(a\)，裸耦合 \(\beta\)。本轮给出一份仍保有末端预测 \(f_b\) 的有界读数 \(F\)。其同一空间列内的各时刻角导数即使先取模再相加，也满足
\[
 E_{\rm abs}(F)=
 {1\over4\beta}E\sum_e
       \left(\sum_{i=0}^b|\nabla_{i,e}F|\right)^2
                 \le {C_0-C_b\over4b}.
\]
这是格点上的正向比较。**为得到质量隙还缺反向动力学下界。** 在本文指定的有界时间管输入上，需要以 \(a\) 为单位证明一项平均下端严格为正。等时裸面方差、局部更新看到的方差、整个 \(F\) 的方差各有不同意义。

## 推导和可推翻的目标

| 文稿 | 可复核的断言 |
|---|---|
| [BLOCK](math_tools/handoffs/2026-12-12/coherent-tube/BLOCK.md)、[TUBES](math_tools/handoffs/2026-12-12/coherent-tube/TUBES.md) | 两个端点的真预测给四分之一常数。所有列同时，删去局部作用偏大的时刻，对 \(C_0-C_b=O(ab)\) 的输入只改动 \(o(a)\) 的时间和平方。 |
| [INTERPOLATION](math_tools/handoffs/2026-12-12/coherent-tube/INTERPOLATION.md) | 在原电步内连续移动高斯观测。耗散恰是全部 Hermite 阶按阶数加权的积分。时间平均保留同一末端，给共同梯度以外的非负余量。 |
| [SIDES](math_tools/handoffs/2026-12-12/coherent-tube/SIDES.md) | 把同一损失分给两侧真实条件方差。三边项的一个标定在 \(u=1\) 从 \(12\) 升至 \(90/7\)，其他阶须用同一分配重新计费。 |
| [MASK](math_tools/handoffs/2026-12-12/coherent-tube/MASK.md) | 基本 \(SU(2)\) 的单缝选点。对非平坦局部极限，时间平均一阶响应的最大保留系数在跨缝电作用为正时至多 \(1/3\)，为零时至多 \(63/65\)。这些上界没有排掉平坦局部极限上的慢方向。 |
| [DENSITY](math_tools/handoffs/2026-12-12/coherent-tube/DENSITY.md) | 逐相低能窗强制存在许多有界时间管输入。若相应的截断平均下端为 \(\mathfrak c>0\)，则每个支撑相有 \(\Delta_\xi\ge2\mathfrak c/l\)，其中 \(l\) 是固定簇数。包含裁剪、稠密词和极限次序。 |

## 三项独立研究

* [联合散度和整段正平方](math_tools/handoffs/2026-12-12/slice-force56/README.md) 在同一真源的全部线性组合上计算时间损失。联合散度逆形式保留原场的相邻电混合导数。边界反例限制了无权梯度替换，不能把负阶梯度界直接升格。
* [空间小盒和自适应时间段](math_tools/handoffs/2026-12-12/coherent-gauss56/README.md) 对真实 \(SU(2)\) 条件更新，给出离散空间负半阶核的方差上端。该部分仍保留空间边界和部分时间层。裸格体积扩大时，核在低空间频率上有权重。
* [按外界推进的热迹和带源方差](math_tools/handoffs/2026-12-12/pressure-bridge57/README.md) 给出另一项固定物理胞判据。壳半径 \(L\) 以胞宽为单位。若真前缀条件下方差比的路径几何平均为 \(O(L^{-p})\)，\(p>3\)，则某一固定尺度已足够。见 [VARIANCE](math_tools/handoffs/2026-12-12/pressure-bridge57/VARIANCE.md)。无前缀的指数不能直接用于此处，同一簇路径须保留此前给定的胞和其真实值。
* [来源与交接](math_tools/handoffs/2026-12-12/coherent-tube/SOURCES.md) 列出十月构造、鞅及熵判据的使用前提。原盒、原周期、原裸作用和各物理极限分开处理。

## 离线复算

在发行包根目录运行

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B replay-all.py
~~~

主稿的 [check.py](math_tools/handoffs/2026-12-12/coherent-tube/check.py) 仅依赖标准库。它用 129 个有理区间核对首跳估计，以 80 组高斯 Wick 多项式从 1 到 20 阶逐系数检验连续插值，另验参数掩码和两端混合项。三份配套稿另有五个入口，部分使用 NumPy 和 SciPy。脚本不把模型等式当作原作用估计，也不核验无限体积的分析步骤。本轮没有开新统计链。
