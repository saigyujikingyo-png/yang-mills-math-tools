# 第 56 轮　时间列导数的离散半阶负范数

这里回答[多层原切口](../coherent-tube/BLOCK.md)的一个局部问题。能否只用同列共同转动，或先在一列内把各层导数取绝对值相加，再控制方差？

**高斯模型可以。** 对时间圆、无限时间或固定端片的高斯链，联合读数 \(F\) 若接近两个端片的读数，就能用共同导数控制。加性、线性和固定 Hermite 阶都不是前提。空间标量格 Laplace 为 \(A\)，时间跨度为 \(b\)，无空间零模时的核在通常的周期比例、无限时间或固定端片几何下至多 \(C\beta^{-1}A^{-1/2}\)。最精确的常数与边界条件见 [GEOMETRY](GEOMETRY.md)。该文最后给出有界三色高斯长波，说明直接删去半阶权后不能从这些几何假设推出体积一致的正隙。

**真实 Wilson 律能控制相应更新的条件方差。** 基本 \(SU(2)\) 的尺度 \(\beta/\log(1/a)\to11/(3\pi^2)\)。令 \(F=b^{-1}\sum_{j=0}^{b-1}h_j(w_j)\) 为真实相邻片对的高斯平滑读数，\(w_j=X_j+Y_j\)。令
\[
 g_e=\sum_{i=0}^{b}|\nabla_{i,e}F|,\qquad
 D=\frac1{b\beta}E\sum_{j,e}|\partial_e h_j|^2
       \le\frac1b\sum_j D_j\le\frac{C_0-C_b}{4b}.
\]
最后两步沿用 [BLOCK](../coherent-tube/BLOCK.md) 的假设。对 \(b=\lceil\beta\rceil\)，取 \(r=\lfloor\beta^{1/20}\rfloor\)，或采用 [GREEN 第 7 节](GREEN.md) 的一般尺度。原律上有一个明确定义的随机条件更新，冻结信息为 \(\mathscr G\)，满足
\[
 E\operatorname{Var}(F\mid\mathscr G)
   \le \frac C\beta E\langle g,(-\Delta_{\rm per}+r^{-2})^{-1/2}g\rangle
                      +o(1)D .
\]
更新同时对两道切口和所有入选的空间盒进行，时间上按原场局部作用随机分段。这里的空间 Laplace 用格点单位，按空间边方向和切口分别复制。条件方差界的非线性错误只乘 \(D\)。删除层的误差另有概率比 \(a\) 的任意固定幂更小的全管例外，单独在 [GREEN (36)](GREEN.md) 列明。该构造没有交换原格与极限的次序。

## 各文用途

| 文稿 | 结论 |
|---|---|
| [GEOMETRY](GEOMETRY.md) | 给定全部时间增量后只剩共同平移。端片预测与增量预测满足正交投影范数界，得到精确高斯常数。 |
| [BARRIER](BARRIER.md) | 在白化球乘积的径向权下，把投影几何传到负对数 Hessian 接近单位阵的实际密度。逐块成立的相对误差不积累为乘积密度比。 |
| [WILSON](WILSON.md) | 真实小盒的内点规范方程、雅可比与活跃选择。用共同转动控制更新所见方差，另付首末片读数差和 \(O(\beta^{-1/200})E_{\rm abs}\)。 |
| [ABS](ABS.md) | 用规范恒等式消去时间键导数的主项，因而不付首末片差。三维半阶核按非负列读数放回整空间。 |
| [GREEN](GREEN.md) | 允许任意慢增长的读窗 \(b\le\lceil\beta\rceil\)。不用在读数内部预置公共冻结时间片，按整管同时更新。相对边链盒的 Jacobian Hessian 与时间长度无关。 |

**尚缺的部分。** 上述原律结果没有控制 \(\operatorname{Var}(E[F\mid\mathscr G])\)。空间盒边界、部分时间面和选择信息仍可共同读取长波。把 \(E\operatorname{Var}(F\mid\mathscr G)\) 直接换为 \(\operatorname{Var}F\) 会漏掉整个条件均值项。这些结论没有证明真实四维 Wilson 正质量隙。

## 复算

在项目根目录运行

~~~sh
python3 -B math_tools/handoffs/2026-12-12/coherent-gauss56/check.py
~~~

脚本只用 Python 标准库，所有有限代数检查采用整数或有理数。复算 160 个开链、140 个周期窗口、12 个不同时间长的相对边链盒、144 个非交换四元数时间键导数和参数幂次。积分、条件律和尺度一致性由正文推导。
