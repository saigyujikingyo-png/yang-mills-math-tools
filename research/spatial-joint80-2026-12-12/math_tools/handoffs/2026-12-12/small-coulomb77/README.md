# \(SU(N)\) 原格中心隙的单边次指数

取固定 \(N\ge2\)、固定忠实酉表示与 \(h=\beta^{-1/2}\)。三个整数周期 \(L_i\ge4\)，\(L=\max_iL_i=h^{-o(1)}\)，\(V=\prod_iL_i,\ \kappa=(h^2/V)^{1/3}\)。在此限序下，[RESULT (R1)](RESULT.md) 给出
\[
  -h\log(1-\lambda_\chi/\lambda_0)
     \ \ge\ S_\chi-\kappa E_0 T_\chi^*
                         - C(1+L)^C h^{7/10}
\]
对每个非平凡中心特征标成立。这里 \(S_\chi,T_\chi^*\) 使用实际整数周期的原格扭角势。\(E_0\) 为相同度量下的慢真空。余项是 \(o(h^{2/3})\)。结论只给隙的上界。未计入非阿贝尔中心化子可能产生的额外正能量，未断言中间慢方向的精确次指数或物理尺度质量隙。

## 阅读顺序

1. [CURVATURE (C1)–(C7)](CURVATURE.md) 直接用原面弦和面微分定义正权。曲率空间中的正则化保留了足以支付变系数和倾斜偏移的磁余量，不需要正则平坦坐标。
2. [LOW (H1)–(H7)](LOW.md) 用 Hodge 的两张谱表相消，按热积分长短分开恢复每个活跃角的最低频率。前两稿适用于固定紧连通群。
3. [ALCOVE (A1)–(A8)](ALCOVE.md) 利用 \(SU(N)\) 的循环中心在闭室上的作用，构造单轴权并证明近重角和分支相交时的导数估计。
4. [RESULT (R1)–(R3)](RESULT.md) 将正权检验接回 Gauss 不变等型空间及有序真实谱。
5. [FRAME (F1)–(F6)](FRAME.md) 与 [SCHUR (S1)–(S8)](SCHUR.md) 另给 \(SU(2)\) 基本表示的直接几何做法。取最近平坦场，同时控制可能趋零的四个带电横向频率和其余频率。此路线在半径 \(s\ge h^{7/15}\) 上用 \(P(L)h^{97/100}/s\) 的行误差，角积分后的损失满足所需尺度。

## 输入和复算

* [固定十月提交](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464) 的 [MatrixGroup.lean 第 107–120 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L107-L120) 与 [Wilson/Law.lean 第 22–87 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L22-L87)。概率 Haar、正边与几何面价格同 [第 73 轮来源](../small-coulomb73/SOURCES.md)。每时间步各边除原电单边积分。
* 归一和原磁作用参照 [TRANSFER (1002),(1006)](../small-flat71/TRANSFER.md)，全协变微分参照 [SPECTRAL (1011),(1014)](../small-flat71/SPECTRAL.md)，真空展开使用 [REDUCE (12)](../spatial-shape72/REDUCE.md) 的首阶。角势和几何路径参照 [AXIS (1)–(6)](../spatial-flux76/AXIS.md)，长宽比和参数换算参照 [第 76 轮](../small-coulomb76/README.md)。
* [check.py](check.py) 的 SHA-256 为 6bf688e7678112e3f68cff0b14ff9512c6d20cc9086a71fd21bbdac5fee7c81c。只用标准库。可从本目录或项目根运行，均无网络、外部数据和写入。

    python3 -IB check.py

    python3 -IB math_tools/handoffs/2026-12-12/small-coulomb77/check.py

脚本逐项核对尺度、552 组有理振子参数的倾斜积分、15876 组共同子谱的消去、77519 组含简并的整数角闭室及 256 张非交换四元数原面的规变微分。这些测试不替代连续极限证明。
