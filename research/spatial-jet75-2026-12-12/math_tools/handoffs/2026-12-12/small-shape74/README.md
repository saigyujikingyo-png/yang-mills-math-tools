# 第 74 轮　一般紧单群的一环有限项

本目录只化简 [第 73 轮原谱系数](../small-shape73/BLOCK.md)，\(\rho\) 是任意给定忠实酉表示，不假定不可约。每个 \(i<j\) 只取一次，\(Q_{ij}=|[x_i,x_j]|^2/2\)，\(Q=\sum_{i<j} Q_{ij}\)。磁能先提出完全对称伴随四色迹，余下交换子项按每体积 \(c_{ij}Q_{ij}\) 读。动能相应为 \(A_i K_i\)。压缩到同一慢能 \(E\) 的整个等能空间后，真正进入的组合是 \(W_{ij}=A_i+A_j+c_{ij}\)。在立方盒它就是 \(2A_K+c_Q\)。

**共同系数。** 设 \(C=C_{\rm Ad}, R_\rho=t_\rho/\dim G,\ M=V^{1/3},\ s_i=L_i/M\)。在 \(\max L_i/\min L_i\le A\) 下，每个无序对都满足
\[
 W_{ij}=\frac{11C}{24\pi^2}\log M+\frac{R_\rho}4+
 C\left(\frac{5P_1}{36}-\frac1{16}+\frac{11P_2}3+
     \frac{11(\gamma-\log(4\pi)+\mathcal S(s))}{48\pi^2}\right)
          +O_{A,G,\rho}(L^{-2}).
\]
它以 \(E I_E/3\) 为倍量进入同一簇的四阶算子。完全对称色迹和慢模回返仍然保留。形状常数 \(\mathcal S(s)\) 在 \(\sum_i\log s_i=0\) 上严格凸，立方唯一取最小。这个极值仅针对所列共同系数。

## 证明、适用范围与文献

* [TANGENT (1143)–(1149)](TANGENT.md) 用左乘扰动沿四根有序边取真实磁 Hessian，保留非驻点规导数和表示的二次 Casimir 算子平方迹。[SLICE (1150)–(1157)](SLICE.md) 扣去纵向、恢复原加性横切，再作完全对称迹分解。
* [PAIR (1158)–(1166)](PAIR.md) 在每个动量方向消去各向异性主项，算出可积余项及两次分部积分。有限格公式适用任意 \(L_i\ge4\)，无需形状有界。立方另见 [同轮 REDUCE](../spatial-match74/REDUCE.md)。
* [THETA (1167)–(1170)](THETA.md) 用带质量的匹配扣除给出形状常数及严格凸性。[AXIAL (1171)–(1173)](AXIAL.md) 按维数递推给独立有理数证书。
* [MATCH (1174)–(1179)](MATCH.md) 核对 [Lüscher 1983 (4b),(75b)](https://www.sciencedirect.com/science/article/pii/0550321383904364) 的 MS 约定、[Lüscher–Weisz 1995 (7.1),(7.3)](https://arxiv.org/pdf/hep-lat/9505011#page=27) 的 \(\overline{\rm MS}\) 约定和 [van Baal 2000 (11)](https://arxiv.org/pdf/hep-ph/0008206#page=11) 的 \(SU(2)\) 点积张量。按 1983 年原热积分，(4b) 的常数为 \(0.4090528031904836347\ldots\)，原刊印作 \(0.409052802\ldots\)。两个基底中 \(SU(2)\) 的有限项分别为 \(0.6707334876470039583\ldots\) 和约 \(0.60251969534804\)。
* [WINDING (1180)–(1182)](WINDING.md) 给 [同轮表示配准](../spatial-match74/MATCH.md) 的两次有限周期修正，不限制长宽比。若只按极限常数配准，余下真实格隙的首偏差可定号。

真实谱输入和限序沿用 [FRAME](../small-shape73/FRAME.md)，特别要求 \(L=\beta^{o(1)}\)。上游 Wilson 源码的固定快照和归一见 [第 68 轮 SOURCE](../bulk-eight68/SOURCE.md) 与 [第 71 轮 TRANSFER](../small-flat71/TRANSFER.md)。没有从短盒的一圈等式推出固定物理尺度的质量隙。

## 独立复算

在本目录运行

    python3 -B axisproof.py
    OPENBLAS_NUM_THREADS=1 python3 -B check.py

[axisproof.py](axisproof.py) 只需标准库，独立计算立方形状和原 (4b) 的区间。用于比较其余数值的两个格积分取 [同轮 HEAT](../spatial-match74/HEAT.md) 的已证区间，点积换基用 [第 72 轮证书](../small-shape72/CERTIFICATE.md)。

[check.py](check.py) 需 NumPy，包含第一条全部验证。它还检查公式号、括号和链接，可加 --standalone 跳过邻接目录链接，或加 --source-root 与十月提交 3456e5e75cf8d4cd558955a5c7638fba2d68f464 的源码根核三份 SHA-256。[jet.py](jet.py) 由矩阵指数微分直接构造原加性 Hessian 和商度量。[match.py](match.py) 对 \(SU(2)\) 基本、\(SO(3)\) 三维、\(SU(2)\) 二维与三维直和、\(SU(3)\) 基本四份表示核对 (1157)。最后检查长宽比 \(2:3:4\) 的三对系数趋于同一预测，以及表示配准偏差的四次幂。浮点测试只作交叉核验。
