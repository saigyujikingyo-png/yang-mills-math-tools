# 第 71 轮　三维空间小盒的中心井、真一步上端与低谱截断

采用普通 Wilson 场及给定忠实酉表示。群 \(G\) 紧连通，李代数非阿贝尔简单。三个空间周期 \(L_i\ge4\) 任意，\(L=\max_i L_i,\ V=\prod_i L_i\)。一步传递对每根空间边除去电核的 Haar 积分。物理转移 \(T_\beta\) 包含全部 Gauss 投影，未投影转移 \(B_\beta\) 的真首值与之相同，记为 \(\lambda_0\)。定义
\[
  \lambda_{\rm osc}
   =\exp\left[-d\sum_{p\ne0}2\operatorname{arsinh}(\kappa_p/2)\right],
    \quad \kappa_p^2=\sum_{i=1}^3|1-e^{{\rm i}p_i}|^2,\quad d=\dim G .
\]
\(D\) 是规变后到所有中心平坦缝的逐边加权最大弦距，轴 \(i\) 的权为 \(L_i\)。精确定义见 [ROOTS (1019)](ROOTS.md)。

**主要结论见 [GAP (1032)–(1036)](GAP.md)。** 对 \(0<\rho\le1,\ \beta\ge C L^{12}\rho^{-3}\)，任一可测支架 \(\Omega\subset\{D\ge\rho\}\) 满足
\[
    \max\{\|1_\Omega B_\beta1_\Omega\|,\|1_\Omega T_\beta1_\Omega\|\}
       \le \lambda_{\rm osc}e^{-c\rho/L}.
\]
改变群常数可将右侧的 \(\lambda_{\rm osc}\) 换成 \(\lambda_0\)。对 \(\beta\ge C L^9\)，
\(-C V\beta^{-1/3}\le\log(\lambda_0/\lambda_{\rm osc})
\le C L^3\beta^{-1/3}\)。固定空间时另给任意支架压缩范数的内外极限界，涵盖非环面平坦三元组。没有把中心轨道商掉后再假定自由真空。

## 证明顺序

* [TRANSFER (1002)–(1010)](TRANSFER.md) 给逐边电归一和相对定位。用正高斯卷积的平方根允许法向振子的中心和精度随其余坐标改变。
* [SPECTRAL (1011)–(1018)](SPECTRAL.md) 在任意原连接上以协变标量 Laplacian 比较旋度频率和。整轴伴随偏角 \(\Theta\) 使频率和至少增加 \(c\Theta/L\)。这里只对角化搬运算子，允许原群存在非环面平坦场。
* [ROOTS (1019)–(1024)](ROOTS.md) 用轴向树及顶点规变识别中心轨道，近井时以最近点分出常边和非零横模。
* [SOFT (1025)–(1031)](SOFT.md) 证明冻结常边处的硬频率迹没有一次项，逐面误差按权求和。均值曲率沿一个单位常边方向有可用的一阶下端，由此避免小角附近损失 \(O(\beta^{-1/6})\)。
* [GAP (1032)–(1036)](GAP.md) 合并支架，另以保留规方向的高斯试函数和真磁三次项反号对称给真首值下界。
* [AGMON (1037)–(1041)](AGMON.md) 直接在整个正谱窗上估加权范数。对 \(L\le\beta^{1/100},\ \rho=c_0\beta^{-1/4}/\sqrt V\) 及 \(\lambda\ge\lambda_{\rm osc}(1-c_1\rho/L)\)，谱窗投影在井外的算子范数至多 \(C e^{-c\beta^{29/400}}\)，与谱窗秩无关。
* [CENTRE (1042)–(1045)](CENTRE.md) 对固定格步空间、任意非平凡中心角色证明 \(e^{-C_L\sqrt\beta}\le1-\lambda_\chi/\lambda_0\le e^{-c_L\sqrt\beta}\)。下端用真实多步核沿平坦连接路径积分，上端由真首态截断。增长情形见 (1043)。
* [CUT (1046)–(1048)](CUT.md) 将每个中心角色的低窗按重数约化到单井压缩，允许任意夹在指定管之间的可测规不变井。

中心角色的近简并涉及空间整圈。局域中性可观测量的质量隙、单井内部的精细低谱常数以及固定物理边长细化的极限均需另证。这里允许的 \(L\) 随 \(\beta\) 增长范围远小于固定物理边长所需的格步数。

## 来源及离线复算

指定十月构造的矩阵度量、价格、原格计数和尺度见 [第 68 轮 SOURCE §1](../bulk-eight68/SOURCE.md)。使用 [LINES §1](../spatial-maxwell66/LINES.md) 的转移约定及 [HODGE (1)–(2)](../variance61/HODGE.md) 的边右端点公式，本文给出三维所用推导。没有新增外部文献依赖。本轮为解析纸面证明，未宣称这些结论已由 Lean 验证。

在此目录用 Python 3 和 NumPy 运行

    OPENBLAS_NUM_THREADS=1 python3 -B check.py

单独复制目录时可加 --standalone 跳过父级链接。加 --source-root 和十月提交 3456e5e75cf8d4cd558955a5c7638fba2d68f464 的本地源码根，可核验 MatrixGroup、Wilson/Law、Scale 三份文件的 SHA-256。

[check.py](check.py) 检查 47 个连续公式号、括号和本地链接。数值部分复算高斯移动中心、平坦及弯曲的协变恒等式、懒惰闭路迹、非环面 \(SO(3)\) 例、\(SU(2)\) 单轴偏角斜率、非交换常边的硬迹二次项和均值曲率导数。有限循环矩阵另测加权投影最大向量、三井角色比较及真空幂次恒等式。该循环仅核对线性代数步骤，不能代替 Wilson 概率估计或极限证明。
