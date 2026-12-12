# 第 75 轮　高阶面价差在真实格隙上的第一次响应

同一非阿贝尔简单李代数和度量，允许中心不同，空间周期 \(4\le L_i,\ L=\max L_i=b^{o(1)}\)，\(V=\prod_iL_i,\ h=(bV)^{-1/3}\)。每种作用逐电边各除自己的单边 Haar 积分。以共同二次项归一后，设两份面价在指数图的差从 \(2n\) 次齐次项 \(\Phi_n\) 开始。负对数取新动作减旧动作，再分别扣除真实真空。

**径向矩不为零时。** 令 \(\rho_n=\mathbb E\Delta\Phi_n(G)/d\)，\(G\) 是李代数中的标准 Gaussian，\(d\) 为维数。写
\(u_i=V^{-1}\sum_{p\ne0}(\ell-\ell_i)/\sqrt{\ell(\ell+4)}\)，\(e_i=1-u_i\)。
对整个慢簇取矩阵，先出现的非标量候选为
\[
 h b^{1-n}\rho_n
  \left(\sum_{i<j}u_k^{n-1}Q_{ij}-\sum_i e_i^{n-1}K_i\right),
 \qquad \{i,j,k\}=\{1,2,3\}.
\]
在所有矩形上，每个正慢簇的平均隙差都严格取 \(-\rho_n\) 的符号。逐条同号的已证范围包括立方，任意矩形上的 \(n=2\)，最短边充分大，以及任意简单群上除有限个低慢能级之外的全部固定能级。后一名单与面价阶数及形状无关。方向权相对共同标量的偏差为 \(O((n-1)(n-2)(\min L_i)^{-8})\)。一般群尚余有限低簇的逐条判断，不能只用谱簇迹代替。

**调和迟延。** 对任意颜色谐波和高阶 Taylor 项，[ORDER (1191)–(1192)](ORDER.md) 给首次候选及所有同阶竞争项。特别地 \(\Phi_2\) 是调和四次时，候选为
\(h^5(\sum_{i<j}\Phi_2([x_i,x_j])+\sum_i\Phi_2(-{\rm i}\nabla_{x_i}))\)。
电四次与磁四次相加。这里的真实谱余项为 \(O_E(\operatorname{poly}(L)h^6)\)。相应候选是否在给定能级上可见，须看整簇矩阵。

## 证明入口

* [LOCAL (1183)–(1185)](LOCAL.md) 从真实 Wilson 谱扩展到偶、局部光滑、唯一零点的类函数面价。给出缺少唯一零点时的反例。
* [ORDER (1186)–(1194)](ORDER.md) 按 Gaussian 收缩、单面方向方差和可能竞争的 Taylor 阶数列表。[WICK (1195)–(1200)](WICK.md) 证明多步链的单次插入律，包含共用快端点、独立慢位移、旧磁交叉消项及 Lie 括号等号情形。
* [BLOCK (1201)–(1203)](BLOCK.md) 将形式消元送回原格重谱和有序隙。不在已分裂的子簇之间取逆。[RECT (1204)–(1211)](RECT.md) 给形状界与同号条件。[HIGH (1212)–(1216)](HIGH.md) 给一般群逐轴动能下端，随慢能量的四次根发散。
* [HARMONIC (1217)–(1221)](HARMONIC.md) 在每个 \(SU(l),\ l\ge4\) 构造两份真实忠实 Wilson 表示，使径向四次响应消失但调和差非零，给出精确的慢 Gaussian 试态检验。

原谱和余项输入见 [第 71 轮 SPECTRUM](../spatial-well71/SPECTRUM.md)、[第 72 轮 SERIES](../spatial-shape72/SERIES.md) 及 [REDUCE](../spatial-shape72/REDUCE.md)。同轮上游 [RESPONSE](../spatial-jet75/RESPONSE.md) 和 [RECTANGLE](../small-coulomb75/RECTANGLE.md) 对径向项有独立推导。[DIRECTION](../small-coulomb75/DIRECTION.md) 的专门证书覆盖 \(\mathfrak{su}(2)\) 的每条方向。原 Wilson 源码版本见 [第 68 轮 SOURCE](../bulk-eight68/SOURCE.md) 和 [第 71 轮 TRANSFER](../small-flat71/TRANSFER.md)。本目录的极限是小盒弱裸耦合极限，尚未控制固定物理尺度的质量隙。

## 复算

在本目录运行

    OPENBLAS_NUM_THREADS=1 python3 -B check.py

[check.py](check.py) 需 NumPy。用 --standalone 跳过外层链接检查，或 --source-root 指向十月 OpenAI-YM 提交 3456e5e75cf8d4cd558955a5c7638fba2d68f464 的源码根以核对三份 SHA-256。脚本检查所有公式号和链接，验证有限阶比较、单步与两步 Gaussian 求积、电项符号、径向 Laplace、有限矩形权和 23 组 \(SU(l)\) 的原表示有理配平。数值例只作独立复核，证明在各页正文。
