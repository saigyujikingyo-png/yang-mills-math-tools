# 原热圆、半圆态与指定相

全程在相同格距、空间盒、普通周期和电扇区求和下比较。取[总荷命题](WINDOW.md)的 $A$、$B=A_P$。令 $\varepsilon$ 为式 (1) 或 (2) 的**显式上端**，而非仅由范数差测出的较小数值。记 $Z_n=\operatorname{Tr}A^n, Z_n^P=\operatorname{Tr}B^n$。有限盒、$n\ge2$。

## 1. 从单切口到整圆

有
\[
 \frac{\operatorname{Tr}[(A-B)A^{n-1}]}{Z_n}\le\varepsilon,\qquad
 (1-\varepsilon)^n\le\frac{Z_n^P}{Z_n}\le1.                     \tag{6}
\]
对单个荷事件，先将式 (3) 的二次型不等式与正算子 $A^{n-1}$ 配迹，再用其积分核逐点非负。这样可在同一闭圆只倾斜指定的一步，常数相对 $Z_n$。窗口证明中的并集预算原样保留。随后用 Schatten Hölder
$\operatorname{Tr}(BA^{n-1})\le(Z_n^P)^{1/n} Z_n^{1-1/n}$。上端由有序谱单调。一般的算子范数逼近没有第一项结论，例如 $A=\operatorname{diag}(1,\eta,\ldots,\eta)$，$B=\operatorname{diag}(1,0,\ldots,0)$，取大量 $\eta$ 方向即使 $\eta$ 极小热迹仍可丢失几乎全部。投影后的 $B$ 可含变号核，上述证明没有把它当概率核。

在 $2n$ 层圆交换两份对径片，精确亲和度为 $u_n=Z_{4n}/Z_{2n}^2$。故 $u_n^P/u_n$ 介于 $(1-\varepsilon)^{4n}$ 与 $(1-\varepsilon)^{-4n}$。这控制同圆迹量的截断，未把带符号的 $B$ 解释为原链。原第 265 阶段逐弦及标签粗化的核验见[独立回件](../audit51/README.md)。

## 2. 有符号半边态

设 $n=2r$。在 $B$ 本征基逐向量用 Jensen 和 $0\le B\le A$ 得 $\operatorname{Tr}A^r B^r\ge Z_n^P$，从而
\[
 \left\|A^r/\sqrt{Z_n}-B^r/\sqrt{Z_n^P}\right\|_{\rm HS}^2
 \le 2(1-\sqrt{Z_n^P/Z_n})\le n\varepsilon.                         \tag{7}
\]
若半边场词 $F$ 给出含所有内部积分和两端半权的核 $X_F$，则
$\|X_F\|_{\rm HS}^2/Z_n=E_n[\overline{\theta F}F]$，其中 $\theta$ 只做几何反射。将裸半边 $A^r/\sqrt{Z_n}$ 换成 (7) 的第二项，配对误差至多 $\sqrt{n\varepsilon E_n[\overline{\theta F}F]}$。含场词的那一半仍按原律。这里只需同源反射平方，不需要把逐格算子范数当作连续场范数。

## 3. 唯一时间真空的真正代价

设 $\Omega$ 是 $A$ 的单位真空，$\mathcal Z_n=Z_n/\|A\|^n$。有限盒的严格正原核给出单重最高本征值。则
\[
 \left|E_nF-\langle\Omega,X_F\Omega\rangle/\|A\|^r\right|
 \le\sqrt{(\mathcal Z_n-1) E_n[\overline{\theta F} F]} .             \tag{8}
\]
把两个线性泛函写在 $X_F/\sqrt{Z_n}$ 上，相减后的向量为 $A^r/\sqrt{Z_n}-\sqrt{\mathcal Z_n}|\Omega\rangle\langle\Omega|$，其平方范数恰好是 $\mathcal Z_n-1$。总热权在这里真实出现。

现用[空间有理型](SPATIAL.md)的固定矩阵。令 $\tilde r_j$ 为其除最高值的有序谱，$\tilde p_r=\sum_j\tilde r_j^{2r}/(\sum_j\tilde r_j^r)^2$。粗的乘性预算即给
\[
 \mathcal Z_n\le(1-\varepsilon)^{-n}(1-\xi)^{-3bn}
 \left[1+\tilde r_1^{\,r}(\tilde p_r^{-1}-1)\right] .              \tag{9}
\]
确实 $Z_n\le(1-\varepsilon)^{-n}Z_n^P$，原最大值不小于截断最大值。每个归一截断谱值至多 $(1-\xi)^{-3b}$ 倍有理值，且 $\sum_j\tilde r_j^r\le1/\tilde p_r$。有理矩阵的谱和可由整次幂的迹计算，不需要模拟高荷尾。

例如令 $N a\to h>0$，普通对称物理盒的时间长度 $na\to R$。细化时 $n\varepsilon\to0$，将 $m$ 加深到 $bn\xi\to0$。若空间判据 (5) 成立且先细化再扩盒的口径下
$\limsup_{R\to\infty} R^{-1}\limsup_{a\to0}\log(1/\tilde p_{n/2})<3/(16h)$，
则 $\mathcal Z_n-1$ 在这两个依次极限中指数下降。对位于半圆内、反射二矩在同一极限下至多次指数增长的局域词，(8) 便把热圆配对送到同盒时间真空。反射面可选在支架外有固定正缓冲处。必须核实构造中的实际词和反射平方、热圆几何、极限抽取与相相符。纯度增长条件仍待原场证明。限制到不同扇区、改用三轴标签或选取纯相时均需重新核实。这里没有从有隙自动推得热权小。
