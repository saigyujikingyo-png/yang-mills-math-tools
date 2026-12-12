# 两个张量通道和一个标量通道的能隙

取基本 \(SU(2)\)，单位虚四元数度量，原 Wilson 各向同性作用和原时间真空。空间为 \(L^3\) 立方环，\(4\le L=\beta^{o(1)}\)，\(\alpha=(4/\beta)^{1/3}\)。记
\(\gamma={\rm E},{\rm T}_2,{\rm A}_1'\) 依次为中性首激发、次激发和再下一条标量。最后一条用撇号区别于基态。用同一单位叉积模型
\[
 h=-\Delta_Y/2+Q_c,\qquad Q_c=\tfrac12\sum_{i<j}|Y_i\times Y_j|^2,\qquad
 s=|Y|^2,\qquad U=\sum_i |Y_i|^4.
\]
\(e\) 是 \(h\) 的能量，\(w\) 是归一实能量波，\(m=\langle s\rangle_w,\ b=\langle|\nabla Q_c|^2\rangle_w\)。令
\[
 v=(h-e)^\dagger s w,\qquad p=\langle s w,v\rangle,\qquad
 \Gamma=\langle v,(s-m)v\rangle,\qquad
 {\cal A}=\tfrac{15}4-\tfrac12\sum_i\|Y_i\cdot\nabla_i w\|^2 .
\]
在下一标量上，预解要保留真空的负分母。记 \(\Delta\) 为该量在选定激发上减基态，\(\Delta e=e_\gamma-e_0\)，\(d_L=D_L/L\)，\(\bar d=\lim d_L\)。后三种谱分别有重数 \(2,3,1\)。第 72 轮的慢谱隔离和第 73 轮的等变性给出同一真簇的对应。

## 1　四阶有限项

取 [REDUCE (1)](REDUCE.md) 的 \(W_*\)，第 72 轮 [CERTIFICATE](../small-shape72/CERTIFICATE.md) 的 \(2A=\gamma_2,\ 2B=\gamma_3\)。在直接用 \(s^2,U,Q_c\) 的基底时，公共系数为
\[
 W_{\rm dir}=W_*-\frac{32}3 B
      \in (0.6025196953480380,\ 0.6025196953480387).
                                                                    \tag{12}
\]
本轮的真谱公式为
\[
\begin{split}
 L\delta_\gamma={}&\alpha\Delta e -2\alpha^2 d_L\Delta m+
 \alpha^3\left[-4 d_L^2\Delta p+
              \frac{\Delta {\cal A}-\Delta b/6}{4L^2}\right]\\
 &+\alpha^4\left[\frac{11\Delta e}{36\pi^2}\log L+C_\gamma+O(L^{-2})\right]
       +O((1+L)^C\alpha^5),\\
 C_\gamma={}&\frac{W_{\rm dir}}{12}\Delta e
            +B \Delta\langle s^2\rangle+(2A-B)\Delta\langle U\rangle
            -8\bar d^3\Delta\Gamma .
\end{split}                                                         \tag{13}
\]
所有项均对应同一作用下的**格步**能量差。对于固定 \(L\) 的四阶系数，必须加上 (13) 的尺寸余项，具体矩阵是第 73 轮 [BLOCK](../small-shape73/BLOCK.md) 的 (1126)。本式给在 \(L\to\infty\) 时的有限项。

证明沿用 [CUBE (13)–(15)](../spatial-anisotropy73/CUBE.md) 的三阶约化，也适用于单重激发。为核对四阶，沿一条单位色轴，四次伴随迹为 \(32\)。完全对称极化规定 \(x_i^2 x_j^2\) 的色延拓为
\((|x_i|^2 |x_j|^2+2\langle x_i,x_j\rangle^2)/3\)。故在四元数坐标 \(x\) 中
\[
 {\cal V}_{\rm sym}=16B |x|^4+(32A-16B)\sum_i|x_i|^4
                                 -\tfrac{32}3 B\,Q(x),
 \qquad Q(x)=2\sum_{i<j}|x_i\times x_j|^2.
\]
与 [PAIR (1166)](../small-shape74/PAIR.md) 的同一压缩相合，得 (12)。此处 \([Q]_E=E/3\)，\(E=2^{2/3}e,\ x=2^{-1/3}Y,\ L\kappa^4 V/\alpha^4=2^{-8/3}\)。因此动能和非交换势的系数乘 \(\Delta e/12\)，另两种四次项各乘 \(1/16\)。独立余式见 [FINITE (Q9)](../small-coulomb74/FINITE.md)。最后在 \(L\delta/\alpha\) 中，二次微扰恰为 \(-2\alpha d_Ls\)，三次径向回返含预解的归一扣项，故系数为 \(-8d_L^3\Gamma\)。与三阶非径向修正的混合项都是 \(O(L^{-2})\)，由 [第 73 轮 (23)](../spatial-anisotropy73/FINITE.md)。这就给出 (13)。

## 2　可复算的区间

由 [径向波与预解误差](../small-numeric74/RADIAL.md)、第 73 轮 [FOURTH](../small-numeric73/FOURTH.md) 以及上述有理包络，四个极限系数和对数系数严格位于下表开区间。第二、三行系数取极限时**先**在每个固定尺寸扣尽低阶真值。相邻一对张量在前三个极限系数相同。

| 项 | \(\mathrm E,\mathrm T_2\) | \(\mathrm A'_1\) |
|---|---|---|
| \(\Delta e\) | (1.8977794258252, 1.8977794258253) | (2.2696384879381, 2.2696384879382) |
| \(-2\bar d\Delta m\) | (−.628546426146, −.628546426143) | (−.797533162754, −.797533162753) |
| \(-4\bar d^2\Delta p\) | (−.152990917318, −.152990917271) | (−.319430472384, −.319430472347) |
| \(11\Delta e/(36\pi^2)\) | (.05875382874676, .05875382874677) | (.07026630662275, .07026630662276) |
| \(C_\gamma\) | E 为 (.02678383, .02678582)，T₂ 为 (.07087533, .07087724) | (−.00508331, −.00508260) |

这里 \(C_\gamma\) 对应同一裸定义和同一长度 \(L\)，改变对数所用长度的单位会平移它。单独取两条张量的差时，应优先用 [第 73 轮 (31)](../spatial-anisotropy73/BREAK.md) 的同源相消，所得区间更窄。

## 3　加入独立辅助波

完整三波区间和长为 4、6、8 三个格子的逐项结果见 [独立合并](../small-numeric74/CROSS.md)。

保留上面的宽表作为第一套验算。用 [EXTRA](../small-numeric74/EXTRA.md) 的另一套残差以及同一 \(s,p\) 的系数，可以显著缩小区间。对全自旋的迹平均，
\[
 \langle U\rangle_{\rm avg}=(3\langle s^2\rangle-8e/3)/5 .
\]
确实对 Gram \(G=Y^\top Y\) 在旋转轴上积分给
\(\langle\sum_i G_{ii}^2\rangle_{\rm rot}=((\operatorname{tr}G)^2+
2\operatorname{tr}(G^2))/5\)。再用 \(\langle q\rangle=2e/3\)。对张量各自加回 \(3/5,-2/5\) 倍的同阶期望之差，\(\mathcal A\) 也按相同重数分解。令 \(a_\gamma=(\Delta\mathcal A-\Delta b/6)/4\)，得第二套严格区间。

| 通道 | \(a_\gamma\)，乘 \(\alpha^3/L^2\) | \(C_\gamma\)，乘 \(\alpha^4\) |
|---|---|---|
| \(\mathrm E\) | (−1.13250947321, −1.13250947319) | (.0267848217, .0267848226) |
| \(\mathrm T_2\) | (−.85742651956, −.85742651954) | (.0708762784, .0708762793) |
| \(\mathrm A'_1\) | (−1.61035077852, −1.61035077851) | (−.005082948, −.005082932) |

用未拆开的差，严格得到
\[
  .0440914566962<C_{\rm T_2}-C_{\rm E}<.0440914566968,\qquad
 1.100331814619<4(a_{\rm T_2}-a_{\rm E})<1.100331814633 .
\]
两份校验使用相同低能隔离。这些十进制区间均为确定性计算范围，未作独立统计预算假设。
