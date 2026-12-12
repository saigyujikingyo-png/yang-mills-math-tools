# 立方的真实两项与角积分

取 \(L_i=L\)，以基本表示的 \(g_0=2h\) 记裸耦合。
令 \(\epsilon_0\) 为把李括号直接写成三维叉积的慢 Hamiltonian 最低本征值。
\(SU(2)\) 基本度量中的括号为两倍叉积，伸缩给 \(E_0=2^{2/3}\epsilon_0\)。
[第 76 轮的角谱](../small-coulomb76/SHAPE.md) 记 \(F_L(\theta)=L\Phi_i(\theta)\)。
置 \(T_L=\int_0^{2\pi}(4F_L(\theta))^{-1/2}\,d\theta\)，则 \(T_i=LT_L/2\)。
令 \(\Delta_L\) 为任一单轴中心特征格隙。由 [CLOCK (3)](CLOCK.md) 和 [PAIR (19)](PAIR.md)，
\[
 \begin{split}
 \log\Delta_L&=-2 S_i/g_0+\epsilon_0 T_L/g_0^{1/3}
                                     +O_*(g_0^{-3/10}),\\
 g_0^{1/3}\big(\log\Delta_L+2 S_i/g_0\big)
                       &=\epsilon_0 T_L+O_*(g_0^{1/30}).
 \end{split}                                                       \tag{26}
\]
在 \(L\to\infty,\,L=h^{-o(1)}\) 时有
\[
 \boxed{16.13059589081
     < \lim g_0^{1/3}\big(\log\Delta_L+2 S_i/g_0\big)
     < 16.13059589098 .}                                            \tag{27}
\]
区间由 [慢能量的整数包围](../small-numeric72/MOMENTS.md) 和 [第 76 轮 (N1)](../small-coulomb76/NUMBERS.md) 的
\[
 4.11671973485<\epsilon_0<4.11671973489,\qquad
 3.918312863094109891057960123\le T
                      \le3.918312863094109891057960124
\]
外乘。\(T_L\to T\) 可由角谱的 \(1/\sqrt{\theta}\) 可积上端直接得到。
固定 \(L\) 时 (26) 的极限保留 \(\epsilon_0 T_L\)。
激发态没有使用该真空能量区间。任一固定非空轴子集的分裂与单轴分裂比趋于轴数，故 (27) 不变。

### 先扣哪一个主项

式 (27) 必须扣本格 \(S_i=S(L)\)。在上述增长族上，把 \(S_i\) 换成
\(S_\infty=6.2318622774152818576\ldots\) 会多出
\[
     -2g_0^{-2/3}\left\{2.2150569980279668241\ldots/L^2
                                       +O(L^{-4})\right\}
      \longrightarrow-\infty.
\]
主项与次项的分辨极限不同。不能在 (26) 中把两个系数同时用极限数替代。
本轮也未求 \(\log g_0\) 项或常数乘子。

### 交叉时间的可分辨窗口

令 \(\lambda\) 为固定实数，取最接近
\(\exp(2S_i/g_0-\lambda/g_0^{1/3})\) 的格步。
若 \(L\to\infty,\ L=h^{-o(1)}\)，在 \(\lambda<\epsilon_0 T\) 时有 \(n\Delta_L\to\infty\)，完整真空归一热迹趋一，纯度趋一。
在 \(\lambda>\epsilon_0 T\) 时 \(n\Delta_L\to0\)，完整迹趋八，纯度趋 \(1/8\)。
这由 [THERMAL (22)–(24)](../spatial-flux76/THERMAL.md) 得出。中性投影迹在两种情况下都趋一。
取 \(\lambda=16.131\) 时为后者。若在相同定义中代入 \(16.132\)，则会得到相反的交叉次序。
临界点 \(\lambda=\epsilon_0 T\) 的定位需要更细精度。
还有一个不依赖乘法前因子的比较。以任何一份匹配的忠实表示的全单轴真隙作时钟，另一份配平表示在所有 \(t\Delta_L\to x\in(0,\infty)\) 的情况下给出同一条交叉曲线 \((1+e^{-x})^3\)，由 [PAIR (25)](PAIR.md) 即得。

### 与小体积文献的对照

[van Baal 与 Koller，1987 年原刊第 332 页](https://www.ilorentz.org/research/vanbaal/DECEASED/HOME/JOUR/APNY174_299.pdf#page=34) 的 (7.17) 写出 \(S=12.4637\ldots,\ T=3.9186\ldots\)，[第 351 页 (8.51)](https://www.ilorentz.org/research/vanbaal/DECEASED/HOME/JOUR/APNY174_299.pdf#page=53) 的真空通量次系数为 \(16.132\)。
[原积分与展开的比较](../small-coulomb76/LITERATURE.md) 指出 \(T\) 的差异已经出现在角积分本身。用原刊 \(3.9186\) 乘上面的 \(\epsilon_0\) 确实会舍入为 \(16.132\)，而用 (N1) 得 (27)。这里对照的是同一势定义和单位下的两项系数。
第 (26) 式是在原转移格谱、指定小盒序列上的证明，不把原刊的重整耦合等同于裸耦合，亦不据此判定原刊其他量的正确性。有关有效理论与体积区间可参见 [QCD in a finite volume](https://arxiv.org/abs/hep-ph/0008206)。
