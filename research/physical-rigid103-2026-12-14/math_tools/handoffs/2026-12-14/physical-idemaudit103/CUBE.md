# 对称 Fourier 幂等式的三次界

本页只用概率圆 \(\mathbb T=\mathbb R/(2\pi\mathbb Z)\)。给定非空有限 \(E=-E\subset\mathbb Z\setminus\{0\}\)，记
\[
 F(x)=\sum_{m\in E}e^{imx},\qquad n=|E|,\qquad K=-\min F,\qquad f=K+F .
\]
由于 \(f\ge0\) 且有单位 Fourier 系数，\(K\ge1\)。以下给出独立推导的**纸面结论**
\[
 \boxed{\quad n\le C\,K^2(K-1).\quad}                                      \tag{1}
\]
对 \(N\) 个互异正整数的余弦和，\(n=2N\)，\(K\) 是该和负最小值的两倍。可用 \(C=1980000000\)，故负最小值至少为 \((N/(4C))^{1/3}>N^{1/3}/2000\)。关键是无直径条件、无对数。相关原件与结论边界见 [SOURCES](SOURCES.md)。

## 1　一个逐点截断的三角估计

改写 [TRIANGLE (T2)–(T3)](../physical-flataudit103/TRIANGLE.md)。令 \(R\) 是概率空间上实对称、逐点非负的 Hilbert–Schmidt 核，\(A\) 是实 Hilbert 空间值的反对称平方可积核。令 \(D=R^2-R\) 用算子复合，置
\[
 H=\iint\min(R(x,y)^2,|A(x,y)|^2),\qquad
 Z=A/\max(R,|A|),
\]
分母为零时补零。则
\[
 \boxed{\quad H\le 2\sqrt H\,\|AR-A\|_2+
   \iint D(2A\cdot Z-R|Z|^2)
 \ \le\ 2\sqrt H\,\|AR-A\|_2+2\iint D_+|A| .\quad}                           \tag{2}
\]
第二项的正部按核值取。其间也可以把第一项保留为 \(2\langle RZ,A-RA\rangle\)，其中 \(RZ\) 是逐点乘积，\(RA\) 是复合。

先设 \(R>0\)。三角权为 \(d\pi=R_{12}R_{23}R_{31}\,dx_1dx_2dx_3\)，沿三条有向边写 \(v_i=A_i/R_i,\ z_i=v_i/\max(1,|v_i|)\)。单位球投影满足
\((z_i+z_j)\cdot(v_i+v_j)\ge|z_i+z_j|^2\)，这是把投影不等式用于 \(v_i,-v_j\) 再相加。故
\[
 \sum_{i\ne j} z_i\cdot(v_i+v_j)
 \ge \sum_i|z_i|^2+\left|\sum_i z_i\right|^2 .
\]
左侧六项积分相等，来自三点轮换及反向时两条边同时变号。积掉第三点，左侧每项为
\(\langle RZ,A-RA\rangle+\iint D A\cdot Z\)，右侧第一组每项为 \(H+\iint RD|Z|^2\)。全部一阶积分有限，由 \(\|A\|_2\|R^2\|_2\) 控制。用 \(\|RZ\|_2^2=H\) 和转置得 (2)。其中 \(2A\cdot Z-R|Z|^2\) 在 \(|A|\le R\) 时为 \(|A|^2/R\)，其余为 \(2|A|-R\)。原核有零点时先加正常数，再由 Hilbert–Schmidt 乘法连续性和支配收敛送回零。

## 2　截掉小值，付一次正交投影的代价

需要一个平移不变、奇的实向量值卷积算子 \(L\)，满足
\[
 \|Lg\|_2^2\le\|g-\bar g\|_2^2,\qquad
 \int\min(g^2,|Lg|^2)\ge c\,\|g-\bar g\|_2^2\quad(g\ge0),\qquad
 |\{|Lg|>u\}|\le W\|g\|_1/u .
                                                                    \tag{3}
\]
[RESOLVENT](RESOLVENT.md) 以双边指数核自证 (3)。也可用 [TRIANGLE (T4)](../physical-flataudit103/TRIANGLE.md) 的 Poisson 水平导数及同样的弱型证明。

取 \(R(x,y)=f(x-y)\)，\(A_0(x,y)=Lf(x-y)\)。有
\[
 R^2-R=K(K-1),\quad A_0R=A_0,\quad \|A_0\|_2^2\le n .
\]
用 [RESOLVENT](RESOLVENT.md) 的 \(c=1/4000000,\ W=9\)，取
\[
 \tau=\frac{c n}{1024 W K},\qquad A=A_0\,1_{\{|A_0|>\tau\}} .
\]
因为 \(f\) 偶，\(A_0\) 和 \(A\) 都是奇卷积，均无常数系数。由层析公式和 (3)，
\[
 \|A-A_0\|_2^2\le\int_0^\tau 2u\,|\{|Lf|>u\}|\,du\le c n/512,
 \qquad \iint |A|\le WK\big(2+\log(512/c)\big)<220 K .
\]
后一式用 (5) 的精确平方范数 \(n/2\)。从零到 \(\tau\) 的截断分布积分至多 \(WK\)，从 \(\tau\) 到 \(n/(2WK)\) 用弱型，最后用 \(n/(2u^2)\) 给尾部 \(WK\)。若只求绝对常数，用 \(\iint|A|\le n/\tau\) 即足够。
关键在于 \(R\) 在均值零空间上为正交投影，从而
\[
 \|AR-A\|_2\le\|A-A_0\|_2,\qquad H\ge (511/512)cn .
\]
第二式只丢掉已截去部分的平方质量。于是 \(2\sqrt H\|AR-A\|_2\le 2H/\sqrt{511}< H/10\)。由 (2)
\[
 8cn/9\le 9H/10\le2K(K-1)\iint |A|,
 \qquad C=495/c
\]
即证 (1)。若直接使用 \(A_0\)，当 \(K^2\le n\) 时把弱型从 \(K\) 积到 \(n/K\) 再用平方尾，当 \(K^2>n\) 时直接用二范数，只给 \(n\ll K^3\log(2n)\)。该带对数版本及 (2) 也见同期独立稿 [H7](../physical-horizon103/TRIANGLE.md)、[H10](../physical-horizon103/CHOWLA.md)。这里的新增步骤是先从奇卷积核中截掉小值，保留重叠且只付无对数的投影误差。

## 3　能容许的系数扰动

同样令 \(f=K+F\ge0\)，但允许在 \(E\) 上有实对称的 Fourier 系数 \(b_m\in[0,2]\)，其余非零频率上仍为零。置 \(V=\sum b_m^2>0,\ d^2=\sum b_m^2(1-b_m)^2\)。用 \(V\) 代替 \(n\) 作同一截断，得
\[
 (511/512)cV\le H,\qquad
 \|AR-A\|_2\le \sqrt{cV/512}+d,\qquad
 D=K(K-1)+D',\quad\|D'\|_2=d.
\]
把截断项吸收至 \(H/10\)，用 \(H\le V,\ \|A\|_2\le\sqrt V\)，得到
\[
 \frac{8cV}{9}\le 440 K^2(K-1)_+ + 4\sqrt V\,d .                     \tag{4}
\]
故 \(d\le c\sqrt V/9\) 时仍有三次界，常数加倍。该容差由 (3) 传来，不能把它当成任意指定百分比。无非负下移或零频外近投影时，这一步没有给出三次界。例取 \(f\) 为阶 \(N\) 的 Fejér 核，\(K=1\) 而 \(V\) 线性增长，\(d^2/V\to1/10\)。

与 Wilson 对接的关键是**截断后乘子的误差**。此处均值零即给 \(\|R-I\|\le1\)，有空间重数的一般原热核不具这条性质。[WILSON](WILSON.md) 另用辅助圆和大本征值分离处理。
