# 在普通四维 Wilson 格上同时分开整段法向动量

**结论。** 沿用[前一轮](../forward-rank/CHARACTER.md)的普通各向同性 SU(2) 时间真空，固定 \(\beta\ge2\)，空间周期均为偶数且至少四。F 是 yz 方环半迹沿 y 作两格差后除 2。记 x 周期 L，\(F_\theta=L^{-1/2}\sum_{d=0}^{L-1}e^{id\theta}F_d,\quad \theta=2\pi k/L\)。任取 \(\delta>0\) 和一张固定的互异非负整数时间表。在
\[
                       |\sin(\theta/2)|\ge\delta                       \tag{1}
\]
的**全部**模上，\(Z=(P^{t_i}F_\theta)_{\theta,i}\) 同时有
\[
 Z^* Z\succeq c I,\qquad Z^*PZ\preceq(1-\eta)Z^*Z,\qquad c,\eta>0.      \tag{2}
\]
常数只需依赖表、\(\beta,\delta\)，整线可纳入的方向数随 L 增长。原偶时间圆也有同一类 Gram 下端，此时 Z 指时间反射两端条件波，要求表能放在闭半圆。第二式只用于真空。

关键是避免逐个空间位置相加造成的 L 倍费用。通过普通轴转移，对远处的混合配对取有限长度的几何和。两头各留一段随机长度，平均后中间段的 Fourier 和指数小。这里不使用对角反射，不对不同盒的真空作比较。

## 1　有支撑的删面试词

在 x=0，t=0 的目标 yz 面取四边 E，字符 \(\chi_l\)。记 D 为删去本面及与 E 中任一边相接的另十二张空间磁面和四张向过去的电面后的密度比。具体为 \(D=\exp(-\beta\sum_{p\in{\cal D}}p)\)，每个 p 是半迹，每张面只删一次。试词
\[
                 Z_l=D\chi_l/E D,\qquad |Z_l|\le A_l=(l+1)e^{34\beta}
\]
仅用原负时间半边，在 x 方向位于闭条 \([-1,1]\)。以下均可先在原周期场上作推导。将与 E 相接的剩余四张正向电面也删去，得到归一的 21 面删改律，记为 \(\langle\cdot\rangle_*\)。只在该律中写 \(H_j=\langle\chi_j(Y)\rangle_*\)，Y 是 t=1 同一位置的目标面。

原热圆的给定余边积分中，X 上的四边仅剩向前的四个电因子。逐边规范运输后以 Haar 卷积，四条时间键在环上消去。若 \(j>0\) 在正半圆内，或 \(j=0\) 且 q 与 E 不共边，
\[
 E[Z_l p_q(j)]=\rho_l^4\langle\chi_l(Y)p_q(j)\rangle_*,
 \qquad
 E[Z_l p(0)]=(\rho_{l-1}^4 H_{l-1}+\rho_{l+1}^4 H_{l+1})/2 .
\]
\(\rho_l=I_{l+1}(\beta)/I_1(\beta)\)。常数归一来自对无插入的同一四边卷积。删改集合关于穿过目标面的 z 镜面对称，切口磁面可各自删除，Y 的目标磁面保留。因此[正系数证明 §2–3](../corner-team/seed15-explore.md)对同 z 切口的所有这些插入仍成立。无须每个 q 原来都保留磁权。这里实际用到的非目标 q 均保留其磁权。

取 \(t=l/\beta\ge68\)。有
\[
 H_{l-1}\ge e^{-\beta}(\beta/2)^{l-1}/(l-1)!,\quad
 H_l\le (12/5)tH_{l-1},\quad
 0\le\langle\chi_l(Y)p_q(j)\rangle_*\le(6/5)tH_l .
\]
给定实多项式 \(p(x)=\sum c_jx^j,\ \sum|c_j|=1,\ c_0>0\)。定义
\(C(d)=E[Z_l\sum c_j F_d(j)]\)，\(b_l=\rho_l^4H_{l-1}\)。因 \(\rho_{l-1}>2t\rho_l\)，对任意 L 有
\[
 C(0)\ge(4c_0t^4-3t^2)b_l,\qquad
             |C(d)|\le3t^2 b_l\quad(0<d<L).                         \tag{3}
\]
这里直接留在欧氏配对中，避免将真空波函数本身当作有界空间支撑的词。

## 2　两端随机截取

取两个有界、规范不变的普通欧氏词 U、V，x 向闭支撑半径分别为整数 a、b。令 \(m=L-2(a+b)\ge0\)，\(L\ge4\max(a,b)\)。它们的混合相关在 \(d=a+b+j,\ 0\le j\le m\) 有表示
\[
                \sum_{\alpha,\sigma} d_{\alpha\sigma}
                    s_\alpha^{m-j}s_\sigma^j,\qquad 0<s_\alpha\le1 .
\]
这里 \(s_\alpha\) 是物理 x 转移本征值，最高值归一。条带插入核 \(A,B\) 已除相应层数的最高值幂，\(|A|\le\|U\|_\infty T^{2a}\) 为逐点核上界，端点磁权两侧各留一半。零宽时取乘法算子。\(d_{\alpha\sigma}=A_{\alpha\sigma}B_{\sigma\alpha}/\operatorname{Tr}T^L\)。两端的绝对谱和各至多 \(\|U\|_\infty\|V\|_\infty\)。例如 j=0 时，Cauchy 的两个平方为
\[
 \operatorname{Tr}(AA^*T^{L-4a}),\qquad
 \operatorname{Tr}(B^*BT^{L-4b}).
\]
各自上端为相应上确界平方乘 \(\operatorname{Tr}T^L\)，半幂相加正好为 m。反端交换乘法顺序。对零宽闭区间若 d=0 和 L 同时列入，计算周期和时只保留一次。

按 \(s_\sigma\le s_\alpha\) 与另一情形分组，分别从较大的一头读。每组是 \(r^j\) 或 \(r^{m-j}\) 的复线性组合，\(0\le r\le1\)，两组绝对系数和合计至多 \(2\|U\|_\infty\|V\|_\infty\)。记 \(\omega=e^{i\theta}\)。在 (1) 下
\[
 |1-r\omega|\ge\delta .
\]
取 \(b_0=\lceil4/\delta\rceil\)，令 J 是 k 个独立均匀整数 \(0,\ldots,b_0-1\) 的和，\(h=k(b_0-1)\)。对 \(w=r\omega\)，
\[
               |E w^J|\le(2/(b_0\delta))^k\le2^{-k}.
\]
若 \(m\ge2h\)，从两头各删去 J 项，剩余中心段上
\[
  \left|E\sum_{j=J}^{m-J}w^j\right|
 =\left|\frac{E w^J-w^{m+1-h}Ew^{h-J}}{1-w}\right|
 \le 2^{1-k}/\delta .                                                \tag{4}
\]
从右端读时把 \(\omega\) 共轭，另乘一个模为 1 的常数。若 \(m<2h\) 则只用逐项界。对 (3) 取 \(a=1,b=0\)，所以
\[
 \left|\sum_{d=1}^{L-1}e^{id\theta}C(d)\right|
          \le6h\,t^2b_l+4A_l\,2^{-k}/\delta .                       \tag{5}
\]
完全不要求远距离逐点指数下降。若两词相同、半径 1，取整个几何和并计三个未覆盖位置，得到 \(\|(Z_l)_\theta\|_2^2\le(3+4/\delta)A_l^2\)。半径 0 的 F 用同一宽松上端 \(3+4/\delta\)，取 \(\|F\|_\infty\le1\)。

## 3　先选阶数，再同时覆盖所有空间频率

设
\[
 b_*=\left[\frac{e^{-\beta}(\beta/2)^l}{(l+1)!}\right]^4
          \frac{e^{-\beta}(\beta/2)^{l-1}}{(l-1)!}\le b_l.
\]
取正整数 \(k\) 使 \(4A_l2^{-k}/\delta\le b_*\)，最小者为 \(O_{\beta,\delta}(l\log l)\)。于是可事前取 l 大到
\[
                  4c_0 t^4-(3+6h)t^2-1>0 .                         \tag{6}
\]
将 Z 和正半边词都作相同的归一 Fourier 和。由 (3)–(6) 交乘实部有共同严格正下端，除以试词范数上端即给 \(\|p(P)F_\theta\|\) 下端。有限圆上指正半边条件均值的范数，负侧试词给同一 Cauchy 估计。固定空间后取时间真空即可。

若多项式首项不是常量，先提出最低时间幂。各 \(F_d\) 互不共边且归一系数平方和为一，[逆一步费用](../face-polynomial/WILSON.md) 的交叉导数为零，故 \(v_{-1}^\theta-v_1^\theta\le319/(8\beta^2)\)。实部、虚部分别计算后相加。由第 2 节的等时上界及[逆矩 Jensen](../forward-rank/CIRCLE.md)恢复所提时间幂。各频率的 Gram 为实对称，因 x 反射固定 yz 面取向。固定时间表上对实系数单位球取紧性下端即可。不同频率正交，常数不随纳入的频率个数缩小。乘 \(1-x\) 并入相邻表，按[一步损失证明](../forward-loss/README.md)得 (2)。

**边界。** (1) 排除了零频率及其邻域。格距趋零时，固定物理动量会进入这个邻域。式 (6) 无法靠把 \(\delta\) 送零来保持原常数。也未支付整张无界时间表的统一收缩。
