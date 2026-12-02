# 同样的有限盒检验在无质量场中会给什么结果

取四维最近邻自由实标量，裸质量为零。在每张空间片固定全场平均为零，使有限体积的非紧常数模具有确定的归一化。随边长增大，非零动量可以任意小，无限空间质量间隙为零。用与三个 Wilson 盒完全相同的空间、时间、位移和时间块，直接计算普通纯度和轴移缝，再应用同一个有限谱不等式。这里沿用的 \(T_c\) 只给出对应 Wilson 盒的长度单位。自由场计算没有取样误差。[Wilson 盒匹配](mixed_paired_matched.md) · [固定格距扩盒](mixed_paired_expansion.md) · [标量理论的移位热边界](https://arxiv.org/abs/1110.3136)

| 空间与移位（格） | \(aT_c\) | 轴移配分比 | 热纯度 | 所有块共同的异号率下界 | 有限盒 \(E_{\rm mix}/T_c\) 下界 |
|---|---:|---:|---:|---:|---:|
| \(3^3,\ h=1\) | 1/4 | 0.940576 | 0.843150 | 49.46% | 6.8498 |
| \(6^3,\ h=2\) | 1/8 | 0.983876 | 0.950308 | 49.87% | 8.7484 |
| \(6^3,\ h=1\) | 1/4 | 0.993844 | 0.950308 | 47.15% | 3.8216 |

即使真实无限体积的质量为零，三个有限盒都通过逐块检验，而且所有块的下界均高于 47%。连续极限的同一物理盒也有这一动量量子化效应。要区别有质量和无质量，须控制沿扩盒序列的衰减形式。[固定移距下的质量与扩盒曲线](mixed_paired_massless_control.png)

## 有限格的直接复算

在 \(L^3\times n\) 空间周期格上，每个非零空间标签 \(\ell\) 的单粒子能量由时间差分方程给出
\[
 aE_\ell=2\operatorname{arsinh}\sqrt{\sum_i\sin^2(\pi\ell_i/L)},\qquad
 q_\ell=e^{-naE_\ell},\quad \theta_\ell=2\pi h\ell_x/L .
\]
对每个谐振子做几何级数求和，正负动量贡献成复共轭对，得到
\[
 \log p=\sum_{\ell\ne0}\log\frac{1-q_\ell}{1+q_\ell},\qquad
 -\log R=\frac12\sum_{\ell\ne0}\log\!\left(1+
          \frac{4q_\ell\sin^2(\theta_\ell/2)}{(1-q_\ell)^2}\right).
\]
再用独立的四维高斯行列式，以时间角频率 \((2\pi j+\theta_\ell)/n\) 直接枚举普通、移位和双长三种格，对数比在 \(2\times10^{-11}\) 内一致。三行均取 \(n=L\)。三阶及六阶空间平移的动量轨道系数完全沿用 Wilson 谱估计。[代码与双重计算](mixed_paired_massless_control.py) · [完整数字](mixed_paired_massless_control.json)

## 在逐行极限中能区分质量的量

在连续空间三维环面取物理边长 \(P\)，辅助时间圆周长 \(\tau=\alpha P\)，固定 \(\alpha>0\) 及物理移距 \(s>0\)。公开存在性轨迹所用的短圆建议取 \(\alpha=1/2\)。令 \(V=(1-R)/p\)。同一组模态乘积在两种已知谱上分别给出
\[
 \begin{array}{ll}
 m=0: & V=C_0 P^{-2}+O(P^{-4}),\\[2pt]
 m>0: & V=(C_m+o(1))\,P^{1/2}e^{-m\alpha P}.
 \end{array}
\]
无质量时 \(q_\ell=e^{-2\pi\alpha|\ell|}\) 与 \(P\) 无关。设 \(p_\alpha\) 为相应纯度，则
\[
 C_0=\frac{2\pi^2s^2}{p_\alpha}\sum_{\ell\ne0}\ell_x^2
                         \frac{q_\ell}{(1-q_\ell)^2}>0 .
\]
在正弦与对数中展开到二阶。余项可用有限的指数加权四阶矩控制。

有质量时取完整场，\(\omega_k=\sqrt{m^2+|k|^2}\)，\(k=2\pi\ell/P\)。纯度趋于 1。主项为
\(\sum_\ell e^{-\tau\omega_k}(1-\cos(sk_x))\)。每个高次绕行再多出至少一个 \(e^{-\tau m}\)，而有效模数至多按体积的幂次增长。令 \(k=u/\sqrt{\tau}\)，动量格在该变量上趋密，\(\tau(\omega_k-m)\to |u|^2/(2m)\) 且 \(\tau(1-\cos(sk_x))\to s^2u_x^2/2\)。由 \(\tau(\omega_k-m)=\tau|k|^2/(m+\omega_k)\)，远尾可用高斯和指数衰减分段控制，格和遂收敛到三维高斯积分。常数为
\[
 C_m=\frac{s^2 m}{2\alpha}\left(\frac{m}{2\pi\alpha}\right)^{3/2}.
\]
在 \(s=m=1,\alpha=1/2\) 的例子，\(C_0=16.79181\)，\(C_m=0.1795871\)。在 \(P=512\) 数值求和的两个重标量分别为 16.79118、0.182496。两种自由谱给 \(-(\alpha P)^{-1}\log V\) 的确切极限分别为 0 与 \(m\)。这是对所选判据的正反对照。对实际 Wilson 场，相应的大盒衰减律仍需动力学估计。[公开格族上的同一个正量](mixed_paired_schedule.md) · [原 Wilson 作用](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L24-L87)

## 从一次空间加倍变成全序列的条件

令 \(D(P)=V(2P)/V(P)^2\)。以上两条渐近式在无质量场给 \(D(P)\sim P^2/(4C_0)\)，在有质量场给 \(D(P)\sim(\sqrt2/C_m)P^{-1/2}\)。它把一次可直接测量的体积比较与跨全部尺度的动力学假设联系起来。[Wilson 格上的一次同耦合比较](mixed_paired_expansion.md)

对任意理论，在实际体积序列取完固定空间的网格上极限，记 \(\bar V_i=\limsup_{a\to0}V(a,P_i)>0\)。若 \(r_i=P_{i+1}/P_i\)，且一组确定上界满足
\[
 \bar V_{i+1}\le C_i\bar V_i^{r_i},\qquad
 \sum_{i\ge0}\frac{\log^+ C_i}{P_{i+1}}<
                                  \frac{-\log\bar V_0}{P_0},
\]
则每个后继体积的 \(-\log\bar V_j/P_j\) 都至少为右端减去左端。这由逐项取对数并求和得到。对 \(P_i=2^iP_0\)，若 \(C_i\le C\,2^{i\gamma}\)、\(C\ge1,\gamma\ge0\)，一个明确种子条件是 \(C\,2^\gamma\bar V_0<1\)。半长圆 \(\alpha=1/2\) 的物理指数下端为 \(2[-\log(C\,2^\gamma\bar V_0)]/P_0\)。实际选定体积未必依次加倍，第一条公式可直接使用其原始体积比。有限盒的一次代价可以检验一个猜想的常数；整个体积序列上的代价上界仍需证明。

运行 `OPENBLAS_NUM_THREADS=1 python3 -B -m scalar.mixed_paired_massless_control` 可重建有限格表格和连续模态求和。
