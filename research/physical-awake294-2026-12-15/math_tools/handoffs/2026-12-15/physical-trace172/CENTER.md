# 随场中心的方向费用与原匹配的充分份数

2026-12-17。TT27–36。沿 [RT1–7](../physical-return171/MATCH.md)、[RT8–18](../physical-return171/FLOW.md)、[RT19–31](../physical-return171/RETURN.md)。下文 \(m\) 用于原单份辅助扩散，\(k\) 是实际原匹配轮数。只取一份被测场 \(U\)，另有 \(N=n-1\) 份既有储备，\(n\) 为偶数，\(B=NV/256\)。\(v=Jh=h(U)-h(Z_1)\)，\(h\) 只读空间边且逐场列范数至多一。原核在每一对取相同固定整色 \(C\)，同名边不移位。\(\mathcal D_k(v)=\langle v,(I-T_n^k)v\rangle\)。

## 1　密度参数可以动，但要给导数记账

令 \(s(U)\) 是光滑实函数，\(|s|\le C_0\sqrt B\)，每个指定被测指标列 \(I\) 有 \(|D^I s|\le C_I\sqrt B\)（只需 RT27 中的固定字长）。\(\phi_s\) 为 RT12 的储备密度；该范围内充分大的格上满足流的支撑条件。\(R_{\rm res}\) 为 RT10 的储备速度，与前页 Green 矩阵分开。\(W\) 为被测一形式，\(A=f^\top W,\ f=DY\)。对标量或逐列函数 \(w\) 定义
\[
 \mathcal L_s w=\phi_s\{W^\top D_U w - A R_{\rm res} w\},
 \qquad Z_s=(f-D s)^\top W .
\]
按列相乘后合计。\(R_{\rm res}\sum\beta S(Z_r)=1\) 在所用支撑上成立，所以花括号的各方向保持真总作用。其伴随为
\[
 \boxed{\quad \mathcal L_s^*1=\phi_s\delta W+Z_s\partial_s\phi_s ,
             \qquad \delta=D^*_\rho.\quad}                       \tag{TT27}
\]
被测导数给 \(-D s\cdot W\) 乘密度参数导数，储备散度给 \(+A\partial_s\phi_s\)，用 RT12。故若 \(s=Y-F\)，余差恰为 \(D F\cdot W\)。与 \(v\) 配对时，第二项为零，因 \(\int\phi_s=1\) 且储备流不动空间边，\(\int h(Z_1)\phi_s\) 与参数无关。第一项的储备常列由 \(\mathbb E\delta W=0\) 消掉。因此
\[
                 \langle v,\mathcal L_s^*1\rangle
                         =\langle h,\delta W\rangle .             \tag{TT28}
\]

用 RT19 的无权记号
\(\mathcal N_0(W)=\sum_{j\le d}\|D^jW\|^2\)，
\(\mathcal G_0(W)\) 只取非零格动量，并置 \(L_s(W)=\mathcal N_0(W)+\mathcal G_0(W)/N\)。当 \(N>1\) 时再要求下式 TT30，\(N=1\) 时无需此条件。则有
\[
 |\langle w,\mathcal L_s^*1\rangle|^2
         \le C\langle w,\mathscr H w\rangle L_s(W),              \tag{TT29}
\]
其中 \(N>1\) 时 \(\mathscr H\) 是 RT1 的匹配亏损和，\(N=1\) 时改用 [SH5](../physical-shell169/DUAL.md) 的亏投影和。两者都有
\(\mathcal D_k(v)\asymp\inf_w(\|v-w\|^2+k\langle w,\mathscr H w\rangle)\)，极小列的逐场范数至多 \(\|v\|_\infty\)。对 SH5 是因为有限个亏投影和的预解式也是条件平均凸组合的几何级数。

核对 TT29。按 RT24–29 切分方向；这里用同一个 \(A\)，不能把 \(A\) 换成 \((D s)^\top W\)。各指定导数的储备矩由 RT14、链式法则和上面的 \(D^I s\) 条件给常数上端。被测显式力用无权 SH12，故 RT30 无额外权导数。\(N=1\) 直接用 RT27 和 SH5，辅助字微分到粗格流时仍用 RT30 次行。\(N>1\) 时 RT28 还用到所选对的全部一阶导数。储备一阶导数按 RT14，作用于被测变量的仅 RT31 第一行。该行的速度系数 \(W_i(D_i-f_iR_{r,x(i)})\) 含一个 \(f_i W_i\)，故若所有被测导数打在密度上，直接的平方估计会出现
\(B^{-1}\sum_i\mathbb E |D s|^2 |f_i W_i|^2\)。
需核对此项而不把全场力当作有界常量。对每个 \(i\) 用 SH12 于 \((D s)W_i\)，一般还要付 \(D_i D s\) 与 \(D_iW_i\)。当 \(N>1\) 时使用的额外条件是
\[
                         |D s|^2\le C B
                     \quad\text{逐场成立}.              \tag{TT30}
\]
此时直接用 \(\sum_i\|f_i W_i\|^2\le C\mathcal N_0(W)\)，已够。其余行只在储备内微分，用 RT26 和 RT31 原合计即可。对 \(N=1\) 不需 TT30。

## 2　两个可分开选择的时间

取 [RT32](../physical-return171/TIME.md) 的 \(W=W_m,\ Q_m=\sqrt m\langle h,\delta W_m\rangle\)，则 \(m\|\delta W_m\|^2+\mathcal N_0(W_m)\le C\)。把 \(Z_s=Z_2+Z_1\) 在被测场上任意分开，后者只按一范收费。由 TT27–30、RT14 和极小列的有界性，
\[
 \boxed{\quad
 \mathcal D_k(Jh)\ge c\,
 \frac{[Q_m-C\sqrt{m/B}\,\|Z_1\|_1]_+^2}
 {1+(m/B)\|Z_2\|^2+(m/k)(1+\mathcal G_0(W_m)/N)} .
 \quad}                                                         \tag{TT31}
\]
确实 TT28 配对写成 \(v-w\) 与 \(w\) 两部分。第一部分的 \(\phi_s\delta W\) 与 \(\partial_s\phi_s Z_2\) 分别付 \(C/\sqrt m\) 和 \(C\|Z_2\|/\sqrt B\) 乘 \(\|v-w\|\)，余项直接用一范。第二部分用 TT29。乘 \(\sqrt m\) 后平方。没有改动真实轨道的时长、外部边或系综。

**一种不需要微分慢中心的选择。** 令 \(s=0\)，等价于随场中心取 \(F=Y\)，保留整份 \(Z_2=f^\top W\)。由 [TT21](PHASE.md) 对点规不变 \(h\) 及其时长范围，
\[
 \boxed{\qquad
 \mathcal D_k(Jh)\ge
 \frac{c Q_m^2}{1+m d_*/N+(m/k)(1+L^2 d_*/N)},
       \qquad d_*=\beta^{-3/2}.
 \qquad}                                                        \tag{TT32}
\]
这里 \(k\ge1\) 任意。零动量项 \(m d_*/N\) 没有随 \(k\) 增大而消失。这个区别决定了 TT32 对固定两份的意义。

## 3　真正使用慢分量作为中心

以下给独立的 TT31 用法，不依赖 TT21 的零动量估计。取
\[
 F_t=e^{-tH_0}Y,\quad t=\sqrt\beta\ \text{或}\ \beta^{3/4},
 \qquad s=\sqrt B\,\vartheta((Y-F_t)/\sqrt B).
\]
固定光滑 \(\vartheta\) 在 \([-1,1]\) 等于恒等，在 \(|x|\ge2\) 各自为常数，\(|\vartheta'|\le C\)。参数从未超出 \(C\sqrt B\)。有
\[
 Z_s=(1-\vartheta') f^\top W+\vartheta'(D F_t)^\top W,\quad
 \frac{\|D F_t\|^2}V\le C d_t,\quad
 \Pr(|Y-F_t|>\sqrt B)\le C(1+t d_*)/N,\quad
 d_t=t^{-2}+d_* .                                                \tag{TT33}
\]
后两项由 TT20 和 \(\|D Y\|^2\le CV\) 给出。特别由谱演算
\[
 \frac1V\|(1-e^{-tH_0})Y\|^2\le
 \frac2V\int_0^{t/2}\|D e^{-sH_0}Y\|^2 ds\le C(1+t d_*).
\]
\(|f|^2\le CY\)，\(Y>AV\) 时用 SH34 指数尾，故 \(\|W\|\le C\) 下
\[
 B^{-1/2}\|Z_s\|_1
 \le C N^{-1/2}\left(\sqrt{d_t}+\sqrt{(1+t d_*)/N}+e^{-cV}\right).       \tag{TT34}
\]
这一行明确支付中心导数和饱和带外的原力。

检查微分条件。用有序右架，\(H_0=-\sum_iD_i^2+\sum_i f_iD_i\)。各球无权 Laplace 与右架对易；\([D_i,\sum f_jD_j]\) 的系数只在固定邻域，受 \(D_i f_j\) 或 \(O(\beta^{-1/2}) f_j\) 控制。各系数的固定阶缩放导数同样有界。反复交换中，对每个给定字新增项数只依字长，至多原阶且至少一阶。热流的最大原理或 Duhamel 式后对所有指定字的上确界用 Gronwall，得
\[
 \sup_{1\le |I|\le d'}\|D^I F_t\|_\infty
          \le C_{d'}\sqrt\beta e^{C_{d'}t}.                      \tag{TT35}
\]
初始字直接微分 \(Y\) 即有此界。由于 \(t=o(\log L)\)，除 \(\sqrt B\) 后趋零，故指定字的链式条件成立。\(N>1\) 的 TT30 在 \(N\ge C\beta e^{C t}\) 时由一阶式求和成立。以下充分份数自动满足此额外计算条件，因 \(m\ge L^2\)。没有把平均导数上端当成逐场上端。

取 \(Z_1=Z_s,\ k=m\)。若 \(N\ge C_1 m d_t\)，则 TT34 乘 \(\sqrt m\) 可压到任意固定小常数，用了 \((1+t d_*)/(m d_t^2)=o(1)\)。非零动量用 TT21；若只用 [RT138](../physical-return171/PHASE.md)，须另加 \(C L^2(1+\log\beta)/\beta\)。所以原来的 \(t=\sqrt\beta\) 只给 \(m/\beta\) 的时间项，增至 \(\beta^{3/4}\) 后才到 \(m d_*\)。两种中心做法都没有要求总作用在指定裸点的比热有界。

## 4　真号

取共同输入的真片硬号 \(h=e_A\)，\(m=m_A\)。由 [DK15](../physical-dirac170/SHELL.md) 和 [RT83–95](../physical-return171/SMOOTH.md)，\(m\gtrsim X L^2\log X\)，\(m\le e^{C\sqrt\beta L^3}\)，\(Q_m\ge1/8-o(1)\)。若号只以等价类给出，取点规不变的可测代表。按 [SH6](../physical-shell169/DUAL.md) 的同一首末两号核算，TT32 给
\[
 \boxed{\qquad
 1-\Gamma_{m_A}^{(n)}\ \ge\ c\mathcal D_{m_A}(Jh)
               \ \ge\ \frac{c'}{1+m_A/(N\beta^{3/2})}.
 \qquad}                                                        \tag{TT36}
\]
TT33–35 独立给出 \(N\ge C m_A/\beta^{3/2}\) 的固定正下端。另取 [RT36](../physical-return171/TIME.md) 的 \(C V\) 或另用 DA1 的 RT39 时，充分份数可择小。\(N\) 取不小于门槛的奇数。这里 \(N=1\) 逐字是原式（29）；TT36 只给该处的定量小下端，尚不能声称固定正下端。
