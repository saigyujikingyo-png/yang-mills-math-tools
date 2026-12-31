# 最短横周的对数条件

2026-12-30。以下是对 [Curve U1](Curve.md) 的另一步推导。原证明的核查及适用对象见[核查稿](Audit.md)。记 \(H=1+\log\beta\)，按实际长度排列三横周 \(n=n_0\le n_1\le n_2\)。每个固定 \(\lambda\in[1/18,9/34]\) 及固定 \(c>0\) 下，取 \(n_1\ge c\beta^\lambda,\ N\to\infty\)。U1 的最短长度条件可换成
\[
             \boxed{\qquad \frac{n}{\beta^{\theta(\lambda)}
                     H^{\rho(\lambda)}}\longrightarrow\infty.\qquad}       \tag{1}
\]

| \(\lambda\) | \(\theta\) | \(\rho\) |
|---|---:|---:|
| \(1/18\) | \(1/18\) | \(7/18\) |
| \(1/18<\lambda<11/62\) | \((1-\lambda)/17\) | \(7/17\) |
| \(11/62\) | \(3/62\) | \(7/29\) |
| \(11/62<\lambda<9/34\) | \((2-5\lambda)/23\) | \(5/23\) |
| \(9/34\) | \(1/34\) | \(5/17\) |

末行还允许 \(n_1\ge c\beta^{9/34}H^{-6/17}\)。首行只用 \(n_1\ge n\)。所有行给原四维纯基本表示 \(SU(2)\) 周期 Wilson 律、固定借道宽度、预定双表、\(k\le N\) 的 [SP1](../physical-sequence305/Sparse.md) 及相同假设下的密度和容量推论。以下只证明普通原圆所需的尺度替换。表中对数幂是充分值，未证明最小性。特别未证明 \(n\asymp\beta^{1/34}\)。

## 1　共同选择

取 \(N/\beta\to\infty\) 的子列，因而最终 \(N\ge\beta\)。其余按 [Support §4](../physical-liftclock306/Support.md) 的固定短段三角及子列原理。设 \(\nu=\log n/\log\beta\)。当 \(\nu>1/17\) 时，直接在该子列用 [Wide W1](Wide.md)，因为 \(1/17>1/18\)。以下 \(\nu\le1/17\)，除一次处理的较长子列外都用实际 \(n\)。取 \(1\ll U\le H\)，下文逐段指定，双小于号均表示比值趋零。令
\[
 \varepsilon=\beta^{-1/2},\quad
 s=\sqrt\beta\, n^{-4} U^{1/2},\quad
 e=\varepsilon H^{1/2}U^{1/4},\quad D=r,\qquad
 p_r=\min(p,r),\quad
 d=\varepsilon H^{3/2}U^{1/2}r/\sqrt{n p_r}.                 \tag{2}
\]
其中 \(p\le n_1\) 为第二短轴下界，且在使用范围 \(p\ge n\)。整数长度取整只影响常数。各段 \(r/n\) 都按正幂增长，故 [Rect R12](Rect.md) 给 \(d_0\le C e r/\sqrt{n p_r}\)，含其中的对数项。于是 \(Hd_0/d\lesssim U^{-1/4}\)。只要 \(rd,sd=o(1)\)，[Strip S4](Strip.md) 中的 \(r k H\) 和带内振幅条件 \(s e r/\sqrt{n p_r}\) 也成立。S4 剩余的逆谱条件在下文核对。

[Magnetic §3](Magnetic.md) 原来为方便取 \(\beta e^2\) 有正幂下界。这里改为 \(\beta e^2=H\sqrt U\)。R10 的尾乘任何固定多项式后仍至多 \(C\exp(-c' H\sqrt U)\)，由删面前的体积 Markov 保留至少一半带源质量。单个闭带的并界亦然。因只在中心用 [Log Z2–6](../physical-liftclock306/Log.md) 的局部乘子，余项按距离环求和，整个构造不需另一个正幂截断。\(1/e,1/d,1/\alpha\) 仍是多项式所控，平坦小图仍用 \(\alpha=H\sqrt{B/\beta}\)。

[Second E17](../physical-liftclock306/Second.md) 在固定面取旋度后，矩阵项除以 \(\varepsilon\) 恰由
\[
                   \frac1{s n^4\varepsilon}=U^{-1/2}          \tag{3}
\]
控制。它只在 E23 的一次固定面收缩出现，不乘 \(\log R\)。该处另有换框项 \(O(n^{-3}\log(2R))\)。下面需要 E3 为 \(o_{L^j}(\varepsilon)\)，\(j<\infty\) 固定，拼合不需要这个小量按正幂趋零。

## 2　平方磁源段

设 \(11/62\le\lambda\le9/34\)，取 \(p=c\beta^\lambda\)，末行可再乘 \(H^{-6/17}\)。令
\[
 \begin{aligned}
 U&=\min\left\{H,\,
 (n^{34}/(\beta H^{10}))^{1/34},\,
 (n^{23}p^5/(\beta^2 H^5))^{1/23},\,
 (n^{29}p^9/(\beta^3 H^7))^{1/29}\right\},\\
 A&=\beta H/n^7,\qquad
 r_0=\max\{A^{1/3},A/p^2\},\qquad r=r_0 U^2,\qquad R=\beta^{3/25}.
 \end{aligned}                                                 \tag{4}
\]
由 (1)，三项比值都趋无穷。具体地，\(34\theta\ge1,\ 23\theta+5\lambda=2,\ 29\theta+9\lambda\ge3\)。第一项只在右端取等，第三项只在左端取等，故各给 \(10/34,7/29\) 的对数要求。右端若降低 \(p\) 的对数幂，第二项中 \(23(5/17)-5(6/17)=5\) 仍够。

在 [Curve U6](Curve.md) 用 \(v(r)\ge n p_r^2 r\)。由 \(r_0\min(p,r_0)^2=A\)，有
\[
 n^2s^2H/v(r)\le A U/(r p_r^2)\le U^{-1}.
\]
把 \(p_r\) 暂换成较小的 \(p_{r_0}\)，在 \(p\ge A^{1/3}\) 和 \(p<A^{1/3}\) 两种情形分别代入，得
\[
 \begin{aligned}
 (sd)^2
 &\le U^6 \max\left\{(\beta H^{10}/n^{34})^{1/3},
                         \beta^2 H^5/(n^{23}p^5)\right\}=o(1),\\
 (rd)^2
 &\le U^9\max\left\{H^4/n^8,\ \beta^3 H^7/(n^{29}p^9)\right\}=o(1).
 \end{aligned}                                                 \tag{5}
\]
例如第一行右端的两项分别至多 \(U^{6-34/3},U^{6-23}\)。第二行第一项按严格负幂趋零。由 [Magnetic C3–6](Magnetic.md) 的单绕数及 U6 的实际体积，单列两项坏事件概率分别至多 \(C\exp[-c H\sqrt U]\) 和 \(\exp[-c H U]\)。这就给 E12 所需的唯一短轴伴随上端。\(s\) 可以超过 \(r\)，(5) 两行已分别核对。

说明其余不等式为何仍有正幂余量。略去 \(H\) 的有界幂，有
\[
 z=[s]=1/2-4\nu,\quad h=[r]=\max((1-7\nu)/3,1-7\nu-2\lambda),
 \quad 10/51\le h\le19/62,\quad z\ge9/34 .
\]
其中方括号为 \(\beta\) 的指数。故 \(n\ll R\ll p,r,s\)，且 \(h<\nu+2\min(h,\lambda)\) 保证 \(B\lesssim H\)。保留实际 \(v=v(r)\)、\(vJ=Hr^4\)，则
\[
 [vB^2/\beta]\le 1/17+57/62-1<0,\qquad
 [v d^2 B J/\beta]\le -2+6h-\nu-\min(h,\lambda)<0.
\]
\(JH/\beta\)、\(r^2B/\beta\)、\(\beta v/L\)、\(n^4/\beta\) 也有严格余量。投影处 E7 与 E24 的原边重数只有 \(O(Q)\)，\(Q=1+R/n\)。E9、E14、E21 用 C7–9，E22 用 T14。令 \(T=R^{-2}\sqrt Q\)，则 \([T^2/(R\varepsilon)]\le1/50-1/34<0\)，\([\varepsilon R^2/T]\le -1/2+21/50+1/34<0\)。\(R/n^5=o(1)\)，(3) 外的全部投影误差仍有正幂余量。故 E3 成立。

## 3　多绕数段

设 \(1/18<\lambda<11/62\)，只处理
\(\nu\le1/18+(\lambda-1/18)/48\)，更大子列统一用 W1。取
\[
 p=c\beta^\lambda,\quad
 U=\min\{H,(n^{17}p/(\beta H^7))^{1/17}\},\quad r=sHU,\qquad
 [R]=a=3\theta-(\lambda-1/18)/4-(\nu-\theta)/4 .              \tag{6}
\]
于是 \(U\to\infty,\ n\ll p\ll r\)，且
\[
                      (rd)^2=\beta H^7 U^7/(n^{17}p)\le U^{-10}. \tag{7}
\]
\(r/s=H U\) 同时用于 \(v(r)/v(s)\) 与 \(v(D)/v(s)\) 的下界。对每根 \(M\le10R+10\) 的目标圈单独取源，矩形宽向始终选非目标轴。因 \(M\min(N_j,r)\ge n p\)，任意非目标轴 \(j\) 的原圈平移由 R10、R13 给出所需 \(o(M/s)\) 振幅。S12 的排序费用略去对数后乘 \(v\) 的幂上端为 \(4h-z-1=3h-1<0\)，其中 \(h=z=1/2-4\nu\)。故每一单列尾为 \(C\exp(-cH\sqrt U)\) 量级，足够任意固定阶矩。

现在 \([v]\le\nu+3h\)，由实际最短周期取上端，\([v]\ge\nu+2\lambda+h\)。用 \(B\le C H r,\ v B^2\lesssim H^2(v+r^4/v)\)，[Strip S11](Strip.md) 及分母费用均按负幂趋零。投影按 \(Q=1+R/n,\ Q'=1+R/p,\ T=R^{-2}\sqrt Q Q'\) 计算。把 U3 中 \(w\) 置零，\(a-\lambda\) 两侧分开。除 (3) 外，E7–25 的幂均严格负，余量可依固定 \(\lambda\) 而变。确切核对见 §6。

## 4　三横轴同一保底值

当 \(\lambda=1/18\)，取 \(p=n\)，\(1/18\le\nu\le1/17\)，改为
\[
 U=\min\{H,V\},\quad V=n/(\beta^{1/18} H^{7/18}),\quad
 r=sHU,\qquad R=\beta^{1/4}n^{-3/2}U^{1/8}.
\]
(7) 仍真，\(n\ll R\ll s\)，上一节的高频条件仍有余量。\(T=R^{-2}Q^{3/2}\) 时
\[
 T^2/(R\varepsilon)\lesssim U^{-1/4},\qquad QR/s\lesssim U^{-1/4}.
\]
第二个量不能再乘 \(H\)。在 E21 前两组导数中用 [Local V3–4](Local.md)，第 \(t\) 个二幂尺度的权至多 \(C(1+t/n)(\mu+R/s)\)。其和至多 \(C Q(\mu+R/s)\)，因为 \(R/n\) 一致有正幂下界。该处的条件一次投影须先提取确定标量系数。E21 第三组用 T14。其余含零幂的量为
\[
 \begin{aligned}
 \varepsilon R^2/T&\lesssim H^{-7/8} U^{-31/16},&
 RT&\lesssim H^{-7/8} U^{-35/16},\\
 R/n^3&\le H^{-7/4} U^{-35/8},&
 \varepsilon R^3&\le H^{-7/4} U^{-33/8}.
 \end{aligned}
\]
均由 \(n=\beta^{1/18}H^{7/18}V,\ V\ge U\) 代入。\(Q\mu\) 中仅 \(Qn^{-2}\lesssim R/n^3\) 要此计算。E17 换框项为 \(O(n^{-3}\log R)\)。E25 仍有 \(R(n^{-5}+\varepsilon)\to0\)。E3 得证。

## 5　反向检查对数幂

固定这组估计方式，按 R12 的上端 \(d_0=C e(\log(2+r)+r/\sqrt{n p_r})\) 整体代入 S4，以 \(\beta e^2\gtrsim H\) 支付盒内并界，以 \(1/(s n^4)=o(\varepsilon)\) 支付 E17 的绝对值。这样要求
\[
 d\gg\beta^{-1/2}H^{3/2} r/\sqrt{n p_r},\qquad
 s\gg\beta^{1/2}n^{-4}.
\]
在平方源段，由 \(v(r)\le n r^3\)、U6 和 \(p_r\le r\) 得
\[
 n s^2 H\ll r^3,\qquad s^2 r H^3\ll\beta n .
\]
消去 \(r\) 给 \(s^8 H^{10}\ll\beta^3 n^2\)，故必须 \(n^{34}\gg\beta H^{10}\)。这解释了右端恰有 \(5/17\) 的对数幂。若取允许的两条较长横轴等长 \(n_1=n_2=p\)（取整略），则 \(v(r)\le n p^2r,\ p_r\le p\)。U6 与 \(sd,rd=o(1)\) 还要求
\[
 n s^2 H\ll p^2 r,\qquad
 s^2 r^2 H^3\ll\beta n p,\qquad r^4 H^3\ll\beta n p.
\]
把第一式给的 \(r\) 下端分别代入第二、三式，得 \(n^{23}p^5\gg\beta^2 H^5\) 和 \(n^{29}p^9\gg\beta^3 H^7\)。这正是 (4) 的其余条件。

在多绕数段，临界幂附近允许 \(n_1=n_2=p\ll s\)，首行可取 \(p=n\)。此时 \(v(r)/v(s)=r/s\)，压强需 \(r\gg sH\)。配合 \(r^4 H^3\ll\beta n p\) 和 E17 得 \(n^{17}p\gg\beta H^7\)。这给 (6) 及 §4 中相应的两种对数幂。以上反查只约束指定的逐项估计方式，不构成对原 Wilson 结论的必要条件。

## 6　复算和逻辑边界

从本目录运行下式。脚本只用标准库，不读外部文件。

~~~sh
python3 -IB powers.py
~~~

它在 \((\lambda,\nu)\) 平面列举约束直线和全部分段线的交点，两支分别每点检查 61、62 个量。除了 \(a=\lambda\)，平方源侧额外纳入 \(h_1=h_2,\ h_i=\lambda\)，其中 \(h_i\) 是截断长度的两个候选指数。把 U1 的原证明和 \(w=0\) 的新预算分开。新预算中，包含零幂的项由 (2)–(7) 和 §4 逐项支付。\(\lambda=1/18\) 的单独取法在 \(\nu\) 两端另验。端点之间只用仿射性及有限个上端。程序不验证 Wilson 积分或任意增长矩阶。采用新预算时，不能整体引用旧的 E3 上端后把 \(w\) 置零，或把 \(O(U^{-1/2})\) 再乘一次对数。最短长度达到 (1) 的分母且比值有界时，这里未给结论。
