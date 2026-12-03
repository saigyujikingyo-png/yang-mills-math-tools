# 对向三边路径的条件涨落与四钉上界

2026 年 12 月 3 日。以下是供交叉审阅的解析推导。普通各向同性四维 SU(2) Wilson，空间偶立方周期边长至少四，固定格先取时间真空。先在各方向周期至少四的有限格证明局部式，再沿原时间圆取极限。下文采用面半迹，β≥2。沿用[已更正的逆能量](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/0b9cc4e297febab8e51587053c1642ce55a87eb4/research/propagated-inner-arms-2026-12-03/scalar/shear_inverse_colour.md)、[径向试词](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/0b9cc4e297febab8e51587053c1642ce55a87eb4/research/propagated-inner-arms-2026-12-03/scalar/shear_radial_cap.md)与[基本面准入](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/0b9cc4e297febab8e51587053c1642ce55a87eb4/research/propagated-inner-arms-2026-12-03/scalar/shear_face_gate.md)。不使用撤回的原多仿射一阶全耦合界。

## 1　把同一个面的一次转动均分给其余三条边

在一条空间边 e 的某一空间面内，把另外三条边按与 e 同端点的方向取成 \(U_1,U_2,U_3\)，\(V=U_1U_2U_3\)，即面半迹为 \(u_e\cdot V\)。反向边用逆作坐标。固定这三边之外的所有链接，记条件均值为 m。取纯虚四元数 \(\xi\)，用变换前的前缀 \(p_i=U_1\cdots U_i,\ p_0=1\) 作变换
\[
 U_i(t)=p_{i-1}^{-1}\exp(t\xi/3)p_{i-1} U_i.
\]
三角变换逐边保 Haar。变换后的前缀是 \(\exp(it\xi/3)p_i\)，此处 i 是步数。共轭的轴不变，因此这是一参数流，导子记为 D。整条路径变成 \(\exp(t\xi)V\)，单边二阶导为 \(-|\xi|^2U_i/9\)。

三条参与转动的链接共同读一张面。除该面外，每张受影响的面只用其中一条边，合计另外九张空间面与六张时间面。给定外部，令 S 为 Wilson 密度的**对数**，\(Z_\xi=-DS\)。条件积分分部给
\[
 E Z_\xi=0,\quad E[(V-m)Z_\xi]=\xi m,\quad
 E Z_\xi^2=-E D^2 S=|\xi|^2 I,\qquad
 I=\beta E\left[P_\square+\tfrac19\sum_{\text{另十五面}}P_a\right].
\]
本式的期望都给定外部。取三条正交单位轴，Z 随轴线性，故三个得分的协方差为 \(I\,\mathrm{Id}_3\)。投影 V 的四个实坐标再相加得到
\[
 1-|m|^2\ge3|m|^2/I,\qquad |m|^2\le I/(3+I).
\]
若 I 为零，响应式已给 m 为零。设 p 为空间面的共同期望、eₜ 为时间面期望。由凹性及 \(e_t\le1\)，去掉外部条件后有
\[
 E|m|^2\le \frac{\bar I}{3+\bar I},\qquad
 \bar I=\beta(2p+2e_t/3).
\]

同一横向坐标朝正负两侧的三边路径记为 \(V_+,V_-\)。它们用到的两组链接不共面。固定两组以外的全部链接，包括中心边，两组在原作用下独立，刚才两组的条件均值分别不依赖另一组。这给出对向钉的统一上端
\[
 a=E(V_+\cdot V_-)\le1-D,\qquad
 D=\frac3{3+\beta(2p+2/3)}.                                      \tag{1}
\]
这里没有把不同横向坐标的两条路径当成独立。

## 2　沿中心边的方向读不同横向钉的符号

令中心边的方向为切片法向。相邻截面 X,Y 上从中心顶点朝邻点 i,j 的有向横边分别为 \(S_i,S_j\)，相应法向键是 \(U_i,U_j\)。写 \(W=S_j^{-1}S_i\)，则
\[
 V_i=S_i(X)U_iS_i(Y)^{-1},\qquad
 V_i\cdot V_j=W(X)\cdot[U_j W(Y)U_i^{-1}].
\]
期望非负。为说明端点的规范投影，先固定一层的法向键，把 Y 的顶点作相应规范变换。无投影核 \(T_0(X,Y)\) 是两侧半份片内磁权夹着各边 \(\exp(\beta x\cdot y)\) 的乘积。后者的逐次张量幂展开系数非负，所以 \(T_0\) 半正定。插入上述内积后，未投影的核是
\(\sum_{\alpha=0}^3 M_{W_\alpha}T_0 M_{W_\alpha}\)，仍半正定。共同顶点变换下 W 的两个端点同时左、右正交变换，故该和与规范平均投影 \(\Pi\) 交换。重新积掉法向键等于对这个和乘以 \(\Pi\)，也就是双端压缩。沿其余法向层取迹，得到两个半正定算子乘积的迹，因而非负。这一论证只用一次插入，普通周期末端的投影仍在。参照 [Lüscher 的正转移构造](https://bib-pubdb1.desy.de/record/396349)，这里给出所需开路插入的具体核。

## 3　重算期望成本

\(M=V_{\rm box}^{-1/2}\sum(P_{xz}-P_{yz})\)，每条边的有符号面系数和 \(s_e\) 分别为 \((2,-2,0)/\sqrt{V_{\rm box}}\)。高斯 \(U=X+\beta^{-1/2}Z\)，试词
\[
 A_\lambda=M(U)-\tfrac{\lambda}2\sum_e s_e(|U_e|^2-1-4/\beta),\qquad
 \mu=1-\tfrac3{2\beta},\quad w=68/157,\quad u_*=\max(w,\mu).
\]
用[单面正型下界](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/0b9cc4e297febab8e51587053c1642ce55a87eb4/research/propagated-inner-arms-2026-12-03/scalar/shear_four_link_midpoint.md)及[修正 Bessel 递推](https://dlmf.nist.gov/10.29)，有 \(p\ge u_*>3/8\)。取 \(\lambda=\beta v/(\beta+2)\)，其中 v 可以是 \(\mu\) 或 \(u_*\)。这里的 \(u_*\) 与外臂读数的投影系数无关。

记 \(\mathcal N_\lambda=E\operatorname{Var}(A_\lambda\mid X,Y)\)。高斯一阶代价乘 \(\beta^2\) 后，在 x、y 两方向相加至多 \(4\beta(1+a-4\lambda p+2\lambda^2)\)，其中 a 可统一取对向上界。z 方向的梯度为两对对向钉之差，跨方向四项都带负号，按第 2 节至多 \(4\beta(1+a)\)。同边二阶确实要付 \(16\lambda^2\)。不同边的二到四阶正好为 \(C(\beta)=48+128/\beta+128/\beta^2\)，沿用四元数四维槽计数。合并得
\[
 \beta^2\mathcal N_\lambda\le16\beta+C(\beta)
       -8\beta\left[2\lambda p-(1+2/\beta)\lambda^2+D\right].           \tag{2}
\]

在 \([2,6]\)，\(1/8\le\lambda\le\beta p/(\beta+2)\)。方括号前两项对该段 λ 单调不减，故至少 \(p/4-1/32>0\)。固定 p 时 \(\beta D\) 随 β 递增。令 \(x=13/3+4p\)，由 \(3/x\ge6/7-3x/49\) 得
\[
 \beta[\,\cdots\,]\ \ge\
 2(p/4-1/32+3/x)\ \ge\
 2[9/16+(p-3/8)/196]>9/8 .
\]
而 \(16\beta+C(\beta)\) 为凸函数，两端均不超过 176。故 (2) 严格小于 167。对 \(\beta\ge6\)，两把试词均沿用原径向界
\(136-98/(\beta+2)+92/\beta+128/\beta^2<167\)。
结合已校正的逆能量与两步损失，
\[
 \boxed{\beta^2 H_2(M)\le\beta^2\mathcal N_\lambda<167,\quad
       \mathcal Q(z)\ge\mathcal R(z)/334,\quad
       q/(1+q)\ge19/81181.}                                          \tag{3}
\]
中式要求字典有上述任一实际径向试词，\(H_2(M)=\langle M,(1-P^2)M\rangle\)。同一真空 \(h=4da\)，零动量 x、y 交换奇的非零 z，\(\mathcal R(z)=4d\beta^2|\langle z,(P^d-P^{d+2})M\rangle|^2/\|z\|^2\)。完整半步比值用原 \(q\ge19/(486\cdot167)\)，只针对原裸 M 的相对比较。原两档独立的 \(24/\beta\) 途径不动。没有把原多仿射试词成本套进 (3)。

## 4　不同传播阶的容量

令 \(z_j=P^{4dj}v,\ w_j=\sqrt{4d}(1-P^2)^{1/2}P^dz_j/\|z_j\|\)，取任意有限集合，Gram 为 G。由同一向量 \(\beta(1-P^2)^{1/2}M\) 的投影，
\(\sum \mathcal R_j\le167\|G\|_{\rm op}\)。若各行绝对值和至多 2，总数值预算至多 334。没有假设每个实际集合都满足该条件。

对固定系数面和加 \(b(Y)\) 为条件均值的任意高斯试词，按[全试词的切向下界](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/ce24f2185bbee935e5308f5d6a36eed7e40a930d/research/face-response-2026-12-03/math_tools/handoffs/2026-12-03/face-response/PROOF.md)，把整个试词投影到同一 M 后，总成本乘 \(\beta^2\) 严格大于 \(1203/25\)。显式径向试词还可计入其全部混合槽、同边二阶，以及一阶的径向和切向。取 \(s=1/(4+6\beta),\ c=3s/(3+12\beta)\)，得到
\[
 \beta^2 C_{\rm tot}\ge 48+128/\beta+128/\beta^2+16\lambda^2+
 8\beta(p-\lambda)^2+8\beta(2s+c)>66.
\]
径向用 x、y 两方向均值平方，切向用放开平行邻边后的协方差。两者正交。配方后中间两项至少 \(16\beta p^2/(\beta+2)\)，加 \(128/\beta\) 已大于 16，因为
\(128(\beta+2)+4(2\beta-3)^2-16\beta(\beta+2)=48\beta+292\)。
并且 \(16\beta s\ge2\)。若仅用未修正多仿射式，留下 \(48+128/\beta+8\beta\mu^2=24+146/\beta+8\beta>92\) 已足够。

| 在同一格各自单付 1/4 的试词类 | 必需的 ℛ | 满足上述行和的集合里最多可通过的阶数 |
|---|---:|---:|
| 任意上述均值的高斯试词 | >12.03 | 27 |
| 指定径向延拓，面系数共用同一 λ | >16.5 | 20 |
| 未修正多仿射 | >23 | 14 |

表中阶数指可通过的**个数**，没有限制最后一次通过的位置。改变条件均值的跨片试词、原整桥等不受此限制。未证实际统一正门槛。

[三边旋转](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/cut-arm-average-2026-12-03/research/cut-arm-average-2026-12-03/math_tools/handoffs/2026-12-03/cut-arm-average/radial.py)核 256 项有理导数与 1926 项参数点。[邻接与开路](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/cut-arm-average-2026-12-03/research/cut-arm-average-2026-12-03/math_tools/handoffs/2026-12-03/cut-arm-average/geometry.py)在两种周期检查共面关系及 729 组精确四元数恒等式。参数点只作回归，全区间靠上面的解析证明。Lean 所验为标量环等式及整数比较。
