# 有限热圆的正部、次数与常数投影

对照 [d14ffbd3](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d14ffbd32fed3f8ed51866ab69dd1009e35f17cc/research/propagated-inner-arms-2026-12-03/math_tools/handoffs/2026-12-03/star-deletion/THERMAL.md)。固定普通四维各向同性 SU(2) Wilson，偶空间立方边长至少四，偶时间圆至少四层。取 \(M=V^{-1/2}\sum(P_{xz}-P_{yz})\)，\(Q=M(X)M(Y)\)，X、Y 是切口的相邻片。\(W_0=E M^2,\ W_1=E Q,\ A_D=E[Qq_D]\)。除另行标注，期望按原作用。全页只针对裸 M 的一步。

## 1　上游复核和三种不同的量

在本切口和对径处各插入一份[正高斯中点](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d14ffbd32fed3f8ed51866ab69dd1009e35f17cc/research/propagated-inner-arms-2026-12-03/scalar/mixed_gaussian_midpoint.md)，两片边界通过独立 Haar 标架进入同一坐标。给定两个中点，半圆独立同律。若试词用近中点和另一臂首片、逆热均值为 \(g(X)\)，噪声二矩为 N，则 Cauchy 给
\[
 W_1\ge (E[M g])^2/(E g^2+N).
\]
取 g=M，得到 \(W_1\ge W_0^2/(W_0+N)\)。只给定一个中点时，另半圈仍会相关。对符号不定的 Q 有
\[
 Q_+\le(M(X)+M(Y))^2/4,\qquad
 E Q_+/W_1\le 1+N/(2W_0),\quad E|Q|/W_1\le1+N/W_0 .
\]
若把两个场态的 Q 权取 \(2,-1\)，条件成功率取 \(1/2,3/4\)，反射后的 Bernoulli 律完全合法，但成功率只有 1/4。不能在 Q 上直接乘最坏条件概率。

令 \(z(x)=2 I_1(x)/x,\ j(x)=e^{-x}z(x)\)。中心时间键条件积分后，零次原权为 \(p_0=1/z(r)\)，\(r\le6\beta\)。六条边均为平凡电表示的概率在原 M 与恒等词两种反射律下分别为
\[
 p_M=z(\beta)^6 A_0/W_1,\qquad p_1=z(\beta)^6 E p_0.
\]
删星后 \(W'_1/W_1=p_M/p_1\)。此处 \(p_1\le1\)，因为常数投影在归一化电卷积以下。逐构型的 \(z(\beta)^6p_0\) 可以大于一。上游 \(A_{12}/W_1,A_{14}/W_1\) 保持原分母。在最高权 l 上，未归一化次数 n 的系数等于
\[
 [\binom n j-\binom n{j-1}]/[2^n(l+1)n!]
 =1/[2^n j!(j+l+1)!],\qquad j=(n-l)/2\in\mathbb N_0 .
\]
由 SU(2) 基本表示的逐次张量积即得。这里面变量取半迹，所以每次都要除以 2。固定次数将 l 提高 2，系数比 \(j/(j+l+2)\) 单调上升。星心要求奇标签边数为偶数，两个 l=1 的卷积相对两个 l=0 的同偶次数 \(2n\) 系数比为 \(n/(n+3)\)。因此六根平凡表示给最高截断概率。独立代码核了 1755 个系数对和 65 个奇对卷积。原 12 项数值端点全部复出。

## 2　加紧单色下端及高斯成本

置 \(R=6\beta,\ s=(1-3/(2R))/R,\ h=1/(\sqrt{4R^2+25}-2)\)，只在两档计算。给定外场的单位边 U 的密度为球面上的 \(\exp(rt)\)，\(t=U\cdot n,\ r\le R\)。每个横向方差为 \(\sigma=E(1-t^2)/3=I_2(r)/(r I_1(r))\)，零场取连续值。因 \(|t|\) 的倾斜为 cosh，\(\sigma\) 随 r 不增，再用 Gamma 比较得 \(\sigma\ge s\)。

轴向用带权球面生成元作用在 t 上的负值 \(Z=3t-r(1-t^2)\)。有 \(E Z=0,\ E[tZ]=E(1-t^2)\)，
\[
 E Z^2=E[(3+2rt)(1-t^2)].
\]
以 \(1-t^2\) 倾斜后，轴坐标是六维单位球面的一维边际，其均值 a 满足 \(1-a^2\ge5a/r\)，由积分分部及方差非负。故 \(3+2ra\le\sqrt{4R^2+25}-2\)。轴向方差至少 \(3h\sigma\)，也是 \(hE(1-t^2)\)。横向由 \(\sigma\ge s>h\) 有 \(\sigma\ge h(1-\sigma)\)。所以 \(\operatorname{Cov}(U)\ge h E\Pi_U\)，任意三维投影的协方差迹至少 \(2s+3hs\)。

沿[同一 z 色的单边证明](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d14ffbd32fed3f8ed51866ab69dd1009e35f17cc/research/propagated-inner-arms-2026-12-03/scalar/shear_inverse_colour.md)，每面恰一根活动边，固定真实中央边后放开平行邻边，不共面，分别贡献上述投影迹。故
\(W_0\ge L=2h(2s+3hs)\)。这个下端在只删电面的热圆上也成立，条件场强只会减小。若 M 仅留下 m 张原面，仍用 \(1/\sqrt V\) 归一，该等时二矩下端为 \(Lm/(2V)\)。

在原均匀热圆取 \(p_*=I_2(\beta)/I_1(\beta),\ \lambda=\beta p_*/(\beta+2)\)。沿[对向钉三边旋转](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/5f452cbd09e4611cd508078fd3759f7bd581e51e/research/cut-arm-average-2026-12-03/math_tools/handoffs/2026-12-03/cut-arm-average/RADIAL.md)的有限热圆推导，同边二阶完整支付。实际 p 满足 \(p\ge p_*\)，且 \(2\lambda>6\beta/[3+\beta(2p_*+2/3)]^2\)。因此在该式 (2) 对 p 取最小端，得到
\[
 \beta^2N\le F=16\beta+48+128/\beta+128/\beta^2
 -8\beta\left[\lambda p_*+\frac{3}{3+\beta(2p_*+2/3)}\right].
\]
有理脚本以 \(p_*\) 的严格下包取代 \(p_*\)，连同 λ 一起选择，仅用于 W₁ 证明。得到的 \(C=1+F/(2L\beta^2)\) 两档小于 1390.756603 和 1334.503997。未借用时间真空的两步能量等式。

## 3　把保留次数的下尾全部用上

在棋盘的 \(m=V/2\) 个中心上，原反射正分解给保留星数 S。\(E_M S=m A_D/W_1\)，各星无需独立。原场给定未选边后，各星的独立条件权不小于 \(\rho=\Pr(2J_{6\beta}\le D)\)。对任意衰减非负函数 h，展开多线性概率，用 Q 的正部和同一组均匀随机数耦合给
\[
 E_M h(S)\le C E h(B),\quad B\sim{\rm Bin}(m,\rho).
\]
对 \(h(s)=(k-s)_+\)，有
\[
 \boxed{A_D/W_1\ge\max_k [k-C E(k-B)_+]/m .}                        \tag{1}
\]
相邻差为 \(1-C\Pr(B\le k)\)，只需整数 k。也可在更大盒中只选 m 个中心，所以每个下端向更大体积有效。下表直接用保守的二项分布有理包围。分位数变分的背景见 [Rockafellar–Uryasev](https://www.sciencedirect.com/science/article/pii/S0378426602002716)，本例证明只用上面的正部比较。

| β | D | V 下限 | k | 原下端 | 新下端 |
|---|---:|---:|---:|---:|---:|
| 2.299188 | 12 | 64 | 10 | .248231468 | .289957650827 |
| 2.510363 | 14 | 64 | 12 | .316405305 | .358988447357 |
| 2.299188 | 12 | 216 | 47 | .402316455 | .425057308439 |
| 2.510363 | 14 | 216 | 55 | .472773962 | .496251544257 |

## 4　零次可用大于一的原权系数

取 \(p=1/z(6\beta)\) 的下包，\(\tau=2/(1+p)\)，\(u=\tau/z(\beta)^6\in(0,1)\)。现在 S₀ **计真正六边平凡投影**。在该反射律中
\[
 (1-u)^{m p_M}\le E_M(1-u)^{S_0}
   =E[Q\prod_i(1-\tau p_{0,i})]/W_1
   \le (2C-1)(1-\tau p)^m .
\]
最后一步取绝对值，因为 \(1-\tau p_{0,i}\) 可以为负，而在 \([p,1]\) 上两端绝对值相等。这里用 \(2C-1\)，不可再只付 C。由 \(p_1\le1\) 得
\[
 W'_1/W_1\ge p_M\ge
 \frac{-\log(1-\tau p)-\log(2C-1)/m}{-\log(1-\tau/z(\beta)^6)} .       \tag{2}
\]

| β | V 下限 | 原重新归一下端 | (2) 下端 |
|---|---:|---:|---:|
| 2.299188 | 64³ | .000062683690 | .001328760639 |
| 2.510363 | 96³ | .000071611444 | .000859925099 |
| 2.299188 | 50³ | — | .000142052081 |
| 2.510363 | 72³ | — | .000032124618 |

## 5　绕过六条边的读数

在真正删一星的作用下，以 g 表示从 M 去掉接触这六根空间边的八个面。令 \(W=E'M^2,\ U=E'g^2\)，有 \(W\ge L,\ U\ge L'=L(1-4/V)\)。g 的未修正多仿射高斯试词只读存留的边，噪声至多 \(N'=24/\beta+(48+128/\beta+128/\beta^2)/\beta^2\)。三边旋转证明在这里仅用条件得分部分。八面按四根 x、y 星边各分一对。每根中央边至多受五钉，故沿任意单位方向的二矩至多 \(a=1-3(1-3/(10\beta))/(5\beta)\)，由轴向二矩最大及第 2 节横向界。每一对的两条对向路径各有一张外部电面已删，故三边旋转信息至多 \(\beta(1+14/9)\)。由两条条件独立路径的均值估计，对向钉内积至多 \(1-\delta,\ \delta=3/(3+23\beta/9)\)。先条件积分中央边，再对路径内积取全期望。四项 Cauchy 给
\[
 E'(M-g)^2\le c/V,\qquad c=64a(1-\delta/2).
\]
切口两侧的未改磁面确保上述 z 色估计。对 \(W+U>c/V\)，有
\(E'Mg\ge(W+U-c/V)/2\ge(1-c/[(2V-4)L])\sqrt{WU}\)。
删星的归一化边际密度至少 \(\pi_\beta=z(\beta)^6/z(6\beta)\)，故 \(W\ge\pi_\beta W_0\ge\pi_\beta W_1\)。代回第 1 节的高斯试词，
\[
 \frac{W'_1}{W_1}\ge
 \pi_\beta\left(1-\frac c{(2V-4)L}\right)_+^2 \frac{L'}{L'+N'} .
\]
\(V\ge14^3\) 时两档分别严格高于 \(6.12015\times10^{-8}\) 和 \(6.80132\times10^{-9}\)。这条不用大盒的星数统计。

**任意偶立方边长至少 4 的严格正性。** 以下成本很高，只作非零性证明。在共同标架给未删的 \(n=3V-6\) 根边选单位目标 \(a_x=a_z=1,\ a_y=(-1)^{x_z}\)，使全部存留 xz 面为 +1、yz 面为 −1。取高斯逆热试词
\(A=\exp[80\sum a_e\cdot U_e-80^2 n/(2\beta)]\)，\(U=\widetilde X+\beta^{-1/2}Z\) 由近高斯和另一臂构成。高斯均值 \(g=\exp(80\sum a_e\cdot\widetilde X_e)\)，\(E'A^2\le e^{(80+6400/\beta)n}E'g\)，且 \(E'g\ge1\) 由 Haar 标架与 Jensen。按 g 倾斜后每根存留边的原条件场模至多 \(6\beta<16\)，另加 \(80a_e\)。总场模至少 64，沿目标的余弦至少 \(\sqrt{24/25}\)，故 \(E_g a_e\cdot\widetilde X_e\ge(1-3/128)\sqrt{24/25}>19/20\)。单位四元数弦距和 Cauchy 给每张存留面带目标符号的期望至少 \(1-16/20=1/5\)。漏掉八项各扣 1，仍有 \((2V-8)/5-8\ge V/4\)。因 \(W_1\le4V\)，得到
\[
 W'_1/W_1\ge e^{-(80+6400/\beta)(3V-6)}/64.
\]
此行对小盒只证正性，量级不适合验收。它与上述各行取较大者，不能相加。所有数值见[有理预算](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/cut-face-cost-2026-12-03/research/cut-face-cost-2026-12-03/math_tools/handoffs/2026-12-03/cut-face-cost/budget.json)。这些推导没有给真实传播波或连续长距符号。
