# 第 174 轮　固定壁盒中的变角速度与面上的对偶校正

2026-12-17，诺特路。沿 [共同输入及式 (29)](../physical-stride168/INPUT.md)，四维各向同性基本表示 \(SU(2)\)，每条正边概率 Haar，逆向取逆，单位三球，实部为半迹，正向面每张一次。工作圆四轴均长 \(L,\ 8\mid L,\ V=L^4,\ \beta\to\infty,\ \beta=O(\log L)\)。使用 [ES1](../physical-spin172/FRAME.md) 的空间半周期商格，每根商边收两个提升及两份真场共四块。

## 结果及条件

沿 [NV7–14](../physical-stable172/TILT.md) 的四开盒熵估计、[NV21–23](../physical-stable172/BOARD.md) 的原律缺陷尾、[DA8](../physical-audit149/README.md) 的四开协方差平方迹、[RT60–67](../physical-return171/SWAP.md) 的真实总作用流与力差分部、[RT83–95](../physical-return171/SMOOTH.md) 的壳内平滑，得到以下原场纸面估计。设
\[
 B=1+\log\beta,\qquad K=\exp(C B^{2/3}(1+\log B)),\qquad
 D_*= K L^3\beta^{-509/1000}.
\]
\(K\) 的固定常数可逐次增大。对原 \(T_2=K_{\diamond,C}\) 及 [RT1](../physical-return171/MATCH.md) 的任意偶数份均匀重配 \(T_n\)，每对固定整色或独立抽色、同名边逐对保和，交换前两份取负的任意有界有限列 \(v\)，有
\[
 \boxed{\quad
 \langle v,T_n^m v\rangle
 \le C\big(e^{-cV/\beta^{40}}+m^{-\zeta}\big)\|v\|_\infty^2,\qquad
     m\ge e^{C'D_*},\quad \zeta>0 .
 \quad}
\]
两份原辅助扩散同样成立，常数与份数及列数无关。按 [普通 S1 无界支](../physical-spectra116/RECORDS.md) 及 [CF1](../physical-clock160/README.md) 的同史硬号 \(h=e_A\)，辅助扩散首次失配至少四分之一的时刻及真实晚时留存满足
\[
 \log m_A\le C'D_* =L^3\beta^{-0.509+o(1)},\qquad
 \sup_{n\ {\rm 偶}}\{\Gamma_m^{(n)}+\langle Jh,T_n^m Jh\rangle\}
 \le C\big(e^{-cV/\beta^{40}}+m^{-\zeta}\big),\quad m\ge e^{C'D_*}.
\]
此处 \(Jh=h(U_1)-h(U_2)\)，\(\Gamma\) 是原序留存扣除换序。尾项用较宽松的 40 次幂，便于在每个大区同时结算。也可直接从下列概率条件接入。给两份原场，在 [NR43 后](TRIAL.md) 的首壁 Gibbs 下，若以至少 \(1-\eta\) 的概率，各区同时满足
\[
 p\sum_{W^0\cap\Omega}F_e(g^0)+
       \sum_{P\subset\Omega}\min_{g|_{\partial P}=g^0}{\cal T}'_P(g)
 \le CB^C |\Omega|,
\]
则直接用 [NR45–63](GRID.md) 的实际实验，临时规费用取 NR53，可省略 NR31–44 及 NR54 的上游概率证明。按 [ND60–61](../physical-nodal173/RETURN.md) 先以 \(\sqrt\eta\) 补 NR92 再平方，晚时端的括号中加 \(\eta\) 即可。若 \(\eta=o(1)\)，NR96 仍成立。本文用 NR31–44、52–54 给出了 \(\eta\le C e^{-cV/\beta^{40}}\) 的上游推导。

只输入 [OR2](../physical-orbit173/ANCHOR.md) 的全格四次矩时，本文没有上述结论，缺的是[试验规的低频矩](TRIAL.md)。

## 幂从何来

* [盒内线性流](FLOW.md) 用 \(G=(D_I^*D_I+\partial\delta+\mu^2)^{-1}\) 校正角速度。两列二次能的一阶项仍可各自按符号居中，二阶的体项多出一个低频投影。零壁边上的生成元迹为零。给定切向壁值后保留非零壁项。
* [面上的对偶校正和 Wilson 作用](WILSON.md) 把小域真曲率差按 [XF29–35](../physical-fold173/HODGE.md) 回填到非壁边。为使 \(\langle D A z,S\gamma(z)\rangle-\langle Dz,\gamma(z)\rangle\) 也有低频增益，这里用一个一般不正交的面矩阵 \(S\)。只改边速度而仍作逐面旋转，按直接 Cauchy 会停在旧幂。这里行列式、散度高斯和原总作用分别收，不借补能密度抵消另两项。
* [试验规的低频矩](TRIAL.md) 对 NR34 熵范围内倾斜的合格盒，给中心场铺宽 \(\beta^{0.554}\) 的帽。中心曲率过大的帽退回小标架。实际涨落只在低次平均中与条件高斯比较。三维切向平均也一起计。借此控制[实际规实验](GRID.md)在[首层体盒的低频](LOW.md)。三维面上零壁解按半阶谱范数延拓，其余按薄层延拓，避免低频增益折半。
* [选刀和逆积分](RETURN.md) 取主盒宽 \(r=\lceil\beta^{0.473}\rceil\)，切宽 \(d=\lceil\beta^{0.464}\rceil\)。二维交界内也取散度，实际钉点只在一维网。绝对价最大的两项为 \(d/(r\sqrt\beta)\) 与 \(r d^{-2}\beta^{-0.054}\)，分别来自保留壁通量与所有体盒的二次能。首层不良体积比例至多 \(K\beta^{-0.108}\)，二次价另收 \(K r d^{-2}\beta^{-0.054}\)。
* [有限反测和物理限序](AUDIT.md) 分开列出假设、非零遗漏项和适用范围。没有给 \(m_A\) 处的固定两份损失下端、逐壳谱隙、物理反向或质量隙。

## 确定性复算

在本目录运行

~~~sh
python3 -IB check.py --lean
~~~

[脚本](check.py) 只用标准库、本机 NumPy 和带参数时的现有 Mathlib 缓存，不跑生产链，不写出样本或编译目标。[Lean](Audit.lean) 仅核有限标量步骤。原 Wilson 尾估计、群坐标延续、核界及极限仍需按纸面假设与证明核查。
