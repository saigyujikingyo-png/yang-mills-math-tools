# GS · 剥离同色星旋转后，异色星仍留下平方谱尾

**PROVED-DRAFT，真实有限格。** 沿用 [EX](../etd61-wilson-response-20270102/EXTEND.md) 的纯 SU(2) Wilson 周期圆。偶空间边 L，偶时间 h，均至少 4，$L=4h$ 时讨论速率。源 $z=tY+\sqrt tG$，$Y=x+y$，$C=\operatorname{Cov}(Y|z)$。本稿处理原始 C 及一个子格的轨道分解。GS4 单独核查了 Ward 校正。以下结果不推出实际远端响应发散。

**结论。** 在 $\beta/\log h\to b>0$ 的线上，$0<c<1$ 固定，按 r 颗偶点星一组积分共同旋转，若 $4rbc>1$，这个组内条件协方差部分的 [EX2](../etd61-wilson-response-20270102/EXTEND.md) 费用可以做到 $o(1)$。可是 $4bc<1$ 时，即便对每颗偶星单独积分，剩下的条件均值协方差在奇星上仍迫使同一无投影费用发散。下文给出参数有限时的界。两项并不矛盾。

## GS1 · 一条时间切口上任意面集的平方和

令 $d_e=1-x_e\cdot y_e$ 为跨该切口真实时间面的亏损。$|Y_e|^2=4-2d_e$。若该切口各时间面耦合 $a_e\ge0$ 允许不同，其他耦合照原周期，任取该切口上的集合 F 及 $0\le u_e<a_e$，则
$$
 E_a\exp\Big(\sum_{e\in F}u_e d_e\Big)
 \le\prod_{e\in F} e^{u_e}\frac{D_H(a_e-u_e)}{D_H(a_e)}
 \le\prod_{e\in F}(1-u_e/a_e)^{-3/2}. \tag{GS1}
$$
$D_H(q)$ 为一份 Haar 对 $\exp(q f)$ 的积分，$f=\mathrm{ReTr}/2$。这是 [CR3](../etd58-wilson-information-20270102/CORNER.md) 的联合版本，参照 [Jaffe–Janssens §IX](https://arxiv.org/pdf/1607.07126#page=41)。反射取**时间**为法向，恰过本切口及对径切口，所有改动均在反射面上。两侧体内权仍成镜像。将穿过这两个切口的时间键以端点换元化为单位，每个跨面核均正定，故只把任一目标面换成不可约特征标后积分非负。按 CR3 的特征标系数单调性，配分除以各 $D_H(a_e)$ 后对任一坐标单调非减。逐个降低耦合得第一步，不需假定面独立。第二步将 Haar 亏损密度 $\mathrm{const}\sqrt{d(2-d)}$ 按 $q d$ 换元，$q^{3/2} e^{-q}D_H(q)$ 非减。特别地，任何未改强度的面在其他同缝耦合改变后仍有 $E_a d_e\le3/(2\beta)$。

## GS2 · 条件积分一个子格上的星组

取偶点的六键星，彼此不重叠并覆盖全部键。把偶点分成组 B，每组 $r\le |B|\le2r$，可将末尾余点并入一组，假设 $L^3/2\ge r$。在每组的各中心对 x、y 同时施加同一个 SU(2) 元 $g_B$，不同组独立。记 $\mathcal O$ 为这组作用下端片对的轨道。未加源的端片对分布和给定远端 W 的分布均对该作用不变，见 [SP1](../etd61-wilson-response-20270102/SPACE.md)。残余权 $e^{(\beta-t)x\cdot y}$ 对该作用不变，无论指数系数的符号。于是
$$
 Q=E[\operatorname{Cov}(Y|z,\mathcal O)|z],\qquad
 \Gamma=\operatorname{Cov}(E[Y|z,\mathcal O]|z),\qquad C=Q+\Gamma .
$$
远端均值差的条件二次矩 D 满足 $D\preceq\Gamma$，因为给定轨道及 z 后，沿轨道的条件律与 W 无关。$C$ 在响应微分的负项中仍须保留，单凭此式不能将其改为 $\Gamma$。

每组 B 的星并集也记 B。取轨道代表，将在其上的信号写为 $R_B g_B$。每条边贡献左乘或右乘共轭的实线性映射，满足
$$
 R_B^\top R_B=S_B I_4,\qquad S_B=\sum_{e\in B}|Y_e|^2\le24|B|.
$$
给定轨道及 z 时，各 $g_B$ 独立，球面密度正比于 $\exp(b_B\cdot g_B)$，其中 $b_B=R_B^\top z_B$。参照[球面 von Mises–Fisher 二阶矩](https://arxiv.org/abs/2503.09851)。若 $q=|b_B|>0$，其协方差迹为 $1-(D'_H(q)/D_H(q))^2\le\min(1,3/q)$，由 GS1 最后的单调性直接得出。因此
$$
 Q_B^*=\operatorname{Cov}(Y_B|z,\mathcal O)
 =R_B\operatorname{Cov}(g_B|z,\mathcal O)R_B^\top,
 \qquad \operatorname{Tr}Q_B^*\le S_B\min(1,3/q).
$$
在 $q=0$ 用 $S_B$。固定 $K>3$，若 $\|t Q_B^*\|_{\rm op}>K$，则 $q<3t S_B/K$。计算此事件可取真实场本身为代表，因换代表只使 $b_B$ 正交旋转。给定实际场，$b_B=tS_B(1,0,0,0)+\sqrt{tS_B}\,G_4$，故第一坐标的高斯尾给概率上界 $e^{-\alpha t S_B/2}$，$\alpha=(1-3/K)^2$。

记 $\Phi_K(A)=\operatorname{Tr}(A-KI)_+^2$，由到闭凸集 $\{N:N\preceq KI\}$ 的距离平方可知它凸。若 $\alpha t<\beta$，由条件 Jensen、分块与 GS1，
$$
 E\Phi_K(tQ)\le\sum_B (24|B|t)^2
 e^{-12|B|\alpha t}(1-\alpha t/\beta)^{-9|B|}. \tag{GS2}
$$
若 $\liminf\beta/\log h>1/(4rc)$，可取固定 K 充分大，$c\beta\le t\le(1+1/h)\beta$ 上右侧一致 $o(1)$。EX2 中这一块可按
$$
 \Phi_{K+K'}(tC)\le 2\Phi_K(tQ)+2\Phi_{K'}(t\Gamma)
$$
剥离，直接相加两个截谱近似即可。若把若干组再合并，作用群变小，轨道信息变细，故 Q 下降、$\Gamma$ 上升。组内的相对旋转从 Q 转入 $\Gamma$。该操作不等价于积分掉原有全部独立旋转。

## GS3 · 一个子格上最充分的星积分仍然不够

取单独每颗偶星旋转的分解 $Q_1,\Gamma_1$。固定奇点 i 的六键星 I，令 $A_i=\{|z_I|\le\delta\}$，$\delta=1/100$，使用整个 24 维实向量的范数。对 $1\le t\le\beta$，有
$$
 P(A_i)\ge c_0 t^{-12}e^{-12t}
$$
其中 $c_0>0$ 仅依赖 $\delta$。确实源的条件密度为 $(2\pi t)^{-12}\exp[-|z_I|^2/(2t)+z_I\cdot Y_I-t S_I/2]$，$S_I\le24$。

给定星外任意源，暂设星内源为零。对单侧 x 在 i 作中心翻转，只有 $e^{(\beta-t)\sum_{e\in I}x_e\cdot y_e}$ 变化。因 $\beta-t\ge0$，配对后 $E[S_I|z]\ge12$。对 x、y 同时翻转则 $E[Y_I|z]=0$。恢复星内源后，在 $A_i$ 上密度比介于 $e^{\pm2\sqrt{24}\delta}$，故
$$
 \operatorname{Tr} C_{II}\ge12e^{-2\sqrt{24}\delta}
 -24(e^{2\sqrt{24}\delta}-1)^2\ge10 . \tag{GS3}
$$

还需扣掉偶星已积分的部分。给定 $A_i$ 时实际场的分布与只将 I 上六个时间面耦合改为 $\beta-t$ 的 Wilson 律之比，两向均以固定常数控制。只须在上述条件密度中积分小球，保留 $e^{-tS_I/2}=e^{-6t-t\sum_{e\in I}x_e\cdot y_e}$，余因子在两个常数乘 $t^{-12}$ 之间。其他边的高斯噪声在给定原场和此事件时不变。

对 $e\in I$，取含 e 的偶星 J。它和 I 只交这一边。$J\setminus I$ 的五根键均有原耦合。故由 GS1 及 Markov，
$$
 P(S_{J\setminus I}<10\mid A_i)=O(1/\beta).
$$
在余下场上，给定原场和 $z_I$，$b_J$ 沿单位元方向的分量是均值至少 $t S_{J\setminus I}-2\delta$、方差 $t S_{J\setminus I}$ 的正态量。因此 $P(|b_J|<4t\mid A_i)=O(1/\beta)+O(e^{-a t})$，某 $a>0$。按 GS2 的迹估计及条件期望塔，
$$
 E[\operatorname{Tr}(Q_1)_{ee}\mid A_i]=O(1/t).
$$
即使不同 J 之间相关，也只需加六次。故 $t$ 充分大时 $E[\operatorname{Tr}(\Gamma_1)_{II}\mid A_i]\ge 9$。任一偶星分组的 $\Gamma\succeq\Gamma_1$，同样成立。

在每颗奇星的 24 个坐标上先压缩，再对星内本征值和事件分别用 Jensen。不同奇星不共边，分块压缩不增凸谱和。每个固定 $K'\ge0$，$t$ 充分大时，
$$
 E\Phi_{K'}(t C)\ge E\Phi_{K'}(t\Gamma)
 \ge\frac{L^3}{2}\,P(A_i)\,24(9t/24-K')_+^2
 \ge c_1 L^3 t^{-10} e^{-12t}. \tag{GS4}
$$
无需不同星的事件独立。若 $\limsup\beta/\log h<1/(4c)$ 且 $\beta\to\infty$，取 $c'>c$ 仍满足严格不等式且 $c'<1$，在 $[c,c']$ 积分即知 EX2 的无投影平方谱尾及单色残余均发散。不能将此下界用于实际 D，尤其在 $z_I=0$ 时两种后验的星均值同时为零。

## GS4 · 加入 Ward 校正仍然失败

[NR3–4](NEAR.md) 提供更强的双源下界。这里给出与 GS2 的兼容性，因而也能覆盖临界等号。令 $A_\Gamma=\Pi(\Gamma-J_z/2)\Pi$，采用 [SP3](../etd61-wilson-response-20270102/SPACE.md) 的完整伪逆、标量或零校正。取 NR 的 $0<a<b'<1$ 和 $a\beta\le t\le b'\beta$，只选**起点为奇点**的正向 e，共 $m/2$ 根。令 J 为 e 的终点所在偶星。NR 的坏事件 H 另加入对 $l\in J\setminus\{e\}$ 的十项检查
$$
 |Y_l-2x_l|\le\varepsilon,\qquad |z_l/t-Y_l|\le\varepsilon .
$$
任一失败即算坏。这些键都在目标奇星外，充分性、旋转不变性、坏事件概率的指数和 NR3 的球冠下界保持，常数可以放宽。令 NR 的 u 再满足 $u\le1/[48(K'+3)]$。按 NR3，事件 E 的概率至少为常数乘 $t^{-12}e^{-(12-u)t}$，且 $P(H|E)$ 随 $\beta$ 指数小。

用实际场作代表。在 $E\cap H^c$ 上，$b_J$ 沿单位元分量至少
$$
 5t[(2-\varepsilon)^2-2\varepsilon]-2(ut+1)\ge 18t
$$
对充分大 t 成立。由 GS2 的条件分解，$\operatorname{tr}(Q_J^*)_{ee}\le 4\cdot3/(18t)$，在 H 上仍有 4 的粗界。因 E 只读 z，塔式法则及 $Q\preceq Q_1$ 遂给
$$
 E[t\operatorname{tr} Q_{ee}|E]\le 1+o(1).
$$
NR4 的方向 $r_e$ 是水平单位向量且只落在 e 上，故
$$
 E[t r_e^\top A_\Gamma r_e|E]\ge 1/(24u)-1-o(1)>K'+1.
$$
如 NR4 对各键分别取条件 Jensen，得到 $E\Phi_{K'}(t A_\Gamma)\gtrsim m t^{-12}e^{-(12-u)t}$。因此 $\limsup\beta/\log h\le B$、$4Bc\le1$ 时，即使改用该单色残余的 Ward 谱尾，积分仍发散。偶奇两色互换同理。这里没有证明同时给定全部顶点群的轨道时的命题，也没有证明 $A_\Gamma$ 单独能替代 EX1 的 A。

## GS5 · 阈值和现场检查

例如若另知 $\beta/\log h\to11/(3\pi^2)$，单星临界比例为 $3\pi^2/44\approx0.67293$。这是以上估计的分界，不是质量间隙或相变阈值。仅用 [Pei (3.9)](https://hexagonmath.org/pdf/2701.01119v1#page=14) 的上下两倍带及 $h\asymp D_N$，可保证 $c\le3\pi^2/88$ 时遇 GS4 障碍，$rc>3\pi^2/22$ 时 GS2 费用消失。两者都不需要把 (3.9) 读成极限等号。

[gauge.py](gauge.py) 检查同缝不同耦合的正核矩、四元数旋转、轨道协方差、奇偶星及倾斜常数。有限数值对照不能代替真实场极限定理。
