# 从整盒纯度到一次条件换接

两份真实短圆、同一裸耦合、同一空间、普通全迹。所有对数取自然底。本文没有新建 Wilson 链。理想后验、实际路径核、统计验收三层费用分列。

## 1　一个随机先验

设 $T$ 是有逐点非负对称核的正转移，保留 Gauss 投影。短圆 $n=2l$ 格，$Z_n=\operatorname{Tr}T^n$，两张对径片的联合密度为 $J(x,y)=T^l(x,y)^2/Z_n$。相同下标表示同一片。取
$$
 P=J_{12}J_{34},\qquad Q=J_{14}J_{32},\qquad
 u=\int\sqrt{PQ}=Z_{2n}/Z_n^2 .
$$
这是[第 63 轮的原对径布局](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/1ca7b6965f600d9870af1022d671d561d8373f6a/research/conditional-layer63-2026-12-12/math_tools/handoffs/2026-12-12/conditional-layer63/PURITY.md)。两个端点排列之间有保底测度的交换 $2\leftrightarrow4$。所有内部场按各自原路径积分。沿用一个切口的局部场权比需要另证。

独立取 $z\sim{\rm Unif}(0,1)$。给正标签 $P$ 和负标签 $Q$ 权比 $z^2:1$，记
$$
 b(z)=\int P\,\frac{Q}{z^2P+Q},\qquad
 \boxed{\displaystyle u=\frac4\pi\int_0^1 b(z)\,dz.}                 \tag{1}
$$
$b$ 是从真实正布局出发、四张片固定时按后验重抽一次转为负的概率。点态积分为 $\sqrt{PQ}\arctan\sqrt{P/Q}$，交换使两个反正切的和为 $\pi/2$，零点取积分定义。这里把[第 63 轮 (24)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/1ca7b6965f600d9870af1022d671d561d8373f6a/research/conditional-layer63-2026-12-12/math_tools/handoffs/2026-12-12/conditional-layer63/PRIORS.md)压到一个有界参数和一个确定起始标签。一般两律可先等概率选起始方向再平均。

## 2　真实路径可以用下界

给定 $z$，记上述有标签的概率为 $\pi_z$，$f=1_{\{+\}}$。允许加入所有真实内部场和随机数。给定四端数据 $Y$，选 $K_z$ 保持这个扩充条件律。按函数算子记号先走 $K_z^*$ 再走 $K_z$，合成 $M=K_z^*K_z$。使用一串可逆条件更新时，逆序就是伴随。两个方向都需包含正确先验。

令 $a(z)$ 为从正布局的真实平衡根出发、使用 $M$ 后终号为负的概率。则
$$
 b(z)-a(z)=
 \frac{\|K_z f\|_{\pi_z}^2-\|E_{\pi_z}[f\mid Y]\|_{\pi_z}^2}{\Pr_{\pi_z}(+)}
 =\frac{E_{\pi_z}\operatorname{Var}(K_z f\mid Y)}{\Pr_{\pi_z}(+)}
 \ge0.                                                            \tag{2}
$$
第一式把留存写成 $\langle f,M f\rangle/\Pr(+)$，第二式用给定 $Y$ 的平衡。只读终号即可，无需假设内扫已混合。未动内部路径的代价包含在余项里。理想独立条件重抽使余项为零。

**反例。** 两律相同，只在标签上用行 $(0,1),(z^2,1-z^2)$。该核可逆，保持 $z^2:1$，单步从正到负恒为一。错套 (1) 会得到 $4/\pi>1$。其负特征值为 $-z^2$。改用两步给正确方向的下界。若只知道条件不变性，则对任一单核
$$
 a_{\rm one}(z)\le\int\min(P,Q/z^2),\qquad
 \int_0^1 dz\int\min(P,Q/z^2)=u.                                 \tag{3}
$$
第一式用每个条件下正流等于反流，两者不超过各自的起始质量。点态积分在 $P>Q$ 时为 $2\sqrt{PQ}-Q$，在 $P\le Q$ 时为 $P$，交换相加。理想两状态 Metropolis 达到此式，需要真实边缘比。

## 3　只用 21 种有理权

设 $h=\log2$，$s=jh$，$z=2^{-j}$。写
$$
 B(s)=\int\frac{2PQ}{e^{-s}P+e^s Q}=2e^{-s}b(e^{-s})
     =\int\sqrt{PQ}\,\operatorname{sech}(s-\tfrac12\log(P/Q)).
$$
$B$ 为偶函数。由 $\operatorname{sech}$ 的 Fourier 变换 $\pi/\cosh(\pi\omega/2)$ 和 Poisson 求和，对任意实移 $x$ 有
$$
 \left|\frac h\pi\sum_{j\in\mathbb Z}\operatorname{sech}(jh-x)-1\right|
 \le 2\sum_{k\ge1}\operatorname{sech}(\pi^2 k/h)
 \le\frac4{\exp(\pi^2/h)-1}<0.00000262 .
$$
变换可将 $v=e^{2s}$ 代入 Euler 积分得到。记十进上界为 $\varepsilon$。用 $B(s)\le2e^{-s}$ 控正尾，设
$$
 U_m=2b(1)+4\sum_{j=1}^m 2^{-j}b(2^{-j}).
$$
则
$$
 \frac{hU_m}{\pi(1+\varepsilon)}\le u\le
 \frac{h(U_m+4\,2^{-m})}{\pi(1-\varepsilon)} .                     \tag{4}
$$
下端可把各 $b$ 独立换成 (2) 的 $a$。上端需要真 $b$ 或正确方向的上界。取 $m=20$，用 $0.22063502$ 向下代替左系数，$0.22063619$ 向上代替右系数。**理想后验**下 $u-0.22063502U_{20}<0.0000061$，因为差至多 $1-0.22063502\,\pi(1-\varepsilon)/h+0.22063502\cdot4\cdot2^{-20}$。内核误差 (2) 和统计误差另计。系数用 Machin 公式、$\log 2=2\operatorname{atanh}(1/3)$ 和指数 55 阶正截断核验，见 [check.mjs](check.mjs)。

抽一个下标，整数权依次为 $2\cdot2^{20}$ 和 $4\cdot2^{20-j}$，$1\le j\le20$。与真实正根独立。走 (2) 后只记一次成败。记总体成功概率为 $s_*$，有
$$
 \boxed{\displaystyle u\ge0.22063502(6-4\cdot2^{-20})s_* .}         \tag{5}
$$
每个下标可选不同的保条件核。若用[第 63 轮报告](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/1ca7b6965f600d9870af1022d671d561d8373f6a/research/conditional-layer63-2026-12-12/math_tools/handoffs/2026-12-12/conditional-layer63/PRIORS.md)，须先在每个相应的先验下证明 (23)。同一 $z$ 下的 Bayes 方差为 $\Pr(+)\,b(z)$，每个报告成功位还要乘自己的 $1-\zeta_j$。不同下标须各自验证比较和几何选层。任意纯端片子标签不能套用。旧六层几何也未付相应报告的时长要求。

## 4　验收与边界

* [第 64 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/92a063006a655cfbe2ac96a8b706c3cb84593304/research/spatial-record64-2026-12-12/math_tools/handoffs/2026-12-12/spatial-record64/UNIFORM.md) 的 $L_0=12$ 门槛为 $u\ge.93724$。完整四端按 (1)–(2) 取总体换接率 $\ge.736107$ 足够，取 (5) 时 $\ge.707988$ 足够。大偶起点 $L_0\ge10^6$ 的 $u\ge.93672$ 可用 (5) 的 $.707600$。按 $n=L_0/2$ 走对径还要 $4\mid L_0$。两种先验的率分别记账。
* 事前固定 (5) 的完整四端核和样本数，无报告截断。每次独立抽两份完整平衡短圆、独立下标和路径。1024 次独立同分布试验中至少 750 次成功，可在单侧 .05 下排除 $s_*\le.707988$。749 次未过。这是精确二项尾的假设设计，没有产生这批观测。相关链帧不满足该合同，重选布局、样本量或多次检查须另定联合风险。
* 若 $u$ 在扩大体积时极小，固定 21 项只有绝对精度。尾小于 $e^{-B}$ 需 $m\log 2>B+\log4$。要证下端，任意截短和任意有限内核仍合法。
* 取物理时长 $na\sim C\log R$，按[第 61 轮 (24)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/12959a8a2ab786aa3da67be61be92c4e877ad190/research/relative-pressure61-2026-12-12/math_tools/handoffs/2026-12-12/relative-pressure61/PRESSURE.md)的同一原格和相支撑前提，若沿规定提取 $-\log s_*\le R^{\delta+o(1)}$，$0\le\delta<3$，则 $\Delta_\xi\ge(3-\delta)/C$。含报告时将成功率理解为已扣损失的平均。一个低成功率只淘汰该测量设计。真正 Wilson 上的这个统一下端尚缺，有限直接抽样也可能遇到指数稀有事件。

[后验夹逼](PROOF.md) · [尺度推论](SCALE.md) · [入口](README.md)
