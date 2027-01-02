# 从长管回到短切口 · 一项尺度障碍与真实 SU(2) 两步核

**PROVED-DRAFT**，原律有限格。主门为 `P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING`。沿用 ETD45-SB [BR1–3](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/f26907a71e06b0a3ae3122fa01c81bca159b269b/research/convergence-airy-gccr-20261206/etd45-six-bridges-20270101/TUBE.md) 的平稳真空链和 [PCV R2–3](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/539aeb5cf4480bf82a47393fb4cbb0ee3328f478/research/convergence-airy-gccr-20261206/ETD43-PHYSICAL-CONDITIONAL-VARIANCE-AND-COLLECTIVE-OBSTRUCTION.md) 的无钉扎三维空间环面，周期至少 4，固定容许静态磁符号。只用正核，不用有符号迹。在物理子空间以共同真空归一化，所有电扇区均可作为源。下文的条件化在完整原始坐标进行。未付的输入仍是对每个必要物理源的**集体下界**、加细扩盒及连续相匹配。

令 $P$ 为 $MKM$ 的 Perron 变换，单位步时间 $a$。原始核的时间边为 $e^{\beta x\cdot y}/F_0(\beta)$，$x,y\in S^3$。给定复源 $f$，写
$$
L_j(f)=\mathbb E\operatorname{Var}(f(X_0)\mid X_j)=\langle f,(I-P^{2j})f\rangle.
$$
对去真空低能窗 $P\ge e^{-aE}$ 内的单位源，$L_j\le 1-e^{-2jaE}\le 2jaE$。下文将此上界与同一真律的下界逆向比较。此处不假设低能窗非空。

## U1 · 长冻结并不能遮住中间短观测

固定 BR1 的长管外围 $\mathcal B=\mathcal B_{r,N,S}$，$D=\mathbb E\operatorname{Var}(f(X_0)\mid\mathcal B)$。切口内任意 $1\le j\le N$ 有
$$
 (1-\tanh^{2j}\beta)D\le L_j(f).
$$
证明是再观测管**内部**的 $X_j$。固定外围后，$j$ 以后的全部单边因子积分成第 $j$ 层的真实右权。BR1 的双向端点压缩及独立管张量化只需 0 到 $j$ 的传播。由条件方差随新增观测在平均上减小，得到上式。左侧的 $D$ 始终使用原长管的同一外围。

故在上述完整低能窗上，即使 $r=N$ 且 $Na\to\tau>0$，仍有
$$
 \boxed{D\le\cosh^2\beta\,(1-e^{-2aE})\le 2aE\cosh^2\beta.}
$$
在 $ae^{2\beta}\to0$ 的轨道，BR3 的平均左端也一致趋零。**如果沿某子列有有界物理能量的非真空方向，BR3 的固定正下界在该子列不可能成立。** 反过来，若在全去真空空间证得 BR3 常数 $\kappa>0$，则 $-a^{-1}\log\|P\|_{\perp}\ge\kappa\operatorname{sech}^2\beta/(2a)\to\infty$。该条件远强于有限正质量。有限格的 BR1–3 蕴涵仍正确，不能从本结果推出连续极限是否存在或有无质量间隙。

检验一个较弱的候选目标（下文也会排除）
$J^{-1}\sum_i D_i(f)\ge c a\cosh^2\beta\|f\|^2$
且 $c>0$ 一致。U1 即给 $I-P^2\succeq ca$，相应下端 $c/2$。这是形式上的足够条件，但 [U2a 推论](new_tubes_sharp.md) 证明在 $\beta\to\infty$、有非空有界低窗时它仍过强。

## U2 · 静态补集上的真实折叠核，免除额外多项式损失

令 $S$ 中任两条边不共空间面元，$R=X_{0,S^c}$。写 $B_e(R)$ 为四个带符号空间 staple 的单位四元数之和，**不含** $\beta$，$s_e=|B_e|\in[0,4]$。定义
$$
 d(s)=
 \begin{cases}
       \sqrt{4-s^2},&0\le s\le\sqrt2,\\
       2/s,&\sqrt2\le s\le4,
 \end{cases}
 \qquad C(R)=\beta\sum_{e\in S}d(s_e).
$$
对任意源有
$$
 \boxed{L_1(f)\ge\mathbb E\left[\frac{2}{1+e^{C(R)}}\operatorname{Var}(f(X_0)\mid R)\right].}
 \tag{U2}
$$
与 BR1 不同，这里只冻结**一张中片的空间余边**。若 $b=|S|$，在 $s_e\ge s>2$ 的好行上可取 $2/(1+e^{2\beta b/s})$。与 PCV R3 同指数，但去掉了 $\beta^{-3b/2}$ 和小帽常数。无须 RP、Perron 向量的逐点下界或相邻片的乘积分解。对全部 $R$ 仍有 $C(R)\le2\beta b$。不宣称指数本身已改善。

**真实折叠。** 写 $X=X_{-1},Y=X_0,Z=X_1$。给定 $Y$，$X,Z$ 条件独立同律；给定 $R$ 后，先把 $Y_S$ 全部积分掉。两端联合律相对相同的正权 $w_R(dx)w_R(dz)$，密度正比于
$$
 K_R(x,z)=\prod_{e\in S} F_0(\beta |B_e+x_e+z_e|),\qquad
 F_0(h)=\int_{S^3}e^{hu_1}du .
$$
其中 $du$ 为概率 Haar，$w_R(dx)$ 包含 $M(x)\Omega(x)$ 及所有 $e\notin S$ 的时间边因子。这个权可以高度相关。等式由平稳联合密度中内部 $M(Y)^2$ 恰好贡献空间面权得到。

**标量证明。** $F_0(h)=\sum_{n\ge0}(h^2/4)^n/[n!(n+1)!]$，由 Haar 一坐标密度 $2\sqrt{1-u^2}/\pi$ 展开积分即得。取 $g(t)=F_0(\sqrt t)$。$g'/g$ 是以 $[t^n]g\cdot t^n$ 为权的数列 $1/(4(n+2))$ 的平均，随 $t$ 递减（对 $\log t$ 求导即与 $n$ 的协方差）。所以 $\log g$ 凹。另有 $0\le (\log F_0)'\le1$。

单边置 $q=(x+z)/2$，$u=|q|$，$h=|B+2q|$。由均方后的凹性，
$$
 \frac12\log[F_0(\beta|B+2x|)F_0(\beta|B+2z|)]-\log F_0(\beta h)
 \le\beta(\sqrt{h^2+4(1-u^2)}-h)\le\beta d(s).
$$
因为括号随 $h$ 递减，取 $h=|s-2u|$ 后最大化 $\sqrt{s^2+4-4su}-|s-2u|$。小 $s$ 在 $u=s/2$ 取到，大 $s$ 在 $u=1/s$ 取到。左端非负由 Cauchy，故对角归一的总核值落在 $[e^{-C(R)},1]$。

**从点值到真实损失。** 行与列分别乘正函数不改变交比，任两行对数似然比振幅至多 $2C(R)$。若两概率密度比介于 $l$ 与 $h$，则 TV（事件差的上确界）由正部弦线至多 $(1-l)(h-1)/(h-l)$，定 $h/l$ 优化给 $\tanh(\log(h/l)/4)$。因此 $X\to Z$ 的条件行振幅收缩至多 $\tanh(C(R)/2)$。这是相同边缘上的正自伴紧核，非零本征向量可选连续版本，故去常数谱顶受同一系数控制。若 $U$ 是从 $Y$ 到 $X$ 的条件期望（固定 $R$），上述核为 $UU^*$，所以 $\|U\|_\perp^2$ 也满足此界。对 $f-\mathbb E[f\mid R]$ 使用，最后 $L_1\ge\mathbb E\operatorname{Var}(f(Y)\mid X,R)$ 即得。逐行忽略未知端权的依赖并未发生。

**指数障碍。** 固定 $B=sn$，取 $u$ 为上式极大点，$x_\pm=-un\pm\sqrt{1-u^2}v$，$v\perp n$ 单位。取两端基础权各在这两个配置等权，所有边共同用同一正负号。对角核相等，非对角和对角之比为 $r$。其去常数谱值为 $(1-r)/(1+r)$。由 Haar 球帽给任意 $t\ge0$ 有 $\beta^{-1}\log F_0(\beta t)\to t$，故 $\log r=-\beta b d(s)+o(\beta)$。对合适的 $Y$ 源达到损失 $2r/(1+r)$。这是**允许任意外权的辅助模型**，可由正连续权近似，未证明真实 Wilson 外权能够实现它。要普遍改进指数，必须利用端权的额外实际信息。

## U3 · 允许变厚度和片间相互作用的切口判据

在 0 到 $j$ 时刻给定固定坐标集合的真路径外围 $\mathcal B$，保留所有未观测边的联合积分。记 $V_B=\operatorname{Var}(f(X_0)\mid\mathcal B)$。允许两类不重叠时间段的分割（段的端点可共用）。

- 一步段。相邻两片同时未冻的边有 $m$ 条，跨段的对数交比至多 $4m\beta$，故记 $c=\tanh(m\beta)$。
- 两步段。中片的未冻集合 $S$ 不共面元，前后两片可以各自保留任意相互作用。对同时在三片未冻的 $S'$ 使用 U2 的核，其他项进入两端单点权，记 $c=\tanh(\beta\sum_{e\in S'}d(s_e)/2)$。空切口取 $c=0$。

积分每段以外的左右部分只引入行列因子。对正反向条件期望的复合，用两个方向的 TV 振幅收缩给出平方范数界 $c^2$。即使段两端的边缘不同也成立，此时取算子与其伴随的积。条件 Markov 分解、范数次乘和嵌套方差给出
$$
 \boxed{L_j(f)\ge\mathbb E\left[(1-\prod_t c_t^2)V_B\right].}
$$
固定冻结几何时可逐外围选择最优分割。若未冻时空相互作用图本身分成独立连通分量，还可逐分量计算积再取最大，因条件乘积核的非常数奇异值由各个分量中最大者控制。不能只在每片内观察到分解就作跨时张量化。独立预抽的冻结几何可再平均。依赖未冻变量的自适应选择须重新定律。

因此在低能窗上，对任意 $\varepsilon>0$，
$$
 \mathbb E[V_B\mathbf1_{\{1-\prod c_t^2\ge\varepsilon\}}]\le 2jaE/\varepsilon .
$$
若未冻沿途只有 $m$ 条同时穿过的时间边，且存在 $j=o(1/a)$ 满足 $j e^{-2\beta m}\to\infty$，则 $\mathbb E V_B\to0$。类似地，若存在 $k$ 道不重叠的相干两步切口，每个至多 $b$ 条、$s_e\ge s>2$，则积至多 $\exp[-4k e^{-2\beta b/s}]$。当 $k e^{-2\beta b/s}\to\infty$ 而 $ja\to0$，在这些外围上的方差质量必趋零。此结论只对满足切口条件的事件收费，绝未假设好行在真实律下普遍出现。

**下一次进攻。** 对中心化物理源先测 U2 的加权静态方差，除以 $a$ 后与 $L_1/a$ 同表报告。若找一组非共面元块及事先给定的概率权，使 U2 右边的平均在完整低窗有 $ca\|f\|^2$ 下界，则该窗能量至少 $c/2$，窗外另取 $E$。仍缺这样的集体下界。另一路要求留下物理尺度的共同慢成分，避免 U3 中的亚物理时间瓶颈。只做固定颜色的更长管，再追原 BR3 的常量，无法保留非平凡有限质量理论。

## 来源和验证范围

U1 对 BR3 的逆向核验用 [Peyre 1.1.19 及证明](https://arxiv.org/pdf/1004.1602#page=20) 的独立对条件张量化。U2 用 [Cohen–Fausti 定理 5.1 及推论 5.2.1](https://arxiv.org/pdf/2309.02413#page=25) 的似然振幅与 TV 关系及[幂级数系数比引理](https://link.springer.com/article/10.1186/s13660-018-1772-1)；所需不等式已在此自证。U3 的单点权保留参照 [Douc 等引理 10 证明](https://arxiv.org/pdf/1202.2945#page=27)。U1 与 U3 可合并登记，U2 为另一条实质回攻，未采用的耦合设想、常数优化、对照和重放不单列。小程序只核有限代数与有理区间，未做真实四维大格生产积分、连续谱认证、Lean 或外审。
