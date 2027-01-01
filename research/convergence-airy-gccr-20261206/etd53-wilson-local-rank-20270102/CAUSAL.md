# CC · 六份真空坍缩稿的证明结构与 Wilson 谱的检验

**来源核读 / PROVED-DRAFT / CONDITIONAL。** 2027-01-02。OpenAI 数学库 [family 390](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/history.md) 的六份原稿，题名日期 2026-12-30，目录记入 12 月 31 日更新。逐份核对原始 TeX 的定理及以下证明选段，未做全稿逐行审计。记号沿用 [ETD52 MC](../etd52-dyadic-wilson-spectrum-20270101/COUNT.md)。[ETD45](../etd45-six-bridges-20270101/README.md) 已用 I 的端点结算和 IV 的分带停止，本次取不同的步骤。六稿的爱因斯坦方程结论均不作为后面不等式的前提。

## CC1 · 从设计几何到同一条脉冲的两个阈值

### I · 即使固定方向的极限全部存在，移动窗口仍能取到中间值

[I，1531–1576](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L1531-L1576) 的 Causal reduction 在已构造几何上证明可见性与到达顺序。一个细节是正规延拓只需覆盖视界的适当部分，尖端本身另作排除。[I，4443–4510](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L4443-L4510) 对剩余参数 s 和到达间隔、频移两读数取对数指数。固定接收角时，一条例外生成线给出 $(k_0,1-k_0)$，其他方向给 $(0,1)$。[I，4512–4561](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L4512-L4561) 先按反向流在吸引点停留的长度 L 和总飞行时间 A 取 $h=\min(L,A)$，再把两段累积增益相减，要求余量对全部 $0\le h\le A$ 一致。取随 s 移动的角能实现 $(k_0p,1-k_0p)$ 的整段极限。对 Wilson 计数，这提醒我们必须在随格距移动的 $E=x/s$ 检验重数。逐个固定低能阈值收敛不控制整个窗口。

### II · 首次到达的逆函数在分叉点怎样比较

[II，1198–1236](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-II-Gravitational-radiation-and-the-endpoints-of-null-infinity-December-30-2026/build/main.tex#L1198-L1236) 的 First arrival and the emission clock 先把发射时刻和方向映到首次到达。逆函数有局部双 Lipschitz 性，但同一终点可能有多条最早光线。这时单侧方向导数取所有最早光线末速度给出的线性读数的最大值。[II，1237–1326](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-II-Gravitational-radiation-and-the-endpoints-of-null-infinity-December-30-2026/build/main.tex#L1237-L1326) 的关键是用紧的拼接区保住极限射线，角度上也须排除晚发射仍回到普通紧区。有限格谱计数是阶梯函数，缺少这个可逆时钟。CC3 改用闭能窗的累计测度积分，重根按整个投影一次计入，不对阈值求导。

### III · 有限秩与稳定性之间缺哪一步

[III，16604–16666](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-III-Vacuum-waves-and-the-focusing-of-light-December-30-2026/build/main.tex#L16604-L16666) 的 Wave period map 将存活射线的局部输运增长率与本质谱半径比较。在允许的边界类别有等号，外侧有限总代数重数仍须处理。[III，16692–16759](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-III-Vacuum-waves-and-the-focusing-of-light-December-30-2026/build/main.tex#L16692-L16759) 中若 $U^n=H+K$，$\|H\|<r^n$ 且 K 紧并范数连续，H 只需强连同伴随强连续。对 resolvent 去掉 H 那一项后才有可积的范数连续余量。有限个有序读出与驱动通过三角依赖得到有限秩。严格分离圆与统一的主部余量不可省。另在 [III，17782–17834](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-III-Vacuum-waves-and-the-focusing-of-light-December-30-2026/build/main.tex#L17782-L17834)，波可以在固定厚度、指定极化与频带假设下重现气体的平均响应，常数可依赖频带。两处都没有给出加细时一致的秩。CC2 在有限格直接计算乘积特征的有效秩，避免从每个格子的紧性推一致结论。

### IV · 必须另证乘积读数不丢方向

[IV，3716–3790](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-IV-Stabilization-by-focused-gravitational-waves-December-30-2026/build/main.tex#L3716-L3790) 的 Paired stabilization 对可实现请求分开稳定两个方向，$\sigma=0$ 保留半单边缘空间和指定二次项，$\sigma>0$ 再收缩。[IV，4248–4277](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-IV-Stabilization-by-focused-gravitational-waves-December-30-2026/build/main.tex#L4248-L4277) 分别要求观测与控制。特别看 [IV，10386–10418](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-IV-Stabilization-by-focused-gravitational-waves-December-30-2026/build/main.tex#L10386-L10418)，已知的双线性读数并不自动给出所需的二次响应。原稿以四个有符号频率相消的波，利用相位对中心位移的二阶导数产生额外因子，还要同时控制线性响应的变化。这里取出的问题是，许多线性慢模在相乘后究竟张成多少方向。CC2 用同一物理片的实函数乘积直接检验，不引入可调的外加反馈。

### V · 有限记录估指数与控制正变差不同

[V，227–268](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-V-Stable-attractors-and-curvature-growth-in-vacuum-collapse-December-30-2026/build/main.tex#L227-L268) 的 Stable attractors 给出随剩余参数 $\rho$ 发散的曲率型读数，主项可有变号的对数周期因子。[V，3472–3550](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-V-Stable-attractors-and-curvature-growth-in-vacuum-collapse-December-30-2026/build/main.tex#L3472-L3550) 的 Estimating an exponent from a finite record 假定
$k=A\rho^{-\nu}(F(\log\rho+B)+O(\rho^\epsilon))$，其中 $A,\nu,\epsilon>0$ 且 F 连续周期、非恒零。对绝对值运行最大值 M，首次达 $e^{2n+2}$ 停止，用固定 Lipschitz 窗测 $\log M$ 在 $[y,y+1]$ 的加权逗留时间 $D_\psi(y)$。相邻逗留时间的对数比经过 n 次单位区间平均后在 n 处给出 $1/\nu$，误差指数小。零均值周期项的非零 Fourier 模每次平均乘模小于一的因子，固定周期很重要。若把此法直接用于加倍序列，像 $q_i=1+(-1)^i/4$ 这样的数列会被平均成常数，正变差却线性增长。这个数列只说明平均算法的局限。下文保留未平均的逐档上端。

### VI · 同一局部解、两个不同的全局阈值

[VI，224–291](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-VI-Black-hole-formation-and-the-concealment-of-vacuum-singularities-December-30-2026/build/main.tex#L224-L291) 的 Formation and concealment 在固定其余参数、沿仿射脉冲 b 变化时保留两发射者尾段的共同几何。黑区有内部要求 $b>B$，未来零无穷远完整要求 $b\ge C$，其中 $B<C$。恰在 C 光仍能抵达所有方向，仅首次到达时间趋于无穷，尾段隐藏要求 $b>C$。[VI，3142–3199](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-VI-Black-hole-formation-and-the-concealment-of-vacuum-singularities-December-30-2026/build/main.tex#L3142-L3199) 与 [VI，3245–3288](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-VI-Black-hole-formation-and-the-concealment-of-vacuum-singularities-December-30-2026/build/main.tex#L3245-L3288) 的长链估计要控制所有平移极限。反证时取归一化的近零伴随对，选片、平移得到多项式有界弱极限，用小指数权共轭排除核，还需高频估计防止弱收敛丢失全部质量；长截断交换子的小量是另一个步骤。没有这里的窗口一致界，不能由某个局部模型可控推出整条链可控。后面也区分“各档有界”与“上跳和有界”。

**核验边界。** [390 导读](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/docs/390.md) 与 [形式化映射](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/formalization.yaml#L1573-L1575) 区分挑战命题和实现。可对读实现文件 [I](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/OAI/MathematicalPhysics/VacuumCollapse/CosmicCensorship/CosmicCensorship.lean#L53-L85)、[V](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/OAI/MathematicalPhysics/VacuumCollapse/StableAttractors/StableNakedSingularities.lean#L38-L68)、[VI](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/OAI/MathematicalPhysics/VacuumCollapse/BlackHoleFormation/BlackHoleFormation.lean#L126-L209) 的顶层声明。没有在本地构建 Lean，也未检查定义与全部物理命题的完备对应。下文是独立推导。

## CC2 · 同一空间片的谱投影乘积给出相邻温度不等式

**有限格命题。** 用 MC1–3 的记号，取有限空间格的实 Wilson 转移核 T，已除首根并施加 Gauss 平均。只用 $T=T^*\ge0$、$\|T\|=1$、核逐点非负、所用正整数幂迹有限。后两种正性要区分。标准 Wilson 单步权为正的空间半权与时间 plaquette 核的乘积，Gauss 平均保持核非负，时间卷积的非负字符系数给算子半正性。所有积分用空间链变量的乘积 Haar 概率。若只看平移和中心作用的共同不变空间，可先做群平均，仍有正核。此时结论也仅限该空间，带符号的单独扇区不可照搬。

令 $P=P_E$ 为 $T\ge e^{-E}$ 的闭谱投影，$D=N(E)$ 包含真空和所有重根。取实正交归一基组成向量 $v(X)$，写 $p(X)=P(X,X)=|v(X)|^2$，$u(X)=v(X)/\sqrt{p(X)}$，零点任选单位向量。置 $c(X,Y)=u(X)\cdot u(Y)$。对整数 $k\ge1$ 定义
$$
 B_k(X,Y)=\sqrt{p(X)p(Y)}\,c(X,Y)^k,\qquad
 Q_k(E)=\|B_k\|_{\rm HS}^2=\iint p(X)p(Y)c(X,Y)^{2k}\,dX\,dY .
$$
这是特征 $\sqrt p\,u^{\otimes k}$ 的 Gram 核，非负定，迹 D，秩至多 $\binom{D+k-1}k$，与基无关。$0<Q_k\le Q_1=D$。有效秩 $D^2/Q_k$ 控制归一化乘积拥有多少独立方向。角度在同一个格子的两个场构型上计算，未假设可把低能向量搬到独立子盒。

对正整数 m 与正偶数 k，
$$
 \boxed{2\log D-\log Q_k(E)\ \le\ F(2m)+2kmE.}\tag{CC2}
$$
证明。将 $T^m(X,Y)\sqrt{p(X)p(Y)}\,dX\,dY/D$ 推到 c 轴。它非负且由算子收缩知总质量不超过一，缺额在 $c=0$ 补足。均值 $\operatorname{Tr}(PT^m)/D\ge e^{-mE}$。由 Jensen 与 Hilbert–Schmidt Cauchy，
$$
 D e^{-kmE}\le\operatorname{Tr}(B_k T^m)\le \sqrt{Q_k(E)e^{F(2m)}} .
$$
无需知道基态波函数。若核有负号，第一步概率解释失效。

## CC3 · 将乘积检验折回加倍正偏差

**条件充分式。** 按 MC3 取 $s_i=2^i s_0$，$s_0$ 偶且至少 4，$w_s=V/s^3$，$q(s)=F(s)/w_s$。对 $s=s_i$、$i\ge1$ 代入 $m=s/4,k=16$ 得
$$
 \log N(E)-sE\le \tfrac18 F(s/2)+\tfrac18\log[N(E)^6Q_{16}(E)] .
$$
令 $X_s=\max(1,2F(s/2))$，$I_s=\int_0^{X_s}[N(x/s)^6Q_{16}(x/s)]^{1/8}\,dx$。由 Tonelli，
$$
 e^{F(s)}=\int_0^\infty e^{-x}N(x/s)\,dx.
$$
尾段用 $N(x/s)\le e^{F(s/2)+x/2}$，积分至多 2，故
$$
 (q(s)-q(s/2))_+\ \le\ \frac{\log(2+I_s)}{w_s}.\tag{CC3}
$$
若右侧和一致有界且锚点 q 有界，则 MC3 给 $P(A)=O(1)$，并在 $s_M\asymp n,\ V\asymp n^3$ 得 $F(s_M)=O(1)$。这是对**投影方向**的充分条件，不是等价式。积分只读有限能窗，允许个别阈值损失很大。

例如若窗内 $Q_{16}\le C D^{-6}$，即有效秩至少 $D^8/C$，则 $I_s\le C^{1/8}(1+16w_s q(s/2))$。利用 $\log(1+q)\le q$，有
$q_i\le(1+1/w_i)q_{i-1}+\log(C'(1+w_i))/w_i$。因 $w_i=8^{M-i}w_M$ 且 $w_M$ 上下有界，乘积与误差和都一致有界，再代回 CC3 得正偏差可和。这里只给出便于证伪的强条件。严格正的 Markov 核 $T=rI+(1-r)\mathbf1\mathbf1^\top/D$（$0<r<1$）若取全部谱，$P=I$，$Q_k=D$，该强条件失败。因此仅凭核正性不能取得所需的有效秩下界。


## CC4 · 临界次数在短窗里已经被钉住

这是对强条件的反向检验。仅本段引用 ETD52 尚待独立复核的 SH1、MC1–2。在其四维周期 SU(2) 空间尺寸和裸参数假设下，取整数 $s\to\infty,\ s=o(H_+)$，$E_s=3c_*V/s^4,\ c_*=\pi^2/15$。$S=\log N(E_s)=(4c_*+o(1))w_s$。固定正偶数 k，取 $m$ 为最接近 $s/(2 k^{1/4})$ 的整数。则
$$
 F(2m)=(k^{3/4}c_*+o(1))w_s,\qquad
 2kmE_s=(3k^{3/4}c_*+o(1))w_s .
$$
故 CC2 强制
$$
 \log Q_k(E_s)\ge(2-k^{3/4}+o(1))S .
$$
对该窗口，$k<16$ 不可能一致给出 $Q_k\le C D^{-6}$。$k=16$ 恰能使能量项与加倍因子相配，却也不容许把指数改进为 $-6-\varepsilon$。这没有证明临界上界成立，甚至 $o(S)$ 级别损失也未必可和。可按档记录 $\log(D^6Q_{16})/w_s$ 的正部与所在能窗宽度。若量级反复为常数且窗宽不指数小，CC3 右侧的和会失败，应放弃该充分条件，不能据此判定真实正变差发散。

## CC5 · 若只问热迹有界，每档一个计数足够

取 $s_0$ 为 64 的倍数，锚点及回退五档 $q(s_0/2^j)$，$0\le j\le5$，均一致有界。可用 MC1 的锚点。则
$$
 \sup_i q_i=O(1)\ \Longleftrightarrow\
 \exists K\text{ 与加细无关},\quad
 \log N(16K w_i/s_i)\le K w_i/2\quad(1\le i\le M),
$$
其中 $K\ge\max(\sup q_0,2\log2/w_{\min})$。充分性按档归纳。若 $q_{i-1}\le K$，超过阈值的迹至多 $e^{F(s_i/2)-8Kw_i}\le1$，余下至多 $e^{K w_i/2}$。反向，若六个起始档和链上各档 q 皆不超过 C，取 $u=s_i/64$，有
$\log N(16K w_i/s_i)\le F(u)+K w_i/4\le(64^3 C+K/4)w_i$。选 $K\ge4\cdot64^3 C$ 即可。这个压缩只适用于有界性，切勿替换 MC4 的正变差检验。

## 复核

[causal.py](causal.py) 用 NumPy 构造有限实正核，逐个完整重根投影核对 CC2、CC3 阶梯积分、CC4 的标量指数配平和 CC5 的尾估计。脚本不采样 SU(2)，不验证 SH1，也不证明有效秩条件。有限测试仅用于检查代数、归一化和反例。
