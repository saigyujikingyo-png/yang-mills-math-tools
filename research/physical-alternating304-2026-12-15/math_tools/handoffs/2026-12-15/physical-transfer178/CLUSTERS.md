# 共同报告落在哪些条件律附近

2026-12-17。由 [TF1–7](TRIM.md) 和 [CT34–53](../physical-contact176/MAJORITY.md) 推出。以下均在基本 \(SU(2)\) 四维 Wilson 的普通 S1 无界支，保留 CT1–2、EC4 的原历史、原尾、完整 Gauss 迹、实际整步、两片号和指定相。\(v_0=XL^2\ell,\ \ell=\log X,\ 8\mid L\)。物理周长归一为一，\(c=O(1)\)。不加 \(c\) 衰减，也不需要趋零时长上的热迹包络。

## 1　检验量可以在少数球上消失

令 \(C\) 是 [CT30](../physical-contact176/PAIR.md) 类型的报告，\(w\) 为时间带与 \(k_0\) 条横壁的共同半宽，\(D_*=\log(\lfloor L/64\rfloor/\max(1,w))\)，下文使用的厚度条件为
\[
                     D_*/(k_0\ell^2)\longrightarrow\infty .
 \tag{TF8}
\]
给定任意 \(0<\eta<1\)，任意固定 \(0<\epsilon<1/8\)。取 CT34–45 的各段输出。取 \(n=8,m=1024\)，按 CT56–57，令 \(H=M-|J|\le C_{\epsilon,\eta}X^\eta\)。段中有 \(r=\lceil D\ell\rceil\) 个中心报告，\(D>8192/(15\epsilon^2)\)。取 CT35 短组为某个相应的固定正宽。在同一对大组内两端插入主项后，若均报 \(j\in J\)，则段输出 \(a\in J\) 满足
\[
 \omega_j\{d(a,j)>2\epsilon\}=o(1)
 \tag{TF9}
\]
一致于保留行。这里 \(d(a,j)=h(\mu_a,\mu_j)\)，\(h^2=2-2{\rm Aff}\)，\(\mu_j={\cal L}(C\mid A=j)\)。只需固定精度的 CT45，没有把所有大组滤过后的原条件律当乘积。

在 TF4 取 \(a_0=4\epsilon,\ \tau=(2+H)^{-1/8}\)，得到至多 \(C_{\epsilon,\eta} X^{5\eta/4}\) 个中心 \(E\)。设 \(V_j\) 是任意 Hilbert 空间中范数至多一的表，满足
\[
 \|V_j-V_k\|\le D_1 d(j,k),\qquad
      \operatorname{dist}(j,E)\le8\epsilon\ \Longrightarrow\ V_j=0 .
 \tag{TF10}
\]
\(D_1\) 事先给定，\(\operatorname{dist}(j,\varnothing)=+\infty\)。条件用全部原号定义，未保留的行按原律积分。下文比较 \(V_A\)，不是用小标签算子替代 \(A\)。

16 段输出号中，若有以某个输出 \(a\) 为心、\(4\epsilon\) 为半径的球含至少九段的输出，就取满足的首个 \(a\)，记 \(\widehat V=V_a\)。否则令 \(\widehat V=0\)。假如其中至少九个落在 \(B(j,2\epsilon)\)，则一定有合格的球，且
\[
                      \|\widehat V-V_j\|\le 6D_1\epsilon .
 \tag{TF11}
\]
即使该球的中心属于拥挤号，TF10 也使 TF11 成立。由不同段用了同一函数值表，转到其他球时无坐标识别问题。

## 2　Hodge 项只收未覆盖的重复命中

沿 CT46 定义 \(t_j\)。置
\[
 F^0=\sum_{j\in J}t_j V_j,\qquad
 F=F^0+(1-\sum_{j\in J}t_j)\widehat V .
\]
则
\[
 \begin{split}
 E\|F-V_A\|^2&\le C(1+H)/X,\\
 E\|F-F^0\|^2&\le C/X .
 \end{split}                                              \tag{TF12}
\]
第一式照 CT47。第二式需要额外论证。若有任意两个真实大组报不同号，包括零，整个事件质量 \(O(1)\)，按 EC4–6 只对固定的 1024 组选位置取并。若全部同报某个 \(j\in J\)，在 CT57 之外 \(t_j=1\)，不需付费。余下所有大组均不报 \(J\) 内的号。若 \(\widehat V\ne0\)，所选心必不拥挤，选它所在的一段为锚，另取八个在球内的段。只留这九段各自两侧的大组不报 \(J\) 内号的事件。TF5 给每种选择的质量至多 \(C(1+H)\tau^8\le C\)。这里无需在 \(H\) 个被删号上逐号判别。付完所有固定组合便得第二式，常数独立于 \(H\)。

在固定报告决定时，照 CT48–51 对票求导。CT49 的质量界不涉及 \(V\)。按其余 14 段使用 TF9 时，对主项以外的部分按 CT11 付费，固定外段事件的总质量有界，故除 \(o(1)\) 质量外 TF11 可用。于是
\[
       v_0 E\|{\cal D}_0 F\|^2\le C_\eta D_1^2\epsilon^2+o(1).
 \tag{TF13}
\]
主项常数独立于 \(\epsilon\)。新决策只读原报告，主向量和全场积分提前固定，不随辅助扩散场改变。\(F-F^0\) 中只有 \(\widehat V\) 的不连续导数要移到 Hodge 权上。CT26–28 仍逐坐标适用，\(D(a)\le C k_0r/D_*\)。代入 TF12–13，
\[
 \begin{split}
 \sup_{v\le C_0 v_0}\sum_{j,k} w_{jk}(v)\|V_j-V_k\|^2
 &\le C_\eta(1+C_0) D_1^2\epsilon^2 + o(1)\\
 &\quad+C(1+C_0)\left({1+H\over X}+{k_0 r\ell\over D_*}\right).
 \end{split}                                              \tag{TF14}
\]
\(w_{jk}\) 是原扩散两端 \(A\) 的联合表，时间从零开始。这里的静态误差仍含 \(H\)，但乘 \(r\ell/D_*\) 的项已不含 \(H\)。只用朴素的 Hodge 费用时这两项都会含 \(H\)。

## 3　可能漏过检验的只剩多少类

取任意固定 \(\kappa,\sigma>0\)。在 TF14 中令
\[
 V_j=\min\{1,\,(\operatorname{dist}(j,E)-8\epsilon)_+/\kappa\}
                \sqrt{d\mu_j/d\nu},\qquad \nu=\sum p_i\mu_i.
\]
空集时前因子取一。这给 \(D_1=1+1/\kappa\)，与号数无关。当 \(d(j,k)\ge\sigma\) 且至少一方距 \(E\) 超过 \(8\epsilon+\kappa\) 时，有
\[
     \|V_j-V_k\|^2\ge1-(1-\sigma^2/2)^2\ge\sigma^2/2
                      \qquad (0<\sigma\le\sqrt2).
 \tag{TF15}
\]
这是把另一单位振幅投到直线后的剩余，用到内积非负。TF8 下先取层限，再依次让 \(\epsilon\)、\(\kappa\)、\(\eta\) 变小。由对角选择，存在同一报告的预定集合 \(S_X\) 满足
\[
 \begin{gathered}
  S_X\ \text{由至多}\ X^{o(1)}\ \text{个半径}\ o(1)
                   \ \text{的条件律球覆盖},\\
 \sup_{0\le v\le C_0v_0}
 \sum_{(j,k)\notin S_X\times S_X} w_{jk}(v) d(j,k)^2
                  \longrightarrow 0 .                     \tag{TF16}
 \end{gathered}
\]
取 \(\sigma\downarrow0\) 可放在最后，也可直接将 TF15 中的 \(\sigma\) 换成实际距离。上式的 \(S_X\) 在任何辅助路径之前固定，有限精度和物理几何始终先固定。它的原概率未必小。

**稀疏报告律的情形。** 若某固定 \(\delta_0,\alpha>0\) 使
\[
               \sup_j\sum_{k:d(j,k)\le\delta_0}p_k
                       \le X^{-\alpha},                    \tag{TF17}
\]
则按两个端点的同一边缘，TF16 可以去掉 \(S_X\times S_X\) 限制。只在质量 \(1-o(1)\) 的行内验证 TF17 也可，因为任一命中这些行的球可移到其中一个号，半径至多翻倍。特别可要求这些行在固定正精度下每行至多有 \(O(X^{1-\alpha})\) 个近邻。若原报告能以 \(1-o(1)\) 的概率读回 \(A\)，取各行正确率大于 \(3/4\) 的子集，彼此 TV 距离大于 \(1/2\)，TF16 即得 \(m_A/v_0\to\infty\)。

**更强的分离检验。** 若 \(m_A\le C_0v_0\)，则对每个固定 \(\sigma>0\)，
\[
     \sum_{j:\min_{k\ne j,\ w_{jk}(m_A)>0}d(j,k)<\sigma}p_j
                   \ge 1/4-o(1).
 \tag{TF18}
\]
这里从 TF16 直接推出须注意有没有近邻。固定格上 \(H_0\) 为紧连通积群上的一致椭圆扩散，任意正时长的核严格正（也可用下述无此要求的距离表）。因此极小值是对全部其他号取。没有 \(\sigma\) 近邻的号每个小球至多收一个，这些号在 \(S_X\) 内总质量 \(O(X^{-1+o(1)})\)，外面按 TF16 即可。若只给允许有零元的辅助投影，去掉 \(w_{jk}>0\) 的限制后仍成立。此版本允许所有坏球覆盖的号合计有固定质量。
