# 条件尾的单面公式和物理极限的零值

本页用本层格步标时间。记 \(X\sim\mu_m\)，\(W\) 是固定的有限带读数，时间起点在 \([-w_0,w_0]\)。记 \(P_0\) 为字典序前列，\(\mathcal W_-=\sigma(W_{P_0})\)，\(\mathcal F_{\ge t}\) 表示全部空间起点、时间至少 \(t\) 的场。定义
\[
 \begin{split}
   \mathcal T&=\bigcap_n(\mathcal W_-\vee\sigma(X_{([-n,n]^4)^c})),\\
   \mathcal T^\pm&=\bigcap_n(\mathcal W_-\vee
                                      \sigma(X_{\{\pm t\ge n\}})),\\
   a&=I(W_0:\mathcal T\mid\mathcal W_-),\qquad
   a^\pm=I(W_0:\mathcal T^\pm\mid\mathcal W_-).
 \end{split}
\]
第一行的区域指四维立方体的补集。交与并始终按写出的次序，条件域按律完备化。

## 1　单靠完整隔层估计，可删掉任意一面

只要有 [P8](../physical-rg83/INPUT.md) 式单边条件熵界、时空平移不变性和 [Q1](../physical-codim84/PAIR.md) 的完整外壳版本，就有
\[
 \boxed{\qquad
   a=a^+=a^-=\lim_{T\to\infty}
           I(W_0:\mathcal F_{\ge T}\mid\mathcal W_-).
       \qquad}                                                     \tag{T17}
\]
条件熵取极限所需的密度上下界也按 (P8) 取。这里不需要谱、反射正性或两臂条件独立。因此适用于第 84 轮[直柱 (V4)、(V5)](../physical-codim84/CYLINDER.md) 的固定层极限，即使未选取 [T9](LOCAL.md) 可用的物理子列。特别，给全部条件尾、只给未来条件尾或只给过去条件尾，三者对 \(W_0\) 的条件分布几乎处处相同。后一句由包含关系和条件互信息为零得到。

**随带厚的预算。** 以 (T10) 的空间信息率记
\[
   f_r(s)=\bar I_m\big(X_{[-r+1,0]}:\mathcal F_{\ge s}\big),\qquad s\ge1,
\]
左边变量按空间列取从 \(-r+1\) 到 0 的全部本层边。它随 \(s\) 非增，且
\[
                  f_r(1)\le C_m(1+\log(2+r))^{120}.              \tag{T18}
\]
说明如下。把空间按边长 \(n=r^2\) 的立方体分块，从大立方体中逐块按链式读出左侧带，与全未来作互信息。每块的条件项不超过该块 \(A\) 的带与其四维全部补集的互信息，因为前块与未来都在补集。取大立方体边长为 \(n\) 的整倍数，故只须给一块费用再除以 \(n^3\)。在 \(A\) 外披厚 \(\lambda=\lceil(\log(2+r))^{120}\rceil\) 的完整壳。壳的费用按 (P8) 不超过
\(C_m[(n+2\lambda)^3(r+2\lambda)-n^3r]\)，其余按 (Q1) 不超过
\(C_m(1+n^3r)^2 e^{-c_m\lambda^{1/60}}\)。大 \(r\) 时 \(\lambda=o(r)\)，除以 \(n^3\) 后得 (T18)。有限个小 \(r\) 改常数即可。所用 (Q1) 从有限律到全补集的过限见 (V5) 的证明。

**选择前后间距。** 在 (V5) 取 \(B=[-L,L]^3\)，\(r=\lceil(\log(2+L))^{120}\rceil\)。对某个 \(L^{1/4}\le T\le L^{1/2}\)，将过去那面扩大到全空间带 \(\mathcal Y^-\)，时间为 \([-T-r,-T-1]\)，把未来那面扩大到 \(\mathcal A=\mathcal F_{\ge T+1}\)。由 [T10](LOCAL.md) 的逐列链式下界，
\[
 \frac{I(W_B:\mathcal Y^-\vee\mathcal A)}{|B|}
   \le \bar I_m(W:\mathcal Y^-\vee\mathcal A)
                  +\frac{h(W_B)}{|B|}-h_{\mu_m}(W).
\]
最后的熵差与 \(T,r\) 无关，趋于零。第一项等于
\(\bar I_m(W:\mathcal A)+\bar I_m(W:\mathcal Y^-\mid\mathcal A)\)。
按给定 \(\mathcal A\) 的 (T11) 交换后项的左右，
\[
 \begin{split}
   \bar I_m(W:\mathcal Y^-\mid\mathcal A)
    &=\bar I_m(Y^-:\sigma(W_x:x\in\mathbb Z^3)\mid\mathcal A)\\
    &\le f_r(T+1-w_0)-f_r(2T+2).
 \end{split}
\]
这里左带末端是 \(-T-1\)，给 \(W\) 和 \(\mathcal A\) 的联合资料至多相当于给从 \(-w_0\) 开始的完整未来。右端的差由 (T10) 中同一 \(Y^-\) 的两个条件熵相减得到。

在上述范围内取 \(T\) 为 4 的整幂。各区间 \([T+1-w_0,2T+2]\) 对大 \(L\) 互不相交。相应的非负差之和至多 \(f_r(1)=O_m((1+\log\log L)^{120})\)，而候选间距数为 \(\asymp\log L\)。故可选 \(T=T(L)\) 使该项趋零。此时 \(Tr=o(L)\)，(V5) 仍给双面极限 \(a\)。又
\[
  \bar I_m(W:\mathcal A)
       =I(W_0:\mathcal F_{\ge T+1}\mid\mathcal W_-)\to a^+
\]
由反向鞅收敛。于是 \(a\le a^+\)，反向由包含显然。交换时间方向同理，得 (T17)。

若按每列独立的连续次序读，同样结果按次序数取期望成立。确实，(V4) 给左端期望，每个 \(T\) 的单面项也以同一链式夹逼给 (T10) 的空间率，取 \(T\to\infty\) 即可。再由逐次序的包含关系，两种相等对几乎每个掩码保留率、几乎每个掩码成立。未断言对每个固定保留率都成立。

## 2　实际物理提取的条件尾预测增益为零

对 [LOCAL §1](LOCAL.md) 的任一共同物理极限，取 \(m\) 充分大以使用 (Q1)。由 (T14) 对齐格步并用 (T9)，
\[
 \boxed{\qquad
     d_m^3 I_{\mu_m}(W_0:\mathcal F_{\ge T}\mid\mathcal W_-)
         \le e_P\!\left((T-w_0)/d_m-2\epsilon_m\right),
       \qquad a(\mu_m,W)=0 .\qquad}                               \tag{T19}
\]
第一式的实参为正，实参至少 1 时可再取 \(C/((T-w_0)/d_m-2\epsilon_m)\)。第二式由 (T17)。所有字典序、任一坐标轴、任一固定有限带同样成立。此处保留了实际 \(d_m^3\)，没有先让局部条件熵趋零再乘细层列数。

还可直接给直柱有限尺寸的费用。取奇数物理 \(L\) 和 [T13](LOCAL.md) 中的内盒 \(B\)，本层边长 \(n=Ld_m-2a_m\) 为奇数，故可平移为中心盒。令 \(T=\lfloor\sqrt n\rfloor\)，\(\lambda=\lceil(\log(2+n))^{120}\rceil\)，\(\Gamma=B\times[-T,T]\)，则
\[
  |B|^{-1} I_{\mu_m}(W_B:X_{\Gamma^c})
                               \le C_{m,W} n^{-1/2+o(1)}.         \tag{T20}
\]
按 (V5) 先缩到宽 \(\lambda\) 的上下两面 \(D^-,D^+\)。外壳之外由 (Q1) 付比任意负幂更小的余项，侧壁按列付 \(O_m(\lambda(T+\lambda)/n)\)。其余用
\[
 I(W_B:D^-,D^+)
       \le I(W_B:D^-)+I(W_B,D^-:D^+).
\]
两项的空弧均至少 \((T+1-w_0)/d_m-2\epsilon_m\)，两端各自可放进宽 \(O_m(T+\lambda+w_0)\) 的本层带。用 (T13)，其中 \(k\asymp_m\sqrt n\)，右端每物理三体积至多 \(O_m(n^{-1/2+o(1)})\)。这就证明 (T20)。此证明也能独立于 (T17) 给出 (T19) 的零值。

**零值的含义。** 对固定 \(W\) 和几乎每个 \(p\in(0,1)\)，独立以概率 \(p\) 选列得集合 \(M\)。记 \(\mathcal T_M\) 为把 \(\mathcal W_-\) 改为 \(\sigma(W_M)\) 后的条件尾。几乎每个 \(M\) 满足
\[
 I_{\mu_m}(W_A:\mathcal T_M\mid W_M)=0
                       \quad\text{对所有 }A\subset M^c\text{ 有限}.
\]
先在原点未选时用 (V4) 的掩码积分和非负性，再用空间平移、对可数个有限翻转的绝对连续性。逐个加入 \(A\) 中元素时，原条件尾包含在加列后的条件尾中，链式法则给结论。特别，\(\mathcal T_M\) 中任何仅依赖整带 \(W\) 的事件都已由 \(W_M\) 决定。此结论允许零密度的全局相标签，未证明普通四维尾为平凡域，也未证明任一给定局部观测具有指数衰减。
