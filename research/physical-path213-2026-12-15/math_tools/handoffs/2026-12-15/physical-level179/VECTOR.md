# 一次有界向量报告省掉一个对数

2026-12-17。沿 [TF1–16](../physical-transfer178/CLUSTERS.md)，保持 [CT1–2](../physical-contact176/INPUT.md) 的四维基本表示 \(SU(2)\) 普通 S1 无界支、真实正传递核、原尾与原历史。\(X,\ell=\log X,v_0=XL^2\ell\) 和 \(A,M\) 如该处。\(C\) 仍取 CT30 的几何，半宽 \(w\) 原时间带交 \(k_0\) 张横壁的并，允许该区域内全部原边。本页用
\[
 D_*=\log{\lfloor L/64\rfloor\over\max(1,w)},\qquad
                    k_0\ell/D_*\longrightarrow0 .            \tag{LV1}
\]
只用 \(c=O(1)\)，不加 CT3 或趋零热时的包络。固定原物理布局、精度和有限段数后按原历史取参考外盒、相容细化、外盒和层限。\(w,k_0\) 可随层及相容实格变化。

## 一　每行的均值足够

给定任意可测、有界实 Hilbert 向量 \(\phi(C)\)，范数至多一。空间可随格改变，可先取有限维或可分空间的强可测向量。取
\[
 V_j=E[\phi(C)\mid A=j],\qquad d(j,k)=\|V_j-V_k\|.
 \tag{LV2}
\]
决策用到的均值表事先按原场确定。对每一固定的 \(C_0,\sigma>0\)，有
\[
 \boxed{\quad
 \frac{P_\sigma(d)}M \le 1-p(C_0v_0)+o(1),\qquad
 P_\sigma(d)=\max_{I:\ d(j,k)>\sigma\ (j\ne k\in I)} |I|.
 \quad}                                                     \tag{LV3}
\]
这里 \(p(v)\) 指平稳辅助扩散两端 \(A\) 不同的概率。每组中心还可用 [TF21](../physical-transfer178/TEST.md) 的同一个点规和平移不变辅助谱窗。对于 \(P_\sigma(d)\) 个中心，除 \(o(M)\) 个线性方向外，都可保留在 \(\lambda=o(1/v_0)\)，并且原两对半移的片对同时可见，结论按迹再去余维作出。LV3 对每格任意选定的一份报告一致。

证明。取固定精度 \(0<\epsilon<1/8\)。取 [CT56](../physical-contact176/VARIABLE.md) 的 \(n=8,m=1024\)，16 个读数区。每区在固定正距的时刻读 \(R\) 次 \(\phi(C)\)，几何可随固定整数 \(R\ge2\) 选定，离两侧的大组有与 \(R\) 无关的固定正距。令 \(0<\eta<1\) 固定。只要求 [CT19–21](../physical-contact176/READ.md) 中有限个短组和 [CT46–51](../physical-contact176/MAJORITY.md) 中大组的位置、虚票和谱校验。总分 \(O_R(1)\)。删去分数大于 \(X^{-\eta}\) 的行，余集 \(J\)，\(H=M-|J|\le C_R X^\eta\)。实际票截断为 \(X^{-\eta/2}/2\)。

为明确不使用 CT3 的位置，给每个保留行使用真实固定正长四胞短组，及该行两端大组的主项。按 EC7–9 与 CT36，每组的非主余项迹范数总和 \(O_R(X^{-\eta})\)，各次同号质量与 \(X_cp_j\) 相差 \(o_R(1)\) 且有正下界。按 CT20 的有限次组错率替换，保留内弧不积分时仍可用 CT11 给两边同号插入换主项，所得记录律 \(\omega_j\) 满足
\[
     \sup_{j\in J}\|\omega_j-\mu_j^{\otimes R}\|_{\rm TV}=o_R(1),
                 \qquad \mu_j={\cal L}(C\mid A=j).            \tag{LV4}
\]
下标 \(R\) 表示固定 \(R\) 后趋零，非对 \(R\) 一致的速率。这里只用 EC2、EC4、EC8 和固定正间距的真实核。大组之间的余核常数可以依赖 \(R\)，梯度主项中的常数不依赖它。

每段把样本平均 \(\bar\phi\) 送到均值表中最近的 \(V_a\)，\(a\in J\)。因
\(\|\bar\phi-V_a\|\le\|\bar\phi-V_j\|\)，独立表的均方误差不超过 \(1/R\) 给
\[
 \sup_{j\in J}\omega_j\{d(a,j)>2\epsilon\}
                       \le 1/(R\epsilon^2)+o_R(1).             \tag{LV5}
\]
这一步没有乘向量维数或候选号数。

## 二　固定次数的误差如何进入稀有换号

按 [TF1–7](../physical-transfer178/TRIM.md) 使用上述段输出及伪距 \(d\)，\(a_0=4\epsilon,\ \tau=(2+H)^{-1/8}\)。取拥挤中心集 \(E\)，\(|E|\le C(2+H)^{5/4}\)。给任意 Hilbert 表 \(W_j\)，\(\|W_j\|\le1\)，关于 \(d\) 的 Lipschitz 常数至多 \(D_1\)，且距 \(E\) 不超过 \(8\epsilon\) 时 \(W_j=0\)。沿 TF11–14 作试函数
\[
 F^0=\sum_{j\in J} t_j W_j,\qquad
 F=F^0+(1-\sum_{j\in J}t_j)\widehat W .
\]
仍用首个有九份输出同意的 \(4\epsilon\) 球，没有便取零。TF12 完全不涉及 LV5 的误差，故
\[
 E\|F-W_A\|^2\le C(1+H)/X,\qquad
 E\|F-F^0\|^2\le C/X .                                       \tag{LV6}
\]
在固定段输出后微分。按 CT48–50，每次参与的源有一处外组不报 \(j\)，两者同时发生的 \(X_c\) 倍总质量不超过固定常数。保留另一个段内的报告时，将该段两侧的同号插入换主项，定 \(j\) 后失败只付 LV5，主项外质量求和有界，换项总费 \(o_R(1)\)。对固定 16 段和大组位置作有限并后，
\[
 v_0 E\|{\cal D}_0 F\|^2
 \le C_\eta\{D_1^2\epsilon^2+1/(R\epsilon^2)\}+o_R(1).
 \tag{LV7}
\]
若在此处将 LV4 直接用于无插入的原联合律，误差还要乘 \(X_c\)，不够。按 CT27–28 再用 \(D(a)\le C R k_0/D_*\) 及 LV6，即得
\[
 \sup_{0\le v\le C_0v_0}
 E\|W_{A(U_0)}-W_{A(U_v)}\|^2
 \le C_{\eta,C_0}(D_1^2\epsilon^2+1/(R\epsilon^2))
       +o_{R,\epsilon}(1)+C_{C_0}{R k_0\ell\over D_*}.
 \tag{LV8}
\]
将 \(R\ge\epsilon^{-4}\) 在层限前固定，层限后令 \(\epsilon\downarrow0\)。为证 LV3 可固定 \(\eta=1/4\)。对 \(\sigma\) 分离中心去掉所有距 \(E\) 不超过 \(\sigma/2-8\epsilon\) 的中心，每个拥挤中心至多去一处。充分小 \(\epsilon<\sigma/64\) 时余下中心的半径 \(\sigma/4\) 帐篷满足 LV6–8 的零值要求，\(D_1\le4\sqrt2/\sigma\)。用 TF19–22 即得 LV3。若要 [TF16](../physical-transfer178/CLUSTERS.md) 的结论，可在 LV8 取 \(W_j=\min(1,(\operatorname{dist}(j,E)-8\epsilon)_+/\kappa)V_j\)。一个端点远时用
\[
 \|V_j-V_k\|\le\|W_j-W_k\|
    +|\min(1,(\operatorname{dist}(k,E)-8\epsilon)_+/\kappa)-1| .
\]
对非单位长度的 \(V_j\)，不能直接用 TF15。可改取单位向量
\(V'_j=(V_j,\sqrt{2-\|V_j\|^2})/\sqrt2\)，其 Lipschitz 常数至多一，且 \(\|V'_j-V'_k\|\ge d(j,k)/\sqrt2\)、内积非负。以此作截断，即可使用 TF15，最后再定 \(\eta\downarrow0\)。因此有奇异部分仅在 \(X^{o(1)}\) 个 \(o(1)\) 小球内部的结论，仍不声称这些球总质量趋零。
