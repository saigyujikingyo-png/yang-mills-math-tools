# FX · 把同步回退压到一个向量右端的局部交换方程

**PROVED-DRAFT。** [GT4](GAIN.md) 需要两族熵张量化。这里连这两族检验也可放下。改付针对 $Y-E[Y|z]$ 一个向量右端的费用。结论适用于非乘积 Wilson 后验。未证明其跨截止增长率。

## FX1 · 缺的量是一阶高斯投影以外的信号

回到 [GT1](GAIN.md) 中从右侧选出的 s，记 $r=R=\sqrt\delta Y+G$，$\delta=s-t$。本文 X 是时间树定规后的**全场**，$\pi=\mathcal L(X|z)$，$\nu=\mathcal L(W|z)$，$\mu=\mathcal L(R|z)$，$p_w=d\mathcal L(R|z,w)/d\mu$。设
$$
 f=Y-E_\pi Y,\qquad A_w(X)=E_G p_w(\sqrt\delta\,Y+G),\qquad
 d_t=E[Y|z,w]-E[Y|z].
$$
$E_\pi A_w=1$，但 $A_w$ 一般不同于 $d\mathcal L(X|z,w)/d\pi$。[OpenAI 真空坍缩 III 的一阶高斯投影](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-III-Vacuum-waves-and-the-focusing-of-light-December-30-2026/build/main.tex#L13188-L13219)提示在估计范数前先取与噪声实际配对的分量。这里给出独立恒等式。对 $R-E_\mu R$ 乘 $p_w$ 积分，一边是 $\sqrt\delta\,d_t$，另一边把信号与噪声分开。由 GT1 和高斯分部积分，
$$
 d_t=E_\pi[f A_w]+\delta^{-1/2} E_{\pi,G}[G p_w(R)]
     =E_\pi[f A_w]+E[d_s|z,w]. \tag{FX1}
$$
后一项的平方平均至多 $M(s)$。这一消除适用于实际观测强度，完全保留 $A_w$ 对场的非线性依赖。

## FX2 · 任意反对称局部交换表示

每次只更新一块。切口 e 把 $x_e,y_e$ 成对更新，其余自由键各一块。记 $X^{(i)}$ 在给定其余场和 z 时独立重抽第 i 块。允许向量函数 $J_i(X,X^{(i)})$ 依赖 z，对交换两端反对称。取任意表示
$$
 f=\sum_i E[J_i(X,X^{(i)})|X,z]+b(X).
$$
例如按[交换对的核方法及条件二阶矩](https://tropp.caltech.edu/reports/PMT14-Deriving-Matrix-TR.pdf#page=8)，解
$\sum_i(I-P_i)F=f$，$P_i$ 是该热浴更新，取 $J_i=F(X)-F(X^{(i)})$，则 $b=0$。固定有限格和 z 下，剩余独立 Haar 坐标上的密度有正上下界，与乘积方差分解比较即得全更新生成元在常数正交补上的正隙，故中心化解存在。此存在性界随体积及源恶化，不作为物理输入。也可用有限次迭代并保留残差 b。

关键是只给切口计费。设
$$
 D_J(X)=\sum_{e\ \mathrm{切口}} E[J_eJ_e^\top|X,z],\quad
 L_w(z)=\|E_\pi[A_w D_J]\|_{\rm op},\qquad
 e_w=\sum_e E_\pi\operatorname{Ent}_{X_e|X_{-e},z} A_w.
$$
在固定 z 下，$E_\pi[(f-b)A_w]=\tfrac12\sum_e E[J_e(A_w-A'_w)]$，因为非切口更新不改变 $A_w$。沿左边的单位方向做带权 Cauchy，第一因子平方至多 $2L_w$，权重为 $A_w+A'_w$。另一因子平方至多 $4e_w$，因
$$
 (a-b)^2/(a+b)\le2(\sqrt a-\sqrt b)^2,\qquad
 \operatorname{Var}\sqrt A\le\operatorname{Ent} A .
$$
后式先归一 $EA=1$，再用 $1-(E\sqrt A)^2\le-2\log E\sqrt A\le E A\log A$。因此
$$
 \|E_\pi[(f-b)A_w]\|^2\le2L_w e_w .
$$
由熵凸性，可先在 $G_{-e}$ 固定时取条件熵。再把 $G_e$ 和 $X_e$ 放在一起只增大费用，最后将 $(X_{-e},G_{-e})$ 换成较少的 $R_{-e}$，正如 [GT6](GAIN.md) 的逐键步骤。故
$$
 E_{z,\nu}e_w\le\sum_e I(W;R_e|z,R_{-e})\le\tfrac14 C_\delta\delta M(s).
$$
这一不等式不以 GT6 的 k 存在统一上界为条件。

## FX3 · 去掉 w，留出数值残差

$E_{\nu} A_w(X)=1$。给定 z 和 w，若 $L_w\le2L$，使用 FX2。其余处直接用 $\|E_\pi[f A_w]\|^2\le16m$。由凸性及 Markov，$P_{z,\nu}(L_w>2L)\le E_{z,\pi}(\|D_J\|_{\rm op}-L)_+/L$。再对 b 用 Jensen。对任意 $L>0$，
$$
 \boxed{\sqrt{M(t)}\le\sqrt{M(s)}
   +\sqrt{L C_\delta\delta M(s)}
   +\sqrt{E_{z,\pi}\|b\|^2}
   +4\sqrt{\tfrac mL E_{z,\pi}(\|D_J\|_{\rm op}-L)_+}.}\tag{FX3}
$$
实际可先对 $X|z,R$ 平均 $D_J$ 再截超限，因为 $A_w$ 正是 R 端的重加权。若直接知道 $D_J\preceq L I$，第二项还可除以 $\sqrt2$。整个右边无需 W 的抽样，$M(s)$ 用 GT1 的 $4\Delta$ 替代。条件 $\Delta=O(1/h),\,\beta/\log h\to b_0$ 下，取 $L=h^\alpha$，若
$$
 \alpha+2b_0(1-c)<1
$$
且后两项各一致为 $O(\beta^{-1/2})$，即得所求。可采用的右端只含一个切口信号，不能把它当成所有函数的谱隙。只测矩阵的迹会多付随 m 增长的费用。

## FX4 · 逐块如何组合，以及一个容易错的地方

取 $a_{je}(X)=\sqrt{E[\|(J_e)_j\|^2|X,z]}$，j 标输出键。对任意分块向量 v，条件二范数三角给 $v^\top D_J v\le\sum_e(\sum_j\|v_j\|a_{je})^2$。所以行和与列和之积给 L 的一个上界。也可直接用 $D_J$ 的矩阵向量乘法，保留方向抵消。解方程时**仍要允许内部场更新**。只更新切口会让只依赖内部场的函数落入零空间，f 在这些函数上一般有投影。允许内部场更新且不在 $D_J$ 中支付它们，是因为配对的测试函数恰好只读切口。

[current.py](current.py) 在有内部隐自旋的非乘积场解全方程，检查切口单独求解会失败、非切口费用消去、局部熵转移、FX1 的一阶投影和有限次迭代残差。
