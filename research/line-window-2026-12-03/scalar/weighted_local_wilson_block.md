# 过去的稀有筛选对局部 Wilson 观测的影响

在四维各向同性周期 SU(2) Wilson 格上，取每个方向的周期至少为 4，单个面的权重为 \(\exp(\beta\,\mathrm{ReTr}\,U_p/2)\)。在链接构成的图中，两条不同链接共面时相邻。取两组链接 \(X,A\)，按包含周期回绕的最短路计，它们之间的距离至少为 \(d\ge1\)。把 \(X\) 也用于表示过去链接的联合构型，记 \(Y=U_A\)，\(k=|A|\)。以下最大相关 \(\rho\) 对两侧所有有非零方差的实平方可积函数取上确界，均值和方差均按筛选后的联合律计算。退化侧取 \(\rho=0\)。

## 一个对全部过去权重一致的界

任取可测的 \(W(X)\ge0\) 且 \(0<\mu W<\infty\)。对 \(q=9\beta<1\)、\(\beta\ge0\)，有
\[
\theta(K):=\sup_{x,x'}\|K_x-K_{x'}\|_{\rm TV}\le\delta:=\min(1,kq^d),
\qquad \rho^2_{W}(X,Y)\le\delta,\qquad K_x=\mu(Y\in\cdot\mid X=x).
\]
因此任意稀有的过去事件都可作输入筛选。该界直接适用于相距 \(d\) 的两次观测，常数与空间体积和过去事件的概率无关。

1. 单点条件总变差影响满足 \(C_{ij}\le(\beta/2)m_{ij}\)，其中 \(m_{ij}\) 为不同链接之间的共有面数。采用右侧作为比较矩阵，行和为 \(q\)。令 \(D\) 是未钉住的链接。Dobrushin 比较给出局部事件的行差至多为 \(\sum_{e\in A}[(I-C_{DD})^{-1}C_{DX}\mathbf1]_e\)。指标函数在每个支持坐标的振幅至多为 1。对 \(0<q<1\)，从 \(e\) 按 \(C/q\) 行走，路径和等于 \(\mathbb E_e[q^{\tau_X};\tau_X<\infty]\)，其中 \(\tau_X\) 是首次到达 \(X\) 的步数，至少为 \(d\)。故每项至多 \(q^d\)。当 \(q=0\)，不交链接独立。[单链接方差、Wilson 归一和影响矩阵](mixed_paired_spatial_block_entropy.md#钉住已读链接后的首达概率) · [Rebeschini 与 van Handel，推论 2.6](https://arxiv.org/pdf/1308.4117#page=8)
2. 过去权重只改变输入边缘律 \(\nu\)。令 \(Uf(x)=K_x f\)，\(U^*\) 是此联合律的反向条件期望。\(M=U^*U\) 在输出端正半定、自伴，且 \(\operatorname{osc}(M^nf)\le\theta(K)^n\operatorname{osc}(f)\)。对有界的中心化 \(f\)，有 \(\langle f,M^nf\rangle\le\|f\|_1\operatorname{osc}(f)\theta(K)^n\)。正谱的矩估计再用有界中心化函数的稠密性，给出 \(\rho_\nu^2=\|M\|_{L^2_0}\le\theta(K)\)。反向条件期望的振幅均按其边缘律取本质确界。[Polyanskiy 与 Wu，定理 1 及式 (9)](https://arxiv.org/pdf/1508.06025#page=5)

## 未来端也作局部筛选

令 \(0\le v(Y)\le1\)，并在保留的过去构型上几乎处处有 \(a_x=K_x v\ge s>0\)。在联合权重 \(W(X)v(Y)\) 下，输入边缘再乘 \(a_x\)，输出核变为 \(K_x^v=vK_x/a_x\)。对任意一对，选 \(a_x\ge a_{x'}\)。对任一事件 \(E\)，有
\[
a_x[K_x^v(E)-K_{x'}^v(E)]\le K_x(v1_E)-K_{x'}(v1_E)\le\theta(K).
\]
两行的总质量都是 1，取事件及其补集给出 \(\rho_{Wv}^2\le\theta(K^v)\le\min(1,\delta/s)\)，这里对保留的输入取本质上确界。Lean 引理 `YMTools.right_filter_event_budget` 核验其中的归一不等式。比较定理和条件期望的谱论证明列于上文。若 \(v\) 读取了更多链接，须把这些链接一并计入 \(A\) 和距离。

系数 \(1/s\) 可以精确取到。令一个信道以概率 \(r\) 原样显示输入比特，以概率 \(1-r\) 发出擦除符。全部显示值保留，擦除符以概率 \(t\) 保留，则每行接受率为 \(s=r+t(1-r)\)。对任意非退化输入先验，筛选后显示比特的概率为 \(r/s\)，擦除时条件均值等于先验均值。于是最大相关平方恰为 \(r/s\)。取 \(t=0\) 即可使筛选后的相关达到 1。

对普通 Wilson 测度，若只知局部筛选的未加权平均至少为 \(b>\delta\)，也可取逐输入下界 \(s=b-\delta\)。这是因为每个 \(K_xv\) 与各行在原输入边缘律下的均值相差至多 \(\delta\)。当 \(b>2\delta\) 时，代入即得严格收缩。

## 一块方环能说明多少

取 \(\beta=31/400\)，一个基本方环有 \(k=4\)。当 \(d\ge6\)，单侧筛选后 \(\rho^2\le4(279/400)^6\approx0.46060141\)。若另有逐输入的局部接受率下界 \(s=1/2\)，双侧筛选后 \(\rho^2\le0.92120282\)。当 \(\beta=2.299188\)，同一微观输入仅给出 \(\rho^2\le1\)。

有一项完全由 Wilson 作用控制的双侧例子。未来只保留基本方环 \(p\) 满足 \(\mathrm{ReTr}\,U_p>0\) 的构型。固定其中一条链接以外的全部场，该链接取 \(g\) 与 \(-g\) 的 Haar 体积相等，方环迹反号，其零集为 Haar 零测。翻转至多改变六个相邻面，每面的对数权重变化至多 \(2\beta\)。在每一对中，正迹一方所占的条件概率至少为 \(1/(1+e^{12\beta})\)。对其余未读链接积分，此下界对每个过去输入仍成立。上述 \(\beta\) 有 \(12\beta<1\) 且 \(e<3\)，故可用有理下界 \(s=1/4\)。当 \(d\ge8\)，任意过去重加权加上未来正迹筛选给出 \(\rho^2\le16(279/400)^8\approx0.89634186<1\)。

~~~bash
python3 -B math_tools/tool.py local-block-contraction --beta 31/400 --distance 6 --links 4
python3 -B math_tools/tool.py local-block-contraction --beta 31/400 --distance 6 --links 4 --next-acceptance-lower 1/2
python3 -B math_tools/tool.py local-block-contraction --beta 31/400 --distance 8 --links 4 --next-acceptance-lower 1/4
~~~

整张切片需要控制额外的信息。一个可解的例子由 \(V\) 个独立公平比特 \(X_i\) 及独立噪声输出 \(Y_i\) 组成，每位保真概率为 \((1+\lambda)/2\)，\(0<\lambda<1\)。无筛选时，条件期望在 Walsh 基上各阶特征值是 \(\lambda^j\)，故整组最大相关为 \(\lambda\)。只保留 \(X_1=\cdots=X_V\) 后，每个输出位和共同输入比特的相关仍为 \(\lambda\)。当 \(V\) 为奇数，输出多数票与输入的相关为 \(1-2\Pr[\mathrm{Binom}(V,(1+\lambda)/2)\le(V-1)/2]\)，随 \(V\) 增大趋于 1。仅用局部收缩推出任意整层筛选下的统一收缩，会被此例否定。

用于主线时，若目标是两次固定局部插入，可直接使用距离界。若目标是逐块相乘，须验证实际保留状态构成马尔可夫链，或控制略去链接所携带的记忆，并逐块支付确有依据的 \(s\)。向连续轨迹推广，还要在固定物理距离上控制随细化变化的支持、影响常数和目标可观察量。[整层未筛选的强耦合比较](marginal_contraction.md) · [原带权双臂估计](mixed_odd_paired_blocks.md)
