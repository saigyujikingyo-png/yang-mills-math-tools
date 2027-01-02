# RP · 条件副本的预测斜率与对称张量熵

**PROVED-DRAFT。** 沿用 [EH](ENTROPY.md)。这是另一种记录，避免谱基选择与相似度搜索。每端给定自己的切片 X，独立生成 m 个真对径片 $Y_1,\ldots,Y_m\sim p_{Z|X}$。每次用一份独立的条件周期场。另一端给定 Z 同样执行。以下的副本数与标记总数不同，每份记录仍含整个切片。

## RP1 · 让下一份信息由平均斜率控制

置 $Y_{m+1}$ 为新的条件独立样本。由条件独立和同分布，
$$
 a_i=I(X;Y_{i+1}|Y_1,\ldots,Y_i),\quad
 a_i-a_{i+1}=I(Y_{i+1};Y_{i+2}|Y_1,\ldots,Y_i)\ge0.
$$
这里用链式法则，未把连续变量的微分熵当作离散熵。记 $k=m+1$，则
$$
 I(X;Z|U)=a_m\le I(X;Y_1,\ldots,Y_k)/k.
$$
条件抽取的约束与 [OpenAI 140 的新观测和信息斜率](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Replacing-Gaussian-observations-in-memory-constrained-inference-September-27-2026/build/sections/05-hybrids.tex#L176-L215) 相似。本处采用同分布的条件副本，不需要高斯球面先验。如果复用原 Z 作为读数，条件独立的前提已失效。

## RP2 · 对称空间中只付占据数的熵

$\psi_X^{\otimes k}$ 在位置基上的测量产生上述 k 份读数。令
$\rho_{[k]}=E|\psi_X^{\otimes k}\rangle\langle\psi_X^{\otimes k}|$。由 EH2 中的 Holevo 界，信息至多为 $S(\rho_{[k]})$。关键是**每份纯向量本身对称**，平均态支撑在完全对称子空间，仅有交换不变则不够。用 $\rho$ 的本征基，热概率为 $p_i$，从 $i=0$ 开始。在此基对应的对称占据数基中，随机对角权 $N=(N_i)$ 满足
$$
 \sum_iN_i=k,\quad E N_i=k p_i .
$$
因为给定 X 时是多项分布，参数为 $\psi_X$ 在该基下各坐标模方。对角熵上界、总数约束和几何分布的最大熵给
$$
 S(\rho_{[k]})\le H(N)\le\sum_{i>0} g(kp_i),
 \quad g(t)=\log(1+t)+t\log(1+1/t),\quad g(0)=0 .
$$
无限序列先读有限个非首坐标，再用递增分区的极限。对每个均值 t，用相对熵与均值 t 的几何分布比较即得上界。对照 [OpenAI 265 的副本标签](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/A-two-dimensional-area-law-from-a-global-spectral-gap-September-24-2026/build/sections/05-replicas.tex#L39-L85) 和 [273 的熵比较](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-entropy-photon-number-inequality-September-24-2026/build/sections/01-preliminaries.tex#L31-L74)。此处的占据数只是计数基，不假设存在玻色粒子描述。

令 $M=\sum_i\sqrt{p_i}=e^{B/2}$。由 $\log(1+t)\le\sqrt t$，$g(t)\le 2\sqrt t$，且 $1\le M\sqrt{p_0}$。故
$$
 \boxed{\mathcal L\le\frac{2}{k}\sum_{i>0} g(kp_i)
 \le\frac{4(M-M^{-1})}{\sqrt{k}}.} \tag{RP}
$$
若知更短时间矩，$0<\gamma<1$ 时由 $\log(1+t)\le t^\gamma/\gamma$ 及第二项取 $1-\gamma$ 得
$$
 \mathcal L\le\frac{2k^{\gamma-1}}{\gamma(1-\gamma)}
 \left[\frac{Z(\gamma j)}{Z(j)^\gamma}-p_0^\gamma\right].
$$
非整数长度用谱定义，若要读普通盒则选 $\gamma j$ 为正整数。右端的 $p_0^\gamma$ 可用下界或零放宽。例若 $M\le 1.1$，取 $m=600000$ 则 (RP) 给 $\mathcal L<0.001$。这个副本数说明通用界仍很贵，未声称工程上可用。

## RP3 · 为什么热矩不能无偿删除

以主标签概率 $1-\varepsilon$、其余 N 个等分 $\varepsilon$ 的两端同步标签为例，未读时 $I(X;Z)=h(\varepsilon)+\varepsilon\log N$ 可任意大，纯度却只差 $O(\varepsilon)$。这时一次无噪声读数就能识别标签，故它只反驳由高纯度推出小熵。另取 X 为一组 d 个独立公平位，每个 Y 独立通过固定非零噪声、非全噪声的逐位二元信道。固定 m 时，单比特给定 m 个样本的后验仍严格非退化，再读一位的信息严格为正，总 $a_m$ 与 d 成正比。后者的平方根联合核是正定二态核的张量积。故不能只靠正传递和副本数得到无条件的统一损失保证。两例均为有限模型。
