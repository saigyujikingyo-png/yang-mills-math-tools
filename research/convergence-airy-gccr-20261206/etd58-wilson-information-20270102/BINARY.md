# BI · 纯度不够时，一定有一个可分辨的二值事件

**PROVED-DRAFT。** 沿用 [EH](ENTROPY.md)。这里要求时间对径和正传递。设 $p=p_{XZ}$，同一切片边缘为 $\mu$，标量
$$
 \alpha=\sup_S \{p(S,S)-\mu(S)^2\}
$$
取遍单张切片上规范不变的可测事件，两端使用同一事件。令 $P_1=e^{-A_j}$，$B=\log[Z(j/2)^2/Z(j)]$。则
$$
 \boxed{1-P_1^{1/4}\le\|p-\mu\otimes\mu\|_{\rm TV}
 \le\sqrt{\alpha(e^B-1)}.} \tag{1}
$$
因此若 $A_j\ge b=0.023$，$e^B>1$，必有
$$
 \alpha\ge(1-e^{-b/4})^2/(e^B-1).
$$
反向使用时要上界所有事件，不能用一组训练探针得到的下界代替。即使阈值失败造成的质量集中在极稀薄扇区，估计也计入该扇区。

## BI1 · 正传递如何把一次读数变成全谱界

对径核 $A=\sqrt{p}$ 是正半定 Hilbert–Schmidt 算子，正本征值为 $\sqrt{d_i}$，$d_i$ 是时间 j 的热概率。实正交本征函数为 $u_i$。令
$$
 v(x)=(d_i^{1/4}u_i(x))_i,\quad M=\operatorname{diag}(\sqrt{d_i}),
 \quad r(x)=\langle v(x),Mv(x)\rangle .
$$
$r=d\mu/dx$，$\|M\|_{\rm HS}=1$，$\int\|v(x)\|^2dx=e^{B/2}$。实际核在非零本征空间规范不变，故可选不变代表。定义矩阵值函数 $H(x)=v(x)v(x)^\top-r(x)M$。则
$$
 \int H=0,\qquad
 p(x,z)-r(x)r(z)=\langle H(x),H(z)\rangle_{\rm HS},\qquad
 \int\|H\|_{\rm HS}\le\sqrt{e^B-1}.
$$
第二式由核展开后逐点平方，第三式由 $\|H\|^2=\|v\|^4-r^2$，对 $(\|v\|^2-r)(\|v\|^2+r)$ 的平方根用 Cauchy。各级数在几乎处处有定义，矩阵可积，未用有限秩假设。

于是 $\alpha=\sup_S\|\int_S H\|^2$。固定 x，行差的正部积分至多 $\sqrt\alpha\|H(x)\|$，因为正部所在集合是一个允许的事件。对 x 平均得右界。左界用 $\int\sqrt{p\,r(x)r(z)}\ge1-\mathrm{TV}$，而此乘积方向的重叠至多为最大奇异值，后者不超过 $P_1^{1/4}$。若 $e^B=1$ 则已秩一。特别当 $e^B\le2$ 时，若全部对径同事件协方差至多 $0.000032$，已足够严格通过。

## BI2 · 给定一条具体慢模的额外证人

对任一非首副本 i，记 $t=\int |u_0 u_i|$。用 $S=\{u_0u_i>0\}$，由正交性及 H 的两项非对角坐标有 $\alpha\ge\sqrt{d_0d_i}\,t^2/2$。另一方面，两份密度 $u_0^2,u_i^2$ 的 TV 至少 $1-t$，故至少一个与 r 的 TV 达到 $(1-t)/2$。取对应的正差事件和 H 的该对角项即得
$$
 \alpha\ge d_i(1-t)^2/4,\qquad
 \alpha\ge d_i/(2+\sqrt2)^2 .
$$
后式用 $d_0\ge d_i$ 后极小化。若 t 小，正交模的符号可能难测，但其概率支撑不同。用热权衡量，**未**由格能小自动推出单一热权大。

## BI3 · 从二值事件到分层审查

把一张片分成有限格子 $\mathcal P$。记 $H_S=\int_S H$。该划分上的最大同事件协方差为 $\max_{I\subset\mathcal P}\|\sum_{S\in I}H_S\|^2$。若每个细事件的指示函数只在粗格内取条件均值，其所得向量的范数不超过该最大值的平方根，因系数在 $[0,1]$ 而范数凸。以 $\mu$ 为底，定义 $\widehat H=H/r$。因此
$$
 \sqrt\alpha\le \sqrt{\alpha_{\mathcal P}}+
 \tfrac12 E_\mu\|\widehat H-E_\mu(\widehat H|\mathcal P)\|.
$$
残差均值为零，故可从指示函数中减去 $1/2$。此处另给一个不需逐点估计残差的上界。若对 U、V 使用相同粗化，令 $\mathcal L$ 如 EH1。由真实律与保边缘提升律的 KL 关系和 Pinsker，
$$
 \alpha\le\alpha_{\mathcal P}+\sqrt{\mathcal L/2}.
$$
对随机读数也成立，将 $\alpha_{\mathcal P}$ 换成读数空间的事件上确界。因为提升律中的细事件由本端标签概率取均值，读数协方差核由相同通道作用于 H 后仍正半定。这个上界可能比 [LO](LOSS.md) 宽很多。

在同一盒上 $B$ 若一致有界且 $\alpha\to0$，(1) 便迫使纯度趋一。二值测试可依赖整个切片和截止。不能用预先固定支撑的单个 Wilson 环或局域场的弱收敛替代上确界。
