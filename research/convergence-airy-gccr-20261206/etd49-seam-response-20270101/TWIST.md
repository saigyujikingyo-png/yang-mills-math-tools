# WT · 只用一个空间绕圈，把真实发散反例推到幂次轨道

**PROVED-DRAFT，待外审。** [W3](WIL.md) 的配分上下界各损失 $O(V)$。这里借它控制总作用的尾部，再做一次保持树规范 Haar 体积的局部于绕回面的旋转，消除这笔体积指数。仍是未扭曲的全周期 Wilson 场，所有收费都在原作用上。$\beta\ge2$，时间周期 $N=2b$，$V$ 为四维格点数，$L$ 为四个周期格数的最大值。取一条空间方向 1，$M=V/L_1$ 是垂直截面的格点数。

**结论。** 沿固定物理盒，若 $V\to\infty$ 且
$$
 \frac{M^4 L^{10} V^5}{\beta}\ \longrightarrow\ 0,
$$
则 $A_{b,b}\to0$，因而 CR 的协方差积分趋于正无穷。在格数正比于 n 的固定形状上，$\beta=n^{43}$ 已足够。该幂次很粗。仍然**不能**给出对数裸耦合轨道的反例。

## WT1 · 原场的典型作用及绕圈精度

写 $\mathcal G=\{\beta S\le 80 V\}$。由 [W3](WIL.md) 在 $\beta$ 和 $\beta/2$ 的两向估计，
$$
 \Pr(\mathcal G^c)\le e^{-40V}\mathcal Z_N(\beta/2)/\mathcal Z_N(\beta)
 \le e^{-40V+28V} 2^{9V/2}\le e^{-8V}.
$$
令 $\eta=\sqrt{160V/\beta}$，$\epsilon=6L\eta$。下文只需 $\epsilon<1/16$。在 $\mathcal G$ 上面元误差的平方和至多 $\eta^2$。沿用 W3 的树规范和四个代表 $h_i$。

- 两轴整平面给 $|1-[h_i,h_j]|\le L\eta$。
- 每条非绕回键距单位不超过 $\epsilon$，每条绕回键距其代表不超过 $\epsilon$。证明如下。递归加入第 d 轴时，平行底片的横键从底部传到任意层最多累加 $\sqrt L\,\eta$，因为沿竖直方向的 d 向键全为单位，最后一条除外。第 d 轴的绕回键在根处是代表。沿底片树中一条边，底部键为单位，把它传至末层再计入最后的绕回面，得到两端绕回键之差至多这一整条带内的面元误差之和。从底片根到任意点的树路长至多 $3L$。各带面不重复，于是 Cauchy 给总差至多 $\sqrt 3 L\eta$。该绕回键若再被复制到后续各轴的高层，至多另加 $3\sqrt L\,\eta$。这也证明非绕回键的界。
- 记 $\theta_j$ 为时刻 j 固定基点沿空间 1 方向整圈的 SU(2) 共轭角，范围 $[0,\pi]$。在树规范下 $\theta_0$ 即 $h_1$ 的角。对连接两圈的时间矩形，时刻 j 的圈沿竖边平行移动后与原圈弦距至多 $L\eta$。因角为三球上到单位元的测地距离，故 $|\theta_j-\theta_0|\le(\pi/2)L\eta\le\epsilon$。

## WT2 · 典型作用下共轭角不集中

令 $h_i=a_i+\boldsymbol v_i$。在树规范下将**所有**空间 1 方向的绕回键左乘 $q(t)=\cos t+\boldsymbol u\sin t$，记作 $\Phi_t$。单位虚轴 $\boldsymbol u$ 的选择仅依赖未动的其他三个代表。若 $\max_{i\ne1}|\boldsymbol v_i|\ge\sqrt\epsilon$，取最大者方向，平局按固定顺序。否则取固定坐标轴，依次考虑三个选择。每个选择都给出保积可逆变换，逆为 $\Phi_{-t}$。这一步不是更换作用。记
$$
 w=(\beta M\epsilon)^{-1/2}.
$$
只需 $w\le1$。在大轴情形，由交换子界，对所有代表，包括 $h_1$，虚部垂直于 $\boldsymbol u$ 的长度至多 $\sqrt\epsilon$。在小轴情形，其他三根代表自动满足此界。

只有包含一对被改键的 $3M$ 个面会变。将其重排为 $A B C^{-1} D^{-1}$，其中 A 和 C 是这两条键，D 是另一方向的一条键。在旋转后，标量部为 $q(t)X q(t)^{-1} D^{-1}$ 的标量部，$X=ABC^{-1}$。有 $|X-D|\le\eta$。由 WT1，D 的垂直虚部长度至多 $2\sqrt\epsilon$，X 的至多 $3\sqrt\epsilon$。正负 t 平均后，共轭作用在垂直平面上乘 $\cos(2t)$，故面元平均作用增加不超过 $12\epsilon t^2$。因此对原构型 $U\in\mathcal G$ 和 $|t|\le w$，
$$
 \tfrac12\big(e^{-\beta S(\Phi_t U)}+e^{-\beta S(\Phi_{-t} U)}\big)
 \ \ge e^{-36}e^{-\beta S(U)} .
$$

对任一长度至多 $2\epsilon$ 的角区间 I，在大轴情形取 $E=\mathcal G\cap\{\theta_0\in I\}$ 限定到该情形。在小轴情形分别再要求 $|\boldsymbol v_1\cdot\boldsymbol u|\ge |\boldsymbol v_1|/2$，三个轴覆盖全部。对各自 E，将上式在 E 及 $[-w,w]$ 积分，换元为原配分的 Haar 坐标，得到
$$
 \Pr(E)\le\frac{e^{36}}{2w}
 \sup_Y\big|\{t\in[-w,w]:\Phi_t Y\in E\}\big| .
$$
这里右端的 Y 不必在 $\mathcal G$。只要其轨道途经 E，关于该轴的垂直长度 c 在轨道上不变，且
$$
 \cos\theta_0(t)=\sqrt{1-c^2}\cos(t+t_0)
$$
对某个相位 $t_0$ 成立。

小轴情形，在被计入的部分角导数绝对值为 $|\boldsymbol v_1(t)\cdot\boldsymbol u|/|\boldsymbol v_1(t)|\ge 1/2$，孤立退化点可略去，$c=1$ 的轨道不满足该条件。因此在每个单调段所占长度至多 $4\epsilon$。大轴情形，$c\le\sqrt\epsilon$。在单调段内
$$
 \left|\frac{dt}{d\theta}\right|
 =\frac{\sin\theta}{\sqrt{\sin^2\theta-c^2}} .
$$
对 $\theta\in[\alpha,\pi/2]$，$\alpha=\arcsin c$，有 $\sin\theta-c\ge(\theta-\alpha)/3$，由正弦凹性及 $c\le1/4$ 得到。被积函数至多 $1+\sqrt{3c/(\theta-\alpha)}$，另一半区间对称。故任一单调段上的总长度至多 $4\epsilon+4\sqrt{6c\epsilon}\le14\epsilon^{3/4}$。每条轨道至多三个段。合计四种选择，可用
$$
 \sup_{|I|\le2\epsilon}\Pr(\theta_0\in I)
 \le e^{-8V}+100e^{36}\epsilon^{3/4}/w .
$$

## WT3 · 转为原接缝积分的下界

在两副本的保留记录上，测试第一份的 $|\theta_b-\theta_0|\le\epsilon$。直配漏检率至多 $e^{-8V}$。错配时这两个角来自独立副本，误收率由 WT2 控制。按事件及补集分别作 Cauchy 得
$$
 A_{b,b}\le e^{-4V}+
 \sqrt{e^{-8V}+100e^{36}\epsilon^{3/4}/w}.
$$
而 $(\epsilon^{3/4}/w)^8=(6\sqrt{160})^{10} M^4 L^{10} V^5/\beta$。在给定假设下 $\epsilon\to0$ 且 $w\to0$。故 $D_b^*=-\log A_{b,b}\to\infty$，利用 CR1 得到所称结论。仅需一条规范不变圈，不需假设四个绕圈量独立。几何换元、典型场界及角导数均写在本页；代数及树路自测见 [wil.py](wil.py)。

本结果明确排除仅以“有固定物理厚度”及“裸参数趋于无穷”作为统一假设。它不排除恒物理轨道上的稳定性。
