# GT · 补齐其余读数后，单键独有的预测增益

**PROVED-DRAFT，GT4–5 的整体应用有条件。** [FR7](../etd62-wilson-stars-20270102/FAR.md) 和 [LT1](../etd62-wilson-stars-20270102/LOCALTEST.md) 碰到同一问题，少数键可以在局部噪声偏大的时候承担响应。本稿换条件化顺序。先给足别的键的未来读数，只在目标键上回退。GT3 对这部分给出整片和的幂次小量，所需物理输入只有满强度的热迹差和裸参数增长率。对同步回退的全部代价，GT4 给出只读左切口的熵张量化条件，允许常数以 h 的小幂发散。没有证明该条件在真实 Wilson 轨道成立，也没有由逐键结论推出旧的累计选键熵有界。

## GT1 · 满强度之后再选一个共同终点

沿用 [NS1](../etd60-wilson-cubes-20270102/NOISE.md) 的原始共同标架 Wilson 圆，$m=3L^3$，$Y=x+y$，$|Y_e|\le2$，$W$ 固定在对径满强度。独立布朗运动给 $z_t=tY+B_t$。记
$$
 M(t)=m g(t)=E\|E[Y|z_t,W]-E[Y|z_t]\|^2,\qquad
 \Delta=\log Z_{h-1}-\log Z_h .
$$
由 NS1 在 $\beta$ 的剩余互信息上界和[向量 I–MMSE](https://arxiv.org/abs/cs/0412108)，
$\int_\beta^{\beta+1}M(s)ds\le4\Delta$。因此可一次选 $\beta<s\le\beta+1$ 使 $M(s)\le4\Delta$，对全部 $t\in[c\beta,\beta]$ 共用。下列有限格结论在任何 $s>t$ 均可用。写
$$
 \delta=s-t,\qquad R=(z_s-z_t)/\sqrt\delta=\sqrt\delta\,Y+G,
 \qquad \mu=\mathcal L(R|z_t).
$$
增量噪声 G 对 $Y,W,z_t$ 独立。给定 $z_t=z$ 时写 $\nu=\mathcal L(W|z)$，$p_w(r)=d\mathcal L(R|z,w)/d\mu(r)$。它亦为给定 $z,r$ 后 W 对 $\nu$ 的密度。高斯似然相乘只读 $z_s=z+\sqrt\delta r$，因此
$$
 \nabla_{r_e}\log p_w(r)=\sqrt\delta\,d_{s,e},\qquad
 d_s=E[Y|z_s,W]-E[Y|z_s].
 \tag{GT1}
$$
这对应在[同一数据上作高斯检验](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Posterior-replicas-and-conditional-information-in-Gaussian-regression-September-27-2026/build/sections/03-gaussian.tex#L1-L23)的思路。这里是平移噪声的充分统计量，未借用无噪球面线性投影的仿射体积公式。

## GT2 · 对任意其余键的读数，一根键的对数 Sobolev 费用

$\mu_e=\mathcal L(R_e|z,R_{-e})$ 是 $N(a,I_4)$ 的混合，$|a|\le2\sqrt\delta$。给定其余键不改变本键的独立噪声。下式对任意这样的混合 $\rho$ 成立，混合分布可随全片读数改变。取 $\operatorname{Ent}_\rho F=E_\rho F\log F-(E_\rho F)\log E_\rho F$，
$$
 \begin{split}
 \operatorname{Var}_\rho f&\le P_\delta E_\rho|\nabla f|^2,\qquad P_\delta=1+8\delta e^{2\delta},\\
 \operatorname{Ent}_\rho f^2&\le C_\delta E_\rho|\nabla f|^2,\qquad C_\delta=4+(2+18\delta)P_\delta .
 \end{split}\tag{GT2}
$$
指数中的 2 要保留。比较两个端点的整个密度比会损失太多。参照[高斯卷积的对数 Sobolev 问题](https://doi.org/10.1016/j.jfa.2013.05.029)，下面直接证明所用维数一致版本。

记 $\gamma_a=N(a,I)$。方差分解的第一项由高斯 Poincaré 付 1。第二项为独立抽两个中心 a,b 后 $\frac12 E(\gamma_a f-\gamma_b f)^2$。沿 $a_u=(1-u)a+ub$ 积分导数，再用 Cauchy，平方差至多 $|a-b|^2\int_0^1\gamma_{a_u}|\nabla f|^2du$。由平方配方及算术几何均值，
$$
 \gamma_{a_u}\le e^{u(1-u)|a-b|^2/2}((1-u)\gamma_a+u\gamma_b)
 \le e^{2\delta}((1-u)\gamma_a+u\gamma_b).
$$
平均得第一式。再取 $\bar a=Ea$，$g^2=d\rho/d\gamma_{\bar a}$。中心化的指数似然经 Jensen 得 $\log g^2\ge-E|a-\bar a|^2/2\ge-2\delta$，而 $|\nabla\log g^2|\le4\sqrt\delta$。对 $fg$ 用[高斯对数 Sobolev 不等式](https://theory.stanford.edu/~jvondrak/MATH233-2018/Math233-notes.pdf#page=27)，
$$
 \operatorname{Ent}_\rho f^2
 =\operatorname{Ent}_{\gamma_{\bar a}}(fg)^2-E_\rho f^2\log g^2
 \le4 E_\rho |\nabla f|^2+18\delta E_\rho f^2 .
$$
对 $f-E_\rho f$ 用此式，再由 [Rothaus 中心化引理](https://arxiv.org/pdf/math/0607147#page=24) 加两倍方差，得 GT2。先在光滑截断函数上作证明，再按有限能量逼近。这里应用于 $\sqrt{p_w}$ 时，固定格上的对数梯度有界，高斯尾保证可积。

## GT3 · 逐键删去的代价可以全部付掉

令 $D_e=(z_t,R_{-e})$，称 $J_e=I(W;R_e|D_e)$。将 GT2 用于 $\sqrt{p_w}$ 在 $\mu_e$ 下的条件熵，积分 $R_{-e},w,z$。归一化项恰是 $E_{\mu_e}p_w$，故由 GT1
$$
 \sum_e J_e=E_{z}\int\sum_e E_\mu\operatorname{Ent}_{\mu_e}p_w\,d\nu(w)
 \le\tfrac14 C_\delta\delta M(s).
$$
将此式转回真实单键预测。任意单位向量方向，$\mu_e$ 对线性指数倾斜后的方差不超过 $1+4\delta$，因为倾斜保留独立的单位高斯方差，混合中心只作共同平移和权重调整。积分两次给同一参数的中心化亚高斯界。由 KL 的指数变分式再优化线性系数，两分布的均值差平方至多 $2(1+4\delta)$ 倍以 $\mu_e$ 作参照的 KL。给定 $D_e$ 或 $D_e,W$，$R_e$ 的条件均值是 $\sqrt\delta$ 倍相应 $Y_e$ 的条件均值，故
$$
 B_e(t,s)=E\|E[Y_e|D_e,W]-E[Y_e|D_e]\|^2,\qquad
 \boxed{\sum_e B_e(t,s)\le\tfrac12(1+4\delta)C_\delta M(s).}\tag{GT3}
$$
这是同一强度 t 上同时对 m 种缺一读数的**和**。没有乘 m。更一般地可用任意等大小 q 的不交分组代替单键，改 $C_\delta,1+4\delta$ 为 $C_{q\delta},1+4q\delta$，GT1 中仍是 $\sqrt\delta$。

若 $\Delta=O(h^{-1})$，$\limsup\beta/\log h\le b$，则共同选 s 后
$$
 \sup_{c\beta\le t\le\beta}\sum_e B_e(t,s)
 \le h^{-1+2b(1-c)+o(1)} .
$$
$b=11/(3\pi^2)$ 时，任何固定 $c>0$ 均有幂次余量。这是参数假定，未从渐近自由推导格距轨道。在 $2b(1-c)<1$ 及上述热迹假定下，对 [FR6](../etd62-wilson-stars-20270102/FAR.md) 近邻数上界 D，$b_e(z,t)\le4Dt$ 逐样本成立。将 $\operatorname{tr}R_{ee}$ 换成 $t$ 倍上述缺一预测差的条件平方均值后，近场加权积分至多
$4D\beta\int_{c\beta}^{\beta}\sum_e B_e(t,s)dt=o(1)$。若还要越过 $\beta$ 到 $T=(1+1/h)\beta$，改在 $[\beta+1/2,\beta+1]$ 选 s，代价 $M(s)\le8\Delta$，$T<s$ 对大 h 成立。对 LT1 的原高斯噪声能量权也可先截在 $K\log h$，其余用单键预测差平方至多 16 和四维高斯尾，在 $m=O(h^3)$ 时取 K 充分大即可。此处只替换响应，未将旧 LT1 的 V 误当作 W。

**为什么还缺一步。** 记 $F_e=E[Y_e|D_e]$。原同步响应恰为
$$
 d_{t,e}=E[E[Y_e|D_e,W]-F_e|z_t,W]
       +E[F_e|z_t,W]-E[F_e|z_t].
$$
第一项的总平方由 GT3 控制，第二项是通过其余未来键传回的分量。其余键可以冗余地记录同一隐变量，故不能把 $\sum J_e$ 直接当成整片互信息的上界。

## GT4 · 只检验未来读数的熵张量化

采用 [Caputo–Menz–Tetali 的近似张量化](https://arxiv.org/abs/1405.0608) 形式，对给定 $z_t=z$ 的 $\mu$ 假设
$$
 \operatorname{Ent}_\mu F\le\kappa\sum_e E_\mu \operatorname{Ent}_{\mu_e} F.\tag{AT}
$$
这里的单键更新率为每键一，不是全片一。没有援引高温充分条件。对 $F=p_w$ 积分给 $I(W;R|z_t)\le\kappa\sum_e J_e$，假定常数一致。第二次只对 $F=e^{\lambda u\cdot R}$ 用 (AT)。GT3 的单键倾斜方差界给
$$
 \operatorname{Ent}_{\mu_e}F\le\tfrac12\lambda^2|u_e|^2(1+4\delta) E_{\mu_e} F.
$$
确实条件对数矩母函数为 A 时，左边除条件期望为 $\lambda A'(\lambda)-A(\lambda)=\int_0^\lambda v A''(v)dv$。按 [Herbst 积分](https://www.tifr.res.in/~piyush.srivastava/teaching/mon-2018-toolkit/docs/entropy-1.pdf#page=1) 将整片同一不等式除 $\lambda^2$ 后从零积分，得线性亚高斯参数 $\kappa(1+4\delta)$。如 GT3 以 KL 控制均值差，
$$
 \boxed{M(t)\le\tfrac12 \kappa^2(1+4\delta) C_\delta M(s).}\tag{GT4}
$$
若共同 s、全部 $t\in[c\beta,\beta]$ 上 $\kappa\le h^{\alpha+o(1)}$，在上述参数假定和 $2\alpha+2b(1-c)<1$ 时，$\sup_t\beta M(t)=o(1)$。这一路没有要求 $tC$ 的大特征值平方和有界。

## GT5 · 检验可缩到两族，可容许例外读数

第一族只测 $F_j(r)=E[j(Y)|z_t=z,R=r]$，$j\ge0$，$E[j(Y)|z]=1$。由 $R\perp W|(Y,z)$，取 $j=d\mathcal L(Y|z,w)/d\mathcal L(Y|z)$ 即含 $p_w$。第二族只测线性指数。设各自常数为 $\kappa_1,\kappa_2$，则 GT4 中的平方改为乘积。检验本身无需生成 W。还可只在给定 t 的好读数集合施加一致常数。若例外概率 $\varepsilon_t$，直接条件化 GT4 后对好集合积分，得
$$
 M(t)\le\tfrac12\kappa_1\kappa_2(1+4\delta)C_\delta M(s)+4m\varepsilon_t .
$$
末项来自给定 z 后远端可解释的方差至多 $E[\|Y\|^2|z]\le4m$。未证明这两族常数的增长率或例外概率。若仅有 $\mu$ 的协方差上界，也不足以替代任意线性指数倾斜后的控制。

**第二族也可从带源场估计。** 只要所有 $z'$ 满足 $C(t,z')=\operatorname{Cov}(Y|z_t=z')\preceq K I$，将 R 以 $e^{u\cdot R}$ 倾斜后的协方差便是
$$
 I+\delta C(t,z+\sqrt\delta u)\preceq (1+\delta K)I .
$$
因为原增量高斯的均值被平移 u，而隐场多一个线性源。沿直线积分两次，GT5 的 $\kappa_2(1+4\delta)$ 可直接换成 $1+\delta K$。例如 [FR6](../etd62-wilson-stars-20270102/FAR.md) 的逐层相对条件若对所有源无超限成立，其分块估计取任意秩一正权，给 $K=4D/(1-Q_*)$。这个例子只解释逻辑蕴含。[SH2](SHELL.md) 在中段已经排除此处的逐源零超限前提。仅要求未乘 t 的协方差算子界是否可行仍须单独判断。

## GT6 · 将熵检验放回原始四维局部更新

上述未来增量的有效密度可能高度非局部。可改在 [FR1](../etd62-wilson-stars-20270102/FAR.md) 的定规下，保留余下时间层与远处 holonomy。记给定 z 的全场为 X，第 e 块 $X_e=(x_e,y_e)$ 只含切口两端相对的空间键，$X_{-e}$ 是其余**全部**变量。条件更新只读周围面、$z_e$ 和 $\beta-t$ 的跨步耦合，W 已积掉。固定待测 $F(R)\ge0$，记 $A(X)=E_G F(\sqrt\delta Y+G)$。若对所需的 A 有
$$
 \operatorname{Ent}_X A
 \le k\sum_e E\operatorname{Ent}_{X_e|X_{-e}} A,\qquad k\ge1,
 \tag{GT6}
$$
则 (AT) 对相应 F 成立，常数同为 k。没有要求只更新切口键能混合整个四维系统。A 只看切口，不可在 GT6 中任取只看余层的函数。

由[独立变量的熵张量化和熵的凸性](https://web.math.princeton.edu/~rvan/APC550.pdf#page=63)，
$$
 \begin{split}
 \operatorname{Ent}_{\mu} F
 &= E_X\operatorname{Ent}_G F+\operatorname{Ent}_X A\\
 &\le k\sum_e \left[E\operatorname{Ent}_{G_e} F
     +E\operatorname{Ent}_{X_e|X_{-e}} E_{G_e} F\right]\\
 &= k\sum_e E\operatorname{Ent}_{X_e,G_e|X_{-e},G_{-e}} F.
 \end{split}
$$
第二行把 $E_{G_{-e}}$ 挪到条件熵外，并把第一项的系数放大为 k。末行用条件熵链式法则。$R_{-e}$ 由 $X_{-e},G_{-e}$ 确定，改为只给出 $R_{-e}$ 后平均条件熵增大，得到 (AT)。同理 GT6 也能只在两端片边缘律上检验，此时右端变大，但更新失去显式四维局部性。这里没有证明 GT6 的 k 在真实轨道有允许的增长率。

[gain.py](gain.py) 用非乘积有限隐场、连续高斯增量和带噪远端标签做求积，核验条件得分、缺一信息的归一化、混合桥密度、AT 两族及重复记录反查。脚本只核有限例，未模拟 Wilson 连续极限。
