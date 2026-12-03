# 一组带增量的频率上端与可逐项支付的正权读法

沿用 [seed10-explore](../corner-team/seed10-explore.md) 的源、相、旋转标签、稠密性、反射正性和原提取条件。这里核对真实带布局，并给出新的频率包络和正权试验。下述上端是对原场**可测份额的限制**。要推出正隙，须用原作用同时证明非消失的下端。

## 1　真实两片和可用的子分配

在普通周期 Wilson 格，时间两端片为 \(0,P/2\) 的切向空间链接。归一化向量
\[
 u=m/\sqrt D,\qquad
 m=(\sqrt{w_{j,q}}\,E[F_{j,+}\mid\zeta])_j,\qquad D=\|m\|^2>0
\]
在两片的真实联合律上。右簇中心高 \(T/2\)，另一臂读其完整反射。各分量做垂差 \(U_{e_2}-I\)，因此每个分量均值为零。正第一轴空间平移一格为 U，周期 M 格。以链接正向起点按第一坐标给两片一起分层，每根跨层边只归一次。

令 \(A_j\) 是给定起点依次揭示至 j 时新增的条件投影，再对 M 个起点等权平均。也可取 [上游式 (6)–(7)](../corner-team/seed10-explore.md) 的预解式差，或其**按相同平移规则**截取的非负算子部分。要求
\[
  A_j\ge0,\quad B=\sum_j A_j\le I,\qquad A_{j+1}=UA_jU^*.
\]
硬投影在中心化空间上 B=I。预解式在完整四维空间上先构造再压回两片。率、选择及积分区间随层等变即满足条件。写
\(p_j=\langle u,A_j u\rangle,\ w=\sum p_j\le1\)。保留原分母 D。若仅有不等变的逐项标量下端，可喂给非负权试验，不直接喂给带符号 Fourier 和。

## 2　有限格的全部频率

取 \(s_l=2\pi l\sqrt T/P\)，定义
\[
 W_l=\sum_j e^{2\pi i lj/M}A_j,\quad
 \sigma_m=\|\Pi_m u\|^2,\quad
 \alpha_m=\langle\Pi_m u,B\Pi_m u\rangle ,
\]
其中 \(\Pi_m\) 为 U 的字符投影。B 与 U 对易，\(0\le\alpha\le\sigma,\ \sum\alpha=w\)。有
\[
 \boxed{\quad
 |\widehat p_l|\le\sum_m\sqrt{\alpha_m\alpha_{m-l}}
        \le\sum_m\sqrt{\sigma_m\sigma_{m-l}} .\quad}                 \tag{1}
\]
因为 \(UW_lU^*=e^{-2\pi i l/M}W_l\)，只留相差 l 的块。对块上两个向量，将 \(A_j^{1/2}\) 作用于两边，按 j 用一次 Cauchy，即得 (1)。一般混合态也可先纯化。将 m 映到 \(U^k\) 的相位，或将相位粗分箱，均只能增大右侧亲和度。第二份量必须先平移再入箱。

## 3　角平均给相位极限

固定物理 \(R>0,\ \theta=2\pi/q,\ T=R\cot\theta,\ \epsilon=R/\sqrt T\)。只用 \(T>6\) 的 q。固定 q，取 \(ka\to R\) 且所有整数倍用**同一**整数 k。先逐布局在原固定周期细化，再沿原序列扩盒，最后 q 趋无穷。不使用微观旋转对称。记 \(\varphi\in[-\pi,\pi)\) 为 \(U^k\) 的主相位。则
\[
                 \varphi/\epsilon\ \Longrightarrow\ N(0,\Delta) . \tag{2}
\]
零谱底时右侧取零点原子。这里 \(\Delta\) 是原支撑相的共同正能下确界，假定正谱非空。

证明如下。角平均的标签和位移必须一起转。固定盒稠密族加任意小有理公共平移，先在正能紧窗上对位移微分，得到 \((-H\mp P_1)^n\) 乘各角荷。核内垂向动量为零，垂差将其杀掉。由 Fejér 恢复和逐相满支撑，合并零角表到达每个正谱底邻域。任一固定这样的词，离散角平均在 OS 范数中收敛。用 \(2^{-j}/(1+\|Y_{j,q}\|^2)\) 及 \(J(q)\to\infty\)，热倾斜能量 E 因此在 \(\Delta\) 集中且一阶矩收敛。固定 q 先做真实格配对，之后才调用旋转恒等式。

一步给 \(\mathbb E\varphi^2\le(\pi^2/2)(1-\operatorname{Re}C_q(T,R)/D_q(T))=O(\epsilon^2)\)（均在内两极限后）。对任意固定 x，取 n 最近于 \(x/\epsilon\)。特征函数用 \(e^{in\varphi}\) 的误差为 \(O(\epsilon)\)。由谱锥，
\[
 |C_q(T,nR)-C_q(T,T\tan(n\theta))|/D_q(T)
 \le E_{\rm tilt}E\,|nR-T\tan(n\theta)|=O_x(T^{-1/2}).
\]
有限旋转重排给第二项的归一值 \(E_{\rm tilt}e^{-E T(\sec(n\theta)-1)}\)，趋于 \(e^{-\Delta x^2/2}\)。这证 (2)，没有假设原格动量解缠或谱底原子。

## 4　一个频率，保留未命中的质量

令 \(s_l\to s\ne0\)。在 (1) 推到相位后，两份分布相差
\(2\pi kl/(M\epsilon)\to s\)，端缝的绕回质量由紧性消失。任取达到上极限的子列，令 w 收敛到 w，缩放后的 \(\alpha\) 弱收敛到 \(\gamma\le G_\Delta=N(0,\Delta)\)。用共同连续集的有限分割，亲和度的上极限不超过 \(\operatorname{Aff}(\gamma,\gamma(\cdot+s))\)。分割可由区间及两尾组成，再加密至 Radon–Nikodym 导数收敛。零谱底时两极限原子互异，右端为零。正谱底时记
\(z=e^{-s^2/(8\Delta)}\)，高斯密度为 g。则
\[
 \boxed{\limsup|\widehat p_l|\le
       \min\{w,\ z-(1-w)z^2\}.}                                    \tag{3}
\]
事实上令 \(r=d\gamma/dG_\Delta\in[0,1]\)，在亲和度中用
\(\sqrt{r(x)r(x+s)}\le[r(x)+r(x+s)]/2\)。满高斯的亲和度为 z。被扣的部分至少为
\[
 \int (1-r(x))g(x)e^{-s^2/(4\Delta)}
             \cosh(sx/(2\Delta))\,dx\ \ge (1-w)z^2 .
\]
若只知道 \(w\le w_*\le1\)，下端 \(0<y\le w_*\) 要求
\[
 z\ \ge z_*=\frac{2y}{1+\sqrt{1-4(1-w_*)y}},\qquad
 \Delta\ge\frac{s^2}{8\log(1/z_*)}.                                \tag{4}
\]
这里 y 以同一子列、同一原分母读取。用 \(w_*=1\) 仍合法。对完整分配，\(s^2/(8\log(1/y))\ge s^2y^2/[4(1-y^2)]\)，直接用 \(\log x\le x-1\)。这与并行的单个位移二阶矩试验互补，部分质量时要比较两张实际账。

## 5　正权试验无需带符号下端

任意中心 x，与物理坐标 aj 的周期最短距离记作 d。对任意固定 \(\lambda>0\) 测
\[
 L_\lambda=\sum_j p_j\exp[-d(aj,x)^2/(2\lambda^2T)] .
\]
在上极限子列上记 w 如前。以
\(F=(1+1/(4\lambda^2\Delta))^{-1/2}\) 写正谱底结论
\[
 \boxed{\limsup L_\lambda\le
 \min\{w,\ F-(1-w)(1+1/(2\lambda^2\Delta))^{-1/2}\}.}               \tag{5}
\]
零谱底时右侧为零。将高斯逐 P 周期相加上控原权。Fourier 系数模为
\(\lambda\delta s\,e^{-\lambda^2s_l^2/2}/\sqrt{2\pi}\)，
\(\delta s=2\pi\sqrt T/P\)，l 可取全部整数，重复字符仍按各自系数计。在避开零点的任意紧区间，(3) 对所有频率沿上极限一致成立，否则选违反的频率再取收敛子列。零点附近和两尾用 1，放大区间后取 Gaussian 积分即得 (5)。所有这种对角选列都先满足每个固定 q 的有限个整数平移极限及一步二矩界，再增大 q。

仅按 \(w\le1\)，无界子列若 \(L_\lambda\ge\eta>0\)，则
\[
                \boxed{\Delta\ge\frac{\eta^2}{4\lambda^2(1-\eta^2)}}. \tag{6}
\]
因此只测有限宽 \(|aj-x|\le b\sqrt T\) 内的一部分热浴增量也可以，外面全扔掉。原场读每条响应的平方必须用独立两套内臂，详见 [审计](AUDIT.md)。在实验前可固定中心，也可对全体中心同时证上端，事后择优的统计风险另算。

(3) 的满质量主项与 (5) 的 F 可同时取等。取平移作用下动量波函数 \(\sqrt{g}\)，位置测量的概率密度为
\(\sqrt{2\Delta/\pi}\,e^{-2\Delta x^2}\)。它的全部特征函数正好是 z，积分正权得 F。这检验常数，不能推出特定 Wilson 层揭示也取等。把位置输出独立均匀随机化即可令非零频率全盲而保持同一源谱。

## 6　固定物理宽度的独立复核

对恰有 k 层的 B 写 \(A=\sum_{j\in B}A_j,\ \alpha=\langle u,Au\rangle\)。若 \(\alpha>0\)，令 \(v=Au/\sqrt\alpha\)，则 \(|v\rangle\langle v|\le A\)。在固定 q 下，任意固定有限组 \(U^{nk}B\) 沿扩盒最终互不相交。故这些平移后的 v 的列算子范数至多一。v 在 \(U^k\) 的谱测度任一极限 \(\nu\) 满足对每个三角多项式 h，
\(\int|h|^2d\nu\le\int|h|^2\,d\varphi/(2\pi)\)，即 \(\nu\le\) Haar。由 \(\sqrt\alpha=|\langle v,u\rangle|\) 及对共同分区用 Cauchy，内两极限后
\(\sqrt\alpha\le\operatorname{Aff}(\sigma,\mathrm{Haar})\)，其中 \(\sigma\) 是 u 的主相位律。

在 \(|\varphi|>B_0\epsilon\) 上用带权 Cauchy，亲和度至多
\((E\varphi^2\int_{|\varphi|>B_0\epsilon}\varphi^{-2}\,d\varphi/(2\pi))^{1/2}=O(\sqrt{\epsilon/B_0})\)。
内区按 \(\varphi/\epsilon\) 分割用 (2)，再令 \(B_0\to\infty\)，得到
\[
       \limsup\frac{\sqrt T}{R}\alpha
        \le\left(\int\sqrt{g(x)/(2\pi)}\,dx\right)^2
        =\sqrt{2\Delta/\pi}.
\]
零原子情形与 Lebesgue 测度互奇，右端取零。故上游 (8) 的固定带门槛 c 有
\(\Delta\ge\pi c^2/2\)。与并行 strip-gram 的固定宽度系数一致。此处通过平移整个带和 Haar 支配得到；未将逐固定宽结论套给随 q 缩短的带。全篇没有假定带揭示的下端已由 Wilson 动力学支付。
