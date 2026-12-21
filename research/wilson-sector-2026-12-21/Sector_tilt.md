# 附录 SX　真实似然插值在八个中心上的极限

**PROVED-DRAFT / CONDITIONAL。** 固定空间格型，采用 [（525）–（532）](Wilson_Sector_20261221.md)、[SL2](Sector_path.md) 和 [SW1–10](Sector_weight.md)。令 $h=\beta^{-1/2}$，$D_{ab}=d_b(a)$ 为（526）中两个中心之间的距离。取 $mh/\log(2+\beta)\to\infty$，$h\log m\to0$，整数 $r,l\ge1$，$k=r+1+l$，$h\log k\to0$。不要求 $r,l$ 有界。外端 $(A,B)$ 按短圆 $\pi$ 抽取，$\mu_s,\Psi,p,D=[s_1,s_c]$ 都沿用 SW。$A(x)$ 另表示磁作用。

以 $U_b$ 表示八个固定小管，$\nu_b=\mathbf1_{U_b}\phi^2dx/\int_{U_b}\phi^2dx$。以概率趋于一，两外端同处一管 $U_a$。以下涉及外端的极限均在该抽样下**依概率**成立，也可条件在任一给定的同管事件上。给定 $a$，置
$$
 Z_a(c)=\sum_b e^{-2cD_{ab}},\qquad
 \omega_{ab}(c)=e^{-2cD_{ab}}/Z_a(c),\qquad s=ch .
$$
则对每个固定 $C<\infty$ 和 $j=0,1$，
$$
 \boxed{\quad
 \sup_{0\le c\le C}
 \left\|\partial_c^j\left(
   \mu_{ch}-\sum_b\omega_{ab}(c)\nu_b\otimes\nu_b
                 \right)\right\|_{\rm TV}\longrightarrow0 .
 \quad}\tag{SX1}
$$
这里比较的是同一格子上的有符号测度，$\nu_b$ 随 $h$ 改变。端点似然的极限及窗口位置如下。

## SX.1　低作用端点可以接到中心

固定 $M_0>0$，令
$$
 K_{a,M_0}=\{d(x,\mathscr Z_a)\le h^{1/3},\ A(x)\le M_0 h^2\}.
$$
对 $x\in K_{a,M_0},y\in K_{b,M_0}$，一致有
$$
 h\log H_n(x,y)=-D_{ab}+o_{M_0}(1),\qquad m\le n\le(k+8)m .
 \tag{SX2}
$$
上界用（529）中逼近 $d_b$ 到 $\delta$ 的权 $F_b$。两端均在各自常值管内，在首末各留一步取行列 $L^2$ 范数，中间按（529）控制。于是
$$
 H_n(x,y)\le C_\delta h^{-D_{\rm dim}}(1+n)^{16}
           \exp[(-D_{ab}+2\delta)/h],
$$
$D_{\rm dim}=\dim M$。规范平均不改变权。先让 $h\to0$，再令 $\delta\to0$。

下界按 [WT8](../wilson-ward-2026-12-21/Ward_toron.md) 的树规路径，把两端分别接到本中心代表的 $b_0h$ 球，$b_0>0$ 固定。具体地，低作用使每个余边与三个整圈的规定字相差 $O_{M_0}(h)$，整圈两两交换子亦为 $O_{M_0}(h)$。各圈去中心号后角长 $O(h^{1/3})$。先把余边移到规定字，再同时缩小三个角度，沿途磁作用至多 $C_{M_0} h^2$，路长 $O_{M_0}(h^{1/3})$。每端走 $p=O_{M_0}(h^{-2/3})$ 步，必要时在中心等候。沿路取半径 $c h$ 节点球，每步扣体积后仅损失常数，端点变规的 Haar 平均只损失固定次幂。故 $H_p$ 到上述各自中心球的一致下界为 $h^{C'}\exp(-C_{M_0} h^{-2/3})$。在中段用 SL2，因 $(n-2p)h\to\infty$ 且 $\min_d(D_{ad}+D_{bd})=D_{ab}$。两个端球体积也只损失固定次幂。这证明（SX2），没有将非平坦端点直接代入（532）。

## SX.2　对真实似然与其一阶矩取极限

由 [FT6](../wilson-feedback-2026-12-21/Feedback_toron.md)，$\int\operatorname{dist}(x,\bigcup_a\mathscr Z_a)\phi(x)^2dx=O(h^{2/3})$。又 $\|\mathbf1_{\{A>M_0h^2\}}\phi\|_2\le\lambda^{-1}e^{-M_0/2}$，由一步磁半权得到。因此由 SW1 对 $\pi$ 的近似，
$$
 \pi\left(\left(\bigcup_b K_{b,M_0}^2\right)^c\right)
 \le C(h^{1/3}+e^{-M_0})+O_L .
 \tag{SX3}
$$
这里 $O_L$ 如 SW，$\pi=\frac18\sum_b\nu_b\otimes\nu_b+O_L$ 在总变差下成立。先固定 $M_0$，在外端属于 $K_{a,M_0}^2$、内端 $z=(x,y)\in K_{b,M_0}^2$ 时，精确地
$$
 \Psi=\log Z_{4m}+\log H_{rm}(A,x)+\log H_{lm}(y,B)
         -\log H_{km}(A,B)-\log H_{3m}(x,y)
$$
其中 $Z_{4m}=\operatorname{Tr}H_{4m}$，不是 $Z_a(c)$。由（SX2），两个分母在 $h\log$ 尺度均趋于零，故
$$
 h\Psi=-2D_{ab}+o_{M_0}(1).
 \tag{SX4}
$$
最前面的 $2$ 来自两端各穿越一次。

为控制一阶矩，外端还限到 SW6 的好集。把 $G_b=U_b\cap\{\phi\ge e^{-\eta L}\}$，$G=\bigcup_bG_b$ 如 SW10 选取。在 $G^2$ 上 $|h\Psi|\le C_1$，其余点有 $|h\Psi|\le C_1/h$，且 $\pi((G^2)^c)=O_L$。对任意集合 $F$，
$$
 \int_F e^{ch\Psi}\,d\pi\le \pi(F)^{1-ch}q(F)^{ch}
 \le\pi(F)^{1/2}
 \qquad (0\le c\le C,\ Ch\le1/2).
$$
故对 $1,h\Psi,(h\Psi)^2$ 乘以 $e^{ch\Psi}$ 的三个积分，$G^2$ 外误差仍为 $O_L$，其内舍去（SX3）坏集只损失 $C'(h^{1/3}+e^{-M_0}+O_L)^{1/2}$。这些坏集上的密度比已经由 Hölder 统一控制。用（SX4）并允许再乘任意绝对值至多一的测试，先 $h\to0$ 后 $M_0\to\infty$，得到
$$
 \partial_c^j(e^{ch\Psi}\pi)
   =\frac18\sum_b(-2D_{ab})^j e^{-2cD_{ab}}\nu_b\otimes\nu_b+o_{\mathbb P}(1),
 \qquad j=0,1,2 ,
 \tag{SX5}
$$
误差在总变差下一致于 $[0,C]$。外端例外概率由（SX3）以同一顺序趋零。取总质量可知 $A_{ch}\to Z_a(c)/8\ge1/8$，再对商微分即得（SX1）。特别，对 $z$ 的 $\pi$ 或 $\mu_{ch}$ 抽样，$h\Psi$ 在同管集合上与 $-2D_{ab}$ 之差在二阶均值下趋零，外端仍按依概率理解。

## SX.3　原窗口与任一中心号

由 SW9，事件 $A_*=\{\Psi\ge\log X-1\}$ 与 $U_a^2$ 的对称差在 $\mu_s$ 下为 $O_L$，$0\le s\le4/7$。其 $c$ 导数对应的有符号测度在该集的全变差同样为 $O_L$，因 $|h g_s|\le C/h$。故
$$
 \begin{aligned}
 p(ch)&=P(c)+o_{\mathbb P}(1),\qquad
 h p'(ch)=P'(c)+o_{\mathbb P}(1),\\
 P(c)&=1/Z_a(c),\qquad
 P'(c)=2P(c)\sum_b D_{ab}\omega_{ab}(c)>0 .
 \end{aligned}\tag{SX6}
$$
这里 $p'$ 对 $s$ 求导，收敛在每个固定 $c$ 紧区间上一致。中心平移使 $P$ 与 $a$ 无关。$P(0)=1/8$，$P(\infty)=1$。记 $c_-=P^{-1}(1/4)$、$c_+=P^{-1}(1/2)$。由 $p(4/7)=1+O_L$、严格单调性及（SX6），
$$
 (s_1/h,s_c/h)\ \longrightarrow\ (c_-,c_+)
 \qquad\text{依概率}.
 \tag{SX7}
$$
从而 $\left|D\right|/h\to c_+-c_-$。这没有在 $c$ 发散的区间上使用紧集收敛。

给定轴 $i$，以 $J_i(z)$ 指示两张片同在某管 $U_b$ 且 $b_i=a_i$。设 $F_i(z)$ 为同一号在 $K_z$ 下的远端预测，例如 $E_{K_z}\mathbf1_{\{u\in\cup_{b_i=a_i}U_b\}}$。也可用 SW.5 的滑动读数改判该单号。由 SW.5 的整圆估计，对 $0\le s\le4/7$ 有 $E_{\mu_s}|F_i-J_i|=O_B$，乘 $h g_s$ 后仍为 $O_B$。因而对 $J_i,F_i$ 及 $R(F_i)$，其中 $R$ 是固定 Lipschitz 斜坡且 $R(0)=0,R(1)=1$，其 $\mu_{ch}$ 平均与关于 $c$ 的一阶导分别一致收敛于
$$
 B_i(c)=\sum_{b_i=a_i}\omega_{ab}(c),\qquad
 B_i'(c)=-2\operatorname{Cov}_{\omega_a(c)}(\mathbf1_{b_i=a_i},D_{ab}).
 \tag{SX8}
$$
同一结论适用于固定宽度小管上的任何有界、与 $s$ 无关且在每个 $U_b^2$ 上等于相应指示的读数。

若空间为立方，$D_{ab}=d_j$ 只依赖错号数 $j$。且 $0=d_0<d_1<d_2<d_3$。确实，对从错误中心通向目标中心的极小线，选任一错轴，在某个墙交点反射此前的路径。由（534）证明中的横穿和严格缩短，**去掉所选一个错号**后的距离严格变小。置 $J$ 为错号数随机变量，分布为 $\binom3j e^{-2cd_j}/Z_a(c)$，则
$$
 B_i(c)=1-EJ/3,\qquad B_i'(c)=\tfrac23\operatorname{Cov}(J,d_J)>0 .
 \tag{SX9}
$$
严格性由两个独立副本的差积得到。取含 $[c_-,c_+]$ 于内部的固定紧区间，导数有正下界。由（SX7–9），存在固定 $\kappa>0$，以趋于一的外端概率，对三个轴**同时**有
$$
 \inf_{s\in D} \frac{d}{ds}E_{\mu_s}R(F_i)\ge \kappa/h .
 \tag{SX10}
$$
同样适用于 $J_i,F_i$。若读相反号，导数取负。

一般长方格上，$B_i$ 为实解析函数，$B_i(0)=1/2$、$B_i(\infty)=1$。故不可能在 $(c_-,c_+)$ 上导数恒为零。对每个轴分别选固定闭子区间 $I_i\Subset(c_-,c_+)$，长度正且 $|B_i'|\ge2\kappa_i>0$。于是以趋于一的外端概率，三个 $hI_i$ 均包含在 $D$ 中，各自有
$$
 \inf_{s\in hI_i}\left|\frac{d}{ds}E_{\mu_s}R(F_i)\right|\ge\kappa_i/h .
 \tag{SX11}
$$
各区间上的导数符号固定。还可以让三个区间相同。取任一紧含于 $(c_-,c_+)$ 的正长度闭区间，各轴导数在其上的零点只有有限个。在并集外选取一个正长度闭子区间即可。此处未断言长方格全窗单调。八个标签有限且翻号等距，区间及常数可不依赖抽到的外端号。这里只分析中心号及其预测，没有把 B11 的一般标签识别为中心号，亦未在 $X\to\infty$ 的限序下得到该律。

**有限核对。** [verify_sector_tilt.py](verify_sector_tilt.py) 检查 Gibbs 概率、导数和立方对称公式，另以八状态模型检查两次穿越的系数。合成距离未作为 Wilson 数据使用。
