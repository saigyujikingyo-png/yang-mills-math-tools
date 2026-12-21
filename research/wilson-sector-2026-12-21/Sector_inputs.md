# SQ 所用的三份上游工作稿节选

本页只汇集本项目此前推导的相关段落，方便复核 [SQ](Sector_quotient.md)。保留原编号、限序和段内交叉引用，省略段落不在本页内。假设入口为（50）、（59）、B1、B11、B12 及各节明列的时间条件。各稿局部重用符号，特别是吸收角带误差的 $h$ 在这里是归一化核。

## A　原量与（70）的目标

## 1　输入与目标

本轮对账基准为 [物理配对研究分支的提交 e8fd1eee](https://github.com/saigyujikingyo-png/yang-mills-math-tools/commit/e8fd1eee0e93b495fc29b12ab26aa0572af75ccc)。采用 [第 199 轮 PA1](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e8fd1eee0e93b495fc29b12ab26aa0572af75ccc/research/physical-pairing199-2026-12-15/README.md#L7-L17) 普通 S1 无界支、[B1](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e8fd1eee0e93b495fc29b12ab26aa0572af75ccc/research/physical-pairing199-2026-12-15/math_tools/handoffs/2026-12-15/physical-bands140/README.md#L12-L32)、[B11–B12](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e8fd1eee0e93b495fc29b12ab26aa0572af75ccc/research/physical-pairing199-2026-12-15/math_tools/handoffs/2026-12-15/physical-bands140/README.md#L151-L198) 和前稿 (50)、(59)–(62) 的条件输入。先固定有限物理菜单，同一原历史中加细和扩盒，最后增长层号。$U$ 是对称正的整格步四分转移，含规范平均和半磁权。$U^t$ 用于路径时仅取真实时长，$t$ 的单位为四分圈。$X=\operatorname{Tr}U^4\to\infty$，$\ell=\log X$，$\Lambda=\|U\|=B_{\rm phys}^{1/4}$ 与 1 分离且有界。$r,l\ge1$，$|r-l|\le1$，$k=r+1+l=\log_{B_{\rm phys}}X+O(1)$。

外端 $(a,b)\sim\pi$，$z=(x,y)$，令
$$
 \pi(z)=U(x,y)U^3(x,y)/X,\quad
 q(z)=U^r(a,x)U(x,y)U^l(y,b)/U^k(a,b),
$$
$$
 K(z,dw)=U(x,w_0)U(w_0,w_1)U(w_1,y)\,dw/U^3(x,y).
$$
积分底为归一 Haar。$\Psi=\log(q/\pi)$，$\mu_s=\pi^{1-s}q^s/A_s$，$g_s=\Psi-E_{\mu_s}\Psi$，$s_*=4/7$。令 $I(z)=E_{K_z}(d_z\log K)^{\otimes2}$，$\delta_s$ 为带权负散度，$\mathcal J_s=\inf_{\delta_s v=g_s}\int I(v,v)d\mu_s$。沿用原边完整正交架、规范等变水平速度和弱散度约束。$\Omega_{\mathbb P}(a_X)$ 表示 $a_X$ 除以该正量依概率有界。

本稿的原源结论是
$$
 \boxed{\displaystyle
 \int_0^{s_*}\mathcal J_s\,ds
   =\Omega_{\mathbb P}\!\left(X^{13/14}\ell^{\,1+1/100}\right).}
 \tag{70}
$$
也可只在前稿 (52) 的过渡区间上积分。这个正幂增益是渐近结论，在常见的有限 $X$ 上不一定胜过 $(\log\ell)^2$。两项下界的隐常数也未统一量化。

记 $J_i(z)$ 为 B11 指示，$i$ 按外端编号选择，$\vartheta_i=\pi(J_i)$。$M_i=U\circ J_i$ 中 $\circ$ 为逐点乘。正首方向 $e=e_i$ 归一，首根 $\lambda_i$。前稿给
$$
 |\lambda_i-1|+\|M_i-e\otimes e\|_{\rm HS}+\|(U-1)e\|_2
 =O_{\mathbb P}(X^{-1/2}),\quad \Lambda^{r},\Lambda^{l}\asymp X^{1/8}.
$$
此外 $X\vartheta_i=1+O_{\mathbb P}(X^{-1/2})$，$A_s\gtrsim X^{s-1}$ 在高概率端片集上对整个区间成立，$A_{s_*}=O_{\mathbb P}(X^{s_*-1})$，$q$ 与 $\pi(\cdot\mid J_i=1)$ 的平方 Hellinger 距离为 $O_{\mathbb P}(X^{-3/4})$。

## B　《Wilson 水平流的逐层修正》

## 4　把第 (20) 式压到有限步，并给出无编号检验

恢复 [PA1 普通 S1 无界支](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e8fd1eee0e93b495fc29b12ab26aa0572af75ccc/research/physical-pairing199-2026-12-15/README.md#L7-L17) 及 [第 140 轮 B1、B11](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e8fd1eee0e93b495fc29b12ab26aa0572af75ccc/research/physical-pairing199-2026-12-15/math_tools/handoffs/2026-12-15/physical-bands140/README.md#L151-L166) 的限序。先定有限物理菜单，沿同一历史加细并扩盒，再增长物理层。$X\to\infty$，$B_{\rm phys}\ge1+b_0$，$k=\log_{B_{\rm phys}}X+O_{b_0}(1)$，$|r-l|\le1$。下述推论只对满足所列上游输入的子列成立，非对所有真实历史的证明。把 $s_*=4/7$、$\ell=\log X$，并相对于 $(a,b)\sim\pi$ 使用概率阶记号。$Y=\Omega_{\mathbb P}(c)$ 表示 $c/Y$ 概率有界。

### 4.1　前稿输入与可读出的二值函数

令 $i$ 为外端 $(a,b)$ 的前稿分类编号，$J=J_i$ 为该号指示函数，$\vartheta=\pi(J=1)$，$\pi_i=\pi(\cdot\mid J=1)$。使用《Wilson 边界力的慢模投影与熵差》的 (3)、(11)、(18)、(19)，

$$
\begin{gathered}
 X\vartheta=1+O_{\mathbb P}(X^{-1/2}),\qquad
 \int(\sqrt q-\sqrt{\pi_i})^2=O_{\mathbb P}(X^{-3/4}),\\
 A_s\gtrsim X^{s-1},\qquad A_{s_*}=O_{\mathbb P}(X^{s_*-1}),\qquad
 \epsilon_s\le O_{\mathbb P}(1) X^{-1+s/8}.
\end{gathered}\tag{50}
$$

其中整体界对 $0\le s\le s_*$ 同时成立。定义完全由长桥与短回程作用决定的函数

$$
 F(z)=\mathbf1_{\{\Psi(z)\ge\ell-1\}},\qquad
 p(s)=E_{\mu_s}F,\qquad\alpha=p(s_*).
$$

令 $u=q/(X\pi)$，则 $X\int_J\pi(\sqrt u-1)^2=O_{\mathbb P}(X^{-3/4})$，$q(J^c)=O_{\mathbb P}(X^{-3/4})$。在 $J$ 内误报阴性时 $u<e^{-1}$，其 $\mu_s$ 密度受 $C X\pi(\sqrt u-1)^2$ 控制。在 $J^c$ 内误报阳性时 $u\ge e^{-1}$，有 $X\pi u^s\le e q$。因此

$$
 \sup_{[0,s_*]}\mu_s(F\ne J)=O_{\mathbb P}(X^{-3/4}),\quad
 q(F=0)=O_{\mathbb P}(X^{-3/4}),\quad
 |p(s)-p_i(s)|\le O_{\mathbb P}(X^{-3/4})+\epsilon_s .
 \tag{51}
$$

由 (50) 及 $u$ 在 $J$ 上的集中，$\alpha=\Omega_{\mathbb P}(1)$。$p(0)=o_{\mathbb P}(1)$，$p$ 是单调的，因 $F$ 是 $\Psi$ 的上水平集。

### 4.2　自定位置，强化幂次

取 $s_1,s_c$ 分别为 $p=\alpha/4,\alpha/2$ 的位置。在概率趋一的好集上存在且唯一，且 $0<s_1<s_c\le s_*$。例外样本可约定两者等于 $s_*$。定义

$$
 D_X=X^{1-s_c/8}\ \ge X^{13/14}.
$$

在 $[s_1,s_c]$，$A_s(1-p(s))\gtrsim X^{s-1}$。对 $F=0$ 部分使用 Jensen，

$$
 E_{\mu_s}(\Psi\mid F=0)
 \le\frac{\log q(F=0)-\log[A_s(1-p(s))]}{1-s}
 \le\ell-\frac{3\ell/4-O_{\mathbb P}(1)}{1-s}.
$$

$F=1$ 部分的条件均值至少 $\ell-1$。差就是 $\log(p/(1-p))$ 的导数。两端的 logit 差至多 $\log 3$，故

$$
 s_c-s_1=O_{\mathbb P}(\ell^{-1}),\quad
 p_i(s_c)-p_i(s_1)=\Omega_{\mathbb P}(1),\quad
 \sup_{s\in[s_1,s_c]}\epsilon_s=O_{\mathbb P}(D_X^{-1}).\tag{52}
$$

### 5.1　输入、角带以及两侧长桥

固定典型号 $i$，$J=J_i$，$M=U\circ J_i$（逐点乘），$e=e_i\ge0$ 为单位首向量，首根记 $\lambda$。此节 $M$ 只表示核。令 $\Lambda=\|U\|=B_{\rm phys}^{1/4}$，$1+c_b\le\Lambda\le C$。从《长时间 Wilson 圆上的标签与条件重抽》(1)–(4) 与《Wilson 边界力的慢模投影与熵差》第 5.1 节取

$$
\begin{aligned}
 &|\lambda-1|+\|M-\lambda e\otimes e\|_{\rm HS}
       +\|(U-1)e\|_2=O_{\mathbb P}(X^{-1/2}),\\
 &\Lambda^r,\Lambda^l\asymp_b X^{1/8},\qquad
 \#\{\lambda_j(U)>(1+\Lambda)/2\}=O_b(1).
\end{aligned}\tag{59}
$$

令 $\zeta(x,y)=KJ_i(x,y)$，$\theta=2\arcsin\sqrt{\zeta}$。写 $d_i=E_{K_z}|J_i(z)-J_i(w)|$，$0\le d_i\le1$，$\sum_i d_i\le2$。前稿给
$\|U\circ d_i\|_{\rm HS}=O_{\mathbb P}(X^{-1/2})$、
$\langle e,(U\circ d_i)e\rangle=O_{\mathbb P}(X^{-1})$、
$\int d_i d\pi=O_{\mathbb P}(X^{-2})$。
还用 $\int U^2_{\rm pt} d_i=O_{\mathbb P}(X^{-1})$，其中 $U^2_{\rm pt}(x,y)=U(x,y)^2$。后者来自 $\sum_i\int U^2_{\rm pt}d_i=O(1)$，以 $\sum_i\int U U^3 d_i=O(1)$、$\|U-U^3\|_{\rm HS}=O(1)$ 和 Cauchy 即得。$U^3$ 始终是复合核。

取 $\delta_j=2^{-j}$，$3\le j\le J_X=\lfloor(\log_2\ell)/256\rfloor$，$E_j=\{\delta_j<\theta\le2\delta_j\}$，$E=\bigcup_j E_j$，$\delta_*=\delta_{J_X}\asymp\ell^{-1/256}$。以下只讨论 $J_X\ge3$ 的渐近区间。$d_i\ge\zeta(1-\zeta)\ge c\delta_*^2$ 于 $E$，故

$$
 X\int_E U^2_{\rm pt}+X\int_E U(x,y)e(x)e(y)\,dx\,dy+
 X^2\pi(E)=O_{\mathbb P}(\delta_*^{-2}). \tag{60}
$$

**换端片不放大稀有概率。** 按 $\pi_i$ 抽 $(a,b)$ 与按 $e(a)^2e(b)^2 da\,db$ 抽取的总变差为 $o_{\mathbb P}(1)$。这是因为
$\sum_i\|J_i\sqrt{U U^3}-M_i\|_{\rm HS}^2\le\|U-U^3\|_{\rm HS}^2$，再用 (59)。这个误差仅用于转移好事件。由于 $U^k\ge M^k$ 逐点，且
$\|M^k-\lambda^ke\otimes e\|_{\rm HS}\le\|M-\lambda e\otimes e\|_{\rm HS}^k$，$\lambda^k=1+o_{\mathbb P}(1)$，对乘积抽样可限于 $U^k(a,b)\ge e(a)e(b)/2$，失效概率趋零。再限制到 (50) 中 $A_s\gtrsim X^{s-1}$ 对所有 $s$ 同时成立的端片好集 $\mathcal G$。用固定高概率常数，必要时先固定任意小失效概率。记带好集指示、未再归一的端片乘积平均为横线。由核的逐点正性，

$$
 \bar q(x,y)\le 2U(x,y)(U^r e)(x)(U^l e)(y),\quad
 \overline{\mu_s(E_j)}\le C X^{1-s}\int_{E_j}\pi^{1-s}\bar q^s .
 \tag{61}
$$

后一式用凹性。这里没有把端片总变差直接加到稀有事件的概率上。

### 5.2　只有有限个接近首根的方向能付主要费用

取 $\mathcal Q=\{j:\lambda_j(U)>(1+\Lambda)/2\}$，单位本征向量记 $\phi_j$。以四分步为时间单位，$\Delta$ 是一个真实时间格步，令

$$
 G=\Delta\sum_{m\ge0}e^{-C m\Delta} U^{m\Delta}
           \sum_{j\in\mathcal Q}|\phi_j|,\qquad C>\sup\log\Lambda+1 .
$$

这里只对真实整格时长用逐点正性。$G>0$，$\|G\|_2=O_b(1)$，
$G\gtrsim\sum_{\mathcal Q}|\phi_j|$，$U^tG\le e^{Ct}G$ 对每个真实时长 $t$ 成立。前两种比较分别用 $U^t|\phi_j|\ge\lambda_j(U)^t|\phi_j|$ 和级数平移。又 $UG\ge(1+\Lambda)G/2$，故由 (59)

$$
 \sqrt X\langle e,G\rangle=O_{\mathbb P}(1).
$$

展开 $U^r e-\lambda^r e$，在 $\mathcal Q$ 上 $|\langle e,\phi_j\rangle|\le O_{\mathbb P}(X^{-1/2})$，其绝对值逐点受 $O_{\mathbb P}(X^{-3/8})G$ 控制。其余谱按差商上界
$r((1+\Lambda)/2)^{r-1}\|(U-\lambda)e\|$，得到 $O_{\mathbb P}(X^{-3/8-c})$ 的 $L^2$ 余量，$c=c_b'>0$ 可缩小。$l$ 同理，总偏差的 $L^2$ 范数是 $O_{\mathbb P}(X^{-3/8})$。代 (61)，用 (60) 给

$$
 \bar q\le C_{\mathbb P} X^{-3/8}U(e\otimes G+G\otimes e)+R_0,\qquad
 \int_E |R_0|=O_{\mathbb P}(X^{-7/8-c'}),\quad c'>0 . \tag{62}
$$

这里 $C_{\mathbb P}=O_{\mathbb P}(1)$。首项乘首项积出 $O_{\mathbb P}(\delta_*^{-2}/X)$，双偏差积出 $O_{\mathbb P}(\delta_*^{-1}X^{-5/4})$，一侧剩余谱积出 $O_{\mathbb P}(\delta_*^{-1}X^{-7/8-c})$。可取非负余量。幂次有严格余地。


## C　《Wilson 回程的逐层方差增量》第 1 节设定及第 3 节

## 1　设定与比较目标

核对基线为 [物理配对分支 e8fd1eee 的 B1](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e8fd1eee0e93b495fc29b12ab26aa0572af75ccc/research/physical-pairing199-2026-12-15/math_tools/handoffs/2026-12-15/physical-bands140/README.md#L12-L32) 与 [B11、B12](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e8fd1eee0e93b495fc29b12ab26aa0572af75ccc/research/physical-pairing199-2026-12-15/math_tools/handoffs/2026-12-15/physical-bands140/README.md#L151-L198)。使用同一 PA1 普通 S1 无界支，以及前稿（50）–（52）、（59）–（62）的输入。先定有限物理前缀和所有需要的分点，再在同一历史上按相容整数步加细、扩盒，最后沿物理层取列。固定的真时长可取相容格步，辅助网格在每个物理层先定。只对真实格时长使用核的逐点正性。

以四分圈为一个时间单位，共 $m$ 格步。$U$ 为自伴正的四分转移，$X=\operatorname{Tr}U^4=\operatorname{Tr}U^8\to\infty$，$\ell=\log X$，$\Lambda=\|U\|$ 有上界且与 1 分离。$r,l$ 相差至多 1，$\Lambda^r,\Lambda^l\asymp X^{1/8}$，$k=r+1+l$。给外端 $(a,b)\sim\pi$，端片对 $z=(x,y)$ 的短圆与长桥密度分别为
$$
 \pi(z)=U(x,y)U^3(x,y)/X,\qquad
 q(z)=U^r(a,x)U(x,y)U^l(y,b)/U^k(a,b).
$$
$U^t$ 表示算子幂，$\circ$ 表示核逐点乘。$\Psi=\log(q/\pi)$，$\mu_s=\pi^{1-s}q^s/A_s$，$g_s=\Psi-E_{\mu_s}\Psi$，$s_*=4/7$。$p(s)=\mu_s\{\Psi\ge\ell-1\}$，$D=[s_1,s_c]$ 由 $p(s_1)=p(s_*)/4,\ p(s_c)=p(s_*)/2$ 确定。$\mathbb A$ 为按 $ds\,\mu_s(dz)$ 在 $D$ 上积分，若速度读旧桥则再取旧桥条件平均。$\mathbb A_E$ 加上端点事件 $E$ 的指示，不重新归一。



新抽的 $3m$ 步回程给定端点，记完整条件律 $\mathcal D_z$、期望 $E_z$。$Z_j$ 是从两端各向内走 $j$ 步的片对，$K_z$ 为 $Z_m$ 的条件律。速度 $v$ 可行指水平、等变、平方可积且 $\delta_{\mu_s}v=g_s$，或按旧桥平均后满足该式。$\delta$ 为负加权散度。记 $S=d_z\log\mathcal D_z[v]$，$d_m=E_z(E_z[S\mid Z_m])^2=I_z(v,v)$，$\mathcal J_s$ 是 $E_{\mu_s}I_z(v,v)$ 对可行速度的下确界。令 $T_0=X^{13/14}\ell$。先证一个中间界，随后在第 3.5 节加强。

## 3　把费用定位到实际换号的小角带

沿用《Wilson 长桥的滑动读数与远端源的低谱质量》第 1–4 节的核记号。下面给出改动和所需估计。重要的三步是让解析测试按响应自身加权，借正性将时间段延至接近零，再用两个时间长度的正部估计处理例外集。

### 3.1　缩短弧段，不改变远端通道

固定 $v_0=1/64$，$b_*=2-2v_0=63/32$。在 $Z_m$ 中间的一个四分步内补出真桥。取连续两条长度 $v_0$ 的小弧，末段离 $y$ 的时间为 $t\in[1,b_*]$，起点离 $x$ 的时间为 $p=3-2v_0-t$。$p,t$ 都至少为 1。在 $[1,b_*]$ 上按间距 $O(\ell^{-3})$ 的规则真步网格作长度平均，另给两端点固定正权，再与反方向等权混合。可取 $1/v_0$ 整数，网格含步长 $v_0$ 的细分。$H_i(Z_m)$ 为给定 $Z_m$ 后两条小弧都给出典型号 $i$ 的加权概率。于是 $0\le H_i\le1$，$\sum_i H_i\le1$。

B12 允许对同一分类函数使用距离 $v_0/4$ 的真物理弧，固定 $v_0$ 后误判常数与 $X$ 无关。先估每个位置再作平均，不付网格大小。记
$$
 \zeta=K H_i,\quad \theta=2\arcsin\sqrt{\zeta},\quad
 \delta=\ell^{-7/192},\qquad E=\{\delta<\theta<2\delta\}.
 \tag{240}
$$
下文的 $O_{\mathbb P}$ 先按外端标签 $i$ 估计，在标明取端片平均之处再转为真实外端概率。写 $d_i=|J_i-\zeta|$，则 $\sum_i d_i\le2$，$\sum_i E_\pi d_i=O(X^{-1})$。沿用（72）–（75）的推导有
$$
 \begin{gathered}
 E_{\mu_s} d_i\le O_{\mathbb P}(1) X^{-1+s/8},\qquad
 X\int_E U(x,y)^2\,dxdy+X^2\pi(E)=O_{\mathbb P}(\delta^{-2}),\\
 \bar q\le C_{\mathbb P}X^{-3/8}U\circ(f\otimes G+G\otimes f)+R_0,\qquad
 \int_E |R_0|=O_{\mathbb P}(X^{-7/8-c}),\quad c>0 .
 \end{gathered}\tag{241}
$$
这里 $C_{\mathbb P}=O_{\mathbb P}(1)$。为明确所用输入，令 $M_i=U\circ J_i$，$M'=U^{v_0}\circ J_i$，$e,f$ 分别为其非负单位首向量，首根为 $\lambda,\lambda'$。由 B1、B11 和（59）知
$$
 \|M'-M_i\|_{\rm HS}+\|f-e\|_2+|\lambda'-1|+\|(U-1)f\|_2
 =O_{\mathbb P}(X^{-1/2}),\qquad
 \|(M')^2-(\lambda')^2 f\otimes f\|_{\rm HS}=O_{\mathbb P}(X^{-1}).
$$
第一项来自按互斥标签分摊 $\|U^{v_0}-U\|_{\rm HS}^2=O(1)$，第二项用典型号首谱间隔。$G$ 为前稿（62）的正包络，支配所有 $\lambda_j(U)>(1+\Lambda)/2$ 的单位本征向量绝对值的固定倍数，$\|G\|_2=O(1)$，$U^tG\le e^{Ct}G$ 对真时长成立，$\sqrt X\langle f,G\rangle=O_{\mathbb P}(1)$。

简述（241）的迁移。由 $\|U-U^3\|_{\rm HS}=O(1)$ 及 Cauchy，$\sum_i\int U(x,y)^2d_i(x,y)\,dxdy=O(1)$。典型号上 $E_\pi d_i=O_{\mathbb P}(X^{-2})$，$\|U\circ d_i\|_{\rm HS}=O_{\mathbb P}(X^{-1/2})$，$\langle e,(U\circ d_i)e\rangle=O_{\mathbb P}(X^{-1})$，最后一式用 $M_i$ 的秩一逼近。$E$ 上 $d_i\gtrsim\delta^2$。先在独立 $e^2\otimes e^2$ 外端下限制到 $U^k(a,b)\ge e(a)e(b)/2$ 及 $A_s\gtrsim X^{s-1}$ 的好集，横线表示带此指示的平均。于是
$$
 \bar q\le2U\circ[(U^r e)\otimes(U^l e)],\qquad
 \overline{\mu_s(E)}\le C X^{1-s}\int_E\pi^{1-s}\bar q^{\,s}.
$$
$U^r e-\lambda^r e$ 的高谱部分受 $C_{\mathbb P}X^{-3/8}G$ 控制，余谱范数为 $O_{\mathbb P}(X^{-3/8-c})$，另一端同理。配对 $d_i$ 给 $E_q d_i=O_{\mathbb P}(X^{-7/8})$，再用 Hölder 得（241）首式。在 $E$ 上，两首项、两余量和单侧次谱均有严格的 $X$ 幂余量，单侧高谱项中将 $e$ 换为 $f$ 多付 $O_{\mathbb P}(\delta^{-1}X^{-11/8})$。这给出最后一行。外端的总变差近似只在高概率事件之间转移，不直接加到稀有概率。

### 3.2　正部估计要做两次

只写 $f(x)G(y)$ 方向。置
$$
 \begin{aligned}
 d\eta&=f(x)^2G(y)^2\,dxdy,\quad d\gamma=G(y)^2dy,\\
 u&=\sqrt X\,U(x,y)/(f(x)G(y)),\qquad
 h=\sqrt X\,U^3(x,y)/(f(x)G(y)),\\
 m_t&=\sqrt X\,U^t f/G,\qquad d=m_3.
 \end{aligned}
$$
比值在对应测度的支撑上使用。$\int u f^2dx=m_1$，$\|d-m_1\|_{L^2(\gamma)}=O_{\mathbb P}(1)$，$\int_E (u^2+uh)d\eta=O_{\mathbb P}(\delta^{-2})$。取 $a_0\asymp\ell^{-21/64}$ 的真步和 $S_0=\{G\le X^{1/8}f/\sqrt X\}$。有
$$
 \eta(x\notin S_0)=O_{\mathbb P}(X^{-1/8}),\quad
 \int_{x\in S_0}\big[(h-d)_++(u-m_1)_+\big]d\eta
 =O_{\mathbb P}(a_0).
 \tag{242}
$$
第一项用 $\sqrt X\langle f,G\rangle=O_{\mathbb P}(1)$。第二项对 $T=3,1$ 同时证明。$P=f\mathbf1_{S_0}$，$D_T=U^{T-a_0}P$。B1 给 $\|U^{a_0}-U\|_{\rm HS}^2\le C\exp(C\ell^{63/64})=X^{o(1)}$。故 $\|U^{a_0}\circ J_i-f\otimes f\|_{\rm HS}=O_{\mathbb P}(X^{-1/2+o(1)})$。由
$U^T\ge(U^{a_0}\circ J_i)\mathbf1_{S_0}U^{T-a_0}$
及 $U^{T-a_0}G\le e^{CT}G$，以权 $\sqrt X P\otimes G$ 积分，$(f\otimes D_T-U^T)_+$ 的费用至多 $O_{\mathbb P}(X^{-3/8+o(1)})$。反向带符号差为
$\sqrt X\langle P,(U^T-\|P\|^2 U^{T-a_0})G\rangle\le O_{\mathbb P}(a_0+X^{-1/8})$，
用真步正性及包络即可。最后 $D_T\le U^{T-a_0} f$，且谱差商给 $\|(U^{T-a_0}-U^T)f\|_2\le Ca_0\|(U-1)f\|_2$。两步合并得（242）。

令 $\bar m$ 表示 $[1,b_*]$ 规则网格上 $m_t$ 的长度平均。每个放置对应的命中核为 $U^p(M')^2U^t$，主项 $(\lambda')^2 U^p f\otimes U^t f$，误差的 HS 范数 $O_{\mathbb P}(X^{-1})$。左因子以 $f$ 替换后，在 $\sqrt X/(fG)$ 尺度、$L^1(\eta)$ 下多付 $O_{\mathbb P}(X^{-1/2})$，用 $\sqrt X\langle G,U^t f\rangle=O_{\mathbb P}(1)$。保留 $t=1$ 的原子及规则平均得到
$$
 m_1+\bar m\le C\zeta h+\mathcal E,\qquad
 \|\mathcal E\|_{L^1(\eta)}=O_{\mathbb P}(X^{-1/2}),\quad\mathcal E\ge0.
 \tag{243}
$$

### 3.3　以响应自身作权，把解析估计延至零附近

在 $E$ 上 $\zeta\le\delta^2$。先取 $h\le2d,\ \mathcal E\le X^{-1/8}$ 的部分，所涉 $y$ 落在
$$
 Y=\{m_1+\bar m\le C_1\delta^2 d+X^{-1/8}\},\qquad
 J=\|\mathbf1_Y d\|_{L^2(\gamma)}.
$$
由 $d\le m_1+|d-m_1|$ 得 $J=O_{\mathbb P}(1)$。若 $J=0$ 直接结束这部分。否则定义右半平面解析函数
$$
 A(z)=\sqrt X\langle\mathbf1_YdG,U^z f\rangle,\qquad
 F(z)=\frac{e^{-Cz} A(z)}{J(1+z)} .
$$
谱的零根在右半平面取 0。由 $A(3)=J^2$，$|F(3)|=c_CJ$。同时 $\sqrt X|\langle\mathbf1_YdG,f\rangle|\le J^2+O_{\mathbb P}(J)$，由 $\|(U^3-1)f\|_2=O_{\mathbb P}(X^{-1/2})$ 即得。用 $|\lambda^z-1|\le C(1+|z|) e^{C\Re z}|\lambda-1|$ 和 $\|(U-1)f\|_2$ 的界，知 $\|F\|_\infty=O_{\mathbb P}(1)$。

在网格 $[1,b_*]$ 上，$A$ 非负，平均不超过 $C\delta^2 J^2+O(X^{-1/8}J)$。关键在于 $M'f=\lambda'f$ 及 $U^{v_0}f\ge\lambda'f$。对 $0<t<1$ 的真网格点，把它向右平移 $k v_0$ 到 $[1,1+v_0]$，则
$$
 A(t)\le(\lambda')^{-k} A(t+kv_0),\qquad k\le64.
$$
平移重数有固定上界，且 $\lambda'=1+O_{\mathbb P}(X^{-1/2})$。因此相同平均估计延至 0 附近。小于 $\ell^{-1}$ 的区间直接用有界性，其余用 Cauchy 导数估计 $O_{\mathbb P}(\ell)$ 及网格间距 $O(\ell^{-3})$，得到
$$
 \int_0^{b_*}|F(t)|\,dt\le C_{\mathbb P}(\delta^2 J+\ell^{-1}).
 \tag{244}
$$
整个过程只对真实网格上的 $U^t$ 使用正性，格点之间用解析性控制绝对值。

在右半平面删去 $[0,b_*]$，用 $w=\sqrt{z^2-b_*^2}$ 映回右半平面。观察点 3 变成 $r_*=\sqrt{9-b_*^2}$。两岸的 Poisson 密度合并为
$$
 p_*(t)=\frac{2r_*t}{\pi(9-t^2)\sqrt{b_*^2-t^2}},\qquad
 \omega_*=\int_0^{b_*}p_*(t)\,dt
 =\frac2\pi\arcsin\frac{b_*}{3}=0.45571666\ldots>\frac49 .
$$
对 $\log|F|$ 用次调和上界。以 $p_*/\omega_*$ 作概率密度，在缝上对 $|F|/(p_*/\omega_*)$ 用对数 Jensen。因 $\int p_*|\log p_*|<\infty$，补回的熵项仅为常数。零点可先取 $\log(|F|+\varepsilon)$ 再令 $\varepsilon\downarrow0$。缝外以全域上界控制，于是
$$
 J\le C_{\mathbb P}(\delta^2 J+\ell^{-1})^{4/9},\qquad
 \boxed{\quad J=O_{\mathbb P}(\delta^{8/5}) .\quad}
 \tag{245}
$$
最后一步分别取括号内两项较大者。第一项占优时 $J^{5/9}\le C_{\mathbb P}\delta^{8/9}$，另一项占优时 $\ell^{-4/9}=o(\delta^{8/5})$。

### 3.4　好集与大响应例外集的精确平衡

取 $1/2\le s\le4/7$。在上述好集，先积 $x$ 得
$$
 \int_{E\cap{\rm good}}u h^{1-s}d\eta
 \le C\int_Y m_1 d^{1-s}d\gamma
 \le C_{\mathbb P}\delta^2 J^{2-s}+O_{\mathbb P}(X^{-1/8})
 \le O_{\mathbb P}(\ell^{-5/32}).
$$
这里用 $\gamma$ 总质量有界与 $(7/192)(2+(8/5)(10/7))=5/32$。$x\notin S_0$ 或 $\mathcal E>X^{-1/8}$ 的并集 $\mathcal B$ 具有 $\eta$ 质量 $O_{\mathbb P}(X^{-1/8})$，积分用 $(uh)^{1-s}u^s$ 与（241）得 $O_{\mathbb P}(\delta^{-2}\eta(\mathcal B)^{s/2})$。

在余下的 $E\cap\{h>2d\}$ 部分，记为 $W$。由（242），$\int_W h\,d\eta=O_{\mathbb P}(a_0)$。再由（243）和（242）对 $u$ 的第二个估计，得 $\int_Wu\,d\eta\le\int_W(m_1+(u-m_1)_+)d\eta=O_{\mathbb P}(a_0)$。于是
$$
 \int_W u h^{1-s}d\eta
 \le\left(\int_W u\,d\eta\right)^s
     \left(\int_E uh\,d\eta\right)^{1-s}
 \le C_{\mathbb P}\ell^{-21s/64}\delta^{-2(1-s)}.
 \tag{246}
$$
在 $s_*=4/7$ 恰为 $\ell^{-5/32}$。回到（241）的外端平均时这两项均乘 $X^{-1+s/8}$。对较小 $s$，（246）最多多出 $\ell^{C(s_*-s)}$，可由 $X^{-(s_*-s)/8}$ 吸收并保留积分因子 $O(1/\ell)$。反向项同理。$s<1/2$ 则直接用（241）及 $d_i\gtrsim\delta^2$，因 $15/16>13/14$ 有幂余量。先积分，再对独立端片用 Markov，最后换回真实端片的高概率事件。故
$$
 \boxed{\quad \mathbb A\mathbf1_E
 \le O_{\mathbb P}\big(\ell^{-5/32}/T_0\big).\quad}
 \tag{247}
$$

取光滑 $\varphi$ 在 $\theta\le\delta$ 时为 0、$\theta\ge2\delta$ 时为 1，单调且 $|\varphi'|\le2/\delta$。设
$$
 \chi(z)=\frac{\varphi'(\theta)}{\sqrt{\zeta(1-\zeta)}},\quad
 N_\chi=\left|\int_D\partial_s E_{\mu_s}\varphi(\theta)\,ds\right|,\quad
 B_j^\chi=\mathbb A\chi^2 E_z(P_j-\zeta)^2.
$$
带外令 $\chi=0$。前稿（51）–（52）给原标签在 $D$ 上有常数阶净变化。由 $|\varphi-J_i|\le C\delta^{-2}d_i$ 和（241）得 $N_\chi=\Omega_{\mathbb P}(1)$。又 $B_m^\chi\le4\delta^{-2}\mathbb A\mathbf1_E$，故
$$
 T_*=T_0\ell^{1/12},\qquad
 B_m^\chi=O_{\mathbb P}(1/T_*),\qquad
 N_\chi^2\le B_m^\chi\,\mathbb A_E d_m .
 \tag{248}
$$
末式是对 $dp_0[v]=E_z[S_m(H_i-\zeta)]$ 的加权 Cauchy，这里 $p_0=\zeta$，$S_m=E_z[S\mid Z_m]$。更直接地逐 $s$ 对连续性方程测试 $\varphi(\theta)$，取费用下确界再作时间 Cauchy，得到（233）。计算用 $5/32-2(7/192)=1/12$。

**参数范围。** 先固定任意小的 $v_0=1/k_0$，$k_0$ 为整数，取 $\omega<(2/\pi)\arcsin((2-2v_0)/3)$，$a_0\asymp\ell^{-\alpha}$，$\alpha<1/3$，$\delta=\ell^{-\alpha(1-\omega)/5}$。同样的平衡给增益 $\gamma=4\alpha\omega/7$。于是每个事先固定的
$$
 \gamma<\frac{8}{21\pi}\arcsin(2/3)=0.0884874\ldots
 \tag{249}
$$
均可用合适的固定参数达到。这里指正的 $\gamma$，没有取到临界值，也没有对随 $X$ 变小的 $v_0$ 声称一致常数。

### 3.5　再改进一次，先在短弧上分开离开原标签的部分

这一节把（246）的 $a_0^s$ 提高为 $a_0$。于是保留 $v_0=1/64$、$\omega=4/9$、$\alpha=21/64$，将（240）的宽度改成
$$
 \delta=\ell^{-49/768}.
$$
本节起 $E,\chi,B_j^\chi,N_\chi$ 都按新宽度重算。前面的 $1/12$ 结论不依赖本节。

设 $V=U^{a_0}$，$p=f\mathbf1_{S_0}$，$\rho=\|p\|_2^2$，用 $1_{S_0}$ 同时表示乘算子。对短弧限制两端都在 $S_0$ 且标签为 $i$，得到核
$$
 C_0=1_{S_0}(V\circ J_i)1_{S_0}=p\otimes p+D_0,\qquad
 0\le C_0\le V\ \text{逐点}.
$$
由（242）的准备估计，$1-\rho=O_{\mathbb P}(X^{-1/8})$，$\|D_0\|_{\rm HS}=O_{\mathbb P}(X^{-1/2+o(1)})$，$D_0$ 支撑在 $S_0^2$。以下令 $T=1,3$，$\Phi_1=u,\Phi_3=h$。在 $x\in S_0$ 上将 $U^T$ 的第一段分开，
$$
 \Phi_T(x,y)=d_T^\#(y)+r_T(x,y)+L_T(x,y),\quad
 d_T^\#=\sqrt X\, U^{T-a_0}p/G,\quad
 L_T=\frac{\sqrt X[(V-C_0)U^{T-a_0}](x,y)}{f(x)G(y)}\ge0 .
 \tag{250}
$$
$r_T$ 来自 $D_0 U^{T-a_0}$。由包络、$\|\mathbf1_{S_0}G\|_2\le X^{-3/8}$ 和 Cauchy，
$\int_{x\in S_0}|r_T|d\eta\le C\sqrt X\|D_0\|_{\rm HS}\|\mathbf1_{S_0}G\|_2=O_{\mathbb P}(X^{-3/8+o(1)})$。
因此 $\rho d_T^\#\le m_T+\int_{S_0}|r_T|f^2dx$。这里用到 $L_T\ge0$，并未给 $D_0$ 定号。

**关键估计。** 先对 $x$ 积分，令 $l_T(y)=\int_{S_0}L_T(x,y)f(x)^2dx$。由对称性，
$$
 l_T=\frac{\sqrt X}{G} U^{T-a_0}(V-I)p+
     \frac{\sqrt X}{G} U^{T-a_0}(I-C_0)p
 =:a_T+b_T,\qquad
 \|a_T\|_{L^2(\gamma)}=O_{\mathbb P}(a_0),\quad
 \|b_T\|_{L^1(\gamma)}=O_{\mathbb P}(X^{-1/8}).
 \tag{251}
$$
逐项验证。$0\le p\le f$，所以
$0\le(U^{v_0}-M')p\le (U^{v_0}-M')f=U^{v_0}f-\lambda' f$
逐点成立。最右边的 $L^2$ 范数为 $O_{\mathbb P}(X^{-1/2})$，因为固定正幂的差商 $|\lambda^{v_0}-1|/|\lambda-1|$ 在 $[0,\Lambda]$ 有界。再由 $M'=\lambda'f\otimes f+O_{\rm HS,\mathbb P}(X^{-1/2})$，得
$$
 U^{v_0}p=\lambda'\rho f+O_{L^2,\mathbb P}(X^{-1/2}).
$$
由于 $T-a_0-v_0$ 与零分离，$|\lambda^{T-a_0-v_0}(\lambda^{a_0}-1)|\le C a_0|\lambda-1|$。将 $U^{v_0}p$ 代入前项即得 $\|a_T\|_2$ 的断言。后项用
$(I-C_0)p=(1-\rho)p-D_0p$。
乘 $\sqrt X$ 后在 $G$ 权下积分，第一项由 $\sqrt X\langle G,p\rangle=O_{\mathbb P}(1)$ 付 $O_{\mathbb P}(X^{-1/8})$，第二项由 $D_0p$ 支撑于 $S_0$ 再付 $O_{\mathbb P}(X^{-3/8+o(1)})$。这里先用真实核正性取绝对值，再用 $U^{T-a_0}G\le C G$。

**如何用到角带。** 在（243）中保留全部位置的秩一主项，包括反方向和端点。记其右因子比值的相应平均为 $M(y)=(\lambda')^2\operatorname{avg} m_t(y)$。同一双边误差计算给
$\|\zeta h-M\|_{L^1(\eta)}=O_{\mathbb P}(X^{-1/2})$，
$\int M\,d\gamma=O_{\mathbb P}(1)$，且 $M\ge c(m_1+\bar m)$ 于高概率事件。去掉 $x\notin S_0$，并去掉 $|r_T|$、其 $x$ 平均、$|b_T|$ 或 $|\zeta h-M|$ 大于 $\epsilon=X^{-1/32}$ 的集合。总 $\eta$ 质量为 $O_{\mathbb P}(X^{-c})$，可按（246）之前的坏集方法忽略。对 $y$ 的例外直接按 $\gamma$ 删除。在余下部分
$$
 \Phi_T\le \tfrac54 m_T+L_T+C\epsilon,\qquad
 m_1+\bar m\le C\delta^2 h+C\epsilon,\qquad
 h\le C\delta^{-2}(M+\epsilon)\quad\text{在 }E .
$$
固定系数 $5/4$ 只需 $\rho\ge4/5$。在 $h\le2d$ 的好集沿用（245），把 $X^{-1/8}$ 改成 $C\epsilon$ 不影响证明。余下的 $W=E\cap\{h>2d\}$ 已去掉上述例外。在 $W$ 上 $h\le C(L_3+\epsilon)$，$u\le C(L_1+\delta^2 L_3+\epsilon)$。由（251），只在保留的 $y$ 上先对 $x$ 积分，得到
$$
 \left\|\int\mathbf1_W u f^2\,dx\right\|_{L^2(\gamma)}
 \le C_{\mathbb P}a_0,\qquad
 \int_W u h^{1-s}d\eta
 \le C_{\mathbb P}a_0\,\delta^{-2(1-s)}.
 \tag{252}
$$
最后一步用 $\|(M+\epsilon)^{1-s}\|_{L^2(\gamma)}=O_{\mathbb P}(1)$，因为 $2(1-s)\le1$。这就是把（246）中 $a_0$ 的幂从 $s$ 提高到 1 的原因。没有将 $L^1$ 控制的误差当作 $L^2$ 控制。

在 $s_*=4/7$，好集与坏集的指数分别为 $(49/768)(2+16/7)$ 与 $21/64-(49/768)(6/7)$，两者均为 $35/128$。对 $s$ 积分如前。由 $35/128-2(49/768)=7/48$，
$$
 \boxed{\begin{gathered}
 \mathbb A\mathbf1_E=O_{\mathbb P}(\ell^{-35/128}/T_0),\qquad
 T_\dagger=T_0\ell^{7/48},\quad B_m^\chi=O_{\mathbb P}(1/T_\dagger),\\
 \mathbb A_E d_m\ge N_\chi^2/B_m^\chi=\Omega_{\mathbb P}(T_\dagger),\qquad
 \int_D\mathcal J_s\,ds\ge\Omega_{\mathbb P}(T_\dagger).
 \end{gathered}}\tag{253}
$$
此处 $N_\chi$ 与（248）一样有常数阶下界。更一般地，取 $\delta=\ell^{-7\alpha(1-\omega)/20}$，两个指数的平衡给增益 $\alpha\omega$。对每个预定的 $0<\gamma<2\arcsin(2/3)/(3\pi)=0.15485\ldots$，先取足够小的固定 $v_0$ 和适当的 $\omega,\alpha$，可将（253）中的 $7/48$ 改为 $\gamma$，同时调整角带和常数。没有声称端点指数。第 4–6 节固定使用（253）的显式参数。

