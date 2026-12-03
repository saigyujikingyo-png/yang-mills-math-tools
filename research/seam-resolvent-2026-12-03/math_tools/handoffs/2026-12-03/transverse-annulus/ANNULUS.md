# 固定物理剪切源的横向环带和五个距离

本节给出两条**条件判据**。没有证明实际各向同性 Wilson 真空在无界时距上的符号。两条判据均使用[同一径向物理源](../../../../scalar/shear_parabolic_slab.md)和同一次提取。在每个固定物理时距先匹配相应读数，依原序细化、扩盒，最后让时距增大。下文的全谱推论另外使用[同相 Ward 比较](../../../../scalar/shear_gap_transfer.md) $m_2\le2\Delta$。重心配对只约束相分解覆盖的正谱；指定零测相需要另行匹配。

## 1　精确的有限时间分布

固定 $h>0$，非零、非负、四维径向光滑模板支撑半径小于 $h/4$，$O=-T_{12}(\partial_3\varphi)+T_{13}(\partial_2\varphi)$。在 $t>2R_0$ 使用 $H(t)>0$ 及其空间横向动量概率 $\rho_t$，令
\[
 H(t)=\int e^{-tE}d\nu(E),\qquad \inf\operatorname{supp}\nu=m_2,\qquad
 Y=ht|p_\perp|^2,\qquad \nu_t(dE)=e^{-tE}d\nu/H(t).
\]
这里 $E$ 是原同点正时间谱的积分变量。下面给出 $\rho_t$ 的一种抽样表示，不能将所得辅助变量当作原始的能量与动量联合测量。

**抽样公式。** 从 $\nu_t$ 取 $E$。给定 $E>0$，抽 $a>0$，密度
\[
 \frac{E}{2\sqrt{\pi}}a^{-3/2}
 \exp\!\left(tE-\frac{E^2}{4a}-t^2a\right).
\]
置 $Z=4ht\,a$，抽独立的 $V\sim\Gamma(2,1)$，密度 $v e^{-v}$。则 $Y$ 与 $ZV$ 同分布。$E=0$ 时可令 $Z=0$。物理旋度没有零能原子。

证明由[圆盘与热核恒等式](../corner-arms/GREEN.md)及 [Bessel 积分](https://dlmf.nist.gov/10.32.E10)的半整数情形。对 $r\ge t$ 有
\[
 e^{-rE}=\frac{E}{2\sqrt\pi}\int_0^\infty a^{-3/2}
   e^{-E^2/(4a)-ar^2}\,da .
\]
在热平均里取 $r^2=t^2+4ht\,u v$，对 $v e^{-v}dv$ 积分得到
$\mathbb E_{\rho_t}e^{-uY}=\mathbb E(1+u Z)^{-2}$。这等于所述乘积的 Laplace 变换。所有交换先用正积分。也可在径向恒等式中逐个高斯作 Fourier 变换。

这给离零硬环 $A\le Y\le B$ 的有限时间计算式。设 $d=\sqrt{E^2+c/(ht)}$，$c>0$，
\[
 T_c(E)=\frac{E}{d}\exp\left[-\frac{c}{h(d+E)}\right]
       \left(1+\frac{c}{2htd^2}+\frac{c}{2hd}\right).
\]
则 $\rho_t[A,B]=\int(T_A-T_B)\,d\nu_t$。证明将 $1-c\partial_c$ 施于 $\mathbb E[e^{-c/Z}\mid E]=(E/d)e^{-t(d-E)}$。此操作对应形状二的上尾。$T_c(0)=0$。若另在辅助时间积分上截断，只可用**同一**正测度与同一能区，丢掉的环带绝对概率至多为该时间尾概率。这个辅助截断和[有限圆矩阵元截断](CUTOFF.md)有不同含义。

## 2　谱底无原子和分母趋零

对条件密度求矩给
\[
 \mathbb E[Z\mid E]=2hE,\quad
 \operatorname{Var}(Z\mid E)=4h^2E/t,\qquad
 \mathbb EY=4h\langle E\rangle_t,\quad
 \mathbb EY^2=24h^2\big(\langle E^2\rangle_t+\langle E\rangle_t/t\big).
 \tag{2}
\]
例如将归一积分视为 $e^{-E\sqrt{s}}$ 在 $s=t^2$ 的值，对 $s$ 求两次导数即可。正谱倾斜使 $E$ 集中于 $m_2$，固定正时间缓冲使二矩一致可积。故
\[
 Y\Longrightarrow zV,\qquad z=2hm_2 .
\]
特别地 $m_2>0$ 时硬环极限是 $(1+A/z)e^{-A/z}-(1+B/z)e^{-B/z}$。$m_2=0$ 时硬环质量趋零。仅靠弱收敛不能判定一个在原点取零的有符号窗口从哪侧趋近零。

关键补充是 $m_2=0$ 时
\[
 \frac{\mathbb EY^2}{\mathbb EY}
 =6h\left(\frac{\langle E^2\rangle_t}{\langle E\rangle_t}+\frac1t\right)
 \longrightarrow0.                                                   \tag{3}
\]
第一比值是 $E\,d\nu$ 的倾斜均值。旋度无零原子，谱底为零时每个 $(0,\epsilon)$ 有正谱权，故乘 $E$ 后谱底仍是零。这里没有假设密度的幂次或收敛速率。若把原子加在一个有隙源的零能处，这一步会失效。

## 3　真正的物理动量环带

固定 $t=j^2h$。使用有界乘子
\[
 P(Y)=Y(Y-2)(7-Y)e^{-Y/4},\qquad S_j=\langle f_t,P(htL_\perp) f_t\rangle .
\]
它仅在 $2<Y<7$ 为正，即 $|p_\perp|$ 在 $\sqrt{2}/(jh)$ 和 $\sqrt{7}/(jh)$ 之间。极大动量由指数压下。可由同一热平均 $Q(t,u)$ 在 $u=ht/4$ 处的前三阶导数读出，系数依次 $14ht,\ 9(ht)^2,\ (ht)^3$，导数针对 $u$。

若 $m_2=0$，逐点有 $P(Y)\le-14Y+(25/2)Y^2$，故由 (3) 最终严格为负。若 $m_2>0$，用 $Y e^{-Y/4}$ 对极限概率加权并归一后，得到形状三、尺度 $v=z/(1+z/4)$ 的 Gamma 律。极限的符号由
$-12v^2+27v-14$ 决定。因此
\[
 \boxed{S_j\ge0\text{ 沿无界子列}\quad\Longrightarrow\quad
 h\Delta\ \ge\ \frac{27-\sqrt{57}}{69+\sqrt{57}}>.25408501 .}
\]
实际给出 $(27-\sqrt{57})/24\le v\le(27+\sqrt{57})/24$。太重的场也可不通过。本判据只用单一固定 $h$ 和固定模板。

原格取 $Y_a=ht\cdot 4\sum_{i=2,3}\sin^2(ap_i/2)/a^2$。按[原配对与插值](../corner-arms/GREEN.md)对每个固定 $j$ 匹配整个空间谱，要求格点插值的特征函数逐点趋于同一连续配对并在零点连续。紧集上一致收敛、有界乘子与紧性传递上式。只有有限个预定平移可匹配时，使用下一节。裸 $6^3$ 环上 $\lambda=2,\ldots,7$ 的权重不能直接代入 $P(ht\lambda)$。

## 4　五个非零距离，无需同点分母

也可放弃完整横向动量匹配。令 $U_i$ 是横向物理位移 $jh$，放在两臂之间，记
\[
 Y_{\rm lat}=4-U_2-U_2^*-U_3-U_3^*,\qquad
 S'_j=\langle f_t,Y_{\rm lat}(Y_{\rm lat}-2)(6-Y_{\rm lat}) f_t\rangle .
\]
写 $C_q$ 为 $z=(k_2,k_3)jh,\ k_2^2+k_3^2=q$ 对应配对的正负及轴置换平均。两维最近邻和 $W=4-Y_{\rm lat}$ 给多项式 $16-4W-4W^2+W^3$，同点项精确为零。展开 24 个非零位移，
\[
 \boxed{S'_j=20C_1-32C_2-16C_4+24C_5+4C_9 .}                    \tag{4}
\]
格上直接使用 24 项，位移半径至多 $3jh$。在固定 $j$ 过原格和扩盒极限即可。这里 $0\le Y_{\rm lat}\le Y$，且 $Y-Y_{\rm lat}\le Y^2/12$，来自 $0\le u^2-2(1-\cos u)\le u^4/12$。故
$S'_j/H(t)\le-12\mathbb EY+9\mathbb EY^2$。在无隙情形由 (3) 可知这条无同点项的行也最终严格为负。

其余情形令 $x=hm_2/2=z/4$。沿抛物尺度，$C_q/H(t)\to(1-qx)e^{-qx}$。这直接由 $r-t\to qh/2$ 及 $-(\log H)'(r)\to m_2$ 得出。令 $F(x)$ 是用这五个极限代入 (4) 的结果，则
\[
 F(x)<0\quad (0<x\le.2590712\ \text{或}\ x\ge1.8),\qquad F(1/2)>5.12 .
\]
[physical.py](physical.py) 对正系数项用 $(1-qx)e^{-qx}$ 的 32 阶 Taylor 上界，负系数项用 31 阶下界。余项从所取阶后起绝对值递减。合并后除去 $x$，在整个低区间的 32 个 Bernstein 系数严格负，最大项小于 $-2.97\times10^{-6}$。在 $x\ge1.8$ 保留负的第一项，两个正项相对其绝对值的和至多
$\tfrac85(2x-1)e^{-x}/(x-1)+\tfrac45(4x-1)e^{-3x}/(x-1)$，在起点已小于一且继续下降。于是
\[
 \boxed{S'_j\ge0\text{ 沿无界子列}\quad\Longrightarrow\quad
 .2590712<hm_2/2<1.8,\quad h\Delta>.2590712 .}
\]
这一行只要求同一物理源的五组平移。它避免估计 $H$ 作分母，仍然需要控制五组量的净符号和差分误差。

## 5　两个有意保留的失败测试

1. 四维无质量点标量应力在分离点有 $H(t)\propto t^{-10}$，$C_q/H=(1-4q/j^2)/(1+q/j^2)^6$。代入 (4)，$j=2,3,4$ 均为正。$j=1,5,6,7$ 负，由 (2) 有 $\mathbb EY^2/\mathbb EY=72/j^2$，故 $j\ge8$ 全负。物理平滑窗口 $S_j$ 则 $j\ge9$ 全负。正的有限前缀、一次过线均不够。这个点源只用作显式分离点对照，判据本身使用光滑词。
2. $Y_{\rm lat}$ 是有限物理步长的周期乘子，带内也允许高频折返。若误换成真实 $Y$ 并沿用端点 2、6，则 Gamma 律的按 $Y$ 加权均值为 $-12(z-1)^2$，没有严格正例。而 (4) 在 $z=2$ 严格为正。第 3 节用 2、7 和指数权解决了这个问题。两条行分别检验，数值不能互换。

**尚缺的原作用输入。** 对固定同相、同一 $h$ 和模板，需在任一条行付清全部截断、校准和极限误差后获得无界子列的非负号。这里给出了可否证的行和翻译常数，未支付该输入。
