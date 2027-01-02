# AR · 只在一臂改变耦合，长盒用有界后验交换

接 [AX 第 0 节](../etd46-fixed-rectangle-20270101/RECTANGLE.md) 的普通周期 Wilson 格及分隔。**有限格 PROVED-DRAFT**。本判据既不需要已知 A0，也不以接近 1 的短圆成功率作为独立先验。仍需一个长盒读数。目标轨道上费用一致有界为 **OPEN**。

## AR1 · 三个量

在短圆 $(4,2w,8,32)$ 上读一臂 $s=(\sigma,x,y)$，真实概率律记为 $P_0$。包括水平边、已冻结交线及该臂两端。$M_\sigma(x,y)>0$ 为 AX3 的真实开积分。取仅依赖 s 的非零试探 $Q_\sigma$，对 x、y 分离秩至多 $R$，可有符号。定义

$$
 q(s)=\frac{|Q_\sigma/M_\sigma|^4}{\mathbb E_0|Q_\sigma/M_\sigma|^4},
 \quad Y=q^{1/4},\qquad D=\mathbb E_0[-\log q].
$$

假设分母正且有限。$q$ 是密度比，$D$ 是 $P_0$ 到 $qP_0$ 的相对熵。$D$ 可为无穷，此时直接测下尾。另需

- 短圆 $A=A_x>0$，即两份独立 x 向对径片换配亲和度，定义见 AX4。
- 长盒 $a=\mathrm{Tr}((hh^*)^2)>0$，其中 $h=\sqrt{dP_{BV}/d(P_B\otimes\pi)}$。这是两份独立的真实 $(B,V)$ 交换 V 的亲和度，见 [QA2](POSTERIOR.md)。这里 B 是本长盒的冻结记录，不同于 $\sigma$。须使用对应边缘积分，不能把[原始作用差](SEAM.md)视为相等。

取 $u>0$ 及任意上界 $p\ge P_0(q<e^{-u})$，可截至 1。当 $u>1$ 可直接用 $p=\min(1,D/(u-1))$。令

$$
 z=[1-\sqrt{p/A}]_+,\qquad \Delta=\sqrt a-\sqrt{1-z^4}.
$$

则

$$
 \boxed{\Delta>0\quad\Longrightarrow\quad
 K_T\le\frac{R^4 e^u}{A\Delta^4}.} \tag{AR}
$$

尤其 $A,a$ 各有任意一致正下界、$D$ 有一致上界且 $R$ 有界时，先取一个固定的大 u 即可排除正线性热迹增长。无需 $a$ 接近 1。若 $R$ 次指数增长，同样排除。若 $D=o(T)$，可随 T 取 $u=o(T)$ 仍使 $p$ 足够小。若两亲和度也在缩小，则应代入原式，不能只分别要求它们次指数。

**为什么可用熵。** 令 $p_0$ 为实际坏集概率。坏集上 $-\log q>u$，补集用 Jensen，得 $D\ge p_0u+(1-p_0)\log(1-p_0)\ge p_0(u-1)$。若有尾概率可直接用，尤其允许在低秩核的零集上丢质量。

## AR2 · 证明

**短圆只付一臂。** 在长圆上置 $F=\prod_{i=1}^4Y_i$，镜像用同一函数。短圆四臂乘积的期望由 Hölder 至多 1。AX4 的夹核比较给 $\mathbb E_T F\le1/A$，无四臂独立性假设。AX4 的换盒二矩给一臂合格的长圆概率至少 z。AX3 对合格事件作正时和空间两次反射，四臂同时合格的事件 G 满足 $\Pr_T(G)\ge z^4$，且在 G 上 $F\ge e^{-u}$。

**保留列归一。** 记两墙密度为 $r_B(x',y')$，相对 $\mu_B\otimes\nu_B$，这里 $x',y'$ 为四臂整组。$r_B F$ 是一个至多 $m=R^4$ 秩的有符号核的绝对值。此处先替换掉四个真实开积分，再取绝对值，不断言绝对值保持秩。定义

$$
 w(B,y')=\int r_B F\,d\mu_B,\qquad \alpha=\sqrt{F/w},
$$

零列取 $\alpha=0$。每个非零列有 $\mathbb E[\alpha^2|B,y']=1$。归一化之前的有符号列在 $\mu_B$ 的一范数恰为 w。按 [BW1](../etd46-fixed-rectangle-20270101/new_buffer.md) 最大行列式单位基，全部归一列的绝对值同时受 $m l_B(x')$ 支配，$l_B$ 为某个概率密度。具体取各基向量绝对值的均值，各坐标绝对值不超过 1。用 AX2 的可数近似选择时先付 $(1-\eta)^{-1}$，最后送 $\eta\downarrow0$。因此

$$
 \alpha P_{BXY}\le\sqrt{m\,P_{BXY}\cdot(P_B l_B\mu_B\nu_B)}.
$$

用同一真核推送 $X\to U,Y\to V$，第二律给出 $l'_B(du)P_{BV}$，几何平均方向由 Cauchy 保留。按 [Q2 及其几何均值版](POSTERIOR.md)，核 $h\mathbb E[\alpha|B,V]$ 的算子范数至多 $\sqrt{m/K_T}$。因 $X\perp V\mid B,Y_{\rm wall}$，有 $\mathbb E[\alpha^2|B,V]\le1$，故所推子律的 BV 边缘受 $P_{BV}$ 支配，且 $\mathbb E w=\mathbb E_T F$。该步骤只拿条件列归一作证明，现场无须估计 w。

**给后验留出位置。** 取 h 的非负单位左右首奇异向量 $f,g$，置 $\xi=f(B)g(V)/h(B,V)$，零处置零。真律下 $\mathbb E\xi=\|h\|_{\rm op}\ge\sqrt a$，$\mathbb E\xi^2\le1$。故 $\mathbb E[\xi;G]\ge\Delta$，且 $\mathbb E\xi\alpha\le\sqrt{m/K_T}$。在 G 上 w 正且有限（除去零测集）。两次 Cauchy 给

$$
 \Delta^2\le \mathbb E[\xi/\sqrt w;G]\mathbb E[\xi\sqrt w;G]
 \le e^{u/2}\mathbb E[\xi\alpha]\sqrt{\mathbb E w}
 \le e^{u/2}\sqrt{m/(A K_T)} .
$$

移项即 AR。把 $\sqrt a$ 换成对 $\|h\|_{\rm op}$ 的其他下界同样可行。若用原 A0，则可改用有界截断权 $\tau$，见 AX1 与 SG1。

## AR3 · 固定盒内求最合适的秩一核

令 $L=\log M_\sigma$。试探 $Q=\exp((f(\sigma,x)+g(\sigma,y))/4)$，$H=f+g-4L$。现场只需给出

$$
 D(f,g)=\log\mathbb E_0 e^H-\mathbb E_0 H .
$$

不必知道单臂边缘密度相对 Haar 的值。固定两组边缘 $(\sigma,x)$、$(\sigma,y)$ 与 $P_0$ 相同的耦合类记为 $\Pi$。有

$$
 \boxed{\inf_{f,g}D(f,g)=
 \sup_{\gamma\in\Pi}\big\{4(\mathbb E_0 L-\mathbb E_\gamma L)
       -D_{\rm KL}(\gamma\Vert P_0)\big\}.}\tag{AR3}
$$

**有限格证明。** 对任一 $\gamma$，右侧目标恰为 $D(f,g)-D_{\rm KL}(\gamma\Vert qP_0)$，因 $f+g$ 的期望不变。给定 $\sigma$，以两端边缘乘积为底，令 $k$ 为 $M_\sigma^{-4}$ 乘真实条件密度比。有限紧格光滑正权给固定格上的上下界 $0<l\le k\le b$，不要求随格一致。交替以当前行积分、列积分归一，即反复令 $f=-\log\int k e^g$，$g=-\log\int k e^f$，各积分按对端真边缘。对两个输入沿线段求导，输出差为按各行倾斜的输入差期望的负值再沿线积分。每个倾斜行都支配相同的归一 $e^g$ 底乘 $l/b$，故振幅收缩至多 $1-l/b$。列同理。在连续函数模常数的完备空间取固定点；每轮对一个端点重新置零使可测性由迭代保留。极限两步只差常数，而总行质量和总列质量必须相等，故整体密度可精确同时归一。得 $qP_0\in\Pi$，取等成立。收缩速率不保证加细后仍好。

**如何判失败。** 任意一对函数给上界；任一保持边缘的 $\gamma$ 只给最优价格的下界。不能把有限样本上较低的拟合损失作为原律证书。若上端点、下端点和纯盖板因子重分配，$L$ 只改动可加项，最优价格不变。按格子或连续分箱时，要把箱内振幅或积分余差计回。

**两样本的下界。** 在同一水平记录 $\sigma$ 下独立抽两个端点对 $s,t$，用 [SG2](SWAP.md) 的有向交比 $D_\sigma(s,t)$。在 $D_\sigma>0$ 时交换两个 y，否则保持。随机等概率取输出的一行。所得 $\gamma$ 两边缘不变，$4(\mathbb E_0 L-\mathbb E_\gamma L)=2\mathbb E[(D_\sigma)_+]$。若已知生成行的密度比，仅须再减其 KL。无需算该密度时，交换后选中行与交换前未错配或任意错配行的混合比较，得
$$
 D_{\rm KL}(\gamma\Vert P_0)\le \log2+
 \mathbb E_0\big(\log^+(1/r_\sigma)\big)+
 \mathbb E_{\sigma,\mu_\sigma\otimes\nu_\sigma}\log^+(1/r_\sigma),
$$
其中 $r_\sigma$ 为真实单臂端点条件密度相对 $\mu_\sigma\otimes\nu_\sigma$。确切地，$\gamma$ 受 $P_0$ 与同水平边缘积之和支配，故 $d\gamma/dP_0\le1+1/r_\sigma$，再积分正部即可。没有上界就不能忽略这项。

若能计算真实端点配对对数比 $D_r=\log[r_\sigma(x,y)r_\sigma(x',y')/(r_\sigma(x,y')r_\sigma(x',y))]$，还可直接对两行定价。设上述确定性换配后的联合律为 H。H 相对同一 $\sigma$ 下原两行条件积的密度在 $D_\sigma<0$ 区域为 $1+e^{-D_r}$，在等号处为 1，在正区为 0，由对合的两张原像可知。两输出行对称，给定 $\sigma$ 时联合 KL 至少为两边缘 KL 之和，故 $2D_{\rm KL}(\gamma\Vert P_0)\le\mathbb E_H[\mathbf1_{\{D_\sigma<0\}}\log(1+e^{-D_r})]$。切勿用 $D_\sigma$ 直接顶替 $D_r$。

**更便宜的上界。** 取 $L$ 在 s 上的可加下支撑 $f_0+g_0\le L$。取 $f=4f_0,g=4g_0$ 得 $D(f,g)\le4\mathbb E_0(L-f_0-g_0)$。只需原律下的平均松弛量。这一路可与 WG5 的最坏行振幅比较。

## AR4 · 用有限表和原核交叉验算

[arm.py](arm.py) 用有理表返回可审的 $D(f,g)$ 区间、任一对偶耦合的费用下界及 AR 的热迹上界。代码中的行列因子为 $e^f,e^g$。定向误差按区间处理，未知则不出证书。连续 Wilson 表若只提供估计，没有获得资格。

投影思路参考 [Léonard 定理 2.8](https://arxiv.org/pdf/1308.0215#page=17)、[Nutz 推论 1.12](https://www.math.columbia.edu/~mnutz/docs/EOT_lecture_notes.pdf#page=12) 与[有界核的缩放](https://www.gpeyre.com/ot4ml/compact/CourseOT-compact.pdf#page=45)。后验谱迹参考 [Cullina 等定义 1](https://arxiv.org/pdf/1805.03829#page=2)。单侧真实条件列、交换与短盒限序的结合在此重证。
