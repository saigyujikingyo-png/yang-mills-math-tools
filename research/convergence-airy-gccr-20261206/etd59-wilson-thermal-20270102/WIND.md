# WM · 由局部面控制三重低能电通量和短时记录纯度

**PROVED-DRAFT / CONDITIONAL。** 在有限截止上，先用三个绕圈读数的**实际范数和**归一化，再在固定短时间做变分。这样可以用单面二阶矩或固定时间窗的坏面概率控制同一能量的三个正交带电态。下面先证明所需的有限格推论，再说明 [Yan Ru Pei，2701.01119v1](https://hexagonmath.org/pdf/2701.01119v1#page=2) 的条件小盒结果提供了哪些输入。没有证明该稿 Hypothesis 2.2，也没有把小盒的结论外推到大物理盒。

## WM1 · 两类局部输入

取四维纯 SU(2) 各向同性 Wilson 作用，概率 Haar，周期空间边长 $nD$，无磁扭转，完整 Gauss 迹。T 是细格一步传递，$\lambda$ 是首根，$\Omega$ 是正的单位真空。粗时间一步为 D 个细步，记
$$
 Q=(T/\lambda)^D,\qquad \operatorname{spec}_{>0}Q=\{e^{-g_i}\},\qquad
 0=g_0<g_1\le g_2\le\cdots .
$$
能量按重数列出。这里期望取**无限时间真空律**，在其上作局部协变阻塞，得到平稳粗场，空间边长为 n。也可直接取原场 $D=1$。传到有限周期迹时只用同一 T 的谱。

固定空间原点，在粗时刻 t 沿两条轴各绕正向一周，记平行输运为 $A_t,B_t$。令 $W_a(t)$ 依次为 $A_t,B_t,A_tB_t$ 的实半迹，写
$$
 S=\sum_{a=1}^3 E W_a(0)^2,\qquad C_a(s)=E[W_a(0)W_a(s)] .
$$
以单位四元数的弦距计。对所用空间面和时间面，分别取 $E|V_p-1|^2$ 的上界 $u_{\rm s},u_{\rm t}$。则
$$
 S\ge H=\tfrac34-\tfrac14 n^4u_{\rm s},\qquad
 S-\sum_a C_a(s)\le d_s=3n^2s^2u_{\rm t} . \tag{1}
$$

证明沿用 [Pei，Lemma 7.3 和 §7.3](https://hexagonmath.org/pdf/2701.01119v1#page=44)。记三个半迹为 $x,y,z$，$r_c=|ABA^{-1}B^{-1}-1|$。四元数乘法给
$$
 x^2+y^2+z^2=1+2xyz-r_c^2/4\ge3/4-r_c^2/4.
$$
若平方和低于 $3/4$，则 $|xyz|<1/8$，其余情形直接成立。提升到空间覆盖格，交换子是 $n\times n$ 方形边界的输运。逐面替换边界路径，弦距至多是 $n^2$ 张面弦距之和，平方后用 Cauchy 即得首式。时间方向把另一端绕圈输运到同一基点标架，每条边每步用一张时间面。三项分别经过 $ns,ns,2ns$ 张面，半迹差至多为相应弦距和。平稳性给
$$
 S-\sum_a C_a(s)=\tfrac12\sum_a E(W_a(s)-W_a(0))^2 .
$$
故系数是 $(1+1+4)/2=3$。上述求和允许面间完全相关。

另一种输入是以至少 $1-\xi$ 的概率，所用面弦距同时至多 $\epsilon$。可直接取
$$
 H=(1-\xi)(\tfrac34-n^4\epsilon^2/4),\qquad
 d_s=3n^2s^2\epsilon^2+6\xi. \tag{2}
$$
在坏事件只用每项差至多 2，避免将坏事件损失乘以面积平方。以下均要求 $H>0$。

## WM2 · 固定反射余量的归一化变分

需要三条互相独立于数值小量的结构性质。

1. Q 是正、自伴、紧的压缩，真空单重。三种空间中心缝翻转及空间轴置换酉地作用，保持真空，与 Q 对易。
2. 粗读数与细场间的条件核对中心缝翻转协变。即在空间第 i 轴穿缝的正键上乘 $-1$，在粗细两层作用相容。
3. 有固定非负整数 q 和细场 Hilbert 空间的向量 $v_a$，满足
$$
 \langle v_a,Q^k v_a\rangle=C_a(2q+k),\qquad k=0,1,\ldots . \tag{3}
$$
向量由协变的半空间插入给出，故中心特征标依次为 $\{1\},\{2\},\{1,2\}$，即当且仅当 i 属于该集合时第 i 个翻转乘 $-1$。

对原场，$q=0,\ v_a=W_a(0)\Omega$，可取 $k=1$。对 [Pei，Lemmas 6.1–6.3](https://hexagonmath.org/pdf/2701.01119v1#page=36) 的阻塞场，$J_1=J_0\ge4$ 且 $J_{i+1}-J_i\in\{0,1\}$，读数的时间延伸至多
$$
 c_0=\sum_{i\ge1}(J_i+3)/D_{i-1}
 \le \tfrac32 J_0+21/4<q=2J_0+5 .
$$
令 $F=W_a(q)$，$\widetilde F$ 为给定细场后的均值。取 p 个细步足以覆盖其支撑，以带插入核定义 $v_a=\lambda^{-p}K_{\widetilde F}\Omega$。反射使两侧插入分别位于 $-q,q+k$。切口两侧用到的辅助随机量条件独立，即使 $k=0$ 也有正余量，这就给出 (3)。[Lemma 7.2](https://hexagonmath.org/pdf/2701.01119v1#page=43) 的覆盖格中心变换给出每步条件核的协变性。对插入核同时变换两端并对内部场换元，真空不动，剩下的符号正是对应的中心特征标。仅知读数无条件均值为零不足以推出这个结论。

取整数 $k\ge1$，$s=2q+k$，令 $r=d_s/H<1$。由 (3) 的 $k=0$ 和一般 k 两式，
$$
 0<S-d_s\le\sum_a\langle v_a,Q^k v_a\rangle
 \le\sum_a\|v_a\|^2=\sum_a C_a(2q)\le S .
$$
末步为平稳性。因此
$$
 \frac{\sum_a\langle v_a,Q^k v_a\rangle}{\sum_a\|v_a\|^2}
 \ge 1-d_s/S\ge1-r .
$$
至少一个非零向量的 Rayleigh 商达到 $1-r$。在它的非平凡中心特征空间内取 Q 的首根，正性及紧性保证存在本征向量。置换三个空间轴，单轴标生成三个单轴标，双轴标生成三个双轴标。不同标在某个酉对合下符号相反，因此彼此正交且都与真空正交。置换保持本征值，得到
$$
 \boxed{0<g_1\le g_2\le g_3\le g_{\rm orb}\le
 \Gamma=-k^{-1}\log(1-r).} \tag{WM}
$$
$g_{\rm orb}$ 是得到的三重或更高重能量。前三个正能量未必相等。无需猜测哪一标的试探向量最优，也未推出七个非平凡标都低能。

## WM3 · 小盒窗口内的条件结论

使用 [Pei，Theorem 1.1，式 (1.1)–(1.2)](https://hexagonmath.org/pdf/2701.01119v1#page=2) 的调度、[Hypothesis 2.2](https://hexagonmath.org/pdf/2701.01119v1#page=4) 的带修正单步估计以及由它们导出的 Lemma 7.1。取奇整数 $L_i\ge3$，$D_0=1,\ D=D_N=\prod_{i=1}^N L_i$，设
$$
 b\ge b_*,\quad \ell=\log b,\quad M=\exp((\log\ell)^2),
 \quad n\in4\mathbb N,\qquad
 C_{\rm box}\ell^2\le n,\quad n^7\ell^2\le cM^2 .
$$
此处 7 是 PDF 第 2 页的上标，在第 43 页吸收坏块代价时也出现。裸耦合必须取该构造选中的同一 $\beta_N$，满足
$$
 b+\tfrac12 b_0\log D\le\beta_N\le b+2b_0\log D,\qquad b_0=11/(3\pi^2).
$$
仅落在这个区间内无保证。时间周期变化时保持裸耦合不变。

[该稿 Lemma 7.1，pp. 41–43](https://hexagonmath.org/pdf/2701.01119v1#page=41) 对 $1\le s\le b$ 的整数 s，在无限时间真空律上给出 (2) 的输入，$\epsilon=M/(200n^2\sqrt b),\ \xi=b^{-3}$，对 N 一致。取 $k=2q,\ s=4q\le b$，则
$$
 r=
 \frac{48q^2 M^2/(200^2 n^2b)+6b^{-3}}
 {(1-b^{-3})(3/4-M^2/(4\cdot200^2 b))},\qquad
 \sup_N g_3\le\Gamma=O_q\!\left(\frac{M^2}{n^2 b}\right).
$$
因为 $n\le M$ 且 $M=b^{o(1)}$，对充分大的 b 有 $H>0,\ r<1/2$。在 (1) 中同样取 $k=2q$ 可最小化 $(2q+k)^2/k$，不要求此选择精确优化 (2)。[原稿 §7.4，pp. 45–46](https://hexagonmath.org/pdf/2701.01119v1#page=45) 已用这些特征标证明极限空间秩至少四，用长时间和三项各自的范数上界给出 $g_1\le M/(5n\sqrt b)$。这里保留短时间的平方损失和实际总范数，得到更小的量级及有限截止的三重能量上界。此步没有调用早时热迹上界。

## WM4 · 完整周期迹上的四权不等式

在相同空间、相同裸作用上令 $Z(t)=\operatorname{Tr}T^t$，以下 t 为细步数。令
$$
 \Phi(z)=\frac{1+3z^2}{(1+3z)^2}
 =\frac14+\frac{3(1-z)^2}{4(1+3z)^2}.
$$
对任意正整数 t，设 $z_t=\exp(-t\Gamma/D)$。由 (WM) 有
$$
 \boxed{\frac{Z(2t)}{Z(t)^2}\le \Phi(z_t).} \tag{4}
$$

事实上，除去每细步的共同首根因子，真空及刚才选出的三态权重为 $1,x,x,x$，其中 $x=e^{-tg_{\rm orb}/D}\ge z_t$。写 $X=1+3x,\ Y=1+3x^2$。其余各态权在 $[0,1]$，总和 w 可大，平方和至多 w。由于 $2Y-X=1-3x+6x^2\ge5/8$，有
$$
 \frac{Z(2t)}{Z(t)^2}\le\frac{Y+w}{(X+w)^2}
 \le \frac{Y}{X^2}=\Phi(x)\le\Phi(z_t).
$$
最后一步用 $\Phi$ 在 $[0,1]$ 递减。于是即使尾部存在比选出的三根更大的权也可使用 (4)，不必限制 $z_t\ge1/2$。

取 $j=nD/2$，这是偶数，空间正好为 $(2j)^3$。记
$P_1=Z(2j)/Z(j)^2,\ B_j=2\log Z(j/2)-\log Z(j)$。对 (4) 分别取 $t=j,j/2$，得
$$
 \sup_N P_1\le\Phi(e^{-n\Gamma/2})\le
 \tfrac14+\tfrac3{16}n^2\Gamma^2
 =\tfrac14+O_q\!\left(\frac{M^4}{n^2 b^2}\right),\qquad
 B_j\ge-\log\Phi(e^{-n\Gamma/4}).
$$
后式是下界。故在这个小盒弱耦合窗口，即使早时迹另有截止一致上界，所需的近一纯度起点仍会失败。这里的短周期迹是有限截止谱恒等式，不要求 $j/D$ 或 $j/(2D)$ 满足原稿粗时间 $T\in4\mathbb N,\ T\ge n$ 的 RG 输入条件。

## WM5 · 对短时记录的后果

沿用 [ETD58 WT2、WT5](../etd58-wilson-information-20270102/WINDOW.md) 在同一 j 周期上取两对径片 X、Z，再各用本端独立条件通道读 U、V。记录纯度 $P_0$ 指其平方根联合密度核的奇异值四次方和。对 WT 的 $l=1$ 或 $l=2s'$、$1\le s'\le j/4$，两端条件方差和满足
$$
 \tau=t_X+t_Z\le 2(1-e^{-l B_j/j})\le 2l B_j/j .
$$
这与 WM3 的真空场阻塞是两种不同操作。

按 [EH1](../etd58-wilson-information-20270102/ENTROPY.md) 先把随机标签并入两端。在增广边缘的乘积上令 A 为细联合密度比的平方根，R 为粗联合密度比的平方根拉回。两者 Hilbert–Schmidt 范数均为 1，Schatten 四范数为 $P_1^{1/4},P_0^{1/4}$。设 $\Pi$ 为两端分别对 U、V 作条件期望。[LO1](../etd58-wilson-information-20270102/LOSS.md) 给 $\Pi A=R(1-d)$，$0\le d\le1$，且 WT5 给 $E_{UV}(2d-d^2)\le\tau$。因此
$$
 \|A-R\|_2^2=2E_{UV}d\le2\tau,\qquad
 \|\Pi A-R\|_2^2=E_{UV}d^2\le\tau .
$$
第一式直接给 $P_0^{1/4}\le P_1^{1/4}+\sqrt{2\tau}$。第二式更好，因左右正交压缩不会增大 Schatten 四范数，且四范数不超过二范数。因此
$$
 \boxed{P_0^{1/4}\le P_1^{1/4}+\sqrt{\tau}
 \le \Phi(e^{-n\Gamma/2})^{1/4}+\sqrt{2lB_j/j}.} \tag{5}
$$

只要沿**同一轨道**有 $lB_j/j\to0$，便有 $\limsup_N P_0\le\Phi(e^{-n\Gamma/2})$，特别适用于固定 b、n，$\sup_N B_j<\infty,\ l=o(j)$。反之，若 $P_0\ge p$，则必有
$$
 B_j\ge\frac{j}{2l}\,[p^{1/4}-\Phi(e^{-n\Gamma/2})^{1/4}]_+^2 .
$$
这提供一个可证伪的二选一检验。对任意读数，若有直接的 $\tau$ 界，仍可用 (5) 第一不等式。没有该输入时，常值记录便可有 $P_0=1$。

[HT4–5](HEAT.md) 若在 $n=4n_0$ 和同一 $\beta_N,D_N$ 上同时给出热迹上界及 WM3 所需的粗场估计，方可合用。分别在 $n_0$ 和 n 作两次射击不足以识别裸耦合。原稿长时间后的迹界不能直接控制这里的 $B_j$。WM 排除的是这一小盒窗口中的近一纯度证书，并不排除其他尺度的起点、无限体积质量隙或不同的证明方案。

[wind.py](wind.py) 检查有限格四元数几何、反射时间偏移、两种三重轨道、带任意尾部的纯度式以及随机标签投影。运行命令为 `python3 -I -B wind.py`。没有对 Wilson 生产轨道作抽样或验证 RG 假设。
