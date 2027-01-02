# CN · 低能计数、有限体积隙收敛和两种限序

**PROVED-DRAFT，以下均以一次严格通过为条件。** 固定截止，同一各向同性四维 SU(2) Wilson 作用，正周期完整 Gauss 迹，保留所有电通量和重数。设整数 $j\ge4$，$\eta>0$，
$$
 A_j=2\log Z(j,(2j)^3)-\log Z((2j)^4)\le b e^{-\eta},\qquad b=23/1000.
$$
调用 [DL3](../etd56-wilson-dilation-20270102/DILATION.md) 与 [RF1](../etd56-wilson-dilation-20270102/RECTANGLE.md)。空间长方盒 L 满足 $\min L_i\ge2j$。记 $V=\prod L_i$，$w=\min L_i/j$，$W=\max L_i/j$，$v=V/j^3$。令 $\epsilon_i=jE_i(L)$，其中 $E_i=-\log(\lambda_i/\lambda_0)$，只数正传递根，包含一份真空。记
$$
 N_L(y)=\#\{i:\epsilon_i\le y\},\quad
 g_L=\epsilon_1,\quad R_L(k)=\sum_i e^{-k\epsilon_i}.
$$
若无激发取隙为无穷。下列常数可依赖 $\eta$ 和给定的有限能窗，**不依赖格距、裸参数、j 或长宽比**。

* 任意固定 $Y>0$，截断隙 $\min(Y,g_L)$ 在 $w\to\infty$ 有共同极限，误差为 $O((\log w/w)^2)$。
* 任意整数 $q\ge0$ 与 $0\le y<(q+1)\eta$，有 $N_L(y)=O((1+v)^q)$。在 $2\eta$ 以下，每单位体积激发计数 $(N_L(y)-1)/v$ 在极限分布的连续点收敛。
* 若物理起点有一致严格余量，先加细后扩盒与先取周期大盒谱隙再取加细下极限给出相同的 $m_*$。未证明该值为连续 Hamiltonian 的谱隙。

[OpenAI，O(3) 单粒子稿 §6 的计数论证](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/An-Isolated-Particle-Pole-for-the-Two-Dimensional-O3-Spin-Field-October-4-2026/build/sections/06-counting.tex#L39-L208) 在二维用旋转、正多项式和相邻二倍围长。以下在四维冻结短边，以额外一个长时矩消掉三个盒子的真空修正，用多项式区分谱边与谱内部，再用公倍数比较。未借用其可见性、孤立极点或连续极限结论。

## CN1 · 冻结短边后对数热迹的体积因子

记 $F_L(t)=\log R_L(t/j)$，$\pi(t,L)=\log Z(t,L)/(tV)$。对 $r=2^d j$ 和 $s=r,2r,\ldots$ 取 $x_i(s)=\min(L_i,2s)$。将其中尚未到达目标的 m 根边从 $2s$ 都延到 $4s$ 得 z。RF1、DL2 及逐轴单调给
$$
 0\le\pi(s,x(s))-\pi(2s,x(2s))
 \le \frac{h_m(B(s;x(s)))}{2sV_z}
 \le\frac{e^{-\eta s/j}}{8sV_{x(r)}}.
$$
末步用 $h_3(b)<1/4$ 和 $h_3(u)/u$ 非减。s 足够大后三边均固定为 L，故终点是 $\log\lambda_0(L)/V$。求和后
$$
 F_L(r)\le\tfrac14(V/V_{x(r)})e^{-\eta r/j}.
$$
对任意 $t\ge j$ 取 $r\le t<2r$，因此
$$
 F_L(t)\le\tfrac14 W^3 e^{-\eta t/(2j)}. \tag{1}
$$
这里 W 取最长边，其余边可比 t 短。

## CN2 · 切开一条边的热迹误差

沿最长边将 $L=(a+b,c,d)$ 切成 $L_a=(a,c,d)$ 和 $L_b=(b,c,d)$，较短段至少为原边的三分之一。记 $\Delta$ 为母盒量减去两个子盒量之和。令
$t_0=\lceil(10/\eta)\log W\rceil$，$K=\lceil W\rceil$。对充分大的 W 及整数 $t_0\le k\le K$，置 $t=jk$，$M=(t,c,d)$。旋转同一四维配分并消去沿切口方向的共同真空项，
$$
 D(k)=\Delta\log Z(jk,\cdot)=F_M(a+b)-F_M(a)-F_M(b).
$$
由 (1)，$|D(k)|\le \tfrac34 K^3 e^{-\eta W/6}$。原轴上 $D(k)=jk\Delta\log\lambda_0+\Delta\log R(k)$，在 K 再读一次得
$$
 \Delta\log R(k)=D(k)-(k/K)[D(K)-\Delta\log R(K)].
$$
末项用 (1) 得 $|\Delta\log R(K)|\le\tfrac34 W^3 e^{-\eta K/2}$。又三盒 $F(jk)=O(W^{-2})$。故对充分大的 W，
$$
 |R_L(k)-R_{L_a}(k)R_{L_b}(k)|\le e^{-\eta W/8},\qquad
 R_L(t_0),\ R_{L_a}(t_0)R_{L_b}(t_0)\le2. \tag{2}
$$
这是三只真实周期盒的比较。乘积代表辅助张量谱，不假定 Wilson 测度下切口两边独立。

## CN3 · 第一激发的双向比较

比较母谱和子盒张量谱，后者的能量是两子谱的全部两两和。二者各去一份真空，(2) 的差不变。固定 $Y>0$，把两侧首个激发分别截在 Y，较小为 u，较大为 z。若 $u<z$，取 $h=e^{-z}$ 和非负多项式
$$
 Q(x)=x^{t_0} T_l(2x/h-1)^2,\qquad x=e^{-\epsilon},
$$
$T_l$ 为第一类 Chebyshev 多项式。递推得系数绝对和至多 $(4e^Y+3)^{2l}$。取 $l=\lfloor d W\rfloor$，固定 $0<d<1/4$ 使 $2d\log(4e^Y+3)<\eta/10$。则 (2) 覆盖全部次数，加权迹差小于 1。大隙侧所有 $x\le h$，故其和至多 2。小隙侧只留首个激发已得
$$
 \tfrac14\exp[-Yt_0+2l\operatorname{arcosh}(2e^{z-u}-1)]\le3.
$$
在 $[0,Y]$ 上 $\operatorname{arcosh}(2e^s-1)\ge c_Y\sqrt s$，由零点极限及紧性即得。因而
$$
 \left|\min(Y,g_L)-\min(Y,g_{L_a},g_{L_b})\right|
 \le C_{\eta,Y}(\log W/W)^2. \tag{3}
$$
仅此步可用谱边的平方改进。未知激发简并度再大也已由 (2) 的早时矩支付。

## CN4 · 谱内部的正滤波与整数夹逼

固定 $0\le y\le Y$，$x_0=e^{-Y}$。对任给 $B>0$ 构造多项式 $Q_y$，在 $[0,1]$ 取值于 $[0,1]$，次数在 $[t_0,K]$，系数绝对和至多 $e^{\eta W/10}$，使
$$
 Q_y(x)\ge1-W^{-B}\quad(\epsilon\le y),\qquad
 Q_y(x)\le W^{-B}x^{t_0}\quad(\epsilon\ge y+\delta_W),\qquad
 \delta_W=O(\log W/W). \tag{4}
$$
高能端权重不能扔掉。对无穷多根每根一个小常数未必可求和。

取 $h=\lceil C_0\log W\rceil$，令 $J(x)=\Pr\{\mathrm{Bin}(h,x)\ge t_0\}$。选 $C_0$ 够大，使 $hx_0\ge2t_0$ 且 $e^{-hx_0^2/2}\le W^{-B}/2$。Hoeffding 界给 $J(x)\ge1-W^{-B}/2$ 对 $x\ge x_0$ 成立。直接展开得 $J(x)\le2^h x^{t_0}$，系数绝对和至多 $3^h$。

取 $\ell=\lceil C_1\log W\rceil$，r 为不超过 $\alpha W/(4\ell)$ 的最大奇数。取 $\delta_W=16/(rx_0)$，$\theta=e^{-y-\delta_W/2}$。定义
$$
 U_r(z)=\frac{\sin(r\arcsin z)}{rz},\quad U_r(0)=1,\qquad
 G(x)=\frac{\int_{-1}^{x-\theta}U_r(z)^{2\ell}\,dz}
 {\int_{-1}^{1}U_r(z)^{2\ell}\,dz},\qquad Q_y=JG.
$$
r 为奇数，展开正弦得到次数至多 $r-1$ 的多项式。$|z|\le1$ 时 $|U_r(z)|\le\min(1,1/(r|z|))$。分母至少 $1/(4r\ell)$，因为 $|z|\le1/(4r\ell)$ 时 $r|\arcsin z|\le1/(2\ell)$，由正弦的三阶下界得 $U_r^{2\ell}\ge1/2$。当 W 足够大，(4) 两区内 $|x-\theta|\ge2/r$ 且分处两侧，故相应的 $1-G$ 或 G 至多 $8r\ell\,4^{-\ell}$。确定 $C_0$ 后选 $C_1$ 使此数乘 $2^h$ 仍小于 $W^{-B}/2$，得到 (4)。

展开 $U_r$ 的第 i 个奇次项，除以 z 后含 $z^{i-1}(1-z^2)^{(r-i)/2}$，故系数绝对和至多 $4^r$。幂次相乘，积分加常数至多再乘 2，平移 $x-\theta$ 每次幂至多付 2。于是 Q 的系数绝对和至多
$$
 8r\ell\,3^h 4^{2r\ell} 2^{2r\ell+1}.
$$
总次数至多 $h+2r\ell+1$。固定 $0<\alpha<1$ 满足 $\alpha\log 8<\eta/10$ 即足够。

任一侧的 $N(y)\le2e^{Yt_0}$。取 $B>10Y/\eta+2$，(2)、(4) 给
$$
 N_L(y)\le N_{\otimes}(y+\delta_W)+
 2e^{Yt_0}W^{-B}+2W^{-B}+e^{-\eta W/40}.
$$
尾和用另一侧 $R(t_0)\le2$。交换两侧同理。对充分大的 W，总误差小于 1，整数性给
$$
 \boxed{N_L(y)\le N_{\otimes}(y+\delta_W),\qquad
 N_{\otimes}(y)\le N_L(y+\delta_W).} \tag{5}
$$
由排序，能量不超过 Y 的每个副本都可以按秩注入另一谱，能量增加至多 $\delta_W$，真空对真空。这里没有要求所有低能本征向量有局域可见性。

## CN5 · 任意整数长方盒及多激发计数

每步切最长边，分段比例在 $[1/3,2/3]$。沿任一路径，至多三步最长边缩为原来的 $2/3$ 或以下。若每个分裂点 $W\ge U$，则对 $a=1,2$，
$$
 \sum_{\rm path}(\log W/W)^a\le C_a(\log U/U)^a
$$
对大 U 成立。按逆序每三步至少放大 $3/2$，几何级数带一个至多二次的权。若每一代并行切割，树的不同路径深度可以不同，因此下面按**每条激发的祖先路径**付费。

给 $y<Y<(q+1)\eta$。$q=0$ 由 RF1 直接得结论。否则取 U 充分大使 (5) 有效且任一路径的 $\sum\delta_W<(Y-y)/q$。最长边 $\ge Uj$ 就按格点平分，余数分给一侧。子边至少 $2j$。对一份非真空副本，用 (5) 按秩注入两个子谱的张量，至少有一个子激发。每个分裂至多增加 $\delta_W$。若首次总能量超过 Y，则到上一步最多有 q 个非真空副本。连同此次分裂，所有已付代价都能归到这至多 q 条路径上，因为此前激发只会分枝，不会消失。所以不可能超出 Y。真空沿树传递不花费。逐个分裂保持单射。

终端盒最长边 $<Uj$，由 (1) 各有至多 $M=\lceil\exp(Y+U^3/4)\rceil$ 个可选副本。各叶体积至少 $8j^3$，叶数 $n\le v/8$，每个张量至多 q 个激发叶。因此
$$
 N_L(y)\le\sum_{i=0}^q{n\choose i}(M-1)^i=O_{\eta,y,q}((1+v)^q).
$$
常数可能很大。未把这个结论倒过来当作起点输入。

## CN6 · 公倍数比较和单位体积计数

先考虑形状满足 $\max L_i<2\min L_i$ 的盒。令 B 为三条整数边的任一公倍数。从 $B^3$ 出发，沿最长边将尚有 m 个目标块的方向切成 $\lfloor m/2\rfloor$ 与 $\lceil m/2\rceil$ 个块。只要尚有可切的边，最长边就必可切，因任何未完成边至少为 $2\min L_i$。所有叶恰为 L，且分裂点 $W\ge w$。由 (3)，利用最小值对一致误差的非扩张性，
$$
 |\min(Y,g_{B^3})-\min(Y,g_L)|\le C(\log w/w)^2 . \tag{6}
$$
两只近立方盒取六条边的公倍数。由 Cauchy 判据得到共同极限，保持上述误差阶。对任意 L，先将最长边平分至所有边都落在 $[l,2l)$，$l=\min L_i$，每个孩子的边仍至少为 l。再用 (3) 和各叶已得的结论，即得同一界。令 $Y$ 取所有正整数，截断相容，定义扩展实数 $g_\infty=\lim_{w\to\infty}g_L$。

对固定 $Y<2\eta$，在略大的紧能窗内用 (5)。张量谱在该窗内至多一份子激发，减去一份真空后的数目恰为两子数目之和。记 $D_L(y)=(N_L(y)-1)/v$，负 y 处约定 $D_L=0$。归一后母盒计数夹在两子计数按体积加权、横坐标分别移动 $\pm\delta_W$ 的平均之间。下界由在 $y-\delta_W$ 使用反向式得到。沿树迭代，位移上界为每条路径之和，取 w 充分大使总位移落在窗内。对近立方盒，
$$
 D_L(y-d_w)\le D_{B^3}(y)\le D_L(y+d_w),\quad d_w=C\log w/w .
$$
经共同 B 比较两只近立方盒，位移至多两者之和。对任意两只长方盒，先作上一段的平分，在两棵树的所有叶之间两两比较并取体积平均，结论仍成立，常数扩大。由 CN5 的局部有界性与单调性，令 $D(y)$ 为 $\limsup_{w\to\infty}D_L(y)$ 的右连续化。上述比较给出
$\limsup D_L(y)\le\liminf D_L(y+\rho)$ 对任意足够小的 $\rho>0$ 成立，故在 D 的连续点收敛。未声称无原子，未断言每单位体积的谱等于某个场的谱测度。

## CN7 · 在统一起点下交换两种谱隙下极限

取 $n=1/a_N$，$j_N/n\to R_0\in(0,\infty)$，所有充分大的 N 满足同一严格余量 $\eta>0$。记 $e_N^\infty=g_\infty^N/j_N$。对任意固定物理截断 $H>0$，在 (6) 的长方盒版本取 $Y>2H R_0$，再截到 $Hj_N/n$ 并乘 $n/j_N$，得
$$
 \sup_{\min L_i\ge nR}
 |\min(H,nE_1^N(L))-\min(H,n e_N^\infty)|
 \le C_{\eta,H,R_0}\bigg(\frac{\log(R/R_0)}{R/R_0}\bigg)^2
$$
对大 R、足够细的 N 同时成立。立方边取 $\lfloor nR\rfloor$ 时可在此式用 $R/2$。先固定 H 取两个极限，再令 H 增大，截断与下极限相容。因此
$$
 \boxed{\lim_{R\to\infty}\liminf_N n E_1^N(\lfloor nR\rfloor)
 =\liminf_N n e_N^\infty=m_*.}
$$
同理有上极限版本。即使在任意联合扩盒路径，截断后的两量之差也趋零。没有假定 N 方向的上、下极限相等。这里 $e_N^\infty$ 是有限周期截面的全谱隙之极限。某个带电态或一簇稀薄慢态可能不出现在局域场的反射空间里，故未用等号把它识别成真空表示的首激发。

## CN8 · 能窗换成物理单位

若起点只满足 $j_N/n\to R_0$，先用 DL3 取充分大的固定 $T_0>2R_0$ 使 $30e^{-\eta T_0/R_0}<b$，从而标准取整的 $A^+(T_0)<b$。再由 [LS4](LIMITS.md)，任给 $0<c<m_*$ 可另选固定物理边 T，使 $A^+(T)<b e^{-cT}$。用 $j'_N=\lfloor nT\rfloor$、$\eta'=cT$ 重做 CN5。对固定 $0\le E<(q+1)m_*$ 可取 $E<(q+1)c$，故
$$
 \#\{i:n E_i^N(L)\le E\}
 \le C_{E,q,T}(1+V/(nT)^3)^q,\qquad \min L_i\ge2j'_N.
$$
充分细的 N 共用常数。特别在严格低于 $2m_*$ 的能窗中得到空间物理体积的一次上界。不对临界点取等号。[count.py](count.py) 是有限算例核查，未输入目标 Wilson 热迹。
