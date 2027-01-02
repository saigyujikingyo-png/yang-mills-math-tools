# SC · 完整切片同步观测下的逐点界

**PROVED-DRAFT。** 保持 [ON1](../etd59-wilson-thermal-20270102/ONE.md) 的观测律。空间边 L，$m=3L^3$，偶时间 $h\ge4$，$\beta>0$。左端同一强度 t 用于全部空间键，$U_t=\sqrt t Y+G$，右端 W 恒用满强度 $\beta$。设
$$
 g(t)=E\|E[Y_e|U_t,W]-E[Y_e|U_t]\|^2,\qquad J(t)=I(U_t;W).
$$
任一固定正向键 e 由空间对称性有 $2J'(t)=m g(t)$。写 $P=T/\lambda_0,\ F(v)=\log\operatorname{Tr}P^v$，正实幂用谱定义。令 $H_r=F((1-r)h)-(1-r)F(h)$，$0<r\le1/2$。则
$$
 \boxed{t g(t)\le\sqrt{8/m}\,D_r,\qquad
 D_r=\frac1r\min\{\sqrt{e^{H_r}-1},H_r+2\},\quad0<t\le\beta.} \tag{SC1}
$$
控制早时热迹即可排除任一固定正强度发生单键量级为常数的尖峰。这仅给 $m^{-1/2}$，不能再乘 m 在整个区间积分来代替 ON1。

## SC1 · 高斯噪声的二次项

用 $O=Y+G/\sqrt t$ 代替 $U_t$，二者生成相同信息。记 $\ell_t$ 为 O 与 W 的联合密度相对两边缘乘积的对数。对加噪核在固定 O 处求导，对数中三项的密度对数导数各自平均为零。由 [向量 I–MMSE](https://arxiv.org/abs/cs/0412108v1)，
$$
 tm\,g(t)=E[(4m-\|G\|^2)\ell_t].
$$
允许 t 越过 $\beta$ 求导，但谱界只在 $t\le\beta$ 使用。信号有界，有限格上正 t 的紧邻域内求导可用高斯尾控制。参照 [热流上互信息导数](https://arxiv.org/abs/1801.06968)，无需互信息为凸。乘子方差 $8m$，均值零，独立于原场、标架和 W。可从 $\ell_t$ 减去这些量的任意平方可积函数。

## SC2 · 周期热迹控制二阶信息密度

沿用 [NS1](NOISE.md) 的 H、K。满强度联合密度是归一核 $K/\sqrt{Z_h}$ 的逐点平方。该核正本征值为 $\sqrt{q_i}$，$q_i=e^{-hE_i-F(h)}$，$e^{-E_i}$ 为 P 的正本征值。以高斯为底，记实正交归一特征函数为 $\phi_i$，边缘密度 $w=\sum q_i\phi_i^2$。在概率测度 $\nu=w\,d\gamma$ 上令 $a_i=\sqrt{q_i}\phi_i/\sqrt w$，则 $\sum a_i^2=1$ 几乎处处。考察
$$
 (Bz)(u,v)=\sum_i z_i a_i(u)a_i(v).
$$
在指标测度 $\{q_i^2\}$ 到 $\nu\otimes\nu$ 间，其二范数由正交性等距，无穷范数由 Cauchy 不增。用 Riesz–Thorin 插值，先截有限指标，再以二范数收敛与 Fatou 传极限。对 $p=2+2r$ 及 $z_i=q_i^{-1/2}$ 得
$$
 E e^{r\ell_\beta}=\|Bz\|_p^p\le\sum_i q_i^{1-r}=e^{H_r}.
$$
这里只借用 [Rényi 数据处理中的范数插值](https://arxiv.org/abs/1306.5920)，上式直接在经典联合密度证明。较小 t 可由满强度输出加独立噪声得到。对联合与乘积边缘同时处理，用条件 Jensen 得 $E e^{r\ell_t}\le e^{H_r}$。另有 $E e^{-r\ell_t}\le1$。两式相加给 $r^2 E\ell_t^2\le e^{H_r}-1$。对正负尾分别积分 $\min(1,e^{H_r-z})$ 和 $e^{-z}$，亦得 $r^2E\ell_t^2\le H_r^2+2H_r+4$。代回乘子式即得 (SC1)。

## SC3 · 满强度点的额外一格增益

按 NS1，给定 $(u,v)$，左侧一个真实定向端片 x 的密度为 $Q(x|u,v)=D_0(x,u)H(x,v)/K(u,v)$。取 $c_0=D_0^* f$，参照密度 $Q_0(x|u)=D_0(x,u)f_x/c_0(u)$，比值 $b=Q/Q_0$。逐项消去，
$$
 E_{u,v}\int Q_0 b^2=\|c_0\|_2^2/Z_h\le e^\Delta,\qquad
 \Delta=F(h-1)-F(h).
$$
这里 $\|f\|_2^2=Z_{h-1}$，$\|D_0\|_{\rm op}=1$。由 $b(\log b)^2\le(b-1)^2$，真实联合律下 $E\log^2 b\le e^\Delta-1$。令 $a(u)=c_0(u)^2/(Z_h w(u))\ge1$，由三角不等式得此下界，且 $E a\le e^\Delta$。同样 $E\log^2 a\le e^\Delta-1$。现在
$$
 \ell_\beta=\log a(u)-2\log b(x,u,v)+
 \log\frac{H(x,v)^2}{f_x^2 w(v)} .
$$
最后一项只含原端片 x 和远端 v，可在乘子式中去掉。于是
$$
 \boxed{\beta\,g(\beta)\le3\sqrt{8(e^\Delta-1)/m}.} \tag{SC3}
$$
特别地，$F(h/2)=O(1)$ 时，凸性给 $\Delta\le2[F(h/2)-F(h)]/h$，满强度点成为 $O(1/\sqrt{mh})$。固定长宽比上即 $O(h^{-2})$，此处约束的是 $\beta g(\beta)$。

## SC4 · 缩小对立方盒的时间余量要求

若 $s<h$ 为正整数，$L\ge s$，同一裸参数下已证 $C_s=16\log Z(s^4)-\log Z((2s)^4)\le H_*$，取 $r=\min(1-s/h,1/2)$。由 [HT4](../etd59-wilson-thermal-20270102/HEAT.md) 的 $K_s\le C_s$、逐轴压力单调及 $F(s)=sL^3[\pi(s,L^3)-\pi(\infty,L^3)]$，
$$
 H_r\le F(s)\le (L/s)^3 H_*,\qquad
 m\int_0^\beta g(t)\,dt=2J(\beta)\le 2H_r/r .
$$
末式由 SC2 和 Jensen 得到。在 $s<h<2s$，$H_r=sL^3[\pi(s,L^3)-\pi(h,L^3)]$。固定 $h/s>1$ 和 $L/s$ 有界时常数对加细一致，$h/s$ 趋于 1 时不可隐去损失。若 $h=j/2,\ L=2j$，相比 ON4 要求 $j\ge4s$，现可取 $j\ge(2+\epsilon)s$。满强度也能用 $\Delta\le F(s)/(h-s)$。这只处理尺度余量和尖峰，不能保证总常数足够小。

[score.py](score.py) 检验有限正核的非整数幂、同一噪声的乘子、两种边缘及满强度消项。
