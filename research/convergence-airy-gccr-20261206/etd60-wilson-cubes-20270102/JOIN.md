# JT · 同一条物理轨道上的两项结论和反向检查

**PROVED-DRAFT / CONDITIONAL。** 用 [SC](SCORE.md) 的 $m=3L^3$、周期 h、单键差 $g(t)$。记 $s<h$，$L\ge s$，$C_s$ 为 [CU1](CUBE.md) 在同一裸耦合的两立方盒差，$r=\min(1/2,1-s/h)$，$U=(L/s)^3 C_s$。本节 U 是数，非观测变量。

## JT1 · 只需一个标量输入的三个界

由 SC4 与 [NS1](NOISE.md)，令 $\Delta=F(h-1)-F(h)$，有
$$
 \Delta\le U/(h-s),\qquad
 2I(U_\beta;W)=m\int_0^\beta g(t)dt\le2U/r,\qquad
 I(x,y;W)\le U/r+2U/(h-s).
$$
最后一步用 $U_\beta$ 给定定向端片 $x,y$ 后与 W 独立。每根信号 $|Y_e|\le2$，两个条件均值之差的模至多四倍相应条件律的总变差，故 Pinsker 给
$$
 \sup_{0\le t\le\beta}g(t)\le8[U/r+2U/(h-s)] .
$$
这在 C 很小时也覆盖接近零的端点。一般有界 C 时应取它和 SC1、SC3、HB2 的较小者。

对 $h=j/2,\ L=2j$，以 $j/s\ge2+\epsilon$ 在紧区间中变化，若 $C_s$ 一致有界，则 $m\int_Ig=O(1)$ 对任意子区间 I 同时成立。对固定的 $0<c<1$，在 $[c\beta,\beta]$ 的平均为 $O(1/(m\beta))$。更精细地，在此区间上 $\beta g(t)$ 超过 $z/m$ 的相对长度至多 $2U/[r(1-c)z]$。这一层为纯解析结论，没有抽样。若 $2U/r\le0.13$，才可按此积分上界直接触发 [RC](../etd59-wilson-thermal-20270102/RECORD.md) 的 0.99 检验。只求起点时 $A(h)\le 2F(h)\le 2U$ 更宽松。

## JT2 · 不依赖 RG 的真实强耦合检验

[SG1–4](../etd59-wilson-thermal-20270102/STRONG.md) 的森林仅在观测面周围的局部提升盒中使用。回读 [表 III](https://hexagonmath.org/pdf/2610.00341v4#page=58) 和 [Ospina Lemma 4.5](https://rstation.ai/problems/yang_mills/papers/4) 后，直接对改变一条轴时的实际截面检验。$s\ge12$ 为四的倍数，另三边每条为 s 或 $2s$。局部盒每边 $2\lfloor(s-2)/2\rfloor+2=s$ 个点，故无点重合。只取坐标盒内的直线键与面，不把两边回绕键纳入森林。最小截面也具备完整内层更新，其余只用真实边缘和边界弦距的粗界 2。SG4 与 SG1 的积分原样给
$$
 A_k\le36 b\,(2^k s^3)\alpha^{\lfloor(s-2)/4\rfloor},\qquad
 C_s\le1152 b\,s^3\alpha^{\lfloor(s-2)/4\rfloor},
 \quad 0\le\beta\le b=0.352,\quad\alpha=0.999 .
$$
系数由四个权 $2^{3-k}$ 逐一乘体积，故为 $36\cdot32$。从 JT1 得此区间内，固定上述物理比例，整个信噪比轴的单键预测差一致指数小。$\beta=0$ 直接按 Haar 处理。这里约束真实未粗化配分之差。任意额外阻塞的单位场标量差还需其归一规则，例如 [HT6](../etd59-wilson-thermal-20270102/HEAT.md)。不能外推到 $\beta=2.299188$。

## JT3 · 弱耦合下必须保留的中段

取 $n=4m,\ b_h=\beta/(1+\sqrt{c_0\log h/n})$，$0<c_0<4$，$a_h=o(\beta/\sqrt m)$，假定 $\beta=O(\log m)$、$m\asymp h^3$、$\Delta=O(1/h)$。对左侧用 RC4 控制 $[0,a_h]$，用 [HB](BAND.md) 控制 $[b_h,\beta]$。故
$$
 A(h)-o(1)\le m\int_{a_h}^{b_h}g(t)dt\le 2U/r.
$$
若用双边协方差平方公式，删去两侧上下边带的并集同样成立，只需支付两倍单侧代价。特别在 [WM3–4](../etd59-wilson-thermal-20270102/WIND.md) 小盒与本节条件同时成立的**同一条**轨道上，$h=j/2$ 时左边至少 $-\log\Phi(e^{-n_{\rm box}\Gamma/4})-o(1)$，其中 $n_{\rm box}$ 是 WM 的粗空间边。它在相应弱耦合小盒窗口接近 $\log4$。因此中段总价即使已一致有界，也可能必须为正。在不同盒上分别调出的参数、不同末层长度单位或不同投影不能联用。尤其不能只凭 CH 在参考立方盒上的一次射击，就认定更大空间上的 WM 估计已成立。

[join.py](join.py) 检验方向权、时间余量和无量纲各项。
