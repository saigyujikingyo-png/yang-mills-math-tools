# SL · 用时间层先积分局部噪声

**PROVED-DRAFT。** [NR](NEAR.md) 使全谱平方判据在一段强度上失效。这里先在两条时间边界内取条件均值，再取其协方差最大本征值。上界没有截断秩或体积倍数。时间余量与 [EX2](../etd61-wilson-response-20270102/EXTEND.md) 不同。弱耦合下仍须控制所得算子范数。

## SL1 · 两端参照律

沿用 [NS1](../etd60-wilson-cubes-20270102/NOISE.md)。$P=T/\lambda_0=DD^*$，$P_0=D_0D_0^*$ 是同样归一的未投影时间步，$Z_s=\operatorname{Tr}P^s$。空间概率 Haar，记录概率高斯底。$h$ 为偶数，选整数 $1\le d<h/2$，$\ell=h-2d-1$，$H=P^{(\ell-1)/2}D$。从两端片 $X=(x,y)$ 各向外走 d 步，读出 $V=(a,b)$。内部未归一测度为
$$
 dJ=P^d(a,x)P_0(x,y)P^d(y,b)\,da\,dx\,dy\,db.
$$
这保留跨步共同标架。带满强度远端 W 的联合律是
$$
 d\mathbb P=Z_h^{-1} H(a,w)H(b,w)\,dJ\,d\gamma(w),
$$
因为 $HH^*=P^\ell,\ P^d P_0 P^d=P^{2d+1}$。再加同一个独立左源核 $z=tY+\sqrt tG,\ Y=x+y$，任意 $t>0$。

令 $P e_i=\lambda_i e_i$ 枚举正谱，$\psi_i=D^*e_i/\sqrt{\lambda_i}$。取 $u,v>0,\ u+v=\ell$ 使 $Z_u,Z_v$ 有限。置
$$
 f(a)^2=P^u(a,a)=\sum_i\lambda_i^u e_i(a)^2,\quad B(w)=\sum_i\lambda_i^v\psi_i(w)^2 .
$$
参照 [Mercer 核谱表示](https://warwick.ac.uk/fac/sci/maths/research/grants/equip/grouplunch/ma4k0_notes_r21_ch11--13.pdf#page=2)。这里只需在两个正交系中对 $H(a,w)=\sum_i\lambda_i^{\ell/2}e_i(a)\psi_i(w)$ 用加权 Cauchy，收敛由对角和保证，所取版本等于二范数核。故 $0<H(a,w)H(b,w)\le f(a)f(b) B(w)$ 几乎处处。置
$$
 N=\langle f,P^{2d+1}f\rangle,\quad
 dQ=N^{-1} f(a)f(b)\,dJ,\qquad d\nu=B(w)d\gamma(w)/Z_v .
$$
Q 下加相同左源。由 $\|P\|_{\rm op}=1$，
$$
 r(V,w)=\frac{d\mathbb P}{d(Q\otimes\nu)}\le
 \mathcal B:=N Z_v/Z_h\le Z_u Z_v/Z_h. \tag{SL1}
$$
改变了两端参照律，未假设 $W|V$ 对原边缘的似然比有界。末式可按对数凸性取 $u=v=\ell/2$，或用相邻整数。

## SL2 · 方向界

记
$$
 F_z(V)=E_Q[Y|z,V]=E_{\mathbb P}[Y|z,V,W],\qquad
 \Gamma_z=\operatorname{Cov}_Q(F_z(V)|z).
$$
等式因 r 只看 V,w。给定 z,V 后，两侧 d 步的弧对 x,y 规范变换分别不变。计算 $F_z$ 时星旋转及内部物理波动均须按真实内层后验积分。无需 W。Q 下 z 的边缘不同于普通周期场。

参考[最大泄露的包络](https://arxiv.org/abs/1807.07878)及[条件期望算子](https://mast.queensu.ca/~communications/Papers/max-cor-mi-priv-cwit15.pdf#page=2)。写 $d_W=E_{\mathbb P}[Y|z,W]-E_{\mathbb P}[Y|z]$。对任意 z 可测正半定矩阵 $A_z$，
$$
 \boxed{ E_{\mathbb P}d_W^\top A_z d_W
 \le \mathcal B E_Q\|A_z^{1/2}\Gamma_z A_z^{1/2}\|_{\rm op}.} \tag{SL2}
$$
固定 z，令 $p_w=E_Q[r(V,w)|z]$，$L=A_z^{1/2}(F_z-E_Q[F_z|z])$。用 $E_Q[F_z|z]$ 代替真实最优中心只增加平方误差。相对于 $Q_z\otimes\nu$ 的联合读数密度为 $p_w$，故费用至多
$$
 \int \frac{\|E_Q[L r(V,w)|z]\|^2}{p_w}\,dQ_z\,d\nu(w).
$$
沿分子向量的单位方向用 Cauchy，分子至多 $\|\operatorname{Cov}_Q(L|z)\|_{\rm op}\, E_Q[r^2|z]$。末因子至多 $\mathcal B p_w$，分母消去，零密度项取零。取 $r-p_w$ 代替 r 还可将外面的常数改为期望内的 $\mathcal B-d\mathbb P_z/dQ_z$。这里没有逐坐标求和。

若同一裸参数 $C_s=O(1)$，$s\le\min(u,v)$，$L_{\rm space}/s$ 有界，[SC4](../etd60-wilson-cubes-20270102/SCORE.md) 给 $\mathcal B=O(1)$。令 $A_z=I$，得到新判据
$$
 \sup_{c\beta\le t\le\beta}t E_Q\|\Gamma_z\|_{\rm op}=O(1)
 \quad\Longrightarrow\quad \sup_{c\beta\le t\le\beta}\beta m g(t)=O(1).
$$
取 $A_z=(tC-KI)_+$ 还可给 [FR6](FAR.md) 类加权代价的另一版本，其中 C 仍按原律计算。

## SL3 · 新量的积分控制

在同一 Q 下可独立验算其**迹积分**。令 $k(x)^2=P^{2d}(x,x)$，$N_X=\langle k,P_0 k\rangle\le Z_{2d}$。以
$$
 dR_X=k(x)P_0(x,y)k(y)\,dx\,dy/N_X,\quad
 dR_V=f(a)^2f(b)^2\,da\,db/Z_u^2
$$
作为独立参照。由于 $\int P^d(a,x)^2 da=k(x)^2$，
$$
 \int\left(\frac{dQ_{X,V}}{d(R_XR_V)}\right)^2d(R_XR_V)
 =N_X^2 Z_u^2/N^2 .
$$
由 KL 的链式分解及 Jensen，$I_Q(X;V)\le 2\log(N_X Z_u/N)$。SL1 给 $N\ge Z_h/Z_v$。用[向量 I–MMSE](https://arxiv.org/abs/cs/0412108) 及 $V-X-z$，
$$
 \boxed{\int_0^\infty E_Q\operatorname{Tr}\Gamma_z\,dt
 = 2 I_Q(Y;V)\le 4\log\frac{Z_{2d} Z_u Z_v}{Z_h}.} \tag{SL3}
$$
无限端点可用嵌套布朗观测，$z/t\to Y$，全路径给定 Y 后与 V 独立，递增信息取极限。也可只积至有限端点。$s\le\min(2d,u,v)$ 即可用早时热迹，例如 $4\mid s,\ h\ge3s+2,\ 2d=s$。由此在相应余量下，单侧迹已具有整个区间的平均阶。尚不能把平均当作上确界。

## SL4 · 边界内再消去局部热浴

取 Q 下任意给定 z,V 保持内层后验的转移核 $K_{z,V}$。可用真实条件更新、可独立更新的星族或交替扫描。对任意 n，
$$
 \Gamma_z\preceq\operatorname{Cov}_Q(K_{z,V}^nY|z).
$$
因为再给出 V 后均值就是 $F_z(V)$。同一个不变核迭代时上界随 n 按半正定序不增，由条件 Jensen 和不变性。任意交替调度可将**新核乘在左边**，不保证乘在右边也单调。这里用的是转移后的**条件期望函数**，直接抽一个新场的协方差并不会减小。与 [GS](GAUGE.md) 合用时，这允许在扫过一种颜色后继续处理另一种颜色。全时间层并不等于只对规范群平均。

[slab.py](slab.py) 核对热迹因子、定向矩阵、从真实中心改成参照中心的方向、二阶矩和条件均值投影。
