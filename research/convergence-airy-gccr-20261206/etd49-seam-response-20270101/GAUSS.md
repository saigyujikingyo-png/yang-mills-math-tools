# GC · 原作用线性插值存在端点集中，仍能精确支付交换费用

**PROVED-DRAFT，自由场对照。** [CR1–2](../etd48-fixed-buffer-20270101/CROSS.md) 的双接缝插值在可解场上出现一个障碍。即使有严格正的物理质量，接缝间距固定、交换费用收敛，原参数上的协方差仍可**不一致可积**。这里求出全部集中质量、对角线代价和对所有空间模通用的变换。只对自由高斯场证明，未将自由场端点结论转给非阿贝尔 Wilson 作用。

## GC1 · 四个端点足以计算完整响应

采用 [GF1](../etd48-fixed-buffer-20270101/FREE.md) 的三维空间周期盒，格距 $a$，时间圆有 $2b$ 步，$ba=d>0$ 固定，$b\ge2$。质量 $m>0$；也允许 $m=0$ 且每片删空间常模。每个实空间模频率
$$
 \omega=\sqrt{|p|^2+m^2},\qquad \gamma=2\operatorname{arsinh}
 \left(\tfrac12\sqrt{a^2m^2+4\sum_i\sin^2(ap_i/2)}\right).
$$
完整动量和计实维数。把自由场的两副本在时间对径的两条边按 CR1 线性插值**对数权**，各跨边的直配系数 $1-s$、错配系数 $s$，另一边用 t。正交和分量不变，差分量的精度矩阵对角 $2\cosh\gamma$，普通邻项 $-1$，两条缝的邻项 $-(1-2s),-(1-2t)$。自耦对角项不受重配影响。

切断两缝，在两个各含 b 个点的区段内积掉非端点，将第二段倒序。每段的端点精度是
$$
 Q=\begin{pmatrix}1+c&-q\\-q&1+c\end{pmatrix},
 \qquad 1+c=\frac{\sinh b\gamma}{\sinh((b-1)\gamma)},\qquad
 q=\frac{\sinh\gamma}{\sinh((b-1)\gamma)} .
$$
由开链 j 阶行列式递推 $D_j=2\cosh(\gamma)D_{j-1}-D_{j-2}=\sinh((j+1)\gamma)/\sinh\gamma$，内段 Schur 补对角为 $D_{b-1}/D_{b-2}$、非对角为 $-1/D_{b-2}$。此式含 $b=2$。两段之间的非对角块为 $-\mathrm{diag}(1-2s,1-2t)$。再作段间和差，得到
$$
 \log Z_p(s,t)=\text{常数}-\tfrac12\sum_{(u,v)=(s,t),(1-s,1-t)}
 \log\big((c+2u)(c+2v)-q^2\big).
$$
其中两项总按重数相加，$c>q>0$。故
$$
 \boxed{C_p(s,t)=G_p(s,t)+G_p(1-s,1-t),\quad
 G_p(u,v)=\frac{2q^2}{[(c+2u)(c+2v)-q^2]^2}.}
$$
这是两缝作用差的协方差，所有项为正。单个角项在正方形上的质量为
$$
 \int_{[l,h]^2}G_p=-\tfrac12\log\left[
 1-\left(\frac{2q(h-l)}{(c+2l)(c+2h)-q^2}\right)^2\right].
$$
取 $l=0,h=1$，由 $c(c+2)-q^2=2q\cosh b\gamma$，两角和的一半正好给 $D_{p,a}=-\log\tanh(b\gamma)$。总响应 $C_a=\sum_p C_p$，总费用 $D_a=\sum_p D_{p,a}$，与 GF1 的对径值完全相合。

## GC2 · 固定物理间距下，两角各收齐一份费用

记
$$
 r=\omega\coth(d\omega),\qquad h=\omega/\sinh(d\omega),\qquad
 r_a=c/a,\quad h_a=q/a .
$$
对每个固定模 $r_a\to r$，$h_a\to h$。在 $(0,0)$ 角令 $(s,t)=a(x,y)/2$，则
$$
 G_p(s,t)\,ds\,dt=
 \frac{h_a^2}{2[(r_a+x)(r_a+y)-h_a^2]^2}\,dx\,dy .
$$
极限在整个正象限的积分为 $-\tfrac12\log(1-h^2/r^2)=-\log\tanh(d\omega)$。另一角的局部坐标用 $1-s,1-t$。例如取 $[0,aL/2]^2$，固定模的极限质量为
$$
 -\tfrac12\log\left[1-\left(\frac{hL}{\omega^2+rL}\right)^2\right]\quad(L>0).
$$
故真正的参数宽度是格距阶，峰高为格距负二次阶，质量不消失。

**对所有格模的控制。** 因频率有正下端 $\omega_*>0$，且第一布里渊区上 $c_0a\omega\le\gamma\le a\omega$，$\gamma$ 有统一上界（正弦下弦与有界区间上的反双曲正弦比较）。由
$$
 c=\cosh\gamma-1+\sinh\gamma\coth((b-1)\gamma),\quad
 q/c=\cosh(\gamma/2)/\cosh((b-1/2)\gamma)
$$
得 $r_a\ge c_0\omega$，$h_a\le C\omega e^{-c_0 d\omega/2}$，$h_a/r_a\le\operatorname{sech}(c_0 d\omega_*/2)=:\rho_*<1$。将正象限外及超出动量区的项补零，在上式的二维密度以
$$
 C'\omega^2 e^{-c_0 d\omega}(c_0\omega_*+x)^{-2}(c_0\omega_*+y)^{-2}
$$
控制，可积可和。支配收敛给出缩放后每个角项连同全动量和的 $L^1$ 收敛。原坐标下在闭方形上有弱测度收敛
$$
 \boxed{ C_a\,ds\,dt\ \Longrightarrow\ D_\infty(\delta_{(0,0)}+\delta_{(1,1)}),\qquad
 D_\infty=\sum_p-\log\tanh(d\omega)\in(0,\infty). }
$$
原坐标内点处响应逐点趋零。固定 L 的角方形面积趋于零，质量却有正下端。由此严格区分总费用有界、原参数一致可积、换坐标后的一致可积。

## GC3 · 一个可直接用的共用节点表与格距一致求积界

任选固定逆长 $\kappa>0$。将每个参数分成左右两半，用同一张表
$$
 s_0(x)=\frac{a\kappa x}{2(1-x+a\kappa x)},\quad
 s_1(x)=1-s_0(x),\quad
 j(x)=|s'_i(x)|=\frac{a\kappa}{2(1-x+a\kappa x)^2},\qquad 0\le x\le1.
$$
二重求积用 $j(x)j(y)$，不可遗漏。记 $w(x)=1-x+a\kappa x$，
$P_i(x)=(r_a+2s_i(x)/a)w(x)$ 是仿射函数。四块的 $G_p$ 经变量代换变为
$$
 g_{ij}=\frac{\kappa^2 h_a^2}
 {2[P_i(x)P_j(y)-h_a^2 w(x)w(y)]^2}
 \le U_{p,a}:=\frac{\kappa^2h_a^2}{2(1-\rho_*^2)^2\min(r_a,\kappa)^4}.
$$
因为 $P_1\ge P_0\ge\min(r_a,\kappa)$ 且 $P_i\ge r_aw$。故 $\sup_a\sum_p U_{p,a}<\infty$。每个 g 在每一坐标上固定另一坐标后单调，方向可随另一坐标改变。正分母为双仿射函数，每个网格片的最大最小均可从四个角读取。$D_a=\sum_{p,i,j}\int g_{ij}$，其中外面的二分之一已与镜像角相消。每轴 N 等分的乘积中点误差至多 $8\sum_p U_{p,a}/N$，因为沿一轴的振幅之和至多 $U_{p,a}$，两次一维估计相加。这个界不依赖格距。若直接给一般 CR 的 $C_a$ 变换，仍需保留二分之一与四块之和；非高斯情形不能擅用双仿射包络。

## GC4 · 对角协方差积分会报警，角长却仍然有限

按 GC2 缩放两端，令 $r,h$ 仍按模取值。由上述分母界控制对角 $x=y$ 的尾部，得到
$$
 \lim_{a\to0}a\int_0^1 C_a(s,s)\,ds
 =\sum_p 2h^2\int_0^\infty\frac{dx}{[(r+x)^2-h^2]^2}
 =\sum_p\left(\frac r{\omega^2}-\frac{\operatorname{artanh}(h/r)}h\right)>0.
$$
但 CR2 角长满足
$$
 \lim_{a\to0}\int_0^1\sqrt{C_a(s,s)}\,ds
 =\sqrt2\int_0^\infty\left(\sum_p\frac{h^2}{[(r+x)^2-h^2]^2}\right)^{1/2}dx<\infty .
$$
证明只须先在左半区放大，镜像项在此区不超过主项，逐点消失；右半区由对称性给出。单模角长为 $\sqrt2\operatorname{artanh}(\operatorname{sech}(d\omega))$，可超过 $\pi/2$，例如 $d\omega=1/2$。故原网格的对角协方差积分发散并不能推出对径费用发散，角长充分条件失败也不能反证费用失控。

## 复算

[gauss.py](gauss.py) 直接对 $2b$ 阶精度矩阵有理求逆，按 Wick 公式核对 240 个有限响应。另取 $m=d=\kappa=1$ 的空间常模，$a=1/n$。后者为浮点诊断，四块各自每轴 16 点，原网格在整个方形每轴 32 点，二者各用 1024 个二维节点。角份额按两个边长 $a/2$ 的同向角方形计算。

|n|精确式 D|原网格|四块变换|两角份额|
|---:|---:|---:|---:|---:|
|16|0.27243120|0.23879321|0.26960685|0.27504073|
|256|0.27234182|0.02074908|0.27140306|0.26745546|
|4096|0.27234147|0.00012835|0.27226145|0.26699933|

**来源与限度。** 两副本和差分解对照 [Casini–Huerta，式 (15)–(17)](https://arxiv.org/pdf/0905.2562#page=5)，开区段行列式对照 [Dowker，§3](https://arxiv.org/pdf/1111.5565#page=4)。以上推导独立计算双接缝插值的局部参数形状。去掉质量与同时保留空间零模会失去正频率下端，不能套用此结论。自由 Maxwell 的非零横向振子可以按 GF1 逐极化用同样的二次插值；这里没有处理纵向、紧致规范积分和相互作用的交换核。
