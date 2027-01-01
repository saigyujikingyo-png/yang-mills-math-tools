# GF · 自由场逐层消元、薄层代价与长盒判别

**PROVED-DRAFT，自由对照。** 固定物理时间周长 $2\tau$，空间周期 $(T,L_2,L_3)$、体积 $\mathcal V$，格距 $a=1/n$。时间格数 $N=2\tau/a$ 为偶数，空间格数均为整数。交换两份独立场的时间 0 片，保留 $\pm k$ 的完整片，$d=ka\in(0,\tau]$。$2k=N$ 时只保留同一对径片一次。其余变量按真实高斯律积分。用 $A$ 表示交换亲和，$W$ 表示平均 Metropolis 接受率，$F=-\log A$。全篇自然对数。

## GF1 · 原律的精确消元

实自由标量用标准最近邻差分。正质量 $m$ 保留全部模，质量为零时在每一时片删空间常模。后者改变原模型，特意不把发散的零模并入结果。非紧自由 Maxwell 的横向对照取非零空间动量的两份实极化，每个对数亲和成本乘 2。具体在库仑规范中，非零空间傅里叶模的梯度为向量 $(e^{iap_i}-1)_i/a$；时间导数保持与梯度正交，时间势的梯度只进纵向平方，积分后相消。空间旋度平方在垂直补上即梯度模方乘恒等。只讨论这些物理振子，未含零模、拓扑束、紧致非线性或非阿贝尔自相互作用。

令 $p_i=2\pi j_i/L_i$，$L_1=T$，每轴取半开第一布里渊区。完整动量和已计实维数，共轭一对对应两个实坐标。每模的时间精度矩阵在略去统一正因子后是循环三对角，主对角 $2\cosh\gamma$，邻项 $-1$，其中
$$
 \gamma=a\omega_a=2\operatorname{arsinh}\frac{\sqrt{(am)^2+4\sum_i\sin^2(ap_i/2)}}2 .
$$
令 $r=e^{-\gamma}$。周期逆矩阵首列为 $(r^j+r^{N-j})/[(r^{-1}-r)(1-r^N)]$，代入差分和零点源可验。条件于两端的中点精度来自 $2k-1$ 阶开三对角，首 h 阶行列式为 $\sinh((h+1)\gamma)/\sinh\gamma$，由两步递推。中点逆对角为两侧余子式之积除以全行列式。于是
$$
 \operatorname{Var}(V)=\frac{\coth(N\gamma/2)}{2\sinh\gamma},\qquad
 \operatorname{Var}(V|B)=\frac{\tanh(k\gamma)}{2\sinh\gamma}.
$$
把中点标准化，对端点白化再旋转，仅留一个与中点相关系数为 $\rho\ge0$ 的方向，$1-\rho^2=\operatorname{Var}(V|B)/\operatorname{Var}(V)$。两副本改用正交和、差，交换只反转差组一个分量。差组协方差的对角为 1，交叉项由 $\rho$ 变为 $-\rho$。两密度几何平均的精度矩阵为 $I/(1-\rho^2)$，积分得 $\sqrt{1-\rho^2}$。令 $\ell(s)=-\log\tanh s$，故
$$
 \boxed{F_a(d)=\tfrac12\sum_p [\ell(d\omega_a)+\ell(\tau\omega_a)] .} \tag{GF1}
$$
每多积分一层，收回 $\tfrac12\sum_p\log[\tanh((k+1)\gamma)/\tanh(k\gamma)]$。时间回绕项不变。$k=N/2$ 时还可用振子权 $e^{-N\gamma}$ 的热迹比核查。给定 $\pm k$ 后更外层不提供额外信息，保留全部外层也有同一公式。

## GF2 · 固定物理长度

令 $\omega=\sqrt{m^2+|p|^2}$。对小 a，在整个动量区上有 $c\omega\le\omega_a\le\omega$ 及 $0\le\omega-\omega_a\le a^2\omega^3/12$。第一项用正弦下弦和有界区间上反双曲正弦与自变量的正比下界，第二项先用 $x-\sin x\le x^3/6$ 逐坐标配合二范数，再用 $x-\operatorname{arsinh}x\le x^3/6$。因 $\ell'=-2/\sinh(2s)$，固定 $d,\tau>0$ 和盒长时每项差有可和上界 $C a^2\omega^3 e^{-c d\omega}$，区外尾指数小。因此
$$
 F_a(d)=\tfrac12\sum_{p\in\text{全对偶格}}[\ell(d\omega)+\ell(\tau\omega)]+O(a^2)
$$
并且极限有限。仍依模型剔除零模。若 d 仅取最近格点，另付 $O(a)$ 的时间偏移。质量很小且保留空间常模时该模单独贡献 $-\log(m\sqrt{d\tau})+o(1)$（先取连续限），不能把一致性外推到 $m\downarrow0$。

## GF3 · 薄层并非固定长度

固定 $k\ge1$ 且 $a\to0$，有
$$
 a^3 F_a(ka)/\mathcal V\to\frac1{2(2\pi)^3}
 \int_{[-\pi,\pi]^3}\ell(2k\operatorname{arsinh}\sqrt{\sum_i\sin^2(q_i/2)})\,dq>0 .
$$
若 $d\to0$ 且 $k=d/a\to\infty$，则
$$
 \boxed{d^3 F_a(d)/\mathcal V\to
 \frac1{4\pi^2}\int_0^\infty s^2\ell(s)\,ds=\frac{\pi^2}{768}.}
$$
两式分别用 $q=ap$ 和 $q=dp$ 的黎曼和。在任意离原点的紧环带上逐项一致收敛。原点附近按半径 $2^{-j}$ 分壳，去掉中心后的点数乘单格体积至多 $C2^{-3j}$，因非空壳半径至少为最小网距的常数倍，固定盒长比。被积函数至多 $C(1+j)$。有质量的单独中心乘格体积后消失。第二式远尾由 $d\omega_a\ge c|q|$ 指数控制，时间回绕项由 GF2 有界。最后用 $\ell(s)=2\sum_{h\ {\rm odd}>0} e^{-2hs}/h$ 和 $\sum_{h\ {\rm odd}>0}h^{-4}=\pi^4/96$。这区分了固定裸层数与多层但物理厚度仍消失的两类失败。

## GF4 · 保持横截面，消去共同的广延项

固定 $d,\tau,L_2,L_3$。令 $T\to\infty$，每个实极化有
$$
 F_a(T)=b_a T-\mathbf1_{m=0}\log(T/\sqrt{d\tau})+O(T^{-1}).
$$
此处 $b_a>0$ 为 GF1 中沿第一轴将求和改为 $\int dp_1/(2\pi)$ 后的值，其余两轴仍求和。$b_a$ 有有限正极限。余项对小 a 一致，$m=0$ 或 $m>0$ 分别固定。

**证明。** 以 $s=2\sin(ap_1/2)/a$、$h^2=m^2+\sum_{i=2,3}4\sin^2(ap_i/2)/a^2$ 写每条横模的被积函数 $f_a(p_1,h)$。$h>0$ 的各条有统一正下端。由 $|s'|\le1, |s''|\le a/2$ 及 $\omega_a=2\operatorname{arsinh}(a\sqrt{s^2+h^2}/2)/a$，一、二阶导一致有界。故 $|\partial_1^2 f_a|\le C e^{-c(|p_1|+|p_\perp|)}$，对横模可和。周期格步 $2\pi/T$ 上逐小段用线性插值，梯形和减积分再除格步的误差至多 $C T^{-1}\int|\partial_1^2 f_a|$。

仅当 $m=0,p_\perp=0$ 有奇点。把 $-\log|s|$ 单独取出。余项 $f_a+\log|s|$ 在零延拓为 $-\frac12\log(d\tau)$，小邻域内二阶导一致有界，因为 $\tanh x/x$ 和 $\operatorname{arsinh}x/x$ 都是零点附近的正偶解析函数。远处 $\log|s|$ 的二阶导为 $-1/s^2$，可一致积分。设 $M=T/a$，$\prod_{j=1}^{M-1}2\sin(\pi j/M)=M$ 由单位根多项式在 1 处取导。$\log|2\sin(\theta/2)|$ 的周期均值为零，由倍角公式积分。奇项去零求和减连续积分项恰为 $-\log T$；光滑余项再扣掉零点，得所述式子。对 $b_a$ 的极限用同一可积控制和点态收敛。先固定格距或先取连续限都能做下述诊断。同一组三个长度必须共用 a 或者全部取连续值。

定义 $\mathcal D F(T)=F(4T)-3F(2T)+2F(T)$，体积项与常数精确消除。因此 $\mathcal D F\to\log 2$（每个去空间零模的无质量极化）或 0（正质量）。自由 Maxwell 横向两极化给 $2\log 2$。**两者在固定盒长都稳定，两者未扣广延项都能线性增长。** 此区别依赖自由色散、剔除方式和横向几何，不能当作 Wilson 判隙公式。

## GF5 · 真实接受率的额外价格

由 GF1 的差组计算，在归一化的直配与错配几何平均下，对数似然比的一半按模为 $\rho_p X_pY_p$，其中全部 X、Y 为独立标准实高斯。故
$$
 \frac W A=\mathbb E\exp(-|\sum_p\rho_p X_pY_p|)
 =\frac2\pi\int_0^\infty\frac{\prod_p(1+t^2\rho_p^2)^{-1/2}}{1+t^2}\,dt.
$$
第一式来自两密度逐点最小值，第二式由 $e^{-|x|}$ 的傅里叶变换，先对 Y 积分再积 X。固定盒和正 d 时 $\rho_p^2\le -\log(1-\rho_p^2)$ 可和，由 GF2 的控制在同一高斯底上二范数收敛，故 W 也趋于严格正值。

若 $S=\sum_p\rho_p^2\to\infty$，则 $W/A\sim\sqrt{2/(\pi S)}$。在上式令 $t=u/\sqrt S$，乘积逐点趋于 $e^{-u^2/2}$，因四次余项至多 $C u^4/S$。又由对数凹性，乘积至多 $(1+u^2/S)^{-S/2}\le(1+u^2/2)^{-1}$，对 $S\ge2$ 可积。GF3 的两类薄层下，S 分别与 $a^{-3}$、$d^{-3}$ 同阶，复用黎曼和且将被积函数改为 $1-\tanh(d\omega_a)\tanh(\tau\omega_a)$ 即得。故两种交换代价的主项相同。GF4 中 $S/T$ 趋于严格正数（沿第一轴用同样求积，零点无对数奇性）。因此若用 $-\log W$ 替代 F，三长度量的极限要另减 $\tfrac12\log 2$，不可混用。

## 数值与来源

[free.py](free.py) 无外部依赖。周期逆与开链余子式共 108 组有理检验。下表是浮点模和，$\tau=2$、空间 $(8,8,32)$、去零模无质量单个实极化。连续值截到各轴 $|j_i|\le\lceil 24 L_i/(2\pi)\rceil$；用 $\ell(x)\le2e^{-2x}/(1-e^{-4x})$ 及 $|p|\ge\|p\|_1/\sqrt3$，对三轴越界做并集和几何级数，d=1 的解析截尾上界用浮点评估约 $1.38\cdot10^{-10}$，未计浮点舍入。

|每物理单位格数 n|一格 $d=1/n$|固定 $d=1$|对径 $d=2$|
|---:|---:|---:|---:|
|1|59.368028|59.368028|9.288844|
|2|442.920186|40.072185|7.108108|
|4|3522.415944|31.226714|6.752129|
|8|28162.218191|29.776628|6.672695|
|连续极限|发散|29.347199|6.646873|

另在 $n=2,d=1,T=64$ 及其两倍、四倍上，$\mathcal D F=0.693161271$（无质量），$m=1$ 的结果在九位小数显示为零。以上都不是生产 Wilson 采样。

- GF1 从真实配对的条件协方差出发，对照 [Dai–Cullina–Kiyavash，循环行列式与引理 4.3](https://proceedings.mlr.press/v89/dai19b/dai19b.pdf#page=5) 以及 [Davoudi 等 II.C 的空间零模处理](https://arxiv.org/pdf/1810.05923#page=8)。
- GF2–3 的离散频率与奇点分离参考 [Chinta–Jorgenson–Karlsson 的离散环面谱](https://www.unige.ch/~karlssob/cjktori.pdf#page=2)。GF4 对照 [Trefethen–Weideman 的周期梯形公式](https://people.maths.ox.ac.uk/trefethen/sirev56-3_385.pdf#page=10)，此处只需二阶可积的误差估计。
- GF5 对照 [Dai 等的高斯信息密度涨落](https://proceedings.mlr.press/v89/dai19b/dai19b.pdf#page=7)，在亲和中点重推接受率。各式只关于上面定义的经典高斯分布。
