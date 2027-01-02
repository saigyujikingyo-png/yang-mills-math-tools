# C · 用真实场的四阶矩延长可解的时间圆

**PROVED-DRAFT，待外部复核。** [CH](CHANNEL.md) 独立使用逐层大场分割。在这里转用 [W](RIBBON.md) 和真实 Gibbs 律的熵，得到更大的尺度。四维周期 SU(2) Wilson，三个空间周期最小值 L，空间点数 V，时间周长 j 格。面权、耦合 $u$ 见 W，未除首根的配分记为 $\mathcal Z_j$。设
$$
 R=\lfloor\beta^{1/4}\sqrt{\log(e\beta)}\rfloor,\qquad
 \epsilon_\beta=\beta^{-1/4}\sqrt{\log(e\beta)},\qquad
 H_\beta=\epsilon_\beta^{-1/4}.
$$
此处 $H_\beta$ 比 CH1 中的大。取 $\beta\to\infty$，$L\ge2R$。物理序列 $a=1/n,\ \beta\asymp\log n,\ L\asymp n$ 满足这一条件。未把该裸参数关系当作重整化轨道的证明。

## C1 · 结论

以下交换费及 B 结论取各向同性 $u_p=1$，$j=2b$。$D_b=2\log\mathcal Z_j-\log\mathcal Z_{2j}$，B 用 [ETD50 P1](../etd50-collar-information-20270101/PREFIX.md) 的相同读数次序。所有 $j\ge4$ 一致有
$$
 \boxed{\quad \frac{D_b}{V}\le C(j^{-3}+\epsilon_\beta^{3/4}),\qquad
 B\le \frac{C}{\lceil\beta\rceil}(j^{-3}+\epsilon_\beta^{3/4}).\quad} \tag{C1}
$$
特别地，在固定正物理厚度上，
$$
 \frac{D_b}V=O\!\left(\beta^{-3/16}[\log(e\beta)]^{3/8}\right),
 \qquad B=O\!\left(\beta^{-19/16}[\log(e\beta)]^{3/8}\right).
$$
这是原 Wilson 律上的**次体积上界**。仍没有 $D_b=O(1)$。由 [TH5](../etd49-seam-response-20270101/THERM.md) 先取短一半的圆并处理取整，旧单片观测到无穷的总预测差期望除以 V 也有同阶上界。

若 $j\to\infty,\ j=o(H_\beta)$，则
$$
 \boxed{\quad j^3 D_b/V\longrightarrow\pi^2/8,\qquad
 B=\Theta(1/(\beta j^3)).\quad}\tag{C2}
$$
在上述物理序列上这个渐近描述 $ja\to0$。常数是对径交换费的系数，未推定其在固定物理距离不变。更一般地对有界正方向系数 $u_p\in[1/4,2]$，下文主要中间式为
$$
 \left|\frac{\log\mathcal Z_m(u)}{mV}
 -\frac{1}{mV}\sum_\Lambda\log G_\Lambda(m;u)\right|
 \le C\left(\frac{\log(e\beta)}R+\frac R{\sqrt\beta}\right)
 \quad (4\le m\le R).\tag{C3}
$$
其中 $G_\Lambda$ 是下面定义的**无扭转**开空间圆柱高斯配分。比较式在任意整数 $4\le R\le c\beta^{1/3}$、$L\ge2R$ 也成立，c 足够小。优化两项得到上面选定的 R。

## C2 · 只作保测换元，先不切断真实场

空间分成边长在 $[R,2R]$ 的开块 $\Lambda$，不切时间。每层用 [CH2](CHANNEL.md) 的有序树，将块内空间树键设为 1。沿根线再消去前 $m-1$ 个根时间键，最后一个为 $h\in SU(2)$。等价地，这些固定键构成一棵时空树。所有跨块键仍保留为变量。树换元后，剩余坐标的**底测度**仍是乘积概率 Haar，Gibbs 密度仍含全部面。块内除 h 外的余键数为 $me$，e 为块内空间键数。

空间余键和非末步的非根时间键直接取主对数。末步所有非根时间键先在右侧乘 $h^{-1}$ 再取主对数。以 A 统记这些向量。设 $F_p=U_p-1$ 在此坐标下计算。末步的时间面可写成
$$
 e^{\lambda_x}h e^{A_{0,xy}} h^{-1} e^{-\lambda_y}e^{-A_{m-1,xy}},
$$
式中已省去减 1，$\lambda$ 是末步相对时间键的主对数，根处为零。令 $\mathcal L_h$ 是固定 h 后内部面的线性旋度，末步下一片须先施加 $\operatorname{Ad}h$。记
$$
 Q_h=\tfrac\beta2\sum_{\rm int}u_p|(\mathcal L_h A)_p|^2,\qquad
 G_\Lambda(m;u,h)=c_H^{me}\int_{\mathbb R^{3me}}e^{-Q_h}dA,\quad
 c_H=1/(2\pi^2).
$$
$G_\Lambda(m;u)$ 表示 $h=1$。树面选择的三角逆对任意 h 都成立。原因是每个选定时间面只沿一条空间树边，不含非零空间场，末步扭转也不影响树边零值。故二次型严格正。

**逐键四阶矩。** 在原始周期律下有
$$
 \mathbb E |A_e|^4\le C R^2/\beta^2
 \tag{C4}
$$
对每个上述坐标成立。时间键是沿有序空间树路径与根线之间的薄带，末步的 $h^{-1}$ 正好闭合该带。空间余键从根出发的有序路末尾追加一步，再把该步依次越过较高编号的后续轴，得到到达同一终点的标准有序路。这里也可沿新增步的方向把**全部后续折线路径**平移一格，形成单个薄带。每次比较都是两条不重键路径，长度 $O(R)$。闭路若有基点共轭或反向，不影响弦距。用 W1 和 $|\log U|\le(\pi/2)|1-U|$ 即得。关键是先在真实周期律中估计，未对 h 或块外场条件化。

## C3 · 扭转比较与上界

**无扭转是上界。** 每层将实空间余键扩展为树上取零的一形式。取删根列的梯度 G，令 W 为时间面的方向系数对角阵。分解 $A_t^{\rm sp}=C_t+Gv_t$，其中 $C_t$ 与梯度像按 W 内积正交。树约束唯一决定 $v_t$。对每个保留步，时间键变量作平移后，纵向高斯积分给常数，横向得到
$$
 \|C_{t+1}-C_t\|_W^2,\qquad C_m=(\operatorname{Ad}h)C_0 .
$$
这是因为扭转只旋转颜色，与 G、W 及正交投影可交换，末步平移也在整个实空间上。空间面旋度只见横向 C。所有 Jacobian 和纵向常数与 h 无关，且随时间层数取幂。对每色先在 W 正交基中对角化横向空间磁型。其本征值 $\lambda>0$，因为开盒无非平凡闭一形式模梯度。对颜色扭转本征值 $e^{i\theta}$，该模时间精度的行列式为
$$
 \prod_{r=0}^{m-1}\left[\lambda+4\sin^2\left(\frac{2\pi r+\theta}{2m}\right)\right]
 =2[\cosh(m\omega)-\cos\theta],\qquad
 \omega=2\operatorname{arsinh}(\sqrt\lambda/2).
$$
按 $z^m=e^{i\theta}$ 分解即可，非实相位成对。故 $G_\Lambda(m;u,h)\le G_\Lambda(m;u)$。不能仅以某个扭转在 Haar 下的概率为零就删掉它。

**上界在真场上使用 Jensen。** 令 S 为实际全部面作用，$Q=\sum_\Lambda Q_h$ 仅含块内面。以树换元后的底测度 $\nu$ 计算，
$$
 \log\mathcal Z_m\le\log\int e^{-Q}d\nu+\mathbb E_{\rm Wilson}(Q-S).
 \tag{C5}
$$
因为积分恰为 $\mathcal Z_m\mathbb E_{\rm Wilson} e^{S-Q}$。第一项中去掉主对数区域限制，把每个坐标 Haar 密度放大到 $c_H$，对各根 h 用刚才的扭转上界，跨块键积分为 1，遂至多 $\sum_\Lambda\log G_\Lambda(m;u)$。

第二项可丢弃负的跨块作用。块内面在全部主坐标上有
$$
 |\mathcal L_h A-F|_p\le C\sum_{e\in p}|A_e|^2
$$
（左端指该面上的欧氏模）。沿径向线段用四元数乘积二阶余项，末步旋转为等距，树键取零。由 (C4)，余项平方期望至多 $C R^2/\beta^2$。另 $\mathbb E|F_p|^2\le C/\beta$，可用 W1 单键或 [L4](../etd50-collar-information-20270101/LOOPS.md) 的同方向降耦合。逐面展开差平方和 Cauchy 给
$$
 \mathbb E_{\rm Wilson}(Q-S)\le C mV (R/\sqrt\beta+R^2/\beta).
$$
这就得到 (C3) 的上侧。估计不要求全格落在一个小场事件里，也不把真实分布的矩搬给高斯参考分布。

## C4 · 下界

每块把根的最后时间键限于半径 $1/\beta$ 的球，耗费 $O(\log(e\beta))$ 对数体积。下界用**未乘 $h^{-1}$** 的其余末步时间键为独立坐标，这里只改根的一条键，令其为 1 的作用变化为 $O(1)$。限制跨空间块的键于 $\beta^{-1/2}$ 球，数量 $O(mV/R)$，每条费用 $O(\log(e\beta))$。逐个跨块面用弦距三角，上端为常数加 $C\beta$ 乘相邻内部坐标平方和。和 CH3 一样，这可用每块秩 $O(m R^2)$ 的非负对角边界项加到 $Q_1$ 内。记所得为 $Q'$。树带逆给无量纲内部精度底端 $\ge c R^{-4}$，故加入边界项的对数行列式变化至多 $O(m R^2\log(eR))$。这些费用已在 (C3) 的第一项内。

在 $Q'$ 的归一高斯积分中，线性面坐标的方差至多 $C/\beta$，余键各分量方差至多 $C R/\beta$，分别由带权正交投影和每个余键可从 $O(R)$ 个不同面的有符号和读出得到。限制块内所有坐标模长至多 1，按高斯尾及 $m\le R$ 逐块概率至少 $1/2$。给定该事件，四阶矩至多未限制时的两倍。Haar 密度相对 $c_H$ 的对数损失至多 $C\sum |A_e|^2$。把实际面作用在零处展至三次，二次部分恰为 $Q_1$，三次项在上述中心对称截断下期望为零，余项逐面至多 $C\beta\sum_{e\in p}|A_e|^4$。在截断的高斯律下对权比用 Jensen，除边界和根以外每块对数损失至多
$$
 \log 2+C m R^3(R/\beta+R^2/\beta).
$$
逐块相乘即得 (C3) 下侧。这里留出了更小的单边误差供改进上界时使用。上下界采用两套不同的积分坐标，都是保 Haar 换元。

## C5 · 从短圆传递到实测尺度

取各向同性。在 $4\le j\le R/2$ 时把 (C3) 代入 $2\log\mathcal Z_j-\log\mathcal Z_{2j}$。所有随 m 线性增长的对数因子在高斯差中精确抵消。余下 [CH5](CHANNEL.md) 的相同横向模和
$$
 \frac{D_b}{V}=\frac3V\sum_\Lambda\sum_{k:\ d(k)\ge2}(d(k)-1)\log\coth(j\omega_k/2)
 +O(j\epsilon_\beta).\tag{C6}
$$
块中三轴点数 $r_i\in[R,2R]$，$k_i=0,\ldots,r_i-1$，$d(k)$ 为非零坐标数，$\lambda_k=4\sum_i\sin^2(\pi k_i/(2r_i))$。由 CH5 的分壳论证，主项 $O(j^{-3})$。若 $j\to\infty,\ j/R\to0$，乘 $j^3$ 后趋于
$$
 \frac{6}{(2\pi)^3}\int_{\mathbb R^3}\log\coth(|x|/2)d^3x=\pi^2/8 .
$$
此时还须 $j^4\epsilon_\beta\to0$ 才能从 (C6) 传回真场，得到 (C2)。对更长的时间圆，取 $j_0$ 为不超过 $H_\beta$ 的最大偶数。由真传递非负谱，$\log\mathcal Z_j$ 在整数 j 上凸，因而 $D_b$ 非增。只在 $j_0$ 付一次误差，所有 $j\ge j_0$ 取这同一个上端。对 $j<j_0$ 直接取 (C6)，得到 (C1)。

**这个论证的限制。** 在 $\beta\asymp\log n$ 时，$H_\beta$ 只按对数的分数幂增长。非增性没有给出 $j_0$ 到物理周长间每次加倍的衰减率，短圆上的正系数也不能给长圆同样的下端。需进一步控制真实热谱在不同时间尺度之间的变化。[cylinder.py](cylinder.py) 验证条件高斯估计、扭转行列式和相邻层投影。
