# WG · 冻结盖板的开带轴规、端点响应与单键极限

接 [AX1–4](../etd46-fixed-rectangle-20270101/RECTANGLE.md) 与 [AX6–8](../etd46-fixed-rectangle-20270101/CONTROL.md)。普通各向同性 SU(2) Wilson 权 $\exp(\beta\sum_p \mathrm{Re\,Tr}\,U_p/2)$。有限格推导 **PROVED-DRAFT**，调用外部锐常数的加强版单列。目标 $\beta=2.299188$ 与弱耦合加细 **OPEN**。不声称强耦合隙范围的纪录。

## WG1 · 改用弦距

SU(2) 取单位四元数 $S^3$ 的弦长。单键条件分布 $\nu_b$ 正比于 $e^{b\cdot x}$，每个相邻面给 $b$ 贡献长度 $\beta$ 的向量。共面伙伴移动弦长 $s$ 只使该项移动 $\beta s$，因为群乘和取逆等距。以下 $c$ 为单个共面伙伴的 Wasserstein-1 影响上界。

- 自含版 $c=\beta/\sqrt{12}$。由 ETD46 U2 的幂级数，$L(t)=\log\int e^{\sqrt t x_1}dx$ 凹、$L'(0)=1/8$，故 $\nabla_b^2 L(|b|^2)\le I/4$。这给单位方向线性读数的方差上界 $1/4$。弦距 1-Lipschitz 函数 $f$ 的球面梯度几乎处处至多 1，下面证 $\operatorname{Var}_{\nu_b} f\le1/3$。沿两场连线积分 $\partial_h\nu_b f=\operatorname{Cov}_{\nu_b}(f,h\cdot x)$，再用 Cauchy 和 Wasserstein 对偶即得。
- 外借版 $c=\beta/4$。取 [Bhattacharjee、Bhattacharya、Lockwood，附录 I 定理 125](https://hexagonmath.org/pdf/2610.00341v4#page=64) 的弦距锐常数。这里 $\beta$ 为其 $\beta_W$。只借单键定理，未独立验证全部 Bessel 级数估计。

**自含版球面估计。** 采用同稿附录 J 的试探。令 $\kappa=|b|$，极角 $\theta$ 权 $\rho=\sin^2\theta\,e^{\kappa\cos\theta}$。按横向 $S^2$ 球谐分解，负生成元为 $T_\ell=-\rho^{-1}\partial_\theta(\rho\partial_\theta)+\ell(\ell+1)/\sin^2\theta$。对 $\psi=\sin\theta\,e^{a\kappa\cos\theta}$，
$$
 T_1\psi/\psi=3+(5a+1)\kappa\cos\theta-a(a+1)\kappa^2\sin^2\theta .
$$
高次模 $\ell\ge1$ 取 $a=-1/5$。对非常数径向本征函数求导，导函数是 $T_1+\kappa\cos\theta$ 的同本征值函数，取 $a=-2/5$。两种情况下 $T\psi/\psi\ge3$。写 $v=\psi u$，分部积分给
$\langle v,Tv\rangle=\int(\psi^2|u'|^2+(T\psi/\psi)|v|^2)\rho\,d\theta$。光滑球面本征函数的非零横模及径向模的角导数在极点至少一阶消失，端项为零。紧球面光滑正权的谱分解给 Poincaré 常数 $\le1/3$，光滑逼近后适用于 Lipschitz 函数。

## WG2 · 开带右端保留 Haar 平均

把 AX3 的一臂沿传播方向切作 $0,\ldots,L$，两端竖截面 $x,y$，两盖为 $\sigma$。也容许无盖板、横向全周期的半程核。$m$ 是单截面活动切向键数上界，$L\ge2$。$M$ 为开积分。

在每条法向线上固定左端规范为单位，依法向键累乘逐点取变换。两盖上的点不变，那里法向键已定。其余法向键化为单位。沿线累乘为三角 Haar 换元，内层切向键左右乘不改 Haar。右端发生顶点变换 $y\mapsto y^g$，必须保留概率 Haar 平均，盖上交点取单位。故
$$
 M(x,y)=\int \widetilde M(x,y^g)\,dg.
$$
邻近盖板的法向面也只剩两片间的一个切向配对，两端可有固定旋转。纯单端因子可抽出。换元在开带进行，未在周期圆丢弃绕圈自由度。

固定右端代表后，内层单键至多有 12 个同层伙伴，前后各 1。若 $14c<1$，取 $0<q<1$ 满足 $c(12+q+q^{-1})\le1$。两份带取相同左端，任意不同右端。同步单键热浴用弦距最优耦合。初始联合律具有两正确 Gibbs 边缘，每步均保持。均匀随机选键，对各键期望距离取时间 Cesàro 收敛子列，首尾差除以步数消失。由运费三角不等式，同层最大平均距离 $h_j$ 满足
$$
 h_0=0,\quad h_L\le2,\quad (1-12c)h_j\le c(h_{j-1}+h_{j+1}).
$$
也可先取可测的近似最优耦合再令误差趋零。正最大值原理给 $h_j\le 2q^{L-j}$。

逐键移动左端，只在证明中把活动键沿闭单位球内弦段移动。抽去纯左因子后左端只线性进入第一层的跨片配对，内部影响上界不变。对数积分的导数在两种右端间相差最多 $\beta|\dot x_i|h_1$。总弦长至多 $2m$。对两套独立右端代表的乘积不等式积分即得
$$
 \boxed{\left|\log\frac{M(x,y)M(x',y')}{M(x',y)M(x,y')}\right|
 \le d_L(m)=4\beta m q^{L-1}.}
$$
自含区间 $\beta<\sqrt{12}/14$，引入锐常数可达 $\beta<2/7$。AX8 的开时间桥也可用该 $q$。取根时利用非零谱本征函数在有限格的 Lipschitz 性，来自光滑核和严格正真空。

## WG3 · A0 与归一迹分别结算

取 AX 几何 $d=1$，时间远片在 2。再给时间 1 和 3 的完整切片 $l,r$，远片密度正比于 $M_n(l,v)M_n(v,r)$，$M_n$ 是全横向 Gauss 核。给定 $l,r$ 后 $B$ 的额外信息只在外段。两种端点下未归一远片密度之比的对数振幅至多 $2d_n(m_t)$。归一后比值至多 $e^{2d_n(m_t)}$。对两边各自混合，得到
$$
 P_{BV}\le e^{2d_n(m_t)}P_B\otimes\pi,\qquad m_t=3(Tn)(8n)(32n).
$$
故 A0 可用 $\varepsilon=0$。另对完整时间半程 $M=M_{2n}$ 以 Perron 根归一。固定一行 $w=M(x_*,\cdot)$，对每行取 $r=M(x,\cdot)/w$，从 WG2 得 $\max r/\min r\le e^{d_{2n}}$。以 $w^2/\int w^2$ 作底，若 $l\le r\le h$，则
$$
 \frac{\mathbb E r^2}{(\mathbb E r)^2}
 \le\frac{(l+h)^2}{4lh}\le\cosh^2(d_{2n}/2).
$$
第一步由 $(r-l)(r-h)\le0$ 积分优化均值得到。逐行积分即
$$
 K_T=\|M\|_{\rm HS}^2\le \cosh^2(d_{2n}/2)\frac{\|Mw\|^2}{\|w\|^2}
 \le\cosh^2(d_{2n}/2).
$$
取 $q=0.59,n=128,T=64$。自含版 $\beta=0.24$ 与外借版 $\beta=0.28$ 均满足条件。用 $m_r=3(4n+2)(8n)(32n)$ 估一臂，得 $d_n(m_r)<5.8\cdot10^{-20}$，$C-1<2\cdot10^{-18}$，$K_T-1<10^{-95}$。定 $T$ 再加细给 $K_T\to1$。这是固定裸强耦合对照，未得到非平凡连续相。

## WG4 · 目标耦合下的单键上限

轴规后大盒内部六个 staple 的活动伙伴集合互不相交。可逐个调到三对相反，令合场为零，再单独微动任一伙伴。均匀球面均值导数为 $I/4$，用线性 1-Lipschitz 读数给每个伙伴最坏影响至少 $\beta/4$。故 $\beta=2.299188$ 内层行和至少 $14\beta/4=8.047158$。即使改正权重，大内盒邻接主子阵乘 $\beta/4$ 的常数向量 Rayleigh 商也趋于此值，不能给统一的小于一收缩。只排除逐伙伴最坏弦距比较，不排除联合环境或块更新比较。

## WG5 · 任意耦合可检验的行振幅

换回一臂真实 $M_\sigma$，不再要求 $14c<1$。选只依盖板的锚 $x_*$。令
$$
 D(x)=\operatorname{osc}_y\log\frac{M_\sigma(x,y)}{M_\sigma(x_*,y)},\quad
 Q_\sigma(x,y)=M_\sigma(x_*,y)\inf_v\frac{M_\sigma(x,v)}{M_\sigma(x_*,v)} .
$$
逐点 $e^{-D(x)}\le Q_\sigma/M_\sigma\le1$，秩一。若短圆 $\mathbb E_{\rm short}D^2\le b^2 A_x$，由 AX4 半段换盒及 Cauchy，每臂 $\mathbb E_{\rm long}D\le b$。四臂 Jensen 给真实试探子质量 $\ge e^{-4b}$。该子律按列的积分至多一，秩一故受第一边某个概率乘第二真边缘支配。AX1 推送后用 $\min(f,Cq)\le\sqrt{fCq}$ 和 $\int M\sqrt q\le1$（此处回到 AX1 的归一核）即得
$$
 e^{-4b}>\varepsilon\quad\Longrightarrow\quad K_T\le C/(e^{-4b}-\varepsilon)^2 .
$$
只需对真实一侧行的二矩收费，仍有另一侧的最坏振幅。

对左右墙边分别沿单位群路径 $x_s,y_t$ 变动。令 $A_s,B_t$ 为全带 Wilson 对数作用对相应端点的方向导数，法向键全保留。因 $L\ge2$ 无面同时接触两端，混合导数为零。有限紧格微分得
$$
 \partial_s\partial_t\log M_\sigma(x_s,y_t)=\operatorname{Cov}_{s,t}(A_s,B_t).
$$
在路径方形积分得到带符号的对数交比。纯端点项自动抵消，保持盖板的纯端规范方向也因独立端规范不变性给零混合响应。仅测未干预端点的少数相关函数不足以控制 $D$。

**来源与复验。** 对照 [上述预印本第三至四节](https://hexagonmath.org/pdf/2610.00341v4#page=8) 的林规范与周期障碍。振幅参照 [Birkhoff 正核射影直径](https://skoge.folk.ntnu.no/prost/proceedings/cdc-ecc-2011/data/papers/1897.pdf#page=2)，响应参照 [Wainwright–Jordan 命题 3.1](https://people.eecs.berkeley.edu/~jordan/sail/readings/wainwright-jordan-fnt.pdf#page=46)。[axis47.py](axis47.py) 验标量、有限核和端点平均。未做目标耦合积分或形式化。
