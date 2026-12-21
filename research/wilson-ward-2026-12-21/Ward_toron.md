# 附录 WT　固定空间环面上非中心环绕的有限温度代价

## WT.1　结论与限序

采用 [WS434–451](../wilson-schur-2026-12-21/Wilson_Schur_20261221.md) 的各向同性 SU(2) 作用、内部规范平均、时间长度 $n=3m$ 和平坦端片。三个空间周期 $N_i\ge4$ **固定**，$V=N_1N_2N_3$，$\beta\to\infty$。$x_j$ 为第 $j$ 个空间片。$\mathscr Z$ 是磁面全为单位元且三个基本环绕均在 $\{\pm1\}$ 的片的集合，包含全部规范代表。距离 $d$ 取全片积球面的测地距离。

**结论 A。** 两端为同一平坦片或其规范等价代表，允许随温度变化。若 $m/\sqrt\beta\to\infty$，则对每个固定 $\eta>0$、$0<\epsilon<1/2$，

$$
 \sup_{\epsilon n\le j\le(1-\epsilon)n}
 \Pr\{d(x_j,\mathscr Z)\ge\eta\}\le C_\eta e^{-c_\eta\sqrt\beta}.
 \tag{WT1}
$$

若再有 $\log m=o(\sqrt\beta)$ 与前稿（V1）、（V3）、（V11），则全内区出现任一这样的片的事件在（436）下质量趋零。故（282）与上述上限同时成立时，附录 T 的**固定非中心角**不能延续到带根极限。这里只排除该环绕属性，没有排除端片相同但内部已趋于中心的响应。若 $\sigma=\theta/\tau$，允许任意固定 $\theta>0$，如（459）。

**结论 B。** 对任意两张平坦端片，$m/\sqrt\beta\to\infty$，任意固定 $\eta,\delta>0$，

$$
 \Pr\{\#\{1\le j<n:d(x_j,\mathscr Z)\ge\eta\}\ge\delta n\}
 \le C_{\eta,\delta} e^{-c_{\eta,\delta}n}.
 \tag{WT2}
$$

同样的事件在上列费用及源假设下也有趋零的（436）质量，这里无需对 $\log m$ 加上限。**占比上界不足以控制非均匀抽根所在的片。** 尤其两端扇区不同时，不由（WT2）声称（WT1）。未给出任意非平坦端片的统一结论。

## WT.2　原 Wilson 转移与局部范数

令 $M=SU(2)^{3V}$，$D=9V$，$A(x)=\sum_{p\ {\rm magnetic}}(1-\Re P_p(x))$，$dx$ 为积概率 Haar。定义

$$
 k_\beta(x,y)=z_\beta^{-1}\exp[-\beta\sum_e(1-\Re(x_ey_e^{-1}))],
 \quad \int k_\beta(x,y)\,dy=1,\qquad
 T=e^{-\beta A/2} k_\beta e^{-\beta A/2}.
 \tag{WT3}
$$

记 $P$ 为整片顶点规范群平均。时间链路逐带积分恰为 $PT=TP$，故配分函数除去固定标量因子后为 $(PT^n)(B,B')$，磁势的端点半权也只给固定因子。插入任意逐片规范不变乘子时仍可将所有 $P$ 合并。$k_\beta$ 为正半定核，因为每个单边因子是 $\exp(\beta\langle x_e,y_e\rangle)$ 的常数倍，幂级数逐项正半定。于是 $T\succeq0$，$\|T\|\le1$，且严格正的连续核给出唯一归一正首函数 $\phi$ 和首值 $\lambda$。规范变换和每个方向在单条截缝翻乘中心号都为保测对称，故 $\phi$ 在这些变换下不变。缝上翻号的含义是该方向一个周期截面上的所有穿越边同时翻号。

若 $x$ 平坦，$\lambda_i(x)$ 是磁作用 Hessian 的全部正本征值（单位球度量）。置

$$
 R(x)=\exp\left[-\sum_i \operatorname{arsinh}(\sqrt{\lambda_i(x)}/2)\right].
$$

对闭集 $F\subset M$ 有

$$
 \limsup_{\beta\to\infty}\|1_F T1_F\|
 \le \max_{x\in F,\ A(x)=0}R(x),
 \qquad
 \liminf_{\beta\to\infty}\|T\|\ge R(x)\quad (A(x)=0),
 \tag{WT4}
$$

空集上取零。这里 $1_F$ 表示乘法算子。

**上界。** 固定一张平坦片 $x$，用其正方向 $y$ 与核方向 $u$ 的正交法坐标。记正块为 $H$。由隐函数定理，固定 $u$ 后有 $\partial_y A(b(u),u)=0$，且在充分小邻域

$$
 A(y,u)\ge\tfrac12(1-\xi)\langle y-b(u),H(y-b(u))\rangle
$$

对任意给定 $0<\xi<1$ 成立。只用了局部正块下界与 $A\ge0$，未假定平坦集是光滑流形。小邻域内将概率 Haar 以密度平方根变到 Lebesgue 测度，两边的电面核由归一高斯核支配，其精度参数是 $\beta(1-\xi)$，乘一个趋于 1 的因子（先令 $\beta\to\infty$ 再 $\xi\downarrow0$ 并缩小邻域）。确切地，$z_\beta\sim (2\pi/\beta)^{D/2}/\operatorname{Vol}(M)$，弦距平方至少为法坐标差平方乘 $1-\xi$，两端雅可比均一致趋一。这也给出全域 $k_\beta\le C\beta^{D/2}\exp(-c\beta d^2)$ 和在 $d\le C'/\sqrt\beta$ 上的下界 $c'\beta^{D/2}$。

对每对 $u,u'$，正方向的两个势因子可能有不同中心。对归一高斯卷积 $G\succeq0$ 用 $|\langle f,Gg\rangle|\le\langle f,Gf\rangle^{1/2}\langle g,Gg\rangle^{1/2}$，分别平移两对角块，故算子界不受中心差影响。再对核方向用归一高斯卷积的收缩性。正块按 $\sqrt{\beta(1-\xi)}$ 缩放后一维因子为
$$
 (2\pi)^{-1/2}\exp[-(y-y')^2/2-\lambda_i(y^2+y'^2)/4].
$$
其正高斯首函数 $\exp[-b y^2/2]$ 满足 $b=\sqrt{(1+\lambda_i/2)^2-1}$，首值 $(1+\lambda_i/2+b)^{-1/2}=\exp[-\operatorname{arsinh}(\sqrt{\lambda_i}/2)]$，直接配方可验。非平坦固定点取作用有正下界的邻域。对 $F$ 取有限覆盖和平滑平方分割 $\sum\chi_i^2=1$。局部化误差核为 $\tfrac12 T(x,y)\sum_i(\chi_i(x)-\chi_i(y))^2$，Schur 界 $O_\xi(\beta^{-1})$，得上界。

**下界。** 在单个平坦点的全法坐标以 $\sqrt\beta$ 放大，任意固定紧支连续试探的 Rayleigh 商趋向上述二次模型。正方向取截断的首高斯，核方向取逐渐变宽的归一试探，使其自由卷积商趋一。先取温度极限，再放大试探支撑即得（WT4）。

## WT.3　严格区分中心与非中心

平坦片可规到各方向常数且彼此交换的链路。具体可将三个整圈同时对角化后在同一圆群内选周期根，平坦性使从基点构造的规在环面上单值。设三个整圈为 $\exp(I\theta_i)$，$\alpha_i=2\theta_i$。磁 Hessian 是协变旋度的平方。在复化的中性、正负电荷三个颜色中，移位 Fourier 符号分别为 $z_i=\exp(i(2\pi k_i+q\alpha_i)/N_i)-1$，$q=0,1,-1$，$0\le k_i<N_i$。每个符号的二次型是 $\sum_{i<j}|z_i a_j-z_j a_i|^2$，非零时有两个本征值等于 $\nu=\sum_i|z_i|^2$，余下一个为零。复化计数等于实重数。写

$$
 g(t)=\operatorname{arsinh}(\sqrt t/2),\qquad
 S(\alpha)=\sum_k g\left(\sum_i [2-2\cos((2\pi k_i+\alpha_i)/N_i)]\right),
 \qquad -\log R(x)=2S(0)+4S(\alpha).
 \tag{WT5}
$$

$g'(t)=1/(2\sqrt{t(t+4)})$ 是两个正 Laplace 核的乘积（再乘 $1/2$），故 $g(t)=\int_0^\infty (1-e^{-st})\,d\nu_0(s)$，$\nu_0$ 在所有正开区间上有正质量。各轴上

$$
 \sum_{k=0}^{N-1}e^{-2s+2s\cos((2\pi k+\alpha)/N)}
 =Ne^{-2s}\sum_{l\in\mathbb Z} I_{|l|N}(2s)e^{il\alpha}
$$

由两指数的幂级数展开得到，$I_j(2s)=\sum_{p\ge0}s^{2p+j}/(p!(p+j)!)>0$。故此正实数在 $\alpha=0\pmod{2\pi}$ 唯一达最大。三轴相乘再积分，$S(\alpha)>S(0)$ 当且仅当至少一圈非中心。于是由紧性

$$
 \lambda\to r_0=e^{-6S(0)}>0,\qquad
 \limsup\|1_{\{d(\cdot,\mathscr Z)\ge\eta\}}T1_{\{d(\cdot,\mathscr Z)\ge\eta\}}\|<r_0
 \quad(\eta>0).
 \tag{WT6}
$$

这是**固定空间**且禁区有固定距离的转移范数估计。既非全转移矩阵的第二本征值间隙，也没有体积一致性。

## WT.4　首函数和端片传入向量

取固定 $0<a<r_0$ 且相对于（WT6）中距离 $\eta/2$ 的禁区范数上极限严格更大。若 $T\psi=l\psi$，$l\ge a$，$\|\psi\|_2=1$，则

$$
 \|1_{\{d(\cdot,\mathscr Z)\ge\eta\}}\psi\|_2\le C_\eta e^{-c_\eta\sqrt\beta}.
 \tag{WT7}
$$

事实上以 $w(x)=\exp(\kappa\sqrt\beta\,(d(x,\mathscr Z)-\eta/2)_+)$ 作共轭，$\|wTw^{-1}-T\|\le C\kappa$ 对 $0<\kappa\le1$ 成立。由（WT3）的全域高斯上界，将 $\kappa\sqrt\beta\,d(x,y)e^{\kappa\sqrt\beta d(x,y)}$ 乘核再作两侧积分即可。令 $F=\{d\ge\eta/2\}$，取 $\kappa$ 充分小，压缩 $1_FwTw^{-1}1_F$ 范数比 $l$ 小固定量。把本征方程的 $F^c$ 部分作为右端，因 $w=1$ 于其上，得到 $\|1_Fw\psi\|_2\le C$，即（WT7）。由 $\operatorname{Tr}(T^2)\le C\beta^{D/2}$，整个 $[a,1]$ 谱空间维数只按多项式增长，故（WT7）对该空间内任意单位向量仍成立，允许减小指数常数。

**连接近中心的低作用片。** 对充分小的固定 $\rho>0$，$M_0>0$ 固定，记
$$
 G_{\rho}=\{d(x,\mathscr Z)\le\rho,\ A(x)\le M_0/\beta\}.
$$
按三个中心号分为八个互不相交的扇区。$M_0$ 取足够大后，$\phi$ 在每个这样的扇区都有统一正的平方质量。因为（WT7）控制其离中心的尾，而
$\|1_{\{\beta A>M_0\}} T\|\le e^{-M_0/2}$，再用中心翻号对称即可。

同扇区任意两张 $G_\rho$ 中的片可在端点分别变规后，用长至多 $C\rho+C/\sqrt\beta$ 的分片光滑路径连接，沿途 $A\le C/\beta$。这里与下文的 $C$ 允许依赖固定的 $M_0$、格型，不依赖充分小的 $\rho$。证明如下。以同一生成树固定树边，记以基点为起点的三条基本环绕为 $H_i$。每个余边的标签与某个固定字 $W_e(H_1,H_2,H_3)$ 相差 $O(\beta^{-1/2})$，且 $|H_i H_j-H_j H_i|=O(\beta^{-1/2})$。这是因为收树后基环与相同绕数的规定字相差一条零伦环，可用有限多个经共轭的基本面关系表示，交换子也如此。只需固定格上的有限份分解。规定树边字为空。先用最短弧把所有余边移到规定字，有限个磁面保持 $O(\beta^{-1/2})$ 环距。写 $H_i=\varepsilon_i\exp(X_i)$，$\varepsilon_i=\pm1$，$|X_i|\le C\rho$。再把字内各环绕同时换为 $\varepsilon_i\exp(tX_i)$，$1\ge t\ge0$。四元数乘法差是两虚部叉积的两倍，缩小后至多原长，故沿途交换子界保持。每个磁面对应的字总绕数为零，有限次交换可约去，故仍有相同环距界。终点只依赖中心号。若起点为任意平坦片而不要求在 $G_\rho$ 内，可直接把其同时对角化的环绕沿公共圆群移到任意中心号，给出长度 $O(1)$ 的平坦路径。

记 $K_q$ 为 $PT^q$ 的核。上述路径分成 $q=\lceil C_1\rho\sqrt\beta\rceil+2$ 步，步距 $O(1/\sqrt\beta)$。固定起点后只需终点规变，平均时在所需终点规范变换的 $c/\sqrt\beta$ 球内积分，损失至多多项式。每个中间节点在路径点周围 $c/\sqrt\beta$ 球内积分，体积至少 $c'\beta^{-D/2}$。有限个面映射 Lipschitz，故这些点的作用仍至多 $C/\beta$。由（WT3）下界，每步扣除体积后只付常数。因此

$$
 K_q(x,y)\ge \beta^{-C}e^{-C\rho\sqrt\beta}
 \quad(x,y\in G_\rho\text{ 同扇区}).
 \tag{WT8}
$$

若起点为任意平坦片 $B$，终点在任意 $G_\rho$ 扇区内，取 $q=\lceil C_2\sqrt\beta\rceil+2$ 即得 $\beta^{-C}e^{-C\sqrt\beta}$ 的下界。因 $\|\phi\|_\infty\le C\beta^{D/4}$（由 $\|T\|_{2\to\infty}$），各好扇区内的 $\phi$ 积分至少为负幂量级。由 $\lambda^q\phi=PT^q\phi$ 且 $\lambda\le1$，有

$$
 \inf_{x\in G_\rho}\phi(x)\ge \beta^{-C}e^{-C\rho\sqrt\beta},
 \qquad \inf_{B\ {\rm flat}}\phi(B)\ge \beta^{-C}e^{-C\sqrt\beta}.
 \tag{WT9}
$$

**端片传入向量。** 令 $v_j=K_j(B,\cdot)$，$j\ge1$。$\|v_1\|_2\le C\beta^{D/4}$，$\|v_j\|_2\ge\lambda^j\phi(B)$。对任一固定 $0<a<r_0$，$v_j$ 在低于 $a$ 的谱空间的相对范数至多
$C\beta^C e^{C\sqrt\beta}a^{j-1}/\lambda^j$，故对 $j\gg\sqrt\beta$ 指数小于 $e^{-cj}$。结合（WT7），得到

$$
 \|1_{\{d(\cdot,\mathscr Z)\ge\eta\}}v_j\|_2
 \le C_\eta e^{-c_\eta\sqrt\beta}\|v_j\|_2
 \qquad(j\gg\sqrt\beta).
 \tag{WT10}
$$

对每个固定 $\rho$ 可重取 $a$ 使（WT7）适用于 $\rho$，且 $a\ge r_0/2$。在此高谱子空间上，单位向量可写成 $Tg$，$\|g\|\le 2/r_0$。于是 $v_j/\|v_j\|$ 在 $G_\rho$ 内有统一正的平方质量，用的 $M_0$ 可固定不变。并且 $\|v_{j-1}\|_2/\|v_j\|_2\le C$，由 $j-1$ 时的高谱占比即得。所以 $\|v_j\|_\infty\le C\beta^{D/4}\|v_j\|_2$。$v_j$ 非负，由（WT9）最终得到
$$
 \langle v_j,\phi\rangle/\|v_j\|_2
 \ge \beta^{-C}e^{-C\rho\sqrt\beta}
 \quad(j\gg\sqrt\beta).
 \tag{WT11}
$$
对数除以 $\sqrt\beta$ 后下极限至少为 $-C\rho$，再令 $\rho\downarrow0$ 得零。没有把这个估计误读为统一正下界。

## WT.5　归一化和响应权

端片相同时，第 $j$ 层落在 $F=\{d(\cdot,\mathscr Z)\ge\eta\}$ 的概率为 $\langle1_F v_j,v_{n-j}\rangle/K_n(B,B)$。用（WT10）估计分子。分母由正半定谱展开及（WT11）满足

$$
 K_n(B,B)\ge \lambda^n\phi(B)^2
 =\langle v_j,\phi\rangle\langle v_{n-j},\phi\rangle
 \ge e^{-o(\sqrt\beta)}\|v_j\|_2\|v_{n-j}\|_2 .
$$

这里 $j,n-j\ge\epsilon n$，所有估计统一。由此得（WT1）。

两端任意平坦时，考虑 $T_s=e^{s1_F/2}Te^{s1_F/2}$，固定充分小的 $s>0$。由（WT4）的局部化证明，$\limsup\|T_s\|\le r_0$。在 $d<\eta$ 取与 $F$ 不交的小邻域，在 $d\ge\eta$ 取局部上界乘 $e^s$，由（WT6）及紧性仍小于 $r_0$。掩码不连续不影响平方分割或正核上界。含占用指数的未归一核至多 $C_s\beta^{D/2}\|T_s\|^{n-2}$，忽略端点处不小于一的额外乘数。分母取 $q=\lceil C_2\sqrt\beta\rceil+2$，在距两端各 $q$ 处都限制到 $G_\rho$，用（WT8）任意平坦起点版及正半定性得

$$
 K_n(B,B')\ge \beta^{-C}e^{-C\sqrt\beta}
 \langle1_{G_\rho},PT^{n-2q}1_{G_\rho}\rangle
 \ge \beta^{-C'}e^{-C'\sqrt\beta}\lambda^{n-2q}.
$$

于是 Markov 上界的对数至多 $-s\delta n+o(n)+O(\sqrt\beta+\log\beta)$，给出（WT2）。

最后对（WT1）的内区最大距离或（WT2）的计数作 Lipschitz 截断。前者用 $\max_j d(x_j,\mathscr Z)$ 从 $\eta/2$ 到 $\eta$ 的线性截断，后者以同一距离截断的时间均值再从 $\delta/2$ 到 $\delta$ 截断。梯度范数均有与 $m$ 无关的上界，支撑概率分别至多 $Cn e^{-c\sqrt\beta}$ 和 $Ce^{-cn}$。用
$$
 E\chi^2|h|^2\le2E\chi^2|fG_b|+4E|d\chi|^2f^2
$$
和前稿（V1）、（V3）、（V11），乘（436）的系数，最多损失 $C\beta^4(mV)^{14}$。故 WT.1 中陈述的响应权结论成立。

**尚余的问题。** （WT1）没有给出 $O(\beta^{-1/2})$ 全柱平行标架，不能直接代入（HF12）。近中心的非交换常模只把磁作用抬升到振幅四次方，故小磁作用本身也不给出这个标度。增长空间、不同端片的根处概率及缩小角窗都需另作估计。

## WT.6　立方空间增长时的尺度障碍

这是（WT5）**局部二次模型**的直接后果，先对每个固定 $N$ 取弱耦合极限，未在（WT4）交换两重极限。令 $N_i=N$，$S_N$ 为（WT5）的 $S$。对所有扭角一致有

$$
 S_N(\alpha)-S_N(0)
 =\frac{1}{2\pi^2 N}\sum_{l\in\mathbb Z^3\setminus\{0\}}
 \frac{1-\cos(l\cdot\alpha)}{|l|^4}\,[1+o(1)] .
 \tag{WT12}
$$

方括号可理解为整和的相对误差，在中心处两边恒为零。事实上，三环面函数 $f(k)=g(\sum_i[2-2\cos k_i])$ 在零点外光滑，近零为 $|k|/2+R(k)$，$|\partial^j R(k)|\le C_j |k|^{3-j}$ 至四阶。这由写成 $k=r\omega$ 后 $f(r\omega)=r(1/2+r^2 b(r,\omega))$、$b$ 光滑得到。故分布意义下 $\Delta^2 f=-4\pi\delta_0+L^1$，使用 $\Delta |k|=2/|k|$ 与 $\Delta(1/|k|)=-4\pi\delta_0$，余项四阶可积且小球的边界项趋零。其归一 Fourier 系数 $\widehat f(j)=-1/(2\pi^2|j|^4)+o(|j|^{-4})$。级数绝对收敛，求和网格只保留 $j=Nl$，即得（WT12）。各非零 $l$ 的系数相对误差由 $|j|\ge N$ 的一致上确界控制，乘数 $1-\cos(l\cdot\alpha)\ge0$，故缩角下仍成立。

和式与 $d(\alpha,2\pi\mathbb Z^3)$ 同阶。小距离 $a$ 时在 $|l|=1/a$ 分壳，用 $1-\cos(l\cdot\alpha)\le C\min(1,a^2|l|^2)$ 得上界。下界在 $|l|\le1/a$ 上用 $1-\cos(l\cdot\alpha)\ge c(l\cdot\alpha)^2$（将 $\alpha$ 换成最近代表），以置换和符号对称得到 $c'a^2\sum_{0<|l|\le1/a}|l|^{-2}\gtrsim a$。离零的角度由紧性处理。因此非中心固定角的局部对数惩罚本身就按 $1/N$ 衰减。
