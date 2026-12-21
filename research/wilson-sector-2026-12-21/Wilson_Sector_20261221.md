# 三条 Cartan 方向、中心选择与 Wilson 转移的隧穿指数

2026-12-21 · WS525–WS556 · **PROVED-DRAFT / CONDITIONAL** · 需要独立复核

**扩盒支的入口。** [SQ（548）、（556）](Sector_quotient.md) 直接使用原（70）、（253）的假设。即使把两张远端片的共同中心号抹去，且只解群平均后的连续性方程，较早的窗口上仍然有原对数增益的费用下界。这一部分不借用下述固定空间估计。

**固定空间的结论。** 在三个空间周期固定的原 Wilson 核上，给出非平凡中心字符相对于真空的**对数级**分裂率（536）。同一个距离决定了任意两张平坦端片的长桥主要经过哪个中心（532）。相同端片的竞争集合恰是某个整圈的迹为零（535）。不同端片也可在唯一最小中心有固定余量时排除得分下界（539）。没有把这些常数当作空间体积一致的界。真空扇区内的激发、跨电通量扇区的分裂和（522）的构型谱是不同问题。

## 1　固定格型和量纲

空间 $N_1\times N_2\times N_3$ 周期，各 $N_i\ge4$ 固定。以 $V_s=\prod_i N_i$，$M=SU(2)^{3V_s}$，$D=9V_s$。每条边用单位三球度量，$dx$ 为积概率 Haar。令 $h=\beta^{-1/2}$，本轮 $h$ 不表示前稿的响应。沿用 [WT3–6](../wilson-ward-2026-12-21/Ward_toron.md)，
$$
 \begin{gathered}
 A(x)=\sum_{p\ {\rm magnetic}}(1-\operatorname{Tr}P_p(x)/2),
 \qquad k_h(x,y)=Z_h^{-1}\exp[-|x-y|_{\rm chord}^2/(2h^2)],\\
 T=e^{-A/(2h^2)}k_h e^{-A/(2h^2)},\quad
 T\phi=\lambda\phi,\qquad \widehat T=T/\lambda,\qquad
 H_n=P\widehat T^n .
 \end{gathered}\tag{525}
$$
$Z_h$ 使 $k_h1=1$，$\phi>0$、$\|\phi\|_2=1$。$P$ 为顶点规范平均，与 $T$ 对易。$T$ 正半定，严格正核保证首函数规范和中心不变。$H_n$ 的核以 $dx$ 为参照，不含端点首函数除数。中途的规范不变限制与 $P$ 对易。用 $T$ 处理路径并在最后平均可精确还原原来逐带积分时间边的物理核。

平坦集 $\mathcal F=\{A=0\}$。平坦片 $B$ 的三个定基点整圈可同时写为 $\exp(I\theta_i)$，$|I|=1$，$\theta\in(\mathbb R/2\pi\mathbb Z)^3$，同时反号等价。角 $a\in\{0,\pi\}^3$ 对应中心轨道 $\mathscr Z_a$。写
$$
 \begin{aligned}
 G_{ii}&=V_s/N_i^2,\qquad G_{ij}=0\quad(i\ne j),\\
 S(\alpha)&=\sum_{0\le k_i<N_i}
 \operatorname{arsinh}\left(\tfrac12
 \sqrt{\textstyle\sum_i[2-2\cos((2\pi k_i+\alpha_i)/N_i)]}\right),\\
 r_0&=e^{-6S(0)},\qquad R(B)=e^{-2S(0)-4S(2\theta)},\\
 V(\theta)&=\log(r_0/R(B))=4[S(2\theta)-S(0)],\\
 d_a(B)&=\inf_{\theta\rightsquigarrow a}\int\sqrt{2V(\vartheta)}\,|d\vartheta|_G,
 \qquad d_*(B)=\min_a d_a(B).
 \end{aligned}\tag{526}
$$
角路径取环面上的分段光滑路径。$R$ 是平坦片处每个正硬振子首值的乘积，$\lambda\to r_0$。这些由（WT4–6）得到。特别注意度量取基本表示的角，势用伴随表示扭角 $2\theta$。$V$ 在非中心光滑、非负、以 $\pi$ 为周期、分别偶，零点恰为八个中心。在中心附近 $V\asymp|\theta-a|$，由零动量项的线性尖点及其余项的光滑偶性可见。距离诱导原拓扑，靠近中心的径向距离与欧氏距离的 $3/2$ 次方可比。由紧性及长度空间的中点构造存在极小线。具体地，从近极小线取长度中点的极限，再对两半递归，在二进参数上得到等距线段，按完备性延拓。远离退化点的任一小段是光滑正度量的测地线。

在非中心平坦片附近，$\mathcal F$ 为光滑子流形。固定树后挑选一条非中心整圈。它的虚部单位化给出公共轴，另两条整圈在该圆群内，角度可局部光滑提取。所有余边由环绕字和树规恢复。故维数为 $3(V_s-1)+2+3=3V_s+2$，与（WT5）逐 Fourier 模计算的磁 Hessian 核维相同。由于 $A$ 在平坦集为零，该核就是切空间。常值代表 $B_{x,i}=\exp(I\theta_i/N_i)$ 的角导数正交于全部变规方向，原因是与任意顶点差的配对沿整圈望远镜。内积正是 $G$。故在正则平坦片上，角函数的水平梯度范数等于 $G$ 的对偶范数。

## 2　有倾斜的原格核上界

给定实光滑 $F:M\to\mathbb R$，在每个平坦点 $dF$ 消去磁 Hessian 的正空间。对闭集 $E$，有
$$
 \limsup_{h\downarrow0}
 \|1_E e^{F/h}\widehat T e^{-F/h}1_E\|_{2\to2}
 \le\max_{x\in E\cap\mathcal F}
       \exp[-V(x)+|dF(x)|^2/2] .
 \tag{527}
$$
空集取零。这里需要一般算子范数，因为共轭核通常不对称。

证明。全域上由光滑 Lipschitz 和（WT3）有核上界 $C_F h^{-D}e^{-c d(x,y)^2/h^2}$。对固定平滑平方分割 $\sum\chi_i^2=1$，局部化误差由该核乘 $\frac12\sum(\chi_i(x)-\chi_i(y))^2$ 控制，Schur 界 $O_F(h^2)$，常数允许依赖分割。局部算子和用两个不同输入的范数及 Cauchy 控制，只有最大局部范数。非平坦点在固定小邻域有额外 $e^{-c/h^2}$。在任意平坦点的法坐标 $(y,u)$，$y$ 为硬正块、$u$ 为核。逐渐缩小固定邻域，给定小 $\eta>0$ 有
$$
 A(y,u)\ge(1-\eta)\langle y-b(u),H_+(y-b(u))\rangle/2,\qquad
 F(x)-F(x')=p\cdot(u-u')+O(\eta |(y,u)-(y',u')|).
$$
第一式由硬向极小点、Taylor 和 $A\ge0$，$H_+$ 为原点硬块。第二式中的 $|p|=|dF|$。将余差除以 $h$ 用 Young 界为 $O(\eta)+O(\eta)|\Delta|^2/h^2$。电面弦距度量、Haar 半密度及归一化带来 $1+O(\eta)+o_h(1)$ 因子及精度 $(1-O(\eta))/h^2$ 的归一高斯卷积。对每一对 $u,u'$，按（WT4）对硬卷积作正半定 Cauchy，分别平移两端到 $b(u)$ 和 $b(u')$，两硬块范数几何平均趋于 $R(x)$（此处 $x$ 指图心）。剩余软卷积乘 $e^{p\cdot(u-u')/h}$，其 $L^1$ 范数是 $\exp(|p|^2/(2(1-O(\eta))))$。先作有限覆盖及 $h\downarrow0$，再令 $\eta\downarrow0$ 即证。图心均可取在 $E$ 内。没有把未归一化的势损失或整片体积因子重复乘进指数。

**构造权。** 对 $d=d_a$ 或 $d_*$ 和任意 $\delta>0$，可取规范不变的 $F$，在平坦集上一致逼近 $d$ 到 $\delta$，每条中心轨道的某个整邻域上分别为常数，并在平坦集的非中心部分满足
$$
 |dF|^2/2\le (1-\eta_0)V,\qquad \eta_0>0 .
 \tag{528}
$$
先在角环面对距离作周期光滑卷积，核取偶，保留同时反号不变性。沿任意单位 $G$ 方向的差商受局部 $\sqrt{2V}$ 的上确界控制，故平滑梯度满足相同局部界。为避免在八个退化点失去相对精度，先选小宽度 $\zeta$，在八个值 $d(a)$ 周围用一个实变量的光滑函数把近似值压平。可令该函数导数在 $[0,1]$，在各值的 $2\zeta$ 邻域为零，在 $3\zeta$ 邻域外为一，函数与恒等映射差至多 $48\zeta$。因此在固定中心小球内梯度恰为零。在其补集先按小固定比例缩短整个函数，再选充分小卷积半径，由 $V$ 正下界及一致连续性得（528），总逼近误差可任意小。沿正则平坦子流形的法纤维作常数延拓，在中心附近直接取相同常数。在重叠处选在平坦限制已为常数的区域，用平方分割拼接。各延拓在平坦点值及一阶导相同。截断后按规范群平均，不改变平坦点的值及水平导数。这样得到（527）所需的全域权。对 $d_*$ 可使八个常数均为零，平移常数时先预留误差。

## 3　消去长时间误差的方式

记 $B_F=e^{F/h}\widehat T e^{-F/h}$，选择八个不交的固定小开管 $U_a$，闭包位于 $F$ 的常值区。设 $E=M\setminus\bigcup U_a$。由（527）–（528）及紧性，
$$
 \|1_E B_F1_E\|\le q_F<1,\qquad
 \|B_F\|\le C_F,\qquad
 \|B_F^n\|\le C'_F(1+n)^{16} .
 \tag{529}
$$
第三个界不能由第二个界取幂。为证明它，将积分限制在任意允许集合，由 $E$ 和若干管组成。用允许管数归纳。零管情形由第一界。其余情况，将至少进管一次的路径按**首次进管的标签、首次进入时间和最后一次访问该标签的时间**分拆。首次进入前只在 $E$，最后离开后少了一个允许标签。两端跨集一步的范数至多 $C_F$，缺段按单位算。两次访问同标签之间两端权相消，剩余非负核受 $\widehat T^\ell$ 逐点控制，范数至多一，$\ell=0$ 同样成立。每次至多多出八倍和 $(n+1)^2$，归纳给出第三界。归纳只用不随时间变的允许集合。正核的逐点支配对 $L^2$ 范数也成立。

取逼近 $d_*$ 的权。在八管内 $F=0$，在管外用加权首函数方程与 $q_F<1$ 吸收，得到
$$
 \|e^{F/h}\phi\|\le C_F,\qquad
 \|e^{F/h}\phi\|_\infty\le C_F h^{-D/2}.
 \tag{530}
$$
第二界由加权核的单行高斯上界得到。因而对任意固定闭集 $A_0\subset M$，
$$
 \limsup h\log\|1_{A_0}\phi\|_2\le
 -\inf_{A_0\cap\mathcal F}d_* .
$$
确实在平坦集附近用连续性和（530），远离平坦集用首函数方程的 $e^{-c/h^2}$。同理可作逐点上界。配合 [SL3](Sector_path.md) 得平坦片上一致的
$$
 h\log\phi(B)=-d_*(B)+o(1).
 \tag{531}
$$
## 4　真实桥的中心选择

设 $nh\to\infty$、$h\log n\to0$。两端平坦，可随参数变。令
$C_a=d_a(B_L)+d_a(B_R)$、$C_*=\min_a C_a$。则一致有
$$
 \boxed{\qquad h\log H_n(B_L,B_R)=-C_*+o(1).\qquad}
 \tag{532}
$$
给定最小中心的竞争者，若 $C_a\ge C_*+\Delta$，$\Delta>0$ 固定，则桥在任意时间访问 $\mathscr Z_a$ 的充分小固定管的概率至多 $\exp[-\Delta/(2h)]$（充分小 $h$）。这里的管半径允许依赖 $\Delta$。

证明。下界由 [SL2](Sector_path.md)。上界给定 $\delta>0$，为每个 $d_a$ 构造（528）的 $F_a$，选一批更小的管，使所有权在每管常值。若路径在时间 $j$ 访问第 $a$ 管，先对两段各作一次加权。长度 $j\ge1$ 的左段在该管的行 $L^2$ 范数至多
$C_\delta h^{-D/2}(1+j)^{16}\exp[-(d_a(B_L)-2\delta)/h]$，
因为（529）及加权第一步的行范数界。右段相同，按对称性从右端出发。若访问发生在端点，另一段改取逐点核界，两端各付一个行范数，且该端点的 $d_a\le2\delta$。对 $n+1$ 个可能访问时间求和。未访问任何管的路径以（527）中 $F=0$ 的禁区压缩，代价至多 $C_\delta h^{-D}q_\delta^{n-2}$，其 $h$ 倍对数趋于 $-\infty$。这些上界在最后作规范平均仍成立。先令 $h\to0$，再令 $\delta\downarrow0$。固定小 $\delta$ 即得上面的竞争者概率界。

对任一中心 $a$，取**固定**小管 $U_a$，使其闭包中的平坦点都有 $d_a=d_*$。设 $w_a=1_{U_a}\phi$。在同一时间限制下有
$$
 \boxed{\qquad h\log(\widehat T^n w_a)(B)=-d_a(B)+o(1)\qquad}
 \tag{533}
$$
在平坦 $B$ 上一致。这里不要求 $U_a$ 落在变动的平滑权的常值区。（529）用了另一批按 $\delta$ 选的小管。事实上，逼近 $d_a$ 与 $d_*$ 的权在 $U_a$ 内的平坦点相差至多 $2\delta$，故由连续性、（530）及离开平坦集的超指数尾有 $\|e^{F_a/h}w_a\|\le C_\delta e^{3\delta/h}$。用（529）及加权行界即得上界。下界取（SL1）所用中心球 $U=B(C,c h)$。由（SL11）对固定管的估计及正谱，
$\|\widehat T^{n-p}w_a-w_a\|^2\le(n-p)\langle w_a,(1-\widehat T)w_a\rangle\le n C e^{-c/h}$。
因此 $1_U$ 与该非负向量的配对仍有（SL10）的多项式下界。接上（SL1）即可。这种分段证明避免了用整片算子范数的绝对误差去除指数小的端行。

**哪些中心最近。** 角度各按 $2\pi$ 计。取每一轴距离 $\theta_i$ 最近的 $0$ 或 $\pi$，并允许等距时的两种选择。所有这样得到的中心恰是 $d_a$ 的最小者。若某一轴的端角与墙 $\theta_i=\pi/2\bmod\pi$ 相距至少固定 $\zeta>0$，那么选错该轴的中心满足
$$
 d_a(\theta)\ge d_*(\theta)+c_\zeta,\qquad c_\zeta>0 .
 \tag{534}
$$
证明如下。每一面墙的反射是角度度量的等距变换。取一条从错误中心出发的极小线，必在内点碰到该轴的一面墙。该处度量光滑且正，极小线必横穿。否则由反射和测地线初值唯一性会沿这面墙延续，墙是闭的并避开全部中心，不可能从中心到达。把碰墙前的路径反射，得到从翻号中心出发的等长折线。在碰墙处有非零折角，局部可严格缩短。因此选错的中心不可能最近。在墙上两种选择由反射对称等价。取紧集即得一致余量。

用 [FO1–FO9](../wilson-feedback-2026-12-21/Feedback_odd.md) 的同端时间窗和记号，$p_a$ 为扇区概率模型。定义中 $a_s=(\widehat T^{j_0}w_s)(B)/(b_*\phi(B))$ 为未近似的投影系数，$b_*=\|w_s\|^2$ 对各标签相同（等半径管）。由（531）、（533）及（FO9）得到
$$
 h\log p_a=-2(d_a-d_*)+o(1),\qquad
 \boxed{\quad
 \operatorname{dist}(\theta_i,\pi/2+\pi\mathbb Z)\ge\zeta
 \ \Longrightarrow\ 
 \sum_{a:\ a_i\ {\rm 选错}} p_a\le C e^{-c_\zeta/h}.
 \quad}\tag{535}
$$
前式针对 $p_a$ 本身，不能先把原桥的加性近似误差除以稀有标签概率。对真实错号管访问概率直接用（532）后的估计。若所有轴离墙，则（FO2）的标签得分方差指数小，因每项未居中系数至多 $C\beta|v|$，主标签居中后仅剩错号概率量级。于是与（V3）及 $d_m>0$ 冲突。三条候选 Cartan 速度的作用只可能在竞争区保持，参见 [SD](Sector_degree.md)。

## 5　从穿墙费用到字符首值的分裂率

令 $\chi$ 为非平凡中心字符，$I_\chi=\{i:\chi(\pi e_i)=-1\}$，$\lambda_\chi$ 为物理转移在该字符内的首值。记
$$
 \mathcal A_i=\sqrt{G_{ii}}\int_0^\pi\sqrt{2V(t e_i)}\,dt,\qquad
 \mathcal A_\chi=\min_{i\in I_\chi}\mathcal A_i .
$$
在每个固定空间格型上，
$$
 \boxed{\quad
 \lim_{\beta\to\infty}
 -\frac1{\sqrt\beta}\log(1-\lambda_\chi/\lambda)
 =\mathcal A_\chi .
 \quad}\tag{536}
$$
这是对数等价，无前因子、次主指数或体积一致余项声明。

**距离校准。** 固定 $\theta_i$ 后，（WT5）的正 Laplace 混合中，其余两轴的离散热迹在零扭角时最大。乘积在势差中带负号，故 $V(\theta)\ge V(\theta_i e_i)$。于是连接中心并改变第 $i$ 个号，任何线的费用至少为 $\mathcal A_i$，仅改变该号时直轴路径取等。任一平坦片若第 $i$ 条整圈实部为零，则 $d_*\ge\mathcal A_i/2$。这也说明不能在多轴合作时以较便宜的方式绕过指定墙。

**分裂的上界。** 取从同一基点出的三条直整圈 $L_i(x)$。置 $s(x)=\prod_{i\in I_\chi}\operatorname{sign}\Re L_i(x)$，零测集任意约定。$s\phi$ 为单位规范不变向量，属于字符 $\chi$。首态变换给出
$$
 1-\lambda_\chi/\lambda
 \le \tfrac12\iint\widehat T(x,y)\phi(x)\phi(y)
            |s(x)-s(y)|^2\,dx\,dy .
$$
若 $d(x,y)\ge r$，固定 $r>0$，由电核支付 $O_r(e^{-c_r/h^2})$。否则符号不同时，$x$ 必在某个 $|\Re L_i|\le C r$ 的带上。以 $\int\widehat T(x,y)\phi(y)\,dy=\phi(x)$ 积掉 $y$，得到该带首态平方质量乘二。用（530）后的闭集界，再令 $r\downarrow0$，得到对数上界 $-\mathcal A_\chi$。

**分裂的下界。** 取达到最小的轴 $i$，两中心片分别为单位片和 $i$ 轴翻号的中心片。由 [FT13、FT15](../wilson-feedback-2026-12-21/Feedback_toron.md)，实单位首态 $\phi_\chi$ 选好符号后，正部在第一片的 $c h$ 小球、负部在第二片的 $c h$ 小球上的积分均至少 $c' h^D$。这是（SL10）及 $L^2$ 指数小误差的直接后果。用（SL1）的同一 $p=\lceil T_\delta/h\rceil$，正负部均按非负函数记，则
$$
 \begin{aligned}
 p(1-\lambda_\chi/\lambda)
 &\ge 1-(\lambda_\chi/\lambda)^p\\
 &\ge4\langle\phi_\chi^+,\widehat T^p\phi_\chi^-\rangle
 \ge c h^{2D}\exp[-(\mathcal A_\chi+\delta)/h].
 \end{aligned}
$$
第二步比较 $|\phi_\chi|$ 与 $\phi_\chi$ 的 Rayleigh 商。消去多项式并令 $\delta\downarrow0$ 得（536）。故物理转移的最慢非平凡中心模式的时间尺度之 $h$ 倍对数趋于 $\max_i\mathcal A_i$。这是中心电通量的长时间尺度，不是把它当成真空胶球隙。

## 6　立方格的顺序极限

取 $N_i=N$。仅在（536）先取完固定 $N$ 的 $\beta\to\infty$ 后，再让 $N\to\infty$。由（WT12）的角度一致估计，
$$
 \begin{aligned}
 \mathcal A_\infty&=\lim_{N\to\infty}\mathcal A_i
 =\frac2\pi\int_0^\pi\sqrt{D(t)}\,dt,\\
 D(t)&=\sum_{l\in\mathbb Z^3\setminus0}
       \frac{1-\cos(2l_1 t)}{|l|^4}\\
 &=2\pi t(\pi-t)
 +4\pi^2\sum_{n\ge1}\frac{1-\cos(2nt)}{n}
       \sum_{p\in\mathbb Z^2\setminus0}|p| K_1(2\pi n|p|).
 \end{aligned}\tag{537}
$$
最后一行可直接把 $(n^2+|l_\perp|^2)^{-2}$ 写成 $\int_0^\infty s e^{-s(n^2+|l_\perp|^2)}ds$，对两个横向格坐标作高斯 Poisson 求和。零频给 $\pi/n^2$，其余用 $K_1(x)=\int_0^\infty e^{-x\cosh u}\cosh u\,du$，取正负 $n$ 两份。第一项用普通二次 Fourier 级数。数值见 [verify_wilson_sector.py](verify_wilson_sector.py)，
$$
 \mathcal A_\infty\simeq6.2318622774,\qquad
 2\mathcal A_\infty\simeq12.4637245548.
$$
在 $\beta=4/g^2$ 的 SU(2) 约定下指数系数相应为 $2\mathcal A_\infty/g$。这与 [van Baal 图 2](https://cds.cern.ch/record/190851/files/198809404.pdf#page=23) 的小体积物理计算吻合。另见 [van Baal 式 (17)–(18)](https://www.lorentz.leidenuniv.nl/research/vanbaal/DECEASED/HOME/JOUR/NPB264_548.pdf) 在重整化耦合下的表述。这里 $g$ 表示格点裸耦合，仅比较主系数。该核对没有交换两极限，也没有计算物理前因子。
## 7　不同平坦端片，唯一最小中心时的排除

沿用（532），取 $n=3m$，$m/(\sqrt\beta\log(2+\beta))\to\infty$，$\log m=o(\sqrt\beta)$。令 $L_*=\min(\sqrt\beta,m\beta^{-1/3})$。设有唯一最小中心 $a$，即
$$
 C_b\ge C_a+\Delta \qquad (b\ne a)
 \tag{538}
$$
其中 $\Delta>0$ 固定。$b$ 在此式是中心标签。两端可以不同，各自最近的中心也不要求相同。$v=(v_L,v_R)$ 为端点速度，允许离开平坦集。若 $d_m(v)$ 为观察第 $m,2m$ 片的中心化端点得分平方，则
$$
 \boxed{\qquad d_m(v)\le C e^{-cL_*}|v|^2.\qquad}\tag{539}
$$
因此在 [V3](../wilson-schur-2026-12-21/Schur_finite.md) 的指定条件及 $d_m>0$ 下，这类端点不能保留。证明要解决端点配分函数可能比两端首函数乘积指数小的问题。

**删掉竞争者。** 取充分小的固定 $r$，令 $\Omega$ 为删去其他七个半径 $r$ 的中心管后的区域。若某端片属于其他中心 $b$，由三角不等式有 $C_b\le C_a$。故由紧性，（538）保证两端到这七个轨道有一致正距离，可使两端都在 $\Omega$ 内部。由（532）后的访问上界，原桥离开 $\Omega$ 的概率至多 $e^{-c/h}$。在固定端点对处求导时保持这个集合固定。

**单个中心的压缩。** 在物理空间令 $T_\Omega=1_\Omega PT1_\Omega$，只看 $\Omega$ 上的核。设首对为 $\lambda_\Omega,\phi_\Omega$，首函数取正且归一。则
$$
 0\le\lambda-\lambda_\Omega\le C e^{-c/h},\qquad
 \lambda_2(T_\Omega)\le\lambda_\Omega-c\beta^{-1/3}.
$$
用第 $a$ 管内的 $w_a$ 作试探给第一式，见（SL11）。若有两个近首向量，取组合与 $w_a$ 正交。它自动与其余七个小管截断正交，延零后由（FT13）在原八个首态上的投影至多指数小，故由（FT1）得到第二式。相同分解说明 $\phi_\Omega$ 以 $L^2$ 指数精度等于 $w_a/\|w_a\|$。正性排除了负号。该比较没有将不同端的原核分母直接替换掉。

**首行恢复。** 对 $B=B_L,B_R$，有
$$
 \phi_\Omega(B)\ge e^{-C/h},\qquad
 \|T_\Omega^j(B,\cdot)\|_2\le
 \beta^C\lambda_\Omega^j\phi_\Omega(B)
 \quad(j\ge C\sqrt\beta\log(2+\beta)).
$$
这里和本节其余公式中的幂 $T_\Omega^j$ 在每个中间片都限制在 $\Omega$。给出恢复过程，以免把（FT14）用于没有验证的边界。

1. 先使 $r$ 进一步缩小。从两端各自的角度到 $a$，在三环面上可避开其余七个点，且对允许的起角可统一控制距离余量与路径长度。确实角度集合紧，逐点选折线，取有限邻域再接短段。提升到常值片后仍与七条轨道保持正距离。用（WT8）的 $O(h^{-1})$ 个 $h$ 球，从 $B$ 接到第 $a$ 个中心核 $E_a$ 的任意点。末尾从中心接到 $E_a$ 用其树规低作用路径，长度 $O(\beta^{-1/3})$，可在中心附近补足步数。规范平均只损失多项式。由（FT11）、（FT15）和 $\phi_\Omega$ 的 $L^2$ 比较，$\int_{E_a}\phi_\Omega$ 至少为 $\beta$ 的负幂。故得第一个下界。
2. 令 $\epsilon=\beta^{-1/3}$，对 $C_1\epsilon\le t\le t_0\ll r$，在 $\Omega$ 内的 $d_0\le t,\ \beta A\le M_0$ 上同样有 $\phi_\Omega\ge \beta^{-C}e^{-Ct/h}$。这是（FT16）的同号连接，全部节点都可在距第 $a$ 轨道 $O(t)$ 内，先取 $t_0$ 小。最后一级 $t\le2C_1\epsilon$ 时，用（FT10）的局部球路径直接给 $\phi_\Omega\ge c/\sqrt{\omega_\beta}$，因为这些压缩球全部在 $\Omega$。可增大固定的 $E_a$ 常数以覆盖最后一级。
3. 对行 $v_j=T_\Omega^j(B,\cdot)$，令 $p_j=\lambda_\Omega^j\phi_\Omega(B)/\|v_j\|$。它单调不减，第一步至少 $\beta^{-C}e^{-C/h}$。按 $t=2^{-i}t_0$ 递减到 $[C_1\epsilon,2C_1\epsilon)$。若 $p_j\ge\beta^{-C_2}e^{-2C_3t/h}$，多走 $l=\lceil C_4/h\rceil$ 或 $l-1$ 步后低于 $r_0-\delta t$ 的相对质量范数至多 $p_j^{-1}e^{-c\delta t(l-1)}$。取 $\delta$ 小，$C_1$、$C_4$ 依次大。高谱向量延零用（FT6）控制 $d_0>t$，一次端点磁因子控制 $\beta A>M_0$，各自平方质量可压到 $1/16$。因此新归一行在第 2 步集合内有固定正质量。前一步的高谱比例及单步行核上界使新归一行的上确界至多 $C\beta^{D/4}$。由非负性及第 2 步，$p_{j+l}\ge\beta^{-C_2}e^{-C_3t/h}$，最后一级直接得到多项式下界。所用 $C_2,C_3$ 先覆盖起始点及第 2 步固定常数，再选 $C_4$。这就是（FT14）的逐级恢复，但所需低作用连接均已限制在单中心域。

**端点得分。** 在压缩桥内，写归一端行
$W_j=T_\Omega^j(B,\cdot)/(\lambda_\Omega^j\phi_\Omega(B))$，$W'_j$ 只微分分子。对 $j\ge m$，先走 $\lfloor m/2\rfloor$ 步，用首行恢复与 $|W'_i|\le C\beta |v_*|W_i$，再用单中心谱隙。若端行来自左端或右端，分别取相应的 $v_*$，便有
$$
 \|W_j-\phi_\Omega\|_2+
 \frac{\|W'_j-(\partial_{v_*}\log\phi_\Omega(B))W_j\|_2}{|v_*|}
 \le C e^{-c m\epsilon}.
$$
零速度略去第二项。首态系数由首函数方程精确读出，绝对值至多 $C\beta|v_*|$。两端归一后的分母因此为 $1+O(e^{-cm\epsilon})$。对 $D=W'_m/W_m$ 与常数 $c_*=\partial_{v_*}\log\phi_\Omega(B)$，压缩桥上
$E|D-c_*|^2\le C\beta|v_*|\|W'_m-c_*W_m\|_2\|W_{2m}^{\rm opp}\|_2$，
这里 $W_{2m}^{\rm opp}$ 来自另一端。此步以边际密度消去一个分母，另一份用逐点界。两端求和并居中得到压缩桥的指数小 Fisher 界。

最后在原观测之外再揭示是否离开 $\Omega$。揭示后 Fisher 只增，其值是两类条件 Fisher 的加权和加分类概率的 Fisher。全路径未居中端点得分由首末带逐点控制在 $C\beta|v|$ 内。故坏类贡献及分类 Fisher 至多 $C\beta^2|v|^2 e^{-c/h}$，即得（539）。$m$ 的给定范围确保 $\log(m\beta)=o(L_*)$。

## 8　与（522）和主问题的关系

在 [SD](Sector_degree.md) 中仍用（FO1）的同端窗。以 $\theta$ 为两端同时变化的三维角参数，记 $\mathcal I$ 为真实得分 Fisher。取一个坐标 $i$，其余角在中心号（分别可取 $0$ 或 $\pi$）。令 $\kappa_i=\sqrt{2G_{ii}V(\pi e_i/2)}$。单个竞争面的形状为
$$
 \boxed{\quad
 \lim_{h\to0}h^2\mathcal I_{ii}(\theta_i=\pi/2+hz)
   =4\kappa_i^2\operatorname{sech}^2(2\kappa_i z).
 \quad}\tag{540}
$$
这里必须控制导数，不能把（533）的 $o(1)$ 直接微分。[SD10–18](Sector_degree.md) 用前 $O(1/h)$ 步的平坦角场插值证明局部一致半凸，由单轴极小线的显式距离与反射对称得到（540）。多面交点三个特征值都确实达到 $\Theta(\beta)$。因此 FA 中的三维余量可能真实存在。由（FO12）其得分此时可以完全由构型超低谱支撑到主阶。注意（FO12）只给下界，不排除 $G_b$ 的其他谱质量。

在这种竞争带上，取（SD5）支撑在竞争坐标中的非零速度，使用（FO12）时另保留（V11）。由（FO2）任意固定正比例、源外 $j>b+1$ 的内层得分都接近同一标签读数，故 $H_j=d_m/d_j$ 在固定正比例内区接近一。若 $Q_\tau(G_b)/d_m$ 有界，则（514）–（517）也会把该信号推到（426），与（FO12）相容。[SP](Sector_predict.md) 给出只重排重叠预测器的增益上限，保留构型预解的动态扣项是另一条路。[SW](Sector_weight.md) 说明在固定体积的中心换号插值下，可行速度可以集中到极稀少的带上。不能用普通平坦角体积替代源权。[STI](Sector_time.md) 则在时间达到真实隧穿量级时处理反向速度恢复。

**边界。** 以上隧穿和点态响应指数均依赖固定空间格型。没有证明同样的角距离控制非平坦端片的物理抽样，也没有建立增长空间中（70）所需的统一估计。固定空间热迹趋于八的窗与原无界支不同。没有求出连续真空质量间隙。
