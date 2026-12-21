# 附录 FT　固定空间 Wilson 转移的八个近首态与临界时间尺度

**PROVED-DRAFT，固定格型。** 这里只对三个空间周期 $N_i\ge4$ 各自固定、$V=N_1N_2N_3$、$\beta\to\infty$ 作估计。所有常数可依赖这三个周期。没有空间扩盒的一致性。本附录处理真实整片转移。构型上的加权 Laplacian 是另一个算子。

## FT.1　结论

沿用 [WT.2–3](../wilson-ward-2026-12-21/Ward_toron.md) 的 $M=SU(2)^{3V}$、概率 Haar 测度 $dx$、磁作用 $A=\sum(1-\Re P_p)$、$T=e^{-\beta A/2}k_\beta e^{-\beta A/2}$、规范平均 $P$。$\Re=\operatorname{Tr}/2$，单边度量是单位三球。物理算子为 $PT$ 在 $\operatorname{ran}P$ 的限制。首对 $(\lambda,\phi)$ 取 $\|\phi\|_2=1,\phi>0$。记
$$
 \epsilon=\beta^{-1/3},\qquad q=\lceil1/\epsilon\rceil,\qquad
 D=9V,\quad g=3(V-1),\quad h=6(V-1),\quad k=g+9 .
$$
$g$ 是中心规范轨道维数，$h$ 是中心磁 Hessian 正秩，$k$ 是核维数。$h$ 在本附录不表示指定源的响应。三方向截缝乘负中心号的群记为 $\mathcal C=(\mathbb Z/2)^3$。中心平坦片集 $\mathscr Z$ 有八个分离的紧轨道 $\mathscr Z_a$，以三条基本环绕的中心号标记。令 $d_0(x)=d(x,\mathscr Z)$，$r_0=e^{-6S(0)}$ 同（WT5）。

**定理。** 存在 $c,c',C>0$，充分大 $\beta$ 时，
$$
 |\lambda-r_0|\le C\epsilon,\qquad
 \operatorname{rank}\mathbf1_{[\lambda-c\epsilon,\lambda]}(PT)=8.
 \tag{FT1}
$$
每一中心字符在该谱段内各有一维，特征值 $\lambda_\chi$ 满足
$$
 0\le\lambda-\lambda_\chi\le C e^{-c'\sqrt\beta}.
 \tag{FT2}
$$
因而对中心不变且与 $\phi$ 正交的物理态，归一化时间转移每步算子范数至多 $1-c\epsilon$。其他字符扣除各自的首态后有同样上界。**不扣除其余七个中心态，不能这样界。** 结论独立于端片、时间长度和指定源。它既不提供对全部电扇区的共同真空隙，也不把 $c\epsilon$ 作为连续物理质量。

## FT.2　中心法坐标与软方向约束

在任一中心片经截缝翻号和顶点规范变换送到全单位片后，使用原边正交指数坐标 $z$。度量在原点为标准内积，积 Haar 密度相对原点是 $1+O(|z|^2)$，弦距平方与坐标差平方之比在半径 $s$ 的球内是 $1+O(s^2)$。这些估计在整条中心轨道上一致。通过空间格 Fourier 分解，磁 Hessian 是旋度平方，故
$$
 z=y+u,\quad y\in Y,\quad u=(u_{\rm grad},u_{\rm const})\in U,\qquad
 U=\ker\operatorname{Hess}_0 A,\quad Y=U^\perp .
$$
$U$ 由普通格梯度及三条常色向量组成，每个非零空间频率有两条横向极化、三个颜色。于是 $\dim Y=h,\dim U=k$。$u_{\rm grad}$ 是中心轨道切空间，常模用各轴实际均值 $v_i$ 表示，其范数平方是 $V\sum_i |v_i|^2$。

令 $H_0=\partial_y^2 A(0)>0$。隐函数定理给出唯一局部最小点 $y=b(u)$，有 $b(0)=Db(0)=0$，且
$$
 0\le a(u):=A(b(u),u)\le C|u|^4,\qquad
 H(u)=\partial_y^2 A(b(u),u)=H_0+O(|u|).
 \tag{FT3}
$$
上界用 $A(0,u)$，因在核方向各面的乘积微分为零。记
$$
 R(H)=\exp[-\operatorname{tr}\operatorname{arsinh}(\sqrt H/2)] .
$$
（WT4）给出高斯振子首值 $R(H_0)=r_0$。关键是
$$
 R(H(u))=r_0+O(|u|^2).
 \tag{FT4}
$$
确实 $R$ 在正定块的固定邻域光滑。整体同时共轭保持 $Y,U$，由最小点唯一性得 $b$ 等变，所以 $R(H(u))$ 为整体颜色旋转不变量。其一阶变分是 $U$ 上旋转不变的线性泛函，而每个色向量的旋转平均为零。逐项用 $\|H(u)-H_0\|$ 会丢掉这一相消。

下面考察距中心 $s\ll1$ 的点 $x_*$，取最近中心片为上述坐标原点。最短测地线垂直该中心轨道，故其坐标 $z_*=(y_*,u_*)$ 满足 $|z_*|=s$，$u_{*,{\rm grad}}=0$。在以 $x_*$ 为心半径 $\delta s$ 的小球上，固定充分小 $\delta>0$。

* 若 $|y_*|\ge s/2$，则由 $b=O(|u|^2)$ 和固定硬块正性，整球 $A\ge c s^2$。
* 否则存在 $i$ 使 $|v_{*,i}|\ge c_V s$。任选 $j\ne i$，取单位常模方向 $e$ 只改变 $v_j$，变化色垂直于 $v_{*,i}$。在 $y=b(u)$ 上取同一基点两个直整圈 $L_i,L_j$。其虚部为 $N_i v_i+O(|u|^2)$、$N_jv_j+O(|u|^2)$，因梯度沿圈相消，且 $Db(0)=0$。原点附近取定整体符号后这些是光滑展开，余项导数 $O(|u|)$。两虚部叉积的某一单位色投影 $F(u)$ 可选定使
$$
 \partial_e F(u)\ge c s,\qquad a(u)\ge c |F(u)|^2
 \quad (|u-u_*|\le 3\delta s).
 \tag{FT5}
$$
第一式因二次首项为 $N_iN_j v_i\times v_j$，其沿 $e$ 的导数在 $u_*$ 处长度至少 $c s$，方向可在该小球上固定。第二式用两个整圈的群交换子。它是固定 $N_iN_j$ 张共轭面乘积，故距单位的弦距至多 $C\sqrt{a(u)}$。该距离同时等于 $|L_iL_j-L_jL_i|$，即两虚部叉积长度的两倍。这个估计没有把整圈当作独立随机变量。

固定 $e^\perp$ 上的 $u'$，在上述球的一维弦段上，或取 $F=0$ 的点，或取 $|F|$ 最小的端点。由（FT5）有
$a(u'+te)\ge c s^2 |t-t_*(u')|^2$。所用常数在选定充分小的 $\delta$ 之前有一致正下界。

## FT.3　移动禁区的临界估计

对第二类小球，硬块的中心必须移到 $b(u)$ 才作比较。沿 $y$ 用 Taylor 积分，因 $|y-y_*|\le 2\delta s$ 并不保证 $|y-b(u)|$ 同样小，先处理 $|y_*|\ge 5\delta s$ 的球。这些球均有 $A\ge c_\delta s^2$，可直接用（WT3）丢弃。余下球上 $|y-b(u)|\le C\delta s$（在固定 $\delta$ 后缩短 $s$ 的范围），故
$$
 A(y,u)\ge \tfrac12\langle y-b(u),(H(u_*)-C\delta s\,I)(y-b(u))\rangle
                  +c s^2|t-t_*(u')|^2.
$$
这里 $u=u'+te$，无需改变电面核的坐标。电面部分用精度 $\beta(1-Cs^2)$ 的归一欧氏高斯卷积作上界，包含测度变换与 $z_\beta$ 的总因子至多 $1+C(s^2+\beta^{-1})$，参照 [WR3](../wilson-ward-2026-12-21/Ward_shrinking.md)。固定 $u,\widetilde u$ 时，对硬变量的交叉卷积先用其正半定性作 Cauchy。对角卷积可分别平移到 $b(u), b(\widetilde u)$。再固定两端的 $u'$，对软坐标 $t$ 的卷积重复同一步，最后剩余自由卷积范数至多 1。因归一电面精度变小，缩放后的磁势系数只会增大。于是限制到该球的范数至多
$$
 (1+C(s^2+\beta^{-1}))
 R(H(u_*)-C\delta s\,I)
 \exp[-\operatorname{arsinh}(c_1 s)].
$$
由（FT4）选小 $\delta$，再取 $s_0$ 小，可使上界为 $r_0-c_2s$，只须 $L\epsilon\le s\le s_0$，$L$ 固定充分大。第一类和直接丢弃的球也满足此界，因 $\beta s^2$ 一致发散。远离该中心邻域的集合用（WT6）的固定禁区上界。

取中心内核 $d_0\lesssim L\epsilon$ 的球，覆盖时以最近中心片为坐标原点，忽略 $a(u)$，硬块用 $H_0-C_L\epsilon I$，即得内球范数至多 $r_0+C_L\epsilon$。把上述各球用平方分割拼接。具体可对 $L\epsilon\le d_0\le s_0$ 作二进壳，每壳取半径为壳内侧半径乘 $\delta/8$ 的极大分离网，再用二倍半径帽，最内球及最外区域另留重叠。重叠度在固定格型下有界，归一化后 $\sum_\alpha|\nabla\chi_\alpha|^2\le C_\delta (L\epsilon)^{-2}$。沿最短测地线积分和（WT3）的二阶矩给算子分割误差 $C_\delta/(\beta L^2\epsilon^2)=O_\delta(\epsilon)$。各外球的半径参数与支撑上的 $d_0$ 可比，外部固定禁区另用 $d_0$ 有界。因此存在常数 $a_0,C_0>0$ 使
$$
 \boxed{\quad r_0 I-T\ \succeq\ a_0 d_0-C_0\epsilon I.\quad}
 \tag{FT6}
$$
此处 $d_0$ 表示乘法算子。没有随 $\beta$ 增长的覆盖数损失。
## FT.4　临界盒中的多步转移

$B$ 为关于一个中心片法坐标原点、半径 $L\epsilon$ 的球，$L$ 固定。记 $T_B=1_B T1_B$。盒内取新坐标 $(Y,u)=(y-b(u),u)$。Jacobian 的线性平移部分为 1，且 $\|Db\|\le C_L\epsilon$。用 $L^2$ 等距密度变换将概率 Haar 换为欧氏 Lebesgue 测度。在盒内非负核逐点满足以下夹逼
$$
 (1-C_L\epsilon)\,G_+\le T_B\le (1+C_L\epsilon)\,G_- .
 \tag{FT7}
$$
$G_\pm$ 是归一电面高斯卷积精度为 $\beta(1\pm C_L'\epsilon)$、两端分别乘 $\exp[-\beta(1\pm C_L'\epsilon)\langle Y,H_0Y\rangle/4]$ 的全空间核，随后限制两个端点在盒中。原因是平移后的坐标距离平方与弦距平方相对差 $O_L(\epsilon)$，高斯归一化及测度因子至多损失 $1+O_L(\epsilon)$；硬块 Hessian 与 $H_0$ 差 $O_L(\epsilon)$，并且 $\beta a(u)=O_L(\beta\epsilon^4)=O_L(\epsilon)$。这里只比较非负积分核，不声称两个算子在正半定序下同样排列。

全空间 $T$ 的核严格正，唯一归一正首函数因对称性是规范和中心不变的，故全空间试探也可用于物理首值。先证 $\lambda\ge r_0-C\epsilon$。取固定 $L$，在更小的 $(Y,u)$ 乘积盒中，用 $G_+$ 的硬高斯归一首态（在 $|Y|\le c\epsilon$ 截断）乘半径 $c\epsilon$ 内的软光滑非负归一试探。硬高斯截断的 $L^2$ 损失 $O(e^{-c\beta\epsilon^2})$，自由软卷积的 Rayleigh 损失由平移差平方积分至多 $C/(\beta\epsilon^2)=C\epsilon$。硬块首值恰为 $r_0$，故由（FT7）下界得结论。结合（FT6）知 $|\lambda-r_0|\le C\epsilon$，特别 $\lambda^q\asymp r_0^q$。

多步核满足
$$
 T_B^q(x,y)\le C_L\lambda^q\,\beta^{h/2}\epsilon^{-k}.
 \tag{FT8}
$$
用（FT7）上界并将中间积分扩到全空间，逐步常数乘积有界。软部为精度约 $\beta/q\asymp\epsilon^{-2}$ 的归一高斯。硬部用首尾两步的核行 $L^2$ 范数 $O(\beta^{h/4})$ 及中间 $q-2$ 步的算子范数 $r_0^{q-2}$ 即得。两端变回 $dx$ 时只有格型常数。

反方向，在同一法坐标盒中，两端满足 $|u|\le L_0\epsilon,\,|Y|\le L_0/\sqrt\beta$ 时，选 $L$ 为依赖 $L_0$ 的充分大常数，则
$$
 T_B^q(x,y)\ge c_{L_0}\lambda^q\,\beta^{h/2}\epsilon^{-k}.
 \tag{FT9}
$$
下界将中间积分限制在 $|Y|\le\epsilon,\ |u|\le L_1\epsilon$ 的乘积盒中，再取 $L>L_1+3$。软部全空间的 $q$ 步核本身至少 $c_{L_0}\epsilon^{-k}$。其条件路径是两端直线插值加 $\beta(1+C_L'\epsilon)$ 精度的离散高斯桥。后者可表示为高斯随机游走减去终点乘线性比例，最大范数平方的期望至多 $Cq/\beta$，由 $L^2$ 鞅最大值估计即得。故 $L_1$ 足够大时至少保留一半质量。

硬部在精度平方根缩放后是固定的 $h$ 维乘积高斯振子。将每步核除以 $r_0$ 再乘首函数之比 $\phi_H(Y')/\phi_H(Y)$，得到坐标独立的高斯 Markov 链。对本征值 $\ell>0$，记 $b=\sqrt{(1+\ell/2)^2-1}$，则下一点均值为上一点乘 $a=(1+\ell/2+b)^{-1}<1$，方差为 $a$。高斯首态因子在固定端点范围上下有界，$q$ 步密度在该范围有正下界。条件于两端的任一中间点的均值、方差均有统一上界，由高斯回归或直接配方可见。因此中间超出 $|Y|\le\epsilon$ 的条件概率至多 $Cq e^{-c\beta\epsilon^2}$。乘回密度及缩放单位得硬部下界 $c\beta^{h/2}r_0^q$。这说明为何不应逐步仅取固定半径的热球，否则损失会按 $q$ 指数累乘。

记
$$
 \omega_\beta=\beta^{-h/2}\epsilon^9,\qquad
 E_a=\{d(x,\mathscr Z_a)\le L_2\epsilon,\quad A(x)\le M_2/\beta\},
 \qquad E=\bigcup_a E_a .
$$
$L_2,M_2$ 是后面选定的固定大常数。对同一 $E_a$ 内任意两端，有
$$
 K_q(x,y):=(PT^q)(x,y)\ge c\,\lambda^q/\omega_\beta .
 \tag{FT10}
$$
先变规使 $x$ 到规定中心片距离至多 $L_2\epsilon$。对于 $y$，在平均 $P$ 中有至少 $c\epsilon^g$ 份额把它送到距离该中心片至多 $(L_2+1)\epsilon$ 处。确实中心轨道是紧齐性流形，推前的群 Haar 是归一轨道体积，维数 $g$，小球体积与半径的 $g$ 次方可比。变规不改变 $A$。由硬块强凸和 $a(u)\ge0$，两端 $|Y|\le C\sqrt{M_2/\beta}$。用（FT9）再按该份额积分即得，因为 $k-g=9$。

## FT.5　近首态在中心核中的 $L^1$ 质量

设 $f$ 为规范不变实函数，$\|f\|_2=1$ 且 $\langle f,Tf\rangle\ge\lambda-\epsilon$。则
$$
 \boxed{\qquad\int_E |f|\,dx\ge c\sqrt{\omega_\beta} .\qquad}
 \tag{FT11}
$$
此下界不要求 $f$ 是本征函数。由（FT6）有 $\int d_0 |f|^2\le C\epsilon$。取固定大 $L_2$ 使 $d_0\le L_2\epsilon$ 的平方质量至少 $3/4$。沿中心轨道以网距 $\epsilon$ 作有界重叠的非负平方分割，近处各 $\chi_\alpha$ 支撑于对应中心片半径 $(L_2+4)\epsilon$ 球，余下用一个远处帽 $\chi_\infty$，在 $d_0\le L_2\epsilon$ 为零。平方梯度和至多 $C_{L_2}/\epsilon^2$。例如中心网帽在距网点 $(L_2+1)\epsilon$ 内为一，至 $(L_2+4)\epsilon$ 外为零，另使远帽至 $(L_2+1)\epsilon$ 为一，最后归一化。令 $f_\alpha=\chi_\alpha f$，$B_\alpha$ 是支撑球，下列和只对近帽。则
$$
 M_*=\sum_\alpha\|f_\alpha\|^2\ge 3/4,\qquad
 \sum_\alpha\langle f_\alpha,T_{B_\alpha}f_\alpha\rangle
 \ge \lambda M_*-C_{L_2}\epsilon .
$$
第二式用（FT6）证明中的分割误差，并将远帽商以 $\lambda$ 作上界。对各压缩算子谱测度之和用 Jensen，因其正半定且 $q\epsilon=O(1)$，得到
$$
 \sum_\alpha\langle f_\alpha,T_{B_\alpha}^q f_\alpha\rangle
 \ge M_*(\lambda-C_{L_2}\epsilon/M_*)^q\ge c_{L_2}\lambda^q .
$$
这里可先将 $L_2$ 选定作网帽内半径，再在 $E$ 定义中把其半径常数增大 4 以覆盖全部支撑球。对 $A>M_2/\beta$，有
$\|1_{\{A>M_2/\beta\}}T_{B_\alpha}\|\le e^{-M_2/2}$，故在上式各项插入两个端点的 $1_E$，总误差至多 $2e^{-M_2/2}\lambda^{q-1}\sum\|f_\alpha\|^2$。选定充分大 $M_2$ 后保留至少一半下界。

对任何球 $B_\alpha$，规范平均给
$$
 \int_{B_\alpha\cap E}|f|\le C\epsilon^g \int_E |f|.
$$
确实对任意 $x$，若其某个群像落在球内，则对应的逆作用将球心这一中心片送入 $x$ 附近等半径球。该球与同一中心轨道交集的体积至多 $C\epsilon^g$，且 $E,|f|$ 规范不变。再由有界重叠，
$\sum_\alpha(\int_E |f_\alpha|)^2\le C\epsilon^g(\int_E|f|)^2$。与（FT8）合用即得（FT11）。这一步没有对 $q$ 步中途离开球的路径假设小概率，压缩幂的质量下界来自分割后的 Jensen。
## FT.6　近首窗维数和中心扇区

若 $\mathbf1_{[\lambda-\gamma\epsilon,\lambda]}(PT)$ 的秩大于 8，其中 $0<\gamma<1$ 待定，则可取实单位向量 $f$ 在此谱窗中并让 $\int_{E_a}f=0$ 对八个 $a$ 同时成立。核实自伴，故可在实空间计重数。令 $f_\pm$ 是正、负部。由（FT10）与（FT11），
$$
 \begin{aligned}
  \lambda^q-(\lambda-\gamma\epsilon)^q
   &\ge\langle |f|,PT^q|f|\rangle-\langle f,PT^qf\rangle\\
   &=4\langle f_+,PT^q f_-\rangle\\
   &\ge c\,\lambda^q\omega_\beta^{-1}\sum_a
                      \left(\int_{E_a}|f|\right)^2
    \ge c'\lambda^q .
 \end{aligned}
$$
左端至多 $q\gamma\epsilon\lambda^{q-1}$，选 $\gamma$ 足够小即矛盾。因而秩至多八。维数论证这里用到的是每核**有符号积分**为零，没有假设未知本征函数逐点不变号。

反方向需要首函数的固定禁区尾。更一般地，若 $T\psi=l\psi$、$\|\psi\|=1$、$l\ge r_0-\delta s$，其中 $C_1\epsilon\le s\le\operatorname{diam}(M)$，$C_1$ 足够大、$\delta>0$ 足够小，则
$$
 \boxed{\quad\|1_{\{d_0\ge s\}}\psi\|_2
 \le C\exp[-c\sqrt\beta\,s^{3/2}].\quad}
 \tag{FT12}
$$
取 $w=\exp[\kappa\sqrt{\beta s}(d_0-s/2)_+]$。由本征方程和对称性，
$$
 \langle w\psi,(l-T)w\psi\rangle
 =\tfrac12\iint T(x,y)(w(x)-w(y))^2\psi(x)\psi(y)\,dxdy
 \le C\kappa^2s\|w\psi\|^2 .
$$
确实 $(w(x)-w(y))^2/(w(x)w(y))=2(\cosh(\log w(x)-\log w(y))-1)$，除去 $w(x)w(y)$ 后由高斯二阶矩和 Schur 界得上式。由（FT6）左端至少为
$\int(a_0d_0-\delta s-C_0\epsilon)|w\psi|^2$。依次选 $\delta$ 小、$C_1$ 大、$\kappa$ 小，在 $d_0\ge s/2$ 一侧吸收，另一侧 $w=1$，故 $\|w\psi\|\le C$。这利用了对称化的二阶误差，直接控制一次共轭的算子范数会损失一个半次幂。

对首态 $\phi$，取固定小 $s$，八个 $d(x,\mathscr Z_a)<s$ 的邻域彼此分离。将 $\phi$ 截在各邻域，所得八个 $f_a$ 规范不变、支撑不交、平方质量均为 $1/8+O(e^{-c\sqrt\beta})$，因为 $\phi$ 在中心翻号下不变。两两非对角配对至多 $C e^{-c\beta}$，其余尾项由（FT12）控制。由 $T\phi=\lambda\phi$ 得每个对角配对与 $\lambda\|f_a\|^2$ 之差至多 $C e^{-c\sqrt\beta}$。这些向量承载 $\mathcal C$ 的正则表示，每个字符的线性组合均有 Rayleigh 商至少 $\lambda-Ce^{-c\sqrt\beta}$。结合维数上界即得（FT1）–（FT2）。

再记 $\mathcal P_{\rm top}$ 为这八维谱投影。由谱隙，
$$
 \|(1-\mathcal P_{\rm top})f_a\|^2
 \le \frac{\lambda\|f_a\|^2-\langle f_a,Tf_a\rangle}{\gamma\epsilon}
 \le C e^{-c'\sqrt\beta}.
$$
每个字符选定实首态 $\phi_\chi$ 的符号使之与对应组合内积非负，重新减小 $c'>0$ 即有
$$
 \|\phi_\chi-\textstyle\sum_a\chi(a) f_a\|_2
 \le C e^{-c'\sqrt\beta}.
 \tag{FT13}
$$
符号标签中规定全单位片所在核的字符值为一。

## FT.7　任意平坦端片的多项式恢复

设 $B$ 是平坦端片，可随 $\beta$ 改变。令 $v_j=K_j(B,\cdot)$，$j\ge1$，$K_j=PT^j$ 的核，$p_j=\langle v_j,\phi\rangle/\|v_j\|$。存在 $C_2,C_3>0$ 使
$$
 \boxed{\quad j\ge C_2\sqrt\beta\log(2+\beta)
 \ \Longrightarrow\
 \|K_j(B,\cdot)\|_2\le \beta^{C_3}\lambda^j\phi(B) .\quad}
 \tag{FT14}
$$
不假设 $B$ 位于中心。这里只约束单端传入向量，没有把相异端点的桥分母换成两个首函数的乘积。

先由（FT10）–（FT11）及中心对称性得
$$
 \inf_E\phi\ge c/\sqrt{\omega_\beta}.
 \tag{FT15}
$$
事实上每个 $E_a$ 具有相同的首态积分，代入 $\phi=\lambda^{-q}PT^q\phi$ 即得。对于 $C_1\epsilon\le s\le s_0$，置
$G_s=\{d_0\le s,\ \beta A\le M_3\}$，其中 $M_3$ 固定充分大。另有较粗下界
$$
 \inf_{G_s}\phi\ge \beta^{-C} e^{-C\sqrt\beta s}.
 \tag{FT16}
$$
用 [WT8](../wilson-ward-2026-12-21/Ward_toron.md) 的低作用连接证明。每个 $x\in G_s$ 可在对应中心扇区连接至同扇区任意 $y\in E$。以固定树规，把余边移到基本环绕的规定字只需 $O(\beta^{-1/2})$，磁作用沿途为 $O(1/\beta)$。将三条环绕去最近中心号后同时缩小对数，虚部叉积不会增加。有限个字复原后仍有同阶作用，长度 $O(s+\epsilon)$。以 $O(1+\sqrt\beta s)$ 步、半径 $c/\sqrt\beta$ 的节点球积分，每步损失固定常数，端点规范平均仅损多项式。再由（FT11）及 $\lambda\le1$ 得（FT16）。对任意平坦 $B$ 由 WT9 同样有 $\phi(B)\ge\beta^{-C}e^{-C\sqrt\beta}$，从而 $p_1\ge\beta^{-C}e^{-C\sqrt\beta}$。

采用 [WR.4](../wilson-ward-2026-12-21/Ward_shrinking.md) 的逐级恢复，细节如下。$p_j$ 单调不减。取 $s_i=2^{-i}s_0$ 至最后一个 $s_i\in[C_1\epsilon,2C_1\epsilon)$，高谱阈值为 $a_i=r_0-\delta s_i$。因（FT1）中的首值下界，增大 $C_1$ 可使 $\lambda-a_i\ge\delta s_i/2$。设 $p_j\ge\beta^{-C_4}e^{-2C_5\sqrt\beta s_i}$。走 $L=\lceil C_6\sqrt\beta\rceil$ 或 $L-1$ 步，所得归一向量低于 $a_i$ 的部分范数至多
$$
 p_j^{-1}(a_i/\lambda)^{L-1}\le e^{-c\sqrt\beta s_i}.
$$
$C_4,C_5$ 先覆盖（FT16）和初始估计，然后选 $C_6$ 大，因 $\sqrt\beta s_i\gtrsim\beta^{1/6}\gg\log\beta$。高谱单位向量在 $d_0>s_i$ 的质量由（FT6）控制，平方至多 $(\delta s_i+C_0\epsilon)/(a_0 s_i)$，可令小于 $1/16$。它在 $\beta A>M_3$ 上的范数至多 $e^{-M_3/2}/a_i$，因为可写成 $Tg$，$\|g\|\le1/a_i$。于是 $v_{j+L}/\|v_{j+L}\|$ 在 $G_{s_i}$ 内有统一正平方质量，而 $L-1$ 步的高谱占比使 $\|v_{j+L-1}\|/\|v_{j+L}\|\le C$。故归一向量的上确界至多 $C\beta^{D/4}$，以（FT16）和非负性得到 $p_{j+L}\ge\beta^{-C_4}e^{-C_5\sqrt\beta s_i}$。上述归纳常数不会随级数累乘。

在最后一级，$s_i\le2C_1\epsilon$，同一质量估计可改用（FT15），直接给 $p_{j+L}\ge\beta^{-C_3}$。这里从头便把（FT11）中 $L_2$ 取大于 $2C_1$，$M_2$ 取大于 $M_3$。常数选择没有循环，$C_1$ 来自（FT6）及首值下界，$M_3$ 仅需 $r_0$，均不依赖（FT11）的核比较常数。共 $O(\log\beta)$ 级，即证（FT14）。
## FT.8　与带根临界下界比较

设两端为同一平坦片或规范等价代表，$m/(\sqrt\beta\log(2+\beta))\to\infty$，$n=3m$，固定 $0<\alpha<1/2$。对 $C_1\epsilon\le s\le s_0$，
$$
 \sup_{\alpha n\le j\le(1-\alpha)n}
 \Pr\{d_0(x_j)\ge s\}
 \le C\beta^C e^{-c\sqrt\beta s^{3/2}} .
 \tag{FT17}
$$
确实，从 $v_{\lfloor j/2\rfloor}$ 开始用（FT14），低于 $r_0-\delta s$ 的部分再走剩余步数后，范数由 $\beta^C \lambda^j\phi(B)e^{-cjs}$ 控制。高谱用（FT12），秩至多 $C\beta^{D/2}$，因为 $\operatorname{Tr} T^2\le C\beta^{D/2}$。故 $\|1_{\{d_0\ge s\}}v_j\|\le C\beta^C\lambda^j\phi(B)e^{-c\sqrt\beta s^{3/2}}$。对 $v_{n-j}$ 亦然。分母 $K_n(B,B)\ge\lambda^n\phi(B)^2$，即得（FT17）。

另需 $\log m=o(\sqrt\beta)$ 和 WT.1 的同源响应转权条件（V1）、（V3）、（V11）。对于固定充分大 $L$，设
$$
 s_* =L\beta^{-1/3}(\log(\beta m))^{2/3}.
$$
按 [WT.5](../wilson-ward-2026-12-21/Ward_toron.md) 用柱内最大距离的 $[s_*/2,s_*]$ Lipschitz 截断，将（FT17）转给响应权，得
$$
 \frac1N E\sum_e |h_e|^2
 \mathbf 1_{\{\max_{\alpha n\le j\le(1-\alpha)n}d_0(x_j)\ge s_*\}}
 \to0 .
 \tag{FT18}
$$
此处恢复 [VT](../wilson-vertex-2026-12-21/Vertex_toron.md) 的响应记号 $h=df,\ N=E\sum_e|h_e|^2\asymp M_m$。转权至少可按（WR9）支付 $C\beta^4(mV)^{14}(1+s_*^{-2})n$ 的因子，再付（FT17）的多项式因子。指数 $c\sqrt\beta(s_*/2)^{3/2}=c(L/2)^{3/2}\log(\beta m)$ 可吸收这些损失。若 $m$ 仅按 $\beta$ 的幂次增长，在（470）主论证条件下，取有正下极限响应份额的内区 $I$ 和稍宽内区 $I^\prime$，令 $\alpha$ 充分小使内柱覆盖两臂稍宽区及 $11R_t$ 缓冲。再结合（VT12）得到同一正份额响应根的整圈临界范围。其 $O(\beta^{1/3})$ 时间窗内，整圈到中心号的均方根至少 $c\beta^{-1/3}$，而最大值至多 $C\beta^{-1/3}(\log\beta)^{2/3}$。没有从这个范围推出响应不存在。

**核查范围。** [verify_feedback_toron.py](verify_feedback_toron.py) 检查固定格型的维数、中心角损失、硬高斯条件链和 Jensen 分割代价。没有抽样 Wilson 后验，也没有把这些有限代数检查作为谱隙证明。SU(2) 有限体积谱的历史背景见 [van Baal 图 2](https://www.actaphys.uj.edu.pl/fulltext?page=295&series=Reg&vol=20)。另参阅 SU(3) 的 [DESY 86-109 第 3 页](https://www-library.desy.de/preparch/desy/postpr/1986/desy86-109.pdf) 对小体积常势的讨论。以上固定格点证明使用（WT3–6）和法坐标比较，没有引用连续有效 Hamiltonian 的微扰展开作为定理。
