# 第 264 轮　每隔一层的真 Wilson 操作在全部固定正热窗之间趋零

2026-12-28。式号接[第 250 轮 BRD1–27](../physical-braid250/README.md)。[BRC29–38、56–61](../physical-brace263/README.md) · [SKT6、10、19–21、28](../physical-socket261/README.md) · [ROT10–13](../physical-rotor260/README.md) · [NT43–48](../physical-torsion223/README.md) · [DX6–11](../physical-defect159/README.md) · [复算](check.py) · [有限代数](Audit.lean)

**原史结论。** 只改一堵墙上每隔一层的整批时键，每个位置的左乘只读自己那层下端的切向键。独立上端亏量在真实下端平均后可以小到 \(O(\beta^{-1/6}(\log\beta)^3)\)，而任意两个固定正热窗夹住的算子范都趋零。操作逐格保 Haar、与点规对易，输入窗内的单位列经操作后范数仍为一。\(s=4\) 的**每个**原列组都有 \(A_C+B_C=0\)。这加强 BRC56 的固定亲和度缺口。

关键是让检验用的三个颜色一起给出小球上界。把搬运路径的时向段放在转动支撑外，向量平均在换元下逐点不动。分部时另外平均一批二分网格，控制邻点之间的换路费用。第 3–4 节给出这一步对半径 \(R\le\beta^{1/6}\) 的误差。第 8 节把不同轴的转动一起延伸到两臂。对从单层到 \(R/16\) 层的这整个族，真实亏量与
\[
 \min\left(1,\frac{N\log^2(R/(4N))}{\log R}\,\mathbb E_{p_T}(1-J)\right)
\]
同阶。第 9 节另证，当 \(q_*\) 固定为正数时，每个原列组都有 \(0<A_C+B_C<1\)。小半径时还可保留第 263 轮的非负权重，见第 10 节。所有结论均在普通圆上，未给出非中心矩阵元，也没有推出质量隙。

## 1　参数和结论

用 SKT §1、BRC §1 的四维各向同性基本表示 \(SU(2)\) Wilson 圆。正键概率 Haar、反向取逆，每张正面一次，作用量 \(\mathcal A=\beta\sum_f(1-\Re U_f)\)，\(\Re\) 是四元数实部即基本实半迹。保留真实时键、点规、普通 Gauss 全迹、全部动量通量重数、指定相和共同四体积扣除。单位 \(2^ju_0\) 有 \(k\) 步，形状 \((t,x,y,z)=(s,2T,8,32)\)。沿普通全尾 S1 有界支，\(\beta\to\infty,\ \beta=O(\log k)\)。先定有限物理菜单、正长、相容整步和短带严格余量，在共同充分晚外盒逐盒取各自充分细格，过原限后再升层，记 \(*\)。可为热窗和可数前缀共同保尾细化。

令 \(P=P_{s,2T}\) 为原圆律，\(P^{\rm w}\) 为 \(x=0\) 单墙边缘。沿 \(x\) 的单位热传递 \(X_s\) 按 SKT §1 除以周长四处的固定首根极限，\(Z_T=\operatorname{Tr}X_s^{2T}\) 在固定正形状上一致有界，\(\Pi_\lambda=\mathbf1_{[\lambda,\infty)}(X_s)\)，\(\lambda>0\) 固定。墙变量写成 \(u=(c,a,\omega)\)，选中时层的全部时键为 \(a\)，其下端 \(y,z\) 键为 \(c=V\)，余键为 \(\omega\)。\(p_T\) 是 \(P\) 下 \(c\) 的真实边缘。\(J(c)\) 用 ROT10、SKT10 的**独立 Haar 上端**，\(h(c,g)\) 用 BRC1 中给 \(c,a\) 和 \(c,ga\) 后两份 \(\omega\) 条件律的亲和度，\(h_0\) 还保留正对墙，取不翻号的 SKT20。

取整数 \(R\to\infty\) 和 \(N\)，记
\[
 \begin{gathered}
 R\le\beta^{1/6},\qquad 1\le N\le R/16,\qquad
 \mathcal I=\{0,2,\ldots,2N-2\},\\
 M=\log R,\qquad L_N=\log(R/(4N)),\qquad
 0<q_*,\qquad
 r=\frac{q_*}{N\sqrt\beta\, L_N},\qquad
 \xi=\frac{q_*^2 M}{N L_N^2}\to0.
 \end{gathered}                                                     \tag{BRD28}
\]
这里 \(q_*=Nr\sqrt\beta\,L_N\) 表叠加所有时间宽度后的位移尺度。用到
\(N L_N\le C R,\ M/(N L_N)\le C,\ M/(N L_N^2)\to0\)，前者由 \(x\log(1/x)\) 有界，后两项分 \(N\le\sqrt R\) 和 \(N>\sqrt R\) 即得。下文的 \(Kf(u)=f(T_g u)\) 在每份 \(c\) 上是保非负的 Haar 酉算子，中心校正逐层均取正号。对任意固定正 \(s,T,\lambda,\lambda'\)，有
\[
 \boxed{\quad
 \begin{aligned}
 \mathbb E_{p_T}(1-J)&\asymp \xi,\qquad
     \mathbb E_{p_T} D\le C R^2\xi=o(\log k),\\
 \mathbb E_{p_T} h_0&\le \mathbb E_{p_T} h(c,g)
                       \le C/q_*,\qquad
 \|\Pi_{\lambda'} K\Pi_\lambda\|\le C_{\lambda,\lambda',s,T}/q_*,\\
 \sup_{\|f\|=1,\ f\in\operatorname{ran}\Pi_\lambda}
       |\langle f,Kf\rangle|&\le 1-c_{\lambda,s,T}\min(1,q_*^2),\qquad c_{\lambda,s,T}>0 .
 \end{aligned}\quad}                                               \tag{BRD29}
\]
空窗略去。\(D\) 是 SKT7 的总角平方乘 \(\beta\)，\(h_0\) 的记法含给 \(c\) 后的 Haar 平均。最后一行连 \(q_*=1\) 也适用。

| 取法，整数取下整 | \(\mathbb E_{p_T}(1-J)\) 的阶 | 两个正热窗间算子范上界 |
|---|---|---|
| \(R=\beta^{1/6},\ N=1,\ q_*=M^{1/4}\) | \((\log\beta)^{-1/2}\) | \(O((\log\beta)^{-1/4})\) |
| \(R=\beta^{1/400},\ N=R^{3/4},\ q_*=R^{1/8}\) | \(\beta^{-1/800}/\log\beta\) | \(O(\beta^{-1/3200})\) |
| \(R=\beta^{1/6},\ N=R/16,\ q_*=R^{1/8}\) | \(\beta^{-1/8}\log\beta\) | \(O(\beta^{-1/48})\) |
| \(R=\beta^{1/6},\ N=R/16,\ q_*=\log R\) | \(\beta^{-1/6}(\log\beta)^3\) | \(O((\log\beta)^{-1})\) |

第二行若直接取 \(r=R^{1/8}/(N\sqrt{\beta M})\)，则 BRD28 中 \(q_*=R^{1/8} L_N/\sqrt M\asymp R^{1/8}\sqrt M\)。亏量为 \(\Theta(\beta^{-1/800})\)，两窗间范数至多 \(C\beta^{-1/3200}/\sqrt{\log\beta}\)。末两行用到 \(N\) 与 \(R\) 同阶时 \(L_N\) 仍有固定正下界。

## 2　下端、外侧时路和左乘

坐标以格步计，均无绕回。用前差分 \(\partial\)，二维正 Laplace 记为 \(\Delta_\perp\)。取非零非负光滑函数 \(\psi\) 紧支于 \((-1/2,1/2)^2\)，令 \(i=(y,z)\)，
\[
 F_i=R^6\partial_y^6\big[\psi(i/R)\big],\qquad
 \sum_i F_i^2\asymp R^2,\quad
 \sum_i|\nabla F_i|^2=O(1),\quad
 c_R=\sum_i|\partial_y F_i|^2\longrightarrow
          \int|\partial_y^7\psi|^2>0,\quad
 \sum_i|\Delta_\perp F_i|^2=O(R^{-2}).                              \tag{BRD30}
\]
这里的 \(\nabla\) 取 \(y,z\) 前差。预先缩放 \(\psi\) 使 \(|F|\le1\)。差商的积分表示和 Riemann 和给上式。充分晚支撑在 \([-R,R]^2\)，\(\|\partial_y F\|_\infty\le C/R\)。\(F\) 可变号。六阶差分只为第 3 节在有限支撑内消掉慢变余项，未对场作差分假设。

在 \(x=0\) 取 \(i_*=(R+1,0)\)，根为 \(o=(t=0,i_*)\)。\(J_t\) 是沿 \(i_*\) 从 0 到 \(t\) 的时键积，\(P^{\rm loc}_{t,i}\) 从 \((t,i_*)\) 先沿 \(y\) 后沿 \(z\) 到 \((t,i)\)，令 \(P_{t,i}=J_tP^{\rm loc}_{t,i}\)。反向用逆。时间上叠加 \(m=1+\lfloor\log_2(R/(4N))\rfloor\asymp L_N\) 个宽度，\(D_j=R/2^j,\ 0\le j<m\)，最短宽度也至少 \(4N\)。取 \(\chi(t)=\max(0,\min(1,2-2|t|))\)。正 \(ab\) 面以 \(a,b,-a,-b\) 为顺序，令
\[
 \begin{aligned}
 G^{ab}_{t,i}&=\sqrt\beta\,\Im(P_{t,i}U^{ab}_{t,i}P_{t,i}^{-1}),\\
 Z_\ell^{\rm loc}&=\sum_i F_i\sqrt\beta\,\Im
       (P^{\rm loc}_{\ell,i} U^{yz}_{\ell,i}(P^{\rm loc}_{\ell,i})^{-1}),
       \qquad Z_\ell=\operatorname{Ad}_{J_\ell} Z_\ell^{\rm loc},
       \qquad \bar Z=N^{-1}\sum_{\ell\in\mathcal I}Z_\ell,\\
 w_t^0&=\frac{\sqrt{L_N}}m\sum_{j=0}^{m-1}\chi(t/D_j),\qquad
 Y=\sum_{t,i}w_t^0\partial_y F_i\,G^{yt}_{t,i},\qquad
 S=\frac{\bar Z}{|\bar Z|}\cdot Y .
 \end{aligned}                                                     \tag{BRD31}
\]
在 \(\bar Z=0\) 处令 \(S=0\)。搬回后的三向量在同一个根处转动，\(S\) 是单墙点规不变量。只在 \(\ell\in\mathcal I\) 改时键，
\[
 g_{\ell,i}=(P^{\rm loc}_{\ell,i})^{-1}
       \exp(r F_i Z_\ell^{\rm loc})P^{\rm loc}_{\ell,i},\qquad
 T_g(c,a,\omega)=(c,ga,\omega),\qquad K f=f\circ T_g .              \tag{BRD32}
\]
这里 \(J_t\) 只用于检验，生成 \(g\) 时完全不读。左乘轴在本点共轭，故 \(K\) 与点规对易。给 \(c\) 后逐键左乘且可逆，两个 Haar 边缘均为概率 Haar。被选层两两不邻，全部支撑在短带严格余量内。每层至多 \((2R+1)^2=o(k^2)\) 点改动，即使每个改动点的主角都等于 \(\pi\)，正号的费用也严格小于负号。因 \(F_{i_*}=0\)，所有 \(P_{t,i}\) 和 \(\bar Z\) 在变换下逐点保持。若沿支撑内的原点取时路，这一步一般不成立。

## 3　投影和换路的两项准备

### 3.1　带六阶差分的有限支撑分解

在无绕 \(\mathbb Z^4\) 盒内用 NT44 的格外微分 \(d_1,d_2\)，分量按面定向取号。对二形式写
\[
 \begin{aligned}
 \mathcal D&=d_1d_1^*+d_2^*d_2,\qquad H=I-\mathcal D/16,\qquad
 n=R^3,\qquad L=16^{-1}\sum_{j=0}^{n-1}H^j,\\
 w&=d_1^* L b,\qquad v=d_2 L b,\qquad
 b=d_1 w+d_2^*v+H^n b,\qquad
 \sigma_b^2=\langle b,d_1w\rangle.
 \end{aligned}                                                     \tag{BRD33}
\]
\(\mathcal D\) 是逐分量正 Laplace。此处 \(w\) 是四维一形式，区别于时间截断 \(w_t^0\)。每次 \(b\) 取 BRD31 中 \(\bar Z\)、单只 \(Z_\ell\) 或 \(Y\) 的确定实面系数，只占 \(x=0\) 的一种朝向。它们均满足
\[
 b=R^6\partial_y^6 b',\qquad
 \|b\|_1+\|b'\|_1\le C R^2,\quad
 \sum_t\|b_{t,\cdot}\|_\infty\le C .       \tag{BRD34}
\]
格上的范数用计数测度。对 \(Y\)，\(b'\) 的切向部分为 \(\partial_y[\psi(i/R)]\)，有 \(\ell^1\) 范数 \(O(R)\)，而 \(\sum_t|w_t^0|\le CR/\sqrt{L_N}\)。三种 \(b\) 的支撑离 \(o\) 都只有 \(O(R)\)。

所需界为
\[
 \boxed{\quad
 \|H^n b\|_1\le C/R,\qquad \|w\|_1+\|v\|_1\le C R^3,\qquad
 \|w\|_\infty\le C\gamma_b,\qquad
 \gamma_b=\begin{cases}\log(2R)/R & (y,z)\text{ 面},\\
                         1 &(y,t)\text{ 面}.\end{cases}
 \quad}                                                           \tag{BRD35}
\]
证明如下。\(H\) 的懒步每次均匀选一轴，该轴上按 \((1/4,1/2,1/4)\) 移动。走 \(j\) 次，给出各轴被选次数 \(h\) 后，四轴位移独立，每轴为 \(2h\) 次对称 Bernoulli 和减 \(h\)。其核最大值 \(O((1+h)^{-1/2})\)，由中心二项式系数即得。核单峰，一阶差的一范等于最大值的两倍。把步数分成两半作卷积，差分的上确界至多 \(C/(1+h)\)。任一被选次数低于 \(j/8\) 的概率至多 \(4(2^{1/8}\cdot7/8)^j\)，用 \(2^{-h}\) 即得。

因此对任一正反向一阶差 \(\partial_0\)，标量核 \(K_j=H^j\mathbf e_0\) 有
\[
 \begin{split}
 \|\partial_0 K_j\|_1&\le C(1+j)^{-1/2},\\
 \sup_{x,t}\sum_{y,z}|K_j|&\le C(1+j)^{-1},\qquad
 \sup_{x,t}\sum_{y,z}|\partial_0 K_j|\le C(1+j)^{-3/2}.
 \end{split}                                                      \tag{BRD36}
\]
先给次数按乘积核算，差分落在固定轴上时用差分的上确界。异常次数按常数付。最后一式配 \(\sum_t\|b_{t,\cdot}\|_\infty\le C\)，对 \(j\) 求和给 \(\|w\|_\infty\le C\)。对磁面另用一个事实。此时 \(d_1^*\) 只对 \(y,z\) 取差，把这一步移到 \(b\) 上后，BRD30 给 \(\sum_t\|(d_1^* b)_{t,\cdot}\|_\infty\le C/R\)，仍支在 \(x=0\)。配第二式对 \(j<n\) 求和，只付 \(C\log(2R)/R\)。这也适用于第 8 节的一范归一实层权。把 \(j\) 步平分成 \(a\) 段，每段付一次差，任意固定 \(a\) 阶差分核的一范至多 \(C_a(1+j)^{-a/2}\)。故
\[
 \|H^n b\|_1\le C R^8(1+n)^{-3},\qquad
 \|w\|_1+\|v\|_1
   \le C\sum_{j<n}\min\{R^2(1+j)^{-1/2},R^8(1+j)^{-7/2}\}.
\]
在 \(j=R^2\) 处分开即得 BRD35。全部核严格支于距原支撑 \(n+O(1)\) 内。固定正周长上 \(n\le\sqrt\beta=o(k)\)，不会绕回。

### 3.2　矩形与二分网格

令 \(B_p=\sqrt\beta|1-U_p|\) 表任意单面。DX6 给固定阶矩及 \(\Pr(B_p>b)\le C e^{-c b^2}\)。记 \(d_0=\lfloor\beta^{1/160}\rfloor\)，对边长均至多 \(d\) 的任意坐标矩形 \(Q\)，\(1\le d\le C\sqrt\beta\)，有
\[
 \begin{aligned}
 \|1-U_Q\|_{L^2(P)}
      &\le C\beta^{-1/2}(\sqrt d+d/\sqrt{d_0}),\\
 \|(1+B_p)|1-U_Q|\|_{L^2(P)}
      &\le C\beta^{-1/2} A(d),\qquad
 A(d)=(\sqrt d+d/\sqrt{d_0})\sqrt{1+\log d}.
 \end{aligned}                                                     \tag{BRD37}
\]
第一行直接用 NT43、46。半个弦距平方的均值 \(1-\mathcal W(a,b)\) 分别在两轴是从零起的凹列。若 \(d\le d_0\)，用 NT46 的 \(Cd/\beta\)。若 \(d>d_0\)，逐轴截到 \(d_0\)，各付至多 \(d/d_0\)，得到 \(C d^2/(\beta d_0)\)。这里先估二阶矩再开方。第二行在 \(B_p\le C_1\sqrt{1+\log d}\) 用第一行，余部用
\(\|1-U_Q\|_4\le C d^2/\sqrt\beta\) 和
\(\|B_p\mathbf1_{\rm 余部}\|_4\le C d^{-2}\)。前一界由逐面填充与 DX6，后一界先取足够大的 \(C_1\)。允许 \(p\) 在 \(Q\) 内或与它相交。

分部另取一套路。以 \(o\) 为坐标原点，取二幂边长 \(D_{\rm box}\in[16n,32n)\) 的整数半开方盒，低角为 \(-\alpha\)，\(\alpha\) 在 \([D_{\rm box}/4,3D_{\rm box}/4)^4\) 的整点上均匀。所有 BRD33 相关边面及立方都在盒内。逐轴对半剖到边长一。令 \(S_z^\alpha\) 从顶盒低角到点 \(z\)，每级从父低角沿固定轴序走到含 \(z\) 的子盒低角。全程各轴单调非减。分部所用路为
\[
  P_z^\alpha=(S_o^\alpha)^{-1}S_z^\alpha .
\]
用 \(C_{zz'}\) 表从 \(z\) 到 \(z'\) 的坐标直折路积，轴序 \(x,t,y,z\)，故 \(C_{oz}\) 在所读墙上就是 BRD31 的 \(P_{t,i}\)。记 \(\mathbb E_\alpha\) 为上述有限平均。对任意相关两点和任意单面 \(p\)，
\[
 \boxed{\quad
 \mathbb E_\alpha\big\|(1+B_p)
           |1-P_z^\alpha C_{zz'}(P_{z'}^\alpha)^{-1}|\big\|_{L^2(P)}
     \le C |z-z'|_1/\sqrt\beta .
 \quad}                                                           \tag{BRD38}
\]

确实，两点相同则差为零。设最小共同盒边长 \(d\ge2\)。删去两路共同前缀，只留下该盒内两条路。自底向上，把每条子路改成坐标直折路，父到子的一段与改好的子路合并时，只需交换固定次数的异轴直段，每次用一只边长至多当前盒边的矩形。最后合并 \(C_{zz'}\) 再作固定次数的交换，同轴正负段精确相消。四元数乘法保弦距，故由 BRD37，含 \(1+B_p\) 的二范费用至多
\(C\beta^{-1/2}\sum_{j:\,2^j\le d} A(2^j)\le C'\beta^{-1/2} A(d)\)。

最小共同盒边长为 \(d\) 时，两点在边长 \(d/2\) 的网格中已分开。低角余数在每轴模 \(d/2\) 均匀，故该概率至多 \(2|z-z'|_1/d\)。于是用
\[
 \sum_{j:\, 2^j\le D_{\rm box}}\frac{A(2^j)}{2^j}
    \le C\left(1+\frac{(1+\log D_{\rm box})^{3/2}}{\sqrt{d_0}}\right)
    \le C'                                                       \tag{BRD39}
\]
即得 BRD38。这里平均的是各自的二范。对近邻，每次换路只付 \(C/\sqrt\beta\)，对从根到目标支撑的换路则付 \(CR/\sqrt\beta\)。网格只用于证明，\(g,S\) 和热窗都不读 \(\alpha\)。

## 4　在原积 Haar 上分部

令 \(G_f\) 为 BRD31 的坐标路读数，\(G_f^\alpha\) 用 BRD38 的 \(P_z^\alpha\) 搬运，扩到 BRD33 所需全部面。取
\[
 \mathcal Z_b=\sum_f b_f G_f,\qquad
 A_R=R^3/\sqrt\beta+R^{-1},\qquad
 e_b=(R^3/\sqrt\beta)\gamma_b .
\]
对任意固定的虚四元数标准正交基 \(h_1,h_2,h_3\)，沿正边 \(l=(z,z')\) 定义向量场
\[
 X_i^\alpha U_l
    =\frac{w_l}{\sqrt\beta}(P_z^\alpha)^{-1}h_iP_z^\alpha U_l,
 \quad X_i=\mathbb E_\alpha X_i^\alpha,\qquad
 D_i=X_i\mathcal A-\operatorname{div}_{\rm Haar} X_i .
\]
证明两式
\[
 \boxed{\quad
 \|D_i-(\mathcal Z_b)_i\|_2\le C A_R,\qquad
 \|X_i(\mathcal Z_b)_j-\delta_{ij}\sigma_b^2\|_1\le C e_b .
 \quad}                                                           \tag{BRD40}
\]
本节随机范数均在原圆 \(P\) 上取。首式的误差可以只保持有界。第二式对所有所用磁面系数都趋零。

### 4.1　作用量、散度和立方

正作用量的导数落在一张面的一条正向边上时，循环移到该边起点后给 \(w_l\) 乘搬回的 \(\sqrt\beta\Im U_f\) 在 \(h_i\) 方向的分量。反向边的导数落在逆的右端，移到同一正边起点后带负号。将这一起角换到面基点只走固定条邻边。由 BRD38 配该面 \(B_f\)，每次按平均二范付 \(C/\sqrt\beta\)。每边只触固定张面，故
\[
 \mathbb E_\alpha\big\|X_i^\alpha\mathcal A-
         \langle G_i^\alpha,d_1 w\rangle\big\|_2
      \le C\|w\|_1/\sqrt\beta,\qquad
 |\operatorname{div} X_i^\alpha|\le C\|w\|_1/\sqrt\beta.           \tag{BRD41}
\]
散度只微分方向系数对本边的依赖。具体地，在三条常左乘方向 \(L_{l,j}U_l=h_j U_l\) 上，它是
\(\sum_{l,j}(w_l/\sqrt\beta)L_{l,j}\langle h_j,(P_z^\alpha)^{-1}h_iP_z^\alpha\rangle\)。每条单调路最多用本边一次，\(P_z^\alpha\) 中至多两次，左乘常方向的 Haar 散度为零。路径可以依赖原场，这里没有把方向当成常数。

一只单位立方沿异轴 \(a,b,c\) 的三步路从 \(abc\) 换到 \(cba\)，按两种次序交换相邻步，给出
\[
 U_{ab}\,(\operatorname{Ad}_{U_b}U_{ac}^{+b})\,U_{bc}
   =(\operatorname{Ad}_{U_a} U_{bc}^{+a})\,U_{ac}\,
                          (\operatorname{Ad}_{U_c} U_{ab}^{+c}).    \tag{BRD42}
\]
上标表示基点平移。共同搬到根后取放大虚部，保留六个一次项。每个交叉项的二范由 DX6 的四阶矩至多 \(C/\sqrt\beta\)，三次项可用弦距至多二。把三个平移面的搬法改成各自的 \(P^\alpha\)，用 BRD38 配各自的 \(B_p\)。一次项正是有向格外差，故
\[
      \sup_Q\mathbb E_\alpha\|(d_2G^\alpha)_Q\|_2
                 \le C/\sqrt\beta .                               \tag{BRD43}
\]
应用 BRD33，\(d_2^*v\) 项在平均二范中至多 \(C\|v\|_1/\sqrt\beta\)，\(H^n b\) 项至多 \(C/R\)。最后将 \(\sum b_fG_f^\alpha\) 换回 \(\mathcal Z_b\)，BRD38 给 \(CR\|b\|_1/\sqrt\beta\)。合 BRD35、41 即得 BRD40 首式。

### 4.2　试面的微分

试面固定用原坐标路。对 \(X_i^\alpha G_f\) 先微分四条边。换到各边正起点的坐标路时，BRD38 给平均一范 \(O(R/\sqrt\beta)\) 的方向误差。再改到面基点的坐标路，一步穿过固定条长度 \(O(R)\) 的直段，只需 \(O(R)\) 张单位面，DX6 给同一费用。最后在微分项中把原面换成一，费用 \(O(1/\sqrt\beta)\)。消去放大系数后，主项为 \((d_1w)_f h_i\)，误差至多 \(C R\|w\|_\infty/\sqrt\beta\)。微分若落在**试面坐标路**上，则是 \(O(R)\) 个转动生成元作用在原 \(G_f\) 上，一范至多 \(C R\|w\|_\infty/\sqrt\beta\)。这里从未要求分部用的二分路长度为 \(O(R)\)。乘 \(\|b\|_1\) 并用 BRD35 得 BRD40 第二式，异色项也已计入。

### 4.3　三色小球界

积 Haar 分部给 \(\mathbb E D_i f=\mathbb E X_i f\)。取光滑向量场 \(\Phi\) 并沿三个颜色求和，BRD40 给
\[
 \left|\mathbb E\{\mathcal Z_b\cdot\Phi(\mathcal Z_b)
                   -\sigma_b^2\operatorname{div}\Phi(\mathcal Z_b)\}\right|
 \le C A_R\|\Phi(\mathcal Z_b)\|_2+C e_b\|D\Phi\|_\infty .           \tag{BRD44}
\]
此处的 \(\operatorname{div}\Phi\) 是三维欧氏散度。取 \(\Phi(x)=x\)，每格为紧空间，得到
\[
                  \mathbb E|\mathcal Z_b|^2\le C(1+\sigma_b^2).  \tag{BRD45}
\]
若 \(\sigma_b\ge c>0\)，取 \(a>0,\ D(x)=a^2+|x|^2,\ \Phi(x)=x/D(x)\)。这里局部记号 \(D(x)\) 只表分母，\(\|D\Phi\|_\infty\) 用 Jacobian 的算子范数上确界。则
\[
  \operatorname{div}\Phi=\frac{3a^2+|x|^2}{D(x)^2}\ge D(x)^{-1},
  \qquad |\Phi|^2\le D(x)^{-1},\quad
  x\cdot\Phi\le1,\quad \|D\Phi\|_\infty\le a^{-2}.
\]
写 \(B=\mathbb E[D(\mathcal Z_b)^{-1}]\)。BRD44 给
\(\sigma_b^2 B\le1+C A_R\sqrt B+C e_b/a^2\)。吸收半项，用 \(A_R\le2\) 及球内 \(D\le2a^2\)，得
\[
 \boxed{\qquad
   P\{|\mathcal Z_b|\le a\}\le C\,\frac{a^2+e_b}{\sigma_b^2}.
 \qquad}                                                         \tag{BRD46}
\]
这说明为何 BRD40 的首项不必趋零。把三维散度换成单色导数时，正的 \(D^{-1}\) 下端会丢失。没有对已给 \(c\)、给某一颜色或给 \(\bar Z/|\bar Z|\) 的条件律使用 BRD44。

## 5　确定系数的频率计算

记 \(a_j=e^{ip_j}-1,\ \lambda_\perp=|a_y|^2+|a_z|^2\)，所有 Fourier 积分归一。在非零频率，BRD33 的 \(d_1d_1^*L\) 等于二形式投影 \(\mathcal P\) 乘 \(1-H^n\)，其中
\[
 \mathcal P=\frac{d_1d_1^*}{\sum_j |a_j|^2},\qquad
 \mathcal P_{ab,ab}=\frac{|a_a|^2+|a_b|^2}{\sum_j |a_j|^2},\qquad
 H=1-\frac1{16}\sum_j |a_j|^2 .
\]
\(\int H^n\le C n^{-2}\)，因为 \(H^n\le e^{-c n|p|^2}\)。故
\[
   0\le\langle b,\mathcal P b\rangle-\sigma_b^2
      \le C n^{-2}\|b\|_1^2\le C R^{-2}.                           \tag{BRD47}
\]
这里只用无绕支撑内的格差恒等式，Fourier 计算在 \(\mathbb Z^4\)，未把大盒 Wilson 场换成无穷体积极限。

对 \(Y\) 的 \(y,t\) 面，先积 \(p_x\)。令 \(b_0=|a_t|^2+\lambda_\perp\)，分母倒数的积分为 \(1/\sqrt{b_0(b_0+4)}\)，故积分后的对角至多 \(\sqrt{b_0}/2\)。和 BRC37 一样，
\[
 \sigma_Y^2\le C\left\{
      c_R\int |a_t||\widehat{w^0}|^2+
       \|w^0\|_2^2\int\lambda_\perp^{3/2}|\widehat F|^2
                  \right\}\le C .                                \tag{BRD48}
\]
对第一积分，宽 \(D_j\) 的单项和其差分的二范分别至多 \(C\sqrt{D_j}\) 和 \(C/\sqrt{D_j}\)。两项交叉时把 \(|a_t|\) 付给较宽的项再用 Cauchy，至多 \(C2^{-|j-j'|/2}\)。总和为 \(O(m)\)，还乘 \(L_N/m^2\)，合计有界。第二积分至多 \(\|\nabla F\|_2\|\Delta_\perp F\|_2=O(R^{-1})\)，且 \(\|w^0\|_2^2=O(R/L_N)\)。

对 \(\bar Z\) 的 \(y,z\) 面，先积 \(p_t\)。写 \(b_*=|a_x|^2+\lambda_\perp,\ \cosh u_*=1+b_*/2\)，由几何级数
\[
 \langle b,\mathcal P b\rangle
 =\int |\widehat F|^2\lambda_\perp
          \int\frac{K_N(u_*)}{\sqrt{b_*(b_*+4)}}\,dp_x\,dp_y\,dp_z,
 \qquad
 K_N(u)=\frac1{N^2}\sum_{j,l=0}^{N-1}e^{-2|j-l|u}.                \tag{BRD49}
\]
同式 \(N=1\) 给任一单层 \(Z_\ell\)。逐行求和有
\(K_N(u)\le C\min(1,1/(N\min(u,1)))\)。
在 \(|p_x|\ge1/N\) 内层被积函数至多 \(C/(Np_x^2)\)，其积分有界。其余用 \(K_N\le1\)，给内层总上界
\(C(1+\log_+(1/(N\sqrt{\lambda_\perp})))\)。
若 \(\lambda_\perp\ge R^{-2}\)，用 BRD30。其余用 \(|\widehat F|\le CR^2\) 以及
\(R^4\int_{|p_\perp|\le C/R}|p_\perp|^2\log_+(1/(R|p_\perp|))\,dp_\perp=O(1)\)。
合计至多 \(C L_N\)，包括 \(N\) 与 \(R\) 同阶的情形。

下界只取 \(b_1/R\le p_y\le 2b_1/R,\ 0\le p_z\le b_1/R\)，\(b_1>0\) 固定充分小。因 \(\psi\ge0\) 且非零，支撑内相位实部有固定正下端，\(|\widehat{\psi(\cdot/R)}|\ge c R^2\)。差分乘子 \(R^6|a_y|^6\) 在该带也有正下端，故 \(|\widehat F|\ge cR^2\)。再取 \(1/R\le p_x\le1/(4N)\)，则 \(u_*\le C p_x\)，\(K_N\ge c\)，分母至多 \(C p_x\)。三重积分在这部分至少 \(c\log(R/(4N))\)。结合 BRD47，
\[
 \sigma_{\bar Z}^2\asymp L_N,\qquad
 \sigma_{Z_\ell}^2\asymp M .                                      \tag{BRD50}
\]
这两者在 \(N\asymp R\) 时不可互换。由 BRD45–46、48、50，对 \(\delta>0\)
\[
 \boxed{\quad
 \begin{aligned}
 \mathbb E|Y|^2&\le C,\qquad \mathbb E|\bar Z|^2\le C L_N,\qquad
                      \mathbb E|Z_\ell|^2\le CM,\\
 P\{|\bar Z|\le\delta\sqrt{L_N}\}&\le
    C\{\delta^2+\log(2R)/(R L_N)\},\\
 P\{|Z_\ell|\le\delta\sqrt M\}&\le C(\delta^2+1/R).
 \end{aligned}\quad}                                             \tag{BRD51}
\]
每层下端角度只用 \(|Z_\ell|=|Z_\ell^{\rm loc}|\)，不需要沿时向相邻的这些随机量独立。

## 6　独立上端的亏量和真实单墙的位移

### 6.1　逐层费用

对 \(\ell\) 层切向边 \(e=(i,j)\)，令
\(Q_{\ell,e}=P_{\ell,i} V_{\ell,e}P_{\ell,j}^{-1}\)，仅考虑与 \(F\) 支撑相碰的边。它与一之差是把一步越过一条长度 \(O(R)\) 的直段的误差。对任意相关面 \(f\) 有
\[
 \big\||Z_\ell|(|1-Q_{\ell,e}|+|1-U_f|)\big\|_2
           \le C R M/\sqrt\beta,\qquad
 \big\||Z_\ell|^2\big\|_2\le C R^2 M.                              \tag{BRD52}
\]
确实，查该层求和面、填充用面及 \(f\) 的全部 \(B_p\le C_1\sqrt M\)，DX6 并界使坏概率 \(O(R^{-40})\)。好集上 \(|Z_\ell|\le C R^2\sqrt M\)，两弦距之和至多 \(C R\sqrt M/\sqrt\beta\)，另一因子用 BRD51 的二范。坏集上用两个八阶范数 \(O(R^2)\)、\(O(R/\sqrt\beta)\) 及坏概率的四次根。这一步没有把两只依赖同一批键的量拆成独立均值。

按 ROT10 令 \(E=2\sum_{\ell,e}|V_{\ell,e}g_{\ell,j}-g_{\ell,i}V_{\ell,e}|^2\)。共同轴和换轴分别给
\[
 |V_{\ell,e}g_{\ell,j}-g_{\ell,i}V_{\ell,e}|
 \le r |Z_\ell|(|F_i-F_j|+2|1-Q_{\ell,e}|).
\]
用 BRD30、51–52 和每层 \(O(R^2)\) 条边，
\[
 \mathbb E_{p_T}(\beta E)\le C\beta N r^2(M+R^4 M^2/\beta)\le C'\xi,
 \qquad
 \mathbb E_{p_T}D\le C\beta N r^2R^2 M=C R^2\xi .                 \tag{BRD53}
\]
后一式只需主角至多 \(r|F_i||Z_\ell|\)。BRD28 给 \(R^2\xi=o(\beta^{1/3})=o(\log k)\)。每层上端 Haar 积分仍为 ROT12 的乘积，ROT11 给 \(1-J\) 的平均上界。

核实下界。由 BRD51，存在固定 \(a_1>0,\ a_2<\infty\)，使每层满足
\(a_1\sqrt M\le |Z_\ell|\le a_2\sqrt M\)
的概率至少 \(3/4\)。于是至少一半层满足的概率至少 \(1/2\)。在这些层上 \(r a_2\sqrt M<1\)，主角恰为 \(r|F_i||Z_\ell|\)。单位三球到一的角距之差至多两点角距，角距转弦距至少保留 \(2/\pi\) 倍。取 \(\partial_y^6\psi\) 同号非零且 \(|\partial_y^7\psi|\) 有正下界的一小开矩形。这样的矩形存在，且其中两端同在的 \(y\) 边有 \(\sum_e|F_i-F_j|^2\ge c\)。在这些边 \(\big||F_i|-|F_j|\big|=|F_i-F_j|\)。故这批层合计给 \(\beta E\ge c\beta N r^2 M=c\xi\)。因 \(\xi\to0\)，ROT11 下界按 \(\min(1,\beta E)\) 积分即得 BRD29 的同阶式。

### 6.2　精确不动的检验路径

对 \(e=(i,j=i+\widehat y)\)，
\(U^{yt}_{t,i}=V_{t,e} a_{t,j} V_{t+1,e}^{-1}a_{t,i}^{-1}\)，其中 \(a_{t,i}\) 在本式表任意层的时键。因所有路径不动，\(Y\) 中只有 \(t=\ell\in\mathcal I\) 的面有改变，且 \(w_\ell^0=\sqrt{L_N}\)。令 \(\widetilde U=P_{\ell,i} U^{yt}_{\ell,i}P_{\ell,i}^{-1}\)。改后为
\[
      e^{r F_j\operatorname{Ad}_{Q_{\ell,e}} Z_\ell}\,
               \widetilde U\,e^{-r F_i Z_\ell}.
\]
先把左指数的轴换成 \(Z_\ell\)，再把两指数对 \(\widetilde U-1\) 的作用同原值比较，各用弦距三角式。余下的两个指数可精确合成 \(\exp(r\partial_y F_i Z_\ell)\)。只对此项作一次 Taylor 展开。放大虚部的增量减去
\(\sqrt\beta r \partial_y F_i Z_\ell\)
后，模至多
\[
 C\sqrt\beta\{r|Z_\ell|(|1-Q_{\ell,e}|+|1-\widetilde U|)
                                    +r^2|\partial_y F_i|^2|Z_\ell|^2\}.
\]
这是全角界，二阶余项保留了差分平方。按 \(\sum|\partial_y F_i|\le CR,\ \sum|\partial_y F_i|^3\le C/R\) 和 BRD52 相加，得到
\[
 \begin{aligned}
 Y(T_g u)-Y(u)&=c_R q_*\,\bar Z/\sqrt{L_N}+\mathcal E,\\
 \|\mathcal E\|_2
    &\le C\left(\frac{q_* R^2 M}{\sqrt{\beta L_N}}
           +\frac{q_*^2 R M}{N\sqrt\beta\, L_N^{3/2}}\right)
       \le C(\sqrt{\xi M/R}+\xi\sqrt{L_N}/R^2)=o(1).
 \end{aligned}                                                    \tag{BRD54}
\]
用 \(\bar Z\) 的单位方向投影。零向量处两边主项都为零。得到
\[
 \boxed{\quad
  \mathbb E S^2\le C,\qquad
  S(T_g u)-S(u)=c_R q_*|\bar Z|/\sqrt{L_N}+\epsilon,\qquad
  \|\epsilon\|_2=o(\min(1,q_*)) .
 \quad}                                                          \tag{BRD55}
\]

这里用到 \(N L_N\le CR\)。BRD54 除以 \(q_*\) 后至多 \(C(M/R+R^{-2}\sqrt{\xi M/(NL_N)})\)，由 BRD28 之后的估计趋零。

## 7　热窗、首簇和界限

先令 \(q_*\ge1\)。取墙事件 \(B=\{S>\sqrt{q_*}\}\)。若
\(S\ge-\sqrt{q_*},\ |\epsilon|\le\sqrt{q_*},\ |\bar Z|>3\sqrt{L_N}/(c_R\sqrt{q_*})\)，
必有 \(T_g u\in B\)。用 BRD51、55 及 \(\log(2R)/(R L_N)=O(\xi/q_*^2)\) 得
\[
       P^{\rm w}(B)+ (T_g)_*P^{\rm w}(B^c)\le C/q_* .             \tag{BRD56}
\]
在 \(B,B^c\) 分别对平方根密度施 Cauchy，两个单墙律的亲和度至多 \(C q_*^{-1/2}\)。给 \(c\) 后整份 \(a\) 是 Haar，\(T_g\) 给 \(c\) 保 Haar，故该亲和度恰为 \(\mathbb E_{p_T}h(c,g)\)。多留对墙只会降低亲和度，得 \(h_0\) 的界。没有对单独边缘化到 \(W\) 的 \(h^W\) 作相同断言。

对任意单位 \(f\in\operatorname{ran}\Pi_\lambda\)，用 \(H_T=X_s^T\) 在窗内写 \(f=H_T H_T^{-1}f\)，由 SKT19
\[
     |f(u)|^2du\le\lambda^{-2T}\!\int |H_T(u,v)|^2\,dv\,du
                    =\lambda^{-2T}Z_T\,dP^{\rm w}(u).
\]
对单位 \(f'\in\operatorname{ran}\Pi_{\lambda'}\) 也如此。因 \(Kf=f\circ T_g\)，换变量 \(v=T_g u\) 后
\[
 |\langle f',Kf\rangle|
   \le\int\sqrt{d((T_g)_*(|f'|^2du))\,d(|f|^2du)}
   \le C_{\lambda,\lambda',s,T}/q_*.                               \tag{BRD57}
\]
推前的是左列 \(f'\)。要得到末项，多用一次 \(\bar Z\) 在换元下的不变性。令
\[
 a=\sqrt{L_N}/q_*,\qquad W_*(u)=\frac{\sqrt{L_N}}{\sqrt{a^2+|\bar Z|^2}} .
\]
BRD46 证明中吸收后的估计给
\(\mathbb E W_*^2\le C(1+e_b/a^2)\le C'(1+\xi)\)，因为 \(\sigma_{\bar Z}^2\asymp L_N\) 且磁面上 \(e_b/a^2\le C q_*^2 M/(R L_N)=C\xi N L_N/R\)。由 BRD55 逐点有
\[
 q_*\le W_*(u)\left(1+
 \frac{|S(u)|+|S(T_g u)|+|\epsilon(u)|}{c_R}\right),
 \qquad W_*\circ T_g=W_* .                                      \tag{BRD57a}
\]
确实 \(\sqrt{a^2+|\bar Z|^2}\le a+|\bar Z|\)。乘 \(|f'(u) f(T_g u)|\) 积分。对 \(1+|S(u)|+|\epsilon(u)|\) 一项，Cauchy 的两因子为
\(\|(1+|S|+|\epsilon|) f'\|_2\) 和 \(\|W_* f\|_2\)。对 \(|S(T_g u)|\) 一项则为 \(\|W_* f'\|_2,\|S f\|_2\)。由热窗支配和 BRD55，全有常数上端。两列都换成 \(P^{\rm w}\) 的平方根密度，即把整墙亲和度也压到 \(C/q_*\)。\(q_*<1\) 时这两项直接用上界一。

对所有 \(q_*>0\)，再查数值半径。取 \(\mu=|f|^2du,\ \nu=(T_g)_*\mu\)。由同一支配和 BRD51，取固定小的 \(\delta_{\lambda,s,T}>0\)，充分晚
\(\mu(|\bar Z|\ge\delta_{\lambda,s,T}\sqrt{L_N})\ge1/2\)。
故 BRD55 给
\[
 \mathbb E_\nu S-\mathbb E_\mu S\ge c_{\lambda,s,T}q_*,
 \qquad \mathbb E_\nu S^2+\mathbb E_\mu S^2
      \le C_{\lambda,s,T}(1+q_*^2).
\]
把两密度之差分解成平方根之差乘平方根之和，再作 Cauchy，均值差平方至多
\(4(1-\operatorname{Aff}(\mu,\nu))(\mathbb E_\nu S^2+\mathbb E_\mu S^2)\)。
由 \(q_*^2/(1+q_*^2)\ge\tfrac12\min(1,q_*^2)\) 得 BRD29 末行。取 \(\mu=P^{\rm w}\) 同样得到整墙亲和度亏量的下界。

**对接原列。** 在 \(s=4\)，SKT10–11 保证 SKT1。将 \(\xi_i+\xi_{\tau i}\) 投到含近首簇的固定正热窗后归一，相对原归一和的二范改动趋零，中心固定列也适用。故当 \(\liminf q_*>0\) 时，每个 \(C\) 上 \(A_C+B_C\le 1-c<1\)。若 \(q_*\to\infty\)，BRD57 使整个近首压缩为零。另取严格正的普通首列 \(\varphi\)，随首根归一取含它的固定窗。它点规和中心不变，任一精确保权的中心混合均固定它。逐格 \(P_{\rm G}K\varphi=K\varphi\) 的范数为一，因而
\[
   \|P_{\rm G} K\varphi-\varphi\|_2^2
        =2-2\Re\langle\varphi,K\varphi\rangle
            \longrightarrow2\qquad(q_*\to\infty).                \tag{BRD58}
\]
这直接排除只凭独立上端小亏量就去掉输出窗。

**速率边界。** 对任意 \(b_\beta\gg \beta^{-1/6}\log\beta\)（比值趋无穷），取 \(R=\lfloor\beta^{1/6}\rfloor,\ N=\lfloor R/16\rfloor\) 和
\(q_*=\min\{R^{1/8},(b_\beta R/M)^{1/4}\}\)。
则 \(\mathbb E_{p_T}(1-J)=o(b_\beta)\)，每个固定正热窗之间仍有 BRD57 趋零。取 \(q_*=1\) 已在 \(\beta^{-1/6}\log\beta\) 量级有固定缺口。没有证明 \(o(\beta^{-1/6}\log\beta)\) 对一般密层收缩足够。这里选层间距为两步，同一切向点可遇全部层，故不能使用 BRC45 的按点隔距改进。中心校正始终为正号，这些反例保留了 SKT1。


**同一操作的多次像。** 取 \(q_*\to\infty\)，整数 \(m_*\to\infty\)，满足 \(m_*^2\xi\to0\) 和 \(\log(2m_*)=o(q_*)\)。对任意 \(f_j\in\operatorname{ran}\Pi_\lambda\) 有
\[
 \left|\left\|\sum_{j=0}^{m_*}K^j f_j\right\|^2
          -\sum_{j=0}^{m_*}\|f_j\|^2\right|
   \le \frac{C_{\lambda,s,T}\log(2m_*)}{q_*}
                      \sum_{j=0}^{m_*}\|f_j\|^2 .                 \tag{BRD59}
\]
因 \(g\) 不变，\(K^d\) 恰是参数 \(d q_*\) 的同族。对 \(1\le d\le m_*\)，BRD57 的常数统一，两个像的内积至多 \(C\|f_j\|\|f_{j+d}\|/(d q_*)\)。逐个 \(d\) 用两平方和即可。例取 \(R=\lfloor\beta^{1/6}\rfloor,\ N=\lfloor R/16\rfloor,\ q_*=M^2,\ m_*=\lfloor R^{1/4}\rfloor\)，连最大的幂的独立上端亏量也趋零。

## 8　密层角函数叠加，匹配实际亏量

对 BRD28 从单层到 \(R/16\) 层的全族，有
\[
 \boxed{\quad
  e^{-C q_*^2}\le\mathbb E_{p_T}h_0\le\mathbb E_{p_T}h(c,g)
                       \le 1-c\min(1,q_*^2),\qquad
  \|(K-I)f\|_2\asymp_{\lambda,s,T}\min(1,q_*)
 \quad}                                                         \tag{BRD60}
\]
对所有窗内单位列成立。并且
\[
 \mathbb E_{p_T}(1-h_0)\asymp\mathbb E_{p_T}(1-h)
      \asymp\min\left\{1,\frac{N L_N^2}{M}
                                \mathbb E_{p_T}(1-J)\right\}.    \tag{BRD61}
\]
因 \(L_1\asymp M\)，单层的因子为 \(\Theta(\log R)\)。取 \(R=\lfloor\beta^{1/6}\rfloor,\ N\asymp R\) 时因子为 \(\Theta(\beta^{1/6}/\log\beta)\)。这给本族在任一持续非空的固定正输入窗上趋于恒等的充要条件。事实上 \(N L_N^2=R x\log^2(1/x)/4\)，\(x=4N/R\)，其最大阶为 \(R\)。BRD29 末行还排除在 \(q_*\) 不趋零时用另一只精确保权中心混合逼近含首列的窗。以下证左侧亲和度下界。

### 8.1　允许任意确定层权的二次界

对实数列 \(a_\ell\) 记 \(A=\sum_\ell|a_\ell|\)，置
\(L_{\ell j}=1+\log(R/(1+|\ell-j|))\)。有
\[
 \mathbb E\left|\sum_\ell a_\ell Z_\ell\right|^2
    \le C\sum_{\ell,j}|a_\ell a_j|L_{\ell j},\qquad
 \sum_{\ell,j} L_{\ell j}^2\le C N^2 L_N^2 .                            \tag{BRD62}
\]
若 \(A>0\)，取面权 \(a_\ell F_i/A\)，满足 BRD34，磁面差分仍有第 3 节的 \(C/R\) 上界。BRD45 的常数项乘回 \(A^2\) 后已被右端吸收。投影项按 BRD49 逐对估，用 \(e^{-|\ell-j|u_*}\) 代 \(K_N\)，通过 \(1/(1+|\ell-j|)\) 切开 \(p_x\) 积分，完全相同的积分给 \(C L_{\ell j}\)。\(A=0\) 平凡。第二式在固定 \(\ell\) 按 \(1+|\ell-j|\) 所在的 \((2N/2^{a+1},2N/2^a]\) 分组，每组至多 \(C N/2^a\) 项，每项至多 \(C(L_N+a)^2\)。

### 8.2　两臂同一份转角

以 \(l\) 表 \(x,t\) 平面边，在两臂上分别取离开首墙的格距 \(j\ge0\)，时间 \(t\) 不绕回。按 BRC40 将角函数移到第 \(\ell\) 层。具体取
\[
 p_\ell(j,t)=\tfrac12+\pi^{-1}\arctan((t-\ell-1/2)/j)\ (j>0),
 \qquad p_\ell(0,t)=\mathbf1_{\{t\ge\ell+1\}},
 \quad
 \eta_{\ell,l}=\chi(\rho_{\ell,l}/R)(dp_\ell)_l ,
\]
\(\chi\) 同 BRD31，\(\rho_{\ell,l}\) 为边中点至 \((0,\ell+1/2)\) 的距离。横边离开首墙定向，时边正向，反向取负。两臂在首墙共用一次时边，其上 \(\eta_{\ell,l}\) 恰为第 \(\ell\) 条接缝的指标。定义
\[
       A_l=\sum_\ell|\eta_{\ell,l}|,\qquad
       C_l=\sum_\ell\eta_{\ell,l} Z_\ell,\qquad
       B_{l,i}=F_i C_l .
\]
所有切向边的 \(B\) 为零。下式中 \(d\) 是通常的有向绕面差，
\[
 \begin{split}
 \sum_l|\eta_{\ell,l}\eta_{j',l}|&\le C L_{\ell j'},\qquad
   \sum_{f\parallel (x,t)} |(d\eta_\ell)_f|^2\le C/R^2,\\
 \sum_l A_l^2&\le C N^2 L_N,\quad \sum_l A_l^4\le C N^2,\qquad
   \mathbb E\sum_{\text{四维面 }f}|(dB)_f|^2\le C N^2 L_N^2 .
 \end{split}                                                      \tag{BRD63}
\]

证明。单项至多 \(C/(1+\rho_{\ell,l})\)，绕面差只来自截断。半径 \(R/2-O(1)\) 到 \(R+O(1)\) 内每面至多 \(C/R^2\)，其它处为零，见 BRC40。两中心距 \(d_*=|\ell-j'|\ge1\) 时，以各自为中心半径 \(d_*/2\) 的两盘中，另一因子至多 \(C/d_*\)，第一因子求和至多 \(C d_*\)。两盘外到半径 \(2d_*\) 的部分付常数，再远按二倍环带每带付常数。重合中心从半径一开始即可。这给首式，对层对求和并用 BRD62 的平方和即给 \(\sum A_l^2\) 的界。四次方先看距接缝原点 \(O(N)\) 的盘。对离首墙横距 \(j\) 的边，按时间求和得
\(A_l\le C(1+\log_+(N/(1+j)))\)。
对 \(1+j\) 作二倍分组，四次方和至多 \(C N\)，再计 \(O(N)\) 个时间位置。距原点 \(\rho\ge 4N\) 时有 \(A_l\le CN/\rho\)，每个厚一圆环至多 \(C\rho\) 条边，四次方和仍至多 \(C N^2\)。最后，混合切向面的费用为
\(\|\nabla F\|_2^2\sum_l|C_l|^2\)，期望由 BRD62 及首式至多 \(C\sum L_{\ell j'}^2\)。\(x,t\) 面费用为 \(\|F\|_2^2\sum_f|(dC)_f|^2\)，用 BRD62 和两只 \(d\eta\) 的 Cauchy，期望至多 \(CR^2 R^{-2}\sum L_{\ell j'}\)。两项均被末式控制。

### 8.3　边的标架全不动，三维转动可以不共轴

对所需的四维顶点 \(v\)，令 \(P_v=C_{ov}\)，先从外侧点 \(i_*\) 沿 \(x\) 到所属横位，再沿该点时路走到 \(t\)，最后走 \(y,z\)。仍按横边离墙、时边正向的约定，对 \(x,t\) 边 \(e=(v,v')\) 写 \(B_e=B_{l,i}\)，取
\[
 U_e(s')=P_v^{-1}\exp(s'r B_e)P_v U_e,\qquad |s'|\le 1/2 .      \tag{BRD64}
\]
切向边不动，反向用逆。所有 \(P_v,Z_\ell\) 只读切向边或外侧点的 \(x,t\) 键，后者因 \(F_{i_*}=0\) 也不变。故给定这些不动键后是积 Haar 左乘。首墙变换恰为 BRD32 的 \(s'r\) 版，两个半步由 \(T_g\) 联系。对墙不动，给定两堵原墙后隐藏键的换元仍保积 Haar。这里没有把 \(J_\ell\) 送给首墙的操作。

置 \(V_e=P_v U_e P_{v'}^{-1}\)，对每面 \(f\) 写
\(T_f=\sum_{e\subset f}|B_e|,\ H_f=\sum_{e\subset f}|1-V_e|,\ W_f=U_f(0)\)。
令 \(v_f(s')=1-\Re U_f(s')\)。逐面有
\[
 \left|\frac{v_f(1/2)+v_f(-1/2)}2-v_f(0)\right|
 \le C\left[r^2|(dB)_f|^2+
        r^2 T_f^2\{|1-W_f|+H_f^2\}+r^4 T_f^4\right].               \tag{BRD65}
\]
为看清 \(H_f^2\)，在原标架中把每个指数移到原面乘积之前。正边是左指数，负边是逆的右指数。移过的原前缀使每个有号 \(B_e\) 共轭，改动模至多 \(2H_f|B_e|\)。把四个共轭后向量的和记为 \(b_f\)，则 \(|b_f-(dB)_f|\le2H_f T_f\)。两半步的乘积相对原面的差为
\((\pm r b_f/2+O(r^2 T_f^2))\)
右乘原面，二阶余项用单位乘法。以 \(v=|1-U|^2/2\) 展开，和原面偏差的交叉项中两只一次项相消，只付 \(C r^2 T_f^2 |1-W_f|\)。两个增量的平方按 \(|b_f|^2\) 和 \(r^4 T_f^4\) 支付，即证。这里允许各层轴不对易。

只计碰到改动的面，令 \(A_f\) 为面中各横边及时边上 \(A_{l(e)}\) 的和。由 BRD51–52、63，
\[
 \mathbb E T_f^2\le C M A_f^2,\qquad
 \mathbb E T_f^4\le C R^4 M^2 A_f^4,\qquad
 \sum_f A_f^2\le C R^2 N^2 L_N,\qquad \sum_f A_f^4\le C R^2 N^2 .
\]
所有相关边的 \(V_e\) 只需将一步越过固定条长度 \(O(R)\) 的直段。查小盒中全部 \(O(R^4)\) 张单位面的 \(B_p=\sqrt\beta|1-U_p|\le C_1\sqrt M\)，注意这里 \(B_p\) 是第 3 节的单面读数。DX6 给坏概率 \(O(R^{-40})\)。好集上
\(|1-W_f|+H_f^2\le C(\sqrt{M/\beta}+R^2 M/\beta)\)，坏集用常数及 \(T_f\) 的四阶矩。BRD65 乘 \(\beta\) 后在原圆求和取期望，得到
\[
 \begin{split}
 \mathbb E\left|
 \frac{\mathcal A(U(1/2))+\mathcal A(U(-1/2))}2-\mathcal A(U)
 \right|
 &\le C\beta r^2\{N^2L_N^2+R^2N^2 L_N M(\sqrt{M/\beta}+R^2M/\beta+R^{-18})\}\\
 &\quad+C\beta r^4 R^6 N^2 M^2
 \le C' q_*^2 .
 \end{split}                                                      \tag{BRD66}
\]
末步用 \(\sqrt\beta\ge R^3\)。末个四次项至多 \(C q_*^4 M^2/(N^2 L_N^4)=C\xi^2=o(q_*^2)\)，这里 \(\xi^2/q_*^2=\xi M/(N L_N^2)\)。

将两墙边缘写回完整圆积分，隐藏键分别用负、正半步换元，首墙积分用负半步参数化。在同一个中点的隐藏键上用 Cauchy，再用 Jensen，得到
\[
 \mathbb E_{p_T}h_0
 \ge \mathbb E_P\exp\left[
 \mathcal A(U)-\tfrac12\mathcal A(U(-1/2))-\tfrac12\mathcal A(U(1/2))\right]
 \ge e^{-C q_*^2}.
\]
这就证明 BRD60 的亲和度界。SKT29 取零号，利用点规对易，得 \(\|(K-I)\Pi_\lambda\|\le C_{\lambda,s,T}\min(1,q_*)\)。反向对任一窗内单位列用酉性和 BRD29 末行即可。BRD61 随即由 BRD29 第一行得到。


## 9　逐个非负热列的下界

还可保留两墙的点对。设 \(H_T=X_s^T\)，\(f\ge0,\ \|f\|_2=1,\ \|H_T f\|_2\ge b_*>0\)，其中 \(b_*\) 固定。则在本族上
\[
 \boxed{\qquad
   \langle H_T f,K H_T f\rangle\ge
            e^{-C_{b_*,s,T}q_*^2}\|H_T f\|_2^2 .
 \qquad}                                                         \tag{BRD67}
\]
这里要求加热前的 \(f\) 非负。证明不需要 \(f\) 本身是本征列。

写 \(u_\pm\) 为首墙 \(u\) 按 BRD64 两半步的像，\(v\) 为对墙。将 \(H_T(u,v)\) 写成单臂积 Haar 上的原核积分，作用量 \(\mathcal A_{\rm arm}\) 计入两端各自的半份墙内面权。给 \(u,v\) 用归一的单臂原律，记
\[
 B(u,v)=\mathbb E_{\rm arm}\left[
 \left|\frac{\mathcal A_{\rm arm}(U(1/2))+\mathcal A_{\rm arm}(U(-1/2))}2
              -\mathcal A_{\rm arm}(U)\right|\,\middle|\,u,v\right].
\]
BRD64 在两墙固定后的隐藏键上保 Haar，正、负半步的首墙值分别恰为 \(u_+,u_-\)。在同一份隐藏键上用 Cauchy、Jensen，得
\[
 \sqrt{H_T(u_-,v)H_T(u_+,v)}\ge H_T(u,v)e^{-B(u,v)},\qquad
 \int H_T(u,v)^2 B(u,v)\,du\,dv\le C Z_T q_*^2 .                   \tag{BRD68}
\]
第二式用 SKT19，双墙边缘为 \(H_T^2/Z_T\)，给端点后一臂仍是原臂律。BRD66 实际控制了逐面绝对费用之和，故只取该臂并在端墙付半权也成立。没有先用整圆对数差的相消再取半条臂。

令 \(M_D(u,v)=H_T(u,v)\mathbf1_{\{B(u,v)>D q_*^2\}}\)，固定 \(D\) 足够大，使
\(\|M_D\|_{\rm HS}^2\le C Z_T/D\le b_*^2/4\)。
按 \(v\) 在测度 \(f(v)\,dv\) 上施 Cauchy，再用 BRD68，
\[
 \begin{aligned}
 \langle H_T f,K H_T f\rangle
    &=\int (H_T f)(u_-)(H_T f)(u_+)\,du\\
    &\ge e^{-2Dq_*^2}\|(H_T-M_D)f\|_2^2
      \ge \tfrac14 e^{-2Dq_*^2}\|H_T f\|_2^2 .
 \end{aligned}
\]
这里 \(u\mapsto u_-\) 保 Haar 且 \(T_g u_-=u_+\)。当 \(q_*\) 小，另由 SKT21 和 BRD60，
\(\|(K-I)H_T\|_{\rm HS}^2=2Z_T\mathbb E_{p_T}(1-h_0)\le C Z_T q_*^2\)。
酉性使归一内积至少 \(1-C_{b_*,s,T} q_*^2\)。在这一项大于 \(1/2\) 的小区间用 \(1-x\ge e^{-2x}\)，区间外将前式的 \(1/4\) 吸入指数，得到 BRD67。

**固定正位移时每一组都有余量。** 在 \(s=4\) 对每个非负近首列 \(\xi_i\) 用 BRD67。近首簇内固定正长热步趋于同一个严格正标量乘恒等，簇外误差在二范趋零，见 SKT §1 所引 [LFD1–3](../physical-latticefold257/README.md)。故 \(\|H_T\xi_i\|\) 有共同正下界，归一像与 \(\xi_i\) 的二范差趋零。整层号均为正，SKT28 排除异列间的元，连 \(\tau i\ne i\) 时的 \(R_{i,\tau i}\) 也为零。对中心固定列则直接读对角。因此若 \(q_*\to q_0\in(0,\infty)\)，在同一提取上对每个 \(C\) 和 \(i\in C\)
\[
  0<e^{-C' q_0^2}\le R_{ii}=A_C+B_C
             \le 1-c\min(1,q_0^2)<1 .                            \tag{BRD69}
\]
\(q_*\to0\) 时由 BRD60 每个和为一，\(q_*\to\infty\) 时每个和为零。反过来，只要沿一支 \(q_*\) 有界，BRD67 就让含首列的窗在该支保持正的压缩范数。故在本族上，全部固定正热窗间趋零恰好要求 \(q_*\to\infty\)。

## 10　小半径时保留 BRC31 原权重的独立核查

若 \(R\le\beta^{1/400}\)，可直接取 BRC31 的非负 \(C^2\) 权重 \(F_i=\phi(i/R)\)，支撑于 \([-R,R]^2\)，\(\int|\partial_y\phi|^2>0\)。BRD29、60–61 仍成立。此时不需六阶差分、NT43、46 和二分网格。以下给 BRD40 的替换证明。

在 BRD33 改用 \(n_0=\lfloor\beta^{1/10}\rfloor\)，各点只沿坐标路 \(C_{oz}\) 搬运。仍有 \(\|b\|_1\le C R^2,\ \|w\|_1\le C n_0 R^2\)。在每张试面 \(f\) 取 \(w^f=d_1^* L\mathbf e_f\)。用 NT44 证明第一步即 DX11 的等权版，三色一起估
\[
  \left\|G_f-\sum_p (d_1w^f)_p G_p\right\|_2
       \le C(n_0^{-1/4}+n_0^3/\sqrt\beta).
\]
具体先在 \(f\) 根处估向量误差，再按同一伴随转动搬回 \(o\)。将求和中的搬法换成 \(C_{oz}\)，每项另付 \(C n_0^2/\sqrt\beta\)，用 DX7 和 \(\|d_1w^f\|_1\le C n_0\)。随机换根没有固定任何一个颜色方向。

乘 \(b_f\) 求和后，取 BRD40 中 \(P_z^\alpha=C_{oz}\)。每次比较路只需 \(O(n_0^2)\) 张单位面。作用量微分的换路误差及散度合计二范至多 \(C n_0^2\|w\|_1/\sqrt\beta\)。试面微分也用此粗界，微分试面坐标路只要 \(C n_0\|w\|_1/\sqrt\beta\)。最后乘试面权的一范，得到
\[
 \|D_i-(\mathcal Z_b)_i\|_2\le C R^2\beta^{-1/40},
 \qquad
 \|X_i(\mathcal Z_b)_j-\delta_{ij}\sigma_b^2\|_1
             \le C n_0^3 R^4/\sqrt\beta .                         \tag{BRD70}
\]
第二界至多 \(C\beta^{-19/100}\)，更小于 \(C\log(2R)/R\)。BRD47 的末项改为 \(C R^4 n_0^{-2}=o(1)\)，BRD50 下界直接用 \(\phi\ge0\)。据此沿用 BRD44 后的证明。BRD62 的实层权仍先按绝对值总和归一。

还可只测一色。令 \(z=(\bar Z)_1/\sigma_{\bar Z}\)。对任意有界 \(C^1\) 函数 \(\varphi\) 及有界一阶导数，BRD70 直接给
\[
 |\mathbb E\{z\varphi(z)-\varphi'(z)\}|
 \le C\left(R^2\beta^{-1/40}\|\varphi\|_\infty+
       \frac{n_0^3 R^4}{\sqrt\beta}\|\varphi'\|_\infty\right).
                                                                    \tag{BRD71}
\]
取 \(\varphi(0)=0,\ 0\le\varphi'\le1\)，导数在 \([-\delta,\delta]\) 等于一，在 \([-2\delta,2\delta]\) 外等于零。由 BRD45、50 有 \(\mathbb E|z|\le C\)，故
\(P\{|\bar Z|\le\delta\sqrt{L_N}\}\le C\delta+o(1)\)。
这条独立估计足以让 BRD56 的两项同时趋零。定量 BRD57 仍用三色正则化倒数。

## 11　复算和反查

从项目根运行

~~~bash
python3 -IB math_tools/handoffs/2026-12-15/physical-braid264/check.py --lean
~~~

Python 3、NumPy 和本机已有的 VerifiedCore Mathlib 缓存。Lean 4.32.0，警告视为错误，逐条核公理表。离线，无文件写入。Python 的整数格差、二项式和有理数检验用精确等式，其余是固定种子的双精度恒等式与误差检查。17 组通过，50 条 Lean 引理只见 propext、Classical.choice、Quot.sound。

| 范围 | 复核内容 |
|---|---|
| BRD33–39 | 168 组整数分解，共 443,520 个分量。128 种二项式核、84 项高阶差分、1,043,456 份点对与平移网格 |
| BRD40–51、70–71 | 5,380 只非交换立方，18 组方向导数。1,372 组三色有理数，含 12 组单色导数为负的对照。1,500 个投影符号，384 次时向积分，24 次六阶差分频带检验，439 个时间宽度交叉项 |
| BRD31–32、52–55 | 18 张非交换墙，56,730 张接缝面、795,660 张未动面及 113,460 条切向边。另有三份共轴检验，用正弦精确重建位移。把时路改走转动支撑内时路径确会变 |
| BRD56–61 | 288 组有限转移窗和两个方向的密度检验，96 组多次像的 Gram 界。推前和逆推前在此分开计算 |
| BRD67–69 | 432 次单臂隐藏求和及两半步截断，合计删去 7,668 个端点对。转移核与非负输入均为有限试件 |
| BRD62–66 | 1,746,724 个角函数绕面差和 319 组层对。12,288 份面费用，含 6,144 份一阶绕面差为零的情形。两臂换元在 409,975 个格点上核首墙、外侧列、支撑边界、逆及两半步，另核 54 组尺度代数 |

小格几何检验只查不动列、层距和截断余量，层数可超出渐近公式所用的 \(R/16\)，运算保留 \(4N<R\)。有限差分试件取紧支的 \(C^{11}\) 样条并逐格归一，渐近定理使用同一个固定函数。有限转移矩阵与随机四元数只核恒等式。没有用抽样估计 Wilson 真实概率。Lean 涵盖群乘法、径向导数、有限和的不等式与二阶增量代数，未形式化 Wilson 测度、分析余项、物理热迹或谱极限。
