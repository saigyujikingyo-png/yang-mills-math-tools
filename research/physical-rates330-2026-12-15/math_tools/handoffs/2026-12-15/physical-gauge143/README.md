# 第 143 轮 P2　原 Wilson 的短圆热迹、绕时角费用和长柱反向检验

2026-12-16。接 [FL93–105](../physical-local138/README.md)、[WL37](../physical-walls141/README.md)、[单顶点六面](../../2026-12-14/physical-masslower105/LOCAL.md) 与[六步环多项式](../../2026-12-14/physical-holonomy108/ACTION.md)。本稿的 G 编号仅用于本页。

**结果。** 对四维原 Wilson 基本 \(SU(2)\)，在空间各周期至少 \(2\lceil\beta^3\rceil\) 时，普通热迹主项的格步范围可取任意固定 \(\gamma<1/4\)。FL93–95 的上限是 \(1/20\)，本页在空间宽度上另留了余量。更强的是原场 Polyakov 环的整份有界 Lipschitz 势压强。\(R\to\infty\) 时，在 \(V/R^3\) 的对数速度下，基本表示特征角 \(\phi\) 的费用为
\[
                    \mathcal W(\phi)=\frac{4}{3\pi^2}
                                 \phi^2(\pi-\phi)^2,\quad 0\le\phi\le\pi .
\]
在中间 \(\pi/2\) 处是 \(\pi^2/12\)，两端都是零。给出有限 \(R\) 版本、上界和匹配下界。费用来自**真场的伴随平行移动**。交换群即使给三份相同的自由极化谱，也没有这项绕时角费用。

**原空间动力学。** 第 9 节在相容整除的空间盒用角费用证明中心号的长程有序。保留热短轴 \(R\)，将第一根空间轴作为转移方向，另两边为 \(N_2,N_3\)，中心奇扇区的格步首能量至多 \(\exp[-c\sqrt\beta\,N_2N_3/R^4]\)。第 8 节则把 WL37 的中心化源上端和六面有符号积分送到 \(\gamma<1/4\)。

**范围。** 下文是有限格不等式和由其取限的数学证明，独立于 S1、峰、相选择和共隙。数值脚本只核对局部代数和反向测试。在同一原历史每个固定物理前缀，\(k\) 步为一物理单位且 \(\beta\asymp\log k\)，这里 \(R/k\to0\)。没有把 \(R\) 推到正的物理时长，尚未得到冷端 \(X_n J_n=O(1)\)、\(b_n\to0\) 或单尺度 32。

## 1　量化结论

四维周期格时间 \(R\)，空间三边 \(N_i\)，\(V=\prod_i N_i\)。各正向边取概率 Haar，单位四元数 \(U\)，基本面每张计一次。时间长二时两条同端点时间边仍各自保留。记
\[
 \begin{split}
 S&=\sum_p(1-\operatorname{Re}P_p),\qquad
 \phi_x=\arccos\operatorname{Re}\prod_{b=0}^{R-1}U_0(b,x),\\
 Z_R[f]&=\int\exp\{-\beta S+R^{-3}\textstyle\sum_x f(\phi_x)\}\,dU,\qquad
 \mathsf K(R)=Z_R[0]/\lambda_{\max}^R .
 \end{split}                                                       \tag{G1}
\]
\(\lambda_{\max}\) 是同一空间及耦合的一步普通 Wilson 转移最大根。保留全 Gauss 空间、全部重数，角按基本表示，伴随转角为 \(2\phi\bmod 2\pi\)。令 \(\int_\xi\) 表 \([-\pi,\pi]^3\) 上的归一积分，
\[
 \begin{split}
 &\cosh\omega(\xi)=1+2\sum_{j=1}^3\sin^2(\xi_j/2),\qquad
 p_0=3\log\frac{(2\pi/\beta)^{3/2}}{2\pi^2}-3\int_\xi\omega ,\\
 &H_R(\phi)=-2\int_\xi\log(1-e^{-R\omega})
                  -4\int_\xi\log|1-e^{-R\omega+2i\phi}|,\\
 &\mathcal W_R(\phi)=R^3[H_R(0)-H_R(\phi)]
       =4R^3\sum_{j\ge1}\frac{1-\cos(2j\phi)}{j}
                                      \int_\xi e^{-jR\omega}.
 \end{split}                                                       \tag{G2}
\]
因为 \(\omega\asymp|\xi|\)，最后一行各项有 \(Cj^{-4}\) 的一致上端，一阶导有 \(Cj^{-3}\) 上端。且 \(\mathcal W_R\ge c\sin^2\phi\)，只取 \(j=1\) 即得。

**定理。** 固定 \(0<\gamma<1/4\) 及 \(B<\infty\)。存在 \(c>0\)，对所有充分大 \(\beta\)，整数 \(2\le R\le\beta^\gamma\)，\(N_i\ge2\lceil\beta^3\rceil\)，\(\|f\|_\infty+\operatorname{Lip} f\le B\)，一致有
\[
 \boxed{\quad
 \frac{R^3}{V}\log Z_R[f]
     =R^4p_0+\max_{0\le\phi\le\pi}\{R^3 H_R(\phi)+f(\phi)\}
                     +O_B(\beta^{-c}) .
 \quad}                                                           \tag{G3}
\]
相应地，\(\rho_R\) 为普通圆，
\[
 \begin{split}
 &\frac{\log\mathsf K(R)}{V}=H_R(0)+O(R^{-3}\beta^{-c}),\\
 &\frac{R^3}{V}\log E_{\rho_R}
          \exp\{R^{-3}\textstyle\sum_x f(\phi_x)\}
                =\max_\phi(f(\phi)-\mathcal W_R(\phi))+O_B(\beta^{-c}).
 \end{split}                                                       \tag{G4}
\]
取 \(f=\mathcal W_R\) 后用 Jensen、平移和 Markov，得到
\[
 E_{\rho_R}\sin^2\phi_0\le C\beta^{-c},\qquad
 \rho_R\left\{V^{-1}\textstyle\sum_x\mathcal W_R(\phi_x)\ge u\right\}
       \le \exp[-(u-C\beta^{-c})V/R^3].                            \tag{G5}
\]
这里和下文可减小 \(c\)。任一指定角 \(\theta\) 还有反向不等式
\[
 \rho_R\{\max_x|\phi_x-\theta|\le C R\beta^{-1/2}\log\beta\}
         \ge \exp[-(\mathcal W_R(\theta)+C\beta^{-c})V/R^3].
                                                                    \tag{G6}
\]
所以 G5 的费用在定角约束下有相合下端。中心翻转使单点角律关于 \(\pi/2\) 对称。G5 本身不决定不同位置选择哪一端，空间长程结论在第 9 节。

**读法。** G3 的实质是以远大于 \(R\) 的格盒作**规范坐标**，保留相邻小盒间的原面。只在宽 \(\asymp\beta^3\) 的大盒间作粗切割。规范截面与物理高频都留下少数低方向。对高频，先在凸域内证实际权的方差上端，再把面值沿一族点规变转到条件均值处的切空间投影，按真实方差付投影体积。若把整只图的半径平方付给每一根边，就不能得到上述 \(1/4\) 的范围。

## 2　带源圆的大场及尺度

设
\[
 \eta=(1/4-\gamma)/100,\quad b=\beta^\eta,\quad
 L=\lceil\beta^3\rceil,\quad r=\lceil R b\rceil,\quad
 \tau=1/r,\quad e=\beta^{-1/2} b,\quad d_0=C e r^2/R,\quad d=b^4 d_0 .
                                                                    \tag{G7}
\]
\(d_0\) 中常数预置充分大。会用到 \(b^3 r d=o(1)\)、\(d^2=o(e)\)、\(e r^2=o(1)\)、\(R d=o(1)\)，均有负幂余量。每一空间轴分为顶点数在 \([L,2L]\) 的段，大盒 \(Q\) 为三段乘整个时间圆。盒内顶点数 \(M\)，正边数 \(E\)，自由空间边界，仍绕时间。故 \(E=4M-O(M/L)\)，\(M\le C\beta^{10}\)。下文记
\[
 v(s)=s^3\min(s,R),\quad
 q=M(1/v(r)+1/L),\quad
 J=1+\log\beta+r/R .
\]
\(q\) 为计数上端的尺度，可取上整。所有 \(O(q\log\beta+M e^2 J)\) 费用均为 \(O(M R^{-4}\beta^{-c})\)。

**带源的单面尾。** 在 G1 的带源真圆上仍有
\[
             E_f\exp\{\beta(1-\operatorname{Re}P_p)/2\}\le C .
                                                                    \tag{G8}
\]
取面内任一空间轴作转移方向，源成为每张片上相同的正乘子，每条整列的时间边全在片内。按 [FI93](../physical-field129/README.md)，只需把对应一步的一根电卷积从 \(\beta\) 换到 \(\beta/2\)。给出这个用法的证明。单边核 \(k_s=\exp[-s(1-\operatorname{Re}U)]\) 的质量 \(c_s\asymp s^{-3/2}\)（\(s\ge1\)），由 \(\sin^2 t\) 角密度积分。归一卷积在维数 \(j\) 的不可约分量上为 \(I_j(s)/I_1(s)\)，由特征标 \(\sin(jt)/\sin t\) 积分分部得到，\(I_j\) 为 \(e^{s\cos t}\) 的第 \(j\) 个 Fourier 系数。该比值非负且递增。逐项取 \(I_{l+1}/I_l\)，用 \(I_l\) 的 \(s^l\int_{-1}^1 e^{sz}(1-z^2)^{l-1/2}dz\) 表示（相乘常数由幂级数给出），得此比恰为该积分归一后的 \(z\) 均值，导数是方差。故变核在算子序下至多是原核的 \(c_{\beta/2}/c_\beta\) 倍。张量积、投点规、两端乘相同的半片权保持此序，最后配普通带源转移的正幂取迹即证。G8 不要求 \(f\) 的 Fourier 系数有符号。

称盒好，当其中所有面满足 \(|1-P_p|\le e\)。G8 给每盒坏概率 \(\le \exp(-c b^2)\)。按体积加权 Markov，至少一半的总积分来自坏盒体积比不超过 \(\exp(-c' b^2)\) 的场。上端删跨盒面，坏盒以积 Haar 及源最大值支付，再按所有坏盒名单相加。共有至多 \(2^{V/L^3}\) 种，坏盒损失按每顶点 \(O(\log\beta)\) 足够。下端对所有跨盒边直接取积 Haar，跨盒面按每张 \(2\beta\) 支付。两端每格点额外费用合计
\(O(e^{-c'b^2}\log\beta+L^{-3}+\beta/L)\)。
本法不需要将 G8 用到开盒或任意固定墙上。


## 3　小曲率图及线性算子

### 3.1　用 \(O(q)\) 个群值覆盖好盒

每只好盒有一族预置好联络 \(U^0\)，个数至多 \(\exp(Cq\log\beta)\)，使任一好场 \(U\) 有一份点规变满足
\[
       \max_a |(g\cdot U)_a-U^0_a|\le d_0 .                      \tag{G9}
\]
\(a\) 此处指标记边，\((g\cdot U)_{xy}=g_x U_{xy}g_y^{-1}\)。

证明如下。在空间三个方向用长 \(\asymp r\) 的相叠方盒，时间用有界数目的长 \(\asymp R\) 的开弧。取各自乘积。可取空间分段长 \(r\) 到 \(2r\)，向外多留 \(\lfloor r/3\rfloor\) 格并截于真边界，时间 \(R\ge32\) 时分成四段再各留 \(\lfloor R/8\rfloor\) 格。权用到补集的截断距离帽再归一，使和一、每根边上的权差 \(O(1/R)\)，且非零权的点连同相邻点都在本图。对 \(R<32\) 直接用一片及两邻片的时间覆盖提升，权仅取中片。时间二时两个邻片是同一片的不同提升。每次给边的两个端点作权差比较，均选定包含这条有向边的提升，因而不必把两份邻片的标架当作相同。各图按坐标路规到角点，每条边偏离一至多 \(C r e\)。把一格同其余坐标段逐次换序，每次只扫长 \(O(r)\) 的一格宽面带即可。

在每个交叠连通片上，两图标架的过渡群元沿边变化 \(\le C r e\)。每个交叠片格径 \(O(r)\)，所以给一个位置的 \(e\) 精度网格值，就确定整片到 \(C r^2 e\)。覆盖提升间按对应的时间平移另计，次数有界。每图只遇有界个邻图，合计 \(O(M/(Rr^3))\) 个网格值。选取每个非空表中的一个真实好联络为代表。两份同表场在各图内有从一份到另一份的点变换 \(k_i(x)\)，使图内对应边相差至多 \(C r e\)，在交叠处不同 \(k_i(x)\) 相差至多 \(C r^2 e\)。确实取两套标架的逆乘积即可。按上述帽权将 \(k_i(x)\) 在四元数中求平均，再除以模。平均模至少 \(1-Cr^2e\)。比较一根边两端的平均值，权相同的部分付 \(C r e\)，权差项因和为零只付 \(C r^2 e/R\)。单位化映射在模大于 \(1/2\) 上有界 Lipschitz，且与两边群乘对易。这得 G9。这里比较的是同表两份场，未要求在时间全圈选出接近一的平坦联络。

### 3.2　Hodge 矩阵与面差

对任意盒内场 \(U\) 用左平凡化实三色坐标。\(X_i(x)=\operatorname{Ad}U_i(x)\)，
\[
     (D_U h)_i(x)=h(x)-X_i(x)h(x+\hat i),\qquad
     \Delta_U=D_U^*D_U .
\]
对 \(i<j\) 取 \(Q_1=U_i(x)U_j(x+\hat i)\)，\(Q_2=U_j(x)U_i(x+\hat j)\)，
\[
     F_p=Q_1-Q_2\in\mathbb R^4,\quad S_Q=\tfrac12\|F\|^2,\quad
     B_U=\partial_{\rm left} F,\qquad
     G_U=B_U^*B_U+D_U D_U^* .                                    \tag{G10}
\]
若 \(\|F\|_\infty\le C e\)，有
\[
   \|B_U D_U\|\le C e,\qquad
   G_U=\mathcal A_U+\mathcal C_U+\mathcal R_U,\quad
   \|\mathcal C_U\|\le C e,\quad\|\mathcal R_U\|\le C e^2 .        \tag{G11}
\]
这里 \(\mathcal A_U\) 按边方向分块，\(\mathcal C_U\) 只有异方向块，\(\mathcal R_U\) 只有同方向块。块 \(i\) 的 \(\mathcal A_U\) 是该向边阵列上两份平行移动 Laplace 阵的平均。一份使用边起点处的 \(X_j(x)\) 作第 \(j\) 向的搬运，一份用终点处的
\(X_i(x) X_j(x+\hat i) X_i(x+\hat j)^*\)。
两份在 \(j=i\) 时相同。沿开方向 \(i\) 用缺一排的边格，两端朝外的相邻值取零，即 Dirichlet，其他开方向用自由端点，时间始终周期。

核算第一式时 \(F_p\) 在点规下只作首尾两端群乘，导数每行只含两端，重叠有界。写
\(\xi=a_i(x)+X_i(x)a_j(x+\hat i)\)，
\(\zeta=a_j(x)+X_j(x)a_i(x+\hat j)\)，
\(Q_1Q_2^{-1}=s+w\)，实部 \(s\)，虚部 \(w\)，则
\[
 \begin{split}
 |(B_U a)_p|^2&=|\xi|^2+|\zeta|^2-2\xi^\top C_p\zeta,\quad
                  C_p=s I+[w]_\times,\\
 C_p&=\tfrac12(I+\operatorname{Ad}(Q_1Q_2^{-1}))+O(e^2).
 \end{split}                                                       \tag{G12}
\]
后一行用 \(\frac12(I+\operatorname{Ad}(s+w))=s^2 I+ww^\top+s[w]_\times\)。同向对边的交叉项给 G11 中的两份平均，沿本向的差分来自 \(D_U D_U^*\)。不同方向的两边只在共顶点时相互作用，在 \(F_p=0\) 时两项抵消。可在该面以点规变使三边为一，第四边距一 \(O(e)\)，故剩余 \(O(e)\)。由于局部次数有界，逐项估计给所写的算子范数。边界同理，每对不同方向的相邻边仍共一张面。方向相同且时间二时两个邻项按各自的边计。

### 3.3　谱计数和截断行列式

写 \(\ell(A)=\operatorname{Tr}\log\max(A,\tau^2 I)\)，在每个本征值上取最大。对 \(\Delta_U,\mathcal A_U\) 及给空间补边后的周期 \(\Delta_U^{\rm per}\)，一致有
\[
 \begin{split}
 \#\{\lambda\le C_0\tau^2\}&\le C(C_0) M/v(r),\\
 \sup_z[(A+\tau^2)^{-1}]_{zz}&\le C,\qquad
                  \operatorname{Tr}(A+\tau^2)^{-2}\le C M J .
 \end{split}                                                       \tag{G13}
\]
\(z\) 是任一坐标。证明用 \(K=I-A/16\) 的非负谱。块矩阵元的范数逐项受自由标量懒游走支配，因各搬运的范数至多一，Dirichlet 只会删项。在 \(1\le n\le r^2\) 上对角至多 \(C/v(\sqrt n)\)。可直接用余弦或周期 Fourier 基，每轴归一本征函数平方 \(\le C/\text{轴长}\)，本征值为 \(4\sin^2(\xi_j/2)\) 的和，\((1-\lambda/16)^n\le e^{-n\lambda/16}\)。\(n>r^2\) 用 \(n=\lfloor r^2\rfloor\) 的对角上端。取 \(n\asymp r^2\) 给计数，几何级数展开 \((A+\tau^2)^{-1}\) 及其平方（另多 \(n+1\)），即得 G13。G11 与 \(e=o(\tau^2)\) 使同样三项也适用于 \(G_U\)。

关键比较为
\[
 \boxed{\quad
       \ell(G_U)\ge4\ell(\Delta_U)-C(q\log\beta+M e^2 J) .
 \quad}                                                           \tag{G14}
\]
先将 \(\mathcal A_U\) 每个方向块低于 \(\tau^2\) 的根抬到该值，记 \(\widehat{\mathcal A}\)。秩 \(O(q)\) 的改变使 \(\ell\) 改变至多 \(Cq\log\beta\)，由特征值交错，适用于有界正矩阵，补零换维也同样收费。在抬起后的矩阵上展开
\(\log\det(\widehat{\mathcal A}+\mathcal C+\mathcal R)\)。
相对扰动范数 \(O(e/\tau^2)=o(1)\)，异向一次迹为零。同向一次项和全部二阶以上余项合计至多
\(C e^2[\operatorname{Tr}\widehat{\mathcal A}^{-1}+
            \operatorname{Tr}\widehat{\mathcal A}^{-2}]\)。
这用 \(|\log(1+x)-x|\le Cx^2\)，以及在对角基将两个逆权之积按平方平均控制。故 \(\ell(G_U)\ge\ell(\mathcal A_U)-O(q\log\beta+M e^2 J)\)。

把盒补成空间周期，添边任取，只用于比较矩阵。四个方向块及点 Laplace 仅有 \(O(M/L)\) 个边界行列发生变化。在周期阵上每个方向块恰为 \(\Delta^{\rm per}\) 与其酉共轭的平均，终点平移再按 \(X_i\) 搬运即为此酉。先将两阵相应低根抬到 \(\tau^2\)，平均后用 \(\log\det\) 凹性，再按秩付回。凹性可由对正线段的二阶导 \(-\operatorname{Tr}(A^{-1/2}A'A^{-1/2})^2\) 看出。四块相加得 G14。若 \(F=0\)，G11 中两误差消失且两种搬运相同，G14 为双向误差 \(O(q\log\beta)\)。

### 3.4　点规方程需要的最大范数

取固定光滑函数 \(\chi\)，在 \([0,1]\) 为零，\([4,\infty)\) 为一，取值于 \([0,1]\)。用
\[
  \mathcal L_U=\chi(\Delta_U/\tau^2)\Delta_U^+D_U^* .
\]
上标 \(+\) 是 Moore–Penrose 逆。若 \(\|F\|_\infty\le C e\)，则
\[
 \|\mathcal L_U\|_{\infty\to\infty}\le C b^3 r,\qquad
 \|D_U\mathcal L_U\|_{\infty\to\infty}\le C b^3,\qquad
 \|\mathcal L_U\|_{2\to2}\le r,\quad
           \operatorname{Tr}(\mathcal L_U^*\mathcal L_U)^2\le CMJ .
                                                                    \tag{G15}
\]
最后两式由 G13 和奇异值分解。这里 \(\operatorname{Tr}(\mathcal L_U^*\mathcal L_U)^2\) 表示先平方矩阵后取迹。

证明前两式。将每个开轴 \(0,\ldots,n-1\) 以 \(0,\ldots,n-1,n-1,\ldots,0\) 加倍，折返点的连接边放一，反向读逆，面仍小。点函数偶延拓，边按有向差分反射，折返边为零。对 \(D^*\) 的反射还需把反向边值按该边逆搬运再取负，此时散度也偶延拓。点谱函数与这种延拓相容。局部估计因而可在覆盖格中做。

若 \(u\) 在 \(\Delta_U\le C_0/s^2\) 的谱子空间，\(1\le s\le r\)，由 G13 证明中的对角估计
\[
    \|u\|_\infty+s^2\|\Delta_Uu\|_\infty\le C v(s)^{-1/2}\|u\|_2,
 \quad
    \|D_Uu\|_\infty\le C\,\frac{\log(2+s)}{s\sqrt{v(s)}}\|u\|_2.     \tag{G16}
\]
给第二式的细节。固定一条边，在其周围半径 \(3s+10\) 的覆盖盒用坐标路标架，所有搬运距一 \(O(se)\)，即局部 \(D_U=D+T\)，\(D\) 现在指普通点差分。以标量光滑截断 \(\zeta\) 取中心一、半径 \(2s+4\) 外零，一、二阶差分界 \(C/s,C/s^2\)。有
\[
 \Delta(\zeta u)=g+D^* h,\quad
 \|g\|_\infty\le C(\|\Delta_U u\|_\infty+s^{-2}\|u\|_\infty
                                +s e\|D_Uu\|_\infty),\qquad
 \|h\|_\infty\le C(s^{-1}+s e)\|u\|_\infty .
\]
确实 \(\Delta u=\Delta_Uu-D^*Tu-T^*D_Uu\)，乘帽移过散度只多 \(C e\|u\|_\infty\)。截断本身的交换子
\(\sum_{y\sim x}(\zeta_x-\zeta_y)u_y\)
可写成边流 \((\zeta_x-\zeta_y)(u_x+u_y)\) 的散度减 \(u_x\Delta\zeta_x\)。以上均在该标架下，截断后补零。

标量 \(K_0=I-\Delta/16\) 在无限格的一阶、二阶差分核绝对和分别至多 \(C(1+n)^{-1/2},C(1+n)^{-1}\)，这里核取 \(K_0^n\)。每一步先均匀选一轴，再以 \(1/4,1/2,1/4\) 左、停、右。给该轴分到的步数 \(m\)，一维分布是平移二项式，邻差绝对和由单峰性至多 \(C/\sqrt{1+m}\)，对二项步数再平均即可。二阶把卷积平分，各段各差一次。对 \(\zeta u\) 用
\(I=K_0^{\lceil s^2\rceil}+\sum_{n<\lceil s^2\rceil}K_0^n\Delta/16\)
再差一次，故中心梯度至多
\(C(s^{-1}\|u\|_\infty+s\|g\|_\infty+\log(2+s)\|h\|_\infty)\)。
换回协变梯度多 \(Cse\|u\|_\infty\)。取最大片并吸收 \(Cs^2e=o(1)\) 即 G16。

最后把 \(\chi(\lambda/\tau^2)/\lambda\) 按 \(s=r, r/2,\ldots\) 展为 \(s^2 g(s^2\lambda)\) 的和，\(g(u)=(\chi(u)-\chi(u/4))/u\) 支于 \([1,16]\)，最末有界尺度照常取。对 \(j=0,1\)，\(D_U^j g(s^2\Delta_U)D_U^*\) 的每行二范至多
\(C s^{-1-j}\log(2+s)/\sqrt{v(s)}\)，由 G16 和右侧带限的 \(D_U^*\) 范数。其行绝对和至多再乘 \(C b^2\sqrt{v(s)}\)，另加任意负幂小的误差。为核实，把 \(g(s^2\lambda)\) 用次数 \(\lceil bs\rceil\) 的多项式逼近。令 \(\lambda=8(1-\cos t)\)，函数支长 \(O(1/s)\)，第 \(k\) 阶导数至多 \(C_k s^k\)。余弦级数截断绝对误差由分部积分至多 \(C_k b^{1-k}\)，对给定 \(\eta\) 可取 \(k\) 足够大。多项式核行仅在图距 \(\lceil bs\rceil+2\) 内非零，点数至多 \(C b^4 v(s)\)，图外余项由 \(M\le C\beta^{10}\) 支付。乘回 \(s^2\)，在这些尺度求和，以 \(b\) 吸收对数，证毕。

## 4　截面与轨道积分

本节 \(P\) 表 \(\Delta_0=\Delta_{U^0}\) 的 \(\lambda\ge 4\tau^2\) 子空间的正交列基。\(D_0=D_{U^0}\)，取
\(H=D_0P(P^*\Delta_0P)^{-1/2}\)，\(\mathcal S=(\operatorname{im}H)^\perp\)。
写 \(U(a)_j=\exp(a_j)U_j^0\)，并用 \(W(a)\) 表逐边指数映射的左平凡化导数。这里 \(a_j\in\mathbb R^3\) 未乘 \(\sqrt\beta\)，\(\|a\|_\infty\le 3d\) 时 \(W=I+O(d)\)，\(\|W\|\le1\)，各局部导数到固定阶均有界。确实 \(W(a_j)\) 是 \(\operatorname{Ad}_{\exp(t a_j)}\) 在 \(0\le t\le1\) 的平均。Haar 非常数部分为 \(\det W\)。

### 4.1　存在截面代表

G9 的小场 \(a^0\) 再作一个点规变后可取 \(a\in\mathcal S,\ \|a\|_\infty<d/4\)。为证，取点规 \(g_x=\exp h_x\)。新对数在每根边上是
\[
 a^0+D_0h+N(h),\qquad
 \|N(h)\|_\infty\le
 C(\|h\|_\infty+\|a^0\|_\infty)(\|D_0h\|_\infty+\|a^0\|_\infty).
\]
这是 \(\log(\exp u\exp z\exp(-v))\) 的局部展开，\(u=h_x,v=X^0_j(x)h_y\)。余项在 \(z=0,u=v\) 恒零，且在原点无一次项。将 \(u,z,u-v\) 作为变量，二阶导有界，所以两点差也满足对应乘积差上端，每个因子轮流换成差，另一个取两点上界。解
\[
            h=-\mathcal L_{U^0}(a^0+N(h)).
\]
以 \(r^{-1}\|h\|_\infty+\|D_0h\|_\infty\) 作范数，G15 使右端在半径 \(C b^3d_0\) 球中自映且收缩，因为 \(C b^6 r d_0=o(1)\)。由 \(\chi=1\) 的高频段可知所得新对数满足 \(H^* a=0\)。小量均有余量。

### 4.2　体积因子和两侧不等式

令 \(B_0=B_{U^0}\)，定义凸域及权
\[
 \begin{split}
 \Omega&=\{a\in\mathcal S:\ \|a\|_\infty<d,\ 
                      \|F(U^0)+B_0 a\|_\infty<3e\},\\
 N_a&=H^* W(a)^{-1}D_{U(a)}P,\qquad
 w(a)=\det W(a)\ |\det N_a|.
 \end{split}                                                       \tag{G17}
\]
上一节得到的好场代表处于严格内区，因 \(d^2=o(e)\)。全域 \(\|F(U(a))\|_\infty\le4e\)。\(N_a=(P^*\Delta_0P)^{1/2}+O(d)\)，故最小奇异值 \(\ge\tau\)。\(m=3M\)，\(m_h=\dim P\)，\(m-m_h=O(q)\)。截面体积用诱导欧氏测度。

对非负规不变连续 \(\Phi\)，所需的是以下两式。第一式对每个 G9 中心，左边取它覆住的好场。第二式在空间边为一且时间只有一道缝为固定 \(h\) 的平坦中心成立，\(\alpha=\beta^{-1/2}\log\beta\)。
\[
 \begin{split}
 \int_{\rm covered}\Phi(U)\,dU
    &\le e^{Cq\log\beta}(2\pi^2)^{M-E}
                     \int_\Omega \Phi(U(a))w(a)\,da,\\
 \int\Phi(U)\,dU
    &\ge e^{-Cq\log\beta}(2\pi^2)^{M-E}
        \int_{a\in\mathcal S,\ \|a\|_\infty<\alpha}
                            \Phi(U(a)) w(a)\,da .
 \end{split}                                                       \tag{G18}
\]
下式可将左侧限在含此小图所有规轨道的可测集合内。

给出证明，以免把一个局部截面当成全局单值规约。在全边对数空间取 G17 同样的两个开条件（下式只用半径 \(\alpha\)）。对一个场将所有点规变后的 \(a\) 作如下积分
\[
 I_\delta(U)=\int_{G^M}1_{\rm open}(a)
       \frac{1_{\{|H^*a|_2<\delta\}}}{\operatorname{vol}_{m_h}(\delta)}
                                      |\det N_a|\,dg .             \tag{G19}
\]
球体积为实欧氏体积，\(dg\) 为积概率 Haar。先按 \(U\) 积再送 \(\delta\downarrow0\)，由规不变性和正交分解，极限是
\((2\pi^2)^{-E}\int_{\mathcal S\cap{\rm open}}\Phi(U(a))w(a)\,da\)。
固定格后再取此极限。两个约束的边界在截面零测，因各自是有限行非恒定二次等式，恒定行严格在内。

对上式，每个被覆场有上述内区代表 \(a_*\)，在送入此代表的点规变 \(g_*\) 的左邻域用 \(g=(\exp\psi)g_*\) 作坐标。将 \(\psi=P y+P^\perp z\) 正交分解，考察 \(y\mapsto H^*a(\psi)\)。在零处值零且导数 \(N_{a_*}\)，其逆范数 \(\le1/\tau\)。在二范半径 \(\beta^{-40}\) 球内导数变化 \(O(\beta^{-40})\)，由逐边局部性及列基的二范等距。固定 \(|z|_2\le\beta^{-45}\)，沿零点导数作压缩迭代，即可覆盖 \(|H^*a|\le\beta^{-46}\)，且在该球内单射。导数行列式与 \(|\det N_a|\) 之比在 \([1/2,2]\)，点指数映射的 Haar 雅可比非常数部分亦然，因为维数 \(O(\beta^{10})\)。\(z\) 球体积至少 \(e^{-Cq\log\beta}\)，故 \(I_\delta\ge(2\pi^2)^{-M}e^{-Cq\log\beta}\)。积分即得第一式。

反向要限制重数。对给定 \(U\)，把送入小图的点规变按空间步长 \(r\) 的网点（时间只取一片）处的群值分组，网值精度 \(\alpha\)。组数至多 \(e^{Cq\log\beta}\)。一组内任选 \(g_0\)，写其余为 \(\exp\psi\,g_0\)。因两场均在小图，两个规变之左商沿每根边按中心 \(U^0\) 搬回后相差 \(O(\alpha)\)。从已给网点走至任意点只需 \(O(r)\) 步，故主对数满足
\[
                \|\psi\|_\infty\le C r\alpha,\qquad
                      \|D_0\psi\|_\infty\le C\alpha .
\]
取这两个凸约束的整个交。其上 \(a(\psi)\) 仍是 \(O(\alpha)\) 的小对数，直接从
\(\exp u\exp a(0)\exp(-v)\) 及 \(u-v=O(\alpha)\) 得到。固定 \(z\) 后 \(y\mapsto H^*a\) 的导数为
\[
      H^*W(a)^{-1}D_{U(a)} W_{\rm pt}(\psi)P ,
\]
\(W_{\rm pt}\) 为逐点指数导数。右乘 \((P^*\Delta_0P)^{-1/2}\) 后距一 \(O(r\alpha)\)。确实在每边上
\(D_0 W_{\rm pt}(\psi)=W_{{\rm pt},x}(\psi)D_0+O(\alpha)\)，用的是共轭等变和 \(\|D_0\psi\|_\infty\) 上端。故在每个凸截面上单射。

还需控制体积比而非只估每个奇异值。写
\(D'=H^*W(a)^{-1}D_{U(a)}\)。则
\[
 N_a^{-1}D' W_{\rm pt} P
  = [I,\ N_a^{-1}D'P^\perp]\,[P,P^\perp]^* W_{\rm pt} P .
\]
第二块 \(N_a^{-1}D'P^\perp=O(r\alpha)\)，由 \(H^*D_0P^\perp=0\)。在 \([P,P^\perp]\) 基下，将 \(W_{\rm pt}\) 左乘以上三角单位块阵、上右块取此第二块，所得矩阵距一 \(O(r\alpha)\)，左上块正是上式。故 \(\det W_{\rm pt}\) 除以该左上块行列式等于低维 Schur 补行列式，绝对值至多 \(C^{m-m_h}\)。按 \(y\) 换元，剩余 \(z\) 的体积至多 \((C\sqrt M)^{m-m_h}\)，合并所有组有 \(I_\delta\le (2\pi^2)^{-M}e^{Cq\log\beta}\)。积分给第二式。若左端只取含原小图全部轨道的集合，先在 G19 取任意 \(0<\alpha'<\alpha\) 作为半径。给定有限格和此半径，对所有充分小的 \(\delta\)，每个有贡献的场均可再用一个小点规变使 \(H^*a=0\)，且范数仍小于 \(\alpha\)。这是前述沿 \(N_a\) 的压缩迭代，其所需二范位移至多 \(C\delta/\tau\)。故先送 \(\delta\downarrow0\)，再由内侧令 \(\alpha'\uparrow\alpha\) 即可。尤其没有把 \(O(r\alpha)\) 直接按 \(M\) 次相乘。

## 5　高频积分的上界

本节只对 G17 的小图作计算。源最后按每个图的角范围加入，不对它求导。记 \(A_0=B_0|_{\mathcal S}\)，令 \(T\) 为 \(A_0\) 的右奇异值 \(\ge 2\tau\) 的正交列基，\(l\) 为列数。其余列为 \(T'\)，数目记 \(l'\)。在 \(\mathcal S\) 上有 \(\|D_0^*a\|\le2\tau\|a\|\)，故由 G11、G13，
\[
 l'=O(q),\qquad A=B_0 T,\qquad
 T(A^*A)^{-1}T^* \preceq C(\mathcal A_0+\tau^2)^{-1}.
                                                                    \tag{G20}
\]
计数在低奇异子空间上用极小极大得到。最后一式按二次型理解，因在 \(T\) 像上 \(G_0+\tau^2\preceq C B_0^*B_0\)，再用逆二次型的变分表示。下标零表示在中心联络求值。

固定 \(T'\) 坐标，在非空截面上写 \(a=a_{\rm low}+Tz\)。令 \(p\) 为密度正比于 \(w(a)\exp[-\beta\|F(U(a))\|^2/2]\) 的 \(z\) 概率，\(z_* = E_p z,\ a_*=E_p a\)。星号下标表示在 \(U(a_*)\) 处取值。证明
\[
 \boxed{\quad
 \log\int w(a)e^{-\beta\|F(U(a))\|^2/2}\,dz
 \le \frac l2\log(2\pi/\beta)-\ell(\Delta_*)
              +C(q\log\beta+M e^2 J).
 \quad}                                                           \tag{G21}
\]
全部常数与低坐标无关。这里 \(\Delta_*\) 仍是实际联络的协变 Laplace 阵。

### 5.1　条件协方差

对任意边方向 \(v\)，在整图上有
\[
          |\partial_v^2\log w|\le C\|v\|_2^2 .                    \tag{G22}
\]
对 \(\det W\) 由逐边光滑性成立。对 \(N_a\)，由 G17 和 \(d=o(\tau)\)，
\[
 \sup_j\|\operatorname{row}_j(P N_a^{-1})\|_2\le C .
\]
确实 \(N_a=(I+O(d/\tau))(P^*\Delta_0P)^{1/2}\)，原逆行二范平方受 G13 控制。\(D'=H^*W^{-1}D_{U(a)}\) 去掉左侧 \(H^*\) 后为有界局部矩阵，一、二阶导每行局部系数分别受 \(C|v_j|,C|v_j|^2\) 控制。故 \(\|\partial_v N_a N_a^{-1}\|_{\rm HS}^2\le C\|v\|_2^2\)，二阶导乘逆的迹的绝对值也至多 \(C\|v\|_2^2\)，逐行同 \(H\) 的行二范相乘即可。用行列式求导得 G22。

\(\partial_a F=B_UW(a)=B_0+O(d)\) 为算子范数界。作用 Hessian 在 \(z\) 上是此导数限在 \(T\) 后的 Gram 阵加范数 \(O(e)\) 的矩阵，后者由 \(\|F\|_\infty\le4e\) 和二阶导局部性得到。故
\[
 \partial_z^2(-\log p)\succeq c\beta A^*A,\qquad
       \operatorname{Cov}_p z\preceq C\beta^{-1}(A^*A)^{-1}.      \tag{G23}
\]
最后一步也适用于任意凸截面。给出理由。若负对数 Hessian 至少 \(H_1>0\)，把密度写成 \(e^{-z^\top H_1 z/2}u(z)\)，域外 \(u=0\) 后仍对数凹。平移高斯中心后的积分对中心对数凹。逐次积掉一坐标即可证明，取两截面的归一密度用一维单调等分位映射 \(y(x)\)，在中间截面用 \((1-t)x+ty(x)\) 换元，其导数 \((1-t)+t y'\ge (y')^t\)，代联合对数凹即得积分下界。零端点按内区取限。对线性倾斜配方，归一对数矩母函数减 \(\xi^\top H_1^{-1}\xi/2\) 因而凹，在零点二次求导得协方差界。

### 5.2　均值处先消去高频点规方向

令 \(L_*=\mathcal L_{U(a_*)}\) 如 G15，定义线性算子及移动的点规
\[
 Q=L_* W_* T,\qquad h(z)=Q(z-z_*),\qquad
 \widetilde F(z)=F(\exp(-h(z))\cdot U(a)).
\]
本小节 \(Q\) 为线性算子。每个面只是将 \(F_p(U(a))\) 左右各乘一只单位四元数，故二范不变。由 G15 有
\[
 \|h\|_\infty\le C b^3 r d=o(1),\quad \|Q\|\le Cr,\quad
 E_p(\|z-z_*\|^2+\|h\|^2)\le C M J/\beta .                        \tag{G24}
\]
末式用 G23，\(\operatorname{Tr}(A^*A)^{-1}\le CM\)，以及
\(\operatorname{Tr} Q^*Q(A^*A)^{-1}\le
  [\operatorname{Tr}((Q^*Q)^2)\operatorname{Tr}((A^*A)^{-2})]^{1/2}
  \le CMJ\)，由 G13、G15、G20。

在均值处的导数为
\[
       Y_*= B_* (I-D_* L_*) W_* T .                               \tag{G25}
\]
在其像中取正交列基 \(O\)，令 \(Y(z)=O^*\widetilde F(z)\in\mathbb R^l\)，\(K_z=\partial_zY(z)\)。在星号处 \(K_* = O^*Y_*\)。这是方阵，且 \(K_*^*K_*\asymp A^*A\)。确实 \(\|Y_*-A\|\le C(d+e r)=o(\tau)\)，因为 \(B_*D_*\) 的范数是 \(O(e)\)。在整个凸截面上
\[
          \|(K_z-K_*)K_*^{-1}\|
             \le C(d r+e r^2+\|h(z)\|_\infty)=o(1).
\]
微分打在两个点规因子上至多付 \(C e\|Q\|\|K_*^{-1}\|\)，打在面上时其余旋转距一 \(O(\|h\|_\infty)\)，而 \(\|B_U W T K_*^{-1}\|\le C\)。因此 \(Y\) 单射，沿两点连线积分即可。

下面把行列式精度从整图半径改成实际方差。对任意 \(z\) 方向 \(v\) 有
\[
 |\partial_v^2\log|\det K_z||\le C J(\|Tv\|_2^2+\|Qv\|_2^2).      \tag{G26}
\]
为核算，面 \(p\) 处记 \(u_p\) 为该面的四个 \(|(Tv)_j|\) 及两个端点 \(|(Qv)_x|\) 之和。将导数写为
\[
 K_z=O^*(M_1(z)T+M_2(z)Q),
\]
其中 \(M_1,M_2\) 分别是将规旋后的面值对边对数、两端规参数的导数，行列皆局部，每行一、二阶方向导数各至多 \(C u_p,C u_p^2\)。需要
\[
 \sup_j\|\operatorname{row}_j(TK_z^{-1})\|_2\le C,\qquad
 \sup_x\|\operatorname{row}_x(QK_z^{-1})\|_2
                                \le C\sqrt{J} .
                                                                    \tag{G27}
\]
第一式直接由 G20 和逆比较。第二式若只用 G15 的二范上端会多付 \(r\)。对任一点单位坐标 \(e_x\)，所需平方至多
\[
 C\langle W_*^* L_*^* e_x,(\mathcal A_0+\tau^2)^{-1}
                                           W_*^* L_*^*e_x\rangle .
\]
记 \(v=L_*^*e_x\)，\(R_0=(\mathcal A_0+\tau^2 I)^{-1}\)，\(R_*=(G_*+\tau^2 I)^{-1}\)。用 \(\mathcal A_0+\tau^2\asymp G_*+\tau^2\) 和 \(W_*=I+O(d)\)，分成两项后各自取平方得
\[
 \langle W_*^*v,R_0W_*^*v\rangle
 \le 2C\langle v,R_*v\rangle+Cd^2 r^2\|v\|^2,\qquad
 \|v\|^2\le2[(\Delta_*+\tau^2 I)^{-1}]_{xx}\le C .
\]
这里只比较上端，不要求两二次型之差是二阶小量。
比较理由是 \(G_U\) 为两个一阶矩阵的平方和，它们从中心到星号处的范数变化均为 \(O(d)\)。又 \(G_*\succeq D_*D_*^*\)，故主项至多 \(C[(\Delta_*+\tau^2)^{-2}]_{xx}\le C J\)。最后的逐点版由 G13 的同一几何级数证明。

因此 G26 的两个行列式导数项满足
\(\|\partial_v K_z K_z^{-1}\|_{\rm HS}^2\le C J\sum_p u_p^2\)，
\(|\operatorname{Tr}(\partial_v^2 K_z K_z^{-1})|\le C\sqrt J\sum_p u_p^2\)，
用 G27 逐行估计，\(O\) 的每行二范至多一。对 \(\log w\) 及 \(\log|\det K_z|\) 在均值处作带余项 Taylor 展开，一次项平均为零。由 G22、G24 和上述界得
\[
 \left|E_p\log\frac{|\det K_z|}{w(a)}
      -\log\frac{|\det K_*|}{w(a_*)}\right|
       \le C M J^2/\beta\le C M e^2 J.                            \tag{G28}
\]
这里 \(J\le C b\)。在 G24 中把 \(h\) 控到平均量级才使本步成立。

### 5.3　均值处的体积比较

下式是非交换计算中去点规的部分，
\[
 \log\frac{|\det K_*|}{w(a_*)}
     \ge \tfrac12\ell(G_*)-\ell(\Delta_*)-C(q\log\beta+M e^2 J)
     \ge \ell(\Delta_*)-C(q\log\beta+M e^2 J).                    \tag{G29}
\]
第二步为 G14。第一步将 \(\operatorname{vol} C=\sqrt{\det(C^*C)}\) 用于满列秩矩阵。以下省去星号，\(C=P^*\Delta P\)，\(\Pi\) 为 \(D P\) 像的投影。取
\[
     \mathcal J=[WT, DP],\qquad
     \mathcal J'=[(I-\Pi)WT, DP].
\]
有 \(\operatorname{vol}\mathcal J'=\operatorname{vol}\mathcal J\ge w\)。前一步是单位行列式列操作，后一步给 \(\mathcal J\) 添上 \(WT'\) 作方阵，其绝对行列式正好是 \(\det W|\det H^*W^{-1}DP|\)，而添列的范数至多一。\(DP\) 的最小奇异值 \(\ge\tau\)，由中心比较。并有
\(\#\operatorname{cols}(\mathcal J')=3E-l'\)。

令 \(K=[B;P^*D^*]\) 表上下堆叠。\(K^*K\) 与 \(G\) 相差秩 \(O(q)\)。还需看到 \(\operatorname{im}\mathcal J'\) 上的压缩没有极小根。对 \(u=(I-\Pi)WTz\)，
\[
     \|Bu-BWTz\|
       \le \|BDP\|\|(DP)^+\|\|WTz\|
       \le C e r\|z\|,\qquad \|Bu\|\ge \tau\|z\| .
\]
对任意 \(u+DP y\)，下块等于 \(Cy\)，且 \(\|Cy\|\ge\tau\|DP y\|\)，
\(\|BDP y\|\le C e r\|DP y\|\)。由 \(u\perp DP y\) 和 \(\|WT\|\le1\)，
\(\|K(u+DP y)\|\ge(\|Bu\|^2+\|Cy\|^2)^{1/2}-\|BDP y\|\ge(\tau-Cer)\|u+DP y\|\)。
按两次交错，
\[
 \log\operatorname{vol}(K\mathcal J')
    \ge\log w+\tfrac12\ell(G)-C q\log\beta .
\]
此处压缩后可能有根在 \([c^2\tau^2,\tau^2)\)，数目至多 \(O(q)\)，由 G13 和秩比较。

另一方面，先按两组列作体积次乘估计，
\[
 \operatorname{vol}(K\mathcal J')
    \le\operatorname{vol}\big(B(I-\Pi)WT\big)
         \det C\ \exp(Ce^2\operatorname{Tr} C^{-2}).
\]
第一组下块为零。第二组上下块为 \(BDP,C\)，用 \(\log\det(I+X)\le\operatorname{Tr}X\)。由交错、最小奇异值和 G13，
\(\log\det C\le\ell(\Delta)+Cq\log\beta\)，
\(\operatorname{Tr} C^{-2}\le CMJ\)。
最后 \(I-\Pi\) 与 \(I-D L_*\) 相差秩 \(O(q)\)。与去掉全部 \(D\) 像的投影比较可得
\(\operatorname{rank}(\Pi-DL_*)\le (m-m_h)+\#\{0<\lambda(\Delta_*)<4\tau^2\}\)，即使过渡带的 \(\chi\) 不是指示函数也成立。因 G25 最小奇异值 \(\ge c\tau\)，两边算子范数有界，前组体积至多 \(|\det K_*|\exp(Cq\log\beta)\)。即证 G29。这里没有将 \(B D=O(e)\) 当成零。

### 5.4　换元与闭合

对 G21 中的积分记其值为 \(Z_{\rm high}\)，截面密度仍为 \(p\)。因 \(Y\) 单射且 \(|Y|^2\le\|F\|^2\)，Jensen 给
\[
 Z_{\rm high}\exp E_p\log(|\det K_z|/w)
 \le \int e^{-\beta\|F\|^2/2}|\det K_z|\,dz
 \le (2\pi/\beta)^{l/2}.
\]
用 G28、G29 得 G21。低坐标在半径 \(C\sqrt M d\) 以内，体积至多 \(e^{Cq\log\beta}\)。至此高频积分中保留下来的 \(-\ell(\Delta_*)\) 正是绕时角的来源。

## 6　从协变行列式读原绕时环

对 \(\|F(U)\|_\infty\le4e\) 的开空间盒，记实际基本绕时角为 \(\phi_x(U)\)，定义
\[
  D_R(\phi)=3\int_\xi\omega-H_R(\phi)/R .
\]
则
\[
 \frac1M\ell(\Delta_U)\ \ge\
   \frac R M\sum_{x\ {\rm 空间}}\!D_R(\phi_x(U))
  -C\left(\frac{\log\beta}{L}+\frac{r^2}{L}
              +\frac1{v(r)}+\frac{e\log\beta}{R^2}\right).
                                                                    \tag{G30}
\]
若平坦、空间边全一且所有时间列用同一只缝元 \(h\)，误差双向成立。最后一个误差相对 \(R^{-4}\) 为 \(e R^2\log\beta=o(1)\)，有负幂余量。

证明。先补空间周期，按秩付 \(C(M/L)\log\beta\)。在周期阵上有
\[
 \ell(\Delta_U^{\rm per})=
  3M\log16-\sum_{n=1}^{\lfloor r^2\rfloor}
                   \frac1n\operatorname{Tr}(I-\Delta_U^{\rm per}/16)^n
                        + O(M/v(r)).                              \tag{G31}
\]
确实 \(\lambda<\tau^2\) 时该有限和与截断对数差有界，由调和和与 \(n\lambda\) 估计，根数用 G13。其余根的尾至多 \(C\exp(-c r^2\lambda)\)，用 G13 证明中的标量热核上端求和（也可按 \(\log(1-x)\) 级数将尾压到半长幂）。此式不对零根直接取普通对数。

在无限空间、时间周期 \(R\)、平坦缝元特征角 \(\phi\) 下，G31 右侧按每顶点计，去掉截长后正是 \(D_R(\phi)\)。证明在伴随三色取 \(0,2\phi,-2\phi\) 三个角 \(\theta\)，沿时间的根是
\(2(\cosh\omega-\cos((2\pi j+\theta)/R))\)。
\(j=0,\ldots,R-1\) 的积是 \(2(\cosh R\omega-\cos\theta)\)，由单位圆一次因子相乘可得。取对数再在空间积分即 G2 的公式。对数在零点可积，尾由懒游走回返的 \(C/v(\sqrt n)\) 上端给 \(O(1/v(r))\)。

现按起点比较 G31 中的真场走法与此平坦走法，后者每次取起点的绕时环作缝元。起点距空间外壁至多 \(r^2+2\) 时粗付 \(C\sum_{n\ge1}[n v(\sqrt n)]^{-1}\le C'\)，这给 G30 的第二项。其余起点所读游走都不碰补边。每条闭合步路在覆盖格的终点为 \(w=jR\hat0\)，各步概率与 G16 的懒游走相同，矩阵权是伴随平行移动。\(j=0\) 时颜色迹至多三，平坦恰为三，在 G31 中给正确方向。**这一方向不可反用。**

对 \(j\ne0\)，先给净位移 \(w\)。有一份把步路化为直时间路的基本面填充，平均张数至多
\[
                        C(n\log(2+n)+|w|^2).
\]
把相邻段递归二分到单步。每段用各向净位移的定序直角路替代。合并两子段时只需交换异向坐标段，同向相邻后先约去反向对，面数至多常数乘两子段净位移的平方和。所有坐标都在原步路的坐标包内。给 \(w\) 后增量可交换，长度 \(k\) 子段位移的二矩至多 \(C k+(k/n)^2|w|^2\)。固定步种类的总数后按不放回抽样，方差直接给出此界。按各层相加得所列张数。每张面使群路积弦距改变至多 \(4e\)，伴随迹为有界 Lipschitz。故与平坦 \(j\) 圈的迹差均值至多 \(C e(n\log(2+n)+|w|^2)\)。

最后，覆盖格的终点概率至多 \(C n^{-2}\exp(-c|w|^2/n)\)。一半程给最大点质量 \(C n^{-2}\)（Fourier 乘子），另一半程给偏移至少 \(|w|/2\) 的有界独立和尾，两半互换相加。于是总误差至多
\[
 C e\log\beta\sum_{j\ne0}\sum_{n\ge1}
                      n^{-2}e^{-c j^2 R^2/n}
            \le C'e\log\beta/R^2 .
\]
吸收 \(|w|^2/n\) 时略减指数常数即可。起点时间不同只改变整圈共轭，角不变。平坦情形非绕圈也取等，得 G30。

## 7　固定角的匹配下界与压力

### 7.1　平坦中心的小图

固定任一基本角 \(\theta\)，取空间边为一，时间一道缝为同一个 \(h\)，\(\operatorname{Re}h=\cos\theta\)，记此中心 \(U^0\)。此时 \(B_0D_0=0\)。在 \(\mathcal S\) 中取第 5 节的 \(T,T'\)，得到
\[
 \begin{split}
  \log|\det N_0|&=\tfrac12\ell(\Delta_0)+O(q\log\beta),\\
  \log\operatorname{vol}(B_0T)
        &=\tfrac12[\ell(G_0)-\ell(\Delta_0)]+O(q\log\beta) .
 \end{split}                                                       \tag{G32}
\]
第一式是 \(N_0=(P^*\Delta_0 P)^{1/2}\)。第二式因 \(G_0\) 的正谱恰是 \(D_0^*D_0\) 与 \(B_0^*B_0\) 的正谱并，多余的低根数 \(O(q)\)。由 G14 的平坦双向版，两行之差等于 \(-\ell(\Delta_0)+O(q\log\beta)\)。

用 G18 第二式，低坐标二范取 \(\le\beta^{-40}\)，体积至少 \(e^{-C q\log\beta}\)。高坐标按
\(\exp[-\beta\|B_0Tz\|^2/2]\) 积分，保留 \(\|Tz\|_\infty<\alpha/2\)。G20 和高斯尾给保留质量 \(\ge1/2\)，因行数仅为 \(\beta\) 的固定次幂。低坐标对二次作用的增加可忽略。对同一 \(a\) 和 \(-a\) 整体配对，G22 及 \(F(U^0)=0\) 给
\[
 \begin{split}
 \tfrac12(\log w(a)+\log w(-a))&\ge\log|\det N_0|-CM\alpha^2,\\
 \tfrac12(S_Q(U(a))+S_Q(U(-a)))
                         &\le\tfrac12\|B_0 a\|^2+CM\alpha^4 .
 \end{split}
\]
各面四阶导局部有界，三次项抵消。对两份指数用算术几何平均。这里未假定非平凡缝元的 雅可比 一阶项逐点消失。所有时间列的角与 \(\theta\) 相差至多 \(C R\alpha\)，因单位四元数的角是到一的测地距离，群乘双边等距。于是即使只取这个角窗，原开盒积分对数仍至少
\[
 (M-E)\log(2\pi^2)+\tfrac l2\log(2\pi/\beta)-\ell(\Delta_0)
       +M R^{-4} f(\theta)
       -C_B(q\log\beta+M\beta\alpha^4+M R^{-4} R\alpha).
                                                                    \tag{G33}
\]
\(l=3(E-M)+O(q)=9M+O(q)\)。G30 的平坦公式给 G33 除以 \(M\) 的下端
\[
                 p_0+R^{-1}H_R(\theta)+R^{-4}f(\theta)
                         -O_B(R^{-4}\beta^{-c}).
\]

### 7.2　上端与消去真空

在每个 G9 中心用 G18 第一式、G21。对同一低坐标截面，\(a\) 与 \(a_*\) 的角逐列至多差 \(C R d\)。因此整份源在上端只用 \(\phi_x(U(a_*))\) 并付 \(O_B(M R^{-4}R d)\)。G30 中也恰用**同一份**角。把 \(R^3 H_R(\phi_x)+f(\phi_x)\) 逐列以上确界控制，低坐标体积、图数和 G18 中重数均只付 \(O(q\log\beta)\)。于是每个好盒积分对数除以 \(M\) 至多
\[
                 p_0+R^{-4}\max_\theta(R^3 H_R(\theta)+f(\theta))
                          +O_B(R^{-4}\beta^{-c}).
\]
第 2 节粘合两端给 G3。取任一定角的 G33 作分子、\(f=0\) 的 G3 作分母即得 G6。

剩下首根归一。在同一空间同一耦合取 \(\gamma<\gamma'<1/4\)，\(R'\) 为 \(\beta^{\gamma'}\) 以下最近偶数，应用 \(\gamma'\) 版 G3。正半定一步转移给
\[
 \frac{\log Z_{R'}[0]-\log Z_{R'/2}[0]}{R'/2}
                 \le \log\lambda_{\max}
                 \le \frac{\log Z_{R'}[0]}{R'} .
\]
前一式逐根提取 \(\lambda_{\max}^{R'/2}\)，后一式只留首根。\(H_{R'}(0)=O((R')^{-3})\)，得
\(\log\lambda_{\max}/V=p_0+O((R')^{-4})\)，证 G4。这里没有借用超出 FL77 范围的热迹先验。

### 7.3　极限常数与一份直接的原场检验

当 \(R\to\infty\)，\(R^3\int_\xi e^{-jR\omega}\to1/(\pi^2 j^3)\)。以 \(R\xi\) 换元、用 \(C e^{-c j|R\xi|}\) 控制即可。故
\[
 R^3H_R(0)\to\pi^2/15,\qquad
 \mathcal W_R(\phi)\longrightarrow
       \frac4{\pi^2}\sum_{j\ge1}\frac{1-\cos(2j\phi)}{j^4}
       =\frac4{3\pi^2}\phi^2(\pi-\phi)^2
                                                                    \tag{G34}
\]
一致于角。最后一式可直接把右端四次多项式按周期 \(\pi\) 作 Fourier 展开，分部四次。普通热秩的对数 \(2\log\mathsf K(R)-\log\mathsf K(2R)\) 因此为 \((\pi^2/8+o(1))V/R^3\)。同样允许固定倍 \(sR\)，故 [FL104–105](../physical-local138/README.md) 的热能集中和累积计数也延至此范围，依原文先固定 \(s\) 后用正谱的整数步夹逼。没有由此得到带剪切的上端。

给一个只涉及原基本环的区别量。令 \(T_x=\frac12\operatorname{ReTr}P_{\rm time}(x)=\cos\phi_x\)。G4 对 \(f(\phi)=u\sin^2\phi\) 给
\[
 \frac{R^3}{V}\log E_{\rho_R}
            \exp\{u R^{-3}\textstyle\sum_x(1-T_x^2)\}
       \longrightarrow (u-\pi^2/12)_+
               \qquad(R\to\infty).                               \tag{G35}
\]
核算角上的极值。对 \(0\le\phi\le\pi\)，
\(\phi(\pi-\phi)\ge(\pi^2/4)\sin\phi\)。
令 \(y=|2\phi/\pi-1|\)，等价于 \(1-y^2\ge\cos(\pi y/2)\)。函数之差在两端为零、零端导数零，二阶导 \(-2+(\pi^2/4)\cos(\pi y/2)\) 只由正变负一次，故非负。于是 \(\mathcal W\ge(\pi^2/12)\sin^2\phi\)，端点和中点取等，给 G35。这是实测量的带源对数矩极限，未把一个对数矩折角认作无源临界温度。

## 8　送进两片、WL37 与六面

### 8.1　长圆中一整带的外部信息

记 \(\mathsf T\) 为首根归一的转移，\(K_j=\mathsf K(j)\)。在任一普通周期 \(N\) 的圆上，\(A\) 为长 \(\lambda\ge0\) 的一整带，含两端片，可含中间全部原场。\(B\) 为左右留空各 \(s\ge1\) 步后余下的全部原场，包含两张外端片。记 \(m=N-\lambda-2s\ge1\)。则
\[
    I(A:B)\le 2\log K_{2s}+2\log K_m-2\log K_N .                \tag{G36}
\]
保留相同半磁权。写整带开权 \(L(dA)\) 两端为 \(a,b\)，端点投影是 \(\mathsf T^\lambda(a,b)\)，\(\lambda=0\) 时为单片 Haar。由基本面分隔，外部只需端点 \(x,y\)。实际律对 \(L(dA)dx\,dy\) 的密度为
\(\mathsf T^s(a,x)\mathsf T^s(b,y)\mathsf T^m(x,y)/K_N\)。
取乘积试律，带的因子正比于 \(w(a)w(b)\)，
\(w(a)=\sqrt{\mathsf T^{2s}(a,a)}\)，归一量
\(Z_A=\langle w,\mathsf T^\lambda w\rangle\le K_{2s}\)。
外端片各用 \(\mathsf T^m(x,x)/K_m\)。
将真实密度平方除以试密度后积分，由
\(|\mathsf T^m(x,y)|^2\le\mathsf T^m(x,x)\mathsf T^m(y,y)\)
及两侧 \(s\) 步平方各积成 \(w^2\)，上端恰为
\(Z_A^2K_m^2/K_N^2\)。用相对熵的二阶上端即得 G36。这个算式也适用于真实时间键所在的整带，不把周期接缝上的两份键认成一份。

于是三条旁观周期 \(\ge2L\)，\(m\ge2s\)，\(1\le s\le\beta^\gamma\) 时，G4 给
\(I(A:B)\le C V/s^3\)。
若 \(m/s\to\infty,\ s\to\infty\)，利用 \(\gamma<\gamma'<1/4\) 的严格余量及迹单调，将 \(m\) 下取到 \(\min(m,\lfloor\beta^{\gamma'}\rfloor)\)，得
\[
                    I(A:B)\le(\pi^2/60+o(1)) V/s^3 .             \tag{G37}
\]
短圆 \(N=2s,\lambda=0\) 则有 [FL75](../physical-local138/README.md) 的反向
\(I(X_0:X_s)\ge\log K_{2s}=(\pi^2/120+o(1))V/s^3\)
（\(s\to\infty\)）。它不直接给长圆的同一下端。

### 8.2　真实矩形给两端后的费用

取 [WL1、WL28、WL37](../physical-walls141/README.md) 的同一几何、中心化源和交替条带更新。单位圆时间长 \(k\)，法向 \(x\) 周期 \(4k\)，其余 \(N_y=8k,N_z=32k\)。中墙 \(v\) 为 \(x=0\) 上长 \(d_{\rm w}=hk\) 的原时间带，\(0<h<1/4\)，左右短竖墙 \(Y_s\) 在 \(x=\pm s\)，另给 \(c'=(q_{\rm w},W)\) 为上下片及至多两张远时间片。这里的 \(d_{\rm w}\) 与 G7 的小图半径无关。在每个固定物理前缀先加细，\(\beta\asymp\log k\)，则
\[
 \boxed{\quad E_{\rho}D_0\le C s^{-3}
           \quad(3\le s\le\beta^\gamma,\ \gamma<1/4).\quad}     \tag{G38}
\]
常数可独立于固定的 \(h\)，开始适用的格距可依赖 \(h\)。若 \(s\to\infty\)，更有
\[
          \limsup_{\rm orig} s^3 E_{\rho}D_0
                       \le \frac{\pi^2}{60} .                     \tag{G39}
\]

证明。取 \(\gamma<\gamma'<1/4\)，\(p=\lfloor\beta^{\gamma'}\rfloor\)。在原时间圆上放
\(n=\lfloor k/(d_{\rm w}+2p)\rfloor\)
只平移后的同形中墙 \(v_i\)，间隙至少 \(2p\)。同时平移所有记录，记 \(B_i=(Y_{s,i},c'_i)\)。不同的 \(B_i\) 可以交叠。先从 \(v_i\) 删去它与全部 \(B_j\) 的公共边，余下记为 \(v_i'\)。删去的边共 \(O(n^2 k^2)\) 根，因法向不同的短墙不交，额外整片只在固定时间横截。本只 \(B_i\) 与 \(v_i\) 本来不交，WL 中墙不重计水平交线。故每只 \(I(v_i:B_i)\) 的损失至多 \(C n k^2\log(2+\beta)\)。逐根以 Haar 作试律，给全余边的六面密度最大值 \(\le C(1+\beta)^{3/2}\)（在最大方向的 \((1+\beta)^{-1/2}\) 球积分）。任何未给该边的条件混合仍满足同一界。用链式和数据处理，
\[
 \begin{split}
 n I(v:Y_s\mid c')&\le\sum_i I(v_i:B_i)
       \le \sum_i I(v_i':B_i)+C n^2k^2\log(2+\beta),\\
 \sum_i I(v_i':B_i)&\le I((v_i')_i:(B_i)_i)
                             +\sum_i I(v_i':v_1',\ldots,v_{i-1}').
 \end{split}
\]
最后一和用原时间方向的 G36，整带宽 \(d_{\rm w}\)，两端各留 \(p\) 步，至多 \(Cn k^3/p^3\)。将 \(q_{\rm w},W\) 中法向坐标 \(|x|<s\) 的部分及跨其端点的边另列，合计 \(O(n s k^2)\) 根，记为 \(J_0\)。其他全部记录 \(B'\) 都在完整 \(x=0\) 片距 \(s\) 的外部。给 \(B'\) 后逐边添 \(J_0\)，按同一六面密度上端，
\[
 I((v_i')_i:(B_i)_i)\le I(X^{(x)}_0:B')+
                                 C n s k^2\log(2+\beta).
\]
这里的 \(X^{(x)}_0\) 是沿 \(x\) 转移的整片。先删公共边保证收入 \(J_0\) 时没有重复的连续随机变量。

对 \(I(X^{(x)}_0:B')\) 用 \(x\) 方向的 G36，\(\lambda=0\)，旁观体积为 \(kN_yN_z\)，得上端 \(C kN_yN_z/s^3\)，当 \(s\to\infty\) 可用 G37。按 \(kN_yN_z/s^3\) 归一后，其他三项至多
\(C_h((s/p)^3+s^4\log(2+\beta)/k)=o(1)\)。
由 WL37 前的恒等式和 \(m_E=2(d_{\rm w}-1)N_yN_z\)
\[
          (d_{\rm w}-1)N_yN_z\,E D_0
                                \le I_\rho(v:Y_s\mid c')
\]
及 \(n(d_{\rm w}-1)/k\ge1-h-o(1)\)，得 G38，并先得 G39 右端多乘 \(1/(1-h)\) 的版本。这里的下端方向只在原 [WL37](../physical-walls141/README.md) 的 \(\gamma<1/20\) 上沿用。新上端可送入 WL36，取 \(s\) 为增大的格步，仍缺 WL34–35 在 \(n_{\rm bath}\asymp(d_{\rm w}/s)^2\) 的慢谱控制。

为去掉 \(1/(1-h)\)，再作一次交叠区间的平均。取 \(M=\lfloor\log\beta\rfloor\)，在 \(q_j=\lfloor jk/M\rfloor,\ 0\le j<M\) 起摆放中墙，各自连同 \(B_j\) 平移。在 \(x=0\) 片内取 \(M\) 只按时间分开的带 \(A_j=[q_j+p,q_{j+1}-p]\)，各自删去全部 \(B_i\) 触及的边。令 \(S_i\) 收集与第 \(i\) 只中墙相交的所有带号，则每个号出现至多 \(f=Md_{\rm w}/k+O(1)\) 次。每只中墙未被 \(A_{S_i}\) 覆盖的边数为 \(O(Mpk^2)\)，与本 \(B_i\) 没有公共边。用上面的逐边估计和链式，
\[
 M I(v:Y_s\mid c')\le O(M^2pk^2\log(2+\beta))
   +f\left\{I(A_{0:M-1}:B_{0:M-1})+\sum_j I(A_j:A_{<j})\right\}.
\]
确实，展开 \(I(A_{S_i}:B_i)\) 的每一项至多 \(I(A_j:B_{0:M-1},A_{<j})\)，逐个号收集后再拆开。第二项照前用 G36 至多 \(CMk^3/p^3\)，第一项用 G37 至多
\((\pi^2/60+o(1))kN_yN_z/s^3+O(Ms k^2\log(2+\beta))\)。因为
\(M(s/p)^3+Mps^3\log(2+\beta)/k=o(1)\)，且 \(fk/(M(d_{\rm w}-1))\to1\)，得 G39。这里先固定 \(h>0\)。

### 8.3　对六面时间差可证到哪一步

固定 \(0<\gamma<1/4,\ 2\le R\le\beta^\gamma\)。同一空间、耦合 \(B\) 处普通圆长 \(R,2R\)。记 \(\bar L\) 为 [LOCAL (9)](../../2026-12-14/physical-masslower105/LOCAL.md) 的一个顶点上四根正向出边六面总价的平均，\(\mathbb E_{R,B}\bar L=E_{R,B}S/(RV)\)。定义 \(X_R(B)=Z_R[0]^2/Z_{2R}[0]\)。在 \(B\in[\beta,2\beta]\) 内固定格点数 \(R,N_i\)，取 \(N_i\ge 2\lceil(2\beta)^3\rceil\)，则
\[
 \begin{split}
 \partial_B\log X_R&=2RV(\mathbb E_{2R,B}\bar L-\mathbb E_{R,B}\bar L),\\
 \sup_{\beta\le b_1\le b_2\le 2\beta}
 \left|R^4\int_{b_1}^{b_2}
            (\mathbb E_{2R,B}\bar L-\mathbb E_{R,B}\bar L)\,dB\right|
                              &\le C\beta^{-c} .                    \tag{G40}
 \end{split}
\]
第一式直接微分，第二式先积分，用 G3 消去同一 \(p_0\)，其余主项不含 \(B\)。整数 \(2R\) 用略大的 \(\gamma'\)。按 [六面力 (48)](../../2026-12-14/physical-holonomy108/ACTION.md)，可把第一式均值差替成
\(\frac B{12}\sum_{a\ {\rm 出边}}
 (E_{R,B}|\nabla_a S|^2-E_{2R,B}|\nabla_a S|^2)\)。
这里的积分保留符号，没有得到绝对值积分，也未通过 [ACTION (52)](../../2026-12-14/physical-holonomy108/ACTION.md) 的冷端二差要求。

## 9　空间任意远处的中心号及反向奇能量界

角费用还有一个使用真正空间转移的后果。下文 \(R\) 是**热**时间周期。取固定充分小 \(c_0>0\)，令
\[
 B_*=\lfloor c_0\sqrt{\beta}/R\rfloor,\quad t=B_*/R,\quad
 N_i=B_* n_i,\qquad n_i\in4\mathbb N,\quad N_i\ge 2L,\qquad
 A_{\min}=\min_{i<j} n_i n_j .
\]
于是 \(t\to\infty\) 至少是一个正幂。对任意两空间点 \(x,y\) 有
\[
 \boxed{\quad
 \rho_R\{T_x T_y<1/2\}
   \le C e^{-c\sqrt\beta}+C e^{-c t^3}
                +C n_1n_2n_3 e^{-c t^3 A_{\min}} .
 \quad}                                                           \tag{G41}
\]
特别在任意有界长宽比、符合整除的空间盒，原中心对称律下相关 \(E T_x T_y\to1\) 一致于距离。这里用 G5 将固定阈值再换成趋一，单点均值仍严格为零。

把第一空间轴作转移，保留 \(R,N_2,N_3\)，用时间缝上乘 \(-1\) 的中心变换分扇区。首根归一后该变换奇空间的最大根记为 \(\lambda_-\)，能量按原格步。则
\[
 \boxed{\quad
 0<-\log\lambda_-\ \le\
       \exp\!\left[-c\,t^3 n_2n_3\right]
       \ \le\ \exp\!\left[-c'\sqrt\beta\,N_2N_3/R^4\right].
 \quad}                                                           \tag{G42}
\]
此处 \(R\) 确为旁观空间之一，在转移片上是短环。没有把零动量扇区的非零能级同中心奇根混淆。这是一条真 Wilson **上端**，说明带这根热短轴时强行给所有扇区统一正下端会遇到障碍。

### 9.1　坏块的联合上端

在三维空间以 \(B_*\) 为网距，粗点 \(z\) 的闭盒取各方向 \([B_*z_i-B_*,B_*z_i+B_*]\)。令 \(a=1/100\)。若至少 \(1-a\) 比例的点有 \(\phi_x\le\pi/6\)，记块为好正，若至少 \(1-a\) 比例有 \(\phi_x\ge5\pi/6\)，记为好负，其余为坏。相邻好块必同号，因交叠至少一半。对任意指定 \(m\) 个不同粗点，
\[
              \rho_R\{\text{这 }m\text{ 块全坏}\}\le e^{-c m t^3}.
                                                                    \tag{G43}
\]
先固定粗点三个坐标的奇偶，得到 \(Q=n_1n_2n_3/8\) 块的一份全铺，边界允许重合。

若整铺全坏，至少一半块满足下面同一类条件。

* 有至少 \(a/2\) 比例的中角，\(\pi/6<\phi_x<5\pi/6\)。顶点重数至多八，故全域至少固定正比例的点有 \(\sin^2\phi_x\ge1/4\)。由 G2、G5，概率 \(\le e^{-c V/R^3}\)。
* 两端角各占至少 \(a/2\)。在每只这种盒中，
\(\sum_{\langle x,y\rangle\subset {\rm 盒}}|\phi_x-\phi_y|^2\ge c B_*\)。
确实两端角相隔至少 \(2\pi/3\)，点值的方差有正下端，离散区间第一正 Neumann 根 \(\asymp B_*^{-2}\)，张量积得此式。每根空间边跨距满足
\[
 |\phi_x-\phi_y|\le C\sum_{p\ {\rm 在该边时间带}}|1-P_p|.
\]
把一列沿相邻边共轭，整条 \(R\) 格带逐面消去，测地距离至多弦距的 \(\pi/2\) 倍。平方后由 Cauchy 和有界重叠，
\[
  \sum_p\beta(1-\operatorname{Re}P_p)
       \ge c\beta Q B_*/R\ge c' V R/c_0^2 .
\]
这个事件概率至多 \(e^{-c V R}\)。可用 [FI93](../physical-field129/README.md) 的联合式。具体地对一组同一空间方向的电面同时将耦合降到一半，每一步变转移按 G8 的算子序比较，Schatten 指数都取该轴总步数，Hölder 和特征值单调性给出 \(\exp(C\,\#\text{面})\) 的矩上端。将任意面分给所含的一条空间轴，三组用普通 Hölder，得
\[
 E_{\rho_R}\exp\{\tfrac16\textstyle\sum_{p\in I}
               \beta(1-\operatorname{Re}P_p)\}\le e^{C|I|}.       \tag{G44}
\]
用于所有面后取 \(c_0\) 充分小即可。未用不同面独立性。

故整铺全坏概率 \(\le e^{-c V/R^3}\)。对同奇偶的任意子集，用三次站点反射棋盘比较。给定一条空间方向，把按该方向的各个宽 \(2B_*\) 的片带权连同本带上的坏事件积成核 \(A_i\)，两端片保留，每个未插入的接面磁权各半。事件只看本带的时环且对法向镜像不变，时间边是切向边，故每个 \(A_i\) 自伴。总带数 \(n_j/2\) 偶，Schatten Hölder 给
\[
       |\operatorname{Tr}\prod_i A_i|
            \le \prod_i(\operatorname{Tr} A_i^{\,n_j/2})^{2/n_j}.
\]
除以相同的无插入迹，右边每一项均是把该带的标记沿本轴铺满。公共边界上重复的事件位按实际乘积保留。其余两轴照做，每个原块各得 \(1/Q\) 的幂，未标块贡献一。故指定子集概率至多整铺全坏概率的 \(\#\text{子集}/Q\) 次方。对任意名单只须取其中最大的奇偶类，至少 \(m/8\) 个。证得 G43。

### 9.2　分离两点需要多少坏块

给坏块任填正号，好块取原号，得到粗三维周期格上的 \(\pm1\) 符号。标出所有端点异号的无向边。若两边同属一个基本面就视为邻接，分成连通分量。每个分量在每张面上有偶数条边，因为所有标边如此且同面标边必在一分量。对每个大小 \(m\) 的指定边集，成为这样的分量至少要求每条边有一个坏端点。指定端点的选法至多 \(2^m\)，至少 \(m/6\) 个不同坏块，由 G43 概率至多 \(2^m e^{-c m t^3/6}\)。

大小 \(m\) 的连通边集含一根指定边的数目至多 \(C^m\)，在有界度的共面图上沿生成树往返遍历即可。若有 \(m\ge A_{\min}\)，直接对所有根边求并，代价为 \(C n_1n_2n_3 e^{-c t^3 A_{\min}}\)。以下假设所有分量 \(m<A_{\min}\)。在每个轴向至少有一条平行整圈避开本分量，因平行圈互不共边，数目至少 \(A_{\min}\)。任何其他同向整圈的交数模二相同，逐面平移可知。因此每个分量同任一路径的交数模二只依赖两端。可将闭路中异轴步交换、反向对消并化为整圈来验证。

若两个粗点异号，至少一个分量在它们间的交数为奇。对这份分量，沿每个轴的顶点投影都必须含两个粗点坐标中的至少一个。否则两点各自横截面不碰该分量，先在横截面内走到上述避开的平行整圈，沿圈走，再在另一横截面走，交数为零。连通性使每一轴的投影径至多 \(2m+2\)。故只需在 \(C(m+1)^3\) 个位置选根边。合计小分量的代价至多 \(C e^{-c t^3}\)。这一步避免按任意远的两点距离逐格累加错误。

给定任一实得空间点和含它的预定块，若块好而该点不在相应的 \(\pi/4\) 端角内，则在块中存在另一个点使两角相差至少 \(\pi/12\)。每个候选点以固定坐标路连接，路长 \(\le6B_*\)，整带至多 \(6B_*R\) 张不同面。由 Cauchy，它们的总 \(\beta\) 面价至少 \(c\beta/(B_*R)\)。用 G44 和足够小的 \(c_0\)，再对 \(O(B_*^3)\) 个候选求并，概率至多 \(C e^{-c\sqrt\beta}\)。加两只块的坏概率与异号上端，就得 G41。若两实点同在相同端角的 \(\pi/4\) 内，必有 \(T_x T_y\ge1/2\)。

### 9.3　由远距奇读数到奇扇区

固定 \(N_2,N_3\) 后，令 \(n_1\) 为不超过 \(\exp(c_1 t^3 n_2 n_3)\) 的最大四的倍数，\(c_1>0\) 固定充分小。故 \(A_{\min}=n_2n_3\)，G41 在两点只沿第一轴相隔 \(D=N_1/2\) 时给 \(E T_0 T_D\ge1/3\)。按第一轴的归一正转移 \(S_x\) 及时间环半迹乘子 \(O\)，
\[
     \frac13\le\frac{\operatorname{Tr}(O S_x^D O S_x^D)}
                          {\operatorname{Tr} S_x^{2D}}
                  \le 2\lambda_-^D \operatorname{Tr} S_x^D .
\]
\(O\) 范数至多一且只连接相反的中心特征，故将奇根一侧提到最大即可。原一步满片概率 Haar 核在 \(e^{-C\beta R N_2N_3}\) 与一之间，每一步只含 \(O(R N_2N_3)\) 张面。用常数试验下界首根，二次 Hilbert–Schmidt 上端即给
\(\log\operatorname{Tr} S_x^D\le C\beta R N_2N_3\)。
严格正核使首根单重且中心偶。于是
\(0<-\log\lambda_-\le [\log 6+C\beta R N_2N_3]/D\)，吸收多项式得 G42。此处选择极长轴只用来上控**同一横截面转移**，没有对物理表的长轴极限作交换。

**热极限。** 固定充分大的 \(\beta\) 和上述 \(R\)，沿三根有界比例空间周期趋无穷取普通周期 Gibbs 弱聚点。边变量紧，任意固定区域的条件积分核有界连续且只依赖相邻边，故弱聚点保留原条件律。对每个固定的一对位置，G41 的最后一项消失，故二点函数有统一正下端而单点中心奇均值为零。在这样的聚点中还能得到非中心不变的 Gibbs 态。用空间立方体中的 \(T_x\) 平均，取其在有界平方可积函数空间中的弱子列极限 \(M_\infty\)。任一固定有限区域内的所有列都可先从平均删去，所致误差趋零，故极限对每个有限区域的外部可测（取完备化）。其与 \(T_0\) 的内积有正下端，且 \(|M_\infty|\le1\)，中心翻转使之反号。用 \(1\pm M_\infty\) 作密度倾斜，归一量为一，任意有限区域的原 Gibbs 条件律不变，得到中心奇均值相反的两个态。这里温度轴格步固定，空间热极限先取。此构造不声称极端性或跨过固定物理临界厚度。

## 10　适用边界、反向测试及复算

**哪些量可以交接。** G3–6、G36–37、G40–44 只用本页指定的原格、表示和尺度。G38–39 接入的是 WL28 的真实中心化定义。G41–42 另加了三轴相容整除。这里给出了逐步证明及有限代数复算，尚待独立审阅。G21 的均值点规、G29 的体积和 G43 的全铺是最值得独立核查的三处。没有用可调的高斯耦合替换 Wilson 律，也没有把有限脚本作为大 \(\beta\) 的证明。

**限序及尚未闭合的方向。** 保留同一裸历史、热表和共同四体积减法时，对每个已选物理前缀先取相容细格、扩盒，再送 \(u_n=2^n u_0\) 至无穷。G41 的长程一致性来自一根 \(R/k\to0\) 的短周期，G42 的能量是以另一个方向转移时的**中心奇**量。若固定一根正物理宽 \(Z\)，所需 \(R\asymp k\)，G7 的 \(er^2=o(1)\) 和第 9 节的 \(t\to\infty\) 一起失去。因而没有判定冷端 \(X_nJ_n\)、\(b_n\)、S1 或单尺度 32，没有把 G42 外推成真空无隙。即使同一 \(X_n\) 很大，仍须另证 WL34 的物理慢谱上端或等价的反向动力学估计。

**三个对照。**

* 紧 \(U(1)\) 的纯 Wilson 圆可将一道时间缝的每根时间边共同乘任意单位相位，面权、Haar 均不变，单点绕时环严格均匀，\(\mathbb E\sin^2\phi=1/2\)。伴随作用恒等，G2 中 \(1-\cos(2j\phi)\) 的两支来自 \(SU(2)\) 的转动平面，给三份交换 Maxwell 也不会生成。三色无质量 Maxwell 的非零动量项可有同一 \(\pi^2/15\) 热系数，纯纵模 \(E=2\pi/x\) 在 \(x=Y\) 给 \(YE=2\pi\)，固定 \(Y\) 再送 \(x\to\infty\) 给零。紧圆若在该通道取 Maxwell 极限也作同一纵模对照，另须单列其平坦角及通量。两种纵长顺序均不能由短圆热迹推出正质量。
* Banks–Zaks 窗口及热边界的 \(\mathcal N=4\) 理论另有物质权重、热边界及可能不同的中心实现。若其四边同比放大时保持非平凡的有界共形热表，本页没有给这些表施加衰减。G8 的单核比较、G17 的原作用和 G41 的中心翻转均需按各自模型重验。仅有热 \(R^{-3}\) 主幂不能排除它们。
* 三维 Ising 型解禁闭临界对照固定 \(Z=Z_c=1/T_c\)。其长程自旋或中心相关须在固定物理热宽上判断。G41 用的是热宽趋零，不能代入 \(Z_c\)，也没有假设热相可解析延拓穿过临界点。

**直接反测。** 若有人提出将 G5 照搬到交换群，时间缝的任意全局相位已反驳。若把 G12 只用起点运输，非平坦面上一阶余项通常不消失。若试图由短圆的两片下端直接推出任意长圆的两片下端，取实正定且逐项正的
\(T=\operatorname{diag}(1,0.93,\ldots,0.93)+10^{-6}\mathbf1\mathbf1^\top\)，
总维数 80。相邻两片的联合律为 \(T_{ij}(T^{N-1})_{ji}/\operatorname{Tr}T^N\)，长二圆的信息约 \(4.38188\)，长 1600 圆约 \(3.43\cdot10^{-7}\)。它保留同一正核，未保留四维局域作用。将 \(0.93\) 固定而把扰动送零、先取长圆极限，后者可趋零而短圆下端保留。故 G38 的反向仍要真场输入。

**复算。** 在项目根执行

~~~sh
python3 -I -B math_tools/handoffs/2026-12-15/physical-gauge143/check.py
~~~

只需 Python 3 和 NumPy，固定种子，单线程，不读外部数据或写文件。本次共通过 43,343 项断言，其中周期格交数逐面计入。程序逐根构造四维 \(SU(2)\) 边、四实分量面差及点规导数，时间二、三及开、闭空间分别核 G11。将扰动缩小四倍，同向余项比约 16，起点单搬运的反测比约 4。另核 G17–29 的体积、点规修正导数、G30 的扭转时间积、G34–36 的角及整带表、G41 的三维周期交数与分离判据、G42 的中心奇读数和 G43 的反射核。它不做 Wilson 大体积抽样或跨格距统计拟合。
