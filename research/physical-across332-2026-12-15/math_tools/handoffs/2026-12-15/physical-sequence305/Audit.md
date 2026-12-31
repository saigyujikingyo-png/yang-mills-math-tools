# 四份原场时钟稿的独立复核

2026-12-30。对象为 [Sequence](Sequence.md)、[Projection](Projection.md)、[Spectral](Spectral.md)、[ShortPeriod](ShortPeriod.md)。以下沿用原式号、原周期和普通四维基本表示 \(SU(2)\) Wilson 律。依赖 [Joint](../physical-tube288/Joint.md) 的矩形估计、格林核界和固定盒高斯极限，[Twist](../physical-tube288/Twist.md) 的 S5 及 [TwoWords](../physical-order293/TwoWords.md) 的私键中心核。

**结论。** 两种 Schatten 归一、原边分部、切口递推和短周期下端均通过本次解析复核。有一处应补上滞后范围，见 §4。§2 将 (5) 的投影误差改进至 \(O_p(\beta^{-1/2}R^{-3/2})\)。[另页](Moments.md) 独立证明 (29) 与 (30) 在 \(N/\beta\to\infty\) 下已等价。这里没有证明最窄横周期上常号的 (29)，也没有用绕横周的盒。

## 1　逐缝交叉迹与谱迹

开时间规可将实际根点的规变固定为一、在读数支撑外留闭合缝。记 \(T_0\) 为两端带磁半权的未投影核，\(P_{\rm g}\) 为全片点规 Haar 平均。投影核 \(T=T_0P_{\rm g}\) 与 \(T_0\) 满足
\[
 Z=\operatorname{Tr}T^N=\operatorname{Tr}(T_0^NP_{\rm g}),\qquad
 \|T\|_{\mathfrak S_N}=Z^{1/N}.
\]
前一式用对易与幂等，后一式用 \(T\) 正半定。两者不要求 \(N\) 偶。

**P1–P4。** 按 P2 记两只高斯特征为 \(A_j,B_j\)，倾斜分别为 \(+t l/2,-t l/2\)。改权后 \(z=X+Y+\xi/\sqrt\beta\)，同一根边上两只特征共用噪声。差的均值是 \(2h_c\)，和的均值为
\(\sum c_e u\cdot (O_e(X)-O_e(Y))D_e\)。用 \(2ab\le a^2+b^2\) 得 P2，同侧和的噪声方差至多 \(4\|c\|_2^2\)。对每一路 \(S_e\) 长 \(l_e\le CR\)，S5 的单步分母为 \(l_e\)，边 \(e\) 本身的分母为一。各步在不同测试行上，列正交。沿整圆重复同一 \(c\)，先对两项作 Cauchy，再依 \(|c_e|/\|c\|_1\) 用 Jensen，按 \(O(|t|\varepsilon\sqrt R\|c\|_1)=o(1)\) 缩小固定指数参数，得 P3。长度零的路差为零，整层零权不作除法。

令 \(D_0=D_N=P_{\rm g}\)，内部 \(D_b\) 只在根点保留参数一的 Poisson 平均。\(g_c\) 在两片同步点规下不变，于是 \(T_0e^{g_c}\) 作为逐点改核与每个 \(D_b\) 对易。对 \(C=A_j\) 或 \(B_j\) 有
\[
 \begin{split}
 \|C D_b\|_{\mathfrak S_{2N}}^{2N}
 &=\operatorname{Tr}\big[(D_b C^*C D_b)^N\big]\\
 &\le e^{C_1Nt^2\|c\|_2^2}
      \operatorname{Tr}\big[(T_0e^{g_c})^N D_b^{2N}\big]
 \le Z e^{N a_j+H_b},\\
 a_j&=C_2(t^2\|c\|_2^2+|t|\varepsilon\sqrt R\|c\|_1).
 \end{split}
\]
第一步在非负核的循环积分内逐点比较。第二步用 \(D_b^{2N}\) 的群密度上端 \(e^{H_b}\) 换为 Haar，所得真实圆积分用 P3。这里不要求改核正半定。

每步用 \(D_j A_j^*B_j D_{j+1}\)，交叉迹给原倾斜迹的上界。内缝出现 \(D_b^2\)，伴随乘子 \(e^{-4/N}\)，推到末端后第 \(j\) 步应将 \(c_j\) 换成 \(\widetilde c_j=e^{4j/N}c_j\)。给场后对缝取 Jensen，另用 \(2N\) 因子 Hölder，所得对数上端为
\[
 \sum_{j=0}^{N-1}
 \frac{2\log Z+2N a_j+H_j+H_{j+1}}{2N}-\log Z
 =\sum_j a_j+\frac1N\sum_{b=1}^{N-1}H_b .
\]
每个 \(a_j\) 使用本层 \(\widetilde c_j\)。空层仍保留两个特征因子及其配分函数份额。缝项至多 \(h(1)\)，取两号 \(t=\pm R^2\) 后右侧至多 \(C(1+\varepsilon R^{5/2})\)。换回实面读数的固定阶误差至多 \(C_p\varepsilon\sqrt R\)。这给 P1，也适用于 P12 的奇数局部时间周期。

**(21)–(23)。** 反向步的差为 \((Y_-^{-1}-Y_+^{-1})/2\)，归一中点为 \(W^{-1}\)，故反向 \(v\) 为 \(\operatorname{Ad}W^{-1}v\)，没有负号。零分母处可取 \(W=X_2\)，其余恒等式只需几乎处处成立。直轴传输 \(S_0\) 是 \(T_0\otimes I_3\) 乘同步点规与根伴随表示的 Haar 投影，二者对易。压到 \(S\) 的负谱空间后 \(-S\preceq S_0-S\)，本征值比较给 \(\|S_-\|_{\mathfrak S_N}\le\|S-S_0\|_{\mathfrak S_N}\)。

此处使用偶数 \(N\)。展开 \(\operatorname{Tr}[(B^*B)^{N/2}]\) 及 \(\operatorname{Tr}[(S-S_0)^N]\)，取每步核的范数。首迹在标量空间，后迹只多一个维数三。各步用 \(C L_a\) 和 \(C\varepsilon\sqrt{L_a}\)，S5 给 \(E e^{c\sum L_a}\le C^N\)，反向也满足同一界。故
\[
 \|B\|_{\mathfrak S_N}\le C Z^{1/N},\qquad
 \|S_-\|_{\mathfrak S_N}\le C\varepsilon Z^{1/N}.
\]
谱迹恰有 \(2+2h+(N-2h-2)=N\) 个因子，公共指数 \(N\) 给
\[
 Z^{-1}|\operatorname{Tr}(B^*S_-^{2h}BT^{N-2h-2})|
 \le C^2(C^2/\beta)^h .
\]
为与 \(\theta_l/\lambda_j\) 的矩一致保留 \(N-2h-2\ge1\)，零本征值因此无贡献。\(r=1\) 时 \(S^0\) 取整个三维列函数空间的恒等，谱分解须包含 \(S\) 的零空间。

## 2　原边分部的定量余项

设 \(\varepsilon=\beta^{-1/2}\)，\(64R\le N_*\)，\(R\le\beta^{1/7}\)，故 \(\varepsilon\le R^{-7/2}\)。记 \(\mathscr P U=E[U\mid\mathcal E]\)。所有 \(O_p\) 都是在原场取 \(L^p\)，允许在估乘积时提高到任意固定矩阶。以下给出不用先截固定壳再放开壳的证明。

**P6–P10。** P1 应用于 \(R^{j+m}\nabla^m\psi_j\)。每面 \(d\xi-F=O_p(\varepsilon r)\)，故
\(\|\xi(d^*\nabla^m\psi_j)\|_p\le C_p R^{-2-j-m}\)。在无重复坐标树上，若树路 \(T_z\) 读到正边 \(g=(z,z')\)，只能在末步逆读，原左乘场恰化为右乘固定色。逐边 Haar 散度为零。乘任意有界外部函数后分部即得
\(\mathscr P[(Z_j^\alpha S)U/\varepsilon]=\varepsilon\mathscr P[Z_j^\alpha U]\)。

冻结当前树框架，正读取边前插色，逆读取逆边后插色并变号。面前缀共轭为 \(e_\alpha+2\varepsilon L_{p,g}\times e_\alpha+O_p(\varepsilon^2 r)\)，面虚部为 \(d\xi+\varepsilon q_p+O_p(\varepsilon^2r^{3/2})\)（按 \(1/\varepsilon\) 缩放）。零阶色汇成 \(du_j\)，一次色项乘 \(d\xi\)，得到 P9 的正号及系数二。按半径 \(r\) 的单位厚壳求和，所需三项为
\[
 \begin{split}
 \|Q_j^\alpha\|_p
 &\le C_p\sum_{r\le 3R}r^3(r^{-4-j}r+r^{-3-j}\sqrt r)
 \le C_p R^{3/2-j},\\
 \|\mathrm{rem}_j\|_p
 &\le C_p\varepsilon^2\sum_{r\le 3R}r^3r^{-3-j}r^{3/2}
 \le C_p\varepsilon^2 R^{5/2-j}.
 \end{split}
\]
第二行包括 \(F-d\xi\) 乘一次色的费用。主线性项用 \(d^*du_j=d^*(\rho_j-\psi_j)\) 精确还原。

设 \(c_z=\langle T_z,u_j\rangle\)，\(a=u_j(g)+c_z,\ b=c_{z'}\)。沿树词直接求导得
\[
 Z_j^\alpha V_g=a e_\alpha V_g-bV_g e_\alpha,\qquad
 \varepsilon Z_j^\alpha\xi_g
   =(a-b)\Re V_g\,e_\alpha+\varepsilon(a+b)e_\alpha\times\xi_g .
\]
所以 \(\lambda_{j,g}=a-b,\ d\lambda_j=du_j\)。各坐标直段上的绝对权和一致有界，\(\Re V_g-1=-|V_g-1|^2/2=O_p(\varepsilon^2r)\)。这证明 P10，并明确了次项的颜色和系数。

**P11–P13。** 将小分母处的伴随中点光滑延成收缩，例外概率小于任意固定负幂。当前树规中，前缀每一步距一 \(O_p(\varepsilon)\)，读边绝对插色权和 \(O(1)\)，故 \(Z_j^\alpha H=H D_{j,\alpha}+O_p(\varepsilon R)\)，其中 \(D_{j,\alpha}\) 确定且有界。保留共同左端旋转才得到此式。

对支撑内每张面在面首另立半径 \(\lfloor R/8\rfloor\) 的树，面方向取局部前两轴。把旧树运输并入测试系数，单原边导数有界。新支撑仍在原时间 \(3R\) 内。P6–P8 的单面式给
\[
 \|\mathscr P[H_{\ell m}(d\xi)_p]\|_q
 \le C_q(R^{-2}+\varepsilon R+\varepsilon R^{3/2}
                       +\varepsilon^2R^{5/2})
 \le C_qR^{-2}.
\]
其中 \(\varepsilon R\) 覆盖换面误差及测试系数导数。对距根尺度 \(r\) 的边，沿坐标树将该边平移过后续各轴，每次交换填一张面，只需 \(O(r)\) 张，树边上 \(\xi\) 为零。线性 Stokes 遂给
\[
             \|\mathscr P[H_{\ell m}\xi_g]\|_q\le C_q r R^{-2}.       \tag{V1}
\]
所有填面仍在原盒内，面首至多多出常数格。因而固定邻域的一次式投影为 \(O_q(R^{-2})\)。对三次式分部一个 \(X_j\)，边界、作用二次项与余项合计 \(O_q(R^{-2})\)，导数落在另两因子时用 P10 及一次式界，落在前缀时为 \(O_q(\varepsilon)\)。P13 的两项均为 \(O_q(R^{-2})\)。

**P14。** 对 \(X_0^\alpha Q_1^\gamma\) 中的 \(X_0^\alpha\) 分部。除 \(\mathscr P[H_{\ell m}\varepsilon Z_0^\alpha Q_1^\gamma]\) 外，上端为
\[
 C_q(R^{-3/2}+\varepsilon R^2+\varepsilon^2R^3+\varepsilon\sqrt R)
 \le C_q' R^{-3/2}.
\]
导数项以 \(\lambda_0 e_\alpha\) 代 \(\varepsilon Z_0^\alpha\xi\) 支付 \(O_q(\varepsilon R)\)。三类确定系数线性项用 V1 和 P12，逐壳费用依次为
\[
 C_q R^{-2}r^3
 \left(
     r^{-5}r+
     r^{-4}r^{-4}r+
     r^{-4}
 \right).
\]
三项依次由导数落在 \(q_p,d\xi,L_{p,g}\) 给出。中项用了 \(d\lambda_0=du_0\)，末项保留面而不拆回边。总和 \(O_q(R^{-2}\log(2R))\)，从而
\[
 \|\mathscr P[H_{\ell m}X_0^\alpha Q_1^\gamma]\|_q\le C_q R^{-3/2}. \tag{V2}
\]

**回到 (5)。** 先对 \(X_1^\gamma\) 分部。导数落在 \(X_0^\alpha\) 的零阶项正比于 \(\mathbf1_{\alpha=\gamma}\)，叉积消去。次项按 P10、V1 付 \(O_q(\varepsilon R^{-2}+\varepsilon^2)\)。前缀导数按 P11 和 V1 付 \(O_q(\varepsilon R^{-2}+\varepsilon^2R)\)。作用二次项按 V2 付 \(O_q(\varepsilon R^{-3/2})\)，原余项 \(O_q(\varepsilon^2 R^{3/2})\)。故可将 \(X_0\times X_1\) 换作 \(X_0\times b_1\)。

再对 \(X_0^\alpha\) 分部。\(b_1\) 乘作用二次项、余项和前缀导数共付
\(O_q(R^{-3}(\varepsilon R^{3/2}+\varepsilon^2R^{5/2}+\varepsilon))\)。导数落在 \(b_1\) 的零阶色再次被叉积消去，其余至多 \(C_q\varepsilon\sqrt R\,\|d^*\psi_1\|_1\le C_q'\varepsilon R^{-3/2}\)。真实中点右因子的一次修正是 \(\varepsilon\) 乘固定三次式，投影后为 \(O_q(\varepsilon R^{-2})\)。于是
\[
 \boxed{\ \|\mathscr P[H(\beta v_0-b_0\times b_1)]\|_q
                  \le C_q\varepsilon R^{-3/2},\qquad
         \|\mathscr P[H\beta v_0]\|_q\le C_qR^{-5}.\ }           \tag{V3}
\]
第二式用 \(\varepsilon R^{-3/2}\le R^{-5}\)。因此 (6) 的近距上端可用 \(C_p(1+j)^{-5}\)，(24) 可用 \(C(r^{-10}+R^{-10})\)。在 \(R\asymp\beta^{1/12}\) 上后者仍留下 \(\beta R^{-10}\asymp\beta^{1/6}\)。

**两端条件化。** 当 \(r\le N/3\) 时取 \(D=\min(R,\lfloor r/16\rfloor)\)。左端反向从步首 \(a+1\) 读到 \(a\)，读数为 \(\operatorname{Ad}(W_{[a,a+4D+1)}^{-1})\beta v_a\)，右端从 \(a+r-4D\) 读到 \(a+r\)。两个内盒分别按反向步首 \(a+1\) 及正向步首 \(a+r\) 取时间半径 \(3D\)。给出两盒共同外部后，两个内盒无共面，故各端读数条件独立。中间运输已知且正交。共同外部是每端单独外部的子代数，塔性质使 V3 的固定阶界保留。两端的二范相乘即得上述 (24) 上端，小 \(r\) 直接用原矩。这里未假定单端投影后的两个向量在原律下独立。

## 3　切口递推、空槽和短周期

给出全部非私键 \(\mathcal F\)，包含共同号位在内，每步都放开两根外侧纵键。它们之间无共面，故各步的真实条件核可相乘。\(P=\Omega\Omega^*,Q=I-P\)，以下 \(P\) 只表示单态。用 \(K_\varnothing=I\)，纯补空间乘积的空积取 \(I_Q\)，嵌回全空间即 \(Q\)。

* 若 \(s_a=0\)，两槽在同一群元上同步，逐场有 \(K_aP=PK_a=P\)，两个非对角块严格零。\(Q\) 上仍有私键平均，范数至多 \(r_2(6\beta)\)。这类步保留其真实时间长度。若一段无不同步，则标量因子恰为一、段内损失为零。整个 \(d=0\) 时相对元是单位原子，不调用密度反演。
* 若 \(s_a=\pm1\)，给定第二圈后先积第一圈。共同右因子保持 \(Q\)，单槽 \(B_a\) 造成的 \(P\) 分量至多 \(C_i|B_a-1|\)，中心平均在 \(Q\) 至多 \(r=r_2(6\beta)\)。故 \(\|K_aQ\|^2\le r^2+(1-r^2) C_i^2 E[|B_a-1|^2\mid\mathcal F]\)。由原场高矩及条件 Jensen，每个长 \(b=\lfloor\beta\rfloor\) 的段上，除 \(O_L(\beta^{-L})\) 的记录外，纯 \(Q\) 乘积至多固定 \(\rho_0<1\)。这一步无需在无限多段上作全局并界。

完整 \(b\) 步段 \(J\) 上按从右首遇单态展开，
\[
 QK_JQ=\prod_{a\in J}(QK_aQ)+
       \sum_{a\in J}QK_{<a}P K_aQ\prod_{u>a}(QK_uQ).
\]
首步因 \(QIP=0\) 无和项，末步因空积 \(I_Q\) 正常计入。矩阵按从左到右的原次序相乘。记
\[
 x(I)=\max\{\|QK_IP\|_{L^2({\rm op})},\|PK_IQ\|_{L^2({\rm op})}\},\qquad
 z(J)=\|(\|QK_JQ\|-\rho)_+\|_2,\quad \rho=(1+\rho_0)/2.
\]
纵向长度至多 \(b\) 的段记作短段。以下常数均只用 \(A_0=1\) 的短段估计。

| 所用输入 | 短段 \(x\) | 首遇单态和项 | 完整 \(b\) 步段 \(z\) |
|---|---|---|---|
| (12) | \(O_i(\beta^{-1/2})\) | \(L^2\) 中 \(O_i(\beta^{-1/2})\) | \(O_i(\beta^{-1/2})\) |
| Spectral §3 | \(O_i(\beta^{-1/2})\) | \(L^4\) 中 \(O_i(\beta^{-5/12})\) | \(O_i(\beta^{-5/6})\) |
| ShortPeriod §2 | \(O_i(\eta)\) | \(L^2\) 中 \(O_i(\eta)\) | \(O_i(\eta)\) |

第一、三行用短段四范乘单步四范再求和，第二行用八范乘八范。单步均为 \(O_i(1/\beta)\)。第二行还用固定间隙 \(\rho-\rho_0\)，越界概率 \(O_i(\beta^{-5/3})\)，正部有界故取平方根。

对任意后段 \(J'\)，设 \(y(I)=\|QK_IP\|_{L^2({\rm op})}\)。界面插 \(P+Q\) 给
\[
 y(JJ')\le x(J)+z(J)+\rho y(J').
\]
正部余项只乘逐记录范数至多一的 \(QK_{J'}P\)，无独立性要求。右端同理反向展开 \(PK_{J'J}Q\)。不足 \(b\) 的尾段只用 \(x\)，不对短尾强取 \(\rho_0\)。得任意长段 \(x=O_i(\zeta)\)，其中前两行 \(\zeta=\beta^{-1/2}\)，末行 \(\zeta=\eta\)。把切口换成 \(P\) 时，差为左侧 \(PK_{\rm left}Q\) 乘右侧 \(QK_{\rm right}P\)，两端还可乘已有的收缩标量。对原场用 Cauchy，每切口 \(O_i(\zeta^2)\)。若 \(k\le C_0\beta/\zeta^2\)，按 \(\lfloor A_0\beta\rfloor\) 分段，总误差 \(O_{i,C_0}(1/A_0)+O_i(\zeta^2)\)。即使标量有负值，\(0\le e^{x-1}-x\le(1-x)^2/2\) 对 \(-1\le x\le1\) 成立，故望远镜后可对整个指数用 Jensen。

**(19) 的常数。** 给 \(\mathcal F\) 后，\(\|\operatorname{Ad}W-(\operatorname{Ad}Y_++\operatorname{Ad}Y_-)/2\|\le 2|v|^2\)，故中段中点平均在高概率记录上至多 \(1-c/\beta\)。给定距两端各 \(4R\) 内的私键后，\(w_a,w_b\) 已知，且中间仍可积 \((b-a-8R)_+\) 步。端部与未积部分只用正交性。按 \(b\) 求绝对和至多
\[
 C R^{-10}\left(1+8R+\sum_{r\ge1}e^{-cr/\beta}
                      +m O_L(\beta^{-L})\right)\le C'\beta R^{-10}.
\]
坏集用两端四范和概率平方根。对每个固定 \(A_0\) 充分大 \(\beta\) 时 \(m\le A_0\beta\le\beta^2\)，所以 \(C'\) 不依赖 \(A_0\)。近端无中间步时指数为一。由此首项按 \(m\) 线性累加，先过 \(\beta\) 极限后再放开 \(A_0\) 合法。

## 4　恢复对角项

[Alternating §1](../physical-alternating304/Alternating.md) 的 \(\delta_r=\int v^r\,d\nu\) **只用于 \(r\ge1\)**。Sequence §5 的下界证明展开为
\[
 \begin{split}
 \mathcal D_k(s)&=(\delta_0-\nu((0,1)))d+
             \int\sum_{a,b}s_as_b v^{|a-b|}\,d\nu(v)\\
 &\ge d\left(\delta_0-\nu((0,1))+
                            \int \frac{1-v}{1+v}\,d\nu(v)\right)
   =dD_{\rm alt}.
 \end{split}
\]
中间用补零后的 Fourier 乘子下界。没有要求 \(\delta_0-\nu((0,1))\) 非负。

**严格反查。** 取 \(h=h'=2\)，记 \(F\) 为两条有向面带的横向 Fourier 列，\(q_j=2-2\cos p_j\)，\(p\) 取四维归一 Haar。设
\[
 M=E_p[FF^*(q_z+q_w)/\textstyle\sum_j q_j].
\]
由两条面带支撑不交，\(C_0=2I-M\)。按二阶行列式展开，\(\nu((0,1))=\det M\)。\(M\) 的两个对角元都等于
\[
 a=E[(4-q_y)m(q_y)],\qquad
 m(t)=E_{x,z,w}\frac{q_z+q_w}{q_x+t+q_z+q_w}.
\]
\(m\) 严格递减，\(E m(q_y)=1/2\)，\(E(4-q_y)=2\)。两个严格同向单调函数在非退化变量上的协方差严格正，故 \(a>1\)。于是 \(\delta_0-\nu((0,1))=4-4a<0\)。这只否证把该积分表示延到零滞后的写法。

## 5　复算

从本目录运行下列命令，均只读，使用 Python 标准库。

~~~sh
python3 -IB first.py
python3 -IB recheck.py
~~~

原稿的 \(\texttt{first.py}\) 若只给文件名，应先进入稿件目录。独立脚本通过 2,500 条 V1 填面边界、2,187 条 P10 导数、33 组缝归一、3,280 组含空积的切口恒等式、1,661 组谱迹与矩尾检查。四点 Fourier 网格的零频取对称值 \(1/2\)，此有限对照的对角修正为 \(-127/224\)，连续积分的严格负号另由 §4 证明。有限核对不代替 Wilson 积分及渐近证明。

所读四稿的 SHA-256 如下。

~~~text
ac37c671f1058ea5dae9ff4a546a728ad8f8a9eebbefa257f62a0e52767511bb  Sequence.md
d344b5756692d2ac35bd063763edbc6165232e7aece3832da2a5b615649cb6de  Projection.md
869f9b72d7374aea436214c0a395d885eeda9a16f08ddf9ed11ca8198bf91044  Spectral.md
903a0022344d366b6cdaad04a5a0aff0e56a25fbc1f2e00be2e4bfbe8b975b5a  ShortPeriod.md
~~~
