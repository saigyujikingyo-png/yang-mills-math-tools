# 第 240 轮　多列条件双总相关的矩形上界

2026-12-27，式号 RECT。[离线复算](check.py) · [有限引理](Audit.lean) · [列与余行的定义 DEN8–9](../physical-positive239/Dense.md)

在相邻两列之间留一段余行，段中放一墙，两端各放一墙。把时间圆切成 \(n\) 带，每带只读这三堵墙的带内部分。全部列的条件双总相关不超过 \(nq\) 项**给本矩形两底后，中墙对两端联合的信息**之和。两端都按原圆条件律抽取。样本上的上尾还可先把中墙积掉，见 RECT8–10。若只想读一对端墙，RECT12 和 RECT16 分别给出非负分解和交叉比的变分估计。

允许各时间带的近似误差相关。把整个乘积归一后，**除三列收两倍 KL 外，其余列数只收一次**，见 RECT39–44。相应指数分母是 \(\max(q-1,2+1_{\{q=3\}})\)，两层系数各自最优，见 RECT29–38。RECT45–47 给交叉比同样的指数上端。§6 的严格正表说明，只给各自两底的两端普通互信息可以全部为零，而列间仍有任意大的条件信息。

## 1　同一圆上的两次分隔

### 1.1　原键、读数与限序

按 [POS1](../physical-positive239/README.md) 用四维各向同性基本表示 \(SU(2)\) 普通 Wilson 圆，周期按 \((t,x,y,z)=(4,T,8,32)k\)，\(T\ge4\)。正键用概率 Haar，负向用逆。每正面 \(p\) 乘 \(\exp[-\beta(1-\operatorname{ReTr}(U_p)/2)]\) 一次。保留所有时间键、点规、完整 Gauss 迹及通量动量重数，沿同一裸历史、指定支撑相、共同四体积扣除。\(P\) 表原概率律，所有条件密度都在未给坐标的积 Haar 上。条件信息密度写 \(i_P\)，均值写 \(I_P\)，对数取自然底。本文的上端在每个有限格成立，不用先假定普通 S1、正峰或固定窗消失。

应用时以 \(u_m=2^m u_0\) 为物理单位，单位有 \(k=u_m d_N\) 格。先给 \(T\)、有限 \(n,q\ge2\)、位置、正宽、正余量、相容取整和阈值。取充分晚的原外盒及各盒充分细的原格，按原二重限再升物理层，辅助长管后置。可对每一个事前固定的 \(T\) 选任意大的有限 \(n,q\)，不据此让 \(4/n\) 或横向余量随裸格消失。

取 \(n\) 张等距真时间片 \(t_i\)，环绕一周，各片读全部 \(x,y,z\) 键。取 \(q\) 个相隔正距的 \(x\) 区间，每片在同一位置留口。每口含起点在 \([a,b)\) 的正 \(x\) 键和严格内部的 \(y,z\) 键。所有读数绕满 \(y,z\)。同位置上下合为 \(C_j\)，全列 \(C=(C_j)_{j=1}^q\)，余行读数为 \(Z\)。只要后面各矩形都能在相邻列之间放下，口的内部还可按行变化。写 \(C_S=(C_j)_{j\in S}\)，\(-j\) 表除 \(j\) 外全部。用 [PA15](../physical-path213/README.md) 的密度

\[
 \mathcal D_C=\log\frac{\prod_j p(C_j\mid Z,C_{-j})}{p(C\mid Z)}
       =\sum_{j<q}i_P(C_j:C_{>j}\mid Z,C_{<j}).
 \tag{RECT1}
\]

它的均值非负，单个样本允许负值。下文右边都与这一份原始分母比较。

### 1.2　每个间隔只放一排矩形

在第 \(j\) 列与第 \(j+1\) 列之间严格内部取 \([s_j-g,s_j+g]\)，包括环回间隔。取 \(g>0\) 并在两头留正余量。左右臂也可用不同正长。对 \(e=(j,i)\) 考察该段与 \([t_i,t_{i+1}]\) 的矩形。记

* \(F_e\subset Z\) 为矩形两底，含段上全部 \(x\) 直键和两头在内的 \(y,z\) 键。
* \(L_e,M_e,R_e\) 是 \(s_j-g,s_j,s_j+g\) 三处的私墙，各含带内所有正时间键和严格内部的 \(y,z\) 键。交线横键始终在底上。
* \(E_e=(L_e,R_e)\)，\(E=(E_e)_e,\ M=(M_e)_e\)。把 \(R_{j-1,i},L_{j,i}\) 对所有 \(i\) 合为 \(H_j\)，令 \(A_j=(C_j,H_j)\)。故 \(H=(H_j)_j\) 只是 \(E\) 重排，\(A=(C,E)\)。

用 \(K_{e,f}(l,r)\) 表给实底 \(f\) 的原开积分。矩形内自由键连法向连接键全积，分界面用半权，交处按相邻块平分。只读固定底的因子可保持同一拆法移出。每个跨界面 \(xt,xy,xz,ty,tz\) 所用连接键归自己的开段。给全列、余行和各端墙以后，未给的矩形内场按面逐块独立。中墙再作一次切分，得

\[
 \begin{split}
 K_{e,f}(l,r)&=\int K_{e,f}^-(l,m)K_{e,f}^+(m,r)\,dm,\\
 G_e(dm\mid l,r,f)&=
     \frac{K_{e,f}^-(l,m)K_{e,f}^+(m,r)}{K_{e,f}(l,r)}\,dm,\\
 P(dM\mid C,Z,E)&=\bigotimes_eG_e(dM_e\mid E_e,F_e).
 \end{split} \tag{RECT2}
\]

两半核只需对应半底。给 \(Z,M\) 后，每个 \(s_j\) 上全体切向键均已给。同一张面至多接触一侧的活动键，故各列所在的开段独立。另一种切法是把每个矩形的内部完全积掉，剩下相邻矩形之间的块。两种切法分别给

\[
 \begin{split}
 P(dC\mid Z,M)&=\bigotimes_j P(dC_j\mid Z,M),\\
 p(A\mid Z)&=\frac{1}{N(Z)}\prod_j B_j(A_j;Z)\prod_e K_{e,F_e}(L_e,R_e).
 \end{split} \tag{RECT3}
\]

\(B_j\) 包含本块全部剩余真积分，允许跨所有时间带。证明只用了切向墙和底，未另给回程。特别是 \(P(M\mid Z)\) 一般不分带相乘。与 [WLV2、4](../physical-walls233/README.md)、[RIB14–16](../physical-ribbon236/README.md) 一样，应先核实实际给定了哪些分隔键。

## 2　把中墙积分掉，仍有指数上尾

### 2.1　原分母与精确差额

记 \(P_S=P(dM\mid Z,C_S)\)，空集写 \(P_0\)，全集写 \(P_*\)。在相同的 \(M\) 上取密度。由 RECT3 首式和 Bayes 逐点有

\[
 \begin{split}
 \mathcal D_C&=i_P(C:M\mid Z)-\sum_j i_P(C_j:M\mid Z,C_{-j})\\
   &=\log\frac{\prod_j P_{-j}(M)}
                {P_0(M)\,P_*(M)^{q-1}} .
 \end{split}\tag{RECT4}
\]

给每个底一份可测概率预报 \(r_e(dm\mid F_e)\)，令 \(r=\bigotimes_e r_e\)。定义

\[
 \mathfrak r_e=D_{\rm KL}(G_e(\cdot\mid E_e,F_e)\Vert r_e(\cdot\mid F_e)),\qquad
 R=\sum_e \mathfrak r_e .
 \tag{RECT5}
\]

这是只读 \(Z,E\) 的费用。真中墙可取正连续密度，在每格上计算。下式的相对熵依条件量按原律取均值。由 RECT2、4 逐次展开 KL，

\[
 \begin{split}
 E_P R-E_P\mathcal D_C
 ={}&E_P D_{\rm KL}(P_0\Vert r)+ I_P(E:M\mid Z,C)\\
 &+\sum_j I_P(C_j:M\mid Z,C_{-j}).
 \end{split}\tag{RECT6}
\]

确实 \(E_P R=I_P(C,E:M\mid Z)+E_P D_{\rm KL}(P_0\Vert r)\)。在限定的乘积预报中，每项最优取 \(r_e=P(M_e\mid F_e)\)。于是

\[
 \boxed{E_P\mathcal D_C\ \le\
       \sum_{j,i} I_P(M_{ji}:L_{ji},R_{ji}\mid F_{ji}).}
 \tag{RECT7}
\]

每边传播长 \(g\)。只给 \(F_e=f\) 时的分母恰为
\(\int G_e(dm\mid l,r,f)\,P(dl,dr\mid f)\)。两个端点必须按原圆的联合条件律积分，里面包括其余时间及左右外部。若拆成两项，后一项 \(I_P(M_e:R_e\mid F_e,L_e)\) 仍给左端。把该条件删去缺少依据。

### 2.2　两层熵变分

固定 \(Z=z\)，在 \(P(dC,dE\mid z)\) 上任选相对熵有限的倾斜律 \(\sigma\)，保持 RECT2 的 \(M\) 补全核不变。令

\[
 \begin{split}
 a&=D_{\rm KL}(\sigma_C\Vert P_{C\mid z}),\quad
 b=E_\sigma D_{\rm KL}(\sigma_{E\mid C}\Vert P_{E\mid C,z}),\\
 d_S&=E_\sigma D_{\rm KL}(\sigma_{M\mid C_S}\Vert P_S).
 \end{split}
\]
取 \(E_\sigma\) 作用于原 RECT4。把每种后验换成 \(\sigma\) 的对应后验，再补回相对熵，得
\[
 \begin{split}
 E_\sigma\mathcal D_C
 &=I_\sigma(C:M)-\sum_j I_\sigma(C_j:M\mid C_{-j})
       +d_0-\sum_jd_{-j}+(q-1)d_*,\\
 E_\sigma(\mathcal D_C-R)&\le a+(q-1)b .
 \end{split}\tag{RECT8}
\]

第一项至多 \(E_\sigma R\)，因相同的 \(G\) 仍给 \(I_\sigma(C,E:M)\) 加一项非负 KL。又 \(d_*\le b\) 用共同补全核的数据处理。为付 \(d_0\) 只需用一个 \(d_{-j}\)。事实上
\(D_{\rm KL}(\sigma_{M,C_{-j}}\Vert P_{M,C_{-j}\mid z})
=D_{\rm KL}(\sigma_{C_{-j}}\Vert P_{C_{-j}\mid z})+d_{-j}\ge d_0\)，
所以 \(d_0-d_{-j}\le a\)。这个扣除把第二层的系数留在 \(q-1\)。

记 \(u=q-1\)，\(B(C,z)=E_P[e^{-R/u}\mid C,Z=z]\)。在 RECT8 先令 \(E\mid C\) 按 \(e^{-R/u}/B\) 改权，再令 \(C\) 按 \(e^{\mathcal D_C}B^u\) 改权并归一。把两个对数密度比代入，剩下的恰是外层归一常数的对数。故

\[
 \boxed{E_{C\mid Z}\big[e^{\mathcal D_C}
            (E_{E\mid C,Z}e^{-R/u})^u\big]\le1.}
 \tag{RECT9}
\]

只需在各变量的真支撑上写比值。无穷费用取 \(e^{-\infty}=0\)，令内层倾斜乘上 \(1_{\{R\le d\}}\)，用截断后的 \(B_d\) 同时修改两级归一。\(B_d=0\) 的行外层质量取零。再送 \(d\to\infty\) 用单调收敛。\(u\ge1\)，对外层用 Jensen，或对内层用 Jensen，分别给

\[
 \begin{split}
 E_P[e^{(\mathcal D_C-R)/u}\mid Z]&\le1,\qquad
 P\{\mathcal D_C>R+uv\mid Z\}\le e^{-v}\quad(v>0),\\
 E_P[\exp(\mathcal D_C-E_P[R\mid C,Z])\mid Z]&\le1 .
 \end{split}\tag{RECT10}
\]

上式不按时间带数付例外概率。若 \(D\) 是只读 \(C,Z\) 的事件、质量 \(s>0\)，令 \(\sigma=P(\cdot\mid D)\)。逐 \(z\) 用 RECT8，此时 \(b=0\)，而 \(E_{\sigma_Z}a\le\log(1/s)\)。可在每一底重选 \(\sigma\) 的最优预报，得到

\[
 E_\sigma\mathcal D_C+\log s
       \ \le\ \sum_e I_\sigma(M_e:E_e\mid F_e).
 \tag{RECT11}
\]

左边仍取原分数。右边以筛选后的端对、底和同一真桥计算。给事件后的列不必在 \(M\) 下独立。若筛选还看了 \(E\)，需要保留 RECT8 中的 \(b\)。

## 3　只用一对端墙的两种费用

### 3.1　非负分解

给 \(F_e=f\) 后，取一份可测非负分解
\[
 K_f(l,r)=\int a_f(l,y)b_f(y,r)\,d\lambda(y),\qquad
 G^Y_f(dy\mid l,r)=\frac{a_f(l,y)b_f(y,r)}{K_f(l,r)}\,d\lambda(y).
\]
\(Y_e\) 可取有限、可数或标准 Borel 空间中的变量，所用积分底和表只依 \(f\)。按各 \(G^Y\) 独立补全辅助变量，RECT3 第二式中的 \(K_f\) 与分母逐项消去，留下对各 \(A_j\) 分离的乘积。于是 RECT4–11 全部适用，\(M\) 改记为 \(Y\)。用 \(\rho_e=P(F_e,E_e)\) 定义

\[
 \boxed{\begin{aligned}
 W(K,\rho)&=\inf_{K=\int ab} I_{\rho G^Y}(Y:L,R\mid F),\\
 E_P\mathcal D_C&\le\sum_e W(K_e,\rho_e)
    \le\sum_e I_P(M_e:E_e\mid F_e).
 \end{aligned}}\tag{RECT12}
\]

下确界取整套可测分解，无需逐底最优选取定理。右边界由真中墙给出。如分解有 \(m_f\) 项，可用 \(E_\rho\log m_F\) 作上端。若用 RECT11，可直接取筛选后 \(\rho_e\) 的下确界。不能把 \(W\) 改成只对端对概率律求的公共信息。其约束是分解原开积分，而真实端对还含框外权。

**可数或一般辅助变量的可积性。** RECT8 第一行仍只对 \(a+b<\infty\) 的倾斜律使用。固定一格及 \(z\)，紧致性和原密度连续严格正给出有限 \(D\ge1\)，使
\[
 D^{-1}\le \frac{dP_{E\mid C,z}}{dP_{E\mid z}}\le D .
\]
用同一 \(G^Y\) 积掉端点后，\(dP_{Y\mid C,z}/dP_{Y\mid z}\) 也在同一区间。共同核的数据处理给 \(D_{\rm KL}(\sigma_{C,Y}\Vert P_{C,Y\mid z})\le a+b\)，故
\[
 I_\sigma(C:Y)\le
 D_{\rm KL}(\sigma_{C,Y}\Vert P_{C\mid z}\otimes P_{Y\mid z})
 \le a+b+\log D.
\]
链式控制每个条件互信息，且 \(0\le d_S\le a+b\)。这就避免在 RECT8 中相减两个无穷大，不需对字母熵或对 \(G^Y\) 的密度取统一上界。若 \(E_\sigma R=\infty\)，只把第二行理解为平凡上端，不展开无限的对数费用。这里的 \(D\) 不作跨格估计。

### 3.2　带符号的交叉比检验

对每个矩形给底 \(f\)，写 \(v=(l,r),v'=(l',r')\)。按 [PR4–6](../physical-price208/README.md) 选实 Hilbert 向量 \(u_v,b\)，\(\|b\|\le1\)，满足

\[
 |\langle u_v,u_{v'}\rangle|
 \le \frac{K_f(l,r')K_f(l',r)}{K_f(l,r)K_f(l',r')},\qquad
 c_e(v)=|\langle b,u_v\rangle|,\qquad J_e=-2\log c_e(E_e).
 \tag{RECT13}
\]

向量随底可测，取可分空间，允许 \(c_e=0\) 时 \(J_e=+\infty\)。因同点交叉比为一，\(J_e\ge0\)。若某两组 \(U,V\) 的联合律为任意两端乘子乘所跨 \(K_e\) 的积，记 \(p\) 为归一后律，\(\mu,\nu\) 为真边缘，\(L=dp/d(\mu\otimes\nu)\)。把所跨向量张量相乘得 \(u\)，用 \(p\) 的两份独立样本及交叉比消去两端权，
\[
 \left\|\int g u\,dp\right\|^2
 \le\int |g(U,V)g(U',V')|\,dp(U,V')\,dp(U',V)
 \le\int |g|^2\,d\mu\,d\nu .
\]
末式是 Cauchy，每个被测对在交叉底上按 \(\mu\otimes\nu\) 分布。对偶即 \(E_p[L\exp(-\sum J_e)]\le1\)。跨越同一头的各个时间坐标从未要求独立。

在 \(A_1,\ldots,A_q\) 上按 RECT1 的次序展开。给 \(Z,A_{<j}\)，令 \(U=A_j,V=A_{>j}\)。第一项跨间隔 \(1,q\)，以后第 \(j\) 项只跨间隔 \(j\)，因为左邻已给。令 \(B_j^*\) 为这批间隔上的全体矩形。对 \(q=2\) 两个间隔都跨第一次切分。于是

\[
 E_P\!\left[
   e^{i_P(A_j:A_{>j}\mid Z,A_{<j})-\sum_{e\in B_j^*}J_e}
   \mid Z,A_{<j}\right]\le1 .
 \tag{RECT14}
\]

从扩大的列回到原列，逐点有

\[
 \mathcal D_A-\mathcal D_C
   =\mathcal D_P(H\mid C,Z)
       +\sum_j i_P(C_j:H_{-j}\mid Z,C_{-j}) .
 \tag{RECT15}
\]

这是把每项 \(p(C_j,H_j\mid Z,A_{-j})\) 依次分出 \(C_j\) 后直接相除。右边有 \(2q-1\) 项真信息密度，每项的负指数条件于 \(Z\) 后均值至多一。配合 RECT14 的 \(q-1\) 项用 Hölder 有

\[
 \boxed{E_P[e^{(\mathcal D_C-\sum_e J_e)/(3q-2)}\mid Z]\le1,
       \qquad E_P\mathcal D_C\le\sum_e E_P J_e.}
 \tag{RECT16}
\]

因此可以对每个矩形的可测证书各自取期望费用的下确界。各矩形只收费一次。RECT12 和 RECT16 的两种估计都接触真端对，后者不要求找到开核本身的非负低秩分解。

## 4　近似开积分的归一化误差

给每个底，预定严格正试核 \(D_e\) 及其非负分解 \(\int a_e b_e\)。先取在每个有限格上比值 \(D_e/K_e\) 有正下界及有限上界的版本，两界可随格改变。仍在真实的 \((Z,A)\) 上抽辅助 \(Y_e\)，补全核用 \(G^Y_e=a_e b_e\,d\lambda_e/D_e\)。定义

\[
 \begin{split}
 L&=\prod_e D_e(E_e)/K_e(E_e),\qquad
 dQ=\frac{L}{E_P[L\mid Z]}\,dP,\\
 \Delta&=\log E_P[L\mid Z]-\log L,\qquad
 R^Y=\sum_e D_{\rm KL}(G^Y_e\Vert r_e(\cdot\mid F_e)).
 \end{split}\tag{RECT17}
\]

本节的 \(Q\) 专指换核后的律，和 DEN 的行独立底分开。两律都按同一 \(G^Y\) 补 \(Y\)，故 \(P_Z=Q_Z\) 且 \(\Delta\) 是扩充表条件于 \(Z\) 后的对数密度比。允许 \(L\) 强相关。\(E_P\Delta\) 是真 KL，需要先把所有倍率相乘再给 \(Z\) 求均值。

在 \(Q\) 下给 \(Z,Y\)，\(A_j\) 独立。在 \(P\) 下给 \(Z,Y\)，RECT3 中的相邻因子变为 \(K_e/D_e\)，其它因子分归各个顶点，故是圈上的成对相互作用。即使非负分解有零，该条件下的额外零也只来自顶点乘子。以下各式在条件真支撑上取值。

### 4.1　独立点集的计数

令 \(k_0=\lfloor q/2\rfloor,\ \gamma=(q-k_0)/k_0\)。取圈上独立点集
\(S_t=\{t,t+2,\dots,t+2(k_0-1)\}\bmod q\)，\(t=1,\dots,q\)，允许重复。各点恰出现 \(k_0\) 次。固定 \(Z,Y\)，令
\(\ell_B=\log(dP_{A_B\mid Z,Y}/dQ_{A_B\mid Z,Y})\)，全集写 \(\ell_*\)。给 \(A_{S_t^c}\) 后，\(P\) 下 \(S_t\) 各点独立，且第 \(j\) 点条件律只看邻点。于是
\[
 \sum_{j\in S_t}
     \log\frac{p(A_j\mid A_{-j},Z,Y)}{q_0(A_j\mid Z,Y)}
       =\ell_*-\ell_{S_t^c} ,
 \tag{RECT18}
\]
其中 \(q_0\) 表 \(Q\) 密度。把所有 \(t\) 加起来，除 \(k_0\)，再减一次 \(\ell_*\)，就有
\[
 \boxed{\mathcal D_P(A\mid Z,Y)
    =\gamma\,\ell_*-\frac1{k_0}\sum_t\ell_{S_t^c}.}
 \tag{RECT19}
\]

此式可直接用于任何圈上成对作用相对于任一顶点积律的比较。偶数列 \(\gamma=1\)，奇数列 \(\gamma=(q+1)/(q-1)\le2\)。若只用一般的条件总相关上端会得到 \(q-1\)。

### 4.2　用真补全核换回原表

以下三式都逐点成立。写 \(\ell_Y=\log(dP_{Y\mid Z}/dQ_{Y\mid Z})\)。由链式与 RECT17，
\[
 \begin{split}
 \ell_* &=\Delta-\ell_Y,\\
 \mathcal D_A&=\mathcal D_P(A\mid Z,Y)
    +i_P(A:Y\mid Z)-\sum_j i_P(A_j:Y\mid A_{-j},Z),\\
 i_P(A:Y\mid Z)&=\sum_e\log\frac{dG_e^Y}{dr_e}(Y_e)
            -\log\frac{dP_{Y\mid Z}}{dr}(Y).
 \end{split}\tag{RECT20}
\]
第二行直接展开各份真后验，不用假设 \(P\) 下给 \(Y\) 后各列独立。第三行的 \(r=\otimes_e r_e\) 仍取局部预报。可先选等价密度。代入 RECT15、19，扣掉 \(\gamma\Delta\) 与局部的对数费用。其余全是被减的对数密度比，分别来自 RECT15 的 \(2q-1\) 项、RECT20 的 \(q\) 项和乘积预报一项，另有 RECT19 的边缘比总系数 \(q/k_0=1+\gamma\) 和 \(\ell_Y\) 的系数 \(\gamma\)。各项负指数给 \(Z\) 后均值至多一。Hölder 后再给 \(Z,A\) 积掉辅助 \(Y\) 并用 Jensen，

\[
 \boxed{E_P\!\left[
       \exp\!\left(\frac{\mathcal D_C-R^Y-\gamma\Delta}{3q+1+2\gamma}\right)
          \ \middle|\ Z\right]\le1.}
 \tag{RECT21}
\]

对实底用最优预报 \(r_e=P(Y_e\mid F_e)\) 可直接在真支撑上取值。若有无穷费用，先在给 \(A,Z\) 后使对数费用有限的点使用 Jensen，其余点按零贡献。得到
\[
 \boxed{E_P\mathcal D_C
       \le \sum_e I_P(Y_e:E_e\mid F_e)
                   +\gamma E_P D_{\rm KL}(P_{A\mid Z}\Vert Q_{A\mid Z}).}
 \tag{RECT22}
\]

例如试核有 \(m_e(F_e)\) 项，且在给底后全体端对上有
\(\alpha_e(F_e)\le\log(D_e/K_e)\le\alpha_e(F_e)+\delta_e(F_e)\)，则
\[
 E_P\mathcal D_C\le
   \sum_e E_P[\log m_e(F_e)+\gamma\delta_e(F_e)].
 \tag{RECT23}
\]
因为实得 \(\Delta\le\sum_e\delta_e\)，常数偏移 \(\alpha_e\) 抵消。即使没有逐点逼近，RECT22 也只用整个乘积的归一化比较。不能用各自只给 \(F_e\) 的倍率均值之积替换 RECT17。

## 5　单带上端只需控制一个方向的对数误差

试核还可以把端点的函数分别移入两端权。令 \(d_e(l,r)=\log(D_e/K_e)(l,r)\)，找可测的 \(u_e(l),v_e(r)\)，可依本底选择，满足在全体端对上
\[
 d_e(l,r)\le u_e(l)+v_e(r),\qquad
 \varepsilon_e(l,r)=u_e(l)+v_e(r)-d_e(l,r).
 \tag{RECT24}
\]
在每格上先用有界函数。将试核改成 \(\widehat D_e=e^{-u_e}D_e e^{-v_e}\)，仍是非负分解，\(G_e^Y\) 及其在原圆上的信息都不变。此时 \(\widehat L=e^{-\sum_e\varepsilon_e}\le1\)，所以 \(\widehat\Delta\le\sum_e\varepsilon_e\)。RECT21 中可用这个和。特别有完全按单带相加的上端

\[
 \boxed{E_P\mathcal D_C\le
  \sum_e\inf_{D_e=\int ab,\ u_e+v_e\ge d_e}
   \left\{I_P(Y_e:E_e\mid F_e)+
            \gamma E_P\,\varepsilon_e(L_e,R_e)\right\}.}
 \tag{RECT25}
\]

等价地只选 \(0<\widehat D_e\le K_e\)，误差项取 \(\log(K_e/\widehat D_e)\)。取 \(D_e=K_e\) 恢复 RECT12。若只分一项，信息为零，仍可优化左右函数。约束需要在交换端点后仍有效，而误差只在真对上付。应用这个单带检验不必知道整个余行给定后的高维条件表。

二元端点有显式核验。固定底，记 \(p=P(L=0\mid F),v=P(R=0\mid F),x=P(L=R=0\mid F)\)，\(\delta=d_{00}+d_{11}-d_{01}-d_{10}\)。则
\[
 \min E[\varepsilon\mid F]=(x_*-x)\delta,\qquad
 x_*=\begin{cases}\min(p,v)&\delta\ge0,\\
                \max(0,p+v-1)&\delta<0 .
       \end{cases}\tag{RECT26}
\]
确实，任一同边缘耦合在 \(00\) 的质量为 \(y\)，其 \(d\) 均值与原均值之差为 \((y-x)\delta\)，而左右函数的均值不变，故取 \(y=x_*\) 给下界。上界令 \(u(1)=0\)，\(u(0)=d_{0j}-d_{1j}\)，\(v_e(r)=\max_l(d_{lr}-u(l))\)，分别试 \(j=0,1\)。两份候选各在三格取等，必有一份在上述极端耦合的支撑上取等。

## 6　两处必须保留的条件

### 6.1　端点各自只给本底可能完全看不见

取 \(q=2\)，第一间隔的双底固定，端墙为二元 \(l,r\)，核 \(K(l,r)\) 在相等时 \(9/7\)，不等时一。它有严格正的两段真分解
\[
 K=\begin{pmatrix}2&1\\1&2\end{pmatrix}
         \frac1{21}\begin{pmatrix}11&5\\5&11\end{pmatrix}.
\]
第二间隔两端另取独立公平位，开核恒一。该间隔底上有两个公共位 \(b,c\)。用下列全局未归一权乘上第二端对的常数权
\[
 K(l,r)\,3^{1_{b=c}}3^{1_{l=b}}3^{1_{r\ne c}}\,
                 N_s(C_1\mid l)N_s(C_2\mid r),\qquad 0<s<1/2 ,
 \tag{RECT27}
\]
\(N_s\) 是翻转率 \(s\) 的二元通道。其它带可全取独立常核。固定 \(Z=(b,c)\) 后，左右乘子分别归入两列，正是 RECT3 的分块形式，RECT2 可按给出的正分解实现。

去掉 \(K\)，积掉列，对 \(b,c\) 求和得到外权
\(\left(\begin{smallmatrix}28&36\\36&28\end{smallmatrix}\right)\)，乘回 \(K\) 后四格都是 36。故两个间隔只给自身双底的端墙互信息全为零。给 \(Z\) 后，第一端对的对角积与反对角积之比为 \(81/49\)。对两端再加独立翻转，行列式乘 \((1-2s)^2>0\)，所以 \(I(C_1:C_2\mid Z)>0\)。独立重复即可令差任意大。这个反例只保留分块正权和双向分隔，没有原四维作用。

### 6.2　奇数列不能一概取系数一

在三个二元顶点的圈上取每条边相等权一、相异权三。两种同色配置各重一，其余六种各重九，总重 56。以常核为每处的一项试核，\(Q\) 为均匀积律。直接按真边缘计算
\[
 14\big(E_P\mathcal D_A-D_{\rm KL}(P_A\Vert Q_A)\big)
   =\log\frac{7^{28}}{3^{27}5^{15}}>0 .
 \tag{RECT28}
\]
此处看 RECT19 的扩展列即可。若要求私列与端点为不同变量，令每个端点和私列分别为同一顶点的独立小噪声副本，边相互作用取在各自的端点上。顶点置于本块内部并积分。所有概率严格正，在噪声趋零时保留上述极限及严格差额。因此 RECT22 的一般奇圈系数不能直接改为一。此例只涉及三列。所有列数的最优均值系数见 §8。

## 7　近似分解的两层最优指数

以下按原分母做第二次换律。仍用 RECT17，保留 \(\Delta\) 的符号。记 \(u=q-1,\ k_0=\lfloor q/2\rfloor,\ \alpha=q/k_0=1+\gamma\)。令
\(V=R^Y+\gamma\Delta\)。有
\[
 \boxed{E_{C\mid Z}\!\left[
 e^{\mathcal D_C/\alpha}
 \left(E_{E\mid C,Z} e^{-V/u}\right)^{u/\alpha}
 \right]\le1.}
 \tag{RECT29}
\]
从而对 \(d=\max\{u,\alpha\}\) 有
\[
 \boxed{E_P[e^{(\mathcal D_C-V)/d}\mid Z]\le1,\qquad
        P\{\mathcal D_C>V+dv\mid Z\}\le e^{-v}\quad(v>0).}
 \tag{RECT30}
\]
\(q\ge4\) 时 \(d=q-1\)，与真桥 RECT10 相同。\(q=2,3\) 时分别为 \(2,3\)。在 RECT24 的单侧校正下，RECT29–30 也可把 \(\Delta\) 换成 \(\sum_e\varepsilon_e\)。RECT22 的均值系数不变。

### 7.1　三处换律

固定 \(Z=z\)，省略此条件。给 \(\sigma_A\ll P_A\)，令 \(D_{\rm KL}(\sigma_A\Vert P_A)=a+b<\infty\)，\(a,b\) 依 RECT8。三律 \(\sigma,P,Q\) 都按 \(G^Y\) 补全 \(Y\)。对任意顶点集 \(B\) 记
\[
 \begin{split}
 a_B&=D_{\rm KL}(\sigma_{C_B}\Vert P_{C_B}),&
 h_B&=D_{\rm KL}(\sigma_{A_B}\Vert P_{A_B}),\\
 t_B&=D_{\rm KL}(\sigma_{A_B,Y}\Vert P_{A_B,Y}),&
 w_B&=D_{\rm KL}(\sigma_{A_B,Y}\Vert Q_{A_B,Y}).
 \end{split}
\]
空集用下标 \(0\)，全集用 \(*\)。于是 \(a_*=a,\ h_*=t_*=a+b\)，\(w_*-t_*=E_\sigma\Delta\)。数据处理及本格上有界的 \(\Delta\) 保证各数有限。只需证明 \(E_\sigma R^Y<\infty\) 的情形，故 \(I_\sigma(A:Y)\le E_\sigma R^Y<\infty\)。在 \(\sigma\) 下的 \(C,A\) 边缘相对积 Haar 都有有限 KL，因为原边缘密度有正上下界。可对这些边缘的对数作差。

第一处用 [DEN9](../physical-positive239/Dense.md) 的相对密度展开和 RECT15 在 \(\sigma\) 下的非负均值，得到
\[
 E_\sigma(\mathcal D_C-\mathcal D_A)
   \le u b-\sum_j (h_{-j}-a_{-j}).
 \tag{RECT31}
\]
具体地，把原 \(\mathcal D_C\) 改为 \(\sigma\) 密度后，原均值减去新均值为 \(-u a+\sum_j a_{-j}\)。对 \(A\) 用同一式。

第二处用 RECT20 第二行。原信息密度 \(i_P(A:Y)\) 的 \(\sigma\) 均值为 \(I_\sigma(A:Y)+t_0\)，因为给整 \(A\) 后的核完全相同。每个被减项的均值为
\(I_\sigma(A_j:Y\mid A_{-j})+t_{-j}-h_{-j}\)，故
\[
 E_\sigma(\mathcal D_A-R^Y)
   \le E_\sigma\mathcal D_P(A\mid Y)
        +t_0-\sum_j(t_{-j}-h_{-j}).
 \tag{RECT32}
\]
这里 \(\mathcal D_P(A\mid Y)\) 可直接用 RECT19 的有界密度比计算。只对整 \(A\) 给出的核用了共同补全，给少一列后需要保留上述差额。

第三处对 RECT19 取 \(\sigma\) 均值。\(\ell_B\) 的均值为 \(w_B-t_B-w_0+t_0\)。记 \(B_s=S_s^c\)，则
\[
 E_\sigma[\mathcal D_P(A\mid Y)-\gamma\Delta]
  =\frac1{k_0}\sum_s(t_{B_s}-w_{B_s})-t_0+w_0 .
 \tag{RECT33}
\]

### 7.2　删一列的 KL 抵消

对 \(j\in S_s\) 有 \(t_{B_s}\le t_{-j}\)。在这 \(k_0\) 个 \(j\) 上平均，再对 \(s\) 求和，每个 \(j\) 计 \(k_0\) 次。因此 \(\sum_s t_{B_s}\le\sum_j t_{-j}\)。又 \(w_{B_s}\ge w_0\)。合并 RECT31–33 得
\[
 \begin{split}
 E_\sigma(\mathcal D_C-V)
 &\le u b+\sum_j\left[a_{-j}-
        \left(1-\frac1{k_0}\right)t_{-j}\right]-\gamma w_0\\
 &\le u b+\frac1{k_0}\sum_j a_{-j}-\gamma w_0
 \le u b+\alpha a.
 \end{split}\tag{RECT34}
\]
最后两步用 \(t_{-j}\ge a_{-j}\) 以及 \(a_{-j}\le a\)。若倾斜只依赖行表，\(b=0\)，只需付各删列边缘的 KL。特别是所有删列边缘不变时，即便整表的相对熵很大，这一笔也为零。

为得 RECT29，置 \(H(C)=E_{E\mid C}e^{-V/u}\)，把 \(E\mid C\) 乘以 \(e^{-V/u}/H(C)\)，把 \(C\) 乘以 \(e^{\mathcal D_C/\alpha}H(C)^{u/\alpha}\) 再归一。代入 RECT34，左边扣去 \(u b+\alpha a\) 后等于归一常数的对数乘 \(\alpha\)。若有无穷费用，照 RECT9 先限制 \(R^Y\le N\)，并把 \(H=0\) 的行置零。还可先限 \(H\ge1/N'\)，使两级改权都有界，依次放开这两个截断。若 \(u\ge\alpha\)，对外层用 Jensen 得 RECT30。若 \(u<\alpha\)，对内层的 \(u/\alpha\) 次幂用 Jensen 即得。

### 7.3　行表层的系数至少为 \(1+\gamma\)

以下反例只用正分块表，每个间隔取一条有效带，其余带可填常核。先看一个共同的罕见位。理想表强制端点等于本顶点位，边核只许同位。若全一质量为 \(\epsilon\)，试律给全一留固定正质量，则在该点 \(\mathcal D_C=-\log\epsilon\) 且 \(\Delta=\log\epsilon+O(1)\)。

严格正的实现取 \(x\downarrow0,\ \tau=x^{q+1}\)。每列有一私位 \(C_j\)，两端各自用 RECT27 的 \(N_\tau\) 从它生成，作为 \(B_j\)。所有真边核与试核取
\[
 K=\begin{pmatrix}1&\tau\\\tau&x\end{pmatrix},\qquad D(l,r)=1 .
\]
真核可分成两份相同的严格正矩阵
\((K+\sqrt{\det K}\,I)/\sqrt{1+x+2\sqrt{\det K}}\)，相乘即得原核。试核只用一个辅助号，故 \(R^Y=0\)。积掉端点后列的相邻权为 \(N_\tau K N_\tau\)，对角为 \(1+o(1),x(1+o(1))\)，非对角为 \(O(\tau)\)。固定 \(q\)，所有非常值列的总重为 \(O(\tau^2)\)。若 \(D_1\) 为私位及全部端点皆一的事件，则
\[
 \begin{split}
 P(D_1)&\sim P(C=\mathbf1)\sim P(C_{-j}=\mathbf1)\sim x^q,\qquad
 Q(D_1)=2^{-q}(1-\tau)^{2q},\\
 \mathcal D_C-V&=(1+\gamma)q\log(1/x)+O(1)
                     \qquad\text{在 }D_1\text{ 上}.
 \end{split}\tag{RECT35}
\]
条件于 \(D_1\) 倾斜有 \(a=q\log(1/x)+o(1)\)，\(b=o(1)\)。这要求 RECT34 的行表系数至少为 \(1+\gamma\)。只积分这个事件，任何小于 \(1+\gamma\) 的正指数分母都会使矩发散。

### 7.4　端墙层的系数至少为 \(q-1\)，真中墙预报也如此

固定 \(q\)，取 \(m\ge2\)，私位 \(C_j\in\mathbb Z_m\)，每个端点字母集为 \(\{\perp\}\cup\mathbb Z_m\)。理想表上边核只许端点相等，每个顶点的两个端点同为 \(\perp\) 时私位均匀，同为群元时私位等于右减左。这样给两种情形各半的总质量后，前者给独立均匀列，后者给均匀零和列。在全 \(\perp\) 且零和时，原信息密度为 \(u\log((m+1)/2)\)。取预报 \(\delta_\perp\) 则这次的费用为零。以下用严格正表和最优局部预报保留同样的增长率。

令 \(P_c\) 为固定 \(\perp\) 且在群上平移 \(c\) 的置换矩阵，行是左端，列是右端。写 \(J\) 为全常数 \(1/(m+1)\) 矩阵，\(T=(1-\eta)I+\eta J,\ 0<\eta<1\)。每顶点权与开核取
\[
 B_j(c)=m^{-1}P_cT,\qquad K=D=T^2,\qquad K^-=K^+=T .
\]
辅助号就取真中墙，\(\Delta=0\)。这里 \(J\) 与各 \(P_c\) 对易。记 \(r=(1-\eta)^{3q}\)，\(s=\sum_j C_j\bmod m\)。固定列后取圈迹，未归一权为 \(m^{-q}\operatorname{Tr}(P_s T^{3q})\)。于是
\[
 \begin{split}
 P(C=c)&=\frac{1+mr\,1_{\{s=0\}}}{m^q(1+r)},\qquad
 P(C_{-j}=c_{-j})=m^{1-q},\\
 \mathcal D_C&=u\log\frac{1+mr\,1_{\{s=0\}}}{1+r}.
 \end{split}\tag{RECT36}
\]
令 \(D_\perp\) 为所有**端点**皆 \(\perp\) 且私位零和的事件，中墙仍按真桥积分。把给定列的圈迹从指定中墙处切开取对角可求真预报。写 \(p_\perp=P(Y_e=\perp)\)，则
\[
 \begin{split}
 P(D_\perp)&=\frac{[T_{\perp\perp}(T^2)_{\perp\perp}]^q}{m(1+r)},\\
 p_\perp&=\frac{r+(1-r)/(m+1)}{1+r},\quad
 P(Y_e=j)=\frac{1-p_\perp}{m}\quad(j\in\mathbb Z_m).
 \end{split}\tag{RECT37}
\]
在 \(D_\perp\) 上每条桥的 \(\perp\) 质量为
\(g=T_{\perp\perp}^2/(T^2)_{\perp\perp}\)，其余质量在群上平分，故
\(R^Y=q D_{\rm KL}(\operatorname{Bern}(g)\Vert\operatorname{Bern}(p_\perp))\)。
取 \(\eta=m^{-2}\) 后
\[
 P(D_\perp)\sim(2m)^{-1},\qquad
 R^Y\longrightarrow q\log 2,\qquad
 \mathcal D_C-V=u\log m+O_q(1)
       \quad\text{在 }D_\perp\text{ 上}.
 \tag{RECT38}
\]
此事件下列条件律为均匀零和，故 \(a=-\log P(s=0)=O(1)\)，\(b=\log m+O(1)\)。这要求端墙系数至少为 \(u\)，且单层指数分母小于 \(u\) 时矩发散。两例合起来证明 RECT30 的分母对一般分块律最优。它们没有声称原 Wilson 场能取等。

## 8　除三角形外，近似分解的 KL 系数都可降到一

§7 的独立集证明给出第一组系数。进一步在倾斜律上沿连续弧计熵，能把所有 \(q\ge5\) 的奇圈也包括在系数一之内。具体令
\[
 \gamma_*=1+1_{\{q=3\}},\qquad
 \alpha_*=1+\gamma_*,\qquad
 V_*=R^Y+\gamma_*\Delta .
 \tag{RECT39}
\]
则 RECT22–25 可取 \(\gamma_*\)，RECT29–30 可一起取 \(V_*,\alpha_*\)，单层分母为 \(\max(q-1,\alpha_*)\)。这是另一组带符号误差的指数估计，不用 \(\Delta\) 逐点非负。RECT35–38 对新系数仍成立，把其中 \(\gamma\) 换为 \(\gamma_*\) 即可。

### 8.1　用两邻的条件熵控制全弧

\(q=2,3\) 已由 §7 得出。以下 \(q\ge4\)，仍固定 \(z\)，用 §7.1 的三种律。令
\[
 f(B)=-E_{\sigma_Y}D_{\rm KL}(\sigma_{A_B\mid Y}\Vert Q_{A_B\mid Y})
       =w_0-w_B,
\]
\(f_r\) 为所有长度 \(r\) 的连续弧的 \(f\) 旋转平均，\(f_0=0\)。这些量都有限，基准 \(Q_{A\mid Y}\) 为顶点积，故 \(f\) 次模。展开相交两集的条件 KL，次模差恰为两差集给交集及 \(Y\) 后的条件信息。取相差一步的两条弧并平均，即得 \(f_r\) 的逐段增量递减。

设 \(N_j=\{j-1,j+1\}\) 是两邻，
\[
 c=f_q-f_{q-1},\qquad
 c_N=f_3-\frac1q\sum_j f(N_j).
\]
由 \(f(N_j)\le f(\{j-1\})+f(\{j+1\})\)，有 \(f_3\le2f_1+c_N\)。第 4 到第 \(q-1\) 段增量均至多 \((f_3-f_1)/2\)，故
\[
 2 f_q\le 2f_3+(q-4)(f_3-f_1)+2c
       \le q f_1+(q-2)c_N+2c .
 \tag{RECT40}
\]
给两邻与给其余所有顶点的差额需按 \(\sigma\) 支付。原 \(P\) 给 \(Y\) 后是圈上的成对作用，故
\[
 \begin{split}
 c_N-c
   &=\frac1q\sum_j I_\sigma(A_j:A_{(-j)\setminus N_j}
                                  \mid Y,A_{N_j})\\
   &\le\frac1q\sum_j(t_*-t_{-j}).
 \end{split}\tag{RECT41}
\]
这里差集表示相应坐标。确实，\(t_*-t_{-j}\) 是给 \(Y,A_{-j}\) 后单点条件律相对 \(P\) 的平均 KL。其分母只读 \(Y,A_{N_j}\)，再插入只给这些变量的 \(\sigma\) 条件律，余项非负。未把邻点分隔性转给倾斜律。

写 \(\operatorname{DTC}_\sigma\) 表相应密度按 \(\sigma\) 取均值。以 \(Q\) 顶点积为底展式，用 \(f_1\le0\)，
\[
 \operatorname{DTC}_\sigma(A\mid Y)= f_q-qc
 \le -f_q+(q-2)(c_N-c)
 \le w_*-w_0+(q-2)\left(t_*-\frac1q\sum_jt_{-j}\right).
 \tag{RECT42}
\]
由 RECT15 和 RECT20 第二行在 \(\sigma\) 下的均值，
\[
 E_\sigma\mathcal D_C
 \le \operatorname{DTC}_\sigma(A)-u a+\sum_j a_{-j}
 \le E_\sigma R^Y+\operatorname{DTC}_\sigma(A\mid Y)-u a+\sum_j a_{-j}.
\]
代入 \(w_*=a+b+E_\sigma\Delta,\ t_*=a+b\)，得
\[
 \boxed{E_\sigma(\mathcal D_C-R^Y-\Delta)
   \le u b+\sum_j\left[a_{-j}-\frac{q-2}{q}t_{-j}\right]-w_0
   \le u b+2a.}
 \tag{RECT43}
\]
照 RECT29 两层变分即可。这也解释奇圈的改进来自哪里。连续弧的增量比较只要求前三点和最后删去一点的条件熵，不必让两个独立点集恰好分尽整圈。

### 8.2　均值系数的反向检验

在三角形上取整数向量 \(X,Y,Z'\) 的均匀积底，各自在
\(\{0,\ldots,B-1\}^d,\{0,\ldots,2B-2\}^d,\{0,\ldots,3B-3\}^d\)。
取第一盒内点数最大的同平方范数层 \(S\)，则
\(\lvert S\rvert\ge B^d/(1+d(B-1)^2)\)。三条边分别要求
\(Y-X\in S,\ Z'-Y\in S,\ Z'-X\in 2S=\{2s:s\in S\}\)。
前两个增量与它们的中点同范数，平方恒等式迫使两者相等。因此真律在 \(B^d|S|\) 个等差三元组上均匀，任意两点决定第三点。试核全为一，\(Q\) 为上述积底。写 \(\Omega\) 为整个积盒，
\[
 \frac{\operatorname{DTC}_P(X,Y,Z')}{D_{\rm KL}(P\Vert Q)}
 =\frac{\log(B^d|S|)}{\log|\Omega|-\log(B^d|S|)}
 \longrightarrow 2\quad (d=B\to\infty).
 \tag{RECT44}
\]
每个固定盒可先把指示核的零换成正小数，并按 RECT28 加严格正的端点副本通道。真列熵和相对试核的 KL 回到上述有限值，后者也可由归一总权及 \(x\log x\) 在零处连续得到。其余列数只留一条边连接两个均匀同位，其他顶点独立，试核全一，则双总相关和 KL 相同且为正，再作同样正化。故 RECT39 的均值系数在这一类分块正表上最优。

## 9　交叉比也可取同一指数分母

在 RECT29–30 中改用 \(V=\sum_e J_e,\ \alpha=\alpha_*\)，仍成立。这里先证明一个只涉及真二端律 \(p\) 的估计。给定切分及其前缀，按 RECT13–14 张量相乘，写得分 \(c=\exp(-J/2)\)。取有限 KL 的倾斜二端律 \(\tau\)，两边缘 \(\mu,\nu\)，在它们的正密度支撑上写 \(L=p/(\mu\nu)\)。把张量向量 \(u\) 单独换号使 \(\langle b,u\rangle=c\)。由于 Gram 的绝对值至多一且不超过交叉比，故也不超过交叉比的平方根。于是
\[
 \begin{split}
 \left\|\int \sqrt L\,u\,d\tau\right\|^2
 &\le E_{\tau\otimes\tau}
             \sqrt{L(U,V')L(U',V)}
 \le\int L\,d\mu d\nu\le1,\\
 I_\tau(U:V)&\le E_\tau J+D_{\rm KL}(\tau\Vert p),\\
 E_\tau i_p(U:V)&\le E_\tau J+D_{\rm KL}(\mu\Vert p_U)
                                  +D_{\rm KL}(\nu\Vert p_V).
 \end{split}\tag{RECT45}
\]
第二个上端用 Cauchy。与单位球内的 \(b\) 配对取对数 Jensen 有 \(E_\tau\log L\le E_\tau J\)，展开两种真边缘比即给后两行。可先把 \(\sqrt L\) 截断再用非负收敛。若限制支撑丢掉了 \(p\) 的一部分，只把对应积分上控为一。

对 \(q=3\)，按 RECT14 的次序对各前缀用 RECT45 第二行。每步的条件 KL 至多 \(h_*=a+b\)，共 \(u\) 步。再用 RECT15 在 \(\sigma\) 下的均值和换底，
\[
 E_\sigma(\mathcal D_C-\textstyle\sum_e J_e)
 \le u(a+b)-u a+\sum_j a_{-j}\le u b+q a .
 \tag{RECT46}
\]

其余 \(q\) 取交替的 \(k_0\) 个顶点为 \(S\)，余集为 \(B\)。给 \(B\) 后 \(S\) 各点独立，故
\[
 \mathcal D_A=i_P(A_S:A_B)+\mathcal D_P(A_B\mid A_S).
\]
第一项按 RECT45 末行收所有跨边费用加 \(h_S+h_B\)。偶数圈第二项为零。奇数圈中 \(B\) 内只有一条边，两端记为集合 \(U\)，其余顶点条件独立。故第二项是这两端给 \(A_S\) 后的真信息密度。给 \(A_S\) 使用 RECT14 的二端指数估计，再对 \(\sigma\) 作熵变分，至多收此边费用加 \(h_{S\cup U}-h_S\)。总余项偶圈为 \(h_B+h_S\)，奇圈为 \(h_B+h_{S\cup U}\)。选 \(j\in S\)，另选 \(l\in B\)，奇圈时要求 \(l\notin U\)，这在 \(q\ge5\) 时可行。总余项至多 \(h_{-j}+h_{-l}\)。代回 RECT31，剩下各个 \(a_{-i}-h_{-i}\le0\)，得到
\[
 E_\sigma(\mathcal D_C-\textstyle\sum_e J_e)
 \le u b+a_{-j}+a_{-l}\le u b+2a.
 \tag{RECT47}
\]
两层系数因而对交叉比也可用。这里没有断言交叉比费用本身的指数最优性。

## 10　物理三对照和复算边界

1. **紧致 \(U(1)\) 与三色 Maxwell。** 分隔和 KL 链式也适用于紧阿贝尔原面律，平坦角与整数通量仍要按真圆保留。非紧自由场需先处理规范体积及谐和零模。按 [DAL §7](../physical-arealaw231/README.md)，纵向非零首模的格能量为 \(aE=2\operatorname{arsinh}\sin(\pi a/x)\)，先细化且方盒 \(x=Y\) 得 \(YE\to2\pi\)，固定 \(Y\) 再伸长 \(x\) 则给零。这里的局部信息上端本身不区分两种极限。
2. **四维含物质共形窗。** 固定正形状的有界热迹容许能量按 \(1/u_m\) 衰减。Banks–Zaks 候选和热边界 \(\mathcal N=4\) 还需分别核查物质项、旋量边界、正概率与局部分隔。不能从矩形几何把纯 Wilson 的给定律或开窗消失输入搬去。
3. **三维 Ising 型解禁闭。** 固定临界厚度 \(Z_c=1/T_c\) 有 \(Z_c/u_m\to0\)，不在四轴保持正比例的提取内。先给有限 \(n\) 再在物理外限讨论 \(4/n\) 与让带高只剩一个裸步有不同量词。本文没有给出随物理带高趋零的原场一致费用上端，也未得到物理质量隙。

从项目根执行

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -IB math_tools/handoffs/2026-12-15/physical-rectangle240/check.py --lean
~~~

只读 Python 标准库、NumPy 和现有 VerifiedCore 的 Lean 4.32.0、Mathlib 缓存。异地复算可用环境变量 `VERIFIED_CORE` 指向该目录。去掉 `--lean` 只跑有限复算。脚本不联网、不写结果文件、不抽生产样本。

| 范围 | 独立复算 |
| --- | --- |
| RECT2–3 | 按横向平移合并枚举 68,040 份面位置与方向，覆盖高度一格的组合边界情形，11,340 份碰中墙，19,440 次边界入射 |
| RECT4–12 | 固定种子 24001，152 组真预报或任意预报，直接积整表核对 28,672 个后验格、15,073,280 个桥条目。每组使用随机两层倾斜、只倾斜行表及混合指数的最优倾斜。76 份局部底的分母均检出与全余行分母的差异 |
| RECT13–26 | 30 份二至六列的正圈，2,718 份前缀，1,797,504 个条件条目，逐项核对扩列、交叉比证书、独立点集、真实律、试验律及其归一化。另有 120 组二元端点势校正 |
| RECT27–28 | 有理全表，124 次带噪行列式及一次整数幂严格比较。三角形差额约 \(0.04867026\) |
| RECT29–43、45–47 | 在上述 30 份圈上，各用一份随机倾斜和三次两层最优倾斜，逐个重算三处换律、弧平均、真分母以及前缀交叉比。另核 28 组严格正罕见位表、21 组有理数模加环积，检验较小分母的反向贡献 |
| RECT44 | 1,838 对同层点的中点检验，27,779 个三元组各核三次二元投影的单射性 |
| [Audit.lean](Audit.lean) | 52 条标量、有限和与整数引理，含有限 KL 非负、熵倾斜到指数、两层最优倾斜的消项。警告按错，逐条核验公理只来自 `propext`、`Classical.choice`、`Quot.sound` |

本次浮点等式最大绝对残差低于 \(4.45\cdot10^{-14}\)，无区间认证。条件积分、倾斜律的构造、连续空间上的向量对偶、几何分隔和物理限序由正文给出，未整体形式化。
