# 第 244 轮　真墙后验的相对熵与逐格热浴

2026-12-28。式号 WHH。[有限复算](check.py) · [Lean](Audit.lean) · [两弧分隔 ESC1–3、31](../physical-escape244/README.md) · [固定框 STR5、47](../physical-strain242/README.md)

**问题与结论。** ESC31 右端保留一次全带噪声重抽。在原场里，仅回程带内的一片纵键就迫使这个上端发散。改用给定初墙后沿原切面传递的概率密度，终墙的真分数发散要求它在每堵中间墙上都保有很大的相对熵。每一格的原场热浴熵损失都能从这份相对熵中扣除。

* WHH3 给 ESC31 的确定性障碍。它不排除 ESC24 中高次幂迹本身有界。
* WHH12–15 给逐格判据。在对径框列入全部原切面，若 \(\beta=O(\log k)\)，各墙高熵密度的热浴相对损失下界，平均至多为 \(O(\log k/k)\)。检验只需未钉顶点点规不变、每根键对数弦距 Lipschitz 常数至多 \(2\beta\) 的密度。
* WHH16–20 允许根据当前熵的上端，在同一底上改选带宽、热浴和非线性损失下界。WHH21–27 把双弧切口改成只查去程的一堵墙，代价是条件中加入回程中部一堵真墙。可在看过两底后选择这堵墙的位置，误差上端不依赖位置数。

## 1　原圆与 ESC31 的障碍

沿 [ESC §1](../physical-escape244/README.md) 同一四维各向同性基本表示 \(SU(2)\) Wilson 普通圆，正键概率 Haar，反行取逆，正面各乘一次 \(\exp[-\beta(1-\operatorname{ReTr}U_p/2)]\)。保留所有时间键、点规、普通 Gauss 全迹、整数重数、通量、动量、指定支撑相及共同四体积减法。工作圆 \((t,x,y,z)=(4,T,8,32)\)，每单位 \(k\) 格。未证合取仍为同一裸史上标准空间 \((4,8,32)\) 的单位热长普通热秩 \(X_j\) 有界及全尾 S1、同一 DAP10 正峰、沿 \(x\) 各首分量的 BU28 单片固定开窗信号消失。先固定正物理长度、余量、有限菜单及精度，再取共同晚原外盒及充分细相容格，升物理层，最后消 [EA4–7](../physical-arms204/README.md) 标记误差，合记 \({\rm v}\)。

取 \(0<d<T,\ 0<h<4\)。\(F\) 是 \(t=0,h\) 上从 \(x=0\) 到 \(d\) 的全部 \(x\) 键和含两端线的 \(y,z\) 键，绕满 \(y,z\)。在 \(x=0\) 的完整切向墙读 \(J\)，固定正质量 \(\nu\ne0\)，写 \(P_\nu=P_T(\cdot\mid J=\nu)\)。以下用标记后的真实条件边缘。初墙 \(Z_0\) 与终墙 \(Z_n\) 分别为 \(x=0,d\) 的完整切向墙扣去 \(F\)。由 ESC1，
\[
 i_\nu=\log\frac{p_\nu(Z_n\mid F,Z_0)}{p_\nu(Z_n\mid F)}
   \longrightarrow+\infty\qquad(P_\nu\text{ 概率}).                  \tag{WHH1}
\]
逐格估计只用原作用与分隔。使用物理合取之处在 WHH1 以及 §5 的普通正长热迹上界。

先看 ESC13、20、31。每对带的宽为 \(l\) 格，\(\lambda=114\beta\)，单键读数核为 \(r_\lambda(y\mid u)=e^{\lambda y\cdot u}/Z(\lambda)\)，\(Z(s)=\int_{S^3}e^{s u_0}d\omega(u)\)。\(T_j\) 是从带内自由键 \(W_j\) 到全部带内读数 \(Y_j\) 的条件期望，\(D_j=T_j^*T_j\)。取**回程**带内沿 \(x\) 的全部纵键。令 \(V=(4k)(8k)(32k)\)，这些键数为 \(lV\)。它们沿各条线都是开链，顶点不接触 \(F,J\)。在每条线固定一端的点规，再把其余顶点独立作 Haar 点规。沿链依次积分可见，任给原场，变换后这批纵键服从积 Haar。原条件律保持不变，故它们在该律下已经独立均匀。此处没有给定带的两堵界墙。

将输入限于这批键，并在输出端只留对应的读数，得到 \(lV\) 个独立单键通道的张量积。两端都是等距嵌入或正交压缩，故
\[
 \operatorname{Tr}D_j=\|T_j\|_{\rm HS}^2
 \ \ge\ \left[\frac{Z(2\lambda)}{Z(\lambda)^2}\right]^{lV}.           \tag{WHH2}
\]
令 \(R_j,c_\lambda\) 如 ESC27–31。由 \(0\le R_j\le I\)，以 \(D_j^{1/2}\) 两侧夹住指数算子后取迹，
\[
 \boxed{\displaystyle
 \operatorname{Tr}\!\left[D_j e^{-(2q-1)c_\lambda(I-R_j)}\right]
 \ \ge\ e^{-(2q-1)c_\lambda}
             \left[\frac{Z(2\lambda)}{Z(\lambda)^2}\right]^{lV}.}      \tag{WHH3}
\]
括号在 \(\lambda>0\) 严格大于一，且随 \(\lambda\) 递增，因 \((\log Z)''\) 为正方差。若 \(\inf\beta>0\)，则对 ESC22 的 \(1\le q\le m=O(k/\log k)\) 及所有带、底一致发散。\(c_\lambda\le1\) 已足够。此下界针对 ESC31 **右端**，不向左端传递。

WHH1 本身排除任一保留该极限的共同提取上 \(\beta\le1/36\) 的子列。确实无读数时，任一弦距 1-Lipschitz 函数在单位球面上的方差至多一，任一单位方向分量也如此。对单键条件均值求场导数，故 ESC15 可改用 \(c_{eg}=\beta N_{eg}\)，行和至多 \(18\beta\le1/2\)。在两弧严格内部各取一段同宽 \(l\asymp k\)，用 ESC16–18 的权及导数积分，不发读数，四点对数交比至多 \(72\beta(6V)2^{-(l-1)}\)。初端标记只改一头，积分后 \(|i_\nu|\) 仍受同一数控制，矛盾。

## 2　传播一份真正的后验

从初墙走向终墙，去程、回程各选 \(n-1\) 个严格内部切面，分别按行进方向排列。同序两面合为 \(Z_i\)，含所有切向 \(t,y,z\) 键，扣去 \(F\)。对径时可取两弧的全部原切面。先给 \(F=f,\nu\)，以下 \(P,E,\mu_i\) 分别指此条件律、期望及第 \(i\) 墙边缘。因每个正面只触及分隔墙及一侧，所有纵键仍在相应区间，且标记只乘初端，\(Z_0\to\cdots\to Z_n\) 是原场 Markov 链。

对非负函数定义 \(\operatorname{Ent}_\mu g=\int g\log g\,d\mu-(\int g\,d\mu)\log\int g\,d\mu\)。给定一组变量 \(U\) 时，\(\operatorname{Ent}(g\mid U)\) 按其正则条件律计算，**允许条件均值不等于一**。把一个初墙值 \(z\) 固定为函数参数，对 \(1\le i<j\le n\) 写
\[
 \begin{split}
 g_i^z&=\frac{dP(Z_i\in\cdot\mid Z_0=z)}{d\mu_i},\qquad
 d_i(z)=\operatorname{Ent}_{\mu_i} g_i^z,\\
 g_j^z&=E[g_i^z(Z_i)\mid Z_j],\\
 d_i(z)-d_j(z)&=E\operatorname{Ent}(g_i^z(Z_i)\mid Z_j).
 \end{split}                                                        \tag{WHH4}
\]
第二式用 Markov 性测任意有界终端函数。第三式由 \(u\log u\) 的条件期望相消。计算右端的场仍按 \(P\) 重抽，实际初墙不固定为参数 \(z\)。

在 \((f,z)\) 的真边缘下有
\[
 d_n(z)\longrightarrow+\infty\quad\text{依概率}.                       \tag{WHH5}
\]
对每个固定 \(b>0\)，有 \(d_n(z)\ge b P(i_\nu>b\mid Z_0=z)-1/e\)，负部用 \(-u\log u\le1/e\) 于 \(0<u<1\)。WHH1 给低分条件概率的均值趋零，再增 \(b\)。不要求熵的一致可积性。

### 2.1　哪些方向确实要查

在每个严格内部切面的顶点中，把接触已给原键的顶点钉住。允许其余顶点独立作点规，变换 \(U_{ab}\mapsto s_a U_{ab}s_b^{-1}\)。这些变换在全圆上延拓为其余顶点取恒等，既不动 \(F,J\)，也不动参数 \(z\) 所在的初墙。分子、分母边缘都不变，故 \(g_i^z\) 可取在这些点规下不变的版本。有限格上积分掉墙外坐标得到正连续密度，标记只在初墙，故可逐点读这一性质。

对内部墙一根自由切向键 \(e\)，写 \(L_e\) 为单坐标弦距 Lipschitz 常数。由 Bayes，\(g_i^z(w)\) 正比于从初墙至本墙的过去侧积分固定初墙为 \(z\) 和积分初墙之比。本墙内的纯切向作用与整个未来侧因子相消。每根键在过去侧只触一张跨 \(x\) 面，改变该键时每个对数积分的差至多 \(\beta\) 乘弦距。于是
\[
    L_e(\log g_i^z)\le2\beta .                                      \tag{WHH6}
\]
这不要求初端标记乘子在初墙自身的点规下逐格不变。

### 2.2　只按点规约去后的键数付熵

去程单墙有 \(V\) 个顶点，钉住两片上的 \(p=2(8k)(32k)\) 个。自由切向键 \(3V-2p\) 根。每条时间线在两个钉点之间选一片有根森林，令所有未钉顶点各有一条父边，共 \(V-p\) 条。回程单墙无钉点，保留任一根，选 \(V-1\) 条生成树边。逐顶点点规可使这些树边全为一。因此按去程、回程、双墙分别记剩余键数为
\[
 M_+=2V-p,\quad M_-=2V+1,\quad M=M_++M_- .                           \tag{WHH7}
\]
下文双墙用 \(M\)，改查去程单墙时用 \(M_+\)。由 WHH6，两墙值各自化到树边为一后，逐根改动其余键，得到 \(\operatorname{osc}\log g_i^z\le4\beta M\)，从而 \(d_i(z)\le4\beta M\)。

还有对正比例初墙有效的上端。记
\[
 c(s)=s(\log Z)'(s)-\log Z(s),\quad
 B=\min\{4\beta M,\ M c(6\beta)+\log 2\}.
                                                                         \tag{WHH8}
\]
对给定 \(f\) 的几乎处处取值，
\[
 E_{z\sim\mu_0}\exp\{d_i(z)-M c(6\beta)\}\le1,\qquad
 P_{z\sim\mu_0}\{d_1(z)\le B\}\ge1/2 .                              \tag{WHH9}
\]
证明如下。初墙是否固定都一样，内部树边独立 Haar，给树边后由相应点规把其余键推到同一份树边为一的条件律。严格地说，在积 Haar 坐标中保留树边，按树边确定的点规改变其他键，后者条件于树边的积 Haar 不变。原场密度在新坐标与树边无关，故相对积 Haar 的熵只计剩余键。也可在树边为一的连续密度版本中直接算。

给完整补场，一根剩余键的条件律是模 \(s\le6\beta\) 的球面指数律，标记及给定资料都不触这根键。它对 Haar 的相对熵为 \(c(s)\le c(6\beta)\)，因 \(c'(s)=s(\log Z)''(s)\ge0\)。只给一部分补场时用混合凸性，再对剩余键逐个用链式，得 \(p_{i|z}\) 对原墙积 Haar 的相对熵至多 \(M c(6\beta)\)。若 \(p_i\) 为 \(\mu_i\) 对同一积 Haar 的密度，则
\[
    d_i(z)\le M c(6\beta)+E[-\log p_i(Z_i)\mid Z_0=z].
\]
取指数用条件 Jensen，再对 \(z\) 平均，\(E[1/p_i(Z_i)]=1\)，得 WHH9。由半圆底积分 \(Z(s)\ge c_0 e^s(1+s)^{-3/2}\)（取 \(1-u_0\le(1+s)^{-1}\)），故 \(c(s)\le\tfrac32\log(1+s)+O(1)\)。WHH9 用一次即可，下面所有位置都用 \(d_i\le d_1\)。

## 3　真带热浴的反向检验

对 \(1\le i<j\le n\) 及墙 \(i\) 的函数 \(g\)，下列任一量都可作为下文的 \(\mathcal L_{ij}(g)\)，也可对有限可测的候选取最大。写 \(\mathcal X_{-C}\) 为全圆除去键集 \(C\) 的原键。

1. 取 \(E\operatorname{Ent}(g(Z_i)\mid \mathcal X_{-C})\)，其中 \(C\) 是墙 \(i\) 的全部自由键或一个无共面色组。给补场后同色键独立，单键条件律如 §2.2。分色贪心至多十九色。全墙更新可保留墙内所有相互作用。
2. 取 \(E\operatorname{Ent}(g(Z_i)\mid Z_a,Z_j)\)，\(0\le a<i<j\)。这是两切口间开区间内**连纵键一起**的热浴，只把 \(g\) 读在内部墙。给全圆其余键也得到同一量，因固定两界后真桥按原作用独立于外场。\(a=i-1,j=i+1\) 只需两步桥。
3. 取 \(E\operatorname{Ent}(g(Z_i)\mid Z_j)\)，即单向转移的准确熵损失。这个版本需要真二墙边缘。

设 \(D(g)=\operatorname{Ent}_{\mu_i}g\)。增加条件后平均条件熵只降。以上三种的条件都含 \(Z_j\)，故由 WHH4，
\[
 0\le\mathcal L_{ij}(g)\le D(g),\qquad
 d_j(z)\le d_i(z)-\mathcal L_{ij}(g_i^z).                            \tag{WHH10}
\]
各项用同一 \(f,\nu\) 下的实际边缘。只有在热浴内部给全补场。若直接把全补场另给预测者，\(g_i^z\) 和 \(d_i\) 均会改变。

固定 \(A\ge1\)。称 \(\mathcal G_i\) 为正连续函数 \(g\) 满足 \(\int g\,d\mu_i=1\)、§2.1 的未钉点规不变性及 WHH6 的集合。只在
\[
 \mathcal G_i(A,b)=\{g\in\mathcal G_i: A\le D(g)\le b\}
                                                                         \tag{WHH11}
\]
检验。取相邻步的相对熵损失下界
\[
 \alpha_i(f)=\inf_{g\in\mathcal G_i(A,B)}
       \frac{\mathcal L_{i,i+1}(g)}{D(g)},\qquad \inf\varnothing=1 .     \tag{WHH12}
\]
在 \(d_n(z)\ge A,\ d_1(z)\le B\) 上，
\[
 d_n(z)\le B\prod_{i=1}^{n-1}(1-\alpha_i(f)).
                                                                         \tag{WHH13}
\]
而 WHH5、9 给出只含底的必要条件
\[
 \boxed{\displaystyle B\prod_{i=1}^{n-1}(1-\alpha_i(f))
            \longrightarrow+\infty\qquad(P_\nu^F\text{ 概率}).}          \tag{WHH14}
\]
确实对固定 \(K>A\)，若底上的乘积上端不超过 \(K\)，在这份底的至少一半初墙质量上 \(d_n\le K\)。故此类底的质量至多 \(2P_\nu\{d_n\le K\}\)。完全不必给所有初墙值统一付最坏密度比。

若 \(\beta=O(\log k)\)，有 \(\log B\le3\log k+\log\log(2+\beta)+O(1)\)。用 \(-\log(1-\alpha)\ge\alpha\)，必有
\[
  \log B-\sum_i\alpha_i(f)\longrightarrow+\infty
                   \qquad(P_\nu^F\text{ 概率}).                     \tag{WHH15}
\]
对径时 \(n\asymp k\)，故以趋一概率平均相对损失下界至多 \(O(\log k/k)\)。反之在固定正质量的底上，若 \(\sum_i\alpha_i\ge\log B-O(1)\)，或更一般地 WHH14 左端有固定上界，即可排除合取。取共同提取上的正上极限质量即足够。这项检验不问低熵方向或线性化谱隙。

## 4　按实际熵上端改变检验

对各对 \(i<j\)，在同一底上置
\[
 \begin{split}
 G_{ij}(b)&=\sup\bigl(\{A\}\cup
       \{D(g)-\mathcal L_{ij}(g):g\in\mathcal G_i(A,b)\}\bigr),\\
 B_1&=\max(A,B),\qquad
 B_j=\min_{1\le i<j}G_{ij}(B_i).
 \end{split}                                                        \tag{WHH16}
\]
也可只保留某些起点 \(i\)，每个 \(j\) 至少留一个。\(G_{ij}\) 不减，在 \(b\ge A\) 上不超过 \(b\)。若 \(d_1(z)\le B\)，归纳给 \(d_j(z)\le B_j\)。当 \(d_i<A\) 用熵单调性，当 \(d_i\ge A\) 用 WHH10。与 WHH14 相同，
\[
 \boxed{B_n\longrightarrow+\infty\qquad(P_\nu^F\text{ 概率}).}          \tag{WHH17}
\]
这个递推可在固定一份底后比较不同宽度、热浴与截断，不为位置数付概率费用。若只按比例估计，也可逐步用 \(B_i\) 替代 WHH12 的 \(B\)，把当前上端压下去后再估下一格。取上确界时并不要求每堵墙的极值函数能来自同一份初墙。

所有有限格的这些数有可测版本。可先按参考点令 \(\log g\) 为零，在固定点规不变与 WHH6 限制下由等度连续取紧集，再依 \(\mu_i\) 作归一。各熵和平均条件熵对该紧集连续，对底可测。取可数稠密网，放宽闭区间限制 \(1/r\)，最后令 \(r\to\infty\)，紧性给原极值。空集用上面各式的约定。

**非线性损失。** 给定非减正连续函数 \(\psi\) 于 \([A,\infty)\)，记 \(H(s)=\int_A^s du/\psi(u)\)。若在 \(\mathcal G_i(A,B_i)\) 上有
\[
 \mathcal L_{ij}(g)\ \ge\
 \min\{D(g)-A,\ a_{ij}(f)\psi(D(g))\},\qquad a_{ij}\ge0,              \tag{WHH18}
\]
允许使用对每一跳分别证明的系数。取所有已证的从 \(1\) 到 \(n\) 的递增路径，令 \(S(f)\) 为路径上 \(a_{ij}\) 之和的最大值。若 \(d_n>A,\ d_1\le B\)，任何一步都不可能碰到 \(d_i-A\) 的截断，否则 \(d_j\le A\)。因而
\[
 H(d_i)-H(d_j)\ \ge\ \frac{d_i-d_j}{\psi(d_i)}
        \ \ge\ a_{ij},\qquad
 H(d_n)\le H(\max(A,B))-S(f).                                        \tag{WHH19}
\]
若 \(H(\infty)=\infty\)，右端在底概率下必须趋于无穷。若 \(H(\infty)<\infty\)，则 \(S(f)\to0\) 依底概率成立。两者都由 WHH9 的半数初墙与 WHH5 推出。例如
\[
 \psi(u)=u(1+\log(u/A))^\gamma,\quad
 \begin{cases}
 H(s)=\log(1+\log(s/A)), &\gamma=1,\\
 H(\infty)=1/(\gamma-1), &\gamma>1 .
 \end{cases}                                                        \tag{WHH20}
\]
第一种在一般档 \(\beta=O(\log k)\) 只留下 \(O(\log\log k)\) 的总量，第二种连固定正总量都不允许。这里**需要** WHH18 的加强下界，未从线性情形推出加速。还可把 \(\psi\) 换成分段正连续非减函数，分别使用不同熵区间的估计。

## 5　给回程一堵墙，只查去程

在回程严格内部固定一个正宽闭段，令 \(U\) 包含该段的整组场。与去程端墙之间两边各留固定正宽空隙 \(g_1,g_2\)。把去程整段（含两头）记为 \(D\)。未给底时用 [STR5](../physical-strain242/README.md) 的两柱支配，得概率 \(Q_D,Q_U\) 使
\[
 P_\nu^{D,U}\le C Q_D Q_U,\qquad
 C=\frac{\mathcal Z_x(g_1)\mathcal Z_x(g_2)}
          {\mathcal Z_x(T)\,P_T(J=\nu)}=O(1).                        \tag{WHH21}
\]
这里 \(\mathcal Z_x\) 是沿 \(x\) 的普通归首热迹。也可将两柱各放宽一点再投影。取相对熵并减掉两个非负边缘项，\(I_\nu(U;Z_0,F)\le I_\nu(U;D)\le\log C\)。这一步使用固定物理空隙。

令 \(L_r\) 为 \(U\) 内任一完整切向墙，位置 \(r=R(F)\) 可以按两底任选，写 \(L=(R(F),L_{R(F)})\)。由条件数据处理，
\[
 \begin{split}
 I_\nu(Z_0;L\mid F)&\le I_\nu(Z_0;U\mid F)\le\log C,\\
 i_\nu(Z_0:Z_n\mid F,L)
 &=i_\nu+ i_\nu(Z_0:L\mid F,Z_n)-i_\nu(Z_0:L\mid F)
       \longrightarrow+\infty\quad(P_\nu\text{ 概率}).
 \end{split}                                                        \tag{WHH22}
\]
第二行是点态密度恒等式。中间一项低于 \(-b\) 的概率至多 \(e^{-b}\)，末项正部均值至多 \(\log C+1/e\)。这些误差对位置规则一致。不能在选位置时再看回程原场然后丢掉选择事件。

给 \(F,L,\nu\) 后，回程在 \(L\) 处分开，左右两段只分别改变两头的权。所有严格内部的去程**单墙**形成真正的 Markov 链。WHH4–20 全部适用，起始键数换成 \(M_+\)，可取 \(n\) 为去程实际格步数，对任意固定 \(d>0\) 都有 \(n\asymp k\)。所有热浴与密度都按这个新增条件下的真实边缘计算。若 \(C_r(f,L_r)\) 是在该份条件下算的 WHH14 左端或 WHH16 的末项，则对任意固定有限 \(K\)，有
\[
 \boxed{\displaystyle
 E_\nu\left[\max_{r\subset U}
       P_\nu\{C_r(F,L_r)\le K\mid F\}\right]\longrightarrow0 .}        \tag{WHH23}
\]
在每一格按 \(f\) 取达到最大值的首个位置，正是 WHH22 允许的选择。最大值在条件概率**外**，没有声称先看所有墙值后的并事件消失。

因此若在正质量的底上，可以选到 \(r\)，使正比例的条件墙值上有
\[
 \sum_{i=1}^{n-1}\alpha_i(f,L_r)\ge
        \log B_+-C_0,\qquad
 B_+=\min\{4\beta M_+,\,M_+ c(6\beta)+\log2\},                        \tag{WHH24}
\]
其中 \(C_0\) 为固定常数，即与本合取矛盾。也可直接检验 WHH17 或 WHH19。

### 5.1　位置数不入误差的有限格估计

WHH23 还有定量形式。简记 \(X=Z_0,\ Y=Z_n,\ i=i_\nu,\ i'=i_\nu(X:Y\mid F,L)\)，所有 \(p\) 均含标记。\(q(X,F)\) 为 WHH21 中 \(Q_D\) 的相应边缘，\(q_f(l)\) 为 \(Q_U\) 在 \(R(f)\) 所选墙上的边缘。在给定 \(f\) 时省略确定的位置编号。投影 WHH21 给 \(p(X,F,L)\le C q(X,F)q_F(L)\)，故
\[
 \begin{split}
 e^{i-i'}&=\frac{p(L\mid X,F)p(L\mid Y,F)}
                   {p(L\mid F)p(L\mid X,Y,F)}
       \le C\,U_1 U_2,\\
 U_1&=\frac{q(X,F)}{p(X,F)},\qquad
 U_2=\frac{q_F(L)p(L\mid Y,F)}{p(L\mid F)p(L\mid X,Y,F)} .
 \end{split}                                                        \tag{WHH25}
\]
在真支撑上 \(E_\nu U_1\le1\)。对 \(U_2\)，先消去 \(p(L\mid X,Y,F)\)，积分 \(X\)，再积分 \(Y\) 把 \(p(L\mid Y,F)\) 平均成 \(p(L\mid F)\)，故 \(E_\nu U_2\le1\)。Cauchy 给
\[
 E_\nu e^{(i-i')/2}\le\sqrt C,\qquad
 P_\nu\{i'<i-\log C-2t\}\le e^{-t}\qquad(t>0).                       \tag{WHH26}
\]
若给 \(F,L,X\) 后的末熵 \(d_n\le K\)，用 WHH5 的证明取 \(b=2(K+1/e)\)，条件低分概率至少一半。再用 WHH9 的半数初墙，按 WHH23 选择位置，得
\[
 \boxed{\displaystyle
 E_\nu\max_{r\subset U}P_\nu\{C_r\le K\mid F\}
 \le4\big[P_\nu\{i_\nu\le 2(K+1/e)+\log C+2t\}+e^{-t}\big],
 \qquad K>A.}                                                       \tag{WHH27}
\]
两次取半分别来自两种条件概率，不需要独立性。此处 \(C\) 是两柱支配常数，\(C_r\) 是所选位置下的熵上端。

## 6　适用范围与复算

* WHH2–3 是原有限格的下界。WHH14、17、23 是在 WHH1 输入下的必要条件。未给出原场 WHH12 或 WHH18 的足够下界，尚未排除合取。
* 所用热浴只是在指定条件律下重抽一批原键。全局未条件的热浴谱、普通物理传递谱以及这里的高熵损失分别涉及不同算子与不同测度。没有把热浴步数换成物理时间，也未作四维质量隙断言。
* 在项目根运行下列命令。Python 使用 NumPy 和标准库。有限群 \(Q_8\) 的 4,096 个配置检验树边与约去后的熵，另有 200 个球面积分、40 张标记双弧表、240 张条件单臂表、2,800 次桥损失、240 次分色损失、180 个按底选位置的规则、4,399 个有理数截断例及 3,125 条有理数路径。有限表上的试探函数取含真实后验的有限名单，熵门槛按表缩小，只检验递推代数。Lean 4.32 从本地只读 Mathlib 缓存核查 24 条有限和、标量损失及递推引理。没有生产场样本。物理极限、连续群测度、点规与条件期望的论证在正文中。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -IB math_tools/handoffs/2026-12-15/physical-wallheat244/check.py --lean
~~~
