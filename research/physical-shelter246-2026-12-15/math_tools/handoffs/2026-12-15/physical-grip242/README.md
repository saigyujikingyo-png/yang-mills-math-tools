# 第 242 轮　只给矩形两底，直接比较两端私墙

2026-12-27，式号 GRP。[复算](check.py) · [Lean 引理](Audit.lean) · [TSL37–40](../physical-slit240/README.md) · [LP37–42](../physical-loops241/README.md) · [两臂分离 EC32](../physical-gap208/README.md) · [外权抵消 RECT27](../physical-rectangle240/README.md)。

**主结论在 §8。** 设原物理合取。固定矩形宽度或 \(d=o(L)\)，取 \(hL\to0\)，先按原限传每个正高度。只给矩形本身两底的两端私墙信息密度，以趋一概率至少为 \((1-o(1))\log[Y_s(L)/(hL)]\)，见 GRP46、63。同阶指数下端适用于有固定正重叠的候选所需公共标签数及平均普通秩。§9 给出右端多报一条有限消息后的近一方向和这条消息的代价。没有这条消息时，§6 的有限反例表明还缺什么。

**两只镜像已够给出第一步。** 在同一长圆上取一只宽 \(d\)、高 \(h\) 的真实短带矩形。给它自己的上下两底 \(f\)，再读左右私墙 \(l,r'\)。令 \(P\) 为原圆律，取这三组变量的真实边缘。若 \(L-2d\ge2\)，每个固定 \(s>0,\ 0<\eta<1\)，充分大 \(L\) 和 \(0<hL\le c_\eta\) 有
\[
 \boxed{\quad
 i=\log\frac{p(l,r'\mid f)}{p(l\mid f)p(r'\mid f)}
 \ \ge\ \tfrac12\log Y_s(L)+\tfrac12\log(1/(hL))-C_{\eta,r,s}
 \quad\text{除原概率 }\eta+o_*(1).\quad}                         \tag{GRP1}
\]
这里不读中墙、矩形以外的底或补时间带。输给 [TSL28、30](../physical-slit240/README.md) 的两栏现在就是 \(l:r'\)。对同一联合律有固定正重叠的候选，公共标签数及平均普通秩各至少为 \(c_{\eta,r,s}\sqrt{Y_s/(hL)}\)。等距时带可用保留份额的热熵，还可一次指定许多带的加权和。见 §4、§5。

**关键步骤。** 两处隔开的空隙里，上下两排同时留空。按筛后的两端私墙各自补一侧空隙，得到一份比较律。用原短时传递的收缩性，重配至多耗掉每张片内部相关的一半。把两空隙的资料展开时，每张片内部的相关原来各有一整份。余下半份的符号有利。随后才用横向空隙和一次物理反射。整个论证保留真回程。仅从两口开链的近一谱或从给定两底后中墙对两端联合的信息，不能直接作这一步。

**边界。** 下端仍以原物理合取为前提。§6 给出严格正表，短时与横向的收缩、两只物理镜像式的条件独立、短链给余片后近一和指定缺口消失可以同时成立，单矩形两端的第二奇异值却趋零。该表只检验两臂和两种指定删口，未实现 §8 的全套布局。未证明四维原场的近一结论，也未否定物理合取。

## 1　原史、读数和两处空隙

沿 [SEC1–5](../physical-sectors238/README.md)、[THN1–8](../physical-thinning240/README.md) 的同史。四维各向同性基本表示 \(SU(2)\) 普通 Wilson 圆，正键取概率 Haar，反向取逆。每几何正面乘 \(\exp[-\beta(1-\operatorname{ReTr} U_p/2)]\) 一次。真实时间键、点规、普通 Gauss 全迹、通量动量和全部整数重数、裸历史、指定支撑相与共同体积减法不变。物理下端使用普通全尾 S1、标准空间 \((4,8,32)\) 单位热长热秩有界、DAP10 普通正峰，以及各指定首分量内 [BU28](../physical-bulk201/README.md) 的固定单片开窗信号消失。

\[
 (t,x,y,z)=(4,L,8,32),\qquad k=u_m d_N,\quad u_m=2^m u_0,\quad
 P_{UV}=K^{-1}S_h(U,V)S_{4-h}(V,U)\,dU\,dV .
 \tag{GRP2}
\]
每物理单位 \(k\) 格。先定充分大整数 \(L\)、\(0<h<1\)、所有正物理尺度、读数菜单、相容分母、截断和余量，在共同充分晚原外盒及每盒充分细的相容格读原二重限，再升物理层，最后消去标记误差，记为 \(*\)。再长 \(L\)。可先定随 \(L\) 变化的短时，每个正 \(h\) 仍先传原限。实取 \(h=j/k\) 趋预定值，整圈等分时取相容格。此处只做长圆本身的检验。

\(U,V\) 是相距 \(h\) 的真实整片。\(S_h=S^j\) 是首根归一的普通时间传递，\(0\preceq S\preceq1\)。写 \(Z_b=\operatorname{Tr}S^{bk},\ K=Z_4,\ \pi(u)=S_4(u,u)/K,\ w_j=e^{-4E_j}/K\)，指数按 [THN1](../physical-thinning240/README.md) 的物理能量。\(Y_s=(\sum_j w_j^{1+s/4})^{-4/s}\)，\(H,H_\downarrow(\xi)\) 分别为热熵及从最大权起取满 \(\xi\) 份后 \(-\log w_j\) 的归一均值。有限格和极限按语境区分。\(r\) 是横向首簇根数。

沿 \(x\) 取两段长 \(d\) 的镜像矩形，绕满 \(y,z\)，在 \(t\) 上均用 \([0,h]\)。两处未读段分别以 \(x=0,L/2\) 为中心，宽 \(g_0,g_1>0\)，有 \(2d+g_0+g_1=L\)。从第一处空隙向第二处看，按反射重排两侧的方向，记
\[
 \begin{array}{c|ccc}
  &\text{第一空隙}&\text{两矩形}&\text{第二空隙}\\ \hline
 U&G_0&F_0&H_0\\
 V&G_1&F_1&H_1
 \end{array}
 \quad
 F=(F_0,F_1)=(f_+,f_-),\quad G=(G_0,G_1),\quad H'=(H_0,H_1).
 \tag{GRP3}
\]
下文仅在 §2 记 \(H=H'\)。每只矩形底包括该段两行的全部正 \(x\) 键和含端线的 \(y,z\) 键。两端私墙含带内全部时间键和严格内部的 \(y,z\) 键。两只第一端墙组成 \(X=(l_+,l_-)\)，另一端组成 \(Y=(r'_+,r'_-)\)。置 \(D_e=(f_e,l_e,r'_e)\)，\(e=+,-\)。两臂物理放置的次序为
\[
 G\ \big|\ l_+,f_+,r'_+\ \big|\ H'\ \big|\ r'_-, f_-, l_-\ \big|\ G.
\]
横向反射倒转 \(x\) 键取逆。在第一端和第二端分别切开两只矩形。界面按半权，交角按相邻块分权。法向连接键和未给内场都作真实积分。与 [RECT2–3](../physical-rectangle240/README.md) 相同，每张面只触及一块的活动键。因此有非负核
\[
 \begin{split}
 W(F,G,H',X,Y)&=A(F,G,X)\,B(F,H',Y)\,C(F,X,Y),\\
 C(F,X,Y)&=K_{f_+}(l_+,r'_+)K_{f_-}(l_-,r'_-),\\
 \int W\,dX\,dY&=S_h(U,V),\qquad
 p(F,G,H',X,Y)=W\,S_{4-h}(V,U)/K .
 \end{split}                                                     \tag{GRP4}
\]
所有密度以相应积 Haar 为底。\(W\) 只含短臂，已计首根归一。整片给定后 \(X,Y\) 的真桥是 \(W/S_h\)。真实的单矩形端对概率另含框外权，不能直接以 \(K_f\) 归一代替。

## 2　原格熵恒等式

本节只需 GRP2、4 和 \(S_h\) 的收缩。用 \(H\) 表第二空隙，\(i=0,1\) 标两张整片 \(U_0=U,U_1=V\)。任取筛选律 \(\sigma\ll P\)，记 \(a=D(\sigma\Vert P)<\infty\)。可直接在所列坐标上筛选，或先在更大表筛选再投影，后者只缩小 \(a\)。定义两份比较概率
\[
 \begin{split}
 R&=\sigma_{FXY}\,\sigma_{G\mid FX}\,\sigma_{H\mid FY},\\
 R'&=\sigma_{FGH}\,\sigma_{X\mid FG}\,\sigma_{Y\mid FH},\\
 T_i(\tau)&=I_\tau(G_i:H_i\mid F_i),\qquad
 J_A=I_\sigma(A_0:A_1)\quad(A=F,FG,FH).
 \end{split}                                                     \tag{GRP5}
\]
\(R\) 正好保留 \(W\) 的三个因子各自所见的边缘。它没有保留整片联合。量 \(D\) 一律用自然对数。固定格真核严格正连续有界，\(a\) 有限使各投影密度对数在自身律下绝对可积。\(R,R'\) 由这些密度相乘相除构造，其对数在自身及 \(\sigma\) 下的可积性由对应边缘得出。无需跨格的正下界。

### 2.1　一次收缩抵消两份单片费用

给任一概率密度 \(q\)，\(q_i\) 为其两张整片边缘。定义
\[
 \mathcal A_W(q)=\int q\log\frac{q}{W\sqrt{q_0(U)q_1(V)}}\ge0 .
 \tag{GRP6}
\]
分母质量为 \(\langle\sqrt{q_0},S_h\sqrt{q_1}\rangle\le1\)。故上式是概率相对次概率的 KL。重配时 \(\int\log W\,d(\sigma-R)=0\)，且 \(\int\log R\,d(\sigma-R)=0\)。每片的 \(F_iG_i,F_iH_i\) 边缘保持，所以
\[
 \begin{split}
 \mathcal A_W(\sigma)-\mathcal A_W(R)
  &=D(\sigma\Vert R)-\tfrac12\sum_i[T_i(\sigma)-T_i(R)],\\
 D(\sigma\Vert R)
  &= I_\sigma(G,X:H,Y\mid F)-I_\sigma(X:Y\mid F),\\
 D(\sigma\Vert R')
  &= I_\sigma(G,X:H,Y\mid F)-I_\sigma(G:H\mid F).
 \end{split}                                                     \tag{GRP7}
\]
最后两式展开两侧条件密度即可。再将 \(I_\sigma(G:H\mid F)\) 的四个边缘熵各按两排展开，得
\[
 I_\sigma(G:H\mid F)=T_0(\sigma)+T_1(\sigma)+I_\sigma(U:V)-J_{FG}-J_{FH}+J_F .
 \tag{GRP8}
\]
特别是两份 \(T_i(\sigma)\) 各先有系数一。

令
\[
 b=E_{\sigma_{UV}}D\big(\sigma_{XY\mid UV}\Vert W/S_h\big),\quad
 d_i=D(\sigma_{U_i}\Vert\pi),\quad
 F_h(U,V)=S_h(U,V)/\sqrt{\pi(U)\pi(V)} .
\]
直接将 \(\sigma=\sigma_{UV}\sigma_{XY\mid UV}\) 代回 GRP6，
\[
 I_\sigma(U:V)-\mathcal A_W(\sigma)
    =E_\sigma\log F_h-b-\tfrac12(d_0+d_1),\qquad
 b+\tfrac12(d_0+d_1)\le a .                                     \tag{GRP9}
\]
后式因为 \(a\ge b+D(\sigma_{UV}\Vert P_{UV})\)，在所列坐标上取等号。两片在 \(P\) 下各为 \(\pi\)。合并得到完整余项
\[
 \boxed{\begin{aligned}
 I_\sigma(X:Y\mid F)={}&E_\sigma\log F_h-J_{FG}-J_{FH}+J_F
                  -b-\tfrac12(d_0+d_1)\\
 &+\tfrac12\sum_i[T_i(\sigma)+T_i(R)]
     +D(\sigma\Vert R')+\mathcal A_W(R).
 \end{aligned}}                                                  \tag{GRP10}
\]
最后一行所有项非负。原时间回程已含在 \(P\) 和 \(b\) 的定义里。即使 \(T_i\) 随细化无界，也不必估计它的大小。只给一排留口会破坏 GRP5 保留的边缘，单独把外权拆成左右乘积也得不到 GRP10。

### 2.2　给定可预测的插入

还可取 \(V=V_0(F,G,X)V_1(F,H,Y)V_2(F,X,Y)>0\)，每格上各因子及逆有界，令 \(M\) 上控核 \(\int WV\,dX\,dY\) 在整片 Haar 上的算子范数。这里字母 \(V\) 只在本段表示倍率。保留原筛选律，GRP6 对 \(WV/M\) 仍成立。因 \(R\) 与 \(\sigma\) 在三项所见坐标上各自同分布，GRP10 最后一项恰为
\[
       \mathcal A_W(R)=\mathcal A_{WV/M}(R)+E_\sigma\log(V/M)
                         \ \ge\ E_\sigma\log(V/M).                 \tag{GRP11}
\]
这允许按真实的底和对应端墙选插入，须一并计入整核的范数。取一已经足够。对归一预报还有 §5 的单端版本。

设 \(j_A=\log[p_A/(\pi_{A_0}\pi_{A_1})]\)，\(A=FG,FH\)，此处 \(\pi_{A_i}\) 取相应片的投影。记 \(i_{XY}=i_P(X:Y\mid F)\)。有
\[
 E_P\exp\left\{\tfrac14\big[\log F_h-j_{FG}-j_{FH}-i_{XY}\big]\right\}\le1 .
 \tag{GRP12}
\]
确实 \(J_A\le E_\sigma j_A+a\)，\(I_\sigma(X:Y\mid F)\le E_\sigma i_{XY}+a\)。后式的校正是 \(D_{FXY}+D_F-D_{FX}-D_{FY}\le a\)，\(D_B=D(\sigma_B\Vert P_B)\)。代入 GRP9–10，再取指数倾斜。用 GRP11 时方括号内还可加 \(\log(V/M)\)。这是无需物理合取的有限格检验。

## 3　只留一只矩形

从这里起恢复 \(H\) 表热熵，第二空隙记 \(H'\)。沿 \(x\) 的普通传递另除自己的首根，写 \(W^x_g=S_x^{gk},\ \mathcal Z(g)=\operatorname{Tr}W^x_g\)。令
\[
 J=\mathcal Z(g_0)\mathcal Z(g_1)/\mathcal Z(L).
 \tag{GRP13}
\]
在未给两底的原圆上，\(D_+,D_-\) 隔着两处完整空隙。由 [EC4](../physical-gap208/README.md) 有概率 \(Q_+,Q_-\) 使 \(P_{D_+,D_-}\le JQ_+Q_-\)。逐处以普通热核对角平方根之积上控回程，两实段各自积分用算子收缩即可。故
\[
 I_\sigma(D_+:D_-)\le a+\log J .
 \tag{GRP14}
\]
\(g_0,g_1\ge1\) 时 \(\limsup_*\log J\le 2\limsup_*\log\mathcal Z(1)=O(1)\)，由标准热秩输入。两隙只要固定正长，也可保留实际的 \(\log J\)。此处完全没有给定穿过空隙的单排或双排读数。

记 \(B_e=(f_e,l_e),\ C_e=(f_e,r'_e)\)，以 \(I_\sigma(B_+:B_-)\) 为例记 \(I_{B,\sigma}\)，同样定义 \(I_{C,\sigma},I_{D,\sigma},I_{f,\sigma}\)。按镜像两组拆四个熵，得到
\[
 \begin{split}
 I_\sigma(X:Y\mid F)-\sum_e I_\sigma(l_e:r'_e\mid f_e)
   &= I_{D,\sigma}+I_{f,\sigma}-I_{B,\sigma}-I_{C,\sigma}\\
   &\le a+\log J .
 \end{split}                                                     \tag{GRP15}
\]
最后只须 \(I_{B,\sigma}\ge I_{f,\sigma}\) 和 GRP14。特别对真分母的 \(i_e=i_P(l_e:r'_e\mid f_e)\)，GRP9–10、15 给
\[
 \boxed{\quad
 E_\sigma(i_++i_-)\ge E_\sigma\log F_h
                 -J_{FG}-J_{FH'}-4a-\log J .\quad}               \tag{GRP16}
\]
系数四分别来自 GRP9、GRP14 和两次更换信息分母。若保留 \(I_\sigma(l_e:r'_e\mid f_e)\)，四降至二。GRP12 的指数矩也有替换版，把 \(i_{XY}\) 换成 \(i_++i_-+\log J\)，分母四改六。

给定任一只看正半圆的低事件 \(E_+\)，在负半圆取完整反射规则 \(E_-\)。给 \(x=0,L/2\) 的两堵完整切向环墙，真实左右半圆条件独立且镜像同律。可在各侧使用独立私币。因此
\[
                P(E_+)^2\le P(E_+\cap E_-) .                    \tag{GRP17}
\]
这一步只在原律使用，筛选和另算分母放在其后。两边的普通概率相等来自物理反射，独立只在给完整反射墙后成立。以下两种读法均把同一双低事件投到 GRP16。

### 3.1　直接得到 GRP1

先取任意小的固定 \(\epsilon>0\)。由 [TSL6–8、34–36](../physical-slit240/README.md) 的双轴试向量核 \(0\le\mathcal K_2\le1\)，给 \(b\ge1\)，有
\[
 E_P(1-\mathcal K_2)\le8\epsilon+C(e^{-cL}+b^2 hL)+o_*(1),\qquad
 E_{\pi\otimes\pi}\mathcal K_2\le132000\epsilon^{-4/s}/(b^2Y_s)+o_*(1).
 \tag{GRP18}
\]
第二项可直接用 TSL36 的逐行上端。两轴的实际平移分母均在传限前先给足。令 \(i_{UV}=\log[p_{UV}/(\pi\otimes\pi)]\)，则
\[
 P\{i_{UV}\le \log A\}\le E_P(1-\mathcal K_2)+A E_{\pi\otimes\pi}\mathcal K_2,\qquad
 E_P\frac{e^{i_{UV}}}{F_h}\le Z_{4-h}/K\le e^{C hL+o_*(1)} .
 \tag{GRP19}
\]
后式先用 GRP2 和长回程的对角 Cauchy，再用两端各有边缘 \(\pi\)，见 [THN36](../physical-thinning240/README.md)。取 \(b^2=c_\eta/(hL)\ge1\)，先给 \(\epsilon\) 和 \(c_\eta\) 足够小，再给 \(A=c'_{\eta,s}Y_s/(hL)\) 足够小的系数。用 Markov 控制后式。于是除去 \(\eta^2/8+o_*(1)\) 的原质量有
\[
                     \log F_h\ge\log(Y_s/(hL))-C_{\eta,s}.          \tag{GRP20}
\]

对 GRP3 两种删口 \(FG,FH'\)，[EA9–12](../physical-arms204/README.md) 或 [LP13](../physical-loops241/README.md) 给共同次律 \(P^\circ\le P\)，质量至少 \(1-Ce^{-cL}-o_*(1)\)，满足
\[
 (P^\circ)_{A_0,A_1}\le (2r)^2\,\pi_{A_0}\otimes\pi_{A_1},
                  \qquad A=FG,FH' .                              \tag{GRP21}
\]
具体地，在两空隙各取一段宽至多 \(L/8\) 的完整内口。对每个删法，保留同一标记下两排余片的积律支配，各条件边缘受 \(2r\pi\) 支配。在微移处按正差削量，取消标记后按共同部分削回，最后投到所用坐标。按对原场的密度取两次削量的最小值，损失至多相加。未要求两种删法在各格恰有同一份条件律。

若 \(P\{i_+<\tau\}>\eta\)，由 GRP17 可在双低事件、GRP20 好集和 GRP21 次律的交上取质量 \(\xi\ge\eta^2/2\) 的次律，归一为 \(\sigma\)。此时
\[
 a\le\log(1/\xi),\qquad J_{FG},J_{FH'}\le2\log(2r)+\log(1/\xi).
 \tag{GRP22}
\]
前者由密度支配，后者先相对 GRP21 的积律算 KL，再去掉两侧的非负边缘 KL。故 GRP16 迫使
\[
               2\tau\ge \log(Y_s/(hL))-C_{\eta,r,s}-\log J .
 \tag{GRP23}
\]
将门槛再下调固定余量，取 \(g_0=g_1=(L-2d)/2\ge1\)，即得 GRP1。可以平移至任意预定位置。对 \(0<d<L/2\) 的一般宽度，保留额外的 \(-\tfrac12\log J\) 即可。有限格若取整，利用原格实际的 \(g_0,g_1,J\)，各固定正长的热迹可先取稍短正长上控。

## 4　预定多条时间带的有符号和

取 \(h=4/n,\ n\ge L\)，同一横向布局，沿时间读相邻的 \(n\) 条带。记 \(i_{a,+}\) 为第 \(a\) 带只给自己两底的真端对信息密度。任选事前权 \(w'_a\ge0,\ \sum_a w'_a=1\)，取
\[
 T_+=\sum_a w'_a i_{a,+},\qquad
 T_-=\sum_a w'_a i_{a,-}.
\]
权可只落在一条带或任意子集，亦可把其余带全部保留在原样本中。这里没有在每条带给整圈余片。充分大 \(L\) 后有
\[
 \boxed{\displaystyle
 \limsup_* P\left\{2T_+<
 H_\downarrow(\eta^2)+\log(n/L)
        -C_{\eta,r}(1+L^2/n)-\log J-\delta\right\}\le\eta
 \qquad(\delta>0).}                                             \tag{GRP24}
\]
\(J\) 可用物理极限或共同上端。未筛选的原均值还满足
\[
 \boxed{\displaystyle
 \liminf_* 2E_P T_+\ge
 H+(1-C e^{-cL})\log(n/L)-C_r(1+L^2/n)-\log J .}                  \tag{GRP25}
\]

**同一次削量。** 对全部 \(n\) 排先按 [LP13、37](../physical-loops241/README.md) 的方法各作一种整圈删口的积律支配，再交于 [THN8](../physical-thinning240/README.md) 的整圈好集，所得 \(P^\flat\le P\) 的质量 \(m\ge1-Ce^{-cL}-o_*(1)\)。每种删法的比较底保留为 \(\sum_\nu p_\nu\bigotimes_a\pi_{\nu,a}\)，每个 \(\pi_{\nu,a}\le 2r\pi\)。投到任意相邻两排只需 GRP21 的系数。必须先投影再去掉标记。用 \((2r)^n\) 的粗支配会损失这个结论。删法只有两种，时间带数不乘到首簇外的失率。

对任意同一份 \(0\le\lambda\le P^\flat\) 质量 \(\xi\ge\eta^2/2\)，取 \(\sigma=\lambda/\xi\)。在每条带上 GRP22 都成立。[THN35](../physical-thinning240/README.md) 与 [LP39](../physical-loops241/README.md) 对原配对的同一估计给
\[
 E_\sigma\log F_{h,a}\ge H_\downarrow(\xi)+\log(n/L)-C_\eta(1+L^2/n)
 \quad\text{按原限下端，所有预定 }a .                           \tag{GRP26}
\]
此处的 \(F_{h,a}\) 用第 \(a\) 带的两张整片。只需 THN35 的原配对下端，换配费用已由 GRP5–10 处理。应用时投影的是整圈好集内的次律，故即使筛选看过内部和其他带也有效。代 GRP16 按权相加，
\[
 E_\sigma(T_++T_-)\ge
 H_\downarrow(\xi)+\log(n/L)-C_{\eta,r}(1+L^2/n)-\log J .           \tag{GRP27}
\]
若正侧低事件质量超过 \(\eta\)，GRP17 使双低事件交好次律的质量至少 \(\eta^2-Ce^{-cL}-o_*(1)\)。用 [THN18](../physical-thinning240/README.md) 补回指数小的缺量。明确地，热自信息先截到 \(C_1 L\)，则当 \(\xi<\eta^2\) 时
\[
 \xi H_\downarrow(\xi)\ge
 \eta^2 H_\downarrow(\eta^2)-C_1 L(\eta^2-\xi)-\epsilon_{C_1L},
                 \qquad\epsilon_{C_1 L}\le Ce^{-cL}.
\]
得 GRP24。取 \(\lambda=P^\flat\) 时相同补量给 \(mH_\downarrow(m)\ge H-O(Le^{-cL})-o_*(1)\)。每带 \(E_P e^{-i_{a,e}}\le1\)，故 \(E_P e^{-T_e}\le1\)，坏部上的负部积分至多一。按反射取原均值即得 GRP25。加密项上的 \(Ce^{-cL}\) 保留，允许 \(\log n\) 任意大。GRP24 没有给事后挑选最坏单带的同一失率。

## 5　筛后、重抽、公共标签和带符号秩

用 \(p=P_{f,l,r'}\)，令 \(B\) 是 GRP1 的指数门槛，或 GRP24 单带门槛的指数，故 \(p\{i<\log B\}\le\eta+o_*(1)\)。以下均以该门槛说明，遇到等号可先留固定余量。

**重新计算条件概率。** 对任何 \(q\le p/\xi\)，四个边缘各用自己的分母重算 \(i_q\)。在 \(q\) 下写 \(d_A=dq_A/dp_A\)。有
\[
 i_q-i=\log d_{flr'}+\log d_f-\log d_{fl}-\log d_{fr'},\qquad
 q\{i_q<\log B-2\log(1/\xi)-2v\}
       \le(\eta+o_*(1))/\xi+2e^{-v}.                              \tag{GRP28}
\]
两被减项逐点受支配，前两项在 \(q\) 下各有倒数期望至多一。任一只看底的右端概率预报 \(\rho_f\)，把分母 \(q(r'\mid f)\) 换成它，另扣 \(v\) 和失率 \(e^{-v}\) 即可，因为 \(E_q[\rho_f(r')/q(r'\mid f)]\le1\)，允许奇异部分。换左端同理。若从整场筛选后投到这里，仍只须所列支配。

**两份真端对。** 给同一份实底，按 \(p(\cdot\mid f)\) 独立抽两份 \((l,r'),(\bar l,\bar r)\)。取
\[
 C_f=\tfrac12\log
 \frac{p(l,r'\mid f)p(\bar l,\bar r\mid f)}
      {p(l,\bar r\mid f)p(\bar l,r'\mid f)}.
\]
两个原配对各用 GRP1 或 GRP24，交叉对各按条件积律，\(e^i\) 均值一。因此
\[
 P^{[2]}\{C_f<\log B-v\}\le2\eta+2e^{-v}+o_*(1),\qquad
 E^{[2]} e^{-2C_f}=1 .                                          \tag{GRP29}
\]
末式只交换两右端。此处用真实条件概率，补带产生的两端耦合仍在。只换 \(K_f\) 的交叉比是另一个量。

**公共标签。** 若候选 \(\widetilde p\) 在自身底与标签 \(J'\) 给定后两端独立，或读到左端后由 \(\gamma_{f,l}(dy)\) 发号、再由 \(\beta_{f,y}\) 生成右端，给任意预报 \(\tau_f\) 写 \(\widetilde i=\log(d\gamma_{f,l}/d\tau_f)(J')\)。[TSL28、30](../physical-slit240/README.md) 直接给
\[
 \begin{split}
 \operatorname{ov}(p,\widetilde p)&\le p\{i<\log B\}
       +\widetilde P\{\widetilde i>\log R\}+\sqrt{R/B},\\
 \operatorname{ov}(p,\widetilde p)&\le p\{i<\log B\}
       +\sqrt{E_{\widetilde p_f}\mathcal N(\widetilde p_{l,r'\mid f})/B}.
 \end{split}                                                     \tag{GRP30}
\]
\(\mathcal N\) 是在候选自身边缘上计算的条件期望奇异值总和。第一行在低发号比部分以 \(R\) 倍条件积律上控，再以几何平均估高分区重叠。第二行用候选奇异系平方包络逐底作同一估计。候选可改底和端点边缘，允许有符号有限分离展开，但输出是概率。重叠 \(\ge\zeta>0\) 时选 \(\eta=\zeta/4\) 与 \(R=(\zeta/4)^2 B\)，发号比超过 \(R\) 的候选质量至少 \(\zeta/2-o_*(1)\)。取均匀报告底即给所需标签数。平均普通秩至少为平均 \(\mathcal N\)，后者至少 \((\zeta/2)^2 B\)。若仅在质量 \(\ge\zeta\) 的真实底上真条件期望的 \(\mathcal N\) 被小量统一控制，取该部分归一作候选，重叠即为该部分质量。故有同阶的典型真底下端。这里比较的是一个真端点对，未用 TSL20 的开核分解。

## 6　近一谱的反查

### 6.1　短时开链的近一方向确实可在单臂消失

这里用两个独立同律的镜像半边，各个半边用下述一份表。两处反射面可各加独立均匀的公共变量，半边核不读它们。空隙两端的未插入传递为常核一，GRP13 的分离常数可取一。所有积分底为相应有限集合上的均匀概率。

取素数 \(p\)。每半边在一张整片上的三处坐标依次为
\[
 g=(a,x)\in\mathbb F_p^2,\quad u\in\mathbb F_p,\quad
 k'=(b,y)\in\mathbb F_p^2,\qquad z=a+b+xy+u.
\]
两半边的 \(g\) 归第一空隙，两份 \(k'\) 归第二空隙，两份 \(u\) 归矩形底。对 \(t>0\) 单半边用时间传递
\[
 D(v)=p1_{v=0}-1,\qquad T_t(w,\bar w)=1+e^{-t}D(z-\bar z),\qquad
 S_t=T_t\otimes T_t .                                            \tag{GRP31}
\]
\(T_t\) 在常数、中心化标签函数、其余空间的根为 \(1,e^{-t},0\)，故正时半群、逐点严格正、正半定收缩。\(K=(1+(p-1)e^{-4})^2\)，\(\pi\) 均匀。给一整片后另一片删任一整组 \(g\) 或 \(k'\)，两份独立均匀位 \(a\) 或 \(b\) 使所有标签消失，余片投影恰为独立底。在两张片上用 GRP2，真回程为 \(S_{4-h}\)。两半边仍独立，且给两处反射变量后相互镜像。

私墙状态空间 \(\mathbb F_p^3\)。写 \(l=(t,X)\)，\(r'=(s,Y)\)，\(X,Y\in\mathbb F_p^2\)，\(J_0=\operatorname{diag}(1,-1)\)。以两排 \(w,\bar w\) 的坐标组成
\[
 g_*=(a-\bar a,x,\bar x),\qquad k_*=(b-\bar b,y,\bar y),\qquad
 f=(u,\bar u).
\]
取 \(P_\alpha(v,w)=1+\alpha(p^3 1_{v=w}-1)\)，\(\alpha=e^{-h/4}\)，\(\beta=e^{-h/2}\)。短带未归一核为
\[
 P_\alpha(g_*,l)\,
 [1+\beta D(t+s+X^\top J_0Y+u-\bar u)]\,
 P_\alpha(r',k_*).
 \tag{GRP32}
\]
方括号的两侧行和均为一。积掉 \(l,r'\) 得 \(T_h\)，因 \(\alpha^2\beta=e^{-h}\)。可在方括号两旁任意多次插入 \(P_{\alpha_j}\)，相应调大中间系数，使这些数的积仍等于 \(\beta\)，全部因子严格正。这样有任意多道真实内部切口。

给开链的余片，即第一排只缺 \(g\)，第二排只缺 \(\bar k'\)，每半边的两个标签各有一个未知均匀加数。长回程对角平方根是常数。由此开链两个口之间，归一条件期望至少有 \(p^2\) 个奇异值不小于 \(e^{-2h}\)，单半边的 \(p\) 个至少为 \(e^{-h}\)。给余片的短臂是 Markov 链，这些下端传给任意有序的两道内部切口。取 \(L=\lceil\log p\rceil,\ h=\epsilon/L\)，其中 \(\epsilon>0\) 固定任取小，\(\log K\asymp L\)，上述奇异值趋一。

现在只给一只矩形的底 \(f\)。在 GRP32 乘真回程，积掉 \(g_*,k_*\)。两端边缘各自均匀，令 \(v=t+s+X^\top J_0Y+u-\bar u\)，\(\delta=\alpha^2e^{-(4-h)}\)，端点真联合密度为
\[
 \frac{(1+\beta D(v))(1+\delta D(v))}{1+(p-1)\beta\delta}
     =1+qD(v),\qquad
 1-q=\frac{(1-\beta)(1-\delta)}{1+(p-1)\beta\delta}.              \tag{GRP33}
\]
故 \(P(v=0\mid f)=q+(1-q)/p\to1\)，信息密度以趋一概率为 \(\log p+o(1)\)。另一方面，由 \(J_0\) 可逆，
\[
 E_{s,Y}D(t+s+X^\top J_0Y+u-\bar u)
         D(t'+s+{X'}^\top J_0Y+u-\bar u)
       =1_{X=X'}(p1_{t=t'}-1).                                    \tag{GRP34}
\]
右边作为均匀概率底上的算子，是投影到每个 \(X\) 内去掉 \(t\) 均值的空间再乘 \(p^{-2}\)。所以端点条件期望除常数外的非零奇异值全部为 \(q/p\)，重数 \(p^2(p-1)\)。即使给定真实底，也没有非常数近一方向。若两端各自提取公平二值标签，一致率最多 \((1+q/p)/2\)。GRP30 的公共标签指生成或预测所需的中间量，不能改读为从两端分别恢复同一公平位。

这个反查保持两处指定空隙上的分离和删口、完整的正时半群、真回程及 GRP4 的开积分。它没有四维各向同性、所有位置的删口和全部平移缝，也没有在任意内部切口去掉读数后的同一横向谱。它只否定从所列有限性质及开链近一直接推到单矩形近一的步骤。用原作用的额外结构改进仍有余地。

### 6.2　物理范围

有限格重配只用真实面分隔和正时间收缩，紧致阿贝尔场也可检查这些步骤。非紧 Maxwell 需另处理规范体积与谐和零模。对含物质的共形窗，须另查边界条件、正权、同一传递与开窗前提。固定物理临界厚度 \(Z_c\) 在 \(u_m\) 单位下是 \(Z_c/u_m\to0\)，不能把三维 Ising 解禁闭临界情形代入这里的固定正形限序。各有限表和 Lean 验证均未给出四维原场上与 GRP1、24 冲突的上端，也未给出质量隙。

## 7　三只分离矩形的加强

对短于四分之一周长并留实隙的矩形，可同时使用总相关和双总相关。设 \(d\le L/4-1\)，其余输入和限序同 §1。下述改动各自成立。

* GRP1 右边可提高到
\[
 \boxed{\quad
       i\ge\tfrac59[\log Y_s(L)+\log(1/(hL))]-C_{\eta,r,s}
          \quad\text{除原概率 }\eta+o_*(1).
 \quad}                                                         \tag{GRP35}
\]
  这里 \(c_\eta\) 可减小。GRP28–30 同用提高后的门槛，特别是单矩形近似生成所需公共标签数和平均普通秩至少为 \(c_{\eta,r,s}(Y_s/(hL))^{5/9}\)。
* GRP24 中 \(2T_+\) 换成 \((9/5)T_+\)，\(H_\downarrow(\eta^2)\) 换成 \(H_\downarrow(\eta^4)\)，把固定空隙费用吸收进常数。GRP25 的 \(2E_P T_+\) 同样换成 \((9/5)E_P T_+\)。全部常数可相应改取。

### 7.1　一次全重配与三次局部重配

取三只分离矩形，给全部两底 \(F=(F_0,F_1)=(f_e)_{e=1}^3\)，空隙下标按模三。把第 \(j\) 处空隙的两排资料合成 \(G_j=(G_{j0},G_{j1})\)，把靠该空隙的两道端墙合成 \(E_j=(r'_{j-1},l_j)\)，写 \(A_j=(G_j,E_j)\)。三处向量用 \(G,E,A\) 表示，\(U_i=(F_i,G_{1i},G_{2i},G_{3i})\)，\(i=0,1\)。与 GRP4 完全相同的面分隔给
\[
      W=\prod_j B_j(F,G_j,E_j)\prod_e K_{f_e}(l_e,r'_e),
        \qquad \int W\,dE=S_h(U,V).                              \tag{GRP36}
\]
一次 \(E\) 包括六道私墙。此处不作三点圆的两色分割。

对一组三坐标 \(Z=(Z_1,Z_2,Z_3)\)，省略给定 \(F\) 的记号，写
\[
 \mathcal T(Z)=\sum_j H_\sigma(Z_j\mid F)-H_\sigma(Z\mid F),\qquad
 \mathcal D(Z)=\sum_j H_\sigma(Z_{-j}\mid F)-2H_\sigma(Z\mid F).
\]
此处 \(H_\sigma\) 是相对相应 Haar 底的条件熵。两量都是条件互信息的非负和，删去每个坐标内部的一部分资料时均不增。双总相关可用 [RECT1](../physical-rectangle240/README.md) 的逐项链式或按单坐标数据处理验证。定义
\[
 T=\sum_{i=0,1}\mathcal T_\sigma(G_{1i},G_{2i},G_{3i}\mid F_i),\qquad
 D=\sum_{i=0,1}\mathcal D_\sigma(G_{1i},G_{2i},G_{3i}\mid F_i).
\]
每张片有 \(2\mathcal D-\mathcal T\ge0\)，因为差正是三个 \(I(G_{ji}:G_{ki}\mid G_{li},F_i)\) 之和，其中 \(j<k\)，\(l\) 是余下一个指标。故 \(2D\ge T\)。

重配概率取
\[
 \begin{split}
 R_* &=\sigma_{FE}\prod_j\sigma_{G_j\mid FE_j},\\
 R_j &=\sigma_{FE}\,\sigma_{G_j\mid FE}\,
                       \sigma_{G_{-j}\mid FE_{-j}} .
 \end{split}                                                     \tag{GRP37}
\]
第二式对单个 \(G_j\) 给全部六墙，对余下两处作一次联合填补。两式都保留各 \((F,G_j,E_j)\) 边缘和 \(FE\) 边缘，且 \(\sigma\) 对各自 \(\log R\) 的期望等于 \(R\) 自身的期望。令 \(C=\mathcal A_W(\sigma)\)。GRP6–7 的同一步减法给
\[
 \begin{split}
 \mathcal T(A)-\mathcal T(E)&=D_{\rm KL}(\sigma\Vert R_*)\le C+T/2,\\
 \mathcal D(A)-\mathcal D(E)+\mathcal T_\sigma(G\mid F,E)
      &=\sum_j D_{\rm KL}(\sigma\Vert R_j)
                     \le 3C+(T+D)/2 .
 \end{split}                                                     \tag{GRP38}
\]
第一行每张片的对数密度差为该片总相关减 \(R_*\) 的同量。第二行的第 \(j\) 处则为 \(I_\sigma(G_{ji}:G_{-j,i}\mid F_i)\) 减 \(R_j\) 的同量。三处相加时这些二分互信息的和恰为该片总相关加双总相关。两行都舍去重配后的非负量。第二行左端的恒等式也可直接展开。每个 KL 是
\[
 H_\sigma(G_j\mid F,E)+H_\sigma(G_{-j}\mid F,E_{-j})-H_\sigma(G\mid F,E).
\]
这给出额外的非负总相关，符号不能调换。

令 \(u=I_\sigma(U:V)\)，\(J_B=I_\sigma(F_0,G_{B,0}:F_1,G_{B,1})\)，此处 \(B\subset\{1,2,3\}\)。按两排拆熵，
\[
 \begin{split}
 \mathcal T(G)&=T+u-\sum_j J_{\{j\}}+2J_\varnothing,\\
 \mathcal D(G)&=D+2u-\sum_j J_{-j}+J_\varnothing .
 \end{split}                                                     \tag{GRP39}
\]
设 \(b_*=\max_j J_{-j}\)，则 \(J_{\{j\}}\le b_*\)。用 GRP38 和删资料的单调性，
\[
 \mathcal T(E)\ge u+T/2-3b_*-C,\qquad
 \mathcal D(E)\ge 2u+(D-T)/2-3b_*-3C .                              \tag{GRP40}
\]
按三分之一、三分之二合并，\((2D-T)/6\) 可舍去。

### 7.2　用横向未读段分开三只端对

令 \(D_e=(f_e,l_e,r'_e)\)，\(w=\mathcal T_\sigma(D_1,D_2,D_3)\)，这里不给任何底。由三处未读空隙的 [EC4](../physical-gap208/README.md)，
\[
 w\le a+\log J_3,\qquad
 J_3=\prod_{j=1}^3\mathcal Z(g_j)/\mathcal Z(L).
\]
置 \(M=\sum_e I_\sigma(l_e:r'_e\mid f_e)\)。则
\[
            \mathcal T(E)\le M+w,\qquad
            \mathcal D(E)\le M+2w .                               \tag{GRP41}
\]
确实 \(H_\sigma(E\mid F)\ge\sum_e H_\sigma(l_e,r'_e\mid f_e)-w\)，由总相关之差即得。对总相关的每个正项 \(H_\sigma(E_j\mid F)\) 分到各自的端点，仅给自己的底。对双总相关的正项 \(H_\sigma(E_{-j}\mid F)\) 按矩形分开，一只矩形若还剩两端，须保留联合熵。对每一只，三次中有一次保留联合熵，另两次各保留一个单端熵。减去两次整表熵后得到第二式。

结合 GRP40–41，得到
\[
 \boxed{\quad
 M\ge \tfrac53 u-3b_*-\tfrac73 C-\tfrac53 w.
 \quad}                                                         \tag{GRP42}
\]
用 GRP9 得 \(u\ge E_\sigma\log F_h-a+C\)。再由 GRP2、长回程的对角 Cauchy，
\[
 C=a+E_\sigma\log(S_{4-h}/K)
       -\tfrac12\sum_i\int\sigma_{U_i}\log\sigma_{U_i}
   \le a+\log(Z_{4-h}/K).
 \tag{GRP43}
\]
若 \(a\) 在更大表上计算，首个等号改为小于等于。上端逐片以 \(S_{4-h}(x,x)/Z_{4-h}\) 为比较概率，去掉两份非负 KL 即得。因此对三只矩形的真分母有
\[
 E_\sigma\sum_e i_e\ge
 \tfrac53 E_\sigma\log F_h -3 b_* -7a
    -\tfrac23\log(Z_{4-h}/K)-\tfrac53\log J_3 .                    \tag{GRP44}
\]
三次改分母另付 \(3a\)，总计 \(5/3+2/3+5/3+3=7\)。这也是只用正时收缩、真实面分隔与空隙迹的有限格不等式。

### 7.3　为何用四只镜像，只算三只

在每个四分之一圆中点放同宽矩形，留正余量。取相容格使反射轴通过原层。先把第一只低事件沿 \(x=L/4,3L/4\) 反射，再把前两只同时低的事件沿 \(x=0,L/2\) 反射。用两次 GRP17 即有
\[
     P(E_1\cap E_2\cap E_3)\ge P(E_1\cap E_2\cap E_3\cap E_4)
                                  \ge P(E_1)^4.                   \tag{GRP45}
\]
只需前三只，故第四只连同其两侧空隙在 GRP36 中归为一处大空隙。三段实隙均至少一，\(\log J_3=O(1)\)。同一底、端对和反射规则照用，无需三点圈的反射不等式。

在三处实隙内各取内口，GRP21 对三种删法同时削量，故 \(b_*\le 2\log(2r)+\log(1/\xi)\)。GRP35 用 GRP20，改分配失率 \(\eta^4/8\)，在三低交上取 \(\xi\ge\eta^4/2\)。由 \(\log(Z_{4-h}/K)=O(hL)\) 和 GRP44 即得。GRP24 的加强在同一整圈好次律上用 GRP26，再用 GRP45 和 THN18 补到 \(\eta^4\)。GRP25 的加强只需平移相等、近满次律和每只真负尾。这里 \(hL=4L/n\le4\)，GRP43 只亏常数。对任意 \(d<L/4\) 也可保留 GRP44 中实际的空隙费用。

## 8　任意接近一的系数，仍只验一只矩形

这里先把**同一只**端对检验的低事件放进数条连续时间带，再把各带所用的矩形沿 \(x\) 错开。相邻时间带共用整片。只对这一段的首尾片付 GRP6 的平方根费用。中间各片留下的单片双总相关恰可抵消这笔费用。检验的时间带和横向位置都不随机。

这里的 \(m\) 单指矩形组数，与 GRP2 的物理层标号无关。取任一固定二幂 \(m\ge2\)，令
\[
                 b=4m,\qquad N_*=mb=4m^2,\qquad L\ge N_*(d+1).
\]
则对每个 \(0<\eta<1,\ s>0\)，充分大 \(L\)、\(0<hL\le c_{\eta,m}\)，有
\[
 \boxed{\displaystyle
 i_P(l:r'\mid f)\ge
 (1-1/m)\,[\log Y_s(L)+\log(1/(hL))]-C_{\eta,m,r,s}
                  \quad\text{除原概率 }\eta+o_*(1).
 }                                                               \tag{GRP46}
\]
若 \(h=4/n\)，同一结论右端还可换成
\[
 (1-1/m)\,[H_\downarrow(\eta^{N_*}/8)+\log(n/L)]
                             -C_{\eta,m,r}(1+L^2/n).              \tag{GRP47}
\]
GRP28–30 直接使用这些新门槛。固定 \(d\) 时可先选任意大的固定 \(m\)，再选 \(h,L\)。常数和短时范围均依赖 \(m\)。没有令 \(m\) 在既定 \(hL\) 下任意增长。GRP35 的宽度条件更宽，GRP24 可用比这里大得多的热份额。

### 8.1　把单带低事件延成连续低路径

在横圆上等距放 \(N_*\) 个长 \(d\) 的区间，中心取每等分段中点。若一只 \(i<\tau\) 的概率大于 \(\eta\)，沿二幂等分逐次对首个低事件、前两个同时低的事件、前四个同时低的事件作 GRP17，有
\[
 P\{\text{全部 }N_*\text{ 只在同一时带低于 }\tau\}
                         \ge\eta^{N_*}=:\epsilon.
 \tag{GRP48}
\]
这里可把每只的左右对调，各取自身位置的真分母。对整条真实短带施 \(t\mapsto h-t\) 的时间反射，各端点的私墙只在本端内重排并取逆，底的两排对换。真端点条件信息密度在这些双射下不变，故 GRP48 的事件兼有时间反射对称。使用相容格的原层反射，奇数步 \(j\) 的时间反射也只是交换两端。

写 \(v(u)\) 为 [TSL4](../physical-slit240/README.md) 的真实单位方向，置
\[
 R_t(x,y)=\frac{S_{4-t}(x,y)}{K\sqrt{\pi(x)\pi(y)}},\qquad
 R_0(x,y)=\langle v(x),v(y)\rangle .
\]
对 \(0\le t\le bh<1\)，核差 \(S_{4-t}-S_4\) 正半定，且对角差由 \(t=bh\) 的差上控。因此
\[
 \begin{split}
 |R_t(x,y)-R_0(x,y)|
 &\le\sqrt{(R_{bh}(x,x)-1)(R_{bh}(y,y)-1)},\\
 E_\pi(R_{bh}(x,x)-1)&=Z_{4-bh}/K-1\le CbhL+o_*(1)
                                  \qquad (bhL\le1).
 \end{split}                                                     \tag{GRP49}
\]
沿用 GRP20，失率预定为 \(\epsilon/8\)，写其下端为 \(B\)。用 GRP47 时，先取
\(B=H_\downarrow(\epsilon/8)+\log(n/L)-C_{\epsilon}(1+L^2/n)\)，由 THN35 在整圈好集内取低分位，额外坏质量 \(Ce^{-cL}+o_*(1)\)。将 GRP48 事件与下列三个对称条件相交，
\[
 \log F_h(x,y)\ge B,\qquad
 R_{bh}(x,x),R_{bh}(y,y)\le1+1/8,\qquad
 \|v(x)-v(y)\|\le 1/(2b).
 \tag{GRP50}
\]
由 GRP49、TSL5 和 Markov，只需 \(hL\le c_{\eta,m}\) 足够小，交事件 \(\mathcal E\) 的概率 \(\alpha\ge\epsilon/2\)。全程每个小量的容差均在 \(*\) 前给足。

记 \(\Gamma\) 为真实整段高 \(h\) 路径按 \(\mathcal E\) 筛选再归一的律，左片边缘为 \(\lambda\)，右片同律。用 \(\Gamma\) 的给首片条件核串接 \(b\) 次，从 \(\lambda\) 出发，保留所有段内场，称所得概率为 \(\mathsf R\)。整片 \(U_0,\ldots,U_b\) 是平稳可逆链。\(\mathsf R\) 只用来找低路径，证明中须把它同真实长 \(bh\) 段的律 \(P_{[0,bh]}\) 比较。

设 \(z=d\lambda/d\pi\)。在 \(\mathsf R\) 下每一段都满足 GRP50，由三角不等式，首尾方向距离至多 \(1/2\)。故 \(R_{bh}(U_0,U_b)\ge 1-1/8-1/8=3/4\)，而 \(R_h(U_j,U_{j+1})\le9/8\)。在该路径的正密度部分，
\[
 \frac{d\mathsf R}{dP_{[0,bh]}}
   =\frac{\prod_{j=0}^{b-1} R_h(U_j,U_{j+1})}
          {\alpha^b R_{bh}(U_0,U_b)\prod_{j=1}^{b-1} z(U_j)} .
 \tag{GRP51}
\]
这是把 \(b\) 份真实短段路径密度相乘、除以 \(b-1\) 份共用片边缘，再除以单份真实长段路径密度的结果。所有 \(S_h\) 内场和片端半权均消掉。式子只在各段都通过 \(\mathcal E\) 时使用。删去任一中间 \(z(U_j)<1/(100b)\) 的路径，损失小于 \(1/100\)，由 \(\lambda\{z<t\}\le t\)。余部受
\[
                  C_* P_{[0,bh]},\qquad
 C_* =\tfrac43(9/(4\epsilon))^b(100b)^{b-1}
 \tag{GRP52}
\]
支配。只用总变差接近代替这一步，不能对未受控的单片熵作下文的抵消。

### 8.2　选择首尾费用不过高的路径

把等距的 \(mb\) 个位置按沿 \(x\) 的次序每 \(b\) 个合成一组，每组第一只左端至最后一只右端为一段实弧。相邻组之间的空隙记 \(G_j\) 的位置。给每张整片在全部实弧内的资料 \(F_i\)，各空隙的私口为 \(G_{1i},\ldots,G_{mi}\)。各时刻使用同一分割。对单片 \(x\)，按 \(\pi\) 作 [RECT1](../physical-rectangle240/README.md) 的条件双总相关展开，取各项正部相加
\[
 D_*(x)=\sum_{j=1}^{m-1}
   [i_\pi(G_j:G_{>j}\mid F,G_{<j})]_+(x)\ge0 .
 \tag{GRP53}
\]
此处 \(F,G_j\) 仅表示一张片上的对应坐标。允许 \(D_*\) 随格无界。

在 \(\mathsf R\) 下看首半条链，从中点 \(U_{2m}\) 向 \(U_0\) 读。令 \(N\) 为严格在该半条内部的 \(2m-1\) 处中，\(D_*(U_i)\ge D_*(U_0)\) 的个数。任一处与端点联合可交换，故 \(EN\ge(2m-1)/2\)，
\[
  \mathsf R\{N\ge m/2\}\ge
       \frac{(2m-1)/2-(m/2-1)}{2m-1-(m/2-1)}\ge1/3 .
 \tag{GRP54}
\]
末半条用 \(U_b\) 作端点。给中点后两半条件独立同律，故两事件同时成立至少有 \(1/9\)。在交上逐点有
\[
 \sum_{i=0}^b D_*(U_i)
       \ge (m/2)\,[D_*(U_0)+D_*(U_b)] .                           \tag{GRP55}
\]
这一步在 GRP52 的删量之前做，删量后仍保留至少 \(1/9-1/100\)。

对 \(m\) 种整列删口，在 \(b+1\) 张片上取 GRP21 的共同次律 \(P^\circ\)，投影到任一删口布局时受 \((2r)^{b+1}\) 倍相应的独立片边缘积支配。可先在大空隙内选宽至多 \(L/8\) 的完整内口。使用 [EA9–12](../physical-arms204/README.md) 和 LP13 的同一削量，预定正间距的有限片不要求等分全圆。每种删法的损失至多 \(Ce^{-cL}+o_*(1)\)。将该次律按整片表的密度提升回真实路径。对 GRP52、55 后的次律乘上 \(dP^\circ/dP\)，损失至多 \(C_*[mCe^{-cL}+o_*(1)]\)。充分大 \(L\) 后保留质量至少 \(1/20\)，归一为 \(\sigma\)，则
\[
 \sigma\le C'P^\circ\le C'P,\qquad
 C'=20C_*,\quad a=D(\sigma\Vert P)\le\log C'.
 \tag{GRP56}
\]
所列支配均在需要的真实路径上。以下只用筛选支持上的 GRP48、50、55 和 GRP56，不再假定筛后平稳或可逆。

### 8.3　连续带只收首尾两片的费用

在第 \(i\) 带 \([ih,(i+1)h]\) 只取每组的第 \(i+1\) 只矩形，\(0\le i<b\)。其端点与自己的两底组成 \(D_{e,i}\)，全部 \(mb\) 只的 \(x\) 投影彼此隔至少一。每个 \(F_i\) 仍给该排整段实弧内的资料。令 \(G_j\) 合并该空隙的 \(b+1\) 排，\(E_j\) 合并本空隙左右相邻的每条带各一道私墙，\(A_j=(G_j,E_j)\)。各带在给底的实弧中可错开，因为跨带活动键只在同一空隙内接合。参见 [RSV16](../physical-resolvent241/README.md)。给所有 \(F=(F_i)_i\) 后，
\[
 W=\prod_j B_j(F,G_j,E_j)\prod_{e,i}K_{f_{e,i}}(l_{e,i},r'_{e,i}).
 \tag{GRP57}
\]
积掉私墙得 \(\prod_{i=0}^{b-1}S_h(U_i,U_{i+1})\)，再积掉中间整片得 \(S_{bh}(U_0,U_b)\)。在 GRP6 仅用 \(U_0,U_b\) 两片的边缘。因此 \(0\le C=\mathcal A_W(\sigma)\le a+\log(Z_{4-bh}/K)=O_{\eta,m}(1)\)，同 GRP43。若筛选看过其它内部墙，先投影到 GRP57 所见坐标。

以下 \(\mathcal D\) 对 \(m\) 组用 \(\sum H_{-j}-(m-1)H_{\rm all}\)，\(\mathcal T\) 用普通总相关。记 \(D_i=\mathcal D_\sigma((G_{ji})_{j=1}^m\mid F_i)\)。GRP37 的 \(R_j\) 逐个保留全部 \(FE\)、\(FG_jE_j\) 和 \(FG_{-j}E_{-j}\) 边缘。GRP38 第二行的恒等式对 \(m\) 组不变。每个被改变的整片熵只在首尾支付，\(I(G_j:G_{-j}\mid F_i)\le D_i\) 由 RECT1 把该项放在首位即得，故
\[
  \mathcal D_\sigma(A\mid F)-\mathcal D_\sigma(E\mid F)
   \le m C+\tfrac m2(D_0+D_b).
 \tag{GRP58}
\]
由 GRP56 在每一片的支配和 GRP12 前改变分母的恒等式，
\[
 |D_i-E_\sigma D_*(U_i)|\le (m-1)(2\log C'+C').
 \tag{GRP59}
\]
确实，每个条件互信息换分母的四项 KL 各在 \([0,\log C']\)，正负各两项。在 \(\pi\) 下每一项原信息密度负部的积分至多一，乘支配常数即给剩余费用。于是 GRP55、59 给 \(\sum_i D_i\ge(m/2)(D_0+D_b)-O_{\eta,m}(1)\)。不需对单片双总相关给跨格上界。

令 \(U_{[0,b]}\) 为整片列，\(U_{[0,b],-j}\) 为各片均删空隙 \(j\) 的表，\(\mathcal T_{\rm time}\) 按时间排计。按各排拆熵有
\[
 \begin{split}
 \mathcal D_\sigma(G\mid F)
  ={}&\sum_i D_i+(m-1)\mathcal T_{\rm time}(U_{[0,b]})
         -\sum_j\mathcal T_{\rm time}(U_{[0,b],-j})
         +\mathcal T_{\rm time}((F_i)_i),\\
 \mathcal T_{\rm time}(U_{[0,b],-j})
  \le{}&(b+1)\log(2r)+\log C',\\
 \mathcal T_{\rm time}(U_{[0,b]})
  \ge{}& b B +\log(3/4)-(b+1)\log C' .
 \end{split}                                                     \tag{GRP60}
\]
第二行用 GRP56 的删口比较底。第三行用原整片列相对于 \(\pi^{\otimes(b+1)}\) 的对数密度
\(\sum_i\log F_h(U_i,U_{i+1})+\log R_{bh}(U_0,U_b)\)，两项分别用 GRP50、51，再扣各片边缘 KL 上端。

由删资料单调性 \(\mathcal D(A\mid F)\ge\mathcal D(G\mid F)\)，GRP58–60 给
\[
          \mathcal D_\sigma(E\mid F)
                      \ge(m-1)bB-O_{\eta,m,r}(1).
 \tag{GRP61}
\]
对 \(mb\) 只相隔的矩形用 EC4，
\(w=\mathcal T_\sigma((D_{e,i})_{e,i})\le a+mb\log\mathcal Z(1)=O_{\eta,m}(1)\)。
GRP41 第二式同样成立，系数二换成 \(m-1\)。每条边在去掉一组时恰有两次只剩一端，其余 \(m-2\) 次都保留两端。故
\[
 \mathcal D_\sigma(E\mid F)
  \le\sum_{e,i} I_\sigma(l_{e,i}:r'_{e,i}\mid f_{e,i})+(m-1)w
  \le mb(\tau+\log C')+(m-1)w .                                  \tag{GRP62}
\]
末式用 GRP48、56 更换分母。比较 GRP61–62 即得 \(\tau\ge(1-1/m)B-O_{\eta,m,r}(1)\)，留固定余量得到 GRP46–47。尽管证明用了连续短段，低事件始终是预定一只矩形只给自己的底时的端墙分数。

**使用尺度。** 例如取任一固定 \(d>0\)，先选 \(m\) 使 \(1/m\) 足够小，再给定 \(hL\) 的容差。固定 \(L\) 先传 \(*\)，再沿长圆读下界。此时 \(Y_s\ge K\) 及 \(\log K\ge\gamma L\) 强制单矩形原端对的信息密度以任意预定的高概率超过 \((1-1/m)\gamma L-O_{\eta,m,r,s}(1)\)。若 \(d\) 与 \(L\) 同阶，只可使用装得下的固定 \(m\) 或 GRP1、35。§6 的表仅保留两处指定空隙，不能直接扩成 GRP56–57 要求的任意多位置。

### 8.4　沿长圆的指数

令 \(S_L=\log[Y_s(L)/(hL)]\)。给定任意 \(d=o(L)\)、\(hL\to0\) 的相容正尺度序列，对任何 \(0<\delta<1\) 有
\[
 \boxed{\displaystyle
 \limsup_{L\to\infty}\ \limsup_* P\{i_P(l:r'\mid f)<(1-\delta)S_L\}=0 .
 }                                                               \tag{GRP63}
\]
确实先固定任意 \(\eta>0\)，取 \(m\) 为 \(1/m<\delta/2\) 的固定二幂。沿序列最终满足 GRP46 的装入条件和短时上端，且 \(S_L\to\infty\) 吸收固定常数。对每个 \(L\) 仍先给足所有物理分母再传 \(*\)，余量最后才送零。GRP30 给固定重叠候选的公共标签数、平均普通秩都至少为 \(\exp((1-o(1))S_L)\)，按任一固定 \(\delta\) 留余量理解。用 \(E e^{-i}\le1\) 控制负部，也有 \(\liminf_{L\to\infty}\liminf_* E i/S_L\ge1\)。

## 9　右端可多报一条有限消息时

给单矩形真律 \(p\)，假定已知
\[
                p\{i<\log B\}\le \eta_0 .                         \tag{GRP64}
\]
以下先是有限格原场陈述，\(B\) 可取 GRP1、35、46、47、63 给出的门槛的指数。选整数 \(N\ge2\)、\(0<\lambda<1\)。存在两个确定函数
\[
  (J,W')=\Phi(f,r')\in[N]\times[M],\qquad
  \widehat J=\Psi(f,l,W')\in[N]
\]
使 \((J,W')\) 给 \(f\) 后**恰为均匀积律**，且
\[
               p\{J\ne\widehat J\}\le
                          \eta_0+\lambda+\mathrm e N/B .           \tag{GRP65}
\]
\(W'\) 是右端送给左端的消息。它与待恢复标签 \(J\) 给底后独立，也不读 \(l\)。它可依真实 \(r'\)，不能当作事前共享的随机种子或已有的底。允许其大小随格变化。

### 9.1　有限大小及构造

令 \(q_0\) 为右私墙键数。取 \(\Delta=(1+12\beta q_0)^{-1}\)。每个 \(SU(2)\) 键用单位四元数表示，把 \([-1,1]^4\) 各轴分成 \(\lceil4/\Delta\rceil\) 个等段，每格直径至多 \(\Delta\)，此距离也等于两矩阵之差的算子范数。于是整墙至多有
\[
         A=\lceil4/\Delta\rceil^{4q_0}\ \text{个格子},\qquad
         M=\max\{1,\lceil A/(\lambda N)\rceil\} .                  \tag{GRP66}
\]
同一个格子内改变 \(r'\)，逐次换键，单键碰六张面，每张面对数权改变量至多 \(\beta\Delta\)。面内若有重复键则按出现次数计。积分后 \(p(f,l,r')\) 与 \(p(f,r')\) 的对数各变至多 \(6\beta q_0\Delta\)。因此 \(i\) 改变至多一。这个估计对同一裸格的真实补带也成立。

给 \(f\) 后把各格子按固定顺序串列，各自内部沿固定可测单射排序，把 \(p(r'\mid f)\) 分成 \(NM\) 个等质量小格，编号为 \(I\)。有限格真条件律相对积 Haar 有密度，无原子。可直接用排序后的条件分布函数分格，随 \(f\) 可测。跨格子边界的小格总质量至多 \(A/(NM)\le\lambda\)。置
\[
     a_i(f,l)=NM\,p(I=i\mid f,l),\qquad \sum_i a_i=NM .
\]
\(a_i\) 即在该小格按 \(p(r'\mid f,I=i)\) 平均 \(e^i\)（这里指数中的 \(i\) 是信息密度）。故真 \(a_I\) 低于 \(B/\mathrm e\) 的概率至多 \(\eta_0+\lambda\)。

将 \(NM\) 个编号用均匀随机置换排成 \(M\) 行 \(N\) 列。给 \(I\) 报其行 \(W'\)，保留列 \(J\)。左端在该行选 \(a_i\) 最大者，平手按固定顺序。给 \(f,l,I\)，同行的其他 \(N-1\) 个编号从余下 \(NM-1\) 个中无放回抽取。超过或达到 \(B/\mathrm e\) 的总个数至多 \(\mathrm e NM/B\)。故误报的附加概率至多
\[
              \frac{N-1}{NM-1}\frac{\mathrm e NM}{B}
                   \le \frac{\mathrm e N}{B}.
\]
平均后选一个固定置换，对全体底共用，得到 GRP65。没有给原场添一份镜像样本或额外噪声。

### 9.2　有消息和无消息分别保住的谱量

给 \(f,W'\) 后，记 \(p_j(l)=p(J=j\mid f,W',l)\)，记该处错误率为 \(e_{f,W'}\)。条件期望从 \(J\) 到 \(l\) 的 \(N\) 个奇异值为 \(s_j\)，含常数。均匀底的标准正交基给出
\[
       \sum_{j=1}^N(1-s_j^2)
         = N E\left[1-\sum_j p_j(l)^2\mid f,W'\right]
         \le 2N e_{f,W'}.                                       \tag{GRP67}
\]
后式保留所报列的平方并用 \(1-x^2\le2(1-x)\)。因此除概率 \((\eta_0+\lambda+\mathrm e N/B)/u\) 的 \((f,W')\)，至少 \(N(1-2u/\theta)\) 个奇异值的平方不小于 \(1-\theta\)。把输入换成给 \(f,W'\) 后的 \(r'\) 只会逐项提高。沿 GRP63，取 \(N=\lfloor e^{(1-\delta)S_L}\rfloor\)、\(B=e^{(1-\delta/2)S_L}\)、\(\lambda=e^{-\delta S_L/2}\)，错误率趋零。任意固定 \(u,\theta>0\) 均按原限先后使用。

现在**只给 \(f\)**。记 \(T_f\) 为真右端到左端的条件期望，\(\rho_f=\sigma_2(T_f)\)，\(a_f=p\{J=\widehat J\mid f\}\)。有
\[
 \boxed{\quad
 \frac{(Na_f-1)^2}{N-1}
   \ \le\ \sum_{j=2}^{1+M(N-1)} \sigma_j(T_f)^2
   \ \le\ M(N-1)\rho_f^2 .
 \quad}                                                         \tag{GRP68}
\]
左边给出原端对中可由显式有限截断保住的平方和。确实，右端函数
\[
 h_{wj}=\sqrt{NM}\,[1_{\{W'=w,J=j\}}-1_{\{W'=w\}}/N]
\]
是 \(M\) 份行内去均值投影作用于标准正交基的像。因此 \(\sum_{w,j} h_{wj}\otimes h_{wj}\) 是去掉各行均值的正交投影，秩 \(M(N-1)\)，与常数正交。左端取 \(t_{wj}=1_{\{\Psi(f,l,w)=j\}}-1/N\)，其平方范数和为 \(M(1-1/N)\)。用
\[
 \sum_{w,j}\langle T_f h_{wj},t_{wj}\rangle=\sqrt{NM}\,(a_f-1/N)
\]
以及 Cauchy 和奇异值变分即得。各固定格有严格正连续核，算子紧。这里 \(M\) 的上端依赖裸格，GRP68 只给总量，没有给 \(\rho_f\) 无损的下端。

**消息代价确实会大。** 在 GRP33 取 \(N=p,\ W'=Y,\ J=s\)，给 \(Y\) 后左端报 \(-t-X^\top J_0Y-u+\bar u\)。此时 \(M=p^2\)，\(a_f=q+(1-q)/p\)，\(\rho_f=q/p\)，恰使 GRP68 的两个不等式都取等。对同一表任何满足给底后标签及消息均匀独立的方案，若 \(a_f\to1\)，必有 \(M\ge(1-o(1))p^2\)。这解释了为何报一条消息后可取近一方向，却不能把它无条件删去。

## 10　复算与边界

从项目根目录运行

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -IB math_tools/handoffs/2026-12-15/physical-grip242/check.py --lean
~~~

使用 Python 3、NumPy 和本机已有的 Lean 4.32.0、Mathlib 编译缓存。脚本只读项目中 VerifiedCore 的工具链标识和包缓存，可用环境变量 VERIFIED_CORE 指定已有目录。去掉 --lean 只作数值、整式和有理数部分。随机种子 242017。合并运行通过下列检验。

* 两臂在 90 个四维布局上逐面核 373248 次，含 2592 张同时碰两道私墙的面。另在 16 个有限圈上核镜像、筛后分母、两份交叉和奇异值界。
* GRP31–34 核 903983 个整数 Gram 表项、4758 份开口表、1326 个内部切口及 180219 行真外权求和。51 份单臂谱同时核 GRP68 两个等号。
* 三臂遍历 5242880 个表项，验证 60 次局部重配。连续段在 36 个布局上按横向平移核 5536608 个面轨道。12 张路径表逐条枚举 1651596 条路径，另核 8 张多带熵表共 2203648 项。
* 单端消息另核 90 次等质量分格和无放回概率、72 张表、3096 份带消息条件谱。合并运行的浮点最大等式残差小于 \(8\times10^{-12}\)，最大单侧超差小于 \(1.1\times10^{-14}\)。浮点部分只作复核。
* Lean 以警告作错，逐名核对 87 条有限和及实数引理，依赖仅限 propext、Classical.choice、Quot.sound。测度分解、Wilson 几何、无穷维算子、标记削量与原物理极限仍见正文。没有四维生产样本，未证明或排除物理合取。
