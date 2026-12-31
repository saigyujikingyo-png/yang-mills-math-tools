# 两向加密和闭弧端点的一次检验

在同一张正方形上，给定一条正长闭弧，可以先取稠密窗投影再交有限能量域，也可以逐点施加单位置型域条件。本文证明**若有一弧上的两域可比，则每条弧上两域相同。否则每条弧上两域都不可比**。一份满圈差迹就能区分这两种情形，见 XMA11–12。另有一条不依赖这个判别结果的推论。只要整圈投影小于短窗标签，至少一只理想必须部分通过、部分失败，见 XMA17。

## 1　两套域和检验范围

沿 [LAC §1](../physical-latticearc272/README.md) 的同一四维各向同性基本 \(SU(2)\) Wilson 原史、指定相、普通 Gauss 全迹、全尾 S1 有界支、正峰 DAP10 和横首 BU28。保留正键概率 Haar、每张正面一次、时间键真积分。单位 \(2^j u_0\)，取 \((t,x,y,z)=(4,4,8,32)\)，前两轴用相同的实际格步数，换轴时按同向坐标识别，不换函数和参数。固定横零能参考 \(i\) 和它的单行律 \(q_i\)。每批先定有限布局、菜单、正隙及相容整步，各晚外盒先取充分细格，再升物理层取共同保尾星限。下文增密、缩宽和撤隙均在这些星限之后。弧可跨原点，满长四为整圈，长度零只在注明的极限中出现。

写 \(B_s=e^{-sH}\)，\(Q=\operatorname{Dom}\sqrt H\)，\(\|v\|_Q^2=\|v\|^2+\|\sqrt H v\|^2\)，\(K=\operatorname{Tr}B_4\)。沿 [LNR6–8](../physical-lantern271/README.md) 及 [LNC1–8](../physical-lantern271/Capacity.md) 记 \(P=P_4^0\)，\(J=L_{\rm circ}\)。\(E_a(x)\) 查以 \(x\) 为中心、全宽 \(a\) 的真开段内所有严格内置的单行乘子，共同取值为参考律。令
\[
\begin{split}
 V_a(x)&=Q\cap\operatorname{ran}E_a(x),\qquad
 V(x)=\mathcal V(x)=\overline{\bigcup_{a>0} V_a(x)}^{\,Q},\\
 D_U&=Q\cap\operatorname{ran}L_U,\qquad
 W_B=\bigcap_{x\in B}V(x),\qquad
 M_B=\operatorname{proj}\overline{W_B}^{\,2}.
\end{split} \tag{XMA1}
\]
这里 \(D_U\) 是型域，带方括号的 \(D_a[S]\)、\(D_a[B]\) 专指 [LPT12](../physical-lantern271/Point.md)、LNC1 的原开核。对型闭域 \(Y\) 写 \(S_Y(s)\) 为原型限制到 \(Y\) 的热步，二范闭包外置零，零时取二范闭包投影。核的非负和大小均按非负输入、输出比较。

所有换轴迹同时取下列两种检验中的一种，两侧取同种。记 \(\operatorname{Tr}_F C=\operatorname{Tr}(FC)\)，用 \(G\) 指结论所查范围。
\[
 (F,G)=(I,I)\quad\text{或}\quad
 (R,A),\qquad A=\sum_{j:\, R\xi_j\ne0}\Pi_j . \tag{XMA2}
\]
\(\xi_j\) 是第 \(j\) 只不交热理想的非负单位首列。按 [LZG3–9](../physical-lozenge265/README.md)，\(R\le A\)，但 \(R\) 可合并理想。两轴只传 \(I\) 或 [SH4](../physical-canopy268/Column.md) 的原首部实现。\(A,\Pi_j\) 均不作原插入。各域及其限制热步由 \(R,\Pi_j\) 分别约化，因原热步和各窗、单行投影分别与它们对易，型范数下的正交投影也保持交域及型闭包。对约化投影 \(Z\) 写 \(ZY=Y\cap Z\mathcal H_4\)。

## 2　共同正宽和有限交

任给非空有限集 \(S\)，有
\[
\begin{split}
 \mathcal V(S)&=\overline{\bigcup_{a>0}\bigcap_{x\in S} V_a(x)}^{\,Q}
               =\bigcap_{x\in S}V(x),\\
 \overline{\bigcup_{a>0}(D_U\cap V_a(y))}^{\,Q}&=D_U\cap V(y).
\end{split} \tag{XMA3}
\]
只需证右向左。原热步保正给 \(\|w_+\|_Q\le\|w\|_Q\)，见 [MQR7](../physical-marquetry270/README.md)。每个 \(V(x)\) 对取实部、正负部分封闭。确实，对正宽逼近列取正部，型范数有界，二范收敛，弱型聚点还在型闭域内。故先取非负 \(v\) 属右侧。对每个 \(x\) 分别从其正宽域取逼近、取正部，再对固定有限批取小。所得列二范趋 \(v\)，由 \(u\wedge w=u-(u-w)_+\) 及前述不等式型范数有界。它属于各自正宽域，因为 \(E_a\) 是支集投影。每次取最小宽作共同宽。左边型闭线性空间弱闭，故含 \(v\)。第二行再与 \(v\) 本身取小就能始终留在 \(D_U\) 内。实、虚及正、负部分合并即得结论。这一步无需取小对两变量在型范数下连续。

设 \(X_r\) 为切向平移。它与 \(\sqrt H\) 对易，在 \(Q\) 上强连续，且 \(V(x+r)=X_rV(x)\)。所以 \(v\in V(x)\) 的位置集是闭集，只取 \(B\) 内任一稠密网的交就得到 \(W_B\)。若 \(S_n\) 递增且并稠密，则 \(\mathcal V(S_n)\) 单减到 \(W_B\)。宽度、弧长等使型域单调改变时，下文均用如下收敛。在 \(Q\) 内预解向量是原预解向量到对应型域的正交投影，取 \((1+H)^{-1}\) 即可。单减取交，单增取并的型闭包，得到预解式强收敛，进而正时热步强收敛。正时二范及迹可用最小最大值逐根收敛和原热尾，见 [MQR6 后](../physical-marquetry270/README.md) 及 [JMS9 后](../physical-alcove269/Seam.md)。其中二范收敛也可由弱二范收敛及二范平方等于双时热迹得到。正宽有限交的热步由支集投影乘积的 [LNR7](../physical-lantern271/README.md) 给出，按核序受原热步支配。各上述单调极限仍受此支配。特别 \(0\le S_{W_B}(s)\le B_s\)，送 \(s\downarrow0\) 得 \(0\le M_B v\le v\) 对 \(v\ge0\) 成立，故 \(M_B\) 是支集投影。

## 3　两个热时要互换

取横弧 \(B\) 长 \(b\)，时间弧 \(U\) 长 \(h\)，\(0<b,h\le4\)。有
\[
 \boxed{\operatorname{Tr}_F S_{D_U}(b) B_{4-b}
       =\operatorname{Tr}_F S_{W_B}(h) B_{4-h}.} \tag{XMA4}
\]
先在 \(B\) 取有限网 \(S\)，每个位置放一份 \(L_U\)。按 [LNC5](../physical-lantern271/Capacity.md) 的两位置证明，在所有位置保留正横隙，先按 [LPT17 前](../physical-lantern271/Point.md) 错开不同位置的时间网，过各簇极限后撤错位，再在共同正横宽上加密时间网，最后缩横宽。普通时间读到 \(S_{\mathcal V(S)}(h)\) 配 \(B_{4-h}\)，由 XMA3 使用同一正宽即可。横读到 \(\prod_{x\in S}(L_U B_{d_x})\)，\(d_x\) 为按圆周顺序的后继间距。有限阶段的首部实现放在两轴共同空处。

取 \(S\) 为含端点的二进网，满圈不重复首尾。横读按 LNR7 取限制热步，普通时间读按单减域极限取 \(W_B\)。当 \(b=4\) 时，横读可断成两个长二的网乘积，各自按核序单减且受 \(B_2\) 支配，二范收敛即可过迹。\(h=4\) 时普通时间第一重加密也这样断开，后继升域、降域均用限制热迹收敛。两轴分母同为 \(K\)。XMA4 左侧用 \(U\) 做域、\(b\) 走热时，右侧用 \(B\) 做域、\(h\) 走热时。

固定 \(U\)，取 \(B=I_b(x)\) 为同心闭弧。对 \(0<b<a<4\)，有 \(V_a(x)\subseteq W_{I_b(x)}\subseteq V(x)\)，因为 \(I_b(x)\) 的每一点周围都能再取严格内置于全宽 \(a\) 开段的小开段。送 \(b\downarrow0\) 得
\[
 \overline{\bigcup_b W_{I_b(x)}}^{\,Q}=V(x),\qquad
 \boxed{\overline{D_U}^{\,2}=\operatorname{ran}L_U.} \tag{XMA5}
\]
第二式取 XMA4 的 \(F=I\)。右端趋 \(\operatorname{Tr}S_{V(x)}(h)B_{4-h}=\operatorname{Tr}L_U B_4\)，用 LNC5。左端趋 \(D_U\) 的二范闭包投影配 \(B_4\) 的迹，该投影不大于 \(L_U\)，热迹忠实即得相等。

## 4　在窗外加一条读线，再移到端点

先让 \(y\) 位于 \(U\) 外，从 \(y\) 到窗首、从窗尾到 \(y\) 的正向距离分别为 \(p,r>0\)，\(p+h+r=4\)。取 \(0<a<2\min(p,r)\)。原来在横网 \(S\) 各点放的 \(L_U\) 仍保留，再在 \(S+\epsilon\) 各点放一簇 \(E_a(y)\)。\(0<\epsilon<\min d_x/3\)。第一组用来实现 \(L_U\) 的横窄宽取小于 \(\epsilon/3\)，第二组的簇在横向挤向各自锚点。沿 \(t\) 看，两组实际键分属 \(U\) 稍扩的带和 \(I_a(y)\)，可给两带间各留正宽。沿 \(x\) 看，各锚点附近的原读数两两留正隙。增密和撤宽前先处理每批原格菜单，放首部时仍有共同空处。

固定 \(S,\epsilon,a,p,r\)，第一组照 XMA4 取极限，第二组用 LPT9、12。横读交替出现 \(L_U\) 与 \(E_a(y)\)。沿 \(t\) 读第二带的开核恰为 \(D_a[S+\epsilon]\)，因为第二组是换轴后用同一 \(q_i\) 作的 \(E_a(y)\) 簇。正隙截热尾允许两带同时使用。令 \(\epsilon\downarrow0\)，横读的夹步强趋恒等，保留每个原网隙的正长回程。沿 \(t\) 读 \(D_a[S+\epsilon]\) 只作切向平移，由强连续性撤掉。于是
\[
\begin{split}
 &\operatorname{Tr}_F\prod_{x\in S}\big(L_U E_a(y) B_{d_x}\big)\\
 &\qquad=\operatorname{Tr}_F D_a[S] B_{p-a/2}
                S_{\mathcal V(S)}(h) B_{r-a/2}.
\end{split} \tag{XMA6}
\]
左侧两支集投影对易。其乘积来自先分开、后撤正隙的热空间极限，未对同一原片的弱压缩相乘。

再让 \(S\) 沿前述二进网加密。左侧取 \(D_U\cap V_a(y)\) 上的限制热步，右侧 \(D_a[S]\) 依 LNC1 二范趋 \(D_a[B]\)，另一域单减到 \(W_B\)。仍有 \(p-a/2,r-a/2>0\)。此后才令 \(a\downarrow0\)，左侧用 XMA3 的第二行，右侧用 LNC7 后的 \(D_a[B]\to L_B\) 强收敛，得到
\[
 \operatorname{Tr}_F S_{D_U\cap V(y)}(b)B_{4-b}
  =\operatorname{Tr}_F L_B B_p S_{W_B}(h) B_r . \tag{XMA7}
\]
允许 \(b=4\)，横向满圈时如 XMA4 分半圈后再过迹。这里增加的 \(E_a(y)\) 已与 \(L_U\) 合成一只支集投影。

最后固定 \(y\)，从目标弧内部单调增窗至 \(U\)，使 \(y\) 成为起点。若 \(h=4\)，从两端都缩进正余量再恢复满圈。按包含和 LNC5 的单窗迹连续性，各窗投影强降至 \(L_U\)，故 XMA7 左边的交域单减到 \(D_U\cap V(y)\)。右边 \(S_{W_B}\) 的热时趋正数 \(h\)，用其迹范连续性和两余段的强连续性，即使两余段同时消失也可过迹。若改以 \(y\) 为终点，取伴随再循环，实迹相同。因此任意端点 \(y\) 均有
\[
 \boxed{\operatorname{Tr}_F S_{D_U\cap V(y)}(b)B_{4-b}
      =\operatorname{Tr}_F L_B S_{W_B}(h) B_{4-h}.} \tag{XMA8}
\]
满圆的接缝 \(y\) 任取。整个次序为先固定两道正时间隙，撤有限横网的错位，加密横网，缩 \(a\)，最后撤时间隙。

## 5　只要有一次包含

相减 XMA4 和 XMA8 得
\[
 \operatorname{Tr}_F [S_{D_U}(b)-S_{D_U\cap V(y)}(b)]B_{4-b}
 =\operatorname{Tr}_F (I-L_B) S_{W_B}(h) B_{4-h}. \tag{XMA9}
\]
两边均非负。左侧差核按 XMA6 的网乘积删去 \(E_a(y)\) 再过极限即可。右边 \(I-L_B\) 是支集投影。

**正回程及满长。** 设 \(N\) 是上式任一回程前的核。它是非负二范核，保理想且与 \(R\) 对易。对 \(g>0\)，\(\operatorname{Tr}_F NB_g=0\) 等价于 \(GN=0\)。确实 \(B_g\) 在各理想内几乎处处严格正。取 \(F=R\) 时，在活动理想 \(j\) 内，\(\Pi_j R\Pi_j\) 保正且送 \(\xi_j\) 到 \(w_j\xi_j\)，\(w_j>0\)。因而它不杀任一非零非负向量。两边各夹 \(B_{g/2}\)，所得 \(RB_g\) 的对角压缩在该理想内也几乎处处严格正，见 [JMS3 后](../physical-alcove269/Seam.md)。分理想作二范核配对，各项非负。对支集投影 \(N\) 另有 \(NF=0\) 等价于 \(NG=0\)，由 \(\Pi_j NR\xi_j=w_j N\xi_j\) 即得。

* 左边 \(b<4\) 时，零迹即两热步在 \(G\) 上相同。任一正时的限制热步决定其支集及闭型域，先取核空间的正交补，再取谱对数。若 \(b=4\)，在 \(F\) 像内对两个嵌套型域用 [JMS §4](../physical-alcove269/Seam.md) 的最小最大等号。相同热迹给相同型域，故该像内所有正时热步相等。改取任一 \(0<b'<4\) 的这两热步之差配 \(FB_{4-b'}\)，迹仍为零，再用上段传到 \(G\)。这避免了把首部像当成活动空间。
* 右边 \(h<4\) 时，零迹即 \((I-L_B)S_{W_B}(h)G=0\)，热步的像在 \(GM_B\) 的像中稠密。若 \(h=4\)，右侧等于 \(\|(I-L_B)S_{W_B}(2)F\|_{\rm HS}^2\)。为零给 \((I-L_B)M_B F=0\)。两支集投影对易，故可传到 \(G\)。

由此对独立任取的 \(B,U\) 和 \(U\) 的任意端点 \(y\) 得
\[
 GD_U\subseteq GV(y)
 \quad\Longleftrightarrow\quad GM_B\le GL_B
 \quad\Longleftrightarrow\quad GW_B\subseteq GD_B . \tag{XMA10}
\]
最后一步只用 \(W_B\subseteq Q\) 及二范闭包。若有一条弧 \(U\) 满足 \(GD_U\subseteq GW_U\)，取它的端点就得到全部右式。若有一条弧 \(B\) 满足右式，就得到全部端点包含。对于 \(x\in U\) 的内部点，选正长子弧 \(U'\subseteq U\) 以 \(x\) 为端点，则 \(D_U\subseteq D_{U'}\)，故 \(GD_U\subseteq GV(x)\)。于是每个 XMA2 范围各自有二分
\[
 \boxed{\begin{array}{ll}
 GD_B=GW_B & \text{对所有正长闭弧 } B,\\
 \text{或}\quad GD_B\nsubseteq GW_B,\quad GW_B\nsubseteq GD_B
     & \text{对所有正长闭弧 } B .
 \end{array}} \tag{XMA11}
\]
取 \(B=U=\mathbb S=\mathbb R/4\mathbb Z\)，有一份判据
\[
 \boxed{\begin{aligned}
 \operatorname{Tr}_F (I-J)S_{W_{\mathbb S}}(4)
   &=\operatorname{Tr}_F[S_{D_{\mathbb S}}(4)
               - S_{D_{\mathbb S}\cap V(0)}(4)]\\
   &=0\quad\Longleftrightarrow\quad\text{XMA11 第一行成立}.
 \end{aligned}} \tag{XMA12}
\]
XMA4 本身只给出交换弧与热时的两份迹。判据所用的同一条弧上的包含来自额外的端点读数。

## 6　活动部分的支集和可检斜率

取同心闭弧，令
\[
 C=\overline{\bigcup_{h>0}D_{I_h(0)}}^{\,Q},\qquad
 \overline C^{\,2}=P\mathcal H_4,\qquad AV(0)\subseteq AC .
 \tag{XMA13}
\]
二范闭包用 XMA5 及 LNC3。若 \(RP\ne0\)，[LAC11](../physical-latticearc272/README.md) 给 \(AE_a(0)\le AL_{I_a(0)}\)，故有上述型域包含，且 \(A(S_C(b)-S_{V(0)}(b))\) 为非负核。后者可先对同宽的支集投影作 LNR7 的网乘积再取升域极限。若 \(RP=0\)，则 \(AP=0\)，所有这些域在活动部分为空。这里不沿两轴传 \(A\)。

在 XMA8 取 \(U=[0,h]\)，端点固定为零，令 \(h\downarrow0\)。在 \(R\) 内 \(D_{[0,h]}\cap V(0)\) 上升并的型闭包恰为 \(RV(0)\)。确实给定任一正宽 \(a\)，若 \(2h<a\)，则 \(RV_a(0)\) 由 LAC11 和弧包含已在交域内。右侧 \(S_{W_B}(h)\) 强趋 \(M_B\)，故由 LNC5
\[
 \operatorname{Tr}_R L_B M_B B_4
   =\operatorname{Tr}_R S_{V(0)}(b)B_{4-b}
   =\operatorname{Tr}_R L_B B_4,\qquad
 \boxed{AL_B\le AM_B .} \tag{XMA14}
\]
差投影 \(L_B(I-M_B)\) 与 \(R\) 对易，取迹后先在 \(R\) 上判零，再用 LZG4。这里给的是二范支集包含，尚无 \(AD_B\subseteq AW_B\)。

另在 XMA4 把 \(U=I_h(0)\) 同心缩到零，左侧为 XMA13 的升域，得到
\[
 m(b):=\frac{\operatorname{Tr}_R(M_B-L_B)B_4}{K}
   =\frac{\operatorname{Tr}_R [S_C(b)-S_{V(0)}(b)]B_{4-b}}{K}.
 \tag{XMA15}
\]
在 XMA11 的活动范围，第一行等价于 \(AC=AV(0)\)。一向由 XMA14–15、XMA10，另一向由 XMA13 和 \(D_{I_h(0)}\) 在该范围满足位置零的条件。若 XMA11 第二行成立，XMA10、14 给 \(m(b)>0\) 对所有 \(0<b\le4\) 成立。再以 \(S_C(4-b)\) 代替 XMA15 的原回程得下界
\[
 m(b)\ \ge\
 \frac{\operatorname{Tr}_R\big(S_C(4)-S_{V(0)}(b)S_C(4-b)\big)}{K},
 \qquad
 \boxed{\displaystyle \lim_{b\downarrow0} m(b)/b=+\infty .}
 \tag{XMA16}
\]
替换回程时两差核在活动部分均非负，\(R\) 保正。右侧是 [LNC11](../physical-lantern271/Capacity.md) 的嵌套型域差额。两域在 \(R\) 上的二范闭包均为 \(RP\mathcal H_4\)，且因 XMA15 为正，在 \(R\) 上也必严格嵌套。故可用该差商结论。特别地，只需在一列 \(b\downarrow0\) 上核实 \(m(b)=O(b)\) 就可得活动部分每条正长弧的域相等。

## 7　无分裂就没有整只损失

在 XMA2 各自的范围内，称 \(J\) 在某只理想上既非零也非恒等为该理想分裂。对任一固定 \(0<s<4\) 及任一固定 \(0<h\le4\) 的窗 \(U\)，有
\[
\boxed{\begin{aligned}
 G(P-J)=0
 &\ \Longleftrightarrow\quad \text{所查范围内无分裂理想}\\
 &\ \Longleftrightarrow\quad
 q_h^F(s):=\operatorname{Tr}_F (I-L_U)B_s L_U B_{4-s}=0 .
\end{aligned}} \tag{XMA17}
\]
这一结论独立于 XMA11 的分支。取 \(x-y=s\bmod4\)，由 LNC5 的单位置和双位置两式相减得
\[
 q_h^F(s)=\operatorname{Tr}_F
        [S_{V(y)}(h)-S_{\mathcal V(x,y)}(h)] B_{4-h}.
 \tag{XMA18}
\]
左侧为零当且仅当 \(L_U\) 在所查每只理想上取零或恒等。确实 \((I-L_U)B_s L_U\) 在任一两侧皆非空的理想上是非零非负核，再配严格正回程。右侧差核由有限网删去一列得到，且型域嵌套。依 XMA9 后的正回程和满长论证，任一 \(h\) 上为零即两域在 \(F\) 像内相同，故对同一 \(s\) 的全部 \(h\) 都为零。特别取 \(h=4\) 即为无分裂，反向从 \(h=4\) 同样成立。

现在每个窗长的 \(L_U\) 在所查每只理想上取常值，平移保持该理想，所以同长各平移窗在它上面同值。取 \(h=4/n\)，用 LNC8 沿全圈相乘得 \(GL_U=GJ\)。再令 \(n\to\infty\)，LNC3 给 \(GP=GJ\)。反向因 \(P\) 选整只理想立即成立。于是只要有一只理想通过 \(P\) 却整只未过 \(J\)，同一检验范围内必另有分裂理想。不能据此排除两者并存，也没有得出每只通过 \(P\) 的理想自身都通过 \(J\)。

**退化闭弧须区分两种约定。** 若以正窗缩长的 LNC3 极限定义 \(L_{\{x\}}=P\)，则
\[
 W_{\{x\}}=V(x)\subseteq D_{\{x\}}=Q\cap\operatorname{ran}P,\qquad
 GW_{\{x\}}=GD_{\{x\}}\ \Longleftrightarrow\ GP=GJ . \tag{XMA19}
\]
确实 LNC10 第一行在满时长给两个嵌套域的热迹差。沿用 XMA9 后的满长论证，等号在 \(F\) 内成立时可由短时差核的正回程检出 \(G\) 内相等，逆向直接成立。若始终只取单时刻，按 LPT21 令 \(L_{\{x\}}=\Lambda_i\)，则右侧域改为 \(Q\cap\operatorname{ran}\Lambda_i\)，仍包含 \(V(x)\)。等号须且只须 \(G\Lambda_i=GP=GJ\)，因为 \(V(x)\) 的二范闭包为 \(P\mathcal H_4\)，而 \(\Lambda_i\) 约化热步。故 XMA11 关于一次包含的判据限于正长闭弧。

## 8　有限复算

在本目录运行 `OPENBLAS_NUM_THREADS=1 python3 -IB axes_check.py`。见[复算程序](axes_check.py)。

* 对三、四边长的周期二值方格，每条等值边权二、异值边权一。以横网和两段纵带指定若干格点取零，逐轴用整数转移矩阵读同一批条件。核 237 组迹，其中 51 组另枚举全部配置。故意只在一轴撤掉第二网的位移，45 组出现差额。这核对 XMA4、6 的有限放置与换轴。
* 在有限循环图的热核上核 360 组两投影加密，包括回程为零。512 等分时迹与直接限制的最大绝对差约 \(5.29\cdot10^{-4}\)。
* 三只热理想各含一条四点环和一个两态坐标。首部按不等权合并前两只，只留两态坐标的常数列，第三只理想全杀。分别核 XMA9 两端的零性与对应包含，共 13824 组。其中 729 组左端仅在不活动理想有差。另核 288 组 XMA17 左右支集之间的正回程检验。

这些有限表分别检查布局、网乘积和判零步骤。它们没有给出 Wilson 提取的两向极限或斜率上端。本文未判定真实提取满足 XMA11 的哪一行，也未排除分裂。
