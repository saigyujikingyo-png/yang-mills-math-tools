# 第 244 轮　给全墙后只用一张局部盖，两道辅助口夹住目标

2026-12-28，主稿 HNG。[全轮入口与复算](math_tools/handoffs/2026-12-15/physical-hinge244/INPUT.md) · [条件链的中间截面](math_tools/handoffs/2026-12-15/physical-escape244/README.md) · [删盖检验](math_tools/handoffs/2026-12-15/physical-prune244/README.md)

**最短读法。** 在一行中按先后开三个内口 \(L,A,R\)。给完这一行其它键，并把左右端的两堵整圈墙都给出。在时距 \(0<a\le1\) 向前或向后选定**一张**横盖 \(H\)，只跨这段底行，未绕满长方向。用 \(A\) 预测 \((L,R,H)\)。在下述合取的每个非零标记上，真条件信息密度越过任意固定门槛。这次把 [RCT16a](math_tools/handoffs/2026-12-15/physical-rowcut243/README.md) 的弧长损失全部消去，代价是对手在中行的**两侧**各有一口。不能理解成已解决只留一只辅助口时的原问题。

还可以给得更多。放入两道空隙以外的任意额外条件，哪怕看到整圈以后才计算它们也行，只要计算不读取两隙内部和目标侧的私部，不把目标或盖的资料偷偷编进条件。精确条件见 §2。§3 给只用一只辅助口的双向和单向版本。

## 1　一只原框

同 [RCT §1](math_tools/handoffs/2026-12-15/physical-rowcut243/README.md) 和 [STR §1、6](math_tools/handoffs/2026-12-15/physical-strain242/README.md) 的四维基本表示 \(SU(2)\) 各向同性 Wilson 真圆。每正边概率 Haar，反向取逆，正向面一次，权 \(\exp[-\beta(1-\operatorname{ReTr}U_p/2)]\)。保留真实时间键、点规、所有通量、动量、整数重数及 Gauss 全迹，不改变四体积扣除与指定相。沿同一原裸史 \(u_j=2^j u_0\)。本文反查以下三项合取。

1. 普通全尾 S1，标准空间 \((4,8,32)\) 单位热长的热秩 \(X_j=1/\sum p_i^2\) 有界，\(X_j\sum p_i(X_jp_i-1)^2=O(1)\)。
2. [DAP10](math_tools/handoffs/2026-12-15/physical-arms204/README.md) 的 \(u_j^4P(\infty,u_j,u_j,u_j)\) 正峰。
3. 同一提取每个指定横轴首分量内 [BU28](math_tools/handoffs/2026-12-15/physical-bulk201/README.md) 的单片开窗信号消失。

工作几何 \((t,x,y,z)=(4,T,8,32)\)，每单位 \(k\) 格，\(T\ge4\) 固定整数。先定全部有限物理菜单和余量，充分晚原外盒上各自充分细格，继而升层为 \(*\)。最后消 [EA4–6](math_tools/handoffs/2026-12-15/physical-arms204/README.md) 的横轴标记截断误差，合记 \({\rm v}\)。\(J\) 在 \(x\) 截面读出，代表 \(x\) 首分量，不代表指定支撑相。写 \(p_\nu(T)=\lim_{\rm v}P_T(J=\nu)\)，\(p(T)=\sum_{\nu\ne0}p_\nu(T)\)，\(1-p(T)\le C e^{-cT}\)。所有额外长度极限后取。实宽按相容内格逼近，空隙总能预留严格正余量。本文用 \(i(U:V\mid W)\) 表示真实密度的点值对数比，\(I\) 为其期望。

取 \(0<d<T\) 固定，局部底 \(F\) 在 \(t=0,\ 0\le x\le d\)，含所有 \(x\) 键和两端在内的 \(y,z\) 键，绕满 \(y,z\)。目标 \(A\) 是任意内口，离两端均有正距。给定 \(F\setminus A\)。向一个预先指定的方向取高 \(a\) 的单面框，\(0<a\le1\)。令 \(Y\) 是两堵侧墙在臂内的原时间键及开区间内 \(y,z\) 键，\(H\) 是另一横底，先含角线。沿用 [WC4、10–14](math_tools/handoffs/2026-12-15/physical-windowcut214/README.md)，有
\[
  M=i(A:Y,H\mid F\setminus A),\qquad
  \limsup_{\rm v}P_T\{J\ne0,\ M\le b\}=0\qquad(b<\infty).
                                                               \tag{HNG1}
\]
为避免误用 \(T=4,d<2\) 的原版本，说明延拓。

1. 先在普通辅助长圆 \(P_s\) 中放入这只横宽 \(d\) 的框。令 \(s>d+2\) 为任意充分大整数。将底左右各加一点，作更宽的矩形，高二，横底在 \(0,2\)。两侧余量均固定为正。由 STR47，给两横底后两私墙的信息 \(I_0\) 在长圆非零标记上越过每个固定门槛。
2. 按 WC9 先在扩大的两底漏掉同位置的 \(A_0,A_2\)。缺口两隙的常数记 \(J_x\)。按 \(0,2\) 次序放回两口。每个正项各用 WC5 的**单臂**版，小底恰为本段 \(F\) 或其镜像，方向朝大框内部。正臂外的原底余部和整对径片归在同一个外变量内，两臂共用。第二次放回 \(A_2\) 时，WC5 的 \(D_2\) 还含已放回的 \(A_0\)。由 [EH7a,b](math_tools/handoffs/2026-12-15/physical-holes212/README.md) 和 WC10，
\[
 E_{P_s}\exp\{(I_0-2M_0-2M_2-\log J_x)/17\}\le1 .             \tag{HNG2}
\]
这里 \(M_0,M_2\) 用本圆的同向和反向两个局部框。在全口时漏掉 \(A\) 中的横向和纵向键，直接用普通迹商。在口只留严格内部 \(y,z\) 键时，露出的直键要另用 [PA30](math_tools/handoffs/2026-12-15/physical-path213/README.md)，常数乘 \(C_n\)。同一裸史 \(\beta=O(\log k)\) 下 \(C_n=1+o(1)\)。\(J_x\) 可依 \(s\) 增长。
3. 再给 \(t=1,3\) 两张真实整片，两个检验各在一半内，条件独立且互为反射。因此 \(P_s(M_0\le b)^2\le P_s(M_0\le b,M_2\le b)\)。由 HNG2，
\[
 P_s(M_0\le b)^2\le P_s(I_0\le4b+\log J_x+17v)+e^{-v}.
                                                               \tag{HNG3}
\]
对固定 \(s\)，先传原限再令 \(v\) 增大，得 \(\limsup_* P_s(M_0\le b)\le\sqrt{1-p(s)}\)。这里不在 \(J\) 的条件律下取反射平方。
4. 读数的 \(x\) 宽度为 \(d<T\)。[LCT2–3](math_tools/handoffs/2026-12-15/physical-contiguity242/README.md) 的同一筛选在四个边缘上用 RCT10，得
\[
 \limsup_{\rm v}P_T(J\ne0,M\le b)
 \le\eta+2(1+C_\eta)e^{-v}+C_\eta\sqrt{1-p(s)}.                 \tag{HNG4}
\]
\(C_\eta\) 不依大 \(s\)。先定 \(\eta,v,s\)，在 \(P_s\) 上用 \(b+4v\) 的固定门槛，再升 \(s\)，最后升 \(v\) 降 \(\eta\)。这就给 HNG1。逆向读数由同一证明，有限菜单可取并。

## 2　用两处辅助口预付完整墙

取 \(F=(A,B,D)\)，\(B=(L,R)\)。\(L,A,R\) 按横坐标从小到大，互离且离墙有正的内余量。各口可含全部内部键，也可按 HNG1 的直键版只留内部横向键。\(D\) 含两端交线和未归口的键。写 \(Z\) 为两端完整时间墙，先删去与 \(D\) 重复的交线。令 \(U\) 包含 \(Z\)，取 \(H^\circ=H\setminus Z\)，\(U\) 无重复。先看 \(U=Z\)，有
\[
 \boxed{\begin{split}
 D^{\rm one}&=i(A:B,H^\circ\mid D,U),\\
 \limsup_{\rm v}P_T\{J=\nu,\ D^{\rm one}\le b\}&=0
           \qquad(\nu\ne0,\ b<\infty).
 \end{split}}                                                   \tag{HNG5}
\]
\(Y\) 以及 \(H\) 的两条角线都在给定墙中。左右辅助口可以极短，只要先固定正宽。两个辅助口都可只留横向键，故预给**底行全部 \(x\) 键**也有效。

证明先写
\[
 J_{\rm far}=i(A:U\mid D),\qquad
 D^{\rm one}+J_{\rm far}
  =i(A:B\mid D)+M+i(A:U\setminus(Y,H)\mid D,B,Y,H).
                                                                 \tag{HNG6}
\]
这是同一原场上 \(i(A:B,U,H^\circ\mid D)\) 的两个顺序。两个新增的真信息密度都只需负尾。特别不能在把 \(B\) 从条件移走以前估算 \(J_{\rm far}\)。

在 \(L,R\) 中各取一道正宽空带，把 \(A\) 和 \(U\) 隔开。\(D\) 分属两侧。按 [EC4–5](math_tools/handoffs/2026-12-15/physical-gap208/README.md) 有
\[
 E\exp[(J_{\rm far}-\log J_{LR})/2]\le1,\qquad
 J_{LR}=Z^x_{g_L} Z^x_{g_R}/Z^x_T .                               \tag{HNG7}
\]
\(g_L,g_R\) 为实际内宽，迹均首根归一。若给了空带内的底直键，每个该开段用一次 PA30 的单行版本，乘各自 \(C_{n_L},C_{n_R}\)。两段先分别单独给定端墙再积分，支配常数相乘。这样只改常数，不要求两段在原律下独立。由 Hölder（两项真负尾各占一份，HNG7 占两份），
\[
 E\exp[(M-D^{\rm one}-\log J_{LR})/4]\le1.                     \tag{HNG8}
\]
HNG1 随即给 HNG5。特别 \(I(A:B,H^\circ\mid D,U)\) 在 \(p(T)>0\) 时无有界子列。条件律另算密度比的版本也成立，沿用 STR47 后按标记质量的双侧紧换底。

**可给出哪些墙外资料。** 可把 \(U\) 增至包含 \(Z\) 的下列组。空带的外侧，即含两端墙的圆弧中，允许给任意原变量，甚至全体时空键，或加独立私币把它们编码。若与横盖有重复，整组 \(B,U,H^\circ\) 的符号均按先删重复处理，可直接用 \(H\setminus U\)。这时 HNG6 的最后一项照旧只用扩充后的真实条件密度。选择必须是给定资料的函数。不能从内侧未给的全场选出哪一段最方便的外场。若实际选择依赖先给的 \(D\)，先给全外组，再用条件 Jensen。确实 HNG7 左侧为联合律对条件边缘积的密度比的三半次矩乘 \(J_{LR}^{-1/2}\)，给 \(D\) 的共同后处理只使三半次矩下降。受保护区内的额外报告则需另算其费用。

## 3　只用一只辅助口时低分究竟意味着什么

### 3.1　同一行上的三项差

以下给原本的两堵完整环墙 \(Z\)。放宽到其它墙外资料时还需逐次查空隙。固定一批两两相离的内口 \(G_i\) 按横坐标排列。每次不读的外侧口都要**还给条件**。记
\[
 \begin{split}
 Q_I&=(Z,F\setminus\{G_s:s\in I\}),\\
 d_{ij}&=i(G_i:G_j\mid Q_{\{i,j\}}),\qquad
 c_j=i(G_j:H^\circ\mid Q_{\{j\}}),\\
 D_{j\to r}&=i(G_j:G_r,H^\circ\mid Q_{\{j,r\}})
               =d_{jr}+c_j ,\\
 E_{\ell j r}&=i(G_j:G_\ell,G_r,H^\circ\mid Q_{\{\ell,j,r\}}).
 \end{split}                                                     \tag{HNG9}
\]
\(F\setminus\{G_s:s\in I\}\) 表删去并集。所有 \(d_{ij}\) 都是**不读盖**时的真分数，\(c_j\) 不依赖另一口选址，须先给那一口。对 \(\ell<j<r\)，令 \(b_{\ell j r}=i(G_\ell:G_r\mid Q_{\{\ell,j,r\}})\)。由 \(G_j\) 内空隙与框外回程，
\[
 E e^{(b_{\ell j r}-\log J_j)/2}\le1.
\]
其中 \(J_j\) 用这两道空隙，适用时按 RCT17 付直键费。直接展开同一份联合密度，
\[
 \begin{split}
 d_{\ell j}-d_{\ell r}
   &=i(G_\ell:G_j\mid Q_{\{\ell,j,r\}})-b_{\ell j r},\\
 d_{jr}-d_{\ell r}
   &=i(G_r:G_j\mid Q_{\{\ell,j,r\}})-b_{\ell j r},\\
 E_{\ell j r}&=d_{\ell j}+d_{jr}-d_{\ell r}+c_j+b_{\ell j r}.
 \end{split}                                                      \tag{HNG10}
\]
前两式只需把 \(G_j\) 和远端口在同一条链上交换。因而任一真信息密度小于 \(-v\) 的概率至多 \(e^{-v}\) 时，第三式中远距项的**负号**必须保留。按 HNG5，给任何固定有限菜单，在任一非零标记内同时有
\[
 \boxed{\begin{split}
 d_{\ell j}+d_{jr}-d_{\ell r}+c_j&\longrightarrow +\infty,\\
 \max\{D_{j\to\ell},D_{j\to r}\}&\longrightarrow+\infty
 \end{split}}                                                    \tag{HNG11}
\]
均为依概率。第二式用 \(D_{j\to\ell}+D_{j\to r}-E_{\ell j r}
 =c_j+d_{\ell r}-b_{\ell j r}\)。故单侧低分的两种相反朝向不能在同一目标同时出现。若左右布局关于中轴对称并可整格反射，标记并以这张墙为读出处，则两侧的非零低事件各至多 \(p(T)/2+o_{\rm v}(1)\)。确实以 \(x\) 为法向的站点反射点点固定这堵墙上的全部切向键，标记与盖的方向均保持。逐 \(\nu\) 亦然，标记可按 EA6 移到这张墙。没有把 \(D_{j\to r}\) 和 \(D_{r\to j}\) 混同。

### 3.2　原目标内部的所有两口

更具体，任意固定两口 \(A,B\)，先设 \(B\) 在 \(A\) 右侧。记
\[
 D_{A\to B}= i(A:B,H^\circ\mid Z,F\setminus(A\cup B)).
\]
在 \(A\) 中任取两处小口 \(I,J_0\)，左 \(I\) 右 \(J_0\)。\(I\) 也允许在 \(A\) 左边的原余行。三口按 HNG9–10 计算，\(d_{I,J_0}\) 已给 \(B\) 和 \(A\) 内剩下的全部键。把 \(A\setminus J_0\) 先揭，
\[
 \begin{split}
 D_{A\to B}&=D_{J_0\to B}+e,\qquad
 e=i(A\setminus J_0:B,H^\circ\mid Z,F\setminus(A\cup B)),\\
 d_{I,J_0}
 &=E_{I,J_0,B}-D_{A\to B}+e+d_{I,B}-b_{I,J_0,B}.
 \end{split}                                                     \tag{HNG12}
\]
\(e\) 和 \(d_{I,B}\) 用真负尾，最后一项用 \(J_0\) 的漏口。于是对任意**固定** \(b,d_0\)，
\[
 \boxed{\displaystyle
 \limsup_{\rm v}P_T\{J\ne0,\ D_{A\to B}\le b,\
                    \min_{I,J_0}d_{I,J_0}\le d_0\}=0 .}            \tag{HNG13}
\]
允许任意有限菜单，并且左右可反向。此式给出两种可检验的量。若一只单向单辅助口的分数在某非零标记上上尾紧，那么目标内任意多小口，给盖以外整行及整墙，其余未参与小口均归还以后，每一对的真分数都在这个标记上发散。只要求一处 \(d_{I,J_0}\) 有正质量的低事件，则在这同一份低事件上，朝向 \(B\) 的单盖分数必过任意固定门槛。对 \(m\) 个小口还可套 RCT18、20–22，去掉 \(C\) 一项后用 \(m\) 因子 Hölder，改为纯中行共享号预算。此处没有把高分理解为每个小口都能从同一潜变量确定读出。

低分迫使**盖不贡献**的检验尤其简单。取同一中行中的另一处 \(J_1\) 与 \(J_0\) 相离且同在 \(A\)。在 \(D_{A\to B}\le b\) 上，
\(c_{J_0}\le b-e-d_{J_0,B}\)，故有一致的上尾控制
\[
 P_T(D_{A\to B}\le b,\ c_{J_0}> b+2v)\le2 e^{-v}.                 \tag{HNG14}
\]
这并不要求 \(c_{J_0}\) 趋零。由 HNG13，给定盖外整行的另一只口 \(J_1\) 仍能带来很高的条件分数。只有控制同一事件上的这类横向传递，才可能用这条路线排除单向低分。

## 4　若只用一个辅助口，改读一整面

这个比较使用另一种取舍。只留 \(A,B\)，余行为 \(R\)。改回 [RCT2](math_tools/handoffs/2026-12-15/physical-rowcut243/README.md) 的角线约定，角线归墙。令 \(W_i\) 为环墙在时刻 \(i\) 上下各宽 \(a\) 的部分，\(0<a<1\)。给 \(Q_i=(R_i,W_i)\)。令 \(H_i^\pm\) 为 \(i\pm a\) 处**全部 \(x\) 周长**的整张时间截面，先扣已给部分。定义
\[
        D_i^\pm=i(A_i:B_i,H_i^\pm\mid Q_i).                        \tag{HNG15}
\]
在短圆 \(T\) 本身上，取任意 \(n\ge2\) 满足 \(2na<4\)，任意固定 \(b\) 和预定的正负方向，记 \(P=P_T,\ {\cal V}=\{J\ne0\}\)。以下两条上界都有效，
\[
 \begin{split}
 \limsup_{\rm v} P({\cal V}, D_0^\pm\le b)
    &\le\min\left\{\frac{\sqrt{p(T)}}{2\sqrt n}+\frac{p(T)}n,\
                     \sqrt{1-p(T)}\right\},\\
 \lim_{a\downarrow0}\limsup_{\rm v} P({\cal V},D_0^\pm\le b)&=0 .
 \end{split}                                                       \tag{HNG16}
\]
第二个根号对每个固定 \(0<a<1\) 均成立。这组门槛不随格变，并且物理 \(a\downarrow0\) 在原两层之后。不拿整张 \(H_i^\pm\) 直接作 LCT 换圆。

### 4.1　两处相反朝向

令 \(i<j\)，两向距离都大于 \(2a\)。用 \(t=i,j\) 为底，\(U\) 取 \([i-a,j+a]\) 的两头墙。由 STR47 和 RCT4–5，
\[
  D_U=i(A_i,A_j:B_i,B_j\mid U,R_i,R_j)\to+\infty
                    \quad\text{在 }{\cal V}\text{ 上依概率}.         \tag{HNG17}
\]
在回程 \((j+a,i+4-a)\) 的中点取完整时间片 \(K\)。置
\[
 T_i=(U\setminus W_i,R_j),\qquad
 T_j=(U\setminus W_j,R_i,A_i).
\]
给 \(Q_i,B_i,H_i^+,K\) 后，\(A_i\) 与 \(T_i,B_j\) 条件独立。因为 \(A_i\) 所在的是从 \(K\) 经 \(i\) 到 \(i+a\) 的整条臂，\(U\) 落在臂内的部分全已给出。另一端同理，用 \(Q_j,B_j,H_j^-,K\)。两个端片在同一场内，不能把 \(K\) 当成一份新样本。按 RCT6 分解，有
\[
 \begin{split}
 D_i^++D_j^-+e_i+e_j-D_U
   &=\sum_{r=i,j}\{i(A_r:T_r\mid Q_r)
          + i(A_r:H_r^{s_r},K\mid Q_r,T_r,B_i,B_j)\},\\
 e_r&=i(A_r:K\mid Q_r,B_r,H_r^{s_r}),\qquad
            s_i=+,\quad s_j=- .
 \end{split}                                                        \tag{HNG18}
\]
共同端线已从 \(H_r^{s_r}\) 删去。每个 \(e_r\) 的两组分别在一条闭短带和 \(K\)，有两道正时间隙，符合 EC5。故固定 \(b\) 下
\[
 \limsup_{\rm v}P({\cal V},D_i^+\le b,D_j^-\le b)
 =\limsup_{\rm v}P({\cal V},D_i^-\le b,D_j^+\le b)=0.               \tag{HNG19}
\]
另一方向沿互补弧再证一遍。取 \(j=i+2\)，不用标记作条件，按时间反射对两个相向的低事件取平方，即给 HNG16 中的 \(\sqrt{1-p(T)}\)。

### 4.2　多点的符号抵消

在 \(n\) 个等距时刻读 HNG15。取整到偶步，使每一对时刻的中间反射面仍为格片，保留 \(2na<4\) 的余量。写
\[
 E_i^\pm=1_{\{D_i^\pm\le b\}},\quad
 f_i=E_i^+-E_i^-,\quad S=\sum_i f_i,\quad
 B=\sum_{i\ne j}E_i^+ E_j^- .
\]
反射把 \(f_i\) 变成 \(-f_j\)，两个函数各在一半。给两中间片后两半独立同律，故 \(E f_i f_j\le0\)。因而
\[
 E S^2\le\sum_i E f_i^2\le n,\qquad E[1_{\cal V} B]\to0 .
 \tag{HNG20}
\]
在 \(B=0\) 上，两个方向的低点不可能落在两个不同位置，所以
\[
  \sum_i(E_i^++E_i^-)\le |S|+2+2n1_{\{B>0\}}.                     \tag{HNG21}
\]
乘 \(1_{\cal V}\) 用 Cauchy。标记并由 \(x\) 首分量的不交正列全和定义，在固定个时间平移和时间反射下保持至 \(o_{\rm v}(1)\)。见 RCT16 的乘子论证，反射同为与 \(x\) 传递对易的保正等距，允许交换非零标记。于是左边期望为 \(2nP({\cal V}, D_0^+\le b)+o_{\rm v}(1)\)，右边上极限至多 \(\sqrt{n p(T)}+2p(T)\)，得到 HNG16。未在符号平方里插入 \(J\) 的条件。

有一个小改进。令 \(s=\limsup_{\rm v}P({\cal V},D_0^+\le b)\)，沿达到上限的子列，
\(E f_i^2\le 2s+1-p(T)+o_{\rm v}(1)\)。代回 HNG20–21，得
\[
 (2ns-2p)_+^2\le np(2s+1-p),\qquad
 s\le\frac{5p+\sqrt{9p^2+4np(1-p)}}{4n},\qquad p=p(T).
 \tag{HNG22}
\]
可将此上端与 HNG16 取小。对完整墙的局部盖版，HNG5 需要第二个辅助口，对这里的短墙整片版则不需要。

## 5　检验范围

1. 任一 HNG5 固定布局的真条件互信息有有界子列，且 \(p(T)>0\)，就可排除本合取。也可只查与非零标记交集有正质量的分位数。只用单辅助口时可用 HNG11–13 两项共同反查，或用 HNG16、22 的量化余量。均没有给出真实四维的相反估计。
2. [PRN1–23](math_tools/handoffs/2026-12-15/physical-prune244/README.md) 把“顶底各缺一处”与“至少有一整面”分开。包括两轴正时热迹有界的变群模型、\(SU(2)\) 原键上解析多边作用，以及不满足全部固定正时迹上界的各向异性基本表示。这些对照不反驳原单面同耦合的物理合取。
3. [ESC24–25](math_tools/handoffs/2026-12-15/physical-escape244/README.md) 和 [WHH12–27](math_tools/handoffs/2026-12-15/physical-wallheat244/README.md) 检验的是 STR47 的分隔墙。前者用真条件下的噪声重抽多次幂，后者只看给初墙后实际密度的熵损失。WHH3 证明 ESC31 的右端由回程中纯规范森林已经强制发散，**不能用它作为本提取所需的有界迹证书**。这并不否定 ESC24 及 WHH 的其它检验。
4. 紧致 \(U(1)\) 与三色 Maxwell 不由链式、条件反射及有限热迹自动排除。自由场另有 [BFR](math_tools/handoffs/2026-12-15/physical-bandfree237/README.md) 的固定物理开窗可读信号。方盒 \(x=Y\) 的首纵模 \(YE=2\pi\)，固定 \(Y\) 而 \(x\to\infty\) 给零，两序不互换。Banks–Zaks 与热边界 \(\mathcal N=4\) 的共形行为不由正峰排除，此处没有对其证明反向费用。物理临界紧周 \(Z_c=1/T_c\) 固定时 \(Z_c/u_j\to0\)，不在共同放大各边的检验中。没有从有限格热浴谱推物理哈密顿量正隙，没有把横标记当成指定相。
