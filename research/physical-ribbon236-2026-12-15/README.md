# 第 236 轮　一次能在原行与外场之间读回多少处删补

2026-12-27。主稿 RIB。[入口与复算](math_tools/handoffs/2026-12-15/physical-ribbon236/INPUT.md) · [沿两肩的回返](math_tools/handoffs/2026-12-15/physical-shoulder236/README.md) · [短距两栏的生成代价](math_tools/handoffs/2026-12-15/physical-localgap236/README.md)

**实验。** 事前在原行上指定任意有限个相隔的框。只看原行，或者只看留下的外场，各种操作的输出律完全一样。把两部分放在一起，每个小框只给一个本地二元回答。若 [MTX §1](math_tools/handoffs/2026-12-15/physical-mouth234/README.md) 的物理合取成立，在同一份原场的可见标记上，一次就能读回**全部**开关。可以用所有框共用的同一种检验。消失的是任意固定表的错误，未给同时增长的框数。

有两处量词起作用。先留出固定正宽间隔，在最后一步联合补齐间隔里的行。若把这些行键逐根留在原值，两个不嵌套的候选就有一道真正的障碍。§4 给半数上界与严格正的等号极限。§3 把各口放在不同时间层，固定**全部**框外键。§5 给出更强的共同谱预算。记 \(A\) 为公共资料，\(a=P(H_\epsilon=1\mid A)\)，\(\nu_i\) 为第 \(i\) 带上两份真补场、一次宽交换与四色热浴的常数向量在 \((1-\alpha_i/k^2,1)\) 内的谱质量。任意固定 \(\alpha_i>0\)，有
\[
 E\!\left[a-\prod_{i=1}^m(1-\sqrt{1-\nu_i})\right]_+
       =o_{\rm v}(1).
\]
从而在同一标记下，**所有带的谱损失平方根之和**的条件均值最多为 \(\log(1/p_{\rm vis}(4))+o_{\rm v}(1)\)。固定 \(r\) 份循环有自己的 \(r\) 次根式。式中先对每条带使用给实得边界的真算子，再在共同的原场上平均。当前缺少这项损失在四维原场上的反向下端。

## 1　普通圆、两个边缘与删补律

### 1.1　保留的坐标

取四维基本表示 \(SU(2)\) 的普通 Wilson 圆，按 \((t,x,y,z)=(4,4,8,32)k\)。正键概率 Haar，反向取逆，正面各一次，权为 \(\exp[-\beta(1-\Re U_p)]\)，实部取半迹。保留全部时间键、点规、Gauss 全迹及扇区和动量重数。记真律为 \(P\)。\(B\) 是 \(t=0,2k\) 的两行，含 \(0\le x\le2k\) 上 \(y,z\) 正键及 \(0\le x<2k\) 上 \(x\) 正键。[WLV3](math_tools/handoffs/2026-12-15/physical-walls233/README.md) 的 \(H_\epsilon\) 取 \(x=0\) 真实完整墙上的所有非零标记之并。

传限只在 [MTX §1](math_tools/handoffs/2026-12-15/physical-mouth234/README.md) 的同一原裸史、原提取、指定支撑相与共同四体积扣除上做。\(k=u_j d_N,\ u_j=2^j u_0,\ \beta\to\infty,\ \beta=O(\log k)\)。先固定物理菜单、所有框和余量、相容取整及阈值，再取晚外盒，其中充分细格，再增物理层 \(j\)，最后才增辅助长管。\(o_{\rm v}(1)\) 指星上限后送标记截断 \(\epsilon\downarrow0\)。普通 S1 的标准空间 \((4,8,32)u_j\)，单位热长全谱概率 \(p_i\)，取 \(X_j=(\sum_i p_i^2)^{-1}=O(1),\ X_j\sum_i p_i(X_jp_i-1)^2=O(1)\)，另有 \(u_j^4P(\infty,u_j,u_j,u_j)\) 正峰及指定首分量中 [BU28](math_tools/handoffs/2026-12-15/physical-bulk201/README.md) 的固定窗消失。称此为物理合取。标记用 \(x\) 传递，极限质量 \(p_{\rm vis}(4)>0\)。下文有限格代数本身不需物理合取。

在 \(t=0\) 行内按 \(x\) 排 \(m\) 个框。每框 \(i\) 有缺段 \(G_i\)，含 \(a_i<x<b_i\) 的 \(y,z\) 键和 \(a_i\le x<b_i\) 的正 \(x\) 键，始终绕满 \(y,z\)。以 \(K_i(d)\) 表起点 \(a_i-d\le x\le b_i+d,\ |t|\le d\) 的所有正键。取 \(0<d_i<d'_i\)，令
\[
 K_i=K_i(d_i),\quad S_i=\{\text{与 }K_i\text{ 内键共面的区外键}\},
 \quad A_i=(B\cap K_i(d'_i))\setminus G_i,\quad C_i=(A_i,G_i).       \tag{RIB1}
\]
所有长度、两半径之差、各大框在 \(x\) 上的间隔及到 \(0,2k\) 的余量，除以 \(k\) 后均有固定正下端。半径充分小以适用 MTX。每端留两格以上取整余量。\(S_i\cap B\subset A_i\)，包括短框最右侧的下一张 \(y,z\) 面。缺段与外壳不重叠。

写 \(A=(A_i)_i,\ C=(C_i)_i\)。取外场 \(F\) 为所有框外**非** \(B\) 的键、各 \(A_i\) 以及两端 \(x=0,2k\) 的完整切向墙。前一项中按小框取补集。故 \(H_\epsilon,S_i\) 均可由 \(F\) 读出。还可在外场加入框间预先选定的若干行键，只要并入 \(A_i\) 的片段之间仍有固定正宽间隔。本文证明取上述基本版。两端墙中属于 \(B\) 的键也作为两只端点块并入 \(A,C\)，与中间块仍有空弧。所有集合并取原坐标去重。记
\[
   p_i^+(g)=p(G_i=g\mid A_i,S_i),\qquad p_i^0(g)=p(G_i=g\mid A_i).
\]
有限格密度均相对未给各键的积 Haar。给 \(F\) 后，\(K_i\) 中未给的变量逐框独立，这是因为各自的外壳已经给全。特别
\[
                p(G_1,\ldots,G_m\mid F)=\prod_i p_i^+(G_i).        \tag{RIB2}
\]
以下缺段密度 \(p_i^+,p_i^0\) 与热谱分开使用。

### 1.2　每个开关各作用一次

给预定 \(T\subseteq[m]\)，把 \(i\in T\) 理解为保留。按以下步骤得到 \(Q_T\)。

1. 取一份真场，保留 \(F,G_T\)。只按原条件 \(P(dG_{T^c}\mid A,G_T)\) 联合补入其余缺段，新抽样不再看 \(F\) 的其它部分。
2. 给 \(A,G_1,\ldots,G_m\)，按原条件补全 \(B\) 里其余的键。若需全场，按原条件补全未给变量。对 \(T=[m]\) 可直接用原样本，使全场也为真律。

于是
\[
   (Q_T)_F=P_F,\qquad (Q_T)_B=P_B,\qquad
   (Q_T)_{F,C}=P_C P(dF\mid A,G_T).                                \tag{RIB3}
\]
特别 \(Q_T\) 上每个保留框的 \((A_i,G_i,S_i)\) 联合律为原律，连同标记也如此。检验只用 \((F,C)\)。未读的行段可以和两行一起给观察者。它们单独不泄露开关，因为 \(B\) 的完整边缘不变。RIB3 允许最后补回的键与原外场出现不同的相关性。没有把 \(Q_T\) 当作原平衡更新。

## 2　同一张行上分开的任意有限批

### 2.1　只看单框的检验

每个框用同一个函数，无需知道 \(T\)。置
\[
 L_i=\log[p_i^+(G_i)/p_i^0(G_i)],\qquad
 \widehat T_v=\{i:L_i>v\}.
\]
记 \(c_i\) 为普通 \(x\) 圆中把 \(C_i\) 与 \(C\setminus C_i\) 分开所得的两空段常数，即
\[
   c_i=\log(Z_{g_{i1}}^x Z_{g_{i2}}^x/Z_{4k}^x).
\]
各下标在这里按步数，传递先除本格首值，两段长除以 \(k\) 有固定正下端。选段时沿边界略缩，保证两弧中没有已读键。由 [EV6](math_tools/handoffs/2026-12-15/physical-reflect209/README.md)、[CL9](math_tools/handoffs/2026-12-15/physical-closure220/README.md) 先放大两只未钉的核，再按各侧归一，得
\[
 P_{C_i,C_{-i}}\le e^{c_i}\nu_i\otimes\nu_{-i},\qquad
       I_P(G_i:C_{-i}\mid A_i)\le I_P(C_i:C_{-i})\le c_i=O(1).    \tag{RIB4}
\]
\(\nu\) 为概率。第二步可直接展开对该乘积的 KL。特别地，尽管 \(A_i\) 紧邻 \(G_i\)，只扣去它的费用。两段之间必须确实留有未给的键。

有限格上有
\[
 \begin{split}
 Q_T\{H_\epsilon=1,\,\widehat T_v\ne T\}
 &\le \sum_{i\in T}P(H_\epsilon=1,L_i\le v)
             + \sum_{i\notin T} e^{(c_i-v)/2}.                 \tag{RIB5}
 \end{split}
\]
给 \(i\notin T\)，在 \(Q_T\) 下，给 \(A,G_T,F\) 后 \(G_i\) 的律为 \(p(G_i\mid A,G_T)\)。令 \(D=(A_{-i},G_T)\)，\(b=p(G_i\mid A_i,D)/p_i^0(G_i)\)。给 \(F,D\) 后
\[
 E_{Q_T}\exp\{(L_i-\log b)/2\}
 \ \text{的条件版为}\quad
 \int\sqrt{p_i^+(g)\,p(g\mid A_i,D)}\,dg\le1 .
\]
更直接，把 \(L_i\) 的半指数按 \(G_i\) 积分，上界为
\((\int b(g)p(g\mid A_i,D)\,dg)^{1/2}\)，但该二次量可能很大。为得 RIB5，改用下面的乘积支配。

设 \(l(g,a,d)\) 为 \((G_i,A_i,D)\) 密度，\(q(g,a)\,r(d)\) 为 RIB4 的乘积底推前。定义
\(s(a,d)=e^{c_i}q_A(a)r(d)/l_{AD}(a,d)\)。则
\[
 \begin{split}
 p(g\mid a,d)&\le s(a,d)\,q(g\mid a),\\
 E_{Q_T}\exp(L_i/2)
 &\le E_{Q_T}\sqrt{s(A_i,D)}
    \left(\int p_i^+(g)\frac{q(g\mid A_i)}{p_i^0(g)}\,dg\right)^{1/2}
 \le e^{c_i/2}.                                                 \tag{RIB6}
 \end{split}
\]
逐 \(F,D\) 的第一步是 Cauchy，先把一份 \(p(g\mid a,d)\) 留作概率，再用支配。最右式再作一次 Cauchy，\(E s\le e^{c_i}\)，而括号内均值为一，因为 \((A_i,S_i)\) 是原律。于是 Markov 即得 RIB5。这里没有对 \(p_i^+/p_i^0\) 作不受控的逐场二次积分。

在大框 \(K_i(d'_i)\) 上 [MTX6](math_tools/handoffs/2026-12-15/physical-mouth234/README.md) 的原分母就是 \(p_i^0\)。大框给壳的分子再加上大框内的其它外键，最终给到小框外全场，是真条件细化。若两分子为 \(p',p^+\)，原律下 \(E[p'(G_i)/p^+(G_i)]=1\)。所以
\[
  P(H_\epsilon=1,L_i\le v)
  \le P(H_\epsilon=1,L_i^{\rm 大框}\le v+u)+e^{-u}
  =o_{\rm v}(1)+e^{-u}\quad(u>0\text{ 固定}).                     \tag{RIB7}
\]
先送标记限，再增 \(u,v\)，得到
\[
 \boxed{\displaystyle \lim_{v\to\infty}\limsup_{\rm v}
       \max_{T\subseteq[m]}Q_T(H_\epsilon=1,\widehat T_v\ne T)=0 .} \tag{RIB8}
\]
这里的最大号在有限菜单内，不需对所有取整一致收敛。对各个固定开关表，外场与行这两个边缘都各自与开关独立。若独立公平取 \(m\) 位，
\[
      \liminf_* I(T:F,B)\ge p_{\rm vis}(4)\,m\log 2 .            \tag{RIB9}
\]
链式先给 \(F\) 中的标记，给定标记 \(T\) 仍均匀。只在标记为一时用 Fano，最后送阈值。对标记外没有错误要求。

### 2.2　条件乘积支配的一种通用用法

若 \(P_{UV}\le e^c q_Uq_V\)，\(U=(U_0,U_1)\)，则
\[
 E_P\exp\big\{\tfrac12 i(U_1:V\mid U_0)\big\}\le e^{c/2}.       \tag{RIB10}
\]
把 RIB6 的 \(p_i^+\) 换成真实 \(p(u_1\mid u_0,V)\)，只需保留 \(E p_i^+\mid u_0=p_i^0\)。故 [NSD5](math_tools/handoffs/2026-12-15/physical-shoulder236/README.md) 首行的 \((C_{\rm gap}+1)/v\) 可改为 \(e^{(C_{\rm gap}-v)/2}\)。第二行照旧。一般的有限 KL 界没有这个推论。

## 3　每个时间层一处，固定全部框外键

### 3.1　把一整排已知行移入条件

设 \(D\) 是 \(t=0\) 的整条去程行（含两端的 \(y,z\) 键）。取其中一口 \(G\) 和小框 \(K\)，令 \(R=D\setminus G\)。\(R\) 现在一直给到两端，外壳 \(S\) 仍按小框取。定义
\[
       V=\log\frac{p(G\mid R,S)}{p(G\mid R)} .                    \tag{RIB11}
\]
分子仍为 \(p^+\)。有 \(P(H_\epsilon=1,V\le v)=o_{\rm v}(1)\)。

证明不能直接把 MTX6 的分母换成全行分母。对 \(t=2k\) 镜像口也用 RIB11。镜像框按键集作 \(t\mapsto2k-t\)，时间正键反向取逆，起点移一格。令 \(Z=B\setminus(G_0,G_1)\)，\(D_0=(Z,X),\,D_1=(Z,X,G_0)\)，\(X,Y\) 为去掉已给键的两端墙。按 [NOD4–5](math_tools/handoffs/2026-12-15/physical-odd234/README.md)，分解原两墙信息密度 \(J\) 时对 \(i=0,1\) 有
\[
 \begin{split}
 J&= i(X:Y\mid Z)+\sum_i i(G_i:Y\mid D_i)-i(G_0,G_1:Y\mid Z),\\
 V_i&= i(G_i:D_i\setminus R_i\mid R_i)+i(G_i:Y\mid D_i)
            +i(G_i:E_i\setminus(D_i\cup Y)\mid D_i,Y).
 \end{split}                                                     \tag{RIB12}
\]
\(E_i\) 为全区外，集合按原坐标去重。\(D_i\) 含 \(R_i\)，在框内只给 \(R_i\) 的框内部分。每个被减的信息密度的负部期望至多 \(1/{\rm e}\)。取 \(s>2v\)，有
\[
 P(H_\epsilon=1,V_0\le v,V_1\le v)
 \le P(H_\epsilon=1,J\le s)+\frac{c_{\rm gap}+6/{\rm e}}{s-2v}. \tag{RIB13}
\]
\(c_{\rm gap}\) 用无口两空臂。两低事件都还在 \(0\le x\le2k\) 内，各在一只 \(t\) 半圆内，分母为固定短圆表。按 [MTX4–5](math_tools/handoffs/2026-12-15/physical-mouth234/README.md) 先转到开段混合 \(q\)，在长 \(x\) 圆关于 \(t=k,3k\) 反射，再经开段回到全并标记。于是 RIB13 由先固定 \(v,s\)、送标记限再增 \(s\)，给单一 \(V\) 的结论。这里右端纵键、端点切向键的安排保证两个试验恰是镜像。可把整套两行平移到任何预定时间层。用同一份开段混合，长 \(x\) 圆对时间平移严格不变，开段与长圆的误差在固定菜单上统一消失。故每次回到的仍是原 \(H_\epsilon\)。不必给每次平移单独选新标记。

### 3.2　全部外边留在原值

取 \(m\) 个时间位置 \(t_i\)，相邻环距至少 \(\delta k>0\)，位置及 \(\delta\) 事先固定。每个位置取一条完整去程行 \(D_i\)，在其上按 RIB11 布一口。各框在 \(x\) 上可以完全重合。在相邻时间位置之间放置完整切向片，全部记为 \(W\)。与各时间位置及其小框留固定正物理余量。也可加厚 \(W\)，令每只未给时间带恰为含 \(K_i\) 的窄带，仍要距 \(D_i\) 留正物理余量。\(m=1\) 可用对径位置分开。重新记
\[
 \begin{split}
 A&=(W,R_1,\ldots,R_m),\qquad R_i=D_i\setminus G_i,\\
 F&=(A,\text{所有小框外键}),\qquad C=(A,G_1,\ldots,G_m),\\
 L_i^W&=\log\frac{p(G_i\mid F)}{p(G_i\mid A)}
       =V_i-i(G_i:W\mid R_i).
 \end{split}                                                    \tag{RIB14}
\]
给完整切向片，所有带的内场连各自的连接时间键按原面条件独立。相邻带没有共用的未给正键。相交处只计一次，故 \(p(G_i\mid A)=p(G_i\mid W,R_i)\)。沿时间两段实空隙，用 RIB10 得
\[
 P(H_\epsilon=1,L_i^W\le v)\le
 P(H_\epsilon=1,V_i\le v+s)+e^{(c_{i,t}-s)/2}=o_{\rm v}(1)+e^{(c_{i,t}-s)/2}.
                                                                    \tag{RIB15}
\]
\(c_{i,t}\) 仅用真圆普通时间迹。在给任何 \(R_i,W\) 以前取支配。固定 \(s\) 传限，再增 \(s\)。在有限格
\[
 P(dG\mid A)=\prod_i P(dG_i\mid R_i,W),\qquad
 P(dG\mid F)=\prod_i P(dG_i\mid R_i,S_i).                         \tag{RIB16}
\]
取原场保留 \(F,G_T\)，每个其余位置独立按第一式补 \(G_i\)，框内余键按真条件补齐。记律为 \(Q_T^W\)。需保留的框连未给的内场也可原样保留。这样 \(F\) 与 \(C\) 的两个边缘各自精确，全部框外键逐点不动。以 \(\widehat T_v^W=\{i:L_i^W>v\}\)，有
\[
  Q_T^W(H_\epsilon=1,\widehat T_v^W\ne T)
   \le \sum_{i\in T}P(H_\epsilon=1,L_i^W\le v)+(m-|T|)e^{-v}.       \tag{RIB17}
\]
误报上端给定 \(F\) 仍成立。开关不受候选集合是否嵌套的限制。把 \(B\) 换成 \(C\) 后 RIB8–9 保持。若先给 \(A\) 作两份独立真补场，按开关交换 \(G_i\) 的读数而只看第一份的外场和第一份的新行，其边缘也正是这次试验。完整的新配置需再取内场条件补全。

**可以只给一排外墙。** 取 \(W\) 为各小框时间范围之外的全部键，纵向跨界键归属按正键起点，同时保留每个时间带内所有框外键于 \(F\)。未给带起点恰为 \(|t-t_i|\le d_i\)。除 \(W,R_i\) 外，\(p(G_i\mid F)\) 只需 \(S_i\setminus(W\cup R_i)\)，都在左右端各一层的原壳上。也可把左右整层向内移，在肩上任一预定位置给两张完整切向私墙，按 [NSD7–8](math_tools/handoffs/2026-12-15/physical-shoulder236/README.md) 的条件桥计算分子。只要取新墙作**更小框**的分隔，保留固定正宽，原律的低分结论由细化分子或 RIB11–15 保持。若用旧 \(Q_T^W\) 下补全后的内墙作误报读数，其与补入的口并不独立。此时必须连同固定外场和重抽的区域一起换到新分隔。

## 4　不留隔离段时，半数界是锐的

本节是一般概率引理。使用同一组开关 \(T\)，给定所有未开口的行键 \(A\)，令 \(F\) 为全部框外键。于是 RIB2、3 仍成立。设 \(T\) 与 \(T'\) 不嵌套。把共同保留的口也并入 \(A\)，仅在本节写 \(X=G_{T\setminus T'}\)，\(Y=G_{T'\setminus T}\)。共同补的口按真条件 \(P(\cdot\mid A,X,Y)\) 在两边都生成，对判别不起作用。比较的是
\[
  Q=P_{AXY}P(dF\mid A,X),\qquad
  R=P_{AXY}P(dF\mid A,Y),\qquad X\perp Y\mid A,F .                \tag{RIB18}
\]
嵌套时直接比较一个条件信息密度。以下密度均假定严格正，\(P\) 为真律，\(h\in\{0,1\}\) 仅读 \(A,F\)。记
\[
 a=\frac{p(X\mid A,F)}{p(X\mid A)},\quad
 b=\frac{p(Y\mid A,F)}{p(Y\mid A)},\quad
 r=\frac{p(X,Y\mid A)}{p(X\mid A)p(Y\mid A)} .
\]
则 \(dP/dQ=b/r,\ dP/dR=a/r\)。给 \(t\ge1\)，设
\(e_a=P(h=1,a\le t r),\ e_b=P(h=1,b\le t r)\)。取 \(\alpha=P(h=1)\)。有
\[
 \boxed{\quad\int h\sqrt{dQ\,dR}\le
  2\alpha/\sqrt t
  +\sqrt{[\alpha-\alpha^2/2+e_a]_+[\alpha-\alpha^2/2+e_b]_+}.\quad}  \tag{RIB19}
\]
特别在 \(h\equiv1\)，两条条件信息密度都依概率趋无穷时，亲和度上极限至多 \(1/2\)。

证明。区域 \(a>t r\) 和 \(b>t r\) 各以 Cauchy 付 \(\alpha/\sqrt t\)，因为 \(Q(h)=R(h)=P(h)=\alpha\)（此处对指示函数记均值）。在 \(Q\) 下，先取真 \((A,F,X,Y')\)，再按 \(P(dY\mid A,X)\) 独立补 \(Y\)。记 \(r'=r(A,X,Y')\)。除去质量 \(e_a\)，若 \(h=1,\ a\le t r\)，就有 \(r'<r\)。给 \(A,X\) 后两份真补全 \((F,Y'),(\tilde F,Y)\) 独立同律。两份都有标记时严格小于至多占一半。令 \(\eta=P(h=1\mid A,X)\)，于是
\[
 Q(h=1,a\le tr)\le E[\eta(1-\eta)+\eta^2/2]+e_a
      \le\alpha-\alpha^2/2+e_a .
\]
另一边同理，余区再作 Cauchy。若只想用一侧，切在 \(a=t r\) 上，则
\[
 {\rm Aff}(Q,R)
 \le t^{-1/2}+\sqrt{P(a\le tM)+P(r>M)}.                         \tag{RIB20}
\]
这里 \(h=1\)，\(Q\) 保留 \(a,r\) 各自的原边缘。\(P(r<1/M)\le1/M\)，故 \(r\) 上尾紧且 \(a/r\) 依概率发散时，亲和度趋零。若只有部分标记，还可只对 \(h=1\) 用这条论证。

**严格正的反例。** 令 \(d\) 在 \(1,\ldots,n\) 上均匀，\(F=(d,w)\)，其中 \(w\) 为均匀 \(d\) 位串。给 \(F\) 后独立生成 \(X,Y\)。每个以概率 \(1-\epsilon\) 把 \(w\) 均匀补到 \(n\) 位，以概率 \(\epsilon=1/n\) 重抽整个均匀串，\(n\ge2\)。\(A\) 空，\(h=1\)。记 \(\ell\) 为两串最长公共前缀长度，则
\[
 r=1-(1-\epsilon)^2+\frac{(1-\epsilon)^2}n\sum_{j=1}^{\ell}2^j .
                                                                   \tag{RIB21}
\]
未重抽时 \(a=b=\epsilon+(1-\epsilon)2^d\)，而 \(\ell-d\) 的上尾由 \(2^{-s}\) 控制。因此 \(\log(a/r)=\log n+O_P(1)\)，另一侧也一样。给 \(X\) 后的 \(F\) 律为权 \(\epsilon\) 的原先验与权 \(1-\epsilon\) 的均匀前缀补全律。两后验重叠质量为 \(\epsilon+(1-\epsilon)\ell/n\)，亲和度与 \(\ell/n\) 的差至多 \(O(\sqrt\epsilon)\)。二者期望都趋 \(1/2\)。更一般取 \(h=1_{\{d\le\lfloor\alpha n\rfloor\}}\)，只积标记的亲和度为 \(E[\min(\ell,\lfloor\alpha n\rfloor)/n]+O(\sqrt\epsilon)\)。在无噪部分 \(\ell/n\) 趋均匀，故实得 \(\alpha-\alpha^2/2\)。这里有真实的条件独立且每个密度都正。相应的 \(r\) 不紧。即使相对真律两条信息都发散，也不能在一般不嵌套删补中省去 RIB4 的隔离条件。反例没有给出 Wilson 作用，更没有检验原物理合取。

## 5　多条时间带的谱损失共用一个预算

这一节使用 §3.2 的布置。两份独立真补场共用 \(A=(W,R_1,\ldots,R_m)\)。给 \(A\) 后，带与带独立，带内两份私场独立。记总律 \(\mu=P_A P({\rm 私}\mid A)^{\otimes2}\)。取第一份的标记 \(H=H_\epsilon\)，\(p=\lim_{\rm v}EH=p_{\rm vis}(4)\)。令 \(\bar H=1-(1-H_1)(1-H_2)\) 为两份标记之并。以下证明也对 \(H\) 单独成立。

### 5.1　单带内的交换

给定一带，暂略下标。带按起点 \(|t-t_i|\le d_i\) 取，边界按 RIB14 后的加厚法给出。选择 \(h\asymp k\) 足够小，使下述四列均在两肩内且互不相交。以 \(a,b\) 为口的左右横坐标，用交换 \(a-3h\le x<b+3h\) 的所有**带内私键**作对合 \(\tau\)。对 \(1\le s\le h\) 在两处截线 \(c=a-3h,b+3h\) 上各积去 \(c-s<x<c+s\) 的切向私键及 \(c-s\le x<c+s\) 的所有纵向私键。\(h\) 取到 \(4h+2<d_i\)。公有量、口键和两端 \(x=0,2k\) 墙不动或仍可读，\(G\) 在两份中整口对换。令 \(U_s\) 为外部可读且 \(\tau\) 下变号的实函数的正交投影，\(q_s=U_s1\)，按 [WLV4–5](math_tools/handoffs/2026-12-15/physical-walls233/README.md) 有
\[
 q_s=\frac{1-r_s}{1+r_s},\qquad
 \sum_{s=j}^{l-1} E M^2(q_s-q_{s+1})^2
   =E M^2(1-q_l)^2-E M^2(1-q_j)^2 .                             \tag{RIB22}
\]
\(r_s\) 是换后外部密度与原外部密度之比。\(M\) 为最小资料（\(l\) 处）可读的有界不变乘子，可跨带。各带的 \(U_s\) 在给 \(A\) 后只作用于本带。上述对合在所有未积的外部使共同两份面权互换或不动，未积纵键只出现在同一侧。已给的带外键相同，已给的行键也相同。因此 \(q_s\) 在带内只读四张 \(x=c\pm s\) 墙的切向私键。计算 \(r_s\) 要保留每个空段的完整积分。

记 \(\phi_{ij}\) 为以第一下标那份的外场及第二下标那份的口算出的 \(1_{\{L^W>v\}}\)。\(H_1(\phi_{11}-\phi_{12})\) 可读且变号。对 \(H_2\) 用 \(\phi_{22}-\phi_{21}\)。RIB17 与最佳平方逼近给
\[
 E\bar H(1-q_h)^2\le
    4\{P(H=1,L^W\le v)+e^{-v}\}=o_{\rm v}(1)+4e^{-v}.           \tag{RIB23}
\]
这里仅用给 \(A\) 的两份根。两次的交叉误报按不同份的独立性付。先在固定门槛下传限，最后可增 \(v\)，左边与 \(v\) 无关。

### 5.2　同一个标记在各带都能进入窄窗

令 \(P_c\) 为只重抽本带私键的整色热浴，\(c=0,1,2,3\)，用 [NIN14](math_tools/handoffs/2026-12-15/physical-interior225/README.md) 每面四色。取 \(j=\lfloor h/2\rfloor\)，\(D=\{j,\ldots,h-1\}\)。定义
\[
 {\cal L}_i=\tfrac15(U_j+\textstyle\sum_c P_c),\quad
 \Pi_i=1_{(1-\alpha_i/k^2,\,1)}({\cal L}_i),\quad
 \nu_i(A)=\|\Pi_i1\|_{L^2(\mu\mid A)}^2,\qquad \alpha_i>0.       \tag{RIB24}
\]
每个 \(\alpha_i\) 任意固定。共同固定于四个色的函数只读带外和 \(A\)，由条件密度严格正。再满足变号就只能为零。故固定格上 1 没有原子。这里 \(\Pi_i\) 在其余带上张量恒等。

为清楚起见，写出对 \(\bar H\) 的逼近。以第一份单圆在 \(x=0\) 两侧距离 \(l\) 的完整切向墙预测 \(H\)，记为 \(M_l^{(1)}\)，同样取第二份。两份预测均按单圆无附加资料的真条件。取 \(l\in[h',2h'-1]\)，其中 \(h'\asymp k\) 足够小，两组预测墙连后继与 RIB22 的四列都分开。按 [WLV7–11、15](math_tools/handoffs/2026-12-15/physical-walls233/README.md)，各自的平均 \(M^{(a)}\) 满足
\[
 E(M^{(a)}-H_a)^2\le\delta,\qquad
 \sum_l E(M_l^{(a)}-M_{l+1}^{(a)})^2\le\delta,\qquad
 \delta=P(H(0)\ne H(2h'))=o_{\rm v}(1).
\]
理由是预测只读两张完整墙且等于给两墙外部的预测，逐步丢墙是嵌套投影。各份真圆边缘没变。取
\[
       M=1-(1-M^{(1)})(1-M^{(2)}),\qquad
       w=M\,|D|^{-1}\sum_{s\in D} q_s .
\]
有 \(U_j w=w\)，\(\|w-\bar H\|^2=o_{\rm v}(1)\)。预测段每层用下一项代替，交换段也逐层用下一项代替，后一段差平方须保留 \(M^2\)。给每层整张切向私墙的条件投影记作 \(P_x\)。每个预测指标至多碰两层，每个交换指标至多碰四层。对预测用两项之和的平方界，对交换用 RIB22，得
\[
 \sum_x\|(1-P_x)w\|^2
   \le \frac{8\delta}{(h')^2}
      +\frac{4}{|D|^2}\,E M^2(1-q_h)^2=o_{\rm v}(k^{-2}).      \tag{RIB25}
\]
最后一步在 \(\bar H=0\) 上以 \(4\|M-\bar H\|^2\) 付，无需逐层再付一次。给定同色之外，按每层同色切向组及全部纵向组作条件方差张量化，纵向组不影响 \(w\)。各色能量均由 RIB25 支付。于是
\[
 \|(1-\Pi_i)\bar H\|
   \le \|w-\bar H\|+k\sqrt{\langle w,(1-{\cal L}_i)w\rangle/\alpha_i}
   =o_{\rm v}(1).                                               \tag{RIB26}
\]
各带可用不同的逼近函数，逼近的都是同一份 \(\bar H\)。

### 5.3　先相乘再平均

令 \(a=P(H=1\mid A)\)，\(b=P_\mu(\bar H=1\mid A)=2a-a^2\)。记 \(w_*=\prod_i\nu_i(A)\)。由于各带投影交换且条件底为积，
\[
 \begin{split}
 \Pi&=\prod_i\Pi_i,\qquad \|\Pi1\|_{L^2(\mu\mid A)}^2=w_*,\\
 \|(1-\Pi)\bar H\|^2&\le\sum_i\|(1-\Pi_i)\bar H\|^2,\\
 E[b-w_*]_+&\le2\|(1-\Pi)\bar H\|=o_{\rm v}(1).                 \tag{RIB27}
 \end{split}
\]
最后一式在每个 \(A\) 上以 \(\Pi\bar H\) 试 \(\Pi1\) 的平方范数，再积分。故 \(E\prod_i\nu_i\ge p-o_{\rm v}(1)\)。不能把期望移入乘积。

还可读出标记下的总损失。在正乘积上，
\(\sum_i(1-\nu_i)\le-\log w_*\)，但 \(w_*=0\) 时不能直接乘 \(a\) 积分。用 \(a'=\min(a,w_*)\)，约定 \(0\log0=0\)，得
\[
 \begin{split}
 a\sum_i(1-\nu_i)
    &\le m(a-w_*)_++a'\log(1/a'),\\
 \boxed{\quad\limsup_{\rm v}\sum_i E_P H(1-\nu_i(A))
                \le p\log(1/p).\quad}                           \tag{RIB28}
 \end{split}
\]
用 RIB27、\(E a'\to p\) 及凹性。更精确可从算术几何平均给右边 \(mp(1-p^{1/m})\)，因为 \(a'\sum(1-\nu_i)\le m a'(1-(a')^{1/m})\)。若希望保留两份标记的增益，可直接在有限格用 \(b\) 替代 \(a\)。

对相同宽度的 \(m\) 条等距带、相同小框及 \(\alpha_i\)，可除以 \(m\)。选相容有理平移或逐格平移所有带的整体布置再平均。用后者不要求 \(m\) 整除 \(4k\)。取 \(W\) 为未给带之外的全体键，单带算子只用本带的边界及本行 \(R_i\)，与其它带位置无关。若四色随平移改变，连颜色表一同平移。全并标记可选用与时间平移严格相容的版本
\[
       1_{\{D^2>0,\ D^2\ge\epsilon\rho\}},\qquad
       D^2=\sum_{\nu\le r}\phi_\nu^2,\quad \rho=S_1(x,x)/Z_1 .
\]
按 [BU5–7](math_tools/handoffs/2026-12-15/physical-bulk201/README.md) 的首簇全投影对角，\(D^2\) 平移不变。分割后每只 \(\xi_\nu\) 的平方与 \(D^2\) 在本格仅差 \(1+o_*(1)\) 的归一因子。故事件夹在 EA4 全并的 \(2\epsilon,\epsilon/2\) 两事件间，差的原概率为 \(o_{\rm v}(1)\)。两份标记都可这样替换。于是每条等宽带
\[
       \limsup_{\rm v}E_P[1-\nu_i\mid H=1]\le 1-p^{1/m}
                         \le \frac{\log(1/p)}{m} .               \tag{RIB29}
\]
先取固定 \(m\)，再增 \(m\)，带宽及肩长可取 \(k/m\) 的固定小倍数。没有把 \(m\) 取成细格的预定增长率。第一项常数对只用单份标记版本的 RIB27 的推导可由常值 \(\nu_i=p^{1/m},a=p\) 达到（若保留 \(b\) 的增益，则应相应增强）。

### 5.4　平方根损失也可同时相加

关键是每次只把一份标记压到**一带**，放大其小正值，再取两份的并。令 \(Y_i\) 为单份场第 \(i\) 带所有私键。对任意固定整数 \(n\ge1\)，置
\[
 g_i=P(H=1\mid A,Y_i),\quad T_n(x)=\min(1,nx),\quad
 f_i=T_n(g_i),\quad r_i=E(f_i\mid A).
\]
在双份空间令 \(\bar f_i=1-(1-f_i^{(1)})(1-f_i^{(2)})\)。有
\[
    \|(1-\Pi_i)\bar f_i\|=o_{\rm v}(1)
       \quad(n,m\text{ 各自固定}).                               \tag{RIB30}
\]
先在单份中对 §5.2 的预测 \(M_l\) 取 \(E[\cdot\mid A,Y_i]\)，再作 \(T_n\)。给 \(A\) 后在其它带作积分，所得函数在带内仍至多看原来两张墙。与 \(f_i\) 的平方距离及差平方和各至多 \(n^2\delta\)。再平均，取两份的并作乘子。换名只换中间部分，乘子仍不变。对交换误差用
\[
 \bar f_i^2\le2n(g_i^{(1)}+g_i^{(2)}),\qquad
 E\,g_i^{(a)}(1-q_h)^2=E\,H_a(1-q_h)^2
\]
（\(a=1,2\)），因为另一份与本份给 \(A\) 独立，\(q_h\) 只见本带。按 RIB23、25 同样有 \(o_{\rm v}(k^{-2})\) 的能量。这里的 \(k^{-2}\) 指先乘 \(k^2\) 再取上述限。由 RIB26 的谱估计得到 RIB30。

给 \(A\)，试 \(\Pi_i\bar f_i\) 及 \(0\le\bar f_i\le1\)，得
\[
 E[\,1-(1-r_i)^2-\nu_i\,]_+
 \le 2\|(1-\Pi_i)\bar f_i\| .
\]
确实 \(2 E\bar f_i-E\bar f_i^2\ge E\bar f_i\)，条件均值为 \(1-(1-r_i)^2\)。置 \(z_i=1-\sqrt{1-\nu_i}\)。若 \(r_i\ge z_i\)，则 \((r_i-z_i)^2\le1-(1-r_i)^2-\nu_i\)。另一方面，在单份中有
\[
 \begin{split}
 \prod_i r_i
   &= E[\textstyle\prod_i f_i\mid A]
      \ \ge a-\sum_i E[g_i(1-T_n(g_i))\mid A]
      \ \ge a-\frac{m}{4n}.
 \end{split}
\]
先逐项换掉 \(r_i\)，取标记限，最后增 \(n\)。故
\[
 \boxed{\quad E\left[a-\prod_{i=1}^m
                 (1-\sqrt{1-\nu_i})\right]_+=o_{\rm v}(1).\quad} \tag{RIB31}
\]
同样把 RIB28–29 中的 \(\nu_i\) 换成 \(z_i\)。特别是等宽同布置时
\[
 \boxed{\begin{split}
 \limsup_{\rm v} E[\sqrt{1-\nu_i}\mid H=1]&\le 1-p^{1/m},\\
 \limsup_{\rm v} P(1-\nu_i>\lambda^2\mid H=1)
             &\le\frac{\log(1/p)}{m\lambda}\qquad(\lambda>0).
 \end{split}}                                                   \tag{RIB32}
\]
因此在先固定 \(m\) 的限序中，任意 \(0<\eta<1\) 的上尾分位数可用 \((\log(1/p)/(m\eta))^2\) 控制（阈值可向上任意放宽）。这不把均值说成 \(O(m^{-2})\)。直接用 \(4(1-z)^2\le z^{-1}-1\)，对 \(a'=\min(a,\prod z_i)\) 有
\[
 4a'\sum_i(1-\nu_i)
 \le a'\sum_i(z_i^{-1}-1)\le 1-a' .
\]
有零因子时直接按左端为零处理。因此等宽时
\(\limsup_{\rm v} E[1-\nu_i\mid H=1]\le (1-p)/(4pm)\)。

**可证伪量。** 只给本时间带的两侧原边和去程行的两肩。若能在充分多的不交时间带上证出谱损失的平方根总和，在可见部分的平均超过 \(\log(1/p)\)（带固定余量），则与 RIB31 冲突。若不能读取标记，可直接证 \(E\prod z_i<p\) 带固定余量。这个检验只需同一份公共场，谱窗须各用给定实得边界的真实算子。它不要求相互独立地重抽各带边界。

### 5.5　任意固定份数与不同形式的读数

也可用固定整数 \(r\ge2\) 份共用 \(A\) 的独立真补场，把中间段作一次 \(r\) 循环。用**轨道上等权和为零**代替变号。对一条长 \(r\) 的轨道，原外部条件概率为 \(\pi_j>0,\sum\pi_j=1\)，在其带权平方空间中投影常数，得
\[
    q_s(j)=1-\frac{r}{\pi_j\sum_l1/\pi_l},\qquad |q_s|\le r-1 .
                                                                    \tag{RIB33}
\]
先条件积分再投影，若轨道更短就按重数重复。正交补由 \((1/\pi_j)_j\) 张成。外部资料仍嵌套，RIB22 不变，四墙以外的原面权仍消去。

在第 \(a\) 份标记上用
\(\phi_{aa}-\sum_{b\ne a}\phi_{ab}/(r-1)\)。每个非平移零次的循环都把该口移到另一份，试函数等权和为零。用该份标记作乘子，按凸性及 RIB23 的同一检验得到
\(E H_a(1-q_h)^2=o_{\rm v}(1)\)。由 \(r\) 固定，RIB25–26、30 都保持，界的常数可依赖 \(r,n\)；具体地，乘子为 \(1-\prod_a(1-M^{(a)})\)，差平方用 \(r\) 倍各项和。放大后的并集平方至多 \(rn\sum_a g_i^{(a)}\)。给定 \(A\) 均值为 \(1-(1-r_i)^r\)。若 \(\nu_i^{(r)}\) 是这个**新算子**上 RIB24 的谱质量，则
\[
 E\left[a-\prod_i\{1-(1-\nu_i^{(r)})^{1/r}\}\right]_+
    =o_{\rm v}(1).                                               \tag{RIB34}
\]
用 \(x^r-y^r\ge (x-y)^r\) 于 \(x\ge y\ge0\)，其余按 RIB31。每带还可在有限个预定的份数、正宽和门槛中取最小的 \(1-(1-\nu)^{1/r}\)，因为同一个 \(r_i\) 分别受它们控制。多份界没有直接改进原两份的根次数。

上述 \(\nu\) 可换成给 \(A\) 后同一算子的
\(\langle1,{\cal L}_i^{\lfloor c k^2\rfloor}1\rangle\)，\(0<c<\infty\) 固定。RIB30 的逼近函数能量乘 \(ck^2\) 仍趋零，以谱标量 \(1-t^n\le n(1-t)\) 得 \(\|(1-{\cal L}_i^{\lfloor c k^2\rfloor/2})\bar f_i\|=o_{\rm v}(1)\)。用这个半次幂代 \(\Pi_i\) 作 RIB31 的一次平方试估即可。还可用 \(U_j\) 单项的常数投影质量。前两种读数的时间都是辅助时间。

## 6　其它可直接读出的数

### 6.1　消去调和表中的欧拉常数

对 [NSD9–18](math_tools/handoffs/2026-12-15/physical-shoulder236/README.md) 的 \(B,E,G\) 和任意一项输出 \(O\) 使用该稿记号。本小节 \(B\) 是公共底，\(E\) 为候选外场，\(\mu\) 是给 \(B\) 的输出律。取 \(2n\) 行分成两半，得到各自等权输出混合密度 \(p,q\)（对 \(\mu\)）。先以 \(u,1-u\) 选半，再在半表内均匀选行。标准化半表指示量在给输出后重抽一次的相关为
\[
 \rho_{n,u}=u(1-u)\int\frac{(p-q)^2}{u p+(1-u)q}\,d\mu .
\]
把 \(n\) 行混合律对 \(\mu\) 的 KL 的期望记为 \(J_n\)。这里均先给表，最后再平均。对 \(f(u)=uD(p\Vert\mu)+(1-u)D(q\Vert\mu)-D(u p+(1-u)q\Vert\mu)\)，有 \(f(0)=f(1)=0,\ -f''(u)=\rho_{n,u}/[u(1-u)]\)。在 \(1/2\) 处用区间 Green 核 \(\min(u,1-u)/2\)，再按交换两半对称，
\[
 J_n-J_{2n}=\int_0^{1/2}\frac{E\rho_{n,u}}{1-u}\,du,\qquad
 \boxed{ I(E:O\mid B)
      =\sum_{j\ge0}\int_0^{1/2}\frac{E\rho_{2^j,u}}{1-u}\,du .}    \tag{RIB35}
\]
令 \(\ell=p(O\mid E,B)/p(O\mid B)\)。真行给值后，其余行倍率条件均值为一，故 \(0\le J_n\le E_P\log(1+\ell/n)\)。在每张有限格上右端趋零，且给截断尾。不能在物理限前把 \(n\) 取成一张固定小表并丢弃尾。这个等式以改变半表先验换掉 NSD1 的常数，不是把等权 \(a_{n,G}\) 的尾项直接删掉。

NSD14 的 \(nD_H\) 也可改成 \(2D_H\)。对该式的 \(g\)，未标记坐标都相等。任意两坐标差平方至多 \(2n\|g\|^2\)，两端至少一端有标记的有向离对角质量不超过 \(2D_H\)，相乘除以 \(2n\) 即得。

### 6.2　间隔磁面的秩

[DLGAP1–2](math_tools/handoffs/2026-12-15/physical-localgap236/README.md) 的两栏实验可将 \(M\) 值共享随机量改为普通有符号秩 \(M\) 的概率表或带局部辅助的纯化秩 \(M\)，系数不变。给条件 \(C\) 后，按 [ANC §5.2](math_tools/handoffs/2026-12-15/physical-anchor235/README.md)，每类都满足 \(Q_C\le M q_{1,C}\otimes q_{2,C}\)，两因子为概率。普通秩用条件行中的最大体积基，辅助秩把右 Schmidt 基逐点取平方和。用在两栏的实际离散读数，逐点开根放大至 \(\sqrt M\)，再用 DLGAP1 的单项版得
\[
 E_C{\rm Aff}(P_C,Q_C)\le 2^{1/4}\sqrt M\,e^{-c N/8}.             \tag{RIB36}
\]
逐栏局部读数保持上述乘积支配。特别应用于完整场时，要有两栏边缘上的分离或支配，不能把跨栏的联合后处理直接算为免费。这里 \(N\asymp(k/w)^3\)，\(r\le w\le\beta^{1/8-\delta}\) 是局部半径和格步，\(\delta>0\) 固定。此处 \(r\) 与 RIB33 的份数无关。

## 7　范围

1. RIB8、17、31、34 是普通 S1 有界支在正峰、指定分量开窗消失及同史输入下的必要条件。逐场留壳、逐带先给真条件、再对同一公共底平均，这三个环节不可交换。RIB19 的树例可取严格正，不带原单面作用。
2. RIB36 只碰裸格增长的短距。单靠短距代价没有排除紧致 \(U(1)\) 或三色 Maxwell。[DGS1–2](math_tools/handoffs/2026-12-15/physical-gauss234/README.md) 的固定宽谱窗对照用的是原两行全圆，改为 RIB24 的条件带后须另证。方盒 \(x=Y\) 的首纵模 \(YE=2\pi\) 与固定 \(Y,\ x\to\infty\) 时的零极限分开。
3. RIB31 的谱损失反向下端尚缺，没有在四维纯 Wilson 上分开伴随 Banks–Zaks 与热边界 \(\mathcal N=4\) 的共形对照。所有物理边按指定比例增长，未用固定临界厚度 \(Z_c\) 上的三维 Ising 结论。没有证明四维质量隙。
4. [check.py](math_tools/handoffs/2026-12-15/physical-ribbon236/check.py) 用正表、带公共条件的路径与独立有限样例核对离散恒等式。[Audit.lean](math_tools/handoffs/2026-12-15/physical-ribbon236/Audit.lean) 只核有限和及实标量不等式，几何、真条件积分、投影和各极限仍是纸面证明。
