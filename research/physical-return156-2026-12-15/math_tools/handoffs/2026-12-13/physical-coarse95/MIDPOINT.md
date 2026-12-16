# 奇数格步也能用两处中点。整带另付朝向费用

本页在同一有限普通 Wilson 圆上推导。直接沿用
[第 94 轮的换序记法](../physical-poweraudit94/BRIDGE.md)。
\(R\) 为圆长，\(L=R/2\) 为格点，\(X_t\) 为原完整空间片，
\(K_t\) 为含 Gauss 投影的普通转移，\(Z=\operatorname{Tr}K_R\)。
测度取概率 Haar，\(T(P,Q)=\tfrac12\int(p-q)^2/(p+q)\)。
记
\[
 {\cal T}(l,\delta)=T_N(l,R-2l-\delta)
\]
为在 \(0,l,-l-\delta\) 只交换后两张片的后验平方。
所有普通时长取原格长，允许 \(\delta/a\) 为奇数。

## 1　原格四片

定出 \(0<s<v<R-h,\ h>0\)，记
\[
 \begin{split}
 F(t)&=\mathbb E_R\log K_t(X_0,X_t),\qquad
 D_u(t)=F(t)-F(t+u),\\
 {\cal C}(s,h,v)
   &=I(X_0;X_s\mid X_{-h},X_v)
    =D_h(s)-D_h(v),\\
 I_s&=I(X_0;X_s)
    =F(s)+F(R-s)-2F(R)+\log Z .
 \end{split}                                                       \tag{A1}
\]
在 \(R\) 处读 \(K_R(X_0,X_0)\)。第二行来自条件联合密度除以条件边缘积，
比值为
\(K_s(X_0,X_s)K_{v+h}(X_{-h},X_v)/
[K_{s+h}(X_{-h},X_s)K_v(X_0,X_v)]\)。
因此 \(D_u(t)\) 随 \(t\) 不增，等价于 \(F\) 的格点凸性。
\({\cal C}\) 随 \(s\) 不增，随 \(v,h\) 不减。增大 \(h\) 一个步长 \(q\)
的差是 \(D_q(s+h)-D_q(v+h)\)。
若 \(v\le R-s-h\)，则
\[
 0\le {\cal C}(s,h,v)\le I_s-I_{s+h}\le I_s.                       \tag{A2}
\]
所有这些差都许可乘 \(K_t\) 以共同的首根因子 \(e^{\alpha t}\)。

## 2　单步高斯中点

以 \(\delta=2u\) 且 \(u\) 为实格长时，
[INCREMENT (N1)](../physical-poweraudit94/INCREMENT.md) 给
\( {\cal T}(l,2u)\le2{\cal C}(l,u,L-u)\)。
一粗格步含奇数原格步，以下优先保留**原整片**作最终条件，证明
\[
 \boxed{\quad {\cal T}(l,\delta)\le2{\cal C}(l,\delta,L),
                       \qquad l+\delta<L .\quad}                  \tag{A3}
\]

用 [第 89 轮 (M2)](../physical-real89/MIDPOINT.md) 的实高斯积分，
这里只取普通 Wilson 板，不加缝、不分类。原表示实矩阵空间范数为
\(|U|^2=\operatorname{Tr}(U^*U)/q\)，\(q\) 为表示维数，实维 \(d\)。
\[
 L_\beta(u,Y)=(2\beta/\pi)^{d/4}e^{-\beta|Y-u|^2},
 \qquad
 \int L_\beta(u,Y)L_\beta(v,Y)dY=e^{-\beta|u-v|^2/2}.
\]
每半板各乘本侧磁权平方根，把顶点 Haar 规变后的空间边作为 \(u\)，
再对这一套规变积分。两套规变之比仍是顶点 Haar，故 \(K_a=BB^*\)
且 \(B\) 逐点非负。这保留所有分支、中心及重数，使用原面价
\(|U-I|^2/2\)。若 \(\delta=(2k+1)a\)，取 \(K_{ka}B\) 为半板。
偶数步取原整格半臂。我们只在一臂两端之间增加隐变量，
未用算子 \(K_a^{1/2}\) 的逐点符号。

在 \(0,\delta\) 间、\(L,L+\delta\) 间各放一个这样的中点 \(B_0,C_0\)。
公平位 \(J\) 决定报告 \(A=X_0\) 或 \(X_\delta\)，另报
\(E=[l+\delta,R-l]\) 的全部空间片和其中的 \(C_0\)。
两端给定后，\(E\) 的内部条件律与 \(J\) 无关，故所报实验的后验平方即
\({\cal T}(l,\delta)\)。按 \(t\mapsto\delta-t\) 反射，两中点固定，
\(J\) 独立于 \((B_0,C_0,A)\)，也独立于 \((B_0,C_0,E)\)。
与 (N3) 同样的链式展开给
\[
 \tfrac12{\cal T}(l,\delta)
 \le I(J;A\mid E)
 \le I(J;A\mid E,B_0,C_0)
 \le I(A;E\mid B_0,C_0,J)
 =I(X_\delta; X_{l+\delta}\mid B_0,C_0).
\]
末步在两个符号下分别用一座正桥，结果由反射相等。

给定两中点，\(X_0,X_{L+\delta}\) 位于另一座桥。
把这两片加入末项条件不改变数值。给定这两个普通端片后，内桥顺序为
\(B_0,X_\delta,X_{l+\delta},C_0\)。
在一条条件 Markov 链 \(D,A,Y,E'\) 上，
\(I(A;Y\mid D,E')\le I(A;Y)\)，因先条件于 \(D\) 减少
\(I(D;Y)\)，再条件于 \(E'\) 减少 \(I(A;E'\mid D)\)。
故去掉中点条件只会放大，平移后即 (A3)。

## 3　一次换序只取一小段信息损失

固定 \(\delta\) 增大 \(l\) 时，上述报告 \(E\) 缩小，故 \({\cal T}\) 不增。
给定 \(s<l\)，在 \(s+j\delta\le l\) 上取
\(k=\lfloor(l-s)/\delta\rfloor+1\) 个距离。一旦
\(k\delta\le H,\ L+H<R\)，有
\[
 \begin{split}
 \tfrac{k}{2}{\cal T}(l,\delta)
 &\le \sum_{j<k}{\cal C}(s+j\delta,\delta,L)\\
 &\le \sum_{j<k}{\cal C}(s+j\delta,\delta,L+j\delta)
   ={\cal C}(s,k\delta,L)\le {\cal C}(s,H,L).
 \end{split}                                                        \tag{A4}
\]
这只用同一圆上的四片。特别设 \(D=l-s>0,\ H=2s\)，
\(D+\delta\le 2s,\ 3s\le L\)，则
\[
 \boxed{\quad {\cal T}(l,\delta)\le
       (2\delta/D)\,{\cal C}(s,2s,L)\le (2\delta/D)I_s .\quad}      \tag{A5}
\]
若只用 \({\cal C}\) 到 \(I_s\) 的最后一步，可保留两片这个更简单的输入。
这里没有把有限高温熵上端当成小量。

## 4　换序整条有向带

设三个相同的独立局部读出通道，各只读中心半径 \(w\)
内的原场，位置为 \(0,l,-l-\delta\)。通道不对输入先作时间反射。
记交换后两份完整读数的后验平方为 \({\cal T}_{\rm out}\)。
对有方向的带，\(\delta=0\) 时也不能直接声称换序不含信息。

先取中心 \(0\) 的完整带 \(A=[-w,w]\)，把它反向，包括法向边取逆，
其余可读到距中心至少 \(l-2w\) 的全部原场 \(E\)。
\(0,L\) 处的空间片分别记 \(B,C\)。反射固定 \(B,C\)，
反向公平位不改变 \((A,B,C)\) 的律。
按第 2 节相同的链式估计，并在给定 \(B,C\) 后拆成两座桥，得
\[
 T(\text{正向},\text{反向})\le 2I(A;E\mid B,C)
                  =4{\cal C}(l-3w,w,L-w).                         \tag{A6}
\]
这里的完整原场还允许时间边。给定相邻空间片后每步的这些补充边按同一板条件律产生，
反射时板也随之反向。两条桥各由带末空间片和远弧首空间片分隔。
同一估计适用于另外两处中心，已反向的其余读数只是远弧的固定函数。

在原布局将三个完整带逐个反向。对面布局作共同的全场反射
\(t\mapsto-\delta-t\)，得到同样的三个反向带，只是第一带从 \(0\)
移到 \(-\delta\)。把第二、三带之间的长弧整段补齐，
两条空臂为 \(l-2w,l-2w+\delta\)，由
[BRIDGE (Z1)](../physical-poweraudit94/BRIDGE.md) 得此次移动的
\(T\le 2{\cal T}(l-2w,\delta)\)。
忘却补充观测及施加各原通道只会降低 \(T\)。
由该页 (Z2) 前的 Hilbert 嵌入，\(\sqrt T\) 是距离，故
\[
 \sqrt{{\cal T}_{\rm out}}\le
       6\sqrt{{\cal C}(l-3w,w,L-w)}+\sqrt{2{\cal T}(l-2w,\delta)} .
\]
当 \(D\ge6w\) 时，对第一项按 (A4) 用长度 \(w\) 累加，
其 \({\cal C}\le 2w\,{\cal C}(s,2s,L)/D\)。第二项用 (A5)。
合并并对 \((\sqrt w,\sqrt\delta)\) 用 Cauchy 得
\[
 \boxed{\quad {\cal T}_{\rm out}\le {80(w+\delta)\over D}
                                     {\cal C}(s,2s,L).\quad}        \tag{A7}
\]
因此只想控制原三片时可用 (A5) 的 \(\delta\)。
若直接上控十月三个粗带按原方向换序的 \({\cal T}_{\rm out}=T_m\)，
这里另外付 \(w\)。三通道条件独立只需实际读锥与种子分离，
不需要假定粗场是 Markov 场。

