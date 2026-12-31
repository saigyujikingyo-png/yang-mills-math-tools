# 短窗拉成整圈时的精确分岔

沿 [LNR](README.md) 的假设与记号。取时间窗 \(U\) 为一段闭弧，\(0<h=|U|\le4\)。满长即整圆。这里的短时极限用于已经提取的普通热步。精确公式会用两个相反的限序。

## 1　任意正窗留下支集投影

记
\[
 D_b[U]=\inf_{\varnothing\ne S\subset U,\ S\text{ 有限}}D_b[S],
 \qquad
 L_U=\operatorname*{w-lim}_{b\downarrow0}D_b[U].
                                                                    \tag{LNC1}
\]
首个下确界在核序取。按 [LPT12–16](Point.md) 的同一证明，取窗内含端点的二进网即可。在普通时间由 LNR7 读迹，配任意正横补程，严格正的回程与单调核序确定二范极限。端点取开窗也给同一项，先把网移入内部再趋近端点。固定有限网时可用序连续性以外的直接论证，即每个新时刻都与原时刻保持正距，插入时刻的微调在普通热迹内连续。整圆时 \(D_b[U]=D_b\)。

解释后一个极限。对 \(0<c<b\)，在每个宽 \(b\) 的簇加上中心相同而宽 \(c\) 的簇，两个簇内的时刻互异。普通时间先合并后乘出 \(E_bE_c=E_b\)，由 LPT13 的唯一性，横核不变。去掉较宽的一套只增核，故
\[
         D_b[U]\le B_{(b-c)/2}\,D_c[U]\, B_{(b-c)/2}.             \tag{LNC2}
\]
对固定 \(\ell>b\) 在两端补到 \(\ell\)，就有按核序的单调极限。\(B_{\ell/2}\) 的像稠密且 \(D_b[U]\) 是收缩，故弱极限唯一。由 \(0\le D_b[U]\le B_b\)，\(L_U\) 是值在 \([0,1]\) 的乘子。由 [MQR17](../physical-marquetry270/README.md) 及其前的短段极限、LNR8 和 LNR11 的插入法，有
\[
        J=L_{\rm circ}\ \le\ L_U\ \le\ P_4^0,\qquad
                 \lim_{h\downarrow0} L_U=P_4^0\ \text{强收敛}.
                                                                    \tag{LNC3}
\]
具体地，在横补段、时间窗外插入 \(I-P^0\) 的缩框读数，普通时间过加密极限给 \((I-P_T^0)S_b(h)=0\)。按横读、严格正回程及非负核得 \((I-P_4^0)D_b[U]=0\)。满圈取任一真子窗。LNR11–12 的差额在 \(b\downarrow0\) 随后 \(h\downarrow0\) 时趋零，故 \(P_4^0-L_U\) 对严格正热迹的期望趋零，收缩给强收敛。时间平移使此结论与窗的位置无关。

令
\[
 \mathcal V(x)=\overline{\bigcup_{b>0}\mathcal V_b(x)}^{\,\rm form},
 \qquad
 \mathcal V(x,y)=\overline{\bigcup_{b>0}
              \big(\mathcal V_b(x)\cap\mathcal V_b(y)\big)}^{\,\rm form}.
                                                                    \tag{LNC4}
\]
宽度可限于任意小正数。这里及下文的型范数为 \(\|v\|^2+\|\sqrt{H_T}v\|^2\) 的平方根。对任一域 \(\mathcal D\)，写 \(E_{\mathcal D}(h)\) 为相应限制热步，正交补置零，零时取 Hilbert 闭包投影。令 \(s=x-y\bmod T\in(0,T)\)。两根相距 \(s\) 的横线在同一时窗加密给
\[
 \begin{split}
 \operatorname{Tr}(L_U B_T)/Z_T^x
    &=\operatorname{Tr}(E_{\mathcal V(y)}(h)T_{4-h})/K_T,\\
 \operatorname{Tr}(L_U B_s L_U B_{T-s})/Z_T^x
    &=\operatorname{Tr}(E_{\mathcal V(x,y)}(h)T_{4-h})/K_T .
 \end{split}                                                       \tag{LNC5}
\]
两只小框先在横向各留正隙，以 [LPT17](Point.md) 前的时间错开法，有限网先得普通时间每点 \(E_b(x)E_b(y)\)。沿网加密得交型域，再缩宽按型域上升取型闭包。此处升域的热步强收敛可由预解式最小化直接看出。预解向量在型范数下即投到相应子空间，正时热步用预解式多项式一致逼近，常数项取零。满圈的迹用最小最大值和原热尾。两横隙均为正，故两份弱极限可配迹。

**投影性。** 在 LNC5 令 \(s\downarrow0\)。若非负 \(v\in\mathcal V_b(y)\)，则 \(v\wedge X_s v\in \mathcal V(x,y)\)，且
\[
       \|v-v\wedge X_s v\|_{\rm form}
                        \le\|v-X_s v\|_{\rm form}\to0.              \tag{LNC6}
\]
用 [MQR7](../physical-marquetry270/README.md) 和正负部分。故对 \(\mathcal V(y)\) 的每个向量，到相应交域的型距离都趋零。交域始终包含在 \(\mathcal V(y)\) 中，预解式及热步仍收敛，如满长再用逐根逼近。左边趋 \(\operatorname{Tr}(L_U^2 B_T)/Z_T^x\)，与第一式相等。由 \(L_U(I-L_U)\ge0\) 及热迹忠实性，
\[
                 \boxed{\quad L_U^2=L_U.\quad}                    \tag{LNC7}
\]
按支集投影和 \(B_b\to I\) 的强收敛，LNC1 的弱极限也为强极限。对非负 \(v\)，用 \(0\le D_b[U]v\le B_bv\) 得 \(\|D_b[U]v\|^2\le\langle D_b[U]v,B_bv\rangle\)。实向量按正负部分处理。

## 2　覆盖、换位与两种斜率

对相接而内部不交的两窗 \(U,V\)，长度 \(h,k>0\)，\(h+k\le4\)，有
\[
               L_{U\cup V}=L_U L_V.                               \tag{LNC8}
\]
由包含，一方向为支集包含。另一方向在相距 \(s>0\) 的两位置分别加密。照 LNC5 用正空程，公共端点可先删去一个很小的时间余量，后令其趋零。普通时间端是两只限制热步相乘再走 \(4-h-k\)，无公共时间段。这里给出无余量时的细节。在两横段各留正隙、时间网尚有限时，重合端点用 LPT17 前的错开法给两只对易支集投影的积。随后各段加密，因两段正长，可各断成两半，用原热核支配或热尾过迹。具体地，有正长 \(l\) 的网乘积 \(C_n\) 满足 \(0\le C_n\le T_l\)，在相同嵌套网下核单减，按 \(T_l^2\) 逐点平方可积得二范收敛。升域及 \(s\downarrow0\) 时自伴正时热步在二范也收敛，由逐根上界、下界及强收敛。送 \(s\downarrow0\) 后普通时间两因子恰同域，得第一式 LNC5 对 \(U\cup V\) 的迹。在横读则为 \(L_U L_V\) 配 \(B_T\)，由包含和迹忠实即得 LNC8。通过分割，任意首尾衔接的有限覆盖亦可乘，整圈之积为 \(J\)。

令 \(F=I\) 或 \(R\)，两轴同时选。把 LNC4 的域与 \(\operatorname{ran}F_T\) 相交。可在取闭包前加入此限制，因为 \(F_T\) 是保持各域的型正交投影。LNC5 的分子同时加入 \(F_4,F_T\) 依旧成立，理由是 [SH4](../physical-canopy268/Column.md) 的首部实现可放在有限时间网与有限横框的共同空处。两轴先压固定正隙，再加密。所有运动中的 \(F\) 与插入和热步对易。

写
\[
 \mathcal U_0=\operatorname{Dom}\sqrt{H_T}\cap\operatorname{ran}(F_T P_T^0),\
 \mathcal U_y=\mathcal V(y)\cap\operatorname{ran}F_T,\
 \mathcal U_{xy}=\mathcal V(x,y)\cap\operatorname{ran}F_T.
                                                                    \tag{LNC9}
\]
普通时间长 \(4\)，取 \(0<h\le4\)，\(s=x-y\bmod T\in(0,T)\)。定义
\[
 d(\mathcal A,\mathcal C;h)
 =\frac{\operatorname{Tr}E_{\mathcal A}(4)
   -\operatorname{Tr}(E_{\mathcal C}(h)E_{\mathcal A}(4-h))}{K_T}.
\]
有
\[
\begin{split}
 d(\mathcal U_0,\mathcal U_x;h)
    &=\frac{\operatorname{Tr}F_4(P_4^0-L_U) B_T}{Z_T^x},\\
 d(\mathcal U_y,\mathcal U_{xy};h)
    &=\frac{\operatorname{Tr}F_4(I-L_U)B_s J B_{T-s}}{Z_T^x}.
\end{split}                                                        \tag{LNC10}
\]
第一式因 \(\mathcal U_0\) 约化原热步和各限制成立。第二式在 \(y\) 加密整圈、\(x\) 仅加密一窗，两域有嵌套关系。对有限网同时给两侧读数，在重叠时刻取两投影乘积，再加密、缩宽，用与 LNC5–8 相同的极限。\(h=4\) 按闭包约定。

三域 Hilbert 闭包相同。前二者按 LNR8 直接成立。第三者还可将 LNC10 第二式送 \(h\downarrow0\)。由 LNC3 和 \(J\le P_4^0\) 以及 \(P_4^0\) 与 \(B_s\) 对易，右边趋零。左边趋到第二域热迹减其在第三闭包上的压缩迹，给闭包相等。

**斜率检验。** 对 LNC10 的任一行，记其中所比较的域为 \(\mathcal C\subset\mathcal A\)。有严格二分
\[
 \begin{cases}
 d(h)=0\text{ 对所有 }h,&\mathcal C=\mathcal A,\\
 d(4)>0,\quad d(h)/h\to+\infty,&\mathcal C\ne\mathcal A .
 \end{cases}                                                       \tag{LNC11}
\]
后一种情形，\(\mathcal A\) 的至少一个归一热本征向量 \(f\) 不在 \(\mathcal C\)。否则它们按型范数稠密而 \(\mathcal C\) 型闭。令 \(H_{\mathcal A}f=ef\)，\(\mu_f\) 为 \(H_{\mathcal C}\) 的 \(f\) 谱测度。它的一阶矩无限。此项给
\[
 e^{(4-h)(-e)}
 \left[\int (1-e^{-h\lambda})\,d\mu_f(\lambda)
                              -(1-e^{-he})\right]/h\ \to\infty .
\]
其余各项可有负号，**不可逐项舍去**。它们的总负部最多为
\(\sum_r e_r e^{-(4-h)e_r}\)，在 \(h\le2\) 一致有限。严格 \(d(4)>0\) 由限制型最小最大值。若全谱依重数相同，逐能层从最低层起按 Rayleigh 等号把每层全部收入较小域，矛盾。

特别在 \(F=I\)，第一行有界下斜率等价于 \(J=P_4^0\)。第二行对一个固定 \(0<s<T\) 有界下斜率等价于 \(J\) 在每个热理想上取常数零或一。确实 \(h=4\) 时差迹为在 \(J\) 和其补上配对两段正热核的积分。只要同一理想内两侧均有正测度，此项严格正。故也不需要对所有相对位置求和。取 \(F=R\) 时同样在 \(R\) 未杀的理想上读。按 [LZG8](../physical-lozenge265/README.md)，\(R\) 在这只理想保留正的首列对角量。若 \(J\) 在其中非平凡且与 \(R\) 对易，则 \(J\xi_j\) 及 \((1-J)\xi_j\) 各有非零的本理想 \(R\) 像，夹一段严格正核后与另一侧的回程配对严格正。核序确保其余理想不抵消。

## 3　开洞的反方向

有正的两边留段 \(p,q\)，则
\[
  \left\| E_{\mathcal C}(p)
       (E_{\mathcal A}(h)-E_{\mathcal C}(h)) E_{\mathcal C}(q)
                                                  \right\|_1=o(h).
                                                                    \tag{LNC12}
\]
下标一为迹范数。对 \(\mathcal C\) 的两只本征列，除以 \(h\) 后的矩阵元因两型一致趋零。对任意非负自伴生成元，\((1-e^{-hH})/h\le H\) 按型成立。故对能量 \(\lambda_j,\lambda_k\) 的矩阵元，含两边留段在内受 \(2e^{-p\lambda_j-q\lambda_k}\sqrt{\lambda_j\lambda_k}\) 控制，总和有限。逐项秩一展开即可。LNC11 问在完全放松的区间内加一小段限制，LNC12 问在已限制区间内部开一小段洞。两个方向不能互换。

## 4　可精确对照的两个方向

在单位圆取 \(H=-\partial^2/\pi^2\)，令大域是周期 \(H^1\)，小域增加一点为零的条件。它们的二范闭包相同，小域热步就是开区间的 Dirichlet 热步。大域常数列在小域单位正弦 \(n\) 上的投影平方为奇数 \(n\) 时 \(8/(\pi^2n^2)\)，偶数时零。故这列的损失为
\[
           \frac{8}{\pi^2}\sum_{n\ {\rm odd}}
                             (1-e^{-hn^2})/n^2\asymp\sqrt h .
                                                                    \tag{LNC13}
\]
在 \(n\asymp h^{-1/2}\) 取下端，在两侧分别以 \(h,1/n^2\) 取上端。其它列的负部合计为 \(O(h)\)。反向在小域的首列 \(\sqrt2\sin(\pi x)\) 上，周期常数投影平方为 \(8/\pi^2\)，单位余弦 \(2k\pi\) 上为 \(16/(\pi^2(4k^2-1)^2)\)，正弦为零。加权能量为一，正与小域能量相等，故开洞差商趋零。[程序](slope_check.py) 用显式尾界核这两个相反的差商。此例检验型限制的限序，未给出原四维上的非平凡 \(J\)。
