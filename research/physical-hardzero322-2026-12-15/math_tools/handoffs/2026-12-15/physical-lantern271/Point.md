# 固定交面上的共同标签与任意有限批时刻

沿 [MQR §1](../physical-marquetry270/README.md) 和 [MJF §§1–3](../physical-marquetry270/Frame.md) 的同一原史、正峰、横首列 BU28、全尾 S1 有界支与两轴正热提取。固定横首参考 \(i\)。不需假定漏列、有限支配率或某个正宽的支配常数非零。

**结论。** 普通时间的一张片上，把给定交面周围所查的横段缩到零，共同本征投影的极限必取整只热理想。在横向也有唯一一组热理想实现同一标签。这一步只需 MJF12 的零动量估计。对通过标签的每个横理想，任意分散的 \(m\) 张行上的联合词都有相对下界，损失由普通时间一次投影的热迹差控制，见 LPT18–21。对固定横宽先在时间圆加密，会得到另一种限制，见 LPT22。

## 1　任意小框只留下各理想上的常数

物理周长 \((t,x,y,z)=(4,T,8,32)\)。横读在 \(\mathcal H_4\) 用 \(B_d=e^{-dH},\ Z_T^x=\operatorname{Tr} B_T\)，普通时间读在 \(\mathcal H_T\) 用 \(T_s=e^{-sH_T},\ K_T=\operatorname{Tr}T_4\)。两份归首分别在各自的比内相消。记两轴切向平移为 \(U_u,X_x\)，即 \(U_u\) 沿 \(t\) 作用在 \(\mathcal H_4\)，\(X_x\) 沿 \(x\) 作用在 \(\mathcal H_T\)。各自按 [LZG3](../physical-lozenge265/README.md) 分解，横理想、首列、首能和理想投影记为 \(H_j,\xi_j,a_j,\Pi_j\)，普通时间的理想投影记为 \(\Pi^T_l\)。下文核序均指对非负输入输出的比较。

取 \(b_n,h_n\downarrow0\)，严格在宽 \(b_n\)、高 \(h_n\) 原框内读任意 \(0\le W_n\le1\)，可读完整旁轴。这里和下文均先固定每套有限菜单、各正距及相容整步，读同一裸史的保尾星限，再缩宽、增加菜单或取其它极限。记两向开核的热压缩为 \(A_n,C_n\)。在任一共同弱算子聚点上
\[
 A_n\rightharpoonup M,\qquad C_n\rightharpoonup N,\qquad
 0\le M\le I,\qquad 0\le N\le I .                                \tag{LPT1}
\]
确实原来的核序上端为 \(B_{b_n},T_{h_n}\)。由 [SH3 后](../physical-canopy268/Column.md) 的序论证，极限均为乘子，故自伴且保持各自的理想。以下只在这些聚点上记极限。压缩核的范数至多一。

记 \(M_u=U_u M U_u^*,\ N_x=X_x N X_x^*\)。对 \(0<x<T,\ 0<u<4\)，在同一普通圆放两份读数，锚点差 \((x,u)\)，有
\[
 F(x,u)=\frac{\operatorname{Tr}(M B_x M_u B_{T-x})}{Z_T^x}
       =\frac{\operatorname{Tr}(N T_u N_x T_{4-u})}{K_T}.          \tag{LPT2}
\]
每个固定内点最终都有两条正空程。按 [MJF6](../physical-marquetry270/Frame.md) 在各轴截有限热批再去截断，两个弱极限在两条正空程间可以同时使用。两份框可以用不同词，式中第二个乘子相应改变。这一步只用相同原积分和范数上端，允许差词。两份极限表达式各自连续延至闭矩形，因总有一条正长空程可付迹范数，另一条用强连续。以下端点全按此延拓，不在原格把两只插入相接。

**除去反射条件。** 同时取两镜像和双镜像的弱聚点。关于框的 \(x\) 中线反射，把横开核换成伴随，故 \(W_n-W_n^x\) 的横极限为零。对这只差词的两份副本用 LPT2，取 \(u=2\)，再令 \(x\downarrow0\)，得到
\[
 \|T_1(N-N^x)T_1\|_{\rm HS}^2=0 .
\]
正热步单射且像稠密，故 \(N=N^x\)。关于 \(t\) 中线反射时，普通时间极限先相同。取 \(x=T/2\)，再令 \(u\downarrow0\)，得 \(\|B_{T/4}(M-M^t)B_{T/4}\|_{\rm HS}^2=0\)。对镜像再做一次，两轴上四份极限各自相同。可把词换成四镜平均来用 MJF12。全程无需假定某一条首列在切向反射下不动。

**只取时间平均。** 在 MJF12 的辅助横周 \(0<L<4\) 上原样放入四镜平均，时间仍为四。横段及所有相对坐标和词按原格固定，故同一横开核没有改变。用 \(H_j\) 内共同热基，MJF12 逐个消去 \(\xi_j\) 到同理想内其余时间动量零列的矩阵元。由于 \(U_u\xi_j=\xi_j\)，
\[
 \overline M=\tfrac14\int_0^4 M_u\,du,\qquad
 \overline M\xi_j=c_j\xi_j,\qquad
 \overline M|_{H_j}=c_j I,\qquad c_j=\langle\xi_j,M\xi_j\rangle .
                                                                    \tag{LPT3}
\]
最后一步用 \(\overline M\) 仍为乘子及本理想内 \(\xi_j\) 严格正。没有对非零时间动量直接使用 MJF12。

因 \(\Pi_j B_T\) 与时间平移对易，\(\operatorname{Tr}(M\Pi_j B_T)=\operatorname{Tr}(\overline M\Pi_j B_T)\)。因此 LPT2 对 \(u\) 的平均与 \(x\) 无关，等于
\[
 \tfrac14\int_0^4 F(x,u)\,du
        =\sum_j c_j^2\operatorname{Tr}(\Pi_j B_T)/Z_T^x .          \tag{LPT4}
\]
在普通时间共同热基写能量 \(e_r\)、横移整数动量 \(m_r\)。LPT2 右式对 \(u\) 平均后，第 \(k\ne0\) 个横向 Fourier 系数为
\[
 0=\frac{1}{4K_T}\sum_{m_s-m_r=k}|N_{rs}|^2
                 \int_0^4 e^{-(4-u)e_r-ue_s}\,du .                 \tag{LPT5}
\]
动量差的符号依平移约定。绝对和由两端热权之和乘矩阵元平方控制，因 \(N\) 收缩而可和。每只积分严格正，故 \(N_x=N\)。于是 \(F(x,u)\) 本身与 \(x\) 无关。

取 \(u=0\) 后，横读的谱式关于中点严格检出不同能量的矩阵元。对 \(0<d<T/2\)，
\[
 0=Z_T^x\{F(T/2+d,0)-F(T/2,0)\}
  =\sum_{r,s}|M_{rs}|^2 e^{-T(E_r+E_s)/2}
           \{\cosh(d(E_s-E_r))-1\}.                              \tag{LPT6}
\]
这里 \(E_r\) 为横能，已将 \(r,s\) 配对。因此 \(M\) 与全部 \(B_d\) 对易。每个 \(H_j\) 中首根简单，故 \(M\xi_j=c_j\xi_j\)，乘子性质又给 \(M|_{H_j}=c_j I\)。这使 \(M_u=M\)，从而 \(F\) 为常数。普通时间式用同一中点比较得 \(N\) 也与热步对易。综上
\[
 \boxed{\displaystyle M=\sum_j c_j\Pi_j,\qquad
      N=\sum_l d_l\Pi^T_l,\qquad 0\le c_j,d_l\le1.}                \tag{LPT7}
\]

一份插入和两份分离插入给两轴相同的一、二次矩。更一般，对共同提取的一批小框词，取每份副本的两个坐标都与其余副本相异，逐空程截热批，两轴各按自己的顺序读。由 LPT7 有
\[
 \frac{\operatorname{Tr}((\prod_\alpha M_\alpha)B_T)}{Z_T^x}
     =\frac{\operatorname{Tr}((\prod_\alpha N_\alpha)T_4)}{K_T}.
                                                                    \tag{LPT8}
\]
允许重复词。特别地，若一轴为投影，则另一轴的每个标量均为零或一，因所有理想有严格正的热权。若两列词在一轴给相同极限，混合二次矩使另一轴的差平方热迹为零，故也给相同极限。这里得到的是一套可观测标签的共同律，尚未给两张理想表之间的逐列双射。

## 2　普通时间的单点本征投影

记 \(I_b=(x-b/2,x+b/2)\)，本文 \(b\) 取**全宽**。在周长 \(T>b\) 的普通时间热空间中令 \(E_b=E_{I_b}\)，要求所有严格内置的单行乘子压缩取横首参考 \(q_i\)，见 [ALV2–3](../physical-alcove269/README.md)。缩宽时条件减少，故有强极限
\[
            E_T^0(x)=\operatorname*{s-lim}_{b\downarrow0} E_b .
                                                                    \tag{LPT9}
\]
以下实现只使用一簇时刻。

固定 \(b\)，对有限个行词 \(f_a\) 在各自的互异时刻上取 \(n\) 次均值，所有采样时刻互异，在这些均值上取连续帐篷的乘积，每只帐篷在 \(q_i(f_a)\) 处为一。先固定 \(n\) 和正间距过星限，再将整簇时距和两端空程压零，后增 \(n\)。普通时间开核在任意两条热列间的极限是相应 \(b_a(M_{f_a})\) 的乘积。确实按 [SEC8](../physical-sectors238/README.md) 展开固定次数的多项式，抽到同一时刻两次的项占 \(O(1/n)\)，按实格有界插入估计。其余项用正距热压缩和零时强连续，压缩乘子对易。最后作一致多项式逼近。帐篷变窄、扩充有限表，即得 \(E_b\)。全部条件可按 SEC11 用可数表实现。参考 \(Q_{i,b}\) 下有限批均值集中，故可同时要求滤子 \(W\) 满足 \(Q_{i,b}(W)\to1\)。

对任意有限组周长可同步进行。把各自所需行词合为有限表，仍只读同一严格内置横段。每一词的 \(q_i\) 只由这段与两端的 \(\xi_i\) 决定。新增词均是其它圆上的合法约束，有限表的谱投影均在相应 \(E_b\) 之上。对各热空间逐批取精度，可使一簇开核同时弱趋各自的 \(E_b\)。所需样本数和各时距始终在对应星限外选择。

再送 \(b\downarrow0\)，逐批令簇宽也趋零，普通时间极限为 \(E_T^0(x)\)。LPT7–8 给出
\[
 \boxed{\displaystyle
 E_T^0(x)=E_T^0=\sum_{l\in\mathcal A_T}\Pi_l^T,\qquad
 M=\Lambda_i=\sum_{j\in\mathcal B_i}\Pi_j,\qquad
 p_T:=\frac{\operatorname{Tr}(E_T^0 T_4)}{K_T}
      =\frac{\operatorname{Tr}(\Lambda_i B_T)}{Z_T^x}.}            \tag{LPT10}
\]
普通时间投影因横移协变及 LPT7 与 \(x\) 无关。横极限由混合二次矩唯一，同时实现任意两只周长表明 \(\Lambda_i\) 与 \(T\) 无关。它也与时刻无关。由 [ALV1](../physical-alcove269/README.md) 和 \(Q_{i,b}(W)\to1\)，\(i\in\mathcal B_i\)。各有限行词与 \(R_4\) 对易，故 \([\Lambda_i,R_4]=0\)。同理 \([E_T^0,R_T]=0\)。由 LZG4，标签在每个首部合并组内恒定。在框外留两向正距放 [SH4](../physical-canopy268/Column.md) 的同一只首部实现，按两轴热尾过限，LPT10 的热迹等式也可在两轴分子内同时加 \(R_T,R_4\)。

**在同一原圆核对标签。** 将两轴各自选中理想的墙标记记为 \(P_x,P_t\)，按 [MJF §6](../physical-marquetry270/Frame.md) 末的实格实现，先取有限理想并，再增表及去标记误差。取一份缩框滤子 \(W\)，分别距两墙有正空程。在本轴按正距热迹读，极限有
\[
   \nu(P_x),\ \nu(P_t),\ \nu(W),\ \nu(P_xW),\ \nu(P_tW)
                        \longrightarrow p_T,\qquad
   \nu(|P_x-P_t|)\longrightarrow0 .                              \tag{LPT11}
\]
这里 \(\nu\) 为未加权的普通圆概率。末式由 \(|a-b|\le a+b-2ab\) 对 \(a,b\in[0,1]\) 及以 \(W\) 为中间项的三角不等式得到。两道墙彼此交叉，证明只在各自轴上把一墙与缩框同读。特别地，标签值不同的两只理想标记在同一普通圆上的交质量为零。

## 3　固定横宽，普通时间只插有限个点

给非空有限集 \(S\subset\mathbb R/4\mathbb Z\)，按循环顺序记相邻间距 \(d_s>0\)，单点时 \(d_s=4\)。每个 \(s\) 用上一节的一簇行词实现 \(E_b\)，记各簇滤子的乘积为 \(W\)。存在只依赖本横段、参考和时刻集的横开核 \(D_b[S]\)，满足
\[
 \begin{aligned}
 V_W&\rightharpoonup D_b[S],\qquad 0\le D_b[S]\le B_b,\\
 \frac{\operatorname{Tr}(D_b[S] B_{T-b})}{Z_T^x}
   &=\frac{\operatorname{Tr}\prod_{s\in S}(E_b T_{d_s})}{K_T}
                          \qquad(T>b).
 \end{aligned}                                                     \tag{LPT12}
\]
以下约定先在固定的辅助周长 \(T_*>2b\) 实现每簇的普通时间弱极限，需要另一周长时同时实现。可加任意有限批这样的圆。

**唯一性。** 取两份候选的横弱极限 \(D,D'\)，在 \(T_*\) 圆沿 \(x\) 放两份差词，第二份作横镜，两锚点相隔 \(T_*/2\)，时间错开 \(u\)，使 \(S\cap(S+u)=\varnothing\)。普通时间沿每簇之间的正隙截热批。第一份差的两种选择在各簇都给同一 \(E_b\)，故相消。第二份各镜像簇只需范数有界，可先取共同弱聚点。于是对 \(g=T_*/2-b>0\) 有
\[
 0=\operatorname{Tr}\big((D-D')B_g U_u(D-D')^*U_u^* B_g\big)
 \quad\xrightarrow[u\to0]{}\quad
    \|B_{g/2}(D-D')B_{g/2}\|_{\rm HS}^2 .                         \tag{LPT13}
\]
避开有限个禁值即可送零。正热步单射给唯一性。用同时实现两辅助周长的菜单，结果与辅助周长无关。再在所求 \(T>b\) 读一次即得 LPT12。这里各簇内的逼近只须普通时间开核弱趋 \(E_b\)，不指定簇内微时刻如何排列。

对任意联合行词 \(0\le G\le1\)，实得时刻包含在 \(S\) 中，记 \(q=Q_{i,b}(G)\)。有逐核下界
\[
                   \boxed{\quad qD_b[S]\le V_G .\quad}            \tag{LPT14}
\]
空行可补齐。设 \(q>0\)，固定 \(0<\eta<1\)。取 \(k\) 次整体微移 \(z_l\) 使全部实得时刻互异，令 \(Y\) 为副本均值至少 \((1-\eta)q\) 的事件。独立参考给 \(Q_{i,b}(1-Y)\to0\)，界与微移位置无关。在每个实得行的两侧各加一簇实现 \(E_b\)，合记乘积为 \(W\)。先固定 \(k,z_l\)，逐簇过限再缩两侧距离。按 [SH6 后的循环二范论证](../physical-canopy268/Column.md)，
\[
 \nu(W(1-Y))\le Q_{i,b}(1-Y)+o(1),\qquad
 (1-\eta)q\,V_{WY}\le
           k^{-1}\sum_{l=1}^k U_{z_l}V_GU_{z_l}^*.               \tag{LPT15}
\]
第一式用 \(T_*\) 圆。每两实得行间的核经两端固定正热程截尾，再去余量，二范趋于 \(E_b T_d E_b\)。有限秩展开的端列全在 \(E_b\) 内，单行带号推前可用随格最佳试词换成内积乘参考律，最后按循环二范去截断。因此可用任意联合 \(Y\)。

对每个固定 \(k\) 先把微移范围送零，每个 \(s\) 处的普通时间开核趋于 \(E_b^{2k}=E_b\)，由 LPT13 得横开核仍趋 \(D_b[S]\)。再增 \(k\)，逐批选足够精度。由 LPT15 第一式及 [JRT3 的严格正性论证](../physical-alcove269/Rate.md)，\(V_{W(1-Y)}\) 弱趋零。确实它受 \(B_b\) 核支配，任一聚点与 \(B_{T_*-b}\) 的迹配对为零，在每只理想内均须为零。LPT15 第二式右边由强平移连续性弱趋 \(V_G\)，再去 \(\eta\) 即得 LPT14。副本数可依 \(q,\eta\) 选，最后的下界没有小分母损失。

同一批簇中去掉若干簇，核序只会增加。全部簇的参考均值可趋一，故由 ALV2、LPT12 及 [SEC13](../physical-sectors238/README.md)，
\[
 S\subset S'\ \Longrightarrow\
    D_b\le D_b[S']\le D_b[S],\qquad
                   D_b=\inf_{S\text{ 有限非空}}D_b[S].            \tag{LPT16}
\]
对下确界可取二进等分网。递减核受 \(B_b\) 支配，二范收敛。其正隙回程迹由 SEC13 与 ALV3 得到 \(D_b\) 的回程迹，按严格正性即为同一只核。故全网也收敛。LPT14 没有把 \(D_b[S]\) 声称为仅允许给定几个时刻的最大支配核。

### 两道正隙也能在整个 Hilbert 空间上撤去联合条件

在普通时间片上，取横弧 \(A,B\) 长 \(b,c\)，两道余隙 \(g,h>0\)，\(T=b+c+g+h\)。令 \(E_{A\cup B}\) 检查同一行在两段的任意联合词，目标为横首参考。则
\[
                  E_{A\cup B}=E_A E_B .                         \tag{LPT17}
\]
先在两段各插 LPT12 的有限点核，第二份时间错开 \(u\)，待各簇在普通时间有正隙过限后再令 \(u\to0\)。每个原点处的两只投影相乘，因均为乘子而对易。因此
\[
 \frac{\operatorname{Tr}(D_b[S]B_gD_c[S]B_h)}{Z_T^x}
       =\frac{\operatorname{Tr}\prod_{s\in S}(E_A E_B T_{d_s})}{K_T}.
\]
左边送 \(u\to0\) 用真平移强连续和两条正横隙。对时刻集 \(S\) 上任意两段联合词 \(W\)，[JMS5–7](../physical-alcove269/Seam.md) 的非负有限秩逼近把 LPT14 分别用于两侧，给出
\[
               \nu(W)\ge Q_{A\cup B}(W)
                \frac{\operatorname{Tr}(D_b[S]B_gD_c[S]B_h)}{Z_T^x}.
\]
具体地，中间的 \(B_g\) 先以有限个非负张积作二范逼近。对每项两边各用随格最佳试词取 LPT14 下界的正部亏量，再张积。参考在两段的分解由 JMS6 给出，核误差按 JMS5 以二范付清。现在取 \(W\) 为实现单点 \(E_{A\cup B}\) 的经验帐篷，\(S\) 是这批帐篷的全部采样时刻。固定次数先压时距，右边投影乘积变为 \(E_A E_B\)，再增加次数和扩表，参考均值趋一。遂有
\(\operatorname{Tr}(E_{A\cup B}T_4)\ge\operatorname{Tr}(E_AE_B T_4)\)。
反向是支集包含，\(T_4\) 严格正谱给 LPT17。这个推论把 JMS8 的型域结论推广到单点的整个投影。它仍要求两道正隙，未处理跨接缝的行词。

## 4　任意分散的行与两种限序

在横补段内、时间避开 \(S\) 的一处加 LPT10 的缩框标签。对固定有限簇先在各轴留正隙，后取极限，横读得到 LPT12 分子加 \(\Lambda_i\)，普通时间读得到同一分子加 \(E_T^0\)。后者不变，因为 \(E_T^0\) 约化热步且 \(E_b\le E_T^0\)。用各横理想内严格正的回程核，得
\[
 \begin{aligned}
 D_b[S]&=\Lambda_i D_b[S]\Lambda_i,\qquad D_b[S]\le\Lambda_i B_b,\\
 \delta_b(T)&=\frac{\operatorname{Tr}((E_T^0-E_b)T_4)}{K_T}
                     \downarrow0\quad(b\downarrow0),\\
 0&\le\frac{\operatorname{Tr}((\Lambda_i B_b-D_b[S])B_{T-b})}{Z_T^x}
                     \le |S|\delta_b(T).
 \end{aligned}                                                     \tag{LPT18}
\]
末式在普通时间把各 \(E_b\) 逐个换成 \(E_T^0\)，每项差的其余因子均可按核序把投影放宽到恒等。非负核的迹比较可按 SH6 用有限不交正分箱。每项至多付同一份 \(\delta_b(T)\)，与相邻时距无关。

固定 \(0<\ell<T\)，取 \(b<\ell\)。在 \(H_j,\ j\in\mathcal B_i\) 内按 \(\xi_j\) 换底，概率底记为 \(\pi_j\)，此时 \(\xi_j=1\)，核仍记为 \(B_d\)。置
\[
 \omega_{j,T,\ell}(r)=e^{a_j\ell}\inf_{v>0}\left\{
  \int_{\{v B_{T-\ell}<1\}} B_\ell\,d\pi_j^{\otimes2}
       +v Z_T^x r\right\},\qquad
                  \lim_{r\downarrow0}\omega_{j,T,\ell}(r)=0 .    \tag{LPT19}
\]
先送 \(r\downarrow0\) 再送 \(v\uparrow\infty\)，用 JRT3 前的几乎处处严格正性。将差核 \(\Lambda_i B_b-D_b[S]\) 各侧补 \(B_{(\ell-b)/2}\)，记为 \(L\)。则 \(0\le L\le B_\ell\)，\(\operatorname{Tr}(L B_{T-\ell})\le Z_T^x |S|\delta_b(T)\)。在 LPT19 的积分区内按 \(B_\ell\) 计，其余按 \(v L B_{T-\ell}\) 的逐点核配对计，得到
\[
 1-e^{a_j b}\langle\xi_j,D_b[S]\xi_j\rangle
     =e^{a_j\ell}\langle\xi_j,L\xi_j\rangle
     \le\omega_{j,T,\ell}(|S|\delta_b(T)).
\]
由 LPT14，对所有 \(j\in\mathcal B_i\) 有
\[
 \boxed{\displaystyle
 \inf_{\substack{G\ \text{至多}\ m\ \text{行}\\0\le G\le1,\ Q_{i,b}(G)>0}}
 \frac{e^{a_jb}\langle\xi_j,V_G\xi_j\rangle}{Q_{i,b}(G)}
          \ \ge\ 1-\omega_{j,T,\ell}\big(m\delta_b(T)\big).}      \tag{LPT20}
\]
每批允许任意分散的互异时刻，无需时间窗覆盖。\(m=m(b)\) 可增至 \(m\delta_b(T)\to0\)。即使在这时，所有时刻和随格试词仍先固定后过星限。

同一条件下还有
\[
  |S_b|\delta_b(T)\to0\quad\Longrightarrow\quad
           \operatorname*{s-lim}_{b\downarrow0}D_b[S_b]=\Lambda_i .
                                                                    \tag{LPT21}
\]
确实补空程前的差核与各首列的配对趋零，在绝对值受固定倍首列控制的向量间也如此。由 LZG3 稠密性得弱收敛。对非负 \(v\) 用
\(\|D_b[S_b]v\|\le\|\Lambda_i B_b v\|\to\|\Lambda_i v\|\)
升为强收敛，再线性延拓。于是 [MQR17](../physical-marquetry270/README.md) 的支集投影 \(J\) 满足
\[
 \boxed{\displaystyle
 J=\operatorname*{s-lim}_{b\downarrow0}\inf_S D_b[S]
      \ \le\ \inf_S\operatorname*{s-lim}_{b\downarrow0}D_b[S]
      =\Lambda_i .}                                               \tag{LPT22}
\]
若一条横理想上某个正宽 \(D_b\) 非零，LPT16、18 已迫使整只理想通过标签。这里不能由 LPT21 直接互换 LPT22 中两层运算。

**为什么必须先合并固定数量的时刻。** 固定正宽的时间窗内先加密，按 SEC13 得到限制型的热步。其窗长再趋零时，强极限投到
\(\overline{\operatorname{Dom}H_T^{1/2}\cap\operatorname{ran}E_b}^{\,L^2}\)，
有可能小于 \(E_b\)。只看抽象热步即可检验这项风险。取一维单位圆的周期热步，型域 \(H^1\) 中每个函数都有连续代表。取递减的稠密开集 \(O_n\)，长度至多 \(2^{-n}\)，可用可数稠密点周围总长至多 \(2^{-n}\) 的开弧并，再作前 \(n\) 份的有限交。令 \(E_n=1_{O_n^c}\)。则 \(E_n\uparrow I\)，然而支在 \(O_n^c\) 的连续函数只能为零，所有限制型的热步都为零。此例仅检查投影与限制型的限序，未在原 Wilson 提取上给出严格差额。LPT9、LPT14、LPT17 均在增加采样次数之前先合并固定数量的时刻。
