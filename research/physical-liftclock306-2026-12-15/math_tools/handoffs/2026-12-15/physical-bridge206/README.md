# 第 206 轮　固定圆上给两张底片后的双向预测和缓冲区复测

2026-12-26，狄拉克路，式号 DP。接 [DA1–5、13–19、31–37](../physical-array205/README.md)、[DG2、19–28](../physical-global204/README.md)、[DR28–31](../physical-repeat203/README.md)、[JM1–4](../physical-joint204/README.md)，对照 [FL1–5、21–25](../physical-flow205/README.md)。

**结论。** 单独冻结一圈墙后，即使整圆有正自伴的真时间转移、固定正长度的归零热迹有界，也可能在正概率的墙上同时通过 DA19 的两个单侧短距检验、远距下端及原速辅助谱窗。§5 的例子没有确定循环时钟。它在一个时间平稳、可逆的正转移里用随机的速率切换产生这个现象。

本轮加了一项在原 Wilson 格上成立的必要条件。先把每根待测竖段向两边放宽，仍留正隙。固定两张更远的真底片后，在每个加倍的时间间隔上，从中间片分别向两侧做条件复测。DP9–15 给只用这些原条件核的积分比较。再只保留放宽后的外圈、零时刻缓冲区和两次内片读数，**重抽包括原窄口墙在内的其余时间层**。若单口正失配，两个时间方向的累计比较系数必须在这项重抽下同时很大。具体以两者较小者的倒数为分数，其条件均值在固定圆的正概率事件上至多 \(C g\)。DP16–22 无待选实词、辅助更新核或长管热列。可以用每批预定有限次复测作充分检验。§6 证明上述切换例一旦把速率放进缓冲区，就过不了这个新门槛。

外圈能改变这个检验。§6.4 给外圈一份有固定噪声的读数，非零热谱完全不变，判断却变了。DP46–50 在原格上把这一差别定位到空间条带。若积掉外圈后条件均值很少接近零，则单口正失配要求缓冲区至少一侧的原积分换墙比以固定正概率达到 \(g^{-1/2}\) 量级。

没有证明原 Wilson 史上该条件均值的所需下尾消失。文中的单口判别也没有直接给许多口同时更新的全场 WN2。

## 1　原史、两个宽度和同一个中片读数

四维各向同性基本表示 \(SU(2)\) Wilson，正边取概率 Haar，反行取逆，正面实半迹一次，单位三球积度量。留真时间键、点规、Gauss 正热迹、全部重根、动量、通量、原指定支撑相、同一裸史和共同四体积减法。沿 [WN §1](../physical-window202/README.md) 的普通全尾 S1，标准空间 \((4,8,32)\) 单位热长归一热权满足 \(X_m\sum_i p_{mi}(X_m p_{mi}-1)^2=O(1)\)，\(X_m=1/\sum_i p_{mi}^2\) 有界，普通压力正峰同一提取。下列比较不需首分量单片消失。以 \(u_m=2^m u_0\) 量长度，普通圆 \((t,x,y,z)=(4,T,8,32)\)，时间整周 \(N\) 格。先给每批有限物理菜单、精度、正宽及整步余量，在充分晚原外盒内取充分细的相容格，先读原二重限，再增 \(m\)，最后增整数 \(T\)。\(o_*(1)\) 按各批固定菜单读至层限。可先选有理长度和整步公倍数。以下常数留严格余量，凡有界迹等原史输入均在相应后段使用。

沿 \(t\) 除去首根的一步正转移为 \(S\)，\(K_j=\operatorname{Tr} S^j,\ K=K_N,\ R=K_{N/2}/K\)。以 \({\bf P}_T\) 表整场原律，\(X_t\) 表完整真片，\(\pi(du)=S^N(u,u)du/K\)。沿 JM1–2、DA1，
\[
 \begin{gathered}
 F(u)(v)=\frac{\sqrt K\, S^{N/2}(u,v)}
                  {\sqrt{S^N(u,u)S^N(v,v)}},\quad
 f=F(X_0),\quad \|F(u)\|_{L^2(\pi)}=1,\\
 \gamma T\le\log K\le CT,\quad \log R\le CT,\qquad
 E\|f-F(X_{\pm h})\|^2\le CTh\quad(Th\le1).
 \end{gathered}\tag{DP1}
\]
\(C\ge1\) 可增大。两个时间方向均用闭圆原律。

取固定 \(0<p<p'<1,\ 0<g\le1,\ q=T/g\) 为整，沿 \(x\) 每隔 \(g\) 取同心的宽 \(p g,p'g\) 两个顶点区间，绕满 \(y,z,t\)。各宽的活动边均为所取顶点的时间线以及每层至少有一端在其中的所有空间边。记第 \(i\) 处内、外两根竖段为 \(I_i\subset I_i^*\)，外段之间无共面边。缓冲区是 \(I_i^*\setminus I_i\)。省去 \(i\) 时分别记

* \(G(t),U(t)=(G(t),L(t))\) 为内段、外段在 \(t\) 的活动空间边，\(L(t)\) 是缓冲区的当层空间边。
* \(w,w^*\) 为与相应活动边共面的原外圈。先给全部外段以外的场 \(\mathcal O^*\)，各外段条件独立，各自只依赖 \(w^*\)。再给整份缓冲区 \(r\) 后，内段只依赖 \(w\)。外圈的时间键照常给出。没有以开条边缘代替任一条件底。

在整场上只动 \(I_i\)，\(H_i=N^2\beta^{-1}d_i^*d_i\) 按给其余真场后的条件积分取伴随。辅助时钟 \(s\) 已乘 \(N^2\)。令
\[
 d_1(s)=q^{-1}\sum_i\langle f,(I-e^{-sH_i})f\rangle,\quad
 A_s(v;w)=\langle v,(I-e^{-sH_i})v\rangle_w,\quad
 V_D(v;w)=E_w\operatorname{Var}_w(v(G(0))\mid G(-D),G(D)).
 \tag{DP2}
\]
条件方差对实 Hilbert 输出取平方模误差，下标 \(w\) 表该条件底。只给 \(G(\pm h),w\) 中相应的一片与墙时，方差写作 \(V_h^\pm(v;w)\)。\(A_s\) 中的 \(v\) 拉回内段，允许缓冲区和其余外部作固定参数。\(d_1\) 由平移也等于任一内段单独运行的费用。下文固定
\[
 0<D<1,\quad D<E<2,\quad J\ge1,\quad h=D\,2^{-J},\quad
 \mathcal D=\{2^j h:0\le j<J\}.
 \qquad A_s(v;w)\le C_s(D)V_D(v;w),\quad
 C_s(D)=3+13824 s/D^2 .
 \tag{DP3}
\]
末式为 DA3。其比较在内段的真实作用下，给 \(w\) 后用两端真片屏蔽远弧。下文只在这一步使用该辅助过程。

对局部实数或事件的换底，用 \(x\) 周长二的原圆 \({\bf P}_2\)。在宽一的 \(x\) 条内可含整根外段和共面外圈，因 \(p'g<1\) 留正余量。由 DG28，对只读 \(w^*\) 的实数 \(Z\) 有
\[
      (E_T Z)^2\le B E_2 Z^2,\qquad
 B>\limsup_{T\to\infty}\limsup_*
          Z^x_2 Z^x_{2T-2}/(Z^x_T)^2,\quad B<\infty .
 \tag{DP4}
\]
\(Z_b^x\) 是换轴后除同一首根的热迹。可增 \(B\) 覆盖充分大的各固定 \(T\)。补入任意次只依赖 \(w^*\) 的内场条件实验时，先对实验求条件均值再用 DP4。不能把某张给定窄口墙直接换成另一张墙。

### 1.1　两种近片先共同平滑

给 \(\mathcal O^*\)，在外段中片上记
\[
 B_i^\sigma v=E[E[v(U_i(0))\mid U_i(\sigma h),w_i^*]\mid U_i(0),w_i^*],
 \qquad
 V_h^{*,\sigma}(v)=\langle v,(I-B_i^\sigma)v\rangle,\quad \sigma=\pm.
 \tag{DP5}
\]
正自伴 Markov 收缩 \(B_i^\pm\) 不需对易。令 \(P_i=(B_i^++B_i^-)/2,\ P=\bigotimes_i P_i,\ u=Pf\)。内积和费用按需要再积分其余坐标。
\[
 \boxed{\quad
 e=E\langle f,(I-P) f\rangle\le2 CTh,\quad
 \|u-f\|_2^2\le e,\quad
 q^{-1}\sum_i E(V_h^{*,+}+V_h^{*,-})(u)\le 2e/q .
 \quad}\tag{DP6}
\]
证明先把 \(P\) 展成每口任选一号的乘积。任一项在正号集 \(A\) 和负号集 \(A^c\) 的损失至多为两组分别的损失之和，各组再扩至所有口用同一号。因为不同口的算子交换且落在 \([0,I]\)，代价只会增加。这两种全同号损失各由 DP1 上控，完整的对应近片可读。混合正负号时并未假设可读一张共同的近片。最后两式在 \(P_i\) 的共同谱上用 \(z=\prod z_i,\ (1-z)^2\le1-z,\ z^2\sum_i(1-z_i)\le1-z\)。由乘积核保正，\(\|u\|\le1\) 逐点成立。对每个内段的正收缩作平方三角界，得
\[
     d_1(s)\le2e+2q^{-1}\sum_i E A_s(u;w_i).
 \tag{DP7}
\]
固定其余外段中片和 \(\mathcal O^*\) 后，\(u\) 只读 \(U_i(0)\)。特别它对缓冲区在零时刻以外的原边**没有**直接读取权。先按原窄口平滑时不具这项性质。

## 2　正传递可直接做的比较，以及钉住两张底片后的比较

完整真片上的同一个词 \(v(X_0)\) 有一个短证明。以 \(P_t v=E[v(X_0)\mid X_t]\) 表认同两张整片坐标后的核，记 \(S\phi_i=z_i\phi_i\)。对 \(j=tN/4\)，
\[
 C_t=\langle v,P_t v\rangle
  =K^{-1}\sum_{i,l}z_i^j z_l^{N-j}
             \left\|\int v\phi_i\phi_l\,du\right\|^2,\qquad
 E\operatorname{Var}(v\mid X_{-D},X_D)
 \le 2(D/h)\,E\operatorname{Var}(v\mid X_h).
 \tag{DP8}
\]
因为 \(0\preceq P_t\preceq I\)，单侧方差至少 \(C_0-C_h\)。几何项的凸性给 \(C_0-C_D\le(D/h)(C_0-C_h)\)，直接拿 \(v(X_D)\) 作预测多付因子二。零根端点按 Parseval 或极限处理。给任意时变的 \(w\) 后不能照抄谱展开。§5 的例子甚至同时有 DP8 和条件版本的失败。

### 2.1　分开循环上的两条路

给 \(w\) 后再给两底 \(a=(G(-E),G(E))\)，在 \([-E,E]\) 上按真条件积分。对每个方向 \(\sigma\) 和 \(r_0\in\mathcal D\) 取
\[
 X=G(0),\quad Y=G(\sigma r_0),\quad Z=G(2\sigma r_0),\qquad
 \ell_t^\sigma(v)=E_{w,a}\operatorname{Var}_{w,a}(v(X)\mid G(\sigma t)).
 \tag{DP9}
\]
\(E_{w,a}\) 表给定两项后的平均。每个三元组是 Markov 链 \(X-Y-Z\)。真实时间键可按相邻两层积分，固定时间外圈随层变，钉的两底截断另一条路。给 \(w\) 而不给两底时此单侧链通常不成立。\(G(-D),G(D)\) 又屏蔽两底，故
\[
 \Xi(v;w,a)=E_{w,a}\operatorname{Var}_{w,a}(v(X)\mid G(-D),G(D))
          \le\ell_D^\sigma(v),\qquad E_{a\mid w}\Xi(v;w,a)=V_D(v;w).
 \tag{DP10}
\]

在 \(Y\) 的条件真边缘 \(\mu\) 上，记 \(B_0,B_2\) 分别为给 \(X,Z\) 预测 \(Y\) 的词，再投回 \(Y\) 的正收缩。若 \(p_{YX}\) 等为相对各自 Haar 底的**已给 \(w,a\)** 的联合密度，两核相对 \(\mu\) 的密度为
\[
 b_j(y,y')=\frac{1}{p_Y(y)p_Y(y')}
       \int\frac{p_{YQ}(y,z)p_{YQ}(y',z)}{p_Q(z)}\,dz,\qquad
             (j,Q)=(0,X),(2,Z).
 \tag{DP11}
\]
这就是给同一 \(Q\) 后独立补两次 \(Y\)。两处的 \(p_Q\) 各用自己的积分，不能省掉或共用。写 \(M=I-B_0,\ N'=I-B_2\)。令 \(K_0v=E_{w,a}[v(X)\mid Y]\)，\(m=K_0v\)。条件正交和 \(B_0=K_0K_0^*\) 给
\[
 \begin{split}
 \ell_{2r_0}^\sigma(v)&=\ell_{r_0}^\sigma(v)+\langle m,N'm\rangle,\\
 \ell_{r_0}^\sigma(v)-\langle m,Mm\rangle
             &=\|(I-K_0^*K_0)v\|_2^2\ge0 .
 \end{split}\tag{DP12}
\]
第一式用 \(E[v\mid Z]=E[m\mid Z]\)。各式允许同一个 Hilbert 输出。

### 2.2　有限重积分，保留所有中间片方向

以下 \(r_0\) 始终指物理间隔。先选 \(n=\lceil1/(g r_0)\rceil\)，任取预定整数 \(k\ge0\)，可一直取零。写
\[
 \begin{split}
 R_n&=\sum_{j=0}^{n-1} B_0^j,\quad
 C_n=R_n^{1/2}(B_0-B_2)R_n^{1/2},\\
 J_k&=\operatorname{Tr}\big[C_n^2(I+C_n)^{2k}\big],\qquad
 \chi\ge0,\quad \chi^2(1+\chi)^{2k}=J_k .
 \end{split}\tag{DP13}
\]
在有限 Wilson 格上，DP11 的两核连续且有界，各为 Hilbert–Schmidt，故迹有限。\(J_k\) 是普通条件积分。将括号展开，按迹的循环性有 \(\operatorname{Tr}(C_n^l)=\operatorname{Tr}\big([(B_0-B_2)R_n]^l\big)\) 对 \(l\ge2\) 成立。每一项沿闭链将 DP11 的核密度相乘、对各个 \(Y\) 按 \(\mu\) 积分。零次 \(B_0\) 直接相连。所有项至少含两次非平凡核。原读数只在 DP9 的三张片和两底，彼此有正时间隙。没有用粗分箱压掉高频方向，也没有宣称有限样本可无误估计这些迹。\(n,k\) 在每批物理菜单先定，无需随原格增长。

对 \(z\in[0,1]\)，\((1-z+g r_0)\sum_{j<n}z^j\ge1\)，因 \(g r_0\sum_{j<n}z^j\ge z^n\)。于是 \(R_n^{-1}\preceq M+g r_0 I\)，且 \(C_n\succeq-R_n^{1/2}MR_n^{1/2}\succeq-I\)。任一正特征值 \(\lambda\) 满足 \(\lambda^2(1+\lambda)^{2k}\le J_k\)。因此
\[
 N'-M\preceq\chi R_n^{-1}\preceq\chi (M+g r_0 I),\qquad
 \frac{\ell_{2r_0}^\sigma(v)}{2r_0}+g
 \le (1+\chi/2)\left(\frac{\ell_{r_0}^\sigma(v)}{r_0}+g\right)
                    \quad(\|v\|\le1).
 \tag{DP14}
\]
次式代 DP12，\(\|m\|_2^2\le1\)。若能直接上控最大正根，也可用其非负上端代 \(\chi\)。取 \(k>0\) 能减轻负根的影响，全文不交换大 \(k\) 与原限。

在同一对底上分别算
\[
 \mathcal G_\sigma(w,a)=\prod_{r_0\in\mathcal D}(1+\chi_{\sigma,r_0}/2),
 \quad Z_*=\frac1{\min(\mathcal G_+,\mathcal G_-)}\in(0,1],\qquad
 Z_*\,\Xi(v;w,a)\le
        D\left(\frac{\ell_h^+(v)+\ell_h^-(v)}h+g\right).
 \tag{DP15}
\]
最后选较小的乘积，用 DP10、14。两向只付一份 \(g\)。这是按原条件积分做的多尺度上端。若两侧的条件复测核相同，所有乘积因子都是一。

## 3　两次内片读数，重新积分原窄口墙

在短圆抽 \(w^*\)，条件于它按真律抽缓冲区 \(r\)，再按给 \(w\) 的内段取两底 \(a\) 和 \(b=(G(-D),G(D))\)。给 \(b,w\) 独立补两次零时刻内片，记为 \(x,x'\)。这个实验记为 \(\mathbb M_2\)。在长圆上同法定义 \(\mathbb M_T\)，其给 \(w^*\) 后的实验完全相同。只留下
\[
  \mathcal Y=(w^*,L(0),x,x'),\qquad
  \psi(\mathcal Y)=E_{\mathbb M_2}[Z_*\mid\mathcal Y].
 \tag{DP16}
\]
确切地，把 \(r=(L(0),r')\) 分开。给实得 \(\mathcal Y\) 后每次复测 \(r',a,b\) 用下面的密度除以**它自己**的积分，
\[
 p(r\mid w^*)\ p(a,b\mid w)\ p(x\mid b,w)\ p(x'\mid b,w).
 \tag{DP17}
\]
两次补片共底、共墙，故最后两项各含同一条件归一因子。给 \(\mathcal Y\) 重抽整圈不能改成先各自抽一张新墙。式中 \(x\) 的原片边缘一般也不等于 \(p(x\mid b,w)\)。DP17 不含圈外的 \(x\) 轴补长，因而 \(E_{\mathbb M_T}[Z_*\mid\mathcal Y]=\psi(\mathcal Y)\)。DP16、17 只用短圆的静态真积分。

固定 \(w^*\) 和任一模至多一的外段中片词 \(v(U(0))\)。只对 \(x\) 起作用时记作 \(v_L\)。置
\[
 \omega=\tfrac12\|v_L(x)-v_L(x')\|^2\in[0,2],\qquad
 \mathcal V(v)=E[\omega\mid w^*]=E_{r\mid w^*}V_D(v_L;w).
 \tag{DP18}
\]
给 \(r,a,w^*\) 后 \(\omega\) 的均值是 \(\Xi(v_L;w,a)\)。另一方面，\(\omega\) 只读 \(\mathcal Y\)。在 DP15 左边可先积掉 \(b,x,x'\)，也可先给 \(\mathcal Y\)。右边给 \(r,a,G(\sigma h)\) 比只给 \(w^*,U(\sigma h)\) 多资料。故
\[
 \boxed{\quad E[\psi\,\omega\mid w^*]
 \le D\left(\frac{V_h^{*,+}(v)+V_h^{*,-}(v)}{h}+g\right).\quad}
 \tag{DP19}
\]
这里的右端积分了整份缓冲区。若选词时事先看过 \(w\)，通常不能把左端 \(Z_*\) 换成 \(\psi\)。

### 3.1　无须选词的固定圆判别

对 \(0<t\le1\)，\(\omega\le\psi\omega/t+2{\bf1}_{\psi\le t}\)。在 DP7 对 \(u\) 固定其余外段中片和 \(\mathcal O^*\)，再用 DP3、18、19。其它外段在给 \(\mathcal O^*\) 后不改变局部实验。按 DP6 有 \(2e/(q h)\le4 C g\)。事件项按 DP4 换底，条件概率的二矩不超过一阶矩。合得
\[
 \boxed{\displaystyle
 d_1(s)\le 4CTh+2 C_s(D)\left[
      (4C+1)D\,g/t+2\sqrt{B\,\mathbb M_2\{\psi\le t\}}\right].}
 \tag{DP20}
\]
这条不等式对每批充分晚的相容原格成立。若在 \(g\to0\) 的一列上 \(d_1(s)\ge\delta>0\)，选 \(4CTh\le\delta/4\)，可取 \(h\asymp c_\delta/T\)。令 \(A_\delta=8 C_s(D)(4C+1)D/\delta\)。则
\[
 \begin{split}
 \mathbb M_2\{\psi\le A_\delta g\}
   &\ge \frac{\delta^2}{64 B C_s(D)^2},\\
 \Pr\{\min(\mathcal G_+,\mathcal G_-)\le R_0\mid\mathcal Y\}
   &\le A_\delta g R_0\qquad(R_0\ge1,\ \psi\le A_\delta g).
 \end{split}\tag{DP21}
\]
第二行在同一批保留读数上对全部阈值成立。特别 \(R_0=g^{-\alpha},\ 0<\alpha<1\) 时，两个方向在同一次重抽上均超过 \(R_0\)，失败率至多 \(A_\delta g^{1-\alpha}\)。单有正概率的某类有利窄口墙尚达不到这条要求。若 \(g\asymp T^{-1/3},\,h\asymp c_\delta/T\)，两边各自 \(J\) 项 \(\log(1+\chi/2)\) 的平均需超过 \((\alpha/3)\log2-o(1)\)。

充分方向可取一列 \(Th=o(1)\) 且对每个固定 \(A<\infty\) 有 \(\mathbb M_2\{\psi\le Ag\}\to0\)，在 DP20 先定 \(A\) 再增大。也可对任意小的固定 \(c>0\) 取 \(c\le Th<2c\)，按相同条件读完各限后再减 \(c\)。任何一种均得单口 \(d_1(s)\to0\) 对每个固定正 \(s\) 成立。与 [DG35](../physical-global204/README.md) 相接选号时，仍要另用指定的首分量单片消失和对应的菜单假设。

更直接的积分检验是给 \(\mathcal Y\) 后按 DP17 独立复测 \(l\) 次，分别得 \(Z_{*,i}\)。设
\[
 \begin{split}
 P_l&=E_{\mathbb M_2}\prod_{i=1}^l(1-Z_{*,i})
     =E_{\mathbb M_2}(1-\psi)^l,\\
 d_1(s)&\le 4CTh+2 C_s(D)
       \left[l(4C+1)Dg+2\sqrt{B P_l}\right].
 \end{split}\tag{DP22}
\]
用 \(1\le l\psi+(1-\psi)^l\) 即得。\(Th=o(1),\ lg=o(1),\ P_l=o(1)\) 即够。反之 DP21 上可取 \(l\asymp1/g\)，系数充分小仍有固定正下端。\(l\) 再大也先随 \(T\) 排入每批菜单。DP13、17、22 全是确定积分或共用保留资料的条件重复实验，未对极小分母给统计采样复杂度上端。

### 3.2　不切开闭圆时可核对所有前缀

也可直接在给 \(w\) 的整圈上，以 \(Y_t=(G(-t),G(t)),\ Y_0=G(0)\) 取 DP9 的三元组 \(Y_0,Y_{r_0},Y_{2r_0}\)。此处闭圆的两条通路都被 \(Y_{r_0}\) 截住。DP11–14 原样用**新的**边缘，记乘积至 \(r/2\) 为 \(\mathcal G_0(r;w)\)，\(r=2^j h\le D\)，空积为一。于是
\[
   V_r(v;w)/r+g\ \le\
       \mathcal G_0(r;w)\big(V_h(v;w)/h+g\big).
 \tag{DP23}
\]
这版可在 DP16–22 单独取 \(Z_*=1/\mathcal G_0(D;w)\)，因 \(V_h\) 不大于单侧预测方差。还可同取两个版本的 \(Z_*\) 的平均，用同一个 DP19。若同一内段词有 \(A_s(v;w)>\epsilon,\ V_h(v;w)\le M_0 g h\)，则
\[
 \mathcal G_0(r;w)\ge
 \frac{\epsilon\,r}{(M_0+1)(3 D^2+13824s)g}
             \qquad(h\le r\le D,\ r/h\text{ 为二的幂}).
 \tag{DP24}
\]
这是 DP3 在各 \(r\) 上与 DP23 的合用。对 DA19 的见证尤其适用。需在 \(r\gg g\) 的每个前缀都达到相应下端，只在最后一个倍程失控不够。DP24 按给窄口墙的同一词成立，未将条件于两底后的各前缀逐点作此断言。

## 4　独核 DA13–19、DR31 与两种条件底

1. DA13 对固定其余口后同一个 \(u\) 求各条件费用，标量式可用
   \(1-\prod z_i=\sum_i(1-z_i)\prod_{j<i}z_j\)，每个前缀都不小于 \((\prod z_i)^2\)。DA14 的正收缩是 \(I-Q_i\)，两项均用平方三角界。DA5 在同一相位上取有界词的上、下端，故 \(A_s(u)\le 3\lambda V_h(u)/h+6W\)。乘二再按 DA4 换底，DA15 中的 \(6,12\) 无缺因子。
2. 在 DA17 的 \(e,d_1(b)\le a^2/1024\) 下，DA14 给 \(E A_b(u)\le a^2/256\)，且 \(E A_s(v)\ge(\delta/2-e)/6\ge a\)。保 \(A_s(v)>a/2\) 后两次坏集最多扣 \(a/8+a/16\)，再用真墙二矩得 DA19。整段生成元的谱在 \(\lambda>1/b\) 的质量至多 \(2A_b(v)\)。只换短距为单侧时，长距下端仍需两片，闭圆单侧核的单调性未用。本轮 DP6 同时保留两个单侧，并改变了平滑时可见的外墙。
3. DR31 的两端替换可对非单位模词作正交分解，损失用 \(E\|v\|^2-\|E[v\mid{\cal F}_{J_0}]\|_2^2=V_D(v;w)\)。取 \(j_0=1,\ J_0=DN/4,\ d=(J_0-1)/N\ge D/8\)。跨层平均的能量上端是 \(72 V_D/d^2\)，故费用前系数 \(3+216s/d^2\le C_s(D)\)。能量在给定窄口外场后的整个内段积分。FL3 则钉完整初片、在另一份补弧底上条件化。FL22 又对初片边缘按 \(N/\beta\) 计价。这两处均不能直接替换 DP2 的 \(N^2/\beta\) 或 DP17 中任一分母。

## 5　严格反查　正自伴的真时间切换仍能通过原 DA19

本节是局部条件比较的反例。取整数 \(m_0\ge2,\ T=m_0^3,\ g=1/m_0,\ \Delta=4/N,\ \beta=1/\Delta\)。格足够细，\(1/(T\Delta)\) 取整。每层有墙状态 \(c\in\{0,1\}\) 和一个连续坐标 \(x\)。以计数测度和标准一元高斯 \(\gamma\) 为底。置 \(\lambda_0=g,\ \lambda_1=T\)，\(K_t^{\rm G}\) 为从 \(x\) 转至 \(N(e^{-t}x,1-e^{-2t})\) 对 \(\gamma\) 的密度。取
\[
 W_\Delta=\tfrac12\begin{pmatrix}1+e^{-2T\Delta}&1-e^{-2T\Delta}\\
                   1-e^{-2T\Delta}&1+e^{-2T\Delta}\end{pmatrix},\quad
 S_\Delta((c,x),(c',x'))= W_\Delta(c,c')K_{\Delta(\lambda_c+\lambda_{c'})/2}^{\rm G}(x,x').
 \tag{DP25}
\]
\(K_t^{\rm G}\) 自伴，按高斯合成相加时长。故
\(S_\Delta=D_0(W_\Delta\otimes I)D_0,\ D_0=\operatorname{diag}_c K_{\Delta\lambda_c/2}^{\rm G}\)，是真正齐次正自伴 Markov 转移，首根一。按迹闭合全周。给整条墙 \(c=(c_j)\) 后设
\[
 \theta_j=\tfrac\Delta2(\lambda_{c_j}+\lambda_{c_{j+1}}),\quad
 L_*=\sum_{j=0}^{N-1}\theta_j,\qquad
 \Pr(c)=\frac{\prod_j W_\Delta(c_j,c_{j+1})}
              {\operatorname{Tr} S_\Delta^N\,(1-e^{-L_*})}.
 \tag{DP26}
\]
因为 \(\int K_t^{\rm G}(x,x)\,d\gamma=1/(1-e^{-t})\)。特别墙律有内段的闭合因子。

### 5.1　短圆热迹和正概率的墙

令 \(\tau=T\Delta\le1,\ D_l=\operatorname{diag}_c e^{-l\Delta\lambda_c/2}\)（这里 \(l\) 为非负整数，\(D_l\) 仅在本小节表数值矩阵）。按 DP26 直接展开几何级数。对 \(t=n\Delta>0\)，
\[
 1\le\operatorname{Tr} S_\Delta^n
 =\sum_{l\ge0}\operatorname{Tr}(D_l W_\Delta D_l)^n
 \le1+e^{-2Tt}+\frac{2 e^{-Tt/36}}{1-e^{-g t}} .
 \tag{DP27}
\]
确实令 \(d_i=e^{-\Delta\lambda_i/2}\)。\(I-D_1W_\Delta D_1\) 的型为
\[
 \sum_i (1-d_i^2)v_i^2+\tfrac12(1-e^{-2\tau})(d_0v_0-d_1v_1)^2
 \ \ge\ \tfrac{\tau}{36}(v_0^2+v_1^2).
 \tag{DP28}
\]
用 \(1-e^{-\tau}\ge\tau/2,\ d_0\ge1/2,\ d_1\le1\)，以及
\(v_0^2+v_1^2\le8(d_0v_0-d_1v_1)^2+9v_1^2\)。\(l\ge1\) 时在两侧再乘 \(D_{l-1}\) 即得 DP27。所有固定正长度的热迹甚至趋一。

在 \(|t|\le1/T\) 让 \(c=0\)，在 \(2/T\le|t|\le3/T\) 让 \(c=1\)，其余自由。这类墙的概率对所有充分大的 \(T\) 至少为
\[
                       e^{-4}(1-e^{-2})^2/16.
 \tag{DP29}
\]
因为保持的每一步 \(W_\Delta(i,i)\ge e^{-\tau}\)，三段总长 \(4/T\)。两个切换区间端点指定不同，各给 \((1-e^{-2})/2\)，余段端点相同至少给 \(1/2\)。再用 DP26 的 \((1-e^{-L_*})^{-1}\ge1\) 和 DP27 的全周迹至多二。墙与内段都来自同一齐次转移。

### 5.2　同一词的真时间和辅助时钟

按 \(\theta_j\) 把弧的步长相加，称得数为 \(b\)。闭圆高斯坐标的协方差、给距零两边弧长 \(b_-,b_+\) 的两张片后 \(x_0\) 的方差分别为
\[
 C(b)=\frac{e^{-b}+e^{-(L_*-b)}}{1-e^{-L_*}},\qquad
 \sigma^2=\frac2{\coth b_-+\coth b_+}.
 \tag{DP30}
\]
将相应弧核合成，第一式对两端的二乘二精度矩阵取逆。第二式只保留经过零的两段，二次项相加即可。取 \(v=\sin x_0\)。在 DP29 上 \(L_*\ge2\)，且
\[
 \begin{split}
 V_h^+(v;c)+V_h^-(v;c)&\le 4g h\qquad(0<h\le1/T),\\
 V_r(v;c)&=e^{-C(0)}\big(\sinh C(0)-\sinh(C(0)-\sigma^2)\big)
                  \ge e^{-2}\sigma^2 .
 \end{split}\tag{DP31}
\]
首行直接用 \(\sin x_{\pm h}\) 预测，\(C(0)-C(b)=(1-e^{-b})(1-e^{-(L_*-b)})/(1-e^{-L_*})\le b\)。次行取两次独立条件补全，交叉协方差为 \(C(0)-\sigma^2\)，用高斯特征函数。故 \(r\ge3/T,\ r<1\) 时 \(V_r\ge e^{-2}/2\)，更小时也有 \(V_r\ge e^{-2}\tanh(gr)\ge e^{-2}gr/2\)。对每个固定 \(D\) 和整组 \(h\le1/T\)，\(V_D\le C V_h^\pm/h\) 的统一条件比较失败。将墙外的词置零，按墙积分后仍失败。

为检查同一词的辅助费用，定义真实活动坐标 \(y_j=x_j/\sqrt{\lambda_{c_j}}\)，**在全部 \(y_j\) 上按单位速度**取 \(H=N^2\beta^{-1}d_y^*d_y\)。给 \(c\) 后 Lebesgue 密度的二次型为
\[
 \beta y^\top P y=\sum_j\frac{(x_{j+1}-e^{-\theta_j} x_j)^2}{1-e^{-2\theta_j}},
 \quad |P_{j,j+1}|=\frac{\Delta\sqrt{\lambda_{c_j}\lambda_{c_{j+1}}}}{2\sinh\theta_j}\le1,
 \quad P_{jj}=\tfrac{\Delta\lambda_{c_j}}2(\coth\theta_{j-1}+\coth\theta_j)\le4 .
 \tag{DP32}
\]
最后用 \(\theta\coth\theta\le2\) 对 \(0<\theta\le1\)。这里保留局部异点 Hessian 上端。墙本身为离散变量。

只动 \((-3/T,3/T)\) 内的 \(y\)，两端固定，取零端变分 \(z\)，\(u_j=\sqrt{\lambda_{c_j}}z_j\)。从左端展开 \(u_{j+1}=e^{-\theta_j}u_j+d_j\)，Cauchy 的权平方和为 \(1-e^{-2\sum\theta_j}\le1\)。故
\[
 |u_i|^2\le\sum_j\frac{d_j^2}{1-e^{-2\theta_j}},\qquad
 \sum_i z_i^2\le\frac6{T\Delta g}\,\beta z^\top P z,\qquad
 N^2 P_{\rm 内}\succeq(8Tg/3) I .
 \tag{DP33}
\]
对给两端后的高斯积分，平移白化、按本征向量分解，各独立 OU 坐标速率为 \(N^2P_{\rm 内}\) 的根，非恒定 Hermite 项的最小速率不低于 \(\Lambda=8Tg/3\)。由 DG2 的预解变分式，保留全部 \(y\) 的费用下控只动内部的预解费用。因此在 DP29 上
\[
 A_s(v;c)\ge\frac{s\Lambda}{1+s\Lambda}\,\frac{e^{-2}}2,\qquad
 A_b(v;c)\le4g/T+32 bTg .
 \tag{DP34}
\]
上端用 \(\ell=1/(T\Delta)\)，\(\bar v=\ell^{-1}\sum_{j<\ell,\ j\ge0}\sin x_j\)。DP31 的同一移片界给 \(\|v-\bar v\|_2^2\le2g/T\)，不同层导数正交给 \(N^2\beta^{-1}\|d_y\bar v\|_2^2\le N^2\Delta g/\ell=16Tg\)。平方三角界即得。取固定 \(s>0,\ b=c_0/(Tg)\) 且 \(c_0\) 充分小，按 DA10 的截窗，在 \([c_1/s,1/b]\) 有固定正质量，\(c_1>0\) 充分小。故此例还通过原速辅助费用和谱窗的校验。

该模型只检验局部条件推理，缺少四维 Wilson 几何、换轴和普通压力正峰。尤其 DP27 使它的**原热列**在首坐标外几乎没有质量。若 \(F_0\in[0,1]\) 为首坐标，\(E F_0^2=1/\operatorname{Tr}S_\Delta^N\)，则
\[
 E\|F-{\bf e}_0\|^2=2(1-E F_0)
       \le2(1-1/\operatorname{Tr}S_\Delta^N)=o(1).
 \tag{DP35}
\]
局部试词 \(v\) 并非来自这份热列的正失配。DP29–34 针对的是给真实墙后任意有界读法的逆向推断。

## 6　同一个切换例过不了缓冲区复测

把 \(c\) 放在缓冲区，取 \(w^*\) 空，DP16 的保留读数仅为 \((c_0,x,x')\)。此处 \(c_0\) 指零时刻墙状态。固定 \(0<D<1,\ D<E<2\)，取 \(h=D2^{-J}\)，\(a_0\le Th<2a_0\)，\(a_0>0\) 任意小而固定，格再细到 \(h/2\) 相容。取 DP13 中 \(k=0\)。将证明
\[
                 \Pr_{\mathbb M}\{\psi\le A g\}\longrightarrow0
                         \qquad\text{每个固定 } A<\infty .
 \tag{DP36}
\]
所以即使用完整复测核的二次迹上端，这项新门槛也确实比原窄口的两侧短距见证严格。

### 6.1　根固定的高斯核

给 \(c\) 和两底 \(a\)，区间中两张片的相关系数由它们之间的弧长 \(b\) 和两侧到根的弧长 \(l,r\) 决定。把两端钉住，直接用 DP30 的两臂精度或对从左根出发的 OU 增量再给右根，得
\[
 \rho=e^{-b}
 \sqrt{\frac{(1-e^{-2l})(1-e^{-2r})}
             {(1-e^{-2(l+b)})(1-e^{-2(r+b)})}}\le e^{-b}.
 \tag{DP37}
\]
边缘按各自均值、方差标准化后，DP11 两次补全给相关系数 \(\rho^2\) 的标准高斯核 \(B\)。记 \(\Pi\) 为常数投影。按核合成和对角高斯积分，
\[
  \|B^j-\Pi\|_{\rm HS}^2=\frac{\rho^{4j}}{1-\rho^{4j}}\quad(j\ge1),
 \qquad \|B-\Pi\|_{\rm op}\le\rho^2 .
 \tag{DP38}
\]
后一式可对前式取 \(j\) 次根。若 DP9 中 \(X,Y\) 和 \(Y,Z\) 间的弧长均至少 \(b_0>0\)，则在常数外 \(\|R_n\|_{\rm op}\le(1-e^{-2b_0})^{-1}\)，且
\[
  \chi=\|C_n\|_{\rm HS}
        \le\frac{2 e^{-2b_0}}{(1-e^{-2b_0})\sqrt{1-e^{-4b_0}}}.
 \tag{DP39}
\]
两底具体取值没有进入这个上端。

### 6.2　至少一部分墙在所有加倍间隔上都允许传递

先按未闭合的 \(W_\Delta\) 从任一状态出发。长 \(u=n\Delta\) 的段上令 \(b=\sum\theta_j\)。DP28 即给
\[
 E e^{-b}\le\sqrt2 e^{-Tu/36},\qquad
 \Pr(b<Tu/72)\le\sqrt2 e^{-Tu/72}.
 \tag{DP40}
\]
首式用 \((D_1 W_\Delta D_1)^n{\bf1}\) 的一个分量。选固定整数 \(j_0\) 使 \(\sum_{j\ge j_0}\sqrt2 e^{-2^j a_0/72}<1/2\)。在任一方向，从指定 \(c_0\) 出发，要求从 \(h/2\) 到 \(2^{j_0}h\) 都在状态一，概率至少 \((1-e^{-a_0})e^{-2^{j_0+1}a_0}/2>0\)。其后对每个 \([2^j h,2^{j+1}h]\) 要求弧长至少 \(2^j Th/72\)，止于 \(D\)。由 DP40 和 Markov 性再保留至少一半。\(T\) 充分大时 \(j_0<J\)。

两向可分别从 \(c_0\) 出发，再按 \(W_{4-2D}\) 的端点元接合，其最小值对大 \(T\) 至少 \(1/4\)。DP26 的闭合因子至少一，全周迹至多二。于是对每种 \(c_0\)，有固定正的**联合**墙概率，使每一向每个 \(r_0\) 的 \([0,r_0]\) 和 \([r_0,2r_0]\) 两段弧长均至少 \(T r_0/72\)，称这批墙为 \(H\)。在 \(H\) 上 DP39 的右端沿加倍间隔可求和，上端只依 \(a_0\)，因首项 \(b_0\ge a_0/72\) 且逐项加倍。故
\[
               \inf_{c\in H,\,a} Z_*(c,a)\ \ge z(a_0)>0 .
 \tag{DP41}
\]

### 6.3　给实际两次内片读数后，好墙不会全部消失

称两向到 \(D\) 的弧长都至少一的墙为 \(H_1\)，大 \(T\) 时 \(H\subset H_1\)。由 DP40 分开两向、用另一弧端点元至多一并对两种起点求和，再按 DP26 乘至多 \(1/(1-e^{-4g})\)，有
\[
          \Pr(H_1^c)\le\frac{4\sqrt2\, e^{-TD/72}}{1-e^{-4g}}
                           \longrightarrow0 \qquad (TD\ge72).
 \tag{DP42}
\]
给墙后，在 DP17 先积去两底和 \(b\)。\((x,x')\) 是零均值高斯，两个方差为 \(C(0)\)，交叉项为 \(C(0)-\sigma^2\)，因为两次补全共用同一条件均值。\(H_1\) 上两根 \(\sigma^2,\,2C(0)-\sigma^2\) 在 \([1/2,4]\)。所以对计数底乘平面 Lebesgue，\(\mathcal Y\) 的 \(H_1\) 次密度有绝对上端，且两读数在该次律下一致紧。按 DP41，再用每个 \(c_0\) 下 \(H\) 的联合质量下端，\(E[Z_*{\bf1}_{\mathcal Y\in\,\cdot\,}]\) 在每个 \([-L,L]^2\) 上的密度至少为某个 \(d_L>0\)。

记 \(B_L=\{\psi\le A g,\ |x|,|x'|\le L\}\)。以 \(|B_L|\) 表两种墙状态对应的面积之和。于是
\[
 d_L |B_L|\le E[Z_*{\bf1}_{B_L}]\le A g,\qquad
 \Pr(B_L)\le C |B_L|+\Pr(H_1^c).
 \tag{DP43}
\]
先固定 \(L\) 取限，后按紧性增 \(L\)，得 DP36。这一步显式保留了给**两份**读数时的真实分母，未将小概率的坏墙除掉后重新归一。该模型的 \(w^*\) 为空，本来就可用 DP8。这里额外检查的是 DP13、16 的可测上端自身能否识别旧反例。

### 6.4　把同一转移的一份有噪读数交给外圈，结论会改变

DP36 不能单凭真时间正性推广到任意缓冲区。在上例各层外面再给一比特 \(z_j\)，给 \(c\) 后各自独立，以概率 \(1/4\) 报反 \(c_j\)。\(c_j\) 仍在缓冲区，\(z\) 是 \(w^*\)。转移对增广底 \(d\#(c)\,d\gamma(x)\,p(dz\mid c)\) 的密度仍为 DP25。若 \(J_0\) 是把原函数拉回增广底的等距映射，转移就是 \(J_0 S_\Delta J_0^*\)。它仍正自伴、Markov，全部非零根和 DP27 的热迹不变。给 \(c\) 后 DP30–34 也不变。DP16 现在要保留实际 \(z\)。

只需每批事前指定有限个 \(z\) 读点。取 \(a_0\le Th<2a_0\le1,\ M=2T^4,\ d=2h/M\)，所有分点取整步。记
\[
 A=\tfrac{\Delta}2\sum_{-h\le j\Delta<h}(c_j+c_{j+1}),\qquad
 \widehat A=d\sum_{i=0}^{M-1}(2 z_{(-h+i d)/\Delta}-1/2),\qquad
 \varepsilon=E|\widehat A-A|
 \le\frac{\sqrt3\,h}{\sqrt M}+\frac{8 T h^2}{M(1-e^{-4g})}.
 \tag{DP44}
\]
第一项由给 \(c\) 后单次无偏读数的方差 \(3/4\)。把各子段左端的 \(c\) 代入该段的梯形积分，误差至多 \(d\) 乘各段内切换次数。DP26 给单步切换概率至多 \(2W_\Delta(0,1)/(1-e^{-4g})\le2T\Delta/(1-e^{-4g})\)。这给第二项，且 \(T\varepsilon/(g h)\to0\)。

令 \(\mathcal E=\{\widehat A\le gh/T\}\)，外段中片取词 \(v={\bf1}_{\mathcal E}\sin x_0\)。DP29 的那批墙上 \(A=0\)，故该批与 \(\mathcal E^c\) 的交集概率至多 \(T\varepsilon/(gh)\)。DP31 给固定 \(\delta_0>0\)，充分大时 \(E\omega\ge\delta_0\)。两向到 \(h\) 的弧长各至多 \(g h+TA\)。用同一已知指示函数乘 \(\sin x_{\pm h}\) 预测，
\[
 E V_h^{*,\pm}(v)\le 4 g h+2T\varepsilon,\qquad
 E[\psi\omega]\le 10D g,\qquad
 \Pr\{\psi\le20D g/\delta_0\}\ge\delta_0/4 .
 \tag{DP45}
\]
中式用 DP19，末式用 \(\omega\le2\)。因此即使外圈每个读点都有固定噪声、只给有限个预定正分离读点用于选词，也可能破坏 DP36 的结论。两个例子的区别完全在保持哪些条件资料。新上端还需要原 Wilson 在有真实空间间隔的两圈墙之间的估计。例中只有一个缓冲状态，缺少该空间几何。

## 7　把外圈新增的资料单独归到一侧空间条带

回到原 Wilson 格。DP21 中的异常可能在给零时刻读数后已经出现，也可能需要看外圈的其余时间层。可以把这两项分开。下面的换墙只涉及每侧宽 \((p'-p)g/2\) 至格边余量的原条带，时间绕满，零时刻的缓冲区片固定。此处用 DP15 的 \(Z_*\)。

写 \(W=w^*,\ L=L(0),\ Y_0=(L,x,x')\)。令 \(m\) 为 \(w\) 中尚未包括在 \(L\) 的坐标，\(U=(m,a,b)\)。在 \(\mathbb M_2\) 下定义
\[
 \psi(W,Y_0)=E[Z_*\mid W,Y_0],\qquad
 \bar\psi(Y_0)=E[Z_*\mid Y_0],\qquad
 P_y(dW,dU)={\cal L}(W,U\mid Y_0=y).
 \tag{DP46}
\]
两次实验共用 \(y\)，其余按 \(P_y\) 独立抽出，称此联合为 \(\mathbb M_2^{[2]}\)，包括先抽真 \(y\)。\(Z_*\) 只依赖 \(y,U\)，而 \(\psi\) 只依赖 \(y,W\)。

将所有碰到内段的面归入内作用 \(V_I\)，将其余碰到外段的面归入 \(V_{\rm 缓}\)，号取密度 \(e^{-\beta V}\)。记 \(Z_I(w)\) 为只积内段的原积分，\(Z_{I^*}(W)\) 为积整个外段的原积分。写缓冲区的其余坐标为 \(u\)。按 DP17，
\[
 \begin{split}
 K_L(W,m)&=\int e^{-\beta V_{\rm 缓}(W,L,m,u)}\,du
          =\prod_{\epsilon\in\{\mathrm{左},\mathrm{右}\}}
                     K_L^\epsilon(W_\epsilon,m_\epsilon),\\
 p_y(W,U)&\ \propto\
 \frac{p_2(W)}{Z_{I^*}(W)} K_L(W,m)\,
 Z_I(w)\,p(a,b\mid w)p(x\mid b,w)p(x'\mid b,w).
 \end{split}\tag{DP47}
\]
这里 \(p_2(W)\) 是外圈原密度。充分细格上两条带之间没有共面边，每个缓冲面只落在一侧，故第一行确实因子化。所有固定的时间键、端边及同片面按所属真作用留在积分中。没有把给 \(y\) 的两侧当成独立。

将两份 \(U\) 整体对换，保留两份 \(W\)。原联合相对换后联合的密度比是
\[
 \Lambda=\Lambda_{\rm 左}\Lambda_{\rm 右},\qquad
 \Lambda_\epsilon=
 \frac{K_L^\epsilon(W_{1,\epsilon},m_{1,\epsilon})
       K_L^\epsilon(W_{2,\epsilon},m_{2,\epsilon})}
      {K_L^\epsilon(W_{1,\epsilon},m_{2,\epsilon})
       K_L^\epsilon(W_{2,\epsilon},m_{1,\epsilon})}.
 \tag{DP48}
\]
DP47 中两类单独因子都消掉，包括两次内片补全的分母。只有做**共用同一整份 \(y\)** 的交换才这样消。换后的联合仅作换底，仍在原联合上测 DP48。

对 \(A>0,\ R_0\ge1,\ t>0\)，定义 \(P_A=\mathbb M_2\{\psi\le Ag\}\)。则
\[
 \boxed{\quad
 \mathbb M_2^{[2]}\{\max_\epsilon\Lambda_\epsilon>\sqrt{R_0}\}
 \ \ge\
 (t-AgR_0)_+
 \big(P_A-\mathbb M_2\{\bar\psi<t\}\big)_+ .
 \quad}\tag{DP49}
\]
证明只需 \(t>AgR_0\)。在第一份取事件
\(B=\{\psi(W_1,y)\le Ag,\ \bar\psi(y)\ge t\}\)。对 \(Z_{*,2}{\bf1}_B\) 取真均值，因共用 \(y\) 且随后独立，至少为 \(t\Pr(B)\)。换后均值是 \(E[\psi(W_1,y){\bf1}_B]\le Ag\Pr(B)\)。在 \(\Lambda\le R_0\) 上用换后均值乘 \(R_0\)，余处用一，即得 DP49。推导完全保留 \(B\) 的概率。

特别令 \(p_\delta=\delta^2/(64 B C_s(D)^2)\)，其中 \(B\) 恢复 DP4 的常数。在 DP21 的前提下，对任意 \(2 A_\delta g\le t\le1\) 至少有一项成立，
\[
 \boxed{\quad
 \mathbb M_2\{\bar\psi<t\}\ge p_\delta/2
 \quad\text{或}\quad
 \mathbb M_2^{[2]}\left\{\max_\epsilon\Lambda_\epsilon>
             \sqrt{\frac{t}{2 A_\delta g}}\right\}
       \ge t p_\delta/4 .
 \quad}\tag{DP50}
\]
若隐藏外圈后的 \(\bar\psi\) 一致远离零于概率，即
\(\lim_{t\downarrow0}\limsup\mathbb M_2\{\bar\psi<t\}=0\)，则某一固定 \(t\) 迫使至少一侧原条带有 \(g^{-1/2}\) 量级的换墙比和固定正概率。取 \(t=g^\alpha,\ 0<\alpha<1\) 则可在 \(g^\alpha\) 概率和 \(g^{-(1-\alpha)/2}\) 倍数之间折中。任一项都需要控制实际条件积分。没有断言短条带的换墙比不受紫外信息影响。

例如 §6.4 中积掉 \(z\) 后 \(\bar\psi\) 恢复 §6.3 的值，DP43 的证明对任意趋零阈值都成立，故其下尾一致远离零。DP45 和 DP49 迫使交换比增大。该例只有一侧，DP48 只留下两份噪声读数相对两条墙路径的配对比，后一份条件资料足以改变判断。这个例子也提醒实际复测必须保留外圈。

## 8　物理反查和复算范围

* 紧致 \(U(1)\) 的平坦角、绕数、整数通量不能丢。周期角的核要把所有提升相加。DP11 的给片积分和 DP17 的重抽都要保留这些扇区及各自权重。自由高斯链没有代替紧致通量。库仑支若有固定开窗信号，按 [BU17](../physical-bulk201/README.md) 处理。
* 三色 Maxwell 的非零横模按颜色和两个物理偏振直和。照 [DG41](../physical-global204/README.md)，设格距 \(a_{\rm lat}\)，长边 \(x\) 第一波
  \(\nu=2\operatorname{arsinh}\sin(\pi_{\rm c} a_{\rm lat}/x)\)，
  \(Y E_{\rm phys}=(Y/a_{\rm lat})\nu\)。方盒 \(x=Y\) 细化得 \(2\pi_{\rm c}\)。先细化后固定 \(Y,Z\) 拉长 \(x\) 则趋零。周期协方差
  \(C_j=\cosh((n/2-j)\nu)/(2\beta\sinh\nu\,\sinh(n\nu/2))\)
  给两侧残差 \(C_0-2C_j^2/(C_0+C_{2j})\)，单侧给 \(C_0-C_j^2/C_0\)。同频正余弦的平方和为一，\(8\sin^2(k/2)\) 在 \(k=\pi_{\rm c}/2\) 给四。裸格 \(4\sin^2(\pi_{\rm c}/L_{\rm lat})\ll1/\beta\) 回到物理平方量还乘 \(a_{\rm lat}^{-2}\)。
* 等边 Banks–Zaks 和热边界 \(\mathcal N=4\) 的共形窗口允许形状热响应。物质场、边界自旋结构、正传递、原活动边的有限程和条件屏蔽均要另查。固定物理短边 \(1/T_c\) 的三维 Ising 临界形状在 \(u_m\) 单位下该边趋零，不能把工作圆固定正横形的估计当作穿越此临界点的上端。辅助低谱及 DP20 皆不推出原相的质量隙或单尺度 32。

在本目录执行

~~~sh
python3 -IB check.py
python3 -IB check.py --lean
~~~


[check.py](check.py) 只用 Python、NumPy、本地整数表和固定种子，默认浮点绝对、相对容差 \(4\cdot10^{-9}\)，局部容差见代码。结果如下。

| 范围 | 独立复算 |
|---|---|
| DP6、8 | 108 组混合方向共同平滑，270 对单口不对易核。264 项完整片正传递谱展开和预测比较。 |
| DP9–22 | 以四状态整数正矩阵枚举 \(4^{10}=1\,048\,576\) 条闭路径。8192 项二元三片分解和 65536 项共底补片权按有理数核对。故意漏掉一个分母，八种保留读数的后验全变。另有 288 项重复费用。 |
| DP9–15、23 | 三状态随层变的整圈，给两底后 1080 组三片方向核均不对易。核对 270 对底片和 60 项双侧加倍。去掉底片直接当作单侧 Markov 链时，60 项中 54 项差值超过 \(10^{-12}\)。 |
| DP25–43 | 27 个闭圆迹、54 个开段指数矩。18 份高斯精度阵直接取逆并对角化，核 54 项近片、90 项远片、72 项辅助费用和 18 份墙权。另有 288 组钉底相关系数和迹上端、576 项双读数密度。 |
| DP44–50 | 6 次增广谱对比。126 个隐藏字的 5460 个带噪观测和 2044 项梯形误差用有理数，另核 8 种菜单尺度。18432 次精确条带换墙，288 份条件分数和 288 项分支比较，89 项下端严格正。 |
| 物理边界 | 20 项紧角绕数与 Fourier 和、24 组六个自由横振子、28 项长度和形状缩放。最后一组只验尺度关系。 |

[Audit.lean](Audit.lean) 以 Lean 4.32.0 仅读 VerifiedCore 已有 Mathlib 缓存。警告即错，逐项检查 57 条声明的公理清单，只许命题外延、选择与商。所核为标量与有限和积，包括任意有限口、任意加倍步数和任意复测次数的部分代数。条件积分、算子谱、几何屏蔽、限序和物理输入依正文及所引项目内推导。未开 Wilson 生产链，未改三座只读库。
