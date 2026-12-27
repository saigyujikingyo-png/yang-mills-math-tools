# 第 241 轮　只补两份原场，整圈换端的低分位由什么决定

2026-12-27。式号 LP。[核对表](math_tools/handoffs/2026-12-15/physical-loops241/INPUT.md) · [有限复算](math_tools/handoffs/2026-12-15/physical-loops241/check.py) · [Lean 有限引理](math_tools/handoffs/2026-12-15/physical-loops241/Audit.lean)

在 [THN33–44](math_tools/handoffs/2026-12-15/physical-thinning240/README.md) 的两端检验中，可令局部项在细化时任意大吗？若给定要读的余片后，每个局部项至多碰到一个缺口，则可以。这里采用一个具体的试验。

1. 按时间读一圈偶数 \(n\) 张等距片，每片都挖掉一段完整横口。可将奇偶时刻的口分别放在空间圆的两端，间距接近半周。
2. 保留**同一批**余片，按真实联合条件律独立补两次。对于每条相邻时间带，只看下端和上端各自两种补法的四种组合。取原配对的两个开积分之积，除以交叉配对的两个开积分之积。
3. 对数加总再除以 \(2n\)。在本轮的条件分支上，这个量的**低分位**至少为相应保留份额所需的热熵，加 \(\log(n/T)\)，再减显式误差。各带可以有任意大的正负抵消。所有给余片后只碰一端的势，甚至没有逐项极限的势，都在样本上消去。

主要困难是筛选两份补全中有利的样本后，沿整个时间圆仍要保留同一对的所有相关。证明用一条有限的可逆链走半周，再给首尾重走，反向闭合。它使同一个原事件能在一项带一项的预算内处理。此链只在证明中使用。

## 1　不带物理假设的两份条件律

给公共资料 \(A\)，记真实未给坐标为 \(G=(G_0,\ldots,G_{n-1})\)，\(n\ge2\) 偶数，下标按模 \(n\)。真律为 \(P\)，取正概率底上的正密度，有
\[
 p(g\mid A)=\frac{\exp\{\sum_i f_i(g_i,g_{i+1};A)\}}{\mathcal Z(A)} .
 \tag{LP1}
\]
可取有限表，或标准 Borel 空间上有限格上有正下界的有界正核，允许常数依赖格，积分底在 \(G_i\) 间分开。下文各式也可对一切有关积分有限的密度使用。取
\[
 \begin{split}
 \Gamma(dA\,dg\,dg')&=P_A(dA)p(dg\mid A)p(dg'\mid A),\\
 c_i&= f_i(g_i,g_{i+1})+f_i(g'_i,g'_{i+1})
          -f_i(g_i,g'_{i+1})-f_i(g'_i,g_{i+1}),\qquad
 C=\tfrac12\sum_i c_i .
 \end{split}\tag{LP2}
\]
随 \(A\) 的依赖略去。对给定 \(A\) 的条件总相关，写
\[
 \mathcal T_\mu=E_{\mu_A}D\!\left(\mu_{G\mid A}\ \Big\|\ \bigotimes_i\mu_{G_i\mid A}\right),
 \qquad D=D_{\rm KL}.
 \tag{LP3}
\]
这里用普通总相关，不用 THN5 的双总相关。令 \(\Pi_P=\otimes_i p_i(\cdot\mid A)\)，则
\[
                E_\Gamma C=\mathcal T_P+E_{P_A}D(\Pi_P\|p).
 \tag{LP4}
\]
的确每个交叉对的边缘等于从 \(\Pi_P\) 读该边，第一项与第二项中的单变量对数及归一全消。同样的均值恒等式对奇数 \(n\ge3\) 也成立。

### 1.1　给两份补全作任意筛选

任取 \(\omega\ll\Gamma\)，\(d=D(\omega\|\Gamma)<\infty\)，先按两份对换平均。\(C\) 不变，\(d\) 只降。下文的 \(\omega\) 已对称。记 \(A,G\) 边缘为 \(\mu\)，\(G,G'\) 给 \(A\) 后的条件互信息为 \(j\)。有
\[
 a=D(\mu_A\|P_A),\qquad
 b=E_{\mu_A}D(\mu_{G\mid A}\|p),\qquad a+2b+j\le d.
 \tag{LP5}
\]
保留不等号以使用对称化前的 \(d\)。主引理为
\[
             \boxed{E_\omega C\ \ge\ \mathcal T_\mu-b-nj.}
 \tag{LP6}
\]

固定 \(A\)，以下 \(a,b,j\) 中的后两项可先按条件核分别写成 \(b_A,j_A\)。把 \(\omega_{G,G'\mid A}\) 看成平稳可逆一步，平稳律为 \(m=\mu_{G\mid A}\)。取 \(l=n/2\)，走一条平稳链 \(Y_0,\ldots,Y_l\)，每个 \(Y\) 都是**整列补全**。给 \(Y_0,Y_l\) 后另独立走同律真桥，反向写入另半周。得到 \(Y_0,\ldots,Y_{n-1}\) 的圆律 \(\mathcal R_A\)。每条相邻边的联合恰是同一个 \(\omega_{G,G'\mid A}\)。二步的圆只用两端，另一条边是反向重复。对独立 \(m\) 底，
\[
 D(\mathcal R_A\|m^{\otimes n})
    =2l j_A-D(\mathcal L(Y_0,Y_l)\|m^{\otimes2})\le n j_A .
 \tag{LP7}
\]
每一半按原转移链式得 \(l j_A\)。拼接时两桥共用两端，恰减一次其费用。这里没有把长链强行首尾识别，也没有对给端后的真桥另加混合假设。

拼成一列 \(Z_i=(Y_i)_i\)，写它的律为 \(\zeta\)，记 \(\Pi_m=\otimes_i m_i\)。数据处理给
\[
 D(\zeta\|\Pi_m)\le n j_A,\qquad
 E_{\omega\mid A} C=\int\log p\,d(m-\zeta).
 \tag{LP8}
\]
后一式用 LP1 和每条边的精确边缘。因 \(m,\zeta\) 的每个单坐标律相同，
\[
 \int\log p\,d(m-\zeta)
  =D(m\|\Pi_m)-D(m\|p)-D(\zeta\|\Pi_m)+D(\zeta\|p).
 \tag{LP9}
\]
积分即得 LP6。可在 LP6 右边再加端对的 \(D(\mathcal L(Y_0,Y_l)\|m^{\otimes2})\) 的平均，以及 \(E_{\mu_A}D(\zeta\|p)\)。若 \(n\) 为奇数，保同一步联合的闭合未必存在。例如两字母严格翻号构成二分图。此处不把偶数限定省去。

### 1.2　从真实两份变成一个可直接计费的原律下端

若 \(d\omega/d\Gamma\le1/\eta\)，有 \(d\le\log(1/\eta)\)，也有 \(\mu\le P/\eta\)。因此若所有被保留的 \(\eta\) 份原律都有 \(\mathcal T_\mu\ge B(\eta)\)，则
\[
             E_\omega C\ge B(\eta)-n\log(1/\eta).
 \tag{LP10}
\]
这里 \(\omega\) 允许依两份场和附加私币选出，只需先取 LP2 的边缘。\(C\) 的最低 \(\eta\) 份均值亦受此限。特别在严格低于 LP10 的门槛下，概率至多为 \(\eta\)。这比正部期望有额外内容，因为在单个样本中，负边和正边可以互相抵消。

## 2　每片只缺一口的条件总相关

### 2.1　物理输入和限序

使用 [THN1–8](math_tools/handoffs/2026-12-15/physical-thinning240/README.md)、[SEC4–5](math_tools/handoffs/2026-12-15/physical-sectors238/README.md) 及 [EA9–11](math_tools/handoffs/2026-12-15/physical-arms204/README.md) 的同一历史。四维各向同性基本表示 \(SU(2)\) 原 Wilson，正边概率 Haar，负边取逆，正面各收一次 \(\exp[-\beta(1-\operatorname{ReTr}U_p/2)]\)。真实时间键积分、全部 Gauss 通量动量及重数、共同体积减法、指定相传递和二重提取保持。普通全尾 S1、标准热秩有界、DAP10 正压力峰和 BU28 各指定首分量开窗信号消失是要检验的合取。

\[
 (t,x,y,z)=(4,T,8,32),\quad k=u_jd_N,\quad u_j=2^ju_0,\qquad h=4/n .
 \tag{LP11}
\]
长度以 \(u_j\) 计，每单位 \(k\) 格。先定充分大 \(T\)、任意大的有限 \(n\ge T\)、全部位置、正宽、精度、余量和相容分母，取共同充分晚的原外盒及各盒充分细的格，再升物理层，标记误差后送零。消失量记 \(o_*(1)\)。再增 \(T\)。无条件概率下端写物理下极限，上端用上极限。若要在固定充分大 \(T\) 上加密，先按各 \(n\) 传原限。\(S_t\) 表首根归一的普通 \(t\) 向传递在相应实格长度的幂，\(\pi=S_4(x,x)\,dx/K,\ K=\operatorname{Tr}S_4\)，\(dx\) 为整片 Haar 底。\(w_i=e^{-4E_i}/K\) 的熵为 \(H\)，\(H_\downarrow(\xi)\) 为按 \(w_i\) 由大至小装入质量 \(\xi\) 后 \(-\log w_i\) 的归一均值。沿 [SEC3](math_tools/handoffs/2026-12-15/physical-sectors238/README.md) 有 \(\gamma T\le\log K\le H\le CT\)。

在 \(t_i=ih\) 各读整片 \(X_i=(A_i,G_i)\)，其中 \(G_i\) 为一段沿 \(x\) 长 \(0<g_i\le T/8\) 的完整口，含进出的 \(x\) 键、严格内部的 \(y,z\) 键，绕满 \(y,z\)。各口可错位，允许在口内再缩出正余量。记 \(A=(A_i)_i\)，真联合 \(P\)，\(Q=\pi^{\otimes n}\)，\(I=\log(dP/dQ)\)。给 \(A\) 后 LP1 严格成立，
\[
 f_i=\log S_h((A_i,G_i),(A_{i+1},G_{i+1})) .
 \tag{LP12}
\]
所有 \(f_i\) 都可加依 \(A\) 及 \(G_i\) 或 \(G_{i+1}\) 的任意单点项而不改变 LP2 的观测量。**原抽样仍用原权。**

### 2.2　同一个标记，逐片只付一次

在 [DEN8](math_tools/handoffs/2026-12-15/physical-positive239/Dense.md) 和 THN40 的构造中，保留**标记本身**。对横轴 \(r\) 个非零标记有概率权 \(p_\nu\ge1/(2r)\)、单片律 \(\pi_{\nu,i}\le 2r\pi\)，以及非负次表 \(\Lambda_\nu\) 满足
\[
 \begin{split}
 P^\#=\sum_\nu\Lambda_\nu\le P,\quad
 &\|\Lambda_\nu\|\le p_\nu,\quad
 \|P^\#\|\ge1-C e^{-cT}-o_*(1),\\
 (\Lambda_\nu)_{A,G_i}
 &\le p_\nu \left(\bigotimes_{j}\pi_{\nu,j}\right)_{A,G_i}
                  \quad\text{对所有 }i .
 \end{split}\tag{LP13}
\]
且可同时要求 \(P^\#\) 不超过 THN8 全圆好集上的原次律的投影。这里 \(p_\nu,\pi_{\nu,i}\) 按微移后、削回前的同一标记及条件边缘取。确实 EA10 可同时把任意一个 \(X_i\) 留完整，其余各时刻的 \(A_j\) 依次与整份其余表分开，逐个用自己的条件边缘。当固定 \(T,n\) 时，全部 TV 误差的和也可预先取任意小。对每个标记，把各 \((A,G_i)\) 投影超过相应右边的正差按比例依次削掉，后削不破坏前面的支配。用微移未条件表与 \(P\) 的公共部分同比例削回，移回误差仅在取消条件的原律上付。最后按整圈好集的条件概率再削一次。横轴漏标记与整圈坏集都不乘 \(n\)。

任取 \(0\le\Lambda\le P^\#\)，质量 \(\xi>0\)，归一为 \(\mu\)。下面是关键的有限表不等式，
\[
             \boxed{\mathcal T_\mu\ge
              D(\mu\|Q)-n\log(2r/\xi)\ge E_\mu I-n\log(2r/\xi).}
 \tag{LP14}
\]
不能简单把 LP13 求和抹去标记，再对 \(n\) 个 \(G_i\) 分别收 \((2r)^{n-1}\)。

按 \(d\Lambda/dP^\#\) 同比削量，写 \(\mu=\sum_\nu s_\nu\mu_\nu\) 并保留随机标记 \(J\)，略去 \(s_\nu=0\)。置 \(Q_\nu=\otimes_j\pi_{\nu,j}\)。由 LP13，
\[
 D((\mu_\nu)_{A,G_i}\|(Q_\nu)_{A,G_i})\le \log\frac{p_\nu}{\xi s_\nu}.
 \tag{LP15}
\]
对整片表，逐行条件底为乘积，故有精确等式
\[
 \mathcal T_{\mu_\nu}
 =D(\mu_\nu\|Q_\nu)
    -\sum_i D((\mu_\nu)_{A,G_i}\|(Q_\nu)_{A,G_i})
    +(n-1)D((\mu_\nu)_A\|(Q_\nu)_A).
 \tag{LP16}
\]
有限格上可积性也可由 LP15、\(P\) 密度有界及单片密度有界直接检查。特别 \(\int|\log(d\pi_{\nu,i}/d\pi)|\,d(\mu_\nu)_{X_i}<\infty\)，因为后者由固定倍 \(\pi_{\nu,i}\) 支配。

因 \(Q_\nu\le(2r)^nQ\)，第一项至少为 \(D(\mu_\nu\|Q)-n\log(2r)\)。再用
\[
 \begin{split}
 \sum_\nu s_\nu D(\mu_\nu\|Q)&=D(\mu\|Q)+I_\mu(J:A,G),\\
 \sum_\nu s_\nu\mathcal T_{\mu_\nu}
 &=\mathcal T_\mu+I_\mu(J:G\mid A)-\sum_i I_\mu(J:G_i\mid A),\\
 \sum_\nu s_\nu\log(p_\nu/s_\nu)&\le\log\textstyle\sum_\nu p_\nu\le0 .
 \end{split}\tag{LP17}
\]
共同标记的两项相抵后剩余均非负，得到 LP14。第二个不等式只用 \(D(\mu\|P)\ge0\)。

### 2.3　筛选可以碰到坏场

一般 \(\mu\le P/\eta\)，\(0<\eta\le1\)。交于 LP13 令 \(\Lambda=\min(\eta\mu,P^\#)\)，则 \(\xi\ge\eta-Ce^{-cT}-o_*(1)\)。\(\mu\) 是按权 \(\xi/\eta\) 取 \(\Lambda/\xi\) 与余部的混合。用 LP17 第二式的二值版，舍余部至多另亏 \(\log 2\)。由 THN18 及 THN24 第一行可得。该行只需 THN22 和整圈好集，在这里用 LP13 削量即可。具体地，
\[
 \boxed{\displaystyle
 \frac{\mathcal T_\mu}{n-1}\ \ge\
 H_\downarrow(\eta)+(1-C_\eta e^{-cT})\log(n/T)-C_{\eta,r}(1+T^2/n)
                 =:\mathcal L_\eta .}
 \tag{LP18}
\]
确实 \(\xi H_\downarrow(\xi)\ge\eta H_\downarrow(\eta)-C_1T(\eta-\xi)-\epsilon_{C_1T}\)，尾项按 THN18 一致指数小。各 \(C_\eta,C_{\eta,r}\) 可在下文吸收只依下标的常数。特别在 \(\eta=1\) 取完整熵 \(H\)。如需完全保留加密项的系数，可在 LP14 直接限于 \(P^\#\) 的 \(\eta\) 份，最后把整圈坏场质量补回概率误差。

由 LP10 得第一个直接检验。对两份补全的任意筛选质量 \(\eta\) 有
\[
 \frac{E_\omega C}{n-1}\ \ge\ \mathcal L_\eta
             -\frac n{n-1}\log(1/\eta).
 \tag{LP19}
\]
在下端与事件门槛之间留任意小正余量即得 LP2 的低分位结论。引言的归一须再乘 \(1-1/n\)，因 \(H=O(T),n\ge T\)，差额可吸收进常数。任意固定的 \(\eta\) 足够，不能令 \(\eta\) 未经检查就随格趋零。

## 3　只给两个缺口，只算一条带

取两张片 \(X,Y\)，时距 \(h=4/N,\ N\ge T\)，各挖一个口。这里 LP1 的行数为二，\(N\) 是时间分母。先按普通整圆读 \(X,Y\) 得 \(P_h\)，按 LP2 用同一份余片 \(A\) 补两次得 \(\Gamma_h\)。设
\[
 C_h=\tfrac12\log
 \frac{S_h(X,Y)S_h(X',Y')}{S_h(X,Y')S_h(X',Y)} .
 \tag{LP20}
\]
注意 \(X,Y\) 的私口可相距近半个 \(x\) 周期，\(X,X'\) 只在第一口有差，\(Y,Y'\) 只在第二口有差。此量**不含**长回程。为书写简便令
\[
 B_\eta(h,T)=H_\downarrow(\eta)
       +(1-C_\eta e^{-cT})\log(N/T)-C_{\eta,r}(1+T^2/N).
 \tag{LP21}
\]
由 LP13–18 逐字用于两片，THN24 换为 THN35，有
\[
     \mu\le P_h/\eta\quad\Longrightarrow\quad
       I_\mu(G_0:G_1\mid A)=\mathcal T_\mu\ge B_\eta(h,T).
 \tag{LP22}
\]
保留的是**原片信息**，给 \(A\) 后重新求条件律。不能把两张片上的分开补全换成给 \(A\) 后两私口独立。

### 3.1　长回程的精确处理

在同一对片上定义比较概率 \(R_h\) 及归一量 \(M_h\)，底为整片 Haar 平方，
\[
 \begin{split}
  D_h(x)&=S_{4-h}(x,x)^{1/2},\\
  R_h(x,y)&=D_h(x)S_h(x,y)D_h(y)/M_h,\qquad
  M_h=\langle D_h,S_h D_h\rangle ,\\
  P_h(x,y)&=S_h(x,y)S_{4-h}(y,x)/K\le (M_h/K)R_h(x,y),\\
  0\le\log(M_h/K)&\le\log(Z_{4-h}/K)\le(h/2)\log(Z_2/K)\le C hT .
 \end{split}\tag{LP23}
\]
只用长回程核的 Cauchy、短传递的收缩及普通迹的对数凸性。\(R_h\) 只在比较中出现。

若 \(\omega\le\Gamma_h/\eta\)，对称化后取 \(\mu\)。LP7–9 可以把**对数及其对照密度**都换成 \(R_h(\cdot\mid A)\)，拼出的 \(m,\zeta\) 仍按原 \(\omega\) 定义。因 \(n=2\)，LP7 中扣去的端对费用恰为 \(j\)。于是
\[
 \begin{split}
 E_\omega C_h
   &\ge \mathcal T_\mu-D(\mu\|R_h)-j\\
   &\ge B_\eta(h,T)-\log(1/\eta)-\log(M_h/K).
 \end{split}\tag{LP24}
\]
第一行把条件 KL 放大到全部 KL。第二行用 \(D(\mu\|P_h)+j=a+b+j\le d\)。\(R_h\) 的其余各项都在交叉差中逐点消掉。尤其
\[
 \limsup_*\ \Gamma_h\!\left\{
     C_h<B_\eta(h,T)-\log(1/\eta)-C hT-\delta
                       \right\}\le\eta \qquad(\delta>0).
 \tag{LP25}
\]
在接近满份额及固定 \(\eta\) 两种情形，LP24 都给最低那份的**有符号**平均。全均值可取 \(H\)。相比从两条独立圆分别扣坏尾，这里只要一次 LP13，也可任意预选两个相隔的缺口。

### 3.2　一个可分辨的负尾

令 \(\sigma\) 只换两份的后一口。真律满足
\[
 d(\sigma_\#\Gamma_h)/d\Gamma_h=
 e^{-2(C_h+C_{4-h})},\qquad
 E_{\Gamma_h} e^{-2(C_h+C_{4-h})}=1.
 \tag{LP26}
\]
\(C_{4-h}\) 是同样补全上的长带。单独 \(C_h\) 的指数并无此归一。另由对数非负变分和 LP9，有
\[
 E_{\Gamma_h}\exp(-C_h)
   \le M_h/K .
 \tag{LP27}
\]
确实对任意筛选密度，LP24 第一行、LP5 和 LP23 给
\(-E_\omega C_h-D(\omega\|\Gamma_h)\le \log(M_h/K)\)；取归一的指数倾斜即可。此式有限格成立，不用开窗或物理分支。故 \(E(C_h)_-\le1+\log(M_h/K)\)，尾阈值 \(s\ge0\) 的概率至多 \((M_h/K)e^{-s}\)。LP26 本身不能给出对单带的这个结论。

## 4　允许带符号的拟合，保留重叠的代价

### 4.1　任意正试表的双份检验

令 \(S\) 为任一比较概率，给 \(A\) 的密度有 LP1 的形式，把各势换成 \(l_i\)，定义 \(C_l\) 如 LP2。LP7–9 的另一直接结论是
\[
 \boxed{\quad
 D(\mu\|S)\ \ge\ \mathcal T_\mu-E_\omega C_l-nj .
 \quad} \tag{LP28}
\]
\(\mu\) 是 \(\omega\) 的对称边缘，\(D(\mu_A\|S_A)\) 可另加在右。各项按 \(\mu\) 的支撑理解，若交叉处试核为零则须先作正则化。取 \(\omega=\Gamma,\mu=P\) 无 \(j\) 项，得到含真实交叉平均的下界。若要用**重叠**，设 \(\operatorname{ov}(P,S)=\int\min(dP,dS)\ge\eta\)，在公共次表上取质量 \(\eta\) 归一为 \(\mu\)，则
\[
 D(\mu\|S)\le\log(1/\eta),\qquad
 \omega=\mu_A\otimes\mu_{G\mid A}^{\otimes2},
 \quad D(\omega\|\Gamma)\le2\log(1/\eta),\quad j=0 .
 \tag{LP29}
\]
于是 \(E_\omega C_l\ge(n-1)\mathcal L_\eta-\log(1/\eta)\)，两片版为 \(B_\eta(h,T)-\log(1/\eta)\)。上式没有给 \(\omega\) 相对 \(\Gamma\) 的统一密度上界。不能只在 \(\Gamma\) 有利的样本上选试核。

反过来，若给 \(A\) 后所有对数势都可写成只依一个私口的项之和，全部交叉差归零，拟合概率将是条件积。允许依全部 \(A\) 重新选函数，故可任意改变余片边缘。在交替两处窄口时，任何在 \(x\) 圆上的支架直径严格小于两口间距的势，都至多碰到相邻两口中的一处。这里仍要求仅有 LP1 所列相邻时间带项，没有把长时间间隔的同口相互作用算成单点。可无代价叠加许多项，不要求一致可积。

### 4.2　一个切口或一圈切口

对两栏概率 \(s\) 写 \(\mathcal N(s)\) 为给左预测右的条件期望算子的迹范数，底用其**自身**两栏边缘。若普通秩为 \(R<\infty\)，有 \(1\le\mathcal N\le R\)。对另一概率 \(m\)，
\[
                 I_m(\text{左}:\text{右})
                     \le D(m\|s)+\log\mathcal N(s).
 \tag{LP30}
\]
确实由 [TSL30](math_tools/handoffs/2026-12-15/physical-slit240/README.md) 的奇异向量平方包络，有概率 \(q_1,q_2\) 使 \(s\le\mathcal N(s)q_1\otimes q_2\)。相对 \(q_1\otimes q_2\) 的 KL 至少为互信息。该论证可逐 \(A\) 作，迹范数由有限可测划分上确界给出，无需挑选随 \(A\) 可测的谱基。只需给 \(A\) 的 \(s\) 为概率，容许带符号有限分离式和零元。

故在 LP29 的公共部分上，对于任意给余片后的两口试表 \(S(\cdot\mid A)\)，
\[
 E_{\mu_A}\log \mathcal N(S(\cdot\mid A))
           \ge B_\eta(h,T)-\log(1/\eta).
 \tag{LP31}
\]
可把左侧换成对所有 \(A\) 的统一秩上端的对数。对极少数底取很大秩的情形，可先从公共次表丢去这些底，用剩余质量重做。注意 LP31 分母中的边缘与原普通片边缘 \(\pi\) 不同。

在 \(n\) 圆上，不要求拟合的 \(S\) 来自一个平移不变核。若给 \(A\) 的拟合律有如下乘积式，为每边指定普通分离秩上端 \(R_i=R_i(A)\)，
\[
      S(dg\mid A)\propto
       \prod_{i=0}^{n-1} L_i(g_i,g_{i+1};A)\ \prod_i d\eta_i(g_i),
       \qquad \operatorname{rank}L_i\le R_i .
 \tag{LP32}
\]
要求整体非负，每次有限展开后各项可积。沿最小秩边切开，把它编号为 \(n-1\)。对 \(1\le j<n\)，将 \(G_j\) 对 \(G_{<j}\) 展平，积掉其余各口。只需展开 \(j-1,n-1\) 两边，所得秩至多 \(R_{j-1}R_{n-1}\)。给 \(A\) 后写 \(U=G_{<j},V=G_j\)。用 LP30 时取 \(m=\mu_{UV}\)，比较表特别取为 \(s=\mu_U S_{V\mid U}\)。此表由 \(S_{UV}\) 逐行乘 \(d\mu_U/dS_U\) 得到，故秩上界不变。无界乘子可先有界截断归一，取 TV 极限，所有有限划分的矩阵秩上界保持，故算子秩界也保持。这样 LP30 中每一笔 KL 只付给前缀的条件增量，链式相加给
\[
 \begin{split}
 \mathcal T_\mu\le{}&D(\mu\|S)
       +E_{\mu_A}\big[\textstyle\sum_i\log R_i+(n-2)\min_i\log R_i\big],\\
 \operatorname{ov}\ge\eta\quad\Longrightarrow\quad
 E_{\mu_A}\left[\frac{\sum_i\log R_i+(n-2)\min_i\log R_i}{n-1}\right]
    &\ge\mathcal L_\eta-\frac{\log(1/\eta)}{n-1}.
 \end{split}\tag{LP33}
\]
对有界的可测分离表可逐底按最小编号解平局。某一边为积时没有第二项，全部秩至多 \(R\) 时左边至多 \(2\log R\)。对于 LP20 应用 LP31 时，只付一次 \(\log R\)。特别 LP23 本身是可比拟合，逐 \(A\) 的秩取自原短带 \(S_h\) 在两私口上的分离秩，故
\[
 E_{(P_h)_A}\log\mathcal N(R_h(\cdot\mid A))
  \ge H+(1-Ce^{-cT})\log(N/T)-C_r(1+T^2/N).
 \tag{LP34}
\]
这里用 LP30 及 \(D(P_h\|R_h)\le C hT\)，无需高重叠假设。

若 \(S\) 是给 \(A\) 再取公共变量 \(Y\) 后独立生成各私口，另有
\[
 \mathcal T_\mu\le D(\mu\|S)+(n-1)H_{\mu^+}(Y\mid A).
 \tag{LP35}
\]
把 \(S\) 的后验核补到 \(\mu\) 上得 \(\mu^+\)，联合 KL 不变。给 \(Y,A\) 的条件总相关至多这笔 KL，去掉 \(Y\) 至多付 \(n-1\) 份条件熵，由 LP17 第二式和数据处理得。此处 \(Y\) 离散，费用读在公共部分的后验，不能未经换算用候选自己的平均。若同一试表同时满足 LP32 和给 \(A,Y\) 后各口独立，两界可取强者。仅有一边能由公共变量分解不足以用 LP35。

## 5　给整圈余片后，仍能只测预定的一条带

LP25 只给两张余片。现在回到 LP11–13，将**全部** \(A_i\) 都给出。条件抽两份的实验已经变了。下述估计不随给出的余片数再损失 \(\log n\)。

### 5.1　单个交叉端对的费用

取 \(\theta=dP^\#/dP\)，并令
\[
 d\Gamma^\#=\theta(A,G)\theta(A,G')d\Gamma,\qquad
 \|\Gamma^\#\|\ge1-2(1-\|P^\#\|).
 \tag{LP36}
\]
对任意对称 \(\omega\le\Gamma^\#/\xi\) 及其一份边缘 \(\mu\)，记 \(j\) 如 LP5。由 LP13，
\[
 \begin{split}
 M_{-i}&=\sum_\nu p_\nu(\otimes_{l\ne i}\pi_{\nu,l})_{A_{-i}},\\
 P^\#_{X_i,A_{-i}}&\le 2r\pi\otimes M_{-i},\\
 R_i:=D(\mu_{X_i,A_{-i}}\|\pi\otimes\mu_{A_{-i}})
     &\le\log(2r/\xi).
 \end{split}\tag{LP37}
\]
这里 \(M_{-i}\) 是次概率，第二行先用单片支配，最后一行舍去非负的 \(D(\mu_{A_{-i}}\|M_{-i})\)。

对不同 \(i,l\) 及交叉律 \(\lambda=\mathcal L_\omega(X_i,X'_l)\)，
\[
 \begin{split}
 I_\omega(X_i:X'_l)
 &\le I_\mu(X_i:A_{-i})+I_\mu(X_l:A_{-l})+j,\\
 D(\lambda\|\pi\otimes\pi)&\le R_i+R_l+j.
 \end{split}\tag{LP38}
\]
先在第二端附上 \(A_{-i}\)，再把第一端拆为 \(A_i,G_i\)。中项 \(I(A_i:X'_l\mid A_{-i})\) 至多为 \(I_\mu(X_l:A_{-l})\)，因为 \(A_l\) 已含在 \(X'_l\) 中。余项 \(I(G_i:G'_l\mid A)\le j\)。第二式只需补上两个单片边缘 KL。

取 \(l=i+1\)，按 THN37 对 \(F_h=S_h/\sqrt{\pi\pi}\) 有
\(E_\lambda\log F_h\le2\log(2r/\xi)+\log(1/\xi)\)。原对在 \(\mu\) 下用 THN35，因为 \(\mu\) 来自整圈好集上质量为 \(\xi\) 的次律。故**同一** \(\omega\) 下每一预定 \(i\) 均有
\[
 E_\omega c_i/2=E_\mu\log F_h-E_\lambda\log F_h
 \ge H_\downarrow(\xi)+\log(n/T)-C_{\xi,r}(1+T^2/n).
 \tag{LP39}
\]
筛选可依 \(i\) 另取，常数对 \(\xi\ge\eta/2\) 一致。低值事件与 \(\Gamma^\#\) 取交，\(\xi\ge\eta-2Ce^{-cT}-o_*(1)\)，由 THN18 补回热项，故
\[
 \limsup_*\Gamma\{c_i/2<
    H_\downarrow(\eta)+\log(n/T)-C_{\eta,r}(1+T^2/n)-\delta\}
       \le\eta,\qquad \delta>0 .
 \tag{LP40}
\]
这是一条预定边的概率，不是所有单边的最小值。按同一概率预算不得把边数乘进去再宣称原常数不变。用坏边数的期望和 Markov 则可控制坏边比例。

### 5.2　只取两条边就能付负尾

偶数条预定边组成的非空集合 \(D\) 是圆图的一条割，沿圆遇到 \(D\) 就把顶点两色切换一次。交换其中一色顶点的两份补全得
\[
 E_\Gamma e^{-\sum_{i\in D}c_i}=1.
 \tag{LP41}
\]
这一步对任意正圆成立，圆长可以是奇数。两点圆的两条平行边同时交换。因而坏部上这笔和的负部积分至多为一。给任意 \(\omega\le\Gamma/\eta\)，在质量 \(\eta\) 上截交 LP36，按 LP39 对所选边加总，再用 LP41，得
\[
 \frac{1}{2|D|}E_\omega\sum_{i\in D}c_i\ge
      H_\downarrow(\eta)+(1-C_\eta e^{-cT})\log(n/T)
                    -C_{\eta,r}(1+T^2/n).
 \tag{LP42}
\]
标记误差及 \(\eta-\xi\) 对热项的损失仍用 THN18。取两条边即可读有符号的原律平均。单条边没有 LP41，LP40 没有声称它的原律负尾一致可积。LP6 则适用于未限于固定份额的 KL 倾斜，不需要物理开窗输入。

## 6　两项不能删去的损失

### 6.1　可逆闭合的系数

偶数 \(n\ge4\) 取二态正圆 \(p(g)\propto\exp(K_0\sum_i g_i g_{i+1})\)，令 \(t=\tanh K_0\)，筛选律使两份分别为常数列 \(X{\bf1},Y{\bf1}\)，两公平号相关 \(t\)。由配分函数 \((2\cosh K_0)^n(1+t^n)\) 直接有
\[
 \begin{split}
 \mathcal T_\mu&=(n-1)\log2,\quad
 j=K_0t-\log\cosh K_0,\qquad E_\omega C=nK_0(1-t),\\
 \mathcal T_\mu-b-E_\omega C&=nj-\log(1+t^n).
 \end{split}\tag{LP43}
\]
当 \(t\downarrow0\)，余项为 \(o(j)\)。故保留 \(b\) 系数一时，LP6 的 \(n\) 不能降低。对 \(n=2\)，LP7 降至 \(j\)，此时上述比值在 \(t\downarrow0\) 趋零，要改取 \(t\uparrow1\) 才趋于一。另可固定 \(K_0>0\)，将两份的相关改成 \(\tanh(2K_0)\)，则 \(\mathcal T_\mu-b-E_\omega C=j\) 精确。

### 6.2　闭合一边的秩费用

固定 \(n\ge3\)。下面构造一族严格正条件表，每条边普通秩至多 \(R\)，所有节点几乎都读到同一个含 \((2-o(1))\log R\) 信息的标签。因此 LP33 中 \(2\log R\) 的系数二一般必要。

令 \(m\to\infty,\ a=2^{m}\)，取整数底 \(B=na\)，\(D_0=B^m,\ R=2nD_0\)。把 \(\{0,\ldots,a-1\}^m\) 按到原点的平方距离分层，取最大一层，按 \(B\) 进位映成步长集 \(D\)。则
\[
 |D|\ge a^m/(ma^2+1)=R^{1-o(1)},\qquad
 \sum_{i=0}^{n-2}d_i=(n-1)d_{n-1},\quad d_i\in D
       \ \Longrightarrow\ d_0=\cdots=d_{n-1}.
 \tag{LP44}
\]
因每位都无进位，等式逐坐标成立，球面上严格凸即可。这里用的只是等范数向量。

第 \(i\) 个节点可读一对 \((a_i,b_i)\in\{1,\ldots,R\}^2\)，前 \(n-1\) 个节点限于 \(b_i-a_i\in D\)，末节点限于 \(a_i-b_i\in\{(n-1)d:d\in D\}\)。相邻权
\[
 L_i=\begin{cases}1& b_i=a_{i+1},\\ \epsilon& b_i\ne a_{i+1} .\end{cases}
 \tag{LP45}
\]
其秩至多 \(R\)。取零误差极限后，非零的列全由一个起点和一个共同步长决定，反过来给任一节点可读回两者。至少有 \((R/2)|D|\) 条等权列，因为起点在前半段时都放得下。总数至多 \(R^2\)。各取 \(\epsilon=R^{-4n}\)，坏列质量至多 \(R^{2n}\epsilon\)。分出成功位后，LP17 给
\[
              \mathcal T_P/(n-1)\ge (2-o(1))\log R .
 \tag{LP46}
\]
以常数底计数或逐节点均匀底给出同一概率。故即使只选正表，闭合的第二份费用也不能统一去掉。

还可把 LP45 放进一张真的正半群**再条件于指定节点种类**。取节点集的不交并，共 \(D_*\) 个状态。对不同种类的相邻点用 LP45 作对称非对角率，其他非对角率取 \(\epsilon\)，补成行和零的 \(G\)。\(B_*=I+\lambda G\)，其中 \(0<\lambda\le\epsilon/(16D_*^2)\)。则
\[
  \|\log B_*-\lambda G\|_\infty
    \le (2\lambda D_*)^2/(1-2\lambda D_*)<\lambda\epsilon .
 \tag{LP47}
\]
范数取最大绝对行和。\(B_*\) 正定，主对数行和零且非对角全正，所以 \(B_*^t\) 对一切实 \(t>0\) 逐元严格正。给第 \(i\) 点的种类为 \(i\)，则每条边的 \(\lambda\) 抵消，条件表恰为 LP45。所给事件可以极稀有，故该例不排除在**原平衡典型余片**上改进 LP33，更不涉及同史 Wilson 的几何。

## 7　原史、可反驳点和复算

* 对 LP11，按 [THN §1](math_tools/handoffs/2026-12-15/physical-thinning240/README.md) 取四维各向同性基本表示 \(SU(2)\)，正向原边用概率 Haar，每正面实半迹一次，权 \(\exp[-\beta\sum_p(1-\operatorname{ReTr}(U_p)/2)]\)。保留所有真实时间键、点规、完整普通 Gauss 表、动量和中心重数。沿相同的正峰选列保留指定支撑相，横轴标记仅用于估计。若 \(n\) 不整除 \(4k\)，LP11 各时刻在同一格上分别就近取整，逐带用真实幂。各边高趋同一正 \(h\)，THN20 用实际距离，THN35 用实际短传递，传原限后 LP18、25、40、42 不变。需要在同一格把**同一个开核**重复代入时，用 [RSE](math_tools/handoffs/2026-12-15/physical-resolvent241/Extra.md) 的留段版。
* 若沿本分支能把 LP20 的有符号均值做到 \(o(T)\)（取 \(N\ge T^2\)），或用给余片后两口分离秩 \(\exp(o(T))\) 的非负表在重叠量上保住固定份额，则该分支被否定。固定充分大 \(T\) 后另增 \(N\)，任取固定份额确定 \(T\) 的下限，\(o(\log N)\) 或 \(N^{o(1)}\) 分别也够。[RSV、RSE](math_tools/handoffs/2026-12-15/physical-resolvent241/README.md) 另把单个开矩形的有限秩上包与普通横向正迹联系，必要费用可增长至 \(1/h\) 量级。
* [CAS](math_tools/handoffs/2026-12-15/physical-cascade241/README.md) 是两份**独立原圆**的时向细分，不能把这里的共同余片误作独立。[CLR](math_tools/handoffs/2026-12-15/physical-column241/README.md) 用另一项有明确前提的局部恢复试验。
* 没有得到与这些条件冲突的原 Wilson 上端。紧致 \(U(1)\) 仍需原通量与普通热谱，三色 Maxwell 的局部横向信号在 [BFR](math_tools/handoffs/2026-12-15/physical-bandfree237/README.md) 存活，不能直接沿用开窗消失。自由纵模在方盒 \(x=Y\) 时 \(YE=2\pi\)，固定 \(Y\) 再令 \(x\to\infty\) 时该模趋零。Banks–Zaks 与热边界 \(\mathcal N=4\) 的物质、热迹和缝均需独立检查。固定临界长度 \(Z_c\) 满足 \(Z_c/u_j\to0\)，并不在此处任一固定正比例菜单中。本文没有单靠半群正性排除这些模型。
* [程序](math_tools/handoffs/2026-12-15/physical-loops241/check.py) 从整列坐标枚举桥、选择和改权，重算 168 组可逆闭合、180 个共同标记、1,440 组两片筛选、1,240 个偶割（含空割）、200 个闭环候选和 600 个前缀、24 张二态表、36 组整数步长计数及 36 次实幂。浮点检查用于核符号与分母，不替代解析证明。[Lean](math_tools/handoffs/2026-12-15/physical-loops241/Audit.lean) 核 42 项有限和、KL 拆分、裁剪及秩费用所需的有限引理，未形式化条件分解、谱极限与物理结论。没有启动生产链。
