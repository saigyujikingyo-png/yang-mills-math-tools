# 第 197 轮　一张原片上一个缺段的双向热核与两张墙的三种谱

2026-12-20，诺特，式号 NFC。接 [RC4、16、22–33](../physical-recurrence196/README.md)、[NFD58–78](../physical-fold196/README.md)、[ESP4、17、48、59](../physical-spine195/README.md)。

**远片。** 在中截面时间带之外取完整原片 \(T=(H,G)\)，给余片 \(H\) 和已读资料。把普通热核 \(W_b(T,S)\) 在给定 \(H\) 后按 \(G:S\) 分行列，记第 \(r\) 根以后的奇异值平方和对 \(H\) 的积分为 \(D_r\)。朝两向离开 \(T\) 的核用同一张表逼近。即使给整批小框的时间墙，缺段与整批中截面的**实得对数尾和不截断的条件互信息**都有上端，只需 \(D_r\) 和一次权总量 \(W\)，见 NFC14、16–19。这里没有将换律误差乘裸格熵。另给条件生成表，测单个门槛时可把热核换成物理低窗投影。远片上的增益只在按号预测失守的根上有 RC 的下端，小增益本身不排除可辨支。

**本带。** 把缺段改放在中截面自己的时间墙。得到一个能直接排支的检验。只用同一个高 \(2h\) 的普通拼圆，有三种分行列的方法。

* 给完整两墙，取真桥中截面对成对短端。
* 在一张墙上只缺一个短段，给该段以外的两墙，取这一个缺段对中截面。
* 两个短段在同一张墙上，另一张墙完整。取普通热核本身，把这一张墙的两个短段互作行列。

后两项均可先公开缺段里一张贯穿全部顶点的图。若 \(U=\log W\to\infty\)，第 \(\lfloor e^{cU^2}\rfloor\) 根以后的三种平方尾合计必达 \(c'W^2\)。短段可取宽 \(\asymp U^{-1/3}\)，左右可错开。若只愿验前两种表，缺段改成一条绕外侧的连续长弧即可。见 NFC42–46。另在 NFC76–87 把辅助片移到半带，在同一普通拼圆上只检验超过最优输出密度指定倍数的部分，得到不需要小谱尾的判据。最后一项的分行列和远片不同，即使同一张正热核也不可互换。

**反查。** 在严格正、两向均有非负谱的二维有限群单面模型上，NFD78 的每个乘积包络都可有大尾，同时远片 \(D_r=0\)，真实补片信息也为零。加上二元中心因子，沿同一扭转圆精确计一次变号权，也有这一分离。此时本带的三种平方尾在同一秩下分别为小、大、大，第三项即使几乎全在尾上也不推出同片大信息。换成二面体因子，两轴整片物理热谱和中心翻转完全相同，三尾在同一秩却全为零，见 NFC62–75。没有得到纯四维 Wilson 的三种尾之和为小量，未证正隙。

## 一　试验和原史

沿[同史输入](../physical-stride168/INPUT.md)。四维基本表示 \(SU(2)\) 纯 Wilson，正边底概率 Haar，反边取逆，正向基本面一次，\(\Re\) 表半迹。保留原指定相、同一裸历史、共同四体积扣除和完整 Gauss 热表，含真实动量、通量与整数重数。\(u_n=2^n u_0\)，在空间 \(u_n(4,8,32)\) 取首根归零的全迹 \(K_n\)。工作方圆 \(La_{\rm lat}=16u_n\)，每周记一。只取普通 S1 全尾的如下分支，
\[
 dP\propto e^{\beta\sum_p\Re U_p}\prod_e dU_e,\quad
 X=K_n(1)^2/K_n(2)\to\infty,\qquad
 X\{K_n(1)K_n(3)/K_n(2)^2-1\}=O(1),\qquad \beta=O(\log L).
 \tag{NFC1}
\]
时间整片为 \(Z_t\)，外号 \(i=F_t(Z_0,Z_{1/8})\)，\(p_i=P(i),\,P_i=P(\cdot\mid i)\)。沿 [SS12–14](../physical-sheet186/JUMP.md)、[SS21、27](../physical-sheet186/RATES.md) 和 [NT4–7](../physical-transfer188/README.md)，在同一平坦空间中心 \(g_c\) 下用移动号的真实一次权 \(a_i=a_{g_ci}\)，先去小先验 \(p_i<c/X\) 的号及搭档、常数个异常列及其搭档。内室 \(Y_0\) 绕满 \(y,z\)，在 \(0<t<1/8\) 内的 \(t,x\) 两宽严格小于 \(1/16\)，留固定正余量。中心截口、标架同移，TV 为事件上确界。固定 \(\delta>0\)，
\[
 S_\delta=\{i:g_ci\ne i,\ {\rm TV}(P_i^{Y_0},P_{g_ci}^{Y_0})\ge\delta\},
 \quad W=\sum_{S_\delta} a_i\to\infty,\quad U=\log W,\quad
 \sum a_i^2\le C,\quad \pi_i=a_i{\bf1}_{S_\delta}/W,\quad
 \Sigma=\sum_i\pi_iP_i .
 \tag{NFC2}
\]
先取 \(I\sim\pi\)，再按 \(P_I\) 抽一根。若平坦中心只翻 \(x\)，可把割挪到室外，NFC2 的可辨支为空。除去常数个号的总一次权 \(O(1)\) 只在概率比较中用 \(O(W^{-1})\) 补回。所有不截断积分对明确指定的保留集使用。

取时间带 \([t_0,t_0+h]\)，居于外号两片之间，留正余量。两张完整时间墙合为 \(\mathcal D\)，在 \(|x|\le d\) 上的全部切向边合为 \(D_d\)。同带的 \(x=\pm d\) 两短端合称 \(X_d\)，\(V=X_0\) 只计一张，均保留全部时间键，去掉时间墙已给的角边。\(D=D_d,\ A=X_d\)。给四壁的中截面真密度记为 \(k_D(V\mid A)\)，它在 \(P,P_i,\Sigma\) 下相同。使用自然对数和各自余边的 Haar 底，
\[
 \imath(B:C\mid J)=\log\frac{p(B,C\mid J)}{p(B\mid J)p(C\mid J)},\qquad
 \Pr\{\imath<-s\}\le e^{-s},\qquad Z_I=\log\frac{k_D(V\mid A)}{P_I(V\mid D)} .
 \tag{NFC3}
\]
分子、分母由同一个试验取边缘。负尾直接在真根上积分密度比的倒数。对有密度的其他公共资料也如此。

各有限物理前缀先定精度、余量、整数和有限布局菜单，再在足够晚的外盒上取足够细的相容偶格。先加细、扩外盒，最后增长物理层。\(W\le C\sqrt X\) 可外包菜单，允许 \(L\ge X^4\)。热核 \(W_b\) 沿时间，迹 \(Z_b^{\rm th}=\operatorname{Tr}W_b\)，不另作小圆首根归零。分点、反射、平移和拼接均为真整步，需半步时预设偶倍。正性只用在真步核。\(h,b\ge H_0U^{-1/3}\) 及其文中固定倍数处先取 \(H_0\) 足够大。由 [B1](../physical-bands140/README.md)、[G3](../physical-group120/README.md)、[CX4](../physical-cone126/README.md)，在所用有界正时长上
\[
 \begin{gathered}
 \Pi={\bf1}_{\lambda\ge-1},\quad W_b:\ e^{b\lambda},\quad
 m=\operatorname{rank}\Pi=X+O(1),\quad \|W_b\|_{\rm op}\le C,\quad
 \sum_\Pi\lambda^2\le C,\\
 |Z_{2b}^{\rm th}-X|+\|W_b-\Pi\|_{\rm HS}^2\le E_b,\qquad
 E_b=C e^{C(1+b^{-3})},\qquad E_b+E_{b/2}\le W^{1/2}.
 \end{gathered}\tag{NFC4}
\]
只需有限种常数，增大 \(H_0\) 同时满足。记 \(s_j(B)\) 为核的降序奇异值，不足补零。对按公共资料 \(u\) 分开的平方可积核，以下记
\[
 {\cal T}_r(B)=\int\sum_{j>r}s_j(B_u)^2\,du
   =\inf_{\operatorname{rank}F_u\le r}\int\|B_u-F_u\|_{\rm HS}^2\,du .
 \tag{NFC5}
\]
底 \(du\) 由每处明确指定。等号对逐核保留奇异向量取到，反向由将任一秩 \(r\) 列空间投出并用迹变分。可测性可用两侧可数稠密简单函数的有理有限秩和，取首个使误差在逐点下确界加 \(\epsilon\) 内者，再送 \(\epsilon\downarrow0\)。条件 Haar 底随已知图变化时用同一可数生成族在各底下稠密，或逐次 Gram 正交化。以下改变分行列均经 Fubini，不改变平方总积分。

## 二　两个给定公共资料后的代数检验

### 2.1　投影一个振幅

给定公共资料 \(c\)。设实际联合密度 \(p(x,y)=\sum_\xi|\psi(x,y,\xi)|^2\)，辅助坐标也可用积分，\(\|\psi\|_2=1\)。令 \(P_c\) 是只在 \(x\) 坐标上的正交投影，秩至多 \(r\)。记全体平均遗漏 \(\eta=E_c\|(1-P_c)\psi\|_2^2\)。对真信息密度 \(z=\imath(x:y\mid c)\) 有
\[
 \boxed{\quad
 \Pr\{z\ge l\}\le(\sqrt\eta+\sqrt{r e^{-l}})^2,\qquad
 E[\min\{z_+,M\}]\le\log r+5+\eta M\quad(M\ge0,\ r\ge1).
 \quad}\tag{NFC6}
\]
确实高值事件 \({\cal H}\) 的每个反向截面满足 \(\int_{{\cal H}^x}p_y\,dy\le e^{-l}\)。令 \(e_j\) 为投影空间正交基，由逐 \(y,\xi\) 的 Cauchy，
\[
 \sum_\xi|P_c\psi(x,y,\xi)|^2\le p_y(y)\sum_{j\le r}|e_j(x)|^2,\qquad
                 \|{\bf1}_{\cal H}P_c\psi\|_2^2\le re^{-l}.
 \tag{NFC7}
\]
积分时用真 \(p_y\)，高值集合不重算。对全部 \(c\) 的平方积分开根作三角即得首式。从 \(\log r\) 起积分，交叉项和末项各不超过四和一。若要生成近似联合表，将投影后的振幅在各 \(c\) 下归一，零范时填独立行。平均平方 Hellinger 距离至多 \(2\eta\)，平均一范误差至多 \(2\sqrt{2\eta}\)。前式因归一投影与原向量内积为 \(\|P_c\psi\|\)，且取各格辅助范数为收缩。生成表非负，实振幅平方后的普通分离秩至多 \(r(r+1)/2\)。这没有把普通秩称为非负分解秩。

### 2.2　先保留两端，再取有符号表的模

允许 \(x,y\) 各自还有私有坐标，\({\cal H}\) 只要求每个 \(y\) 的 \(x\) 截面在真边缘下质量至多 \(e^{-l}\)。有可积的复表 \(F(x,y)\)，秩至多 \(r'\)，写 \(q=|F|\)，不要求归一。对每个 \(x\)，\(\xi(x)\) 为该行 \(q\) 在事件内的占比，零行取零。行空间一范数单位球内取行列式模最大的基，换一行知任一单位行的每个系数模至多一。逐基行按 \(p_x\) 积分，得
\[
 \int p_x\xi\le r'e^{-l},\qquad
 \int_{\cal H}\min(p,q)\le
     \int\min(p_x,\xi q_x)\le\sqrt{r'e^{-l}\int q}.
 \tag{NFC8}
\]
这也是 [SH20–22](../physical-shield191/README.md) 的行空间论证。若只需一范误差，逐行用 \({\bf1}_{\cal H}-\xi(x)\) 对 \(q\) 积分为零，可将末端换为 \(r'e^{-l}+\int|p-q|\)。允许条件底有公共乘子，不允许用一向隐藏变量去选另一向的行空间。

## 三　同一张热核，朝两边各用一次

### 3.1　准确外弧权

先看 RC 的远片。取 \(T=Z_a\) 在两外片间。其两侧相距 \(b\) 处的整片为 \(S,S'\)，\([a-b,a+b]\) 在外片之间并留固定正距。目标记录 \(Y\) 和其它公开记录 \(J\) 全在此外，可读 \(S,S'\) 本身的部分。也可附加给号后独立的任意样本，核由原 \(I\) 指定。要读的 \(T\) 片切为 \(H,G\)，其中 \(G\) 是一处缺段。对 RC22 取 \(J\) 为 \(D\)、其余辅助资料和其余片的公开部分。对 RC28 的单圆，\(J\) 含整批 \(D_j\)。RC32 的独立试验不把其余框放进这只原圆。

令 \(\kappa_i=a_i/(Z_1^{\rm th}p_i)\) 于保留集，别处为零。未归一外弧权 \(B(S',S;dJ\,dY)\) 在从 \(S'\) 到 \(S\) 的余弧插入 \(\kappa_I\)，按原场积分并读上述资料。积分记录后记为 \(A_\kappa(S',S)\)。原概率精确为
\[
 d\Sigma=\frac1W W_b(T,S)W_b(T,S')\,B(S',S;dJ\,dY)\,dS\,dS'\,dT ,
 \qquad \|A_\kappa\|_{\rm HS}\le C .
 \tag{NFC9}
\]
\(T\) 的单片权在两核各半，其他端片同理，按原方向反读时法向键取逆。沿两端之间的带外弧遇到 \(1/8,0\) 两片，故
\[
 \begin{gathered}
 B_\kappa(u,v)=W_{7/8}(u,v)\kappa_{F_t(v,u)},\qquad
 A_\kappa=W_{1/8-a-b} B_\kappa W_{a-b},\\
 \|B_\kappa\|_{\rm HS}^2
 \le\sum_i\kappa_i^2 Z_1^{\rm th}p_i+
    \|\kappa\|_\infty\|B_\kappa\|_{\rm HS}\|W_{7/8}-W_{1/8}\|_{\rm HS}
 \le C+C\|B_\kappa\|_{\rm HS}.
 \end{gathered}\tag{NFC10}
\]
这重算了 NFD58–60。只将平方中的一个 \(W_{7/8}\) 换为 \(W_{1/8}\)，两侧短弧用算子范数。没有因号数多引入 \(X^{1/2}\)。同样，若在整墙 \(\mathcal D\) 中夹长 \(h\) 的一座桥，任一不另读号的墙函数 \(0\le r_0\le1\) 满足
\[
 W E_\Sigma r_0(\mathcal D)\le C\left(\int W_h(\mathcal D)^2 r_0(\mathcal D)\,d\mathcal D\right)^{1/2}.
 \tag{NFC11}
\]
这里的外弧两端余量改为该带的余量。右端平方内的底正是普通 \(2h\) 圆的未归一墙底。

### 3.2　两种分行列

第一种将每个 \(H\) 的 \(W_b(H,G;S)\) 以 \(G:S\) 分行列。第二种在同片取不交两段 \(G_L,G_R\)，令 \(H\) 为其余片，**固定 \(H,S\)**，按 \(G_L:G_R\) 分行列。相应量为
\[
 \begin{aligned}
 D_r(b;G)&=\int dH\sum_{j>r}s_j\big[W_b(H,G;S)\big]_{G:S}^2,\\
 P_r(b;G_L,G_R)&=\int dH\,dS\sum_{j>r}s_j\big[W_b(H,G_L,G_R;S)\big]_{G_L:G_R}^2 .
 \end{aligned}\tag{NFC12}
\]
两式都可将各缺段的公开图并入 \(H\)，底按原 Haar 在图值上分解，第二式剩余两组的条件底仍是积。记 \(D_r\) 或 \(P_r\) 为 \(\tau\)，用同一组可测实表 \(F\) 在 \(S,S'\) 处分别替换 \(W_b\)。写 \(m=W_b\) 只在本小节指核，\(E=|m-F|\)，撇号表示读 \(S'\)，\(\rho=|F|/m,\ \chi=\min(1,\rho)\)。真实原格逐点 \(m>0\)。按 NFC9，
\[
 \begin{aligned}
 E_\Sigma(1-\chi)+E_\Sigma(1-\chi')&\le C\sqrt\tau/W,\\
 E_\Sigma\rho\rho'&\le 1+C(\sqrt\tau+\tau)/W,\\
 W^{-1}\int|mm'-FF'|\,A_\kappa\,dT\,dS\,dS'&\le C(\sqrt\tau+\tau)/W .
 \end{aligned}\tag{NFC13}
\]
确实 \(\|E\|_{\rm HS}^2=\tau\) 也按整片 \(T:S\) 计。一次误差用 \(\int E m'A_\kappa\le \|E\|_{\rm HS}\|W_b\|_{\rm op}\|A_\kappa\|_{\rm HS}\)，二次误差用 \(\int E E'A_\kappa\le\|A_\kappa\|_{\rm op}\|E\|_{\rm HS}^2\)。两张表的链式方向可不同，范数估计不需 \(A_\kappa\) 对称。核若只取近极小表，右侧先把 \(\tau\) 加上积分误差。

第一种取 \(z=\imath_\Sigma(G:Y\mid H,J)\)。第二种取 \(z=\imath_\Sigma(G_L:G_R\mid H,S,S')\)。在两种情形均有
\[
 \boxed{\quad
  \Pr_\Sigma\{z\ge l\}\le
     C\sqrt\tau/W+
        r e^{-l/2}\big[1+C(\sqrt\tau+\tau)/W\big]^{1/2}.
 \quad}\tag{NFC14}
\]
第一种给 \(H,J\) 后，暂保留 \(S,S',Y\) 在同一栏。用实际公开边缘归一，改动 \(FF'\) 所得表的秩至多 \(r^2\)，逐格绝对值为 \(p\rho\rho'\)。\(p\) 是有额外两片那一张真条件表。高值事件只读 \(G,Y\)，按每个 \(S,S',Y\) 看 \(G\) 的截面，真 \(G\) 边缘质量至多 \(e^{-l}\)。在 NFC8 用 \(p\chi\chi'\le\min(p,p\rho\rho')\)，平均后代 NFC13。第二种已经给 \(S,S'\)，同一证明只余 \(G_L,G_R\) 两栏。这里把 \(H\) 给出后仍用整张原片的真条件律，两侧 \(S,S'\) 不独立。若先积掉有符号因子再取模，首种证明可能失效。第三行 NFC13 则可先积掉两端，给出有符号条件秩 \(r^2\) 的平均一范误差。第一种两份用同一个行基，此时甚至是 \(r(r+1)/2\)。

### 3.3　无需换律的互信息上端

NFC14 中的 \(\tau\) 可远大于 \(W\)。若 \(\tau>W^2\)，直接用一。若 \(\tau\le W^2\)，取 \(l\ge4U\)，\(r=\lfloor e^{l/4}\rfloor\)，末项至多 \(Ce^{-l/8}\)。以 \(\tau_r\) 表示相应的一列尾和，得
\[
 \Pr_\Sigma\{z\ge l\}\le C\min(1,\sqrt{\tau_r}/W)+Ce^{-l/8},
 \qquad l\ge4U.
 \tag{NFC15}
\]
从 \(4U\) 到无穷按整数 \(r\) 的区间积分，每段长度不超过 \(4/r\)。所以
\[
 \boxed{\quad
 I_\Sigma\le E_\Sigma z_+
 \le C(1+U)+C\sum_{r\ge1}\frac1r\min\{1,\sqrt{\tau_r}/W\}.
 \quad}\tag{NFC16}
\]
这也适用于同一原圆上的真实条件信息。尾和发散时上端为空。积分右侧保留真实热核。

对 \(D_r\) 可把普通整片奇异向量沿 \(T=(H,G)\) 限制于每个 \(H\)，故 \(D_r\) 不超过原整片的奇异值平方尾。以 NFC4 的 \(m=\operatorname{rank}\Pi\) 计，窗外 \(W_b\) 的迹为窗外 \(W_{b/2}\) 的 HS 平方，至多 \(E_{b/2}\)。于是
\[
 D_{m+j}\le E_{b/2}^2/(j+1),\qquad
 I_\Sigma(G:Y\mid H,J)
 \le C(1+U)+C\sum_{r=1}^{m}\frac1r\min\{1,\sqrt{D_r}/W\}.
 \tag{NFC17}
\]
对降序非负列先以上界 \(E_{b/2}/(j+1)\) 乘所余的一范数。再用 \(\sum_{j\ge1}j^{-3/2}<\infty\)。这里没有对 \(P_r\) 作这个断言。

还可从 \(l=2\log m+v\) 起取 \(r=m+\lfloor e^{v/4}\rfloor\)。NFC14、17 给
\[
 \Pr_\Sigma\{z\ge2\log m+v\}\le Ce^{-v/8},\qquad
 I_\Sigma(G:Y\mid H,J)\le2\log m+C .
 \tag{NFC18}
\]
若 \(b\) 固定，或按 NFC4 选 \(H_0\)，常数统一。这里的二来自双向乘积。若用 \(D_r\) 的完整轮廓，NFC17 可以强得多。

在 [RC30、32](../physical-recurrence196/README.md) 的几何中，令 \(t=\delta\lfloor\kappa U\rfloor U/1024\)，\(\kappa>0\) 依 RC 充分小。\(e_i=P_i\{Z_i<t/2\}\)，\(e=\sum\pi_i e_i\)。\(Y\) 取 \(k\) 份中截面，墙全放在 \(J\)，同圆 \(k\le c/[h(d+h)]\)，同号独立试验 \(k\le cU/[h(d+h)]\)。各取一张与框隔固定正距的 \(T\)，可用固定 \(b\)。由 NFC17 和 RC30 的截尾变分，
\[
 \boxed{\quad tk e\le C(1+U)+C\sum_{r=1}^{m}\frac1r\min\{1,\sqrt{D_r}/W\} .\quad}
 \tag{NFC19}
\]
例如最小两宽下，若和为 \(O(U)\)，则独立试验给 \(e=O(U^{-8/3})\)。不能把这一个 \(k\) 放进原圆。RC22 的单指定片，可取 \(b\) 为到其余已读时间的最小距的一半。其余可在 \(J\) 中预先给足，门槛取 \(l=t/2-U-5\)，将 NFC14 加 \(Ce^{-cU}\) 即为 RC14 事件的上端。

## 四　给资料后生成一张非负表

### 4.1　只截一次

对 RC 的同圆或同号独立布局取 \({\cal C}=(H,J)\)。这里要求给号后 \(T\) 与 \((J,Y)\) 的条件联合可按 NT7 换成各自真边缘的积，误差按 \(\pi\) 平均至多 \(\epsilon=Ce^{-cU}\)。RC13、28 的余隙正满足此要求，独立试验无此项。以下只用 TV 换有界量。由 NT5–7、[SP1–2](../physical-split182/AVOID.md)，有非负单位列 \(f_i\)，列算子 \(F e_i=f_i\)，
\[
 \|F\|_{\rm op}\le C,\quad
 \int\left(\sum_i\sqrt{\pi_i} f_i(T)\right)^2dT\le C,\quad
 \sum_i\|(I-W_b)f_i\|^2\le C,\qquad
 \sum_i\pi_i\,{\rm TV}(P_i^T,f_i^2)\le\epsilon .
 \tag{NFC20}
\]
第三项的常数不随 \(b\) 缩小而发散。把每列按 \(\Pi,1-\Pi\) 分开，窗内用 \(|1-e^{b\lambda}|\le Cb|\lambda|\) 及列算子范数，窗外用 \(\|1-W_b\|_{\rm op}\le C\) 和 SP2 的 \(\sum_i\|(1-\Pi)f_i\|^2\le C\)。第二项直接用列算子作用于 \(\sqrt\pi\)。把精确振幅及其比较振幅都写在同一无条件底上，
\[
 \Psi=\sqrt{p_\Sigma(i,H,G,J,Y)},\qquad
 \Psi_0=\sqrt{\pi_i} f_i(H,G)\sqrt{p_i(J,Y)},\qquad
                  \|\Psi-\Psi_0\|_2^2\le C\epsilon .
 \tag{NFC21}
\]
这里 \(p_i(J,Y)\) 是给号后的实际记录密度，和普通圆先验 \(p_i=P(F_t=i)\) 以自变量区别。对 \(\Psi\) 给 \({\cal C}\) 后要除以 \(\sqrt{p_\Sigma({\cal C})}\)。对 \(\Psi_0\) 用未归一形式比较，未除以任何小的比较边缘。

取 NFC12 中 \(D_r\) 的左奇异空间，给 \(H\) 后投影 \(Q_H\) 只作用在 \(G\)。合成整片上的直积分正交投影 \(Q\)。则
\[
 \begin{aligned}
 \sum_i\|(1-Q)f_i\|^2
 &\le2\sum_i\|(1-W_b)f_i\|^2+2\|(1-Q)W_b F\|_{\rm HS}^2
 \le C(1+D_r),\\
 \|(1-Q)\Psi_0\|^2
 &=\sum_i\pi_i\|(1-Q)f_i\|^2\le C\sqrt{1+D_r}/W .
 \end{aligned}\tag{NFC22}
\]
末行先对一次权用 Cauchy，再用每列遗漏平方至多一。结合 NFC6–7，得到
\[
 \boxed{\begin{gathered}
 \eta_r=C\epsilon+C\sqrt{1+D_r}/W,\qquad
 \Pr_\Sigma\{\imath(G:Y\mid{\cal C})\ge l\}
     \le(\sqrt{\eta_r}+\sqrt{re^{-l}})^2 ,\\
 \text{非负条件生成表的普通秩}\ \le r(r+1)/2,\qquad
 \text{平均一范误差}\ \le2\sqrt{2\eta_r}.
 \end{gathered}}\tag{NFC23}
\]
隐藏的 \(i\) 与 \(Y\) 在投影的另一侧，生成表按 \(i\) 求和，不需另给真号。投影依赖同一原律，此处只证存在性及误差。若要直接用比较振幅实施，将 \(Q\Psi_0\) 逐条件归一。由 NFC21–22 到原振幅的平方误差至多 \(C\eta_r\)，归一后至多再乘四，零范条件填独立行。阶数不变。

于是对 \(1\le a\le k,\ r\le e^{at/4}\)，RC30 的高尾给出
\[
 \sum_i\pi_i\Pr\{\operatorname{Bin}(k,e_i)\ge a\}
       \le C e^{-cU}+C\sqrt{1+D_r}/W .
 \tag{NFC24}
\]
取 \(a=1\) 左边至少为 \((1-e^{-1})\sum_i\pi_i\min(1,ke_i)\)。若某个 \(r\le e^{t/4}\) 使 \(D_r=O(W^{2-\nu})\)，固定 \(\nu>0\)，即有指数级失率。这个条件不要求 \(X\) 小。NFC22 还允许 \(Q\) 直接来自 \(\Pi\) 或其它算子，把首式的 \(1+D_r\) 换成相应的列误差加截断费用即可。

**为何只截 \(G\) 仍在付选号费。** 对比较振幅，允许给 \(H,J\) 任选投影。令 \(U_C e_i=\sqrt{\pi_i p_i(J)} f_i(H,\cdot)\)，\(C=(H,J)\)，\(B_C=U_C^*U_C\)，所有元非负。令 \(Q_C\) 是左奇异空间前 \(r\) 根的投影，\(d_r\) 为其平均遗漏。按 \(B_C\) 对角元的降序提名前 \(M\) 个号，未提名坐标投影记为 \(N\)。则
\[
 d_r=\int\|(1-Q_C)U_C\|_{\rm HS}^2\,dC,\qquad
 d_M\le\Pr_{\Psi_0^2}\{\text{未提名}\}\le d_r+C\sqrt{r/M}.
 \tag{NFC25}
\]
左侧把提名列张成的空间作为试投影。右侧利用
\[
 \begin{aligned}
 \|Q_C U_C N\|_{\rm HS}^2
 &\le\sqrt{r\,\operatorname{Tr}[(N B_C N)^2]}
 \le\sqrt{\frac{r\,\operatorname{Tr}B_C}{M}\sum_{ij}(B_C)_{ij}},\\
 \int\operatorname{Tr}B_C\,dC&=1,\qquad
 \int\sum_{ij}(B_C)_{ij}\,dC\le C_1 .
 \end{aligned}\tag{NFC26}
\]
首式先对 \(Q_C,U_CNU_C^*\) 用 HS 的 Cauchy，未提名的对角元及相互内积至多 \(\operatorname{Tr}B_C/M\)。末式用 \(\int\sqrt{p_i(J)p_j(J)}\le1\) 和 NFC20。积分后另一正交分量至多 \(d_r\)，即证。故把热核改成给定资料后的最优左截断，若遗漏小，也能给几乎相同对数长度的真名单（另付 NFC21 的 TV）。单凭这一截断不能声称只测到了预测所需的那部分号。

### 4.2　只看中截面真正接收的方向

在给号独立试验（包括 RC32）中，记 \(b_i(C)=p_\Sigma(i\mid C)\)，\(q_i(y\mid C)\) 为给号和 \(C\) 后的 \(Y\) 密度。\(G\) 与 \(Y\) 给 \(I,C\) 后独立。用至多 \(\#I\) 行的矩阵
\[
 K_C(i,j)=\sqrt{b_i(C)b_j(C)}
        \int\sqrt{q_i(y\mid C)q_j(y\mid C)}\,dy,\qquad
 \Delta_r=E_C\sum_{j>r}\lambda_j(K_C).
 \tag{NFC27}
\]
\(K_C\) 为正半定、迹一。实得后验须包括已读的整批 \(D_j\) 和辅助记录。独立小框的 \(q_i\) 按自身真 \(D_j\) 条件核相乘。对给 \(C\) 的振幅
\(\sqrt{b_i(C)p_i(G\mid C)}\sqrt{q_i(Y\mid C)}\)
在 \(Y\) 侧投影，遗漏正是 \(\Delta_r\)，故
\[
 \begin{gathered}
 \Pr\{\imath(G:Y\mid C)\ge l\}\le(\sqrt{\Delta_r}+\sqrt{re^{-l}})^2,\\
 I(G:Y\mid C)\le4+4\sum_{r=1}^{\#I-1}\Delta_r/r,\qquad
 \Delta_r\le E_C\left[1-\sum_{j\le r}b_{(j)}(C)\right].
 \end{gathered}\tag{NFC28}
\]
中式取 \(r=\lfloor e^{l/2}\rfloor\) 用两倍平方和并积分。末式保留前 \(r\) 个后验号对应的向量。两项也可对 \(I:Y\) 使用，直接去掉 \(G\)。在同圆 RC28 用独立比较表的未归一平方根作 NFC21 的换律，首项遗漏可改为 \(2\Delta_r+C e^{-cU}\)。未将这一项积到无穷。若许多号预测完全相同，\(K_C\) 可只有一根，即使没有短名单。第八节给实际正核例子。

## 五　把缺段放在中截面自己的时间墙上

远片 \(G\) 与工作带分开，NFC9 可用两道空隙。本节的 \(G\) 在带的时间端，不能对这个 \(G:V\) 分行列直接使用 NFC12 首行。以下用真正的条件桥，并给一个无需 RC 按号失败事件的判据。

### 5.1　几何、公开图和同一根上的拆分

取 \(h\asymp H_0 U^{-1/3}\)。固定 \(0<d<e_1<e_2<d_0\)，所有相邻位置留正余量。\(A=X_d\)。左右两臂在半径 \([e_1,e_2]\) 各预排 \(K\asymp U^{1/3}\) 个互不交的候选段，长度和间隔均为充分大固定常数乘 \(U^{-1/3}\)。任取左第 \(j\) 和右第 \(k\)，可以错位。底、顶时间墙分别记为 \(T_1,T_2\)。在两张墙上均删去这两段，共四个薄层。每段两端的 \(y,z\) 角边已给，所有穿越它的 \(x\) 键归缺段。允许在各段先给 [NCX7–8](../physical-central195/README.md) 的图，亦可都不给。以下 \(G_{\ell s}\) 表一张墙的一处余变量，\(\ell=1,2,\ s=L,R\)。写
\[
 T_\ell=(H_\ell,G_{\ell L},G_{\ell R}),\qquad G_\ell=(G_{\ell L},G_{\ell R}),
 \quad H=(H_1,H_2),\quad C=(I,H),\quad
 C_{\ell s}=\mathcal D\setminus G_{\ell s}.
 \tag{NFC29}
\]
\(H_\ell\) 含两段外全部边和已给的两张图。\(C_{\ell s}\) 给另一张墙全部、同墙其余全部以及该段的图。余变量可直接是原边，在原 Haar 给图后的条件底上积分。图的各纵段长 \(O((1+\beta)\log L)\) 格，给纵积、各内层 \(y\) 键、规定轨道和连结折线积。端面原边按 NCX8 另给。图近积只在该式允许的外部资料下使用。此处没有在它的内部点上另钉外来原边。

记 \(Z_\circ=\log[k_{D_{e_2}}(V\mid X_{e_2})/P_I(V\mid D_{e_2})]\)。按 ESP4 的按号行，取固定充分小的 \(c_0>0\)，\(\theta=c_0 U^2\)，有
\[
 \Pr_\Sigma\{Z_\circ<24\theta\}\le C U^{-1/3},\qquad
 \imath(V:A\mid C)\ge Z_\circ-2U-1
 \tag{NFC30}
\]
次式对所有 \(j,k\) 同时成立，额外例外至多 \(Ce^{-cU}\)。给出细节以分清位置数与失率。取内墙 \(D'\) 在两段内端之间，外墙在其外端以外。内外之间有两道空间隙，时间宽 \(h\) 与隙长比有固定上端。按 [NC36–39](../physical-corridor189/README.md) 及 NCX15–16，先在给 \(i\) 时把 \((V,D')\) 与外墙作近积，再用 NCX8 加入两段的图。给 \(I,D'\) 后，改变 \(V\) 预测的实得对数增量超过一的概率至多 \(Ce^{-cU}\)。确实先得平均 TV，在参照律上使用原来 \(V\) 的条件核，再换回公共边缘只多一倍，正尾按 \(1-e^{-1}\) 支付。这里 \(K^2\) 是多项式。余下两项为
\[
 \log\frac{k_{D_d}(V\mid A)}{k_{D_{e_2}}(V\mid X_{e_2})}
      =\imath(V:A\mid I,D_{e_2},X_{e_2}),\qquad
 \log\frac{P_I(V\mid D_{e_2})}{P_I(V\mid D')}
      =\imath(V:D_{e_2}\setminus D'\mid I,D').
 \tag{NFC31}
\]
各用一次 \(-U\) 负尾。给 \(A,C\) 的分子仍为 \(k_{D_d}\)，原框内没有被多给的边。故只需对同一个 \(Z_\circ\) 付一次幂次例外。

定义
\[
 \begin{gathered}
 F_0=\imath_\Sigma(V:A\mid\mathcal D),\qquad
 J_{\ell s}=\imath_\Sigma(V:G_{\ell s}\mid C_{\ell s}),\qquad
 J_{\ell s}^i=\imath_\Sigma(V:G_{\ell s}\mid C_{\ell s},I),\\
 B_\ell^i=\imath_\Sigma(G_{\ell L}:G_{\ell R}\mid I,H_\ell,T_{3-\ell}),\qquad
 B_\ell=\imath_\Sigma(G_{\ell L}:G_{\ell R}\mid H_\ell,S_\ell,S'_\ell).
 \end{gathered}\tag{NFC32}
\]
\(S_\ell,S'_\ell\) 是在 \(T_\ell\) 前后各相距 \(h\) 的完整时间片，其中一张就是 \(T_{3-\ell}\)，另一张在所验带以外。预留 \(3h\) 带在外号两片之间。给全部时间墙后，带内不再受 \(I\) 影响。于是
\[
 \begin{aligned}
 \imath(V:A\mid C)&=F_0+\imath(V:G_1,G_2\mid C),\\
 \imath(V:P,Q\mid C')&=
   \imath(V:P\mid C',Q)+\imath(V:Q\mid C',P)\\
   &\quad+\imath(P:Q\mid C')-\imath(P:Q\mid C',V).
 \end{aligned}\tag{NFC33}
\]
首式利用 \(V\perp(G_1,G_2)\mid C,A\)。对两墙用一次次式，再给另一墙完整后，对每张墙的两段各用一次。三个负号项各取负尾。按 NT7 对 \(T_1,T_2\) 给号作近积，故 \(\imath(G_1:G_2\mid C)\le1\) 除 \(Ce^{-cU}\) 例外。用的是两张墙在未给图前的整片比较，投影后给各自记录，换回自身两个条件边缘只用固定倍 TV。

单段可以去掉真号。确实
\[
 J_{\ell s}-J_{\ell s}^i
   =\imath(V:I\mid C_{\ell s})\ge-U,\qquad
                   |B_\ell-B_\ell^i|\le4 .
 \tag{NFC34}
\]
首式只取负尾。次式用 NT7 分开 \(S_\ell,T_\ell,S'_\ell\) 三张整片。给 \(I\) 时 \(T_\ell\) 和 \((S_\ell,S'_\ell)\) 的近积误差指数小。分别对 \(H_\ell,H_\ell G_{\ell L},H_\ell G_{\ell R},T_\ell\) 四份记录，在给 \(I,T_{3-\ell}\) 后增加另一片，密度比的对数绝对值超过一只费固定倍 TV。四项展开即得。给两侧完整片后，\(T_\ell\) 在二者之间按真桥积分，\(I\) 可严格去掉。此步保留另一张完整墙，没有先用普通圆重算上式分母。

合起来，对所有左右配对以 \(1-CU^{-1/3}-Ce^{-cU}\) 的同一真概率，
\[
 \boxed{\qquad
 F_0+\sum_{\ell=1}^2\sum_{s=L,R}J_{\ell s}
                  +B_1+B_2\ge 24\theta-9U-10\ge14\theta .
 \qquad}\tag{NFC35}
\]
七项中至少一项达到 \(2\theta\)。\(F_0\) 与配对无关，\(J_{\ell s}\) 只随这一处位置变，\(B_\ell\) 才需要两处。不能按两道空间隙把**给其余整片后**的 \(B_\ell\) 去掉。

### 5.2　所有谱只用同一只普通拼圆

记 \(M_{\mathcal D}(a,v)\) 为固定整墙后同时读 \(A=a,V=v\) 的时间带未归一内积分，\(M_{\mathcal D}(v)=\int M_{\mathcal D}(a,v)\,da\)。有
\[
 \int M_{\mathcal D}(v)\,dv=W_h(\mathcal D),\qquad
 p_{\mathcal D}(a,v)=M_{\mathcal D}(a,v)/W_h(\mathcal D),\qquad
 d\widehat P^{\mathcal D}=(Z_{2h}^{\rm th})^{-1} W_h(\mathcal D)^2\,d\mathcal D .
 \tag{NFC36}
\]
两份时间桥在 \(\widehat P\) 下给墙后独立，第二份反读。需要的分行列为
\[
 \begin{aligned}
 {\cal F}_r&=\int d\mathcal D\sum_{a'>r}
   s_{a'}\!\left[\sqrt{W_h(\mathcal D) M_{\mathcal D}(a,v)}\right]_{a:v}^{\,2},\\
 {\cal S}_{\ell s,r}&=\int dC_{\ell s}\sum_{a'>r}
   s_{a'}\!\left[\sqrt{W_h(\mathcal D) M_{\mathcal D}(v)}\right]_{G_{\ell s}:v}^{\,2},\\
 {\cal P}_{\ell,r}&=P_r(h;G_{\ell L},G_{\ell R}).
 \end{aligned}\tag{NFC37}
\]
第二式在 \(C_{\ell s}\) 给定后用本段 Haar 条件底。第三式用另一墙作 NFC12 的 \(S\)，坐标顺序必要时反读。每一式从第一根起的平方总和都是 \(Z_{2h}^{\rm th}\)。平方根在私有原边积分以后取。第二式按 \(G_{\ell s}:v\) 分，平方根内不能省掉随 \(G_{\ell s}\) 改变的 \(W_h\)。

对第一式逐整墙把 \(\sqrt{p_{\mathcal D}(a,v)}\) 投到 \(v\) 的前 \(r\) 个方向，遗漏平方记为 \(r_0(\mathcal D)\)。对第二式在每个 \(C_{\ell s}\) 上取 \(v\) 方向前 \(r\) 维投影 \(Q_{C_{\ell s}}\)，取
\[
 r_0(\mathcal D)=\|(1-Q_{C_{\ell s}})\sqrt{p_{\mathcal D}(v)}\|_2^2,\qquad
 \int W_h^2 r_0\,d\mathcal D={\cal S}_{\ell s,r},\qquad
 0\le r_0\le1 .
 \tag{NFC38}
\]
给 \(C_{\ell s}\) 的真振幅就是 \(\sqrt{p_\Sigma(G_{\ell s}\mid C_{\ell s})}\sqrt{p_{\mathcal D}(v)}\)。整墙改权只在行侧，投影后的平均遗漏恰为 \(E_\Sigma r_0\)，无需断言在每一行都小。由 NFC6、11 得
\[
 \begin{aligned}
 \Pr_\Sigma(F_0\ge l)&\le
       \left(\sqrt{C\sqrt{{\cal F}_r}/W}+\sqrt{re^{-l}}\right)^2,\\
 \Pr_\Sigma(J_{\ell s}\ge l)&\le
       \left(\sqrt{C\sqrt{{\cal S}_{\ell s,r}}/W}+\sqrt{re^{-l}}\right)^2 .
 \end{aligned}\tag{NFC39}
\]
第二式也直接上控 \(J_{\ell s}^i\)，因为同一 \(v\) 空间可用于各号。用 NFC6 的归一投影得到两种非负生成表。需要只读单段内部积分时，可在该段两旁留缓冲，于缓冲端切两张 \(x\) 片，合称 \(B\)。它们与 \(V\) 不交，缓冲中其余墙已给。给 \(C_{\ell s}\) 后有 \(G_{\ell s}-B-V\)，给整墙则 \(p_{\mathcal D}(B)\) 为含缺口的局部积分乘外侧真权再归一。将 NFC37 第二式的 \(v\) 换成 \(B\)，下记 \({\cal S}^B_{\ell s,r}\)，有
\[
 \Pr_\Sigma(J_{\ell s}\ge l+s')\le e^{-s'}+
       \left(\sqrt{C\sqrt{{\cal S}^B_{\ell s,r}}/W}+\sqrt{re^{-l}}\right)^2 .
 \tag{NFC40}
\]
用 \(\imath(G:B\mid C_{\ell s})-J_{\ell s}=\imath(G:B\mid C_{\ell s},V)\) 的负尾。这里 \(B\) 两端合读。给除 \(G\) 外整墙时，外侧因子只读 \(B\)，不能把它删出平方底。

第三式恰是 NFC14 的第二种。以同一 \(h\) 向两边各走一次，条件中有 \(S_\ell,S'_\ell\)，上端却只用普通一份 \(W_h\) 的同片分行列，
\[
 \Pr_\Sigma(B_\ell\ge l)\le C\sqrt{{\cal P}_{\ell,r}}/W+
    r e^{-l/2}\sqrt{1+C(\sqrt{{\cal P}_{\ell,r}}+{\cal P}_{\ell,r})/W}.
 \tag{NFC41}
\]
在这个应用中 \(H_\ell\) 给了同墙余边及两张公开图。另一时间端的私有变量都已积分。两核乘积恰消去真桥的整片归一，替换表本身不需逐点非负，也不需受真桥支配。

### 5.3　定量排除条件

取 \(1\le r\le e^{\theta/2}\)。若任一平方尾超过 \(W^2\)，下式直接成立。否则 NFC41 的末项在 \(l=2\theta\) 时至多 \(Ce^{-\theta/2}\sqrt{1+W}=o(1)\)，NFC39 的秩项同样趋零。NFC35 用七项并集并开平方和的 Cauchy，得对每个 \(j,k\)
\[
 \boxed{\qquad
 {\cal F}_r+\sum_{\ell=1}^2
   \big({\cal S}_{\ell L,r}(j)+{\cal S}_{\ell R,r}(k)+{\cal P}_{\ell,r}(j,k)\big)
                  \ \ge\ c_1 W^2 .
 \qquad}\tag{NFC42}
\]
\(c_1>0\) 对候选位置统一。用 NFC40 取 \(s'=U\) 可将任意一项 \({\cal S}\) 换成 \({\cal S}^B\)。若 \({\cal F}_r\) 很小，且左右各有一批使两墙单段项都小的位置，则它们笛卡儿积上的每一对都要有大的同片项。允许在平均前预排网格、按核而不按实得 \(V\) 选择最易逼近的位置。若一对布局能把上式左侧证到 \(o(W^2)\)，可辨一次权无界支即退出。

**一处连续长弧。** 取固定 \(e\in(e_1,e_2)\)。两张墙分别只留 \([-e,e]\)，外侧各为一条连续缺段，可按同一规则先给图。用 \(D_e\) 代 \(D'\)，没有外墙近积项。次式 NFC33 只对两张墙用一次，故没有同片项。用同一记号加上标 long，
\[
 \boxed{\qquad {\cal F}_r+
      {\cal S}^{\rm long}_{1,r}+{\cal S}^{\rm long}_{2,r}\ge c_1 W^2 .\qquad}
 \tag{NFC43}
\]
此处确实可只缺**一张墙上的一段**，另一张时间墙完整，所有 \(V\) 资料都另计。NCX8 的路径长度条件在整条外弧上仍可满足。此式的长弧不等于 NFC19 的远片，给出的资料里有完整对墙，不能把这个公开规则用作 RC4 的辅助样本。

**物理低窗。** 对时间轴的热根取
\[
 \Pi_*={\bf1}_{|\lambda|\le W^{-1/2}} P_{\rm mom},\qquad
 |\operatorname{rank}\Pi_*-X|+\|W_h-\Pi_*\|_{\rm HS}^2\le C(E_h+W)=o(W^2),
 \tag{NFC44}
\]
\(P_{\rm mom}\) 是三个切向格平移群的共同平均。按 [S1–3](../physical-slope119/README.md) 在固定形状、固定正时去一格混叠，窗内非零动量只有 \(O(1)\) 根，因固定正时下每根热权有正下端。其余用 NFC4 的 \(\sum_\Pi\lambda^2\)，删去 \(O(W)\) 根。在第三种表直接换掉 \(W_h\)。在前两种表先写成 \(W_h\sqrt{p_{\mathcal D}}\)，只将前因子换成 \(\Pi_*\)，真桥不动。因各条件概率归一，替换在任一种分行列中的 HS 平方误差都是 NFC44 的核误差。由到秩集的距离为一阶 Lipschitz，
\[
 \left|\sqrt{{\cal T}_r(B)}-\sqrt{{\cal T}_r(B_*)}\right|
                       \le \|W_h-\Pi_*\|_{\rm HS}.
 \tag{NFC45}
\]
因此 NFC42–43 对换后的表仍成立，常数适当缩小。对 \(D_r\) 和固定 \(b\) 同理。这里的有限维数是整片 \(T:S\) 上的维数。将核的 \(T\) 变量分成两栏后，\(\Pi_*\) 的秩仍可放大。不能把一次 \(o(W^2)\) 的误差直接代入 NFC16 的无穷和。

若要同一小盒上的固定有限读数，可按 NCX9–12 在已给图的各段给出定向余面箱，按实际资料保留图，合格处对数比每次变化至多 \(3\Delta_L\)，其中 \(\Delta_L=C\beta K_{\rm path} L^{-2}\)，\(K_{\rm path}=\lceil C(1+\beta)\log(2L)\rceil\)。具体为
\[
  \epsilon_{\rm box}=L^{-5},\qquad
  \Delta_L=o(1),\qquad
  \Pr_\Sigma\{\text{任一所用图不合格}\}\le L^{-20}.
 \tag{NFC46}
\]
取 NCX 的多项式安全余量，先在原未钉墙的律估图，不能在坏图上重用。给定同图同箱，更换各处余边的弦距至多 \(C K_{\rm path}\epsilon_{\rm box}\)，至多 \(CL^3\) 个面改变，对每一份未读边固定时的原密度比都夹在 \(e^{\pm\Delta_L}\) 内。再积分即可比较联合与边缘。比如将 NFC35 的 \(J_{\ell s}\) 换成缺段单栏箱的实得信息，只改该项的 \(G_{\ell s}\)，其余已给部分保留原边。\(B_\ell\) 的两栏可同时换。NFC39 此时须用按箱积分后的概率行，或直接沿用原边高尾再加分箱误差。没有将原投影在非线性换箱后强称为等秩。

## 六　重复折叠时哪些数能当作上端

给 NFC5 中任一分行列的 \(B_u\)，令 \(n_u=\|B_u\|_{\rm HS}^2\)，零纤维略去。令 \(\rho_u=B_u^*B_u/n_u\)，其根 \(\lambda_j\) 非负且和为一。换用 \(B_u B_u^*/n_u\) 也可以。以下结论也适用于 NFC27 的迹一矩阵，取 \(n_u\,du\) 为公共概率底。

**有限次数。** 对 \(1\le p\le r\)，有
\[
 \begin{gathered}
 C_p(B)=\int n_u\,\operatorname{Tr}\{\rho_u(1-\rho_u)^p\}\,du
   =\sum_{a=0}^{p}(-1)^a\binom pa
      \int_{n_u>0}\frac{\operatorname{Tr}[(B_u^*B_u)^{a+1}]}{n_u^a}\,du,\\
 {\cal T}_r(B)\le (1+1/r)^p C_p(B)\le e\, C_p(B),\qquad
 C_p(B)\le {\cal T}_j(B)+\frac{j}{p+1}\int n_u\,du .
 \end{gathered}\tag{NFC47}
\]
首个不等式用尾中每根 \(\lambda\le 1/(r+1)\)，故 \((1-\lambda)^p\ge(r/(r+1))^p\)。末式用 \(x(1-x)^p\le1/(p+1)\)。给定 \(u\)，每个迹只需 \(a+1\) 次循环配对，
\[
 \operatorname{Tr}[(B_u^*B_u)^q]
  =\int\prod_{j=1}^{q}\overline{B_u(x_j,y_j)} B_u(x_j,y_{j+1})\,
            d\mathbf x\,d\mathbf y,\qquad y_{q+1}=y_1 .
 \tag{NFC48}
\]
所有副本共有同一 \(u\)，每份私有坐标另取，归一 \(n_u^a\) 仍在积分内。式中使用的是已积分后的实振幅或复振幅。取核值的绝对值再算右式通常不同。NFC47 中各项绝对值可分项用 \(n_u\) 上控（不含二项系数）。这个展开可供有限表复算，不保证交错求和的浮点精度。若 \(X\) 特别大，末式第二项仍会大，单看某一个大正矩不能推出小尾。

**允许去掉若干大根的上端。** 给 \(0\le j<r\)，逐纤维按降序有
\[
 \boxed{\quad
 {\cal T}_r(B)\le\frac1{4(r-j)}
     \int\left(\sum_{a>j}s_a(B_u)\right)^2du .
 \quad}\tag{NFC49}
\]
令 \(v=s_{r+1}\)，右边括号内和为 \(L'\)。尾平方和不超过 \(v[L'-(r-j)v]\)，配方即得。这里对每只纤维先截幅再取 Schatten 一范，最后平方积分。若只知幂次 \(0<q<2\)，则用 \(s_{r+1}^q\le\sum_{a>j}s_a^q/(r+1-j)\)，得到
\[
 {\cal T}_r(B)\le
 (r+1-j)^{1-2/q}\int\left(\sum_{a>j}s_a(B_u)^q\right)^{2/q}du .
 \tag{NFC50}
\]
以上各式只作充分上端。可将 NFC42 的每项分别换成这些上端。只要一组布局的七个上端合计为 \(o(W^2)\)，该可辨支就不可能存在。尤其当所有大根以外只有有界的上述积分时，无需数裸格根。

**整批截断的物理费用。** 也能精确按阈值读尾，
\[
 \sum_{a>r}\lambda_a
    =\max_{0\le z\le1}\{\operatorname{Tr}\min(\rho_u,zI)-rz\}
    =1-\min_{0\le z\le1}\{rz+\operatorname{Tr}(\rho_u-zI)_+\}.
 \tag{NFC51}
\]
分别以上界 \(z\) 计前 \(r\) 根，其余计原值。在 \([\lambda_{r+1},\lambda_r]\) 取等。阈值可以逐纤维选。若把最大值移到所有纤维积分之外，方向只能给下端。例如取两张等权的迹一表，\(r=2\)，两张为 \((1/3,1/3,1/3)\) 和 \((9/10,1/10)\)，合适阈值区间不交，平均后取最大只得 \(1/20\)，逐纤维取最大后平均得 \(1/6\)。

## 七　交叉审计

* **RC4。** 新 \(D_*\) 只为收进辅助资料并做共同水平集。ESP25 的窄外框与两道空间隙仍照旧。放入 \(r\) 份辅助记录后，柱上 \(3r\) 个短窗扣去 \(r\) 个内室和四个测试窗，余 \(2r-4\ge r\)（充分晚）。沿 \(x\) 对每份独立反移时，所选位置可先在该份投入前固定，按 XD9 对应真号误差 \(O(1/W)\)。若按同一根见场后才选最适合的开口，则必须另作比较。从给号的测试窗与辅助窗近积，到给相同 \(R,H\) 后检验 \(G>1\)，TV 先投影再对共同边缘收缩，至多固定倍。\(L_3\) 仍对其真条件分母积分。最后共用辅助资料时应开十六次根的是
\[
 \sum_i\pi_i E_{H\mid i}
        \left[P_i\{\log(k_D/Q_{D,H})<t\}^{16}\right]\le Ce^{-cU} .
 \tag{NFC52}
\]
不能把各框的辅助资料先后验平均再作十六次幂等号。RC9 在号对合后只用水平集差平方的非负性，与事件是否中心不变无关。
* **RC16、22。** NFC8 的行检验对有符号表只付一次绝对误差。对遗漏一张指定片的一处，RC19 的名单后验用 \(\|F\sqrt\pi\|^2\)，比较名单在真实试验上再付 TV。给完整片后使用 \(-\log p(I\mid J)\)，不能只给开放 \(H\) 后就使用这个上端。RC22 的 \(t/2-U-5\) 分别来自 RC15 的 \(t/2-2\) 和 RC21 的 \(U+3\)。预排多个位置后不按命中事件重做后验。对 \(H_E\) 只漏一个编号时 \(G\) 正是一处段。若漏多处，可把同一片所有缺处合并为 \(G\)。只检验预定一处则另选只漏该编号的 \(E\)，不在旧 \(E\) 的分母下擅自补边。
* **RC23–24。** 若令 \(p_E=p(V\mid H_E,D)\)，增读 \(J\) 后的预测与 \(p_E\) 的对数比，至少为 \(\log[q_I(V\mid D)/p_E]+\log p(I\mid H_E,D,J)+Z'-1\)，其中一是 RC13 换到给 \(I,H_E,D\) 真边缘的费用。\(B_0\) 和 RC4 给首项至少 \(t/2\)。只需 \(Z'\) 的 \(-v/2\) 负尾，对 \(J\) 不需额外近积。自适应记录若直接泄露连续变量，条件密度比须按联合和条件积的共同支配测度解释，奇异于条件积的部分取 \(+\infty\) 的对数，不用普通 Haar 点密度相除。RC24 的二项计数在给号并固定独立辅助记录时成立。给过所有 \(D_j\) 再称原参数二项会改变试验。
* **RC25–33。** 给号独立的参考试验中，每一步先给所有时间墙和较早的读数。预测的训练记录包含其它框但不含当前短端。若 \(L_j=\log[q_I(V_j\mid D_j)/p(V_j\mid C_j)]\)，在揭示当前 \(V_j\) 前才有 \(E[e^{(-L_j)_+}\mid C_j,I]\le2\)。后验下端使用补上 \(T\) 的条件，首个上端不用 \(T\)。RC28 在原圆只取 \(O(U^{2/3})\) 只框，每次换实得密度有四个边缘对数，故付四。独立试验的 \(O(U^{5/3})\) 只验预定次序，不能取 \(3^k\) 并集。RC29 从 \(\mathcal C\) 回 \(H\) 时用 \(E[p(I\mid H)/p(I\mid\mathcal C)]\le1\)，上端是对给定 \(H,\mathcal C\) 后仍有质量的号求 \(p(i\mid H)\) 的和。RC30 的正部变分函数 \(f=(z/2){\bf1}_{z\ge t/3}\) 满足 \(E_-e^f\le1+e^{-t/6}\)，所以期望下端无须将 TV 乘连续熵。RC31 用 RC16 的同一行检验，按 \(a\) 次命中取门槛 \(at/3-v\)，无需将 \(k\) 个秩相乘。RC33 的中间互信息下端须沿 RC26–27 的实得链式对数作同一截尾。直接积分 RC29 的名单费用只给外层条件熵下端。
* **NFD58–78。** NFC10–11 重算了时间权。NFD62 的 \(x,y\) 均为成对切口，外层联合权在 \(y\)，两臂同向时 NFD68 两个 \(B_e\) 之间不加转置。NFD66 的近积只适用于截幅后的 \(\chi\)。NFD73 的 \(w=(1+W A_\kappa^*/W_h)^{-1}\) 在 \(\Sigma\) 下有 \(E(1/w)=1+\|A_\kappa\|_{\rm HS}^2\)，因 \(W_hA_\kappa^*/W\) 是真墙密度。给 \(D_{\rm loc},x,y\) 后只用外层 \(y\) 乘权才能保持原秩。先用 NFD65 的平方根，再对 \(w,w^{-1}\) 用 Cauchy，故 NFD75 的幂次为四。NFD77 在原 Haar 底恰是 \(L_\zeta/m_\zeta\)，NFD78 的乘积包络用于上控误差，故其尾和的结论方向为下端。该处秩在 \(v:a\) 上，给本臂时间墙。NFC12 的两种分行列均不同。下面给可量化的反查。

## 八　严格正单面权的跨几何反例

在二维周期格取有限群 \(\Gamma\)，阶 \(q\)，共轭类数 \(N\)。反边取逆，均匀 Haar，单面权
\[
 w_\epsilon(z)=q(1-\epsilon){\bf1}_{z=1}+\epsilon,\qquad 0<\epsilon<1.
 \tag{NFC53}
\]
空间 \(M\) 步，半座桥高 \(n\) 步，臂长 \(d'\) 步，\(2d'<M\)。按 [NS34–36](../physical-slit194/README.md)，任一方向每片有 \(l\) 键时，真实一步为
\[
 W_1=P_{\bf1}+(1-\epsilon)^l(P_{\rm cl}-P_{\bf1}),\qquad
 W_b=P_{\bf1}+(1-\epsilon)^{lb}(P_{\rm cl}-P_{\bf1}),\quad
 \operatorname{Tr}W_b=1+(N-1)(1-\epsilon)^{lb}.
 \tag{NFC54}
\]
这里 \(b\) 计格步。\(P_{\rm cl}\) 是按片有序积共轭类作条件平均，核为
\(|C(B)|{\bf1}_{[B]=[C]}\)，\(C(B)\) 表中心化子。展开单面权，只要有一处取常数，平坦条件断成链，积分为一。全取平坦，起点有 \(|C(B)|\) 个兼容选择或无解。两轴逐点严格正、谱非负。任意给一处远片的 \(H\) 后，整片核的秩仍至多 \(N\)，故
\[
                      D_r=0\quad(r\ge N).
 \tag{NFC55}
\]
这一步是限制热核的一个变量。更强地，外片号只读带外的共轭类，给远片全部、局部两墙 \(D\)，中列的 \(n\) 根时间键仍服从积 Haar。在上墙的开弧内任选中点规变，沿局部墙解 \(g_{x+1}=c_x^{-1}g_x c_x\)，可保持该弧所有原键。弧外任意补全。连同柱内部顶点的任意点规，这些变换在时间键序列上传递，保持所有远片和下墙以及所给上墙。故给 \(H,D\) 或补齐远片后均为同一行，
\[
               \imath_\Sigma(V:G\mid H,D)=0,\qquad
               \operatorname{rank}K_C=1
 \tag{NFC56}
\]
（单框独立试验，\(C=(H,D)\)）。此项对每个正 \(\epsilon\) 精确成立。

现在算 NFD78 的另一张表。臂上两墙给足，记有序积为 \(B,C\)，两端时间键有序积为 \(v,a\)。原臂对全部私有边积分的密度为
\[
 m_\zeta(v,a)=q\alpha{\bf1}_{a=B^{-1}vC}+1-\alpha,\qquad
 \alpha=(1-\epsilon)^{nd'} .
 \tag{NFC57}
\]
这是一个圆盘的积分。可沿面在对偶图上的树逐块合并，两相邻块的公共边只积分一次，权作群卷积。补边在最终边界词内成对，给定外沿后内点可用树规变积掉。等价地先把每条时间列内的 \(n-1\) 根键规到一，沿每列的横键逐层卷积出一条带，再沿 \(x\) 逐列积分。卷积后的密度是平坦点质量与常数的混合，平坦系数逐面相乘。对剩余的列内坐标核为常数，故奇异值为 \(1\) 一根、\(\alpha\) 共 \(q-1\) 根及零根。没有把 \(q\) 维的计数底当作概率底。

按 NFD77，令 \(\beta_o=(1-\epsilon)^{2n(M-d')}\)，\(G_o\) 为普通 \(2n\) 拼圆沿 \(x\) 的补臂核。它在两份时间列积 \((v,v')\)、\((a,a')\) 上为
\[
 G_o=1-\beta_o+\beta_o
     |C(v(v')^{-1})|\,
      {\bf1}_{[v(v')^{-1}]=[a(a')^{-1}]},\qquad
 L_\zeta(v,a)=\int m_\zeta(v',a')G_o\,dv'\,da'.
 \tag{NFC58}
\]
若 \(a=B^{-1}vC\)，取 \(m_\zeta\) 中的平坦部分，对所有 \(v'\) 均配对，得到 \(L_\zeta\ge\alpha\beta_o N\)，因为 \(q^{-1}\sum_s|C(s)|=N\)。若不匹配，则 \(m_\zeta=1-\alpha,\ L_\zeta\ge1-\beta_o\ge1-\alpha\)。故只要 \(\alpha\beta_o\ge1/2\)，对每处墙和所有端点有
\[
               L_\zeta/m_\zeta\ge N/(2q).
 \tag{NFC59}
\]
特别，任何覆盖 NFD77 的乘积包络 \(u(v)h'(a)\)（允许依完整列坐标）均满足同一下端。把任意秩 \(r\) 的加权逼近除回乘子仍是秩至多 \(r\)，其误差平方至少为 \(N/(2q)\) 乘未加权最优误差。于是
\[
 \boxed{\quad
 \int d\zeta\sum_{j>r}s_j(\sqrt u\,m_\zeta\sqrt {h'})^2
            \ge\frac{N}{2q}(q-r)\alpha^2,\qquad 1\le r<q .
 \quad}\tag{NFC60}
\]
取 \(\Gamma=S_f\)，\(N\) 是分拆数，\(\log N\le3\sqrt f,\ \log q\ge (f/2)\log(f/2)\)，见 NS37 的生成函数估计。仅为比较指数令 \(W_{\rm test}=\sqrt N,\ U_{\rm test}=\log W_{\rm test}\)。对任何固定 \(c>0\)，充分大 \(f\) 有 \(N\le r=\lfloor e^{cU_{\rm test}^2}\rfloor\le q/2\)，故 NFC60 至少为 \(N/16\)，而 NFC55–56 仍为零。所有步可先对齐再取 \(\epsilon>0\) 充分小，使任意预排有限个普通迹任意接近 \(N\)。对称群的共轭类在取逆下不变，半移和固定墙交换在类空间上均为恒等，重复这些交换亦然。故仅凭这些热谱、正步、交换及大包络尾，不能反推远片信息大，或反过来用小的远片尾去消去 NFD78。

**同一个模型换成接触墙。** 平坦极限下，给两张相容整墙，中列积在中心化子陪集上均匀。只给一张整墙，另一张留连续缺段，给 \(D\) 仍能作上面的开弧点规。故
\[
 \imath(V:A\mid\mathcal D)=\log|C(B_0)|,\qquad
 \imath(V:G\mid\mathcal D\setminus G)=\log q-\log|C(B_0)|
 \tag{NFC61}
\]
在平坦律有质量的原子上成立，\(B_0\) 表整周积。两者合计 \(\log q\)。对严格正小 \(\epsilon\) 按有限表连续性趋于这两值。这里不用 NCX8 的四维图。此例不具备四维固定群、曲率图、可辨双厚室、一次真权和普通 S1 全历史，不能作为纯 \(SU(2)\) 的反例。它排除的是跨几何搬运的推理。四维原墙给定两个非共轴的独立回路后，精确稳定子已只有中心，见 NCX9–10，不能把此处任意初点规假设搬入。

### 8.1　用真的一次变号权再验一遍

上面的 \(W_{\rm test}\) 是比较用参数。可以在同一族二维正单面模型中直接实现这一级的**一次变号权**。以下仍不具备可辨室，故把所有移动号的总权写成 \(W_{\rm all}\)，与 NFC2 区分。

取 \(\Gamma=S_f\times C_2\)，第一因子阶 \(q=f!\)、共轭类数 \(N\)，全群阶 \(Q=2q\)、类数 \(2N\)。一个周期格有 \(M\) 列、\(T\) 行，\(\mathcal A=MT\)。两因子单面权相乘，各用 NFC53，分别取
\[
  (1-\epsilon_s)^{\mathcal A}=\sigma=e^{-1/N^3},
  \qquad (1-\epsilon_2)^{\mathcal A}=\omega=e^{-2/\sqrt N},
  \qquad K(j)=(1+(N-1)\sigma^j)(1+\omega^j).
  \tag{NFC62}
\]
沿两轴都可，先对齐所有分点再取正参数。\(K(j)\) 是普通 \(j\) 周热迹，任一整步的核逐点严格正且谱非负。取 \(c_*=\log[K(1)/K(2)]\)，调平一周的迹 \(\mathcal X=e^{c_*}K(1)\)。非零根的两两差均为 \(O(N^{-1/2})\)（实际按乘积有至多四种取值）。由于 \(K(2)\asymp N\)，三时差的双和及等权根的方差恒等式给
\[
 \mathcal X=2N+O(1),\qquad
 \mathcal X [K(1)K(3)/K(2)^2-1]=O(1),\qquad c_*=O(N^{-1/2}).
 \tag{NFC63}
\]
调平只给固定整弧乘 \(1+O(N^{-1/2})\) 的常数。下文未归一核仍用原单面权。

移动 \(g\) 翻转一只空间割的二元中心。报告号是两端片的有序积类相同则读该类 \(i=(\lambda,\pm)\)，否则进一个固定异常号。按 [SS15](../physical-sheet186/JUMP.md) 原样排窗、每窗四个小段、重复号判定、提升闭合和计数 \(N_g\)。用 [SS21](../physical-sheet186/RATES.md) 普通圆分母，记
\[
 \begin{aligned}
 a_{ig}&=\mathcal X\mu_g\{N_g=1,A_0=i\},
 &p&=(1-\omega^{1/T})/2,\\
 a_{ig}&=e^{c_*}\sigma T p(1-p)^{T-1}+d_i,
 &d_i&\ge0,\qquad \sum_i d_i=O(N^{-1/2}),\\
 W_{\rm all}&=\sum_i a_{ig}\sim 2\sqrt N,
 &\sum_i a_{ig}^2&=O(1).
 \end{aligned}\tag{NFC64}
\]
只对 \(2N\) 个移动号求和。说明如下。沿类坐标，单步为两个独立随机矩阵的乘积。第一因子以概率 \(\sigma^{1/T}\) 保持原类，否则按全群均匀元的类重抽。第二因子以概率 \(p\) 翻号。这从 NFC54 对下一片类求积分即得。闭合时对初始类按**计数**作迹。除回普通圆再乘 \(\mathcal X\) 仅余 \(e^{c_*}\)。扭转要求二元翻号数为奇数。

全程未重抽、二元只翻一次的路径必给 \(N_g=1\)。有变点的一窗至多一个小段报异常，另外至少三个小段中有两个报同号。窗报的是变点前或后的号，沿提升次序仍只有一次变化。在每个第一因子类内，初始两种二元号把 \(A_0\) 对半分，给出 NFC64 主项。出现重抽的路径在第一因子闭合的总迹是 \(1-\sigma\)，因为至少一次重抽后的矩阵各行相同。二元有至少三次翻号的概率至多 \(\binom T3p^3\)，故总余项至多 \(2e^{c_*}[(1-\sigma)+N(Tp)^3/6]\)。用 \(Tp\sim N^{-1/2}\) 即得。普通圆中所有小段号在无重抽、无翻号时一致。有翻号必须至少两次，普通圆异常概率 \(O(1/N)\)。各 \(p_i\ge c/N\)。

以 \(a_{ig}/W_{\rm all}\) 选号，再在普通圆给指定两片的号 \(i\) 抽场，记为 \(\Sigma_{\rm all}\)。这一试验有真同号后验。对远片及一只本带开框，NFC55–56 严格成立，秩阈换为 \(2N\)。对上轮 NFD77 的权，两因子在 \(L_\zeta/m_\zeta\) 中分开，各用 NFC59。阶为 \(Q\) 的臂表的每个非零奇异值至少 \(1/4\)，因为两因子各自的 \(\alpha\beta_o\ge1/2\)（充分大 \(N\)，桥和臂占有界比例）。于是
\[
 \begin{gathered}
 U_{\rm all}=\log W_{\rm all},\qquad r=\lfloor e^{cU_{\rm all}^2}\rfloor,\quad c>0 \text{ 固定},\qquad 2N\le r\le Q/2,\\
 \int\sum_{j>r}s_j(\sqrt u\,m_\zeta\sqrt{h'})^2\,d\zeta
       \ \ge\ \frac{N}{4q}\frac{Q-r}{16}\ge\frac N{64},
 \qquad D_r=0,\quad \imath_{\Sigma_{\rm all}}(V:G\mid H,D)=0 .
 \end{gathered}\tag{NFC65}
\]
\(r\) 的上下端用 \(\log N\asymp\sqrt f\)，下端可由任取 \(2,\ldots,\lfloor\sqrt f\rfloor\) 的子集、余数填一直接得到。式中 \(D_r\) 和信息都用远片。这里 \(g\) 可移到内室以外的一条割而不动室内原边，故 \({\rm TV}(P_i^{Y_0},P_{gi}^{Y_0})=0\)。若强制 NFC2 的可辨条件，无号留下。由此反查能排除把热谱、真一次权及乘积包络自身当作跨几何反推的充分条件。

### 8.2　同一模型的三种谱可以逐项分开

在 NFC62 的试验用 NFC37，保留原边，不给图。任一缺段都含至少一条 \(x\) 键。仍用 NFC65 的 \(r\)。则
\[
 \boxed{\qquad
 {\cal F}_r=o(N),\qquad {\cal S}_{\ell s,r}=2N+o(N),\qquad
              {\cal P}_{\ell,r}=2N+o(N).
 \qquad}\tag{NFC66}
\]
同一批真实信息密度在 \(\Sigma_{\rm all}\) 下有
\[
 \frac{F_0}{U_{\rm all}^2}\longrightarrow 0,\qquad
 \frac{J_{\ell s}}{U_{\rm all}^2}\longrightarrow +\infty,\qquad
 \frac{B_\ell}{U_{\rm all}^2}\longrightarrow 0
                    \quad\text{依概率}.
 \tag{NFC67}
\]
所以即使同片平方尾几乎耗尽全迹，实得对数也可能达不到相应的门槛。下面给出证明，不以某种不可约表示的典型维数作为输入。

**第一步，平坦极限的两种桥。** 全群第 \(i\) 类的中心化子阶记为 \(s_i\)，类大小 \(Q/s_i\)。平坦圆每类贡献未归一质量一。给两张相容墙，沿一列的时间积在 \(s_i\) 个解上均匀，两端列积是一一确定的。给足每列的积后它的其它键按独立 Haar 分解，各列用严格内部点规作证。若只缺一段则另一张完整墙已给，这一段的积令缺口所在墙的全积在同类内均匀。每个值对应中列积的一块解集，各块两两不交。故两种归一平方根表分别有 \(s_i\) 和 \(Q/s_i\) 根相等的非零奇异值。下标 0 表示全平坦，故
\[
  {\cal F}_{r,0}=\sum_i(1-r/s_i)_+,\qquad
  {\cal S}_{\ell s,r,0}=\sum_i(1-rs_i/Q)_+ .
  \tag{NFC68}
\]
NFC61 的两项分别是 \(\log s_i,\log(Q/s_i)\)。再给一张墙的余片及前后两片，左右两段积在乘积属于指定类的条件下取积 Haar。固定间隙键可分别吸收到两变量，两个边缘仍均匀，故 \(B_\ell=\log s_i\)。

**第二步，类的计数。** 记 \(p(f)=N\)，\(b=\lfloor f^{3/4}\rfloor\)。均匀分拆的最大部分和部分数同时不超过 \(b\)，只例外 \(o(N)\) 个。确实删除一个大部分计数，再反射分拆图得
\[
 \#\{\text{最大部分或部分数}>b\}
      \le 2f p(f-b),\qquad
 \frac{p(f-b)}{p(f)}
      \le \frac{C(f/b)^4}{b^3}.
 \tag{NFC69}
\]
末式在一个 \(f-b\) 分拆上加四个总和 \(b\)、每个至少 \(b/8\) 的部分。可选前面三个在 \([b/6,b/5]\)，有 \(\gtrsim b^3\) 种，给定结果后可删除的有序四元组至多 \((8f/b)^4\)。相乘后例外比例 \(O(f^{-1/4})\)。对其余类，若有 \(m_j\) 个 \(j\) 循环，则 \(s_i=2\prod_j j^{m_j}m_j!\le2 f^{2b}\)，因为可转动各循环并置换等长循环。因此 \(\log s_i=o(f)\)，而 \(\log r\asymp f\)，\(\log Q\gtrsim f\log f\)。这已证明平坦情形的 NFC67 及前两种尾。

**第三步，同片表。** 固定另一墙和余片，仍记前者的类为 \(i\)。在概率 Haar 底，将第二段积取逆并吸收固定键，归一 HS 表变为
\[
 B_i(x,y)=\sqrt{s_i}\,{\bf1}_{[xy^{-1}]=i},\qquad
 \sum_i\sum_{a\le r}s_a(B_i)^2
          \le\sum_{\nu}\min(1,r/d_\nu^2).
 \tag{NFC70}
\]
右侧 \(\nu\) 逐个遍历下面构造的 \(2N\) 个不可约酉表示，\(d_\nu\) 为维数。未归一热核固定墙时多乘 \(\sqrt{s_i}\)，给该类墙的 Haar 质量为 \(1/s_i\)，两者的平方权刚好消去。

先证不等式。对任意两个不可约酉表示，平均 \(\nu(g) A \nu'(g)^*\) 得交织算子。不同型时由核和像为不变子空间知其为零，同一型时减去一根特征值乘恒等后取核，知平均为 \({\rm Tr}(A)I/d_\nu\)。对矩阵单位逐个用，故矩阵系数空间两两正交，每块维数 \(d_\nu^2\)，且角色满足 \(\sum_i|\chi_\nu(i)|^2/s_i=1\)。中心卷积 \(B_i\) 在这一块为标量，取迹知模为 \(|\chi_\nu(i)|/(d_\nu\sqrt{s_i})\)。全部块对全部类的平方和恰为 \(2N\)，即 \(\sum_i\|B_i\|_{\rm HS}^2\)，故无遗漏的正根。每类取前 \(r\) 根时一个块至多贡献该块能量的 \(\min(1,r/d_\nu^2)\)，对类求和得 NFC70。

给出维数证明。任取 \(f\) 的分拆 \(\lambda\)。按其行长的图填入 \(1,\ldots,f\)，每个数一次。将各行内顺序忘掉，所得有序行集 \(\{t\}\) 作正交基。令 \(C_t\) 是在 \(t\) 的每列内自由置换数字的群，在置换行集的复表示中取
\[
 \kappa_t=\sum_{\gamma\in C_t}{\rm sgn}(\gamma)\gamma,\qquad
 e_t=\kappa_t\{t\},\qquad
 d_\lambda=\dim{\rm span}\{e_t\}
     \ge\prod_j b_j!\ \ge\ \frac{f!}{D^f}.
 \tag{NFC71}
\]
这里 \(b_j\) 是各条行列指标和不变的斜线的格数，\(D\) 是这类非空斜线数。先核对不可约性。若一张行集有两枚同列数字落在同一行，互换二者即令 \(\kappa_t\) 在它上为零。否则第一行从每列各取一个，依次删行可知它等于某个 \(\{\gamma t\}\)，相应 \(\gamma\) 唯一。因而 \(\kappa_t\) 将所有向量映到 \(e_t\) 的一维空间，在原行集上的系数即该向量与 \(e_t\) 的内积（取对原向量线性的约定）。任意非零不变子空间若在这些 \(e_t\) 的张成内，必对某个 \(e_t\) 内积非零，故包含一个 \(e_t\)，进而包含全部。若此表示能嵌入形状 \(\mu\) 的行集表示，\(\kappa_t\) 必在后者非零，因为 \(\kappa_t e_t=|C_t|e_t\)。于是其前 \(k\) 行每列能取的数字至多为 \(k\) 与列高的较小者，故 \(\sum_{j\le k}\mu_j\le\sum_{j\le k}\lambda_j\)。同型须反向也成立，形状相同。乘上二元因子的两个角色就有全群 \(2N\) 个互不同型的表示。

将每行升序后逐行读，按字典序排列行集。若 \(t\) 横竖均升序，则 \(e_t\) 最小词为 \(\{t\}\)，因为列置换首次改动的行只能换入下方更大的数字，不同行列升序表有不同最小词。沿斜线按指标和递增填数字，每条斜线内任意排列仍横竖升序。所得 \(e_t\) 线性无关，给 NFC71 首个下端。末式用多项式系数不超过 \(D^f\)。按 NFC69，除 \(o(N)\) 个表示外，\(D\le2b\)，故 \(\log d_\nu\ge (f/4)\log f-O(f)\)，这里 \(\log f!\ge f\log f-f\) 可由积分得到。NFC70 右侧为 \(o(N)\)。平坦同片尾因此是 \(2N+o(N)\)。

**第四步，回严格正格。** 在高 \(2h\) 的普通拼圆上，两因子各面的平坦项全取时，系数 \(a=(\sigma\omega)^{2h}=1-O(N^{-1/2})\)，这里 \(h\) 为周长份额。全质量至多 \(2N\)，其余项均非负。记三种未归一表为 \(B\)，对应平坦表为 \(B_0\)。每一份 \(B^2\) 都是此拼圆的一个边缘，故
\[
 \int|B^2-B_0^2|\le 4N(1-a)=O(\sqrt N),\qquad
      \|B-B_0\|_{\rm HS}^2\le O(\sqrt N).
 \tag{NFC72}
\]
NFC45 的距离估计给 NFC66。普通一周同理，故与平坦概率的 TV 为 \(O(N^{-1/2})\)。平坦时 \(i\) 均匀，NFC64 的先验也在 \(O(N^{-1})\) 的 TV 内，故 \(\Sigma_{\rm all}\) 与普通平坦律的 TV 为 \(O(N^{-1/2})\)，只需把原先验换掉并保留其条件律。任一信息密度的四个实得边缘对数因换律改变超过一，各付固定倍 TV。由此得 NFC67。所有这些大尾或小尾结论均在严格正单面权下，对平坦支撑外的原子没有作除零比较。

### 8.3　保持两轴物理热算子和全部中心，换掉三种条件谱

取同一个 \(N=p(f)\)，\(f\ge3\)。把第一因子 \(S_f\) 换成旋转阶 \(m=2N-3\) 的二面体群 \(\langle a,b\mid a^m=b^2=1,\ bab=a^{-1}\rangle\)。仍乘 \(C_2\)，沿用 NFC62 的两个正参数。旋转类为单位和 \((m-1)/2\) 对互逆元，反射全一类（乘二在模 \(m\) 下为双射）。其中心平凡，和 \(S_f\) 一样。于是新全群的阶、类数和中心为
\[
          Q'=8N-12,\qquad 2N,\qquad C_2 .
 \tag{NFC73}
\]
两模型各自的完整物理片空间是按片积类取函数的 \(2N\) 维空间。由一棵树上的点规可将片规到只剩一根全周积，最后的规变按共轭。对任意横向或纵向的真步热弧，令 \(\xi\) 为其扫过面数除以 \(\mathcal A\)，\(P,P_2\) 分别为两因子概率底上的常数投影，则
\[
 W(\xi)=[P+\sigma^\xi(1-P)]\otimes[P_2+\omega^\xi(1-P_2)],
 \quad C_g=1\otimes(2P_2-1),\quad {\cal R}=1 .
 \tag{NFC74}
\]
\({\cal R}\) 为取逆类反射，两种群都与逆元同类。完整片平移也为恒等。两个第一因子空间间任选将常数单位向量送到常数单位向量的酉算子，张量上第二因子的恒等，一次就交织这些算子，对两轴、所有步骤、共同调平、乘积及其迹均相容。多副本上还可插只交换完整副本的置换。以同样方式只在固定两墙间交换两条私有路径，作用在合并列积上为取逆，仍由 \({\cal R}\) 覆盖。这些结论不要求酉算子将每个类指示函数送到另一个类指示函数。NFC64 的主项及总余项上端也一样，未断言逐号余项相等。

在新模型，NFC57 的整臂核秩至多 \(Q'\)，乘任意左右权仍然如此。给全墙后 \(V\) 各键只通过一只列积进入积分，由严格内部点规可见。这同样适用于同时给 \(A\)，以及把墙的一段留作变量。给对墙和余片后热核也只读各段积。故取 NFC65 的同一数值 \(r\)，充分大 \(f\) 有
\[
 {\cal F}'_r={\cal S}'_{\ell s,r}={\cal P}'_{\ell,r}=D'_r=0,\qquad
     \int\sum_{j>r}s_j(\sqrt u\,m'_\zeta\sqrt{h'})^2\,d\zeta=0 .
 \tag{NFC75}
\]
对比 NFC65–67。以共同的 \(r\) 验两边即可，因 \(r/Q'\to\infty\)。新模型三项信息除以 \(U_{\rm all}^2\) 均依概率趋零，由每个平坦信息至多 \(\log Q'\) 和 NFC72 同样的 TV 比较得到。这给出保持整片热算子抽象酉等价后仍可发生的严格分离。用条件谱时的共同固定边、逐点乘法及给图后的 Haar 分解都需要额外数据。NFC48 共享 \(u\) 的折叠就用到了这种数据，不能从 NFC74 的乘积迹直接读出。两模型都是二维变群，均不满足四维指定历史。

## 九　用同一普通拼圆直接截条件密度

NFC66–67 中同片分行列的大尾没有传到大信息。这提示可在普通圆上改用一个更紧的充分上端。本节改的是计算费用所用的量，**实际待估的分母仍取原试验**。

### 9.1　逐公共资料的一个阈值

给非负表 \(B_u(x,y)\)，令 \(b_u(x)=\int B_u^2\,dy,\ n_u=\int b_u\,dx,\ p_u(y\mid x)=B_u^2/b_u(x)\)。略过零行。这里 \(x\) 为已给输入，\(y\) 为输出。对 \(t\ge0\)，取
\[
 \mathcal E_t(B)=
       \inf_{q_u}\int[\,B_u(x,y)^2-e^t b_u(x)q_u(y)\,]_+\,du\,dx\,dy ,
       \qquad q_u\ge0,\quad \int q_u\,dy=1.
 \tag{NFC76}
\]
允许指定一个 \(q_u\) 给上端，例如用该表的普通输出边缘。取 inf 时每个 \(u\) 只需找一个实阈值。设
\[
 \begin{aligned}
 R_{u,y}(z)&=\int{\bf1}_{p_u(y\mid x)>z}\ b_u(x)\,dx/n_u,\\
 \mathcal E_t(B)
   &=\int n_u\max_{0\le\gamma\le1}
        \left[\int dy\int_0^\infty\min\{R_{u,y}(z),\gamma\}\,dz
                      -e^t\gamma\right]du .
 \end{aligned}\tag{NFC77}
\]
证明逐 \(u\) 进行。写 \(v(y)=e^t q_u(y)\)。费用除以 \(n_u\) 就是积分 \(z>v(y)\) 的 \(R\)。补回 \(z\le v(y)\) 的截幅 \(\min(R,\gamma)\) 至多费 \(e^t\gamma\)。反向取使 \(\{R>\gamma\}\) 体积不超过 \(e^t\)、\(\{R\ge\gamma\}\) 体积至少 \(e^t\) 的水平。两集合在每个 \(y\) 上都是从零开始的区间，端点无关。对 \(\gamma>0\)，后一体积至多 \(1/\gamma\)，在上下长度之间按同一比例插到预算即可取等。若 \(\gamma=0\)，填满正支撑后随便补足。阈值可由有理水平集取下确界，插值和填补可测。这里 \(R\) 对 \(y,z\) 积分为一。与 NFC51 同样需要逐公共资料取极值。

若用 \(y\) 空间的前 \(r\) 根实或复左、右奇异向量（依表的行列约定）作为正交基 \(e_j\)，投影 \(P\)，令 \(q_u=r^{-1}\sum_{j\le r}|e_j|^2\)，不足补概率。因 \(|PB|^2\le r b_u q_u\)，在 \(B^2>4r b_u q_u\) 上有 \(|B-PB|\ge B/2\)。故
\[
 \mathcal E_{\log(4r)}(B)\le 4{\cal T}_r(B),\qquad
 \mathcal E_t\!\left(\sqrt{a B^2+L}\right)
       \le a\mathcal E_t(B)+\int L\quad(a\ge0,\ L\ge0).
 \tag{NFC78}
\]
次式直接沿用同个 \(q_u\)，增加的行质量只减费用。没有 \(e^t\int L\) 的损失。

### 9.2　选择普通表，再按真试验读信息

前两表取 NFC37 的 \({\cal F},{\cal S}\) 原振幅，记为 \(B_F,B_S\)。输出都为 \(V\)，输入分别为 \(A,G_{\ell s}\)，公共资料分别为 \(\mathcal D,C_{\ell s}\)。第三表在 \(T=T_\ell\) 两边各半个带宽放整片 \(S,S'\)，一张在带内。取
\[
 B_\diamond=\sqrt{W_h(S,S') W_{h/2}(T,S) W_{h/2}(T,S')}.
 \tag{NFC79}
\]
这恰是高 \(2h\) 的普通圆读三片所得的未归一平方根。给 \(u=(H_\ell,S,S')\)，输入 \(G_{\ell L}\)，输出 \(G_{\ell R}\)，记该分行列为 \(B_P\)。实得 \(B_\ell\) 相应改为 \(B_\ell^\diamond=\imath_\Sigma(G_{\ell L}:G_{\ell R}\mid H_\ell,S,S')\)。NFC34 中的换片仍可用。此时先把 \(T_\ell,T_{3-\ell},S,S'\) 四张片按 NT7 分开，最小间距 \(h/2\)。在给 \(I,T_{3-\ell}\) 后**同时**增加 \(S,S'\)，仍只换四个边缘。给这两片后，\(I,T_{3-\ell}\) 都在所夹真桥以外，可同时去掉。此处改变的只是一项信息的条件，未将带内 \(S\) 加到 \(F_0,J_{\ell s}\) 的条件中。因此 NFC35 对 \(B_\ell^\diamond\) 仍成立。

远片也用 NFC79，将 \(h\) 换为 \(b\)，\(T=(H,G)\)。输入 \(S,S'\)，输出 \(G\)，公共资料 \(u=H\)，记为 \(B_D\)。\(J,Y\) 必须在该半宽对所夹带以外，允许给号独立的其它样本。实得信息仍是 \(z_D=\imath_\Sigma(G:Y\mid H,J)\)。故四个上端中的前三个只用一只普通 \(2h\) 圆，远片只用普通 \(2b\) 圆。

令 \(z_F=F_0,\ z_S=J_{\ell s},\ z_P=B_\ell^\diamond\)。每一种有
\[
 \boxed{\begin{gathered}
 \Pr_\Sigma\{z_j\ge 2t+1\}
       \le e^{-t}+\frac{C}{W}\sqrt{\mathcal E_t(B_j)},\\
 I_j=E_\Sigma z_j\le 3+C\int_0^\infty
                \min\{1,\sqrt{\mathcal E_t(B_j)}/W\}\,dt ,
      \qquad j\in\{F,S,P,D\}.
 \end{gathered}}\tag{NFC80}
\]
一般的证明如下。设实际输出密度给全部输入后为 \(p^+\)，只给公共资料为 \(p^0\)。在原根上 \(p^0<e^{-t}q_u\) 的概率至多 \(e^{-t}\)，因为 \(q_u\) 只看公共资料。其余高值处 \(p^+\ge e^{t+1}q_u\)，故只需支付对实际输入和公共资料平均的
\[
 (1-e^{-1})^{-1}\int[p^+(y)-e^t q_u(y)]_+\,dy .
 \tag{NFC81}
\]
对 \(F,S,P\)，\(p^+\) 就是 \(p_u(y\mid x)\)。对远片，\(p^+\) 为给 \(H,J,Y\) 的 \(G\) 预测，按真后验摊开 \(S,S'\) 即为 \(p_H(G\mid S,S')\) 的混合。由正部凸性可先揭开两片再付费。没有用一个外层先验代替该后验。

剩下的每次收费都是零到一的函数 \(r_0\)。对 \(F\) 先将 \(A\) 按整墙真桥积分，对 \(S\) 整墙已给足，对 \(P,D\) 将 \(T\) 按 \(S,S'\) 间的完整真桥积分。于是 NFC11 给
\[
 W E_\Sigma r_0\le C\sqrt{\int b_u(x) r_0(u,x)\,du\,dx}.
 \tag{NFC82}
\]
这里 \(r_0\) 指 NFC81 中未乘常数的积分。右边恰是 NFC76 指定 \(q_u\) 的费用开根。逐 \(q_u\) 取优并积分高尾，得 NFC80。特别 \(P\) 的比较用的是三片普通圆的原积分，远片的 \(q_H\) 也不必读取任何其它框的墙或训练记录。

把 NFC35 的门槛取 \(2\theta\)，NFC80 用 \(t=\theta/2\)，则
\[
 \boxed{\quad
   \mathcal E_t(B_F)+
      \sum_{\ell=1}^2\big[\mathcal E_t(B_{S,\ell L})+
         \mathcal E_t(B_{S,\ell R})+\mathcal E_t(B_{P,\ell})\big]
        \ \ge\ c W^2 .
 \quad}\tag{NFC83}
\]
连续长弧仍只有三项。同样，RC30–32 的 \(tk e\) 可直接用 NFC80 的 \(D\) 项期望上端乘常数控制（该处 \(t\) 取 RC 门槛）。这里的积分界无须估计 \(\log X\)，不要求一次选中所有真号的短名单。

**严格性。** 在 NFC62 的对照里，\(t=cU_{\rm all}^2,\ c>0\) 固定。对 \(B_P\) 给 \(u\) 后平坦条件表的两个边缘均匀，真输出在指定类关系上是均匀边缘的 \(s_i\) 倍。用此边缘作 \(q_u\)，在平坦底外任意补全。NFC78 次式沿用 NFC72 的全平坦项，故
\[
 \mathcal E_t(B_P)\le\sum_i(1-e^t/s_i)_++O(\sqrt N)=o(N),\qquad
 \mathcal T_r(B_P)=2N+o(N)
       \quad(r=\lfloor e^t\rfloor).
 \tag{NFC84}
\]
次式因全平坦条件仍是 NFC70 的类卷积表，每类总权一，正参数仍有 NFC72。此例显示在同一三片表上，截条件密度可以通过，而基于平方尾的充分条件未满足。在本带单缺段上，NFC67 与 NFC80 则迫使 \(\mathcal E_t(B_S)\gtrsim N\)，因为 NFC10 的外权上端在此也成立（\(\sum a_{ig}^2=O(1)\)，\(p_i\gtrsim1/N\)，固定弧热核差的 HS 范数有界）。整体判据依然需要控制所有相应项。

### 9.3　保留整墙平均的平方

NFC82 还用了 \(r_0^2\le r_0\)。若小量摊在许多整墙上，这一步可有很大损失。记 \(w\) 为控制外弧的那两张整墙。在 \(F,S\) 中为 \(\mathcal D\)，在 \(P,D\) 中为 \(S,S'\)。记
\[
 \begin{gathered}
 d\nu(w)=W_h(w)^2\,dw,\quad
 R_q(w)=E_{B^2}\!\left[\int[p_u(y\mid x)-e^t q_u(y)]_+\,dy\ \middle|\ w\right],\\
 \mathcal E_t^\square(B)=\inf_{q_u}\int R_q^2\,d\nu\ \le\ \mathcal E_t(B),\qquad
 \Pr_\Sigma\{z_j\ge2t+1\}
      \le e^{-t}+(C/W)\sqrt{\mathcal E_t^\square(B_j)} .
 \end{gathered}\tag{NFC85}
\]
远片用 \(b\) 代 \(h\)。条件期望先归一对应的普通桥，\(\nu\) 保持原质量。四种表的 \(w\) 都由 \(u,x\) 决定。保留 NFC11 证明中外弧与 \(W_h R_q\) 的 Cauchy 即得。从而 NFC80 的积分式和 NFC83 的每项均可换成 \(\mathcal E_t^\square\)。

还能用 NFC77 的阈值给出精确对偶，
\[
 \boxed{\quad
 \mathcal E_t^\square(B)=\max_{0\le f(w)\le1}
       \left\{2\mathcal E_t\!\left(\sqrt{f(w)}B\right)-\int f(w)^2\,d\nu(w)\right\}.
 \quad}\tag{NFC86}
\]
在 \(L^2(\nu)\) 取所有大于等于某个 \(R_q\) 的函数，再取闭包。正部凸，故该集凸，取最小范数元 \(f_*\)。具体地，最小化列由中点与平行四边形恒等式知为 Cauchy，闭性给极小值。截到 \([0,1]\) 保持在集内且不增范数，故 \(0\le f_*\le1\)。沿 \(f_*\) 到 \(R_q\) 的线段展开平方得 \(\langle f_*,R_q\rangle\ge\|f_*\|^2\)。另一方面对任意 \(0\le f\le1\)，\(2\langle f,R_q\rangle-\|f\|^2\le\|R_q\|^2\)。由于 \(f\) 只读 \(u,x\)，\(\inf_q\langle f,R_q\rangle=\mathcal E_t(\sqrt f B)\)。先取 inf 再代 \(f_*\) 即证。\(f\) 不能被当作新的公开条件去任选 \(q_{u,w}\)。对偶中固定某一个 \(f\) 只给下端，实际给上端可直接选 \(q_u\) 算 NFC85。

平方费的最优输出可以改变。例如 \(w=x=y\) 为两点，质量 \(a>b>0,\ a+b=1\)，只给一个 \(u\)，\(t=0\)。若第一点的输出预算为 \(v\)，线性费用 \(a(1-v)+bv\) 在 \(v=1\) 最小。平方费 \(a(1-v)^2+bv^2=ab+(v-a)^2\) 在 \(v=a\) 最小，NFC86 取 \(f=(b,a)\) 给同值。

再给一个阶数也可相差的小表。一个 \(u\)，均匀 \(x=1,\dots,m\)，输出以概率 \(1-\eta\) 报共同空字，否则报 \(x\)。取 \(w=x\)，未归一总量 \(Z\)。写 \(b=e^t\)，则
\[
 h_*=\left[\eta-\frac{b-1+\eta}{m}\right]_+,\qquad
 \mathcal E_t=Z h_*,\quad \mathcal E_t^\square=Z h_*^2,\qquad
 {\cal T}_r=Z\eta(1-r/m)\quad(1\le r\le m).
 \tag{NFC87}
\]
按置换平均可取每个非空字同权。先给空字分满 \(1-\eta\) 的预算，再等分余款，因为空字每单位减费一，非空字每单位至多减 \(1/m\)。各行余量相同，Jensen 给平方的最优性。振幅行 Gram 除以 \(Z\) 是 \([\eta I+(1-\eta){\bf1}{\bf1}^*]/m\)。若 \(\eta=W^2/Z\to0\)，\(b\ll m\eta,\ r=\lfloor b\rfloor\)，则平方费为 \(o(W^2)\)，其余两费均为 \((1+o(1))W^2\)。此处 \(W\) 只是小表的比较量。该小表说明保留平方的收益，未把它嵌入 Wilson 圆。

## 十　物理标尺和结论边界

沿 [PE §12](../physical-pressure137/README.md)、[NC42](../physical-corridor189/README.md) 和 [NE 附录戊](../physical-elbow192/README.md) 的对照。NFC6–8、47–51 适用于一般正表，物理判据另需 NFC1–4 和真实分隔。

* 紧致 \(U(1)\) 在每个固定物理盒取 \(\beta=B_0\log(1/a_{\rm lat}),\ B_0>8\) 逐次加细，留磁分量。\(v_j=\coth(\pi j/32)\) 时，一色与三独立色 \(c=1,3\) 的 \(\limsup K(2)/\sqrt{K(1)K(3)}\le[4v_1v_3/(v_1+v_3)^2]^c<1\)。热秩即使因平坦角增长，也未给 NFC1 的三时条件。
* 三色自由 Maxwell 留整数电磁通量，先逐形状连续化。热长 \(\rho x\)，空间 \((x,Y,Z)\)。固定 \(Z\) 令 \(x=Y\to\infty\) 时通量因子按 \([x/(j\rho Z)]^3\) 增长，单该因子的三时比为 \(64/27\)。两横长固定只延长 \(x\) 时，热秩有界。去谐和后的横光子模有 \(YE_\gamma=2n\operatorname{arsinh}\sin(\pi/N_x)\)，\(n=Y/a_{\rm lat},\,N_x=x/a_{\rm lat}\)。方盒趋 \(2\pi\)，反动量对 \(4\pi<32\)。在 \(8\mid n\) 时，NC42 分母的 \(k=\pm1\) 两项已达零项的一半，故方盒预测率至多 \(2/3\)。固定横长后 \(N_x/n\to\infty\)，归一能量趋零，非零项相对零项之和为 \(O(n^2/N_x^2)\)，用 \(\sin(\pi k/n)\ge2k/n\) 于 \(1\le k\le n/2\) 即得，故预测率趋一。不能混用两种限序。
* 四维等边伴随 Banks–Zaks 候选及热 \(\mathcal N=4\) 含物质权。两味伴随 Dirac 的形式两圈因子 \(2-40u\) 在 \(1/20\) 消失，不能确立共形相。若等边尺度不变正热表有限，\(X\) 有界。两种不同正根 \(a,b\) 及重数 \(p,q\) 对三时差至少贡献 \(pq ab(a-b)^2\)。热 \(\mathcal N=4\) 还须检验平坦方向和换轴的反周期自旋结构。周期超迹不能代替 NFC36 的正墙底。
* 三维 Ising 型解禁闭临界短边 \(Z_c=1/T_c\) 固定，\(Z_c/u_n\to0\)。固定裸格热层数时 \(N_\tau a_{\rm lat}\to0\)。二者均不满足四边同比。开链 \((\tanh\beta)^j\) 逐项正也可以趋零。
* UV 取 \(\beta\asymp\log L\)，\(4\sin^2(\pi/L)\ll1/\beta\)，恢复物理平方单位要乘 \(a_{\rm lat}^{-2}\)。正余弦对逐点平方和分不出最低模和 \(k=\pi/2\) 的 \(8\sin^2(k/2)=4\)。两时间 \(f(t)=ae^{-vt}+be^{-wt}\) 有 \(ff''-(f')^2=ab(v-w)^2e^{-(v+w)t}\)。保留共同 Gram、两时间、同色保和、\(d\chi\)、有序色括号和混合项。NFC47 的折叠次数没有物理时间量纲。小谱尾或裸格 \(O(1/\beta)\) 偏差不能单独产生物理质量。

**边界。** NFC14–19 已给一个可直接从普通热核截断计算的远片信息上端。NFC23、28 给两类生成表。NFC42、43、83、85 给同一只普通拼圆上足以排掉当前分支的组合判据。尚未把相应 Wilson 平方尾或 NFC85 的费用合计上控到 \(o(W^2)\)，没有排掉不可辨变号、中心不变方向或零动量近零根堆积，未过单尺度 32，未证指定相物理正隙。

## 十一　离线复算

两条命令分别在项目根目录和本目录运行，任选其一。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -IB math_tools/handoffs/2026-12-15/physical-facet197/check.py --lean
OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean
~~~

[check.py](./check.py) 用 Python 3、NumPy 及已缓存的 Lean 4.32.0、Mathlib，只读输入，无抽样链。分行列、任意外弧、真实后验、裁剪的交错迹和三种谱逐表重算。有限群部分用精确有理数及小群的直接枚举。奇异值及超越函数另用浮点对照。[Audit.lean](./Audit.lean) 只验有限和与标量步骤，逐条检查 117 条定理的公理依赖。连续条件、作用分隔、谱逼近和物理限序的论证在正文。

此次冷复算逐个检查 NFC1–87 的编号和 24 个相对链接。双向插入测 2,184 个实得高尾，接触墙逐算 1,105,920 个格点。另算 10,890 个 Schatten 尾、7,392 个精确权比、432 条一次翻号路径、152 张严格正双墙表、24 组等谱交织、1,080 组密度阈值和 192 组后验及平方费比较。小表按固定种子构造，测试中的正随机矩阵只验注明的有限代数步骤。
