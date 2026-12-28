# 第 193 轮 EX　两条真桥首次换边与实得端点的交叉比

2026-12-20。式号 EC。接[原史输入](../physical-stride168/INPUT.md)、[FCV1–31](../physical-cavity192/README.md)、[CP21–29](../physical-contact192/README.md)。下文把真场的一次抽取称为一根。

## 主要结果

**一只短柱的验收门槛。** 从实得侧墙单独预测中片，允许用真条件边缘。再给该柱两张端面，按柱内原作用积分预测同一中片。若可辨一次变号权 \(W\to\infty\)，则对任意预定小误率，都有一只固定正厚短柱，后者在真实中片上的密度以至少一减该误率的概率高出前者 \(b\sqrt W\) 倍，见 EC37、45。概率按越线号一次权抽号，给号抽普通场。可用一根验收，不需要实抽副本或对罕见端点取上确界。EC46–47 还给出只共号与本段短墙的真交换检验。由此给本段侧墙后的有符号近似秩须在 \(\sqrt W\) 量级以上。

**桥内用实得端点。** 给定两根共用的外带及各自原来的起点、终点。令 \(J\) 为原配对换配的两桥积分权比。对任意一串嵌套加细，将每一小段的端点取在这两根真桥上，算该段交叉比 \(J_l\)。除去至多 \((2+1/t)/\sqrt J\) 的条件概率，每一层都有 \(\sum_l J_l^{-1/2}\le t\)。下一刀可按已经看到的切口选择。证明用两条换配桥的首次越线，必须在给定端点后才把它们分开。

**短段仍可逐号验。** 在 FCV3 的两向、原来的 \(n\le c(\log X)^{1/3}\) 和 \(\sqrt z\) 标尺上，每给两条短侧墙，可从端点对中去掉固定小比例，再仅在留下的端点对之间取最坏交叉比。比例按给原号及这两条墙的**真实端点对律**计。即使每个号、每个尺度各选自己的删法，坏号的总费用仍只有 \(O_\delta(z+\exp(C_\delta N^3))\)。EC21–28 另给不取最坏值的版本。它只需一根的局部记录律。同步取两臂，用尺度 \(z\) 检验，还可要求局部配对是条件独立同律的混合。

**公开短墙后的交换。** 在 CP26 原记录上，同一根可另配两份副本，分别共用公开资料、共用公开资料及内室。任意事先给定的可逆换边，或带反向提议的随机换边，只用实得原场作用及提议密度就能检验。若 \(W\to\infty\)，在固定正质量上，一整组换边费用加选择费用都要达到两倍的 CP26 对数主项，精确余量见 EC33–34。未证明原 Wilson 史上其中任何一个反向上端。

## 一　原号、真桥与共用条件

四维基本表示 \(SU(2)\) 纯 Wilson。正边底为概率 Haar，反边取逆，正向基本面一次，\(\Re\) 为半迹。同一裸历史、指定相、共同四体积减法、完整 Gauss 谱、整数重数、真实动量及通量。\(u_k=2^ku_0\)，空间 \(u_k(4,8,32)\) 的首根归零全迹记 \(K_k\)。普通 S1 全尾，工作方圆 \(L a_{\rm lat}=16u_k\)，每周计一，
\[
 dP=Z^{-1}\exp\{\beta\textstyle\sum_p\Re U_p\}\prod_e dU_e,\quad
 X=K_k(1)^2/K_k(2)\to\infty,\quad
 X\{K_k(1)K_k(3)/K_k(2)^2-1\}=O(1).
 \tag{EC1}
\]
每个有限物理前缀先指定布局、公倍数和精度，再在足够晚参考外盒取相容细格。原序加细、扩外盒，再增长物理层。实际正整步、偶移、留正余量。预排到由 \(X\) 决定的有限个等分。只在固定原格内使用任意有限次加细。

\(T=(Z_0,Z_{1/8})\)，\(F_t=F_t(T)\) 取 [SS12](../physical-sheet186/JUMP.md) 的等变硬号，\(P_i=P(\cdot\mid F_t=i)\)。固定双厚室 \(Y\) 读小矩形乘 \(y,z\) 两周的原边。中心 \(g\) 在室与各框用共同截口。取 [SS21、27](../physical-sheet186/RATES.md) 的一次变号权 \(a_i=a_{gi}=a_{ig}{\bf1}_{gi\ne i}\)，\(\sum a_i^2\le C\)。按 [NT4](../physical-transfer188/README.md) 先去掉先验小于 \(c/X\) 的号及搭档，费 \(O(1)\) 权。TV 为事件上确界，
\[
 S_\delta=\{i:gi\ne i,\ {\rm TV}(P_i^Y,P_{gi}^Y)\ge\delta\},\qquad
 W=\sum_{S_\delta}a_i\le C\sqrt X,\qquad
 \Sigma=W^{-1}\sum_{S_\delta}a_iP_i,\qquad 0<\delta\le1 .
 \tag{EC2}
\]
仅在 \(W>0\) 使用 \(\Sigma\)。只翻 \(x\) 时截口可在室外，\(S_\delta\) 为空。

取 FCV7、25 的固定两框，最外 \(I_2\times J_2\Subset(0,1/8)\times\mathbb T\)，两宽均小于 \(1/16\)，在四端各向内移 \(h>0\) 得 \(I_1,J_1\)，\(Y\) 在最内框仍隔固定正距。省写另两周。沿 \(t\) 取公共外带 \(E=T\cup[I_2\times(\mathbb T\setminus J_2^\circ)]\)，沿 \(x\) 取 \(E=T\cup[(I_2\setminus I_2^\circ)\times\mathbb T]\)。记录取闭集上的原边，计两端。外、内切口分别为该向框的两面端墙，去掉已给 \(E\) 的边，记 \(o=(r,s),\ u=(u_-,u_+)\)。给 \(E\) 的普通真条件律写 \(P_E\)，其切口对密度写 \(p_E\)，底为余边概率 Haar。给 \(E\) 后 \(P_i,\Sigma\) 都用此律。由 FCV11–13、25，
\[
 \begin{split}
 p_E(o,u)&=F_E(o)D_E(u)M_E(o,u)/Z_E,\qquad
 M_E(o,u)=A_E(r,u_-)B_E(u_+,s),\\
 d(o,u)&=\frac{p_E(o,u)}{p_E^o(o)p_E^u(u)},\qquad
 P_i\{d\ge\delta Z_1/16\}\ge\delta/4\quad(Z_1\ge1).
 \end{split} \tag{EC3}
\]
最后一式对预定 \(Z_1\)，除去 \(O_\delta(Z_1)\) 越线权后两向均成立。该费用来自 FCV14 的外框阈值和 FCV17 的真外带比较。新抽内切口后须按原外部和新内端重填间隙，不能保留交点后的旧场。\(A,B\) 为两臂核，横截面内单端面项只放一次。固定角边后，触及各段内边的基本面不越过该段的两端与两侧墙。紧群有限格上核严格正连续，连通两外端的回程允许留在 \(F_E\) 中。

对任何一段核 \(M\) 和两根的实得端点对 \(w=(x,y),w'=(x',y')\)，置
\[
 J_M(w,w')=\frac{M(x,y)M(x',y')}{M(x,y')M(x',y)},\qquad
 \lambda_M=J_M^{-1/2}.
 \tag{EC4}
\]
任意单端正因子相消。两臂同步由外往内走时将正侧的一臂转置，核为直积，\(\lambda=\lambda_-\lambda_+\)。单臂反读时交换两端、同时转置，数值不变。两根先给同一 \(E\)，再各按 \(P_E\) 独立抽取。给定这两根的 \(o,u,o',u'\)，两根的间隙各为给真端点的桥，联合仍独立。此时 \(J_{M_E}=d(o,u)d(o',u')/[d(o,u')d(o',u)]\)。单独改变一条臂的接法时只取该臂的 \(J\)。

## 二　加细时首次换边的预算

在任意一臂或同步双臂上，将核写成严格正核的链乘积。固定原配的两对端点，以 \(P^\parallel\) 记两条独立原配条件桥。加细链 \(\mathcal P_j\) 从只有首尾开始。可在每一步读到的两份切口及独立私币上决定下一次细分，尚未读的内部仍按真桥。只考虑有限格上的有限切法。对一段 \(I\) 以首尾实际值算 \(\lambda_I\)。有
\[
 \boxed{\quad
 P^\parallel\{\max_j\sum_{I\in\mathcal P_j}\lambda_I>t\}
      \le 2\lambda+\lambda/t,\qquad t>0 .
 \quad} \tag{EC5}
\]
其中 \(\lambda\) 按整段两对端点取。允许同一层事后只留任意若干段。没有将所有可能的非嵌套划分在同一根上取最大。

**先固定每个位置的颜色。** \(\lambda\ge1\) 时概率界已足，以下设 \(\lambda<1\)。在位置 \(j\) 令 \(f_j,f'_j\) 为从 \(x,x'\) 出发的前缀核，记
\[
 a=\frac{M(x',y)}{M(x,y)},\qquad b=\frac{M(x,y')}{M(x',y')},\qquad
 t_*=\sqrt{a/b},\qquad a/t_*=bt_*=\lambda .
 \tag{EC6}
\]
当 \(f'_j/f_j\le t_*\) 着第一色，其余着第二色。首端直接给 \(x,x'\) 各自的色，末端 \(y,y'\) 已各有其色。沿第一条原配桥，从末端反读时 \(f'_j/f_j\) 是非负鞅，直到首端前一位置。确实给当前值 \(v\) 和后缀，上一步 \(w\) 的密度是 \(f_{j-1}(w)M_{j-1,j}(w,v)/f_j(v)\)，乘以前缀比积分即得当前比。第二条桥用倒数。首次到异色处停止，第一条失守概率至多 \(a/t_*\)，第二条至多 \(bt_*\)。在所有可用格位先做这次估计，包含随后可能选择的位置。故
\[
 P^\parallel\{\text{某处有一条桥失守}\}\le 2\lambda .
 \tag{EC7}
\]

**再给任意切分作局部比较。** 父段两端已经各守其色。对其插入任意一批切口，令 \(G\) 表示新切口全守色。给父段两端，设 \(P^\times\) 是两条独立的换配条件桥。第 \(l\) 个子段的右端起，交换两条路径的全部后缀。第 \(l\) 段只留端点，内部已经按对应接法积分。记 \(q_l,q'_l\) 为换配的各条桥在这些切口上恰于第 \(l\) 段换色且以后不再换色的概率。换尾在切口记录上为保 Haar 的双射。其它段的两份权相消，第 \(l\) 段的换配权对原配权是 \(\lambda_l^2\)，换配总配分对原配总配分是 \(\lambda_{\rm 父}^2\)。于是
\[
 \begin{split}
 E^\parallel[{\bf1}_G\lambda_l^2]&=\lambda_{\rm 父}^2 q_lq'_l,\\
 E^\parallel[{\bf1}_G\textstyle\sum_l\lambda_l]
 &\le\lambda_{\rm 父}\sum_l\sqrt{q_lq'_l}\le\lambda_{\rm 父}.
 \end{split} \tag{EC8}
\]
两次用 Cauchy。各条换配桥只可能有一次首次换色，故两串概率各和至多一。第一行的乘积用到了**换配**条件桥的独立性。未把两根给号后的单段边缘当作这些桥。

令 \(G_j\) 表截至当前所有已读切口都守色，则
\[
 V_j={\bf1}_{G_j}\sum_{I\in\mathcal P_j}\lambda_I,\qquad
 E^\parallel[V_{j+1}\mid\mathcal F_j]\le V_j,\qquad V_0=\lambda .
 \tag{EC9}
\]
给现有端点后各新段可用 EC8 的继承色，估计每一父段时放掉别段新守色条件。失守后取零。首次 \(V_j>t\) 的停止估计和 EC7 即得 EC5。固定一层选 \(n\) 段，右侧失守费最多 \(n\)，因而任意截断乘子 \(a_0>0\) 有
\[
 E^\parallel\sum_{\rm 选段}\min(1,a_0\lambda_I)
       \le (a_0+2n)\lambda . \tag{EC10}
\]
实得 \(\lambda_I\) 可以超过一。不能把 EC8 的守色条件径删。

**共用原根。** 在 FCV9 每向只取固定一对内外切口。固定 \(\epsilon>0\)，\(W\to\infty\) 时，某 \(C_\epsilon,\eta_\epsilon>0\) 使
\[
 \Sigma\left\{U:\ \text{两向各有 }\
 P_E\left(\left.\max_j\sum_{I\in\mathcal P_j}\lambda_I
                \le C_\epsilon/W\,\right|\,U\right)\ge\eta_\epsilon\right\}
           \ge\delta-\epsilon-o(1). \tag{EC11}
\]
内层只抽共带副本及所需私币，\(\lambda_I\) 为同步双臂。取足够小的 FCV9 参数 \(\eta\) 使 \(6\eta<\epsilon/2\)。原根成功时每向有条件概率至少 \(\eta\) 使 \(\lambda\le c_\eta/W\)。限制于这个**整段端点**事件，按原根和副本一起积分，用 EC5 得坏对质量至多 \(2c_\eta/W+c_\eta/C_\epsilon\)。按原根 Markov，去掉两向副本坏率超过 \(\eta/2\) 的根，放大 \(C_\epsilon\) 即可取 \(\eta_\epsilon=\eta/2\)。每向整条加细链只用一根副本，两向给根后可独立抽。不能先给原根全部内边再套 EC5。

## 三　删掉真实端点中固定小比例，保留两向原来的短段数

在两臂上各分 \(3n\) 等段，每三段留中间一段。每只短段沿法向长度 \(h/(3n)\)，横宽为 \(d_t=|J_2|\) 或 \(d_x=|I_2|\)，另两周绕满。给号 \(i\) 后在一处标准位置取**一根**真场，读两面短侧墙 \(C\) 和法向两端未公开的切口对 \(w\)，联合律记 \(\pi=\pi^\nu_{i,n}\)。单面标准短侧墙的律为 \(\tau=\tau^\nu_{i,n}\)。每臂均按法向正向平移反读，不反射号。侧墙含角上共边，故柱内两端核 \(M_C\) 由 \(C\) 确定，端点乘子任取。对 \(Z=(C,w),Z'=(C,w')\) 定义
\[
 c_1(Z,Z')=\min(1,\sqrt z\,\lambda_{M_C}(w,w')),\quad
 r=\delta^2/64,\quad \xi=r/128,\quad K=64\delta^{-3/2},\qquad z\ge1 .
 \tag{EC12}
\]
暂以 \(r\) 表质量门槛。选任意可测集合 \(G_C\) 及函数 \(0\le b(C)\le1\)，满足
\[
 \pi(G_C\mid C)\ge1-\xi,\qquad
 b(C)\le c_1((C,w),(C,w'))\quad(w,w'\in G_C).
 \tag{EC13}
\]
第一项对 \(\pi^C\) 几乎处处。端点两份在第二项中逐对比较，不能只在两份独立端点的积律下去掉一小批坏**配对**。有限格给号后这些本地记录有正密度，\(\pi^C\) 与 \(\tau^{\otimes2}\) 等价。令 \(B^\nu_{i,n}(z)\) 是所有这种选择下的 \(\int b\,d\tau^{\otimes2}\) 的上确界。此积分中两张侧墙可从两份**只共号**的场各抽一张，EC13 的端点分布仍用一根的真条件律。两向均有
\[
 \boxed{\displaystyle
 \sum_{\{i\in S_\delta:\ \exists\,\nu,\ 1\le n\le N,\
           nB^\nu_{i,n}(z)>2048\delta^{-2}\}}a_i
       \le C_\delta\{z+\exp(C_\delta N^3)\},
 \qquad N\le c(\log X)^{1/3}.} \tag{EC14}
\]
常数可依固定几何。不删端点时可取 FCV2 的函数。这里同一组好端点 \((x,y)\) 可含任意相关性，交叉的 \((x,y')\) 无须也在组内。

### 先在共带两根上找到一条便宜的臂

令 \(Z_1=\max(z,N,2^{14}\delta^{-3})\)，在 EC3 除去所列费用。固定余号和一向，以 \(P_i^E(dE)P_E(dU)P_E(dU')\) 为双根试验。置 \(L_0=\delta Z_1/16,\ H=\{d\ge L_0\}\)。记 \(H'\) 为副本的同一事件，\(p_2=P(HH')\)，本小节概率均按双根试验。由条件独立及交叉两项各自给 \(E\) 和第一根后的均值一，
\[
 \begin{split}
 p_2&=E[P_E(H)^2]\ge\delta^2/16,\\
 E[{\bf1}_{HH'}\lambda]
 &\le L_0^{-1} E\sqrt{d(o,u')d(o',u)}\le L_0^{-1},\\
 E[{\bf1}_{HH'}\min(\lambda_-,\lambda_+)]
 &\le\sqrt{p_2/L_0}=b_0 .
 \end{split} \tag{EC15}
\]
最后用 \(\min(\lambda_-,\lambda_+)^2\le\lambda\)。只在**整段端点**上选较小的一臂。若所选 \(\lambda_{\rm 臂}\ge1\)，直接记失守，EC7 的上端仍够。其余用 EC7–9。失守损失至多 \(2b_0\)，守色而截断和超过 \(K\) 的损失至多 \(\sqrt z\, b_0/K\)。因
\[
 b_0/p_2\le16\delta^{-3/2}/\sqrt{Z_1}\le1/8,\qquad
 \sqrt z\, b_0/K\le p_2/4 ,
\]
至多共失 \(p_2/2\)。故至少有一条固定臂，记其所留实得短段为 \(Z_l\)，满足
\[
   P\left\{\sum_{l=1}^n c_1(Z_l,Z'_l)\le K\right\}\ge p_2/4\ge r .
   \tag{EC16}
\]
可随 \(i,\nu,n\) 选臂。\(Z_l,Z'_l\) 的短侧墙完全相同，因为它们已经在外带内。这一步尚未把该外带缩短。EC16 取和本身的小值事件，交换两根后不变。

### 只对侧墙用独立比较

去掉额外 \(O_\delta(\exp(C_\delta N^3))\) 越线权，所有测试位置同时可用
\[
 \begin{split}
 {\rm TV}\big(P_i^{(C_l)_{l=1}^n},(\tau^{\otimes2})^{\otimes n}\big)&\le\xi,\\
 n\,{\rm TV}(\pi^C,\tau^{\otimes2})&\le\xi,\qquad
 \sum_{l=1}^n{\rm TV}(P_i^{Z_l},\pi)\le\xi .
 \end{split} \tag{EC17}
\]
第一行沿 FCV28，未将法向端点加入此行。第二行前一项沿 \(t\) 用 [NC4](../physical-corridor189/README.md) 将两面 \(x\) 墙的整段包络分开，两道空隙固定。沿 \(x\) 用 [NT7](../physical-transfer188/README.md) 分开两张相隔固定正距的时间片。再用 [XD9](../physical-diagonal176/CUTS.md)、SS12 和 NT4 将每面边缘改回标准位置。NC4 固定指数，阈值 \(\xi/(3n)\) 的超线数仅为 \(n\) 的固定幂乘常数。最后一项对含端点的整记录平移，联合读号和平移号相差 \(O(1/X)\)，正常号上每次无权 TV 和 \(O(1)\)。对 \(O(n)\) 次反读、两臂两向及 \(n\le N\) 取并，均并入所列费用。各次只用偶移，不换成 \(F_x\)。

令 \(m=n\int b\,d\tau^{\otimes2}>0\)（为零时直接通过），\(S=\sum_l b(C_l)\)，\(B=\sum_l b(C_l){\bf1}_{w_l\notin G_{C_l}}\)，副本给 \(B'\)。积律下 \(S\) 的方差至多 \(m\)。两实根边缘各为 \(P_i\)，故
\[
 P\{S<m/2\}\le4/m+\xi,\qquad
 E B=E B'\le\xi(m+\xi)+\xi,\qquad
 S\le\sum_l c_1(Z_l,Z'_l)+B+B'.
 \tag{EC18}
\]
取 \(m>\max(4K,32/r)\)。在 EC16 事件上要么 \(S<m/2\)，要么 \(B+B'>m/4\)。后者概率至多 \(8[\xi(m+\xi)+\xi]/m\le24\xi\)。两项和严格小于 \(r\)，矛盾。于是
\[
             m\le\max(4K,32/r)\le2048\delta^{-2} .             \tag{EC19}
\]
对所有选择同用 EC17，故得 EC14。这里不需要实际 \(w_l\) 彼此独立，甚至不用给 \(C_1,\ldots,C_n\) 后的近积。这保持了沿 \(x\) 的原短段数。

若 \(W\to\infty\)，取 \(z=W/\log W,\ N=\lfloor c'(\log W)^{1/3}\rfloor\)，取小 \(c'\)。除 \(O_\delta(W/\log W)\) 权外，各余号的两向、所有这些 \(n\) 和所有满足 EC13 的删法同时有
\[
 (\tau^{\otimes2})\{b(C)\ge v\}\le2048\delta^{-2}/(nv),\qquad 0<v\le1 .
 \tag{EC20}
\]
例如，给定墙后若在一组实得质量至少 \(1-\xi\) 的端点对内，任意两对的 \(J\) 都至多 \(z/v^2\)，可在该墙取 \(b=v\)，余处取零。固定 \(z,n\) 上若除了常数越线权外都能在一向严格超过 EC14 门槛，就有 \(W=O_\delta(1)\)。\(n\) 固定时仍须先留够真格步。

## 四　只测一根的局部记录律，允许端点配对重新选择

这里不用 EC13 的逐对最坏值。给定一臂记录律 \(\pi_1=\pi\)，令 \(\mathcal A_1\) 为所有两份记录的对称配对，要求两份侧墙 \(C\) 相同，暂不规定边缘。同步两臂令 \(\pi_2=\pi\otimes\pi\) 表两条按正向反读的独立短柱，记录写作 \(Z=(Z^-,Z^+)\)。\(\mathcal A_2\) 只允许形如 \(\Gamma=\int Q_\theta^{\otimes2}\,d\gamma(\theta)\) 的配对，各 \(Q_\theta\) 本身把两臂的侧墙固定，隐藏条件 \(\theta\) 可以比这两组侧墙精细。\(Q_\theta\) 内部两臂可相关。定义
\[
 \begin{split}
 c_2(Z,Z')&=\min(1,z\,\lambda_{M_{C^-}}(w^-,w'^-)
                            \lambda_{M_{C^+}}(w^+,w'^+)),\\
 \mathcal E_j(\pi_j;z)&=\inf_{\Gamma\in\mathcal A_j}
 \left[D_{\rm KL}(\Gamma_1\Vert\pi_j)+\int c_j\,d\Gamma\right],\quad j=1,2 .
 \end{split} \tag{EC21}
\]
\(\Gamma_1\) 表第一份记录的边缘。KL 用自然对数。配对本身允许奇异，不对交叉的端点求真密度的逆。对两种检验同时，
\[
 \boxed{\begin{split}
 n\mathcal E_1&\le K+\log(2/r),\\
 n\mathcal E_2&\le1536\delta^{-3}+\log(32/\delta^2).
 \end{split}} \tag{EC22}
\]
其逐号范围如下。取 \(N_t\le c(\log X)^{1/3},\ N_x\le c\log\log X\)，同时覆盖各向 \(n\le N_\nu\)，例外总权至多
\(C_\delta[z+\exp(C_\delta N_t^3)+\exp(\exp(C_\delta N_x))]\)。第二种检验的一次记录积分是两条独立短柱，不要求原场两臂在给外带后独立。沿 \(W\to\infty\) 可分别把 \(X\) 换成 \(W\) 选足够小的系数，仍取前节的 \(z\)，费用为 \(O_\delta(W/\log W)\)。

**证明。** 用这一节的范围和 \(Z_1=\max(z,N_t,N_x,2^{14}\delta^{-3})\)。这次须分开整条短柱的记录 \(Z_l\)，对一臂或同步双臂有
\[
             {\rm TV}(\pi_{\rm 真}^{(n)},\pi_j^{\otimes n})\le \xi .
 \tag{EC23}
\]
左边第一律为 \(P_i\) 的实得记录列。沿 \(t\)，\(2n\) 条短柱所在时间带互隔至少 \(c_h/n\)，NT7 先分开各分点再补各带真桥，改回真边缘多付 \(2n\) 倍联合误差，平方和 \(\le e^{C n^3}\)。沿 \(x\)，全部短柱在一条固定时间带内，按 [NC36–41](../physical-corridor189/README.md) 在任意 \(s_0\) 个号上的平均至多 \(e^{C n^3}s_0^{-\alpha_n}\)，\(\alpha_n\ge e^{-C'n}\)。因此坏号数至多 \(\exp(\exp(C_\delta n))\)。各次再作 EC17 的平移反读并取并。将整段端点说成时间零厚度会错用 NC41 的指数。

在**每根各自**的记录列上，以
\(v=\min(1,d\pi_j^{\otimes n}/d\pi_{\rm 真}^{(n)})\)
保留。只需相对真律的绝对连续部分。对 \(j=1\) 先限制在 EC16 的对称事件，对 \(j=2\) 先限制在 \(HH'\)。再对两根乘 \(vv'\)，所得质量为 \(w_0\)。由两根的真边缘与 \(1-vv'\le(1-v)+(1-v')\)，
\[
 \begin{split}
 w_0&\ge r-2\xi\ge r/2\quad(j=1),\qquad
 w_0\ge\delta^2/16-2\xi\ge\delta^2/32\quad(j=2),\\
 Q^{(n)}&\le w_0^{-1}\pi_j^{\otimes n}.
 \end{split} \tag{EC24}
\]
\(Q^{(n)}\) 表保留后归一的第一根记录列边缘。双臂时两次筛选都按根分解。给 \(E\) 后每根乘 \({\bf1}_H v\)，再按各自相同的归一常数归一，外带底乘这个常数的平方再归一，零质量外带不取。于是配对仍是条件独立同律的混合。单臂的 EC16 一般会破坏这个性质。

在保留律下均匀选同一个 \(l\) 投两根，所得 \(\Gamma\in\mathcal A_j\)。按乘积底的相对熵及凸性，
\[
 nD_{\rm KL}(\Gamma_1\Vert\pi_j)
 \le\sum_l D_{\rm KL}(Q^{(n)}_l\Vert\pi_j)
 \le D_{\rm KL}(Q^{(n)}\Vert\pi_j^{\otimes n})
 \le\log(1/w_0).
 \tag{EC25}
\]
中间差为记录列对自身各边缘积的相对熵，非负。单臂的 \(n\int c_1\,d\Gamma\le K\)。双臂用 EC10 和 EC15。先在非负费用上放掉 \(vv'\)，再给两根端点，
\[
 n w_0\int c_2\,d\Gamma\le
 E[{\bf1}_{HH'}\textstyle\sum_l c_2(Z_l,Z_l')]
       \le(z+2n)/L_0\le48/\delta .
 \tag{EC26}
\]
遂得 EC22。没有从小 TV 直接推出小 KL。

**可直接验的下界。** 取任意有界实读数 \(f\)。单臂要求对所有同墙记录有 \((f(Z)+f(Z'))/2\le c_1\)。双臂只需对每一固定墙值上的任意概率 \(Q\) 有 \(\int f\,dQ\le\int c_2\,dQ^{\otimes2}\)。则
\[
  \mathcal E_j\ge-\log\int e^{-f}\,d\pi_j
                    \ge 1-\int e^{-f}\,d\pi_j .
 \tag{EC27}
\]
第一步将 KL 的底换成归一的 \(e^{-f}\pi_j\)，利用 \(\int f\,d\Gamma_1\le\int c_j\,d\Gamma\)。有限分箱中双臂条件是对所有非负向量 \(v\) 检验
\(\sum_{ab} v_a v_b[c_{ab}-(f_a+f_b)/2]\ge0\)，其中 \(c_{ab}\) 可用相应箱对内可靠的下端。这给无需寻找最优配对的单段反向条件。

单臂还可按每个 \(C\) 删到仅保留真条件质量 \(p(C)\ge1/2+\varepsilon\) 的好集，仍要求 EC13 的第二项。在好集取 \(f=t b(C)\)，余处取 \(-t b(C)\)，\(0<t\le1\)。取 \(t\) 足够小，令 \(a_\varepsilon=(1-e^{-t})(1/2+\varepsilon)-(e^t-1)(1/2-\varepsilon)>0\)。因 \(0\le b\le1\)，指数函数的弦给出
\[
    a_\varepsilon n\int b\,d\pi^C\le n\mathcal E_1
                            \le K+\log(2/r).
 \tag{EC28}
\]
这里走 EC23 的范围，沿 \(x\) 没有沿用 EC14 的段数。EC17 可将上式的墙底换成 \(\tau^{\otimes 2}\)，右端增加 \(a_\varepsilon\xi\)。固定 \(z,n\) 只要有一种 EC27 下界逐号严格越过 EC22 对应门槛，例外仅常数权，就可排掉本室 \(W\) 无界。

## 五　公开短墙后只付实根的换边费用

另取 [CP21–26](../physical-contact192/README.md) 的原网。横墙每个交点附近的短段 \(C\) 含全部共边，\(S=(T,C)\)。横竖两组去公开边后记 \(A,B\)，相隔至少 \(c/p\)，\(m,p\) 为两向墙对数，\(D=mp\ge2\)。记 \(Z_0=S,\ Z_1=(S,Y)\)，本节重用 \(Z_j\) 表公共资料。给 \(Z_j\) 后的 \((A,B)\) 真密度记 \(p_j\)，对两真条件边缘积的密度记 \(d_j\)。令 \(\ell=\log W,\ s=\sqrt\ell\)，
\[
 L_0=(D-1)(\ell-5s),\quad L_1=D(\ell-5s),\quad
 G_j=\{\log d_j\ge L_j\},\qquad \Sigma(G_0G_1)\ge\delta-o(1).
 \tag{EC29}
\]
这是 CP26 的略松写法，沿 \(W\to\infty\)。未给 \(Y\) 时损失一个组合。限用此处的公开规则，若把其余延长段也给出，须另付 CP29 的同向项。下文证明只需最后的概率前提和给公共资料后的真律。

固定 \(j\)。给原根 \(U\)，按原普通圆给同一 \(Z_j\) 独立另取 \(U'\)。记 \(a,b,a',b'\) 为两根活动墙读数。定义
\[
 H=\frac{p_j(a,b)p_j(a',b')}{p_j(a,b')p_j(a',b)}
   =\frac{d_j(a,b)d_j(a',b')}{d_j(a,b')d_j(a',b)}.
 \tag{EC30}
\]
给原根时两交叉 \(d_j\) 分别对副本均值一。因此在 \(G_j\) 内，
\[
 E[{\bf1}_{G_j'}H^{-1/2}\mid U]\le e^{-L_j},\qquad
 P\{G_j',\ \log H<2L_j-2s\mid U\}\le e^{-s}.
 \tag{EC31}
\]
给 \(Z_j\) 已含 \(T\)，故副本共用原号，不另改号权。两种 \(j\) 所用副本分开抽，不能将 \(j=1\) 的副本放回 \(j=0\) 公式。

### 不计算交叉端点配分

给定公共资料和两根的四组活动墙值。余下两份原边合记 \(x\)。用原作用的两份未归一权 \(w_\parallel(x),w_\times(x)\)，前者取原配，后者只把两份 \(B\) 对调。两者使用相同余边 Haar 积底，积分记作 \(Z_\parallel,Z_\times\)，有 \(Z_\parallel/Z_\times=H\)。从实得 \(x\) 提议换配余边 \(y\)，前向密度 \(k(y\mid x)\)，反向密度 \(l(x\mid y)\)，均各自归一。令
\[
 \begin{split}
 R&=\log\frac{w_\parallel(x)k(y\mid x)}
                     {w_\times(y)l(x\mid y)},\\
 E_{\parallel,k}e^{-R}
 &=\frac1{Z_\parallel}
   \int_{\{k(y\mid x)>0\}} w_\times(y)l(x\mid y)\,dx\,dy
     \le H^{-1}.
 \end{split} \tag{EC32}
\]
反向为零时记 \(R=+\infty\)。严格正双向提议取等号。也可用双射 \(y=\Phi(x)\) 与逆映射，费用为 \(\log[w_\parallel(x)/(w_\times(\Phi(x))\,|\det D\Phi(x)|)]\)，雅可比相对原底，换元即得等号。保 Haar 时雅可比为一。**此处按两根实得余边一起积分。** 只给副本另抽而原根余边已全固定时，不能用此等式。

允许预排有限或可数个方案 \(k\)，权 \(\omega_k>0,\ \sum\omega_k=1\)。给公共资料及四组活动墙后可选菜单和权，不能任看原余边后免费改权。各方案的提议私币可相关。记
\[
 \begin{split}
 \mathcal R_j&=-\log\sum_k\omega_k e^{-R_k},\qquad
 E_{\parallel}e^{-\mathcal R_j}\le 1/H,\\
 \mathcal R_j\ge u&\Longrightarrow\
    R_k+\log(1/\omega_k)\ge u\quad\text{对全部 } k,\qquad
 \sum_{k\in I}\frac{\omega_k R_k}{q}\ge u+\log q,\quad
 q=\sum_{k\in I}\omega_k>0 .
 \end{split} \tag{EC33}
\]
第二行由非负性与 Jensen，对任意事后子集成立。无穷和只在定义良好时取，有限格上单个交换区域的清单已经有限。若仅需验收，读每次方案的 \(R_k\) 即可，无需 \(p_j,d_j,H\) 或 \(i\)。

取 \(0<\eta<\delta/4\)。同一根有
\[
 \boxed{\
 \Sigma\{U:\ P(\mathcal R_j\ge2L_j-3s\mid U)
          \ge\eta-e^{-s}-e^{-s/2}\ \text{对 } j=0,1\}
           \ge\delta-2\eta-o(1) .
 \ } \tag{EC34}
\]
确实，令 \(g_j=P(G_j\mid Z_j)\)。从 \(G_j\) 去掉 \(g_j<\eta\) 的根至多损失 \(\eta\)。由 EC31 余根有至少 \(\eta-e^{-s}\) 的条件概率给出 \(\log H\ge2L_j-2s\)。在此**端点**事件上用 EC33 第一行再积分，\(\mathcal R_j<2L_j-3s\) 的双根总质量至多 \(e^{-s}\)。故除去至多 \(e^{-s/2}\) 的原根，给原根后的该坏率至多 \(e^{-s/2}\)。两次合并即得。给定好根后分别独立取副本和各自菜单私币，即可同时成功。这个投影避免将任一极罕见的固定公共条件单独计费。

**一种可局部复算的菜单。** 取包含 \(B\) 且避开 \(A\) 的边集，两根对调该区内全部非公共原边，余处原样。固定 \(B\) 的对调已在 \(w_\times\) 中，其余对调仅是余边坐标置换。每张只读一种归属的面，换前两根的半迹和与换后相同，公共边在两根取值相同。只需在同时读换边、未换边两种私有边的面上加
\(\beta(\Re U_p+\Re U'_p-\Re\widetilde U_p-\Re\widetilde U'_p)\)。
例如以到 \(B\) 的距离切在两向间隔的中三分之一，可使这些面与 \(A,B\) 都相隔正格距。另给 \(Y\) 时也冻结其全部边。可以按距离取多道互不共面的分界，事后选任意正比例看平均费用，用 EC33。裸面数上界仍可能远大于目标。

**无号的反向门槛。** 固定 \(m=2,p=1\) 及几何、菜单。取 \(t>0\) 固定，记 \(D_t\) 为两种条件实验 \(j=0,1\) 各有至少 \(\eta/2\) 的副本及私币概率使 \(\mathcal R_j\ge t\) 的原根事件。按 [FC18–19](../physical-cap190/README.md) 在四片 \(0,1/8,3/8,1/2\) 上取普通分母的两份扭转推前，后对反读平移 \(h_0=1/8\)，闭合缝在 \(7/8\)。令 \(\mathcal X\) 为普通调平迹。先取四片差的正部，再投到 \(T\) 补真场，
\[
 \mathcal B=\frac{\mathcal X}{h_0}[(\omega_{r+h_0}-\omega_r)_+]_T P_T,\quad
 \left\|\mathcal B-\sum_i a_iP_i\right\|_{\rm var}=O(1),\qquad
 \mathcal B(D_t)\ge(\delta-2\eta-o(1))W-O(1).
 \tag{EC35}
\]
最后一式仅在 \(W\to\infty\) 子列用 EC34 及正性。故对某一固定 \(t\) 有 \(\mathcal B(D_t)=O(1)\) 就够。也可以只控制越线真根下 \(\mathcal R_0\) 或 \(\mathcal R_1\) 的正尾紧性，取大固定 \(t\) 即与 EC34 冲突。此处 \(D_t\) 的两项按不同公共资料取条件概率，普通原场概率小本身不能替代 EC35。

## 六　一个短柱内，给两侧墙后两端必须能预测中片

这里把共外带副本从最终检验中完全消去。只取 EC12 标准位置的一只真短柱、两条实得短侧墙 \(C\) 和两张原端面 \(w=(x,y)\)，另在两端之间预定一张内切口 \(V\)，例如正中一张。角上共边留给侧墙。正中取法可令间隔为充分大的偶格步。把局部核按此片分开，
\[
 M_C(x,y)=\int A_C(x,v)B_C(v,y)\,dv,\qquad
 k_C(v\mid w)=\frac{A_C(x,v)B_C(v,y)}{M_C(x,y)} .
 \tag{EC36}
\]
底为中片未给边的概率 Haar。由于 \(C,w\) 已封住整柱，给它们后，\(V\) 的密度在 \(P_i,\Sigma,P\) 下都是 \(k_C\)。读号的两片在柱外，任何额外外带都不进入 EC36。短柱中片与两端相距正长，固定 \(n\) 时可取固定正距。

**一次预测检验。** 用 EC22 的两向范围及同一批余号。对每个号，令 \(q_C\) 为任意只读 \(C\) 的归一中片预测，可按号预选。则对每个 \(s>0\)，
\[
 \boxed{\quad
 P_i\!\left\{\log\frac{k_C(V\mid w)}{q_C(V)}
                <\tfrac12\log z-4s\right\}
   \le \frac{128}{\delta n}+(1+12\delta^{-3/4})e^{-s}.
 \quad} \tag{EC37}
\]
每种预测分别成立，数值上端一致。即使 \(q_C\) 取本号真实条件边缘，也不得再读两端。若 \(q_C(V)=0\) 把对数置 \(+\infty\)。

### 先证两个不同位置可相乘

固定 EC15 的外带双根，仍用 \(L_0=\delta Z_1/16\)，\(Z_1\) 按 EC23 的整柱范围选。两臂各自保留 \(n\) 段。在负臂取第 \(l\) 段，正臂取第 \(j\) 段，**不要求 \(l=j\)**。用 \(\lambda_l^-,\lambda_j^+\) 表这两处实得交叉比的逆平方根。给两根全部原内外大切口端点后，对每条臂在所取段换尾，不加任何颜色限制。EC8 的双射此时满射到所有换配路径，各臂内填桥独立，故
\[
 E^\parallel[(\lambda_l^-\lambda_j^+)^2]=\lambda^2,\qquad
 E[{\bf1}_{HH'}\lambda_l^-\lambda_j^+]\le 1/L_0 .
 \tag{EC38}
\]
第二式先作条件 Cauchy 再用 EC15。只给外带仍不能把两臂独立相乘。这里 \(H\) 只读大端点，未先对短段作筛选。

在单柱记录上给每个 \(C\) 一族实 Hilbert 空间中的向量 \(\Phi_C(w)\) 和一个只依赖 \(C\) 的向量 \(f_C\)。用可测、可积、可分的选择。设
\[
 \|\Phi_C(w)\|\le1,\quad 0\le\langle\Phi_C(w),\Phi_C(w')\rangle
          \le\lambda_{M_C}(w,w'),\qquad
 \|f_C\|\le\sqrt R,\quad g(C,w)=\langle\Phi_C(w),f_C\rangle\in[0,1].
 \tag{EC39}
\]
同一读法平移到两臂各段。给 \(E\) 后两个 \(f\) 固定。先对向量 \({\bf1}_H\Phi_l^-\otimes\Phi_j^+\) 取给 \(E\) 的条件均值，记为 \(m_E\)。两根共 \(E\) 后独立同律，故
\[
 \begin{split}
 E\|m_E\|^2&=E[{\bf1}_{HH'}\langle\Phi_l^-,(\Phi_l^-)'\rangle
                              \langle\Phi_j^+,(\Phi_j^+)'\rangle]\le1/L_0,\\
 E_{P_i}[{\bf1}_H g_l^-g_j^+]&\le R/\sqrt{L_0},\qquad
 E_{P_i}\left[{\bf1}_H\left(\sum_l g_l^-\right)
                                \left(\sum_j g_j^+\right)\right]
                       \le n^2 R/\sqrt{L_0}.
 \end{split} \tag{EC40}
\]
这一次乘的是**同一根的两个和**。没有用不同短段之间的独立性来算该期望。

令 \(\pi=\pi^\nu_{i,n}\)。对 \(a=\int g\,d\pi,\ t=1\)，或 \(a=\pi\{g\ge t\},\ 0<t\le1\)，都有
\[
 \boxed{\qquad a\le
  \max\left(\frac{128}{\delta n},\
      \frac{12\sqrt R}{t\,\delta^{3/4} z^{1/4}}\right).
 \qquad} \tag{EC41}
\]
确实在 \(na\ge128/\delta\) 时，对各臂在 EC23 比较积律下分别将 \(g\) 求和，或将 \({\bf1}_{g\ge t}\) 求和。其均值 \(na\)，方差至多 \(na\)。换回真律，每一臂的 \(\sum g<nat/2\) 概率至多 \(4/(na)+\xi\)。与 \(H\) 交后仍有至少 \(\delta/8\) 的质量使两和都过线。由 EC40 得 \(\delta a^2 t^2/32\le R/\sqrt{L_0}\)，即证。测试 \(g\) 不必预先在不同号间共用，EC23 控制整记录。若 \(t>1\) 相应事件为空。

### 三种真实读法

**中片模板。** 令 \(\psi_C(w)=\sqrt{k_C(\cdot\mid w)}\)，用中片的实 \(L^2\) 空间。将四个半核重新配对，用 Cauchy，
\[
 \langle\psi_C(w),\psi_C(w')\rangle
  =\frac{\int\sqrt{A_C(x,v)B_C(v,y') A_C(x',v)B_C(v,y)}\,dv}
           {\sqrt{M_C(x,y)M_C(x',y')}}\le\lambda_{M_C}(w,w').
 \tag{EC42}
\]
在 EC39 取 \(\Phi=\psi,\ f_C=\sqrt{q_C}, R=1\)。则 \(g\) 是两份中片律的 Hellinger 亲和力，等于给 \(C,w\) 后 \(\sqrt{q_C(V)/k_C(V\mid w)}\) 的真均值。取 \(t=e^s z^{-1/4}\)，EC41 给 \(\pi\{g\ge t\}\) 的上端。其余记录按该平方根作条件 Markov，另失至多 \(e^{-s}\)。得到 EC37。另可取 \(f_C\) 为 \(\int\psi_C(w)d\pi(w\mid C)\) 归一后的单位向量。EC41 的均值版就给
\[
 \int\!\sqrt{\iint\!\langle\psi_C(w),\psi_C(w')\rangle\,
               d\pi(w\mid C)d\pi(w'\mid C)}\,d\pi^C
    \le\max\left(\frac{128}{\delta n},\frac{12}{\delta^{3/4}z^{1/4}}\right).
 \tag{EC43}
\]
这里的两份端点只共号和**本段短侧墙**，给这两项独立取。允许这样改抽是 EC42 的内积结构和 EC40 的结果，不能直接对原交叉比也这样换律。

**投影或非负下核。** 取任意依 \(C\) 选择的秩至多 \(R\) 的实正交投影 \(P_C\)，基为 \(e_l\)。在 EC39 取 \(\Phi=\psi\otimes\psi,\ f_C=\sum_l e_l\otimes e_l\)。内积是 EC42 左端的平方，仍在 \([0,\lambda]\) 内，且 \(g=\|P_C\psi_C(w)\|^2\)。另一种用法是对原核取逐点非负下界
\[
 0\le N_C(x,y)=\sum_{l=1}^R b_{lC}(x)c_{lC}(y)\le M_C(x,y),
 \qquad b_{lC},c_{lC}\ge0 .
 \tag{EC44}
\]
令 \(\Phi_l=\sqrt{b_{lC}(x)c_{lC}(y)/M_C(x,y)}\)，其范数至多一。对交叉两端分别应用 EC44 和 Cauchy 得 EC39 的内积界。改用 \(\Phi\otimes\Phi\) 和 \(\sum_l e_l\otimes e_l\)，则 \(g=N_C/M_C\)。所以 EC41 同时限制任意有符号子空间捕捉的中片平方根能量、任意这种非负下核覆盖的实根比例。下核在交叉点也须受控，不能只在直配点成立。若 \(n\) 足够大且两者之一在真律下有固定正均值，就须有 \(R=\Omega_\delta(\sqrt z)\)，常数还依该均值。

**固定短柱和无号检验。** 取任意小的固定 \(\epsilon>0\)。先定足够大的固定 \(n,s\) 使 EC37 的右侧小于 \(\epsilon/2\)，再取 \(z=c_\epsilon W\)，\(c_\epsilon>0\) 足够小使 EC22 的例外权小于 \(\epsilon W/2\)（沿 \(W\to\infty\)）。则某 \(b_\epsilon>0\) 给
\[
 \Sigma\{ k_C(V\mid w)\ge b_\epsilon\sqrt W\,q_C(V)\}\ge1-\epsilon .
 \tag{EC45}
\]
这是**固定物理布局**，常数随精度变。两向可取并。若 \(q_C\) 为 \(\Sigma(V\mid C)\)，左边是只给本段短侧墙时 \(w,V\) 的条件信息密度检验。按 [SH20–22](../physical-shield191/README.md)，给 \(C\) 的真联合表若有平均一范误差 \(\bar e<1-\epsilon\) 的有符号近似，平均秩至少为 \((1-\epsilon-\bar e)b_\epsilon\sqrt W\)。对余号逐个取 \(q_C=P_i(V\mid C)\) 也有对应的逐号结论。若只想读普通圆，取 \(q_C=P(V\mid C)\)。记 \(D(x)=\{k_C(V\mid w)\ge xq_C(V)\}\)，固定一种小误率的布局。则对 \(x\ge1\)，
\[
 W\le C_\epsilon\{1+x^2+\min(\mathcal B(D(x)),\sqrt{X P(D(x))})\}.
\]
在 \(x\le b_\epsilon\sqrt W\) 时用 EC45，将事件从越线正权放大到所有移动正权后用 EC35，或按 NT4 的先验下限和 \(\sum a_i^2\le C\) 用 Cauchy。在其余范围用 \(x^2\)，有界的 \(W\) 并入常数，常数也依 \(\delta\) 和布局。在任何固定 \(t>0\) 上证明 \(\mathcal B\{k_C(V\mid w)>t q_C(V)\}=O(1)\) 即足够，因为 EC35 的正源近似和 EC45 给相反下端。此时不能用普通底的近似误差冒充 \(\Sigma\) 的平均误差。

**若再控制保留三面墙的预测。** 这一步单列额外费用。固定一向，取 FCV30 的保留外端 \(s_*\)。令 \(\rho_{E,s_*}=P(Y\mid E,s_*)\)，\(\sigma_i=P_i^Y\)。给 \(b\ge1\)，在 EC22 的费用中把 \(O_\delta(Z_1)\) 改为 \(O_\delta(bZ_1)\)，并另加满足
\(P_i\{\rho_{E,s_*}(Y)>2b\sigma_i(Y)\}>\delta/4\)
的越线号总权。则 EC37 可加强为
\[
 P_i\!\left\{\log\frac{k_C(V\mid w)}{q_C(V)}<\log z-4s\right\}
     \le\frac{128}{\delta n}+(1+64\delta^{-3/2})e^{-s}.
\]
确实，由 FCV14 在 \(bZ_1\) 处的阈值和所付第三面墙费用，给最外框的室核大于 \(Z_1\rho_{E,s_*}(Y)/2\) 的概率至少为 \(\delta/2\)。按 FCV30 用 \(d^-=p_E(u_-\mid r,s_*)/p_E(u_-\mid s_*)\)，可得 \(H^-=\{d^-\ge L_0\}\) 的概率至少为 \(\delta/4\)。改在给 \(E,s_*\) 的条件律下抽独立两根，交叉比只剩负臂。负臂中间各段在给其两端后仍按真桥填。EC38、40 用一个向量得到 \(E_{P_i}{\bf1}_{H^-}g_l^-\le\sqrt{R/L_0}\)。在 \(na\ge128/\delta\) 时同样的计数给 \(\delta at/16\le\sqrt{R/L_0}\)。取 \(R=1,\ t=e^s/\sqrt z\) 得上式。此处新增的真实费用没有由原两侧墙比较给出。尤其不能在 FCV30 重抽时保留正臂旧内端。

### 最终交换只共本段短墙

固定 EC37 的余号 \(i\)。先按 \(\pi^C\) 取墙，再按 \(P_i(\cdot\mid C)\) 独立取两根。它们共号、共这两面短墙，**不再共完整外带**，也不共用 \(T\) 的具体值。交换中片而保留两份端面。写 \(e_s=128/(\delta n)+(1+12\delta^{-3/4})e^{-s}\)，有
\[
 \begin{split}
 J_{\rm 中}
   &=\frac{k_C(V\mid w)k_C(V'\mid w')}
           {k_C(V'\mid w)k_C(V\mid w')}
     =J_{A_C}((x,V),(x',V'))J_{B_C}((V,y),(V',y')),\\
 P\{\log J_{\rm 中}<\log z-10s\}&\le 2e_s+e^{-s}.
 \end{split}\tag{EC46}
\]
分母 \(M_C\) 精确相消。取 \(q_C=P_i(V\mid C)\)。两根原配的 \(k_C/q_C\) 各由 EC37 支付。两份交叉的 \(k_C/q_C\) 给第一根后对第二根的均值各为一，故其乘积平方根超过 \(e^s\) 的概率至多 \(e^{-s}\)。合并得 EC46。这里交换的是中片，不能将这个结果改成对**整柱两端**直接换配的上尾，见 EC49 的隐类反例。

给定两份端面和中片，两根的左右半柱按原桥补抽。以端面朝中片为同步方向，用 EC5 继续切开两半柱，\(J_{l,-},J_{l,+}\) 为各自小段实得交叉比。则同一局部副本有
\[
 P\left\{\max_j\sum_{l\in\mathcal P_j}
        (J_{l,-}J_{l,+})^{-1/2}>e^{6s}/\sqrt z\right\}
 \le 2e_s+2e^{-s}+2e^{5s}/\sqrt z .
 \tag{EC47}
\]
先花掉 EC46 的失败率，其余端点上 \(\lambda\le e^{5s}/\sqrt z\)，直接用 EC5。对 EC45 的混合律也可以取两份只共本段 \(C\) 的条件副本，改用 \(\Sigma(V\mid C)\) 和 EC45 的阈值重做同一比较。此时两份号按给 \(C\) 的各自后验抽取，不规定相同。

## 七　反查

以下只是正表与真桥计算。

* **中片的平方根量级可达。** 两臂各为完全图热核 \(P_a=a I+(1-a)\Pi\) 的两步，首点独立均匀，\(q\) 个状态，\(a=1-1/q\)，无侧信息。全程不刷新的概率 \(a^4\to1\)。令 \(d_1=a+(1-a)/q,\ d_2=a^2+(1-a^2)/q\)。此事件上两臂合起来 EC3 的 \(d=(qd_2)^2\sim q^2\)，而单臂中片实得后验对均匀边缘的比是 \(qd_1^2/d_2\sim q\)，任意实得点至多为 \(q\)。故只从成对两臂的强依赖和正传递出发，不能普遍将 EC37 的 \(1/2\) 换成更大系数。该例没有 Wilson 几何与一次变号权，\(q^2\) 只标示大端点密度。

* **最坏端点可完全误导。** \(q=m^8,\ \alpha=m^{-4}\)，用完全图热核 \(M=\alpha I+(1-\alpha)\Pi\)，\(\Pi\) 为均匀投影，首点均匀。终点等于首点的概率 \(\alpha+(1-\alpha)/q<2m^{-4}\)。其余全部记录的直配元同为最小值，两条这样的记录有 \(J\le1\)。但
\[
 \kappa(M)=\frac{1-\alpha}{1+(q-1)\alpha}
          =\frac{m^4-1}{m^8+m^4-1},\qquad
 n=m,\ z=m^2:\quad n\sqrt z\,\kappa(M)<m^{-2}.
 \tag{EC48}
\]
故 FCV1 的实数可极小，而 EC13 在 \(m\) 充分大时允许 \(b=1\)。也可按 FCV32 在前面乘一个公开随机平移，平移回真实端点后结论不变。有限单步例子只区分两项检验。

* **只共号会丢掉强交叉比。** 有 \(q\) 类各 \(q\) 个状态。不同类或相等时 \(M=1\)，同类不同状态时 \(M=q^{-2}\)。外带报告均匀类 \(e\)。给 \(e\) 的真表为
\[
 p_e(x,y)\propto h_e(x)M(x,y)h_e(y),\quad
 h_e(x)=\begin{cases}1&x\text{ 属 }e,\\ q^{-5}&\text{其余}.\end{cases}
 \tag{EC49}
\]
配分介于 \(q\) 与 \(q+2\)。在本类的对角线上 \(d\ge q/4\)，因为相应未归一行和至多 \(1+1/q+q^{-3}\)。两份共 \(e\) 的根以 \(1-O(1/q)\) 的概率落在本类不同对角点上，\(J=q^4\)。若只给恒定的短侧墙，各自独立重抽 \(e\)，则 \(P(J>1)=O(1/q)\)。EC21 允许隐藏条件继续存在。

* **混合约束确有作用。** 取二态核 \(M=\left(\begin{smallmatrix}1&\epsilon\\\epsilon&1\end{smallmatrix}\right)\)，\(0<\epsilon<1\)，另一臂为常核，\(z=1\)。两记录代价除相反对角点为 \(\epsilon\) 外都为一。对任意条件独立同律成分，若两对角点的概率为 \(a,b\)，则
\[
 E c_2=1-2ab(1-\epsilon)\ge(1+\epsilon)/2 .
 \tag{EC50}
\]
这个常值就是 EC27 可用的 \(f\)。若只要求边缘为总对角质量 \(1-\varepsilon\)、两对角等重、其余等重的正表，强行配给相反记录，费用为 \((1-\varepsilon)\epsilon+\varepsilon\)，KL 为零。混合要求不能从对称性推出。

* **首次换色的线性阶和漏项。** 一样的二态核连乘 \(n\) 次，直配端点分别为 \(0\to0,1\to1\)。整段 \(\lambda=b/a\)，其中 \(a,b=((1+\epsilon)^n\pm(1-\epsilon)^n)/2\)，分别取加、减。逐次合并的递推为 \(r\mapsto(r+\epsilon)/(1+r\epsilon)\)，故 \(\lambda\le n\epsilon\)。在两条恒定路径上短段和恰为 \(n\epsilon\)，概率 \(a^{-2}\)，取 \(\epsilon=n^{-2}\) 趋一。另只在首尾两步用该核，中间 \(N\) 步先取恒等核。两条桥在中间同态的概率 \(2\epsilon^2/(1+\epsilon^2)^2\)，此时 \(N\) 项代价均为一。对每个固定 \(N\) 将中间步换成充分接近恒等的严格正核，只计这几条路径仍有同阶下端。故无守色限制的裸和期望没有统一的 \(O(\lambda)\) 上端。

## 八　物理边界和验收

沿 [FCV §七](../physical-cavity192/README.md)、[NP §九](../physical-perimeter190/README.md) 和原式 (29)、(54)–(60)。

* 紧 \(U(1)\) 在每个固定物理盒先沿 \(\beta=B_0\log(1/a_{\rm lat}),\ B_0>8\) 加细，保留磁分量。写 \(v_s=\coth(\pi s/32)\)，一色或三独立色 \(j=1,3\) 有 \(\limsup K(2)/\sqrt{K(1)K(3)}\le[4v_1v_3/(v_1+v_3)^2]^j<1\)，不合 EC1。
* 固定耦合三色 Maxwell 在 \((x,Y_1,Z_1)\)、热周 \(\rho x\) 逐形状连续化，保留整数电磁通量。去谐和首模 \(a_{\rm lat} E_\gamma=2\operatorname{arsinh}\sin(\pi a_{\rm lat}/x)\)。同比方盒 \(Y_1 E_\gamma\to2\pi\)，反动量双模 \(4\pi<32\)。固定 \(Y_1,Z_1\) 仅延长 \(x\)，热秩有界而纵模 \(Y_1 E_\gamma\to0\)。固定 \(Z_1\) 令 \(x=Y_1\to\infty\)，\(Y_1 E_\gamma\to2\pi\)，通量因子按 \([x/(\rho Z_1)]^3\) 增长，三时比趋 \(64/27\)。三色独立复制没有真实的伴随运输。
* 两味伴随 Dirac 形式两圈因子 \(2-40u\) 在 \(1/20\) 消失，不能判定 Banks–Zaks 相。固定形状有限归零共形正热迹的热秩有限，正根 \(u\ne v\) 和重数 \(p,q\) 给三迹差 \(pquv(u-v)^2>0\)。热 \(\mathcal N=4\) 的平坦方向、正迹和换轴反周期结构另核，周期超迹不能代替。积去物质后须复查局部作用与分隔。
* 固定 \(Z_c=1/T_c\) 的三维 Ising 解禁闭临界几何有 \(Z_c/u_k\to0\)，固定裸热层数则 \(N_\tau a_{\rm lat}\to0\)，均离开同比形状。
* \(\beta\asymp\log L\) 时 \(4\sin^2(\pi/L)\ll1/\beta\)，换到物理平方单位还要乘 \(a_{\rm lat}^{-2}\)。\(k=\pi/2\) 双模的 \(8\sin^2(k/2)=4\) 不控制最低模。保留原同参两根、整色保和、共同 Gram、\(d\chi\)、有序色括号和混合项。辅助扩散时间和热时间分别计。EC32 的自由缝仍可能支付 UV 裸面积，单纯有限格正性和可逆性不给历史一致上端。

项目根或本目录分别执行

~~~sh
python3 -IB math_tools/handoffs/2026-12-15/physical-chamber193/check.py --lean
python3 -IB check.py --lean
~~~

[check.py](check.py) 仅用标准库，穷举 148 种切分、424 份换尾等式、225 种继承色细分、4,964 对自适应路径、6,144 份双臂交叉比、16,896 对筛后隐藏条件样本、23,040 条双向提议边和 27,648 张四维面。另核 256 份中片亲和力及下核比较、576 项预测尾、16 个异步双臂矩和 5,248 对 Gram 内积、2,304 项只给短墙的中片交换。用有理数、平方比较和开根向上包络，KL 以对数级数的有理余项核验。物理超越函数只作浮点尺度对照。[Audit.lean](Audit.lean) 由 Lean 4.32.0 及只读 Mathlib 单线程验 81 条有限和与实数引理，警告作错，逐项检查公理。条件积分、停止时和上游谱极限由正文及引用条目承担。未开生产链。以上未证明 \(W\) 在真实历史上一致有界、全部移动权有界、普通 S1 无界支退出、单尺度 32 或指定相物理正隙。
