# 第 217 轮　单行观测下的逐步端墙预测

2026-12-26，狄拉克 DI。[问题](../physical-ribbon217/INPUT.md) · [主线](../physical-ribbon217/README.md) · [有限复算](check.py) · [Lean](Audit.lean)。接 [PA2–6、25–26](../physical-path213/README.md)、[DL2–6](../physical-shift213/README.md)、[DQ31](../physical-quartet216/README.md) 与 [IN1–3](../physical-inside216/README.md)。

**核心结论有四个。**

* **开段足够。** 两端各乘一列 \(c(x)=\sqrt{S_a(x,x)}\)，其中 \(S_a\) 是本截面的普通归首热核，\(a\) 可取段长与余长中较短者的约十六分之一。由此算出的开段信息与真圆信息在同一真样本上相差双侧紧的量。更强的是，两个路径律的趋零事件相同，整段长过半圆也成立，见 DI5–12。无需取首分量或预筛标记。所用的正物理宽度普通迹上端不可凭每个有限格的正性略去。
* **一份可逐步验的等价条件。** 已知和未知左墙，各自沿已读的行更新右墙预测。只在开段上做，每步从前者中拿走不超过后者某一倍的质量，把剩余部分送到下一步。每步倍数可由已读前缀决定。DI24–29 把最后没拿走的质量和各步倍数之和写成一个精确最小值。这个量也等于固定误报率下最强的端墙预测概率。在星限后、误报率送零时，它趋零当且仅当真圆的 PA2 上尾紧。DI30–34 允许在终点前就结束检验，也可只验真圆的第一份路径。层数可随裸格增长。
* **奇异方向要接得上。** 给一行后，每步都有同一隐藏电核，半步夹出一列正半定算子，乘积保留次序。另作开段的两端归一后，DI43–48 只用相邻两步的往返核在共同墙上的迹。它既看奇异值又看两套奇异向量的重合，允许只验一批位置。全部局部奇异值完全一样时，这一检验已能分开信息趋无穷与端点独立的两个严格正例子。
* **可以完全不求给行后的端墙边缘。** DI59–63a 把开段正积分逐点开方，问有多大质量能保留且所得核的算子范数仍小。其精确对偶在每端只需一根非负试列。DI63a 把它夹在逐行误报试验的两个显式函数之间。这个检验也与真圆上尾紧等价。DI65 以相同的检验分别检验给一行后的两墙和给两墙后的两行，保留原可见标记。

上述四项给的是有限格比较与原历史上的等价或充分条件。未证四维 \(SU(2)\) 历史满足所需预测上端，也未把两行条件下的可见下端当作单行下端。

## 1　物理输入、真圆分母与一份正的开段律

同 [PA1](../physical-path213/README.md)。四维各向同性基本表示 \(SU(2)\) 原 Wilson 圆，正键概率 Haar，反向取逆，每正基本面只收一次 \(\exp(\beta\Re U_p)\)，\(\Re\) 是实半迹。保留原时间键、逐点 Gauss、动量、通量、中心与全部重数。按同一裸史、指定支撑相与共同四体积减法。\(u_m=2^m u_0\) 量长，标准空间 \(u_m(4,8,32)\) 普通 S1 的单位热长谱概率列 \(p_i\) 满足 \(X_m=1/\sum p_i^2\) 有界及 \(X_m\sum p_i(X_mp_i-1)^2=O(1)\)。指定合取再有 \(u_m^4P(\infty,u_m,u_m,u_m)\) 的共同正峰及各换轴首分量的 [BU28](../physical-bulk201/README.md) 单片消失。本稿只在第 11 节接 PA11 和 RB4 的可见下端时调用这个合取。比较本身只要相应轴的固定正宽普通迹上端，与 [EV6](../physical-reflect209/README.md) 同口径。

边按 \((t,x,y,z)=(4,T,8,32)\)，每物理单位 \(k\) 步，\(T\) 固定可取四。沿 \(x\) 长 \(0<s<T\) 的开段占 \(n\) 格步，余弧占 \(m'\) 步。下文改用 \(b=m'\)，所有热长下标为**整格步数**。星限先定几何、严格正间距与宽度、有限菜单、阈值及相容整步，再取原外盒、各盒自有的充分细化和增层。辅助长管另在最后增长。每格内的核连乘、逐键更新和试验选择可以很长，所用物理迹的宽度始终固定为正。

墙 \(U_j\) 含该处 \(t,y,z\) 全部正键，写 \(U_j=(R_j,H_j)\)，\(R_j\) 恰是 \(t=0\) 处的 \(y,z\) 横键，\(H_j\) 保留所有时键。\(X=U_0,\ Y=U_n\)。行 \(F\) 包括每步 \(t=0\) 全部向前的 \(x\) 键 \(g_j\) 与 \(R_1,\ldots,R_{n-1}\)，所有横截面绕满 \(y,z\)。\(R_0,R_n\) 始终在墙上。待测真量
\[
 W=i_P(X:Y\mid F),\qquad
 i_P(X:Y\mid F)=\log\frac{p(X,Y,F)p(F)}{p(X,F)p(Y,F)} .          \tag{DI1}
\]

用 \(S=S_1\) 表原一步全墙 Gauss 传递除原首根，\(S_j=S^j,\ Z_j=\operatorname{Tr} S_j\)。以 \(\mathcal K\) 记同标度的开段原路径权，切墙处纯切向面各分一半。给定 \(F=f\)，在两端 \(x,y\) 积尽未读量得到 \(K_f(x,y)\)，因而 \(\int K_f\,df=S_n\)。在路径积分式中 \(d\mathcal K\) 已含端墙和报告的积 Haar。令 \(a\) 为正偶数，\(a\le\min(n,b)/8\)，例如 \(2\lfloor\min(n,b)/32\rfloor\)，只需充分细的格。设
\[
 \begin{aligned}
 c(x)&=S_a(x,x)^{1/2},\qquad M=\langle c,S_n c\rangle,\quad
 \Gamma=M/Z_{n+b},\\
 dP&=Z_{n+b}^{-1} S_b(X,Y)\,d\mathcal K,\qquad
 dQ=M^{-1}c(X)c(Y)\,d\mathcal K,\\
 z_j(x,y)&=\frac{S_j(x,y)}{c(x)c(y)},\qquad
 w=\frac{dP}{dQ}=\Gamma z_b(X,Y).
 \end{aligned}                                                   \tag{DI2}
\]
\(P\) 是普通真圆在这段上的限制。\(Q\) 的两根列只要同一开段内的普通短核。由两半热核作 Cauchy、对角随整步数不增，\(0<z_j\le1\ (j\ge a)\)。也可直接用 \(S_{a/2} S_{j-a} S_{a/2}\) 和中间的收缩。于是
\[
 1\le Z_{n+b}\le M\le Z_a,\qquad 0<w\le\Gamma\le Z_a/Z_{n+b}.
                                                                    \tag{DI3}
\]
所有端对的桥给 \(X,Y,F\) 后完全相同。这里没有对 \(F\) 给定后的核使用半群性。

记 \(J=i_Q(X:Y\mid F)\)。用 \(w_D=E_Q[w\mid D]\) 表各投影的密度比，逐点有
\[
 e^{W-J}=\frac{w\,w_F}{w_{XF}w_{YF}},\qquad
 E_P e^{\pm(W-J)/2}\le\sqrt\Gamma,\qquad
 |E_P(W-J)|\le D(P\Vert Q)\le\log\Gamma .                       \tag{DI4}
\]
固定 \(F\)，把 \(v=w/w_F,\ u=w_{XF}/w_F,\ r=w_{YF}/w_F\)。第一种指数用 \(v\le\Gamma/w_F\) 和 \(E_P(1/u\mid F)=E_P(1/r\mid F)=1\)。另一种在 \(Q\) 下积 \(\sqrt{v u r}\)，用 \(E_Q(u\mid F)=1,\ E_Q(vr\mid F)=E_Q(r^2\mid F)\le\Gamma/w_F\)。两者再按 \(P_F\) 积分，\(E_P w_F^{-1}=1\)。均值用四个投影相对熵的同符号组合，两个负项各在 \(D(P_F\Vert Q_F)\) 与 \(D(P\Vert Q)\) 之间。

## 2　开段与真圆也能互换抽样

DI4 只把分数搬到同一批真样本上。以下证明抽样律也可搬。特别是检测到开段中有正概率的大值时，不能用它们都被回程压掉来解释。

### 2.1　从短弧到长弧的逐端正下界

固定两墙，省去 \(x,y\)。取 \(a+2\le h<l\)，\(j=\lfloor(h-a)/2\rfloor\)，\(d=2j\)。有
\[
 \boxed{\quad z_l\ \ge\ z_h^{\,1+\max(1,(l-h)/d)} .\quad}       \tag{DI5}
\]
只把整数幂用作保正核。证明令
\[
 u=S_{\lfloor h/2\rfloor}(x,\cdot)/c(x),\quad
 v=S_{\lceil h/2\rceil}(y,\cdot)/c(y),\quad r=(uv)^{1/2}.
\]
两列都能写成 \(S_j\) 乘一根二范至多一的列，因为余下至少 \(a/2\) 步。故 \(\|r\|^2=z_h\)，且
\[
 z_h\le \tfrac12\langle r,u+v\rangle\le\|S_j r\|,\quad
 \langle r,S_d r\rangle\ge z_h^2,\quad
 z_l=\langle u,S_{l-h}v\rangle\ge\langle r,S_{l-h}r\rangle .
                                                                    \tag{DI6}
\]
第一步用逐点算术几何平均。最后一步配对交换两个积分变量，用 \(S_{l-h}\) 的对称与逐点非负。若 \(l-h\le d\)，用谱单调。更长时在 \(r/\|r\|\) 的谱概率上用 \(x\mapsto x^{(l-h)/d}\) 的 Jensen。由此得 DI5，奇步长也可用。与 [DE33–34](../physical-entire177/README.md) 的重叠比较相近，这里逐点取几何平均，在固定的一对端墙上得到幂界。

### 2.2　从长弧回到短弧

当 \(n\le b\) 时 DI5 已给 \(z_n\le z_b^\gamma\) 的某个固定 \(\gamma>0\)，\(n=b\) 取一。现在设 \(n>b\)，\(b\ge24\)。任意整数 \(1\le N\le b/16\) 有
\[
 \boxed{\quad z_n\le 7^N z_b^{1/3}+2\exp[-Nb/(16n)] .\quad}       \tag{DI7}
\]
这次不需同一首分量上的独立两端，也不需充分长的额外热长。相关的解析插值见 [EI35–37](../physical-pass207/README.md)。

取 \(D=\lfloor b/(8N)\rfloor,\ L=\lfloor(n-\lceil b/2\rceil)/D\rfloor,\ h=n-LD\)。则
\[
 b/2\le h\le h+ND\le3b/4,\qquad 1\le L\le16Nn/b .
\]
每个节点 \(r=h+iD,\ 0\le i\le N\)，有 \(b-r\le2(r-a-1)\)。由 DI5 和 \(z_r\le1\)，\(z_r\le z_b^{1/3}\)。

有实多项式 \(P_N(x)=\sum_{i\le N}p_i x^i\) 满足
\[
 \sum |p_i|\le7^N,\qquad
 \sup_{0\le x\le1}|x^L-P_N(x)|\le 2e^{-N^2/L}.                 \tag{DI8}
\]
的确，\(x=(1+\cos\theta)/2,\ U\sim\operatorname{Bin}(2L,1/2)\) 时，
\(x^L=E\cos((U-L)\theta)\)。只留 \(|U-L|\le N\) 的项。移位 Chebyshev 多项式 \(T_i(2x-1)\) 的系数绝对和由递推至多为 \(7^i\)，因下一项至多为本项六倍加上前项。尾用
\(E\exp(t(U-L))=\cosh(t/2)^{2L}\le e^{Lt^2/4}\)
及 \(t=2N/L\)，两侧各一次。把 \(S_D^L\) 换成 \(P_N(S_D)\)，两侧各留 \(h\) 的整步半段除相应 \(c\)，二范至多一。由普通谱在 \([0,1]\)，误差至多 DI8，主项是 \(\sum p_i z_{h+iD}\)，即得 DI7。多项式只作算子范数逼近，不用带负系数的正性。

### 2.3　两向小概率与周长

以 \(d\rho=c^2\,dx/Z_a\)。在 \(Q\) 下两端联合相对 \(\rho^{\otimes2}\) 的密度为 \(Z_a^2 z_n/M\)。故对 \(0<\epsilon<1\)，
\[
 Q\{w\le\epsilon\}\le \frac{Z_a^2}{M}
 \begin{cases}
 \epsilon^\gamma,&n\le b,\\
 7^N\epsilon^{1/3}+2e^{-Nb/(16n)},&n>b.
 \end{cases}                                                     \tag{DI9}
\]
第二行取 \(N=\max(1,\lfloor\log(1/\epsilon)/(6\log7)\rfloor)\)，先固定 \(\epsilon\) 再细化。对任一固定正比例，有依比例及普通短迹界的 \(A,\alpha>0\)，使
\[
 \limsup_*Q(w\le\epsilon)\le A\epsilon^\alpha,\qquad
 P(E)\le\Gamma Q(E),\qquad Q(E)\le P(E)/\epsilon+Q(w\le\epsilon).
                                                                    \tag{DI10}
\]
真段事件 \(E\) 可逐格改变，也可用独立种子。没有把仅对固定 \(\epsilon\) 的结论积分成裸格上统一的负矩上端。

写“上尾紧”为 \(\lim_{d\to\infty}\limsup_*\Pr\{\cdot>d\}=0\)。DI4、10 给出
\[
 \boxed{\quad W\text{ 在真圆下具有紧的上尾 }
       \ \Longleftrightarrow\ J\text{ 在开段下具有紧的上尾} .\quad} \tag{DI11}
\]
“依概率趋正无穷”也可双向替换。固定门槛上的概率和可见比例一般不能原数搬运。若有若干固定圆共用同一段长与同一横截面，把 \(a\) 取到适合最短余弧的固定小比例，\(Q\) 对各圆完全相同。于是上尾紧性和全质量逃逸各自与所选的固定周长无关。若有一个 \(T_0\ge2s\) 圆给上尾紧，则由 \(a\) 只依 \(n\)、DI3–4 的常数与余长无关可得
\[
 \lim_{d\to\infty}\sup_{T\ge2s}\limsup_*P_T\{W>d\}=0 .         \tag{DI12}
\]
每个 \(T\) 仍先走自己的星限，共同截面与同一裸史必须保持。反向 DI5 的幂可以随 \(T/s\) 退化，未把长管极限中的消失反移到小圆。DI10 也不称所有独立两墙与普通两墙相互连续，关键正是 \(Q\) 两端密度中保留的 \(z_n\)。

## 3　给行后究竟是哪列正算子

在 \(t=0\) 的每个横地址，令左端框架为一，逐步取 \(h_j=h_{j-1}g_j\)，在其余顶点取一。按顶点变换 \(V_{uv}\mapsto h_uV_{uv}h_v^{-1}\)，给出的段内纵键都化成一，同时把 \(R_j\) 以及接触它的墙键按本步框架变换。右端也变，回程的原积分因端点规变不变而保持。固定纵键后是逐片的 Haar 保测换元，横片的相对朝向已经传进新值。以下在新框架写核，行对端点识别的影响另见 [NR](../physical-rim217/README.md)。

设 \(D_r(h)\) 为整张墙上空间面半权，\(r\) 记行横片，\(h\) 记该片以外全部墙键。\(E(r,r')=\prod_{\ell\in R}\exp(\beta\Re(r_\ell r_\ell'^{-1}))\)。用 \(\alpha\) 表两墙间在 \(t\ne0\) 的未读纵键，行上置一。其余跨墙面的积分
\[
 L(h,h')=\int \prod_{\ell:u\to v,\ \ell\notin R}
 \exp\{\beta\Re(h_\ell\alpha_v(h'_\ell)^{-1}\alpha_u^{-1})\}\,d\alpha .
                                                                    \tag{DI13}
\]
\(L\) 每项严格正，且在隐藏墙 Haar 空间正半定。确实先把全部 \(\alpha\) 设成一，每个核是四元数内积的指数，按幂展开为一列非负 Gram 核之和。取张量积后与 \(t\ne0\) 顶点点规的同时作用对易。再平均一侧得到与这个正核对易的正交投影，正半定性保留。这只投影未钉顶点。普通热核另有 \(t=0\) 处的投影。

以 \(\lambda\) 表原一步未归首的首根。给行后有
\[
 \begin{aligned}
 K_f(X,Y)&=\lambda^{-n}D_{r_0}(h_0)D_{r_n}(h_n)
          \left[\prod_{i=1}^n E(r_{i-1},r_i)\right] A_f(h_0,h_n),\\
 A_f&=L M_1 L\cdots M_{n-1}L
     =U\,(UM_1U)\cdots(UM_{n-1}U)\,U,\\
 U&=L^{1/2},\qquad M_i=M_{D_{r_i}^2}.
 \end{aligned}                                                    \tag{DI14}
\]
这里 \(U\) 是算子开方。每个 \(UM_iU\) 正半定，不要求 \(U\) 的核逐点非负，也不交换这些夹入项。顺序正积分可直接用第一种 \(L,M_i\) 连乘。实对称正核的乘积甚至可不对称。只有再积分整行并恢复原框架才给 \(\int K_f\,df=S_n\)。

### 3.1　可把两端的行横键都积掉

当 \(n\ge2\)，DI14 的 \(E\) 乘积对两端分别因式分解。给 \(F,H_0,H_n\) 后，\(Q\) 下 \(R_0,R_n\) 独立，各自只依 \(F\) 及同侧的 \(H\)。因此
\[
 J=i_Q(H_0:H_n\mid F),\qquad W_H=i_P(H_0:H_n\mid F),\qquad
 \begin{cases}
 E_P e^{(W-W_H)/3}\le\Gamma^{1/3},\\
 E_P e^{W_H-W}=1,\quad 0\le E_P(W-W_H)\le\log\Gamma .
 \end{cases}                                                     \tag{DI15}
\]
只在右端改框架也无碍，因为给 \(F\) 后左右各自作可逆变换，且各保留组分开变换。证明令 \(D=(F,H_0,H_n)\)，\(Q\) 的两个局部条件密度为 \(u,v\)。有
\[
 e^{W-W_H}=
 \frac{p(R_0,R_n\mid D)}{u v}\,
 \frac{u}{p(R_0\mid H_0,F)}\,
 \frac{v}{p(R_n\mid H_n,F)} .
\]
首因子至多 \(\Gamma/w_D\)，后两项各按自己的真实条件积分均值一。Hölder 得正矩。整个倒数给 \(D\) 后均值一。期望上对首项的对数收 \(D(P\Vert Q)-D(P_D\Vert Q_D)\)，另两项是负相对熵。这里是**把角的原值从读数中积掉**，若移到条件中去，得到 [PA25–26](../physical-path213/README.md) 的另一试验，DI15 并未控制它与 DI1 的差。\(n=1\) 时 \(E(r_0,r_1)\) 直接连接两个角，不能这样删。

## 4　只给已经读到的那一段

下面先用完整的 \(X,Y\)。全部积分都在开段内部。\(f_i=(g_i,R_i)\) 对 \(i<n\)，\(f_n=g_n\)。在中间位置留 \(V_i=H_i\)，两端 \(V_0=X,V_n=Y\)。令 \(D_i(v;f_i,v')\) 表这一格步的开核，上一片的 \(R_{i-1}\) 若已读，视作已给参数。可以在原框架直接积分，也可用 DI13。内墙的半权各收一次。写
\[
 \begin{aligned}
 h_i(U_i)&=(S_{n-i}c)(U_i),\qquad \mu_0(x)=c(x)h_0(x)/M,\\
 B_i(v;f_i,v')&=D_i(v;f_i,v')\,h_i(U_i)/h_{i-1}(U_{i-1}).
 \end{aligned}                                                    \tag{DI16}
\]
\(S_0\) 为恒等。后续未给的行全积掉，所以 \(h_i\) 是普通核作用在一根预定列上。\(B_i\) 对新报告与新余墙一起积分为一，由 \(\mu_0\) 出发的有序连乘正是 \(Q\)。只在此处使用未来还**未读**的普通传播。

给前缀 \(f_{<i}\)，\(\mu_{i-1}=Q(V_{i-1}\mid f_{<i})\)，定义
\[
 \begin{aligned}
 p_i(f_i)\mu_i(v')&=\int\mu_{i-1}(v) B_i(v;f_i,v')\,dv,\\
 (\mathcal L_i g)(v')&=
 \frac{\int\mu_{i-1}(v) B_i(v;f_i,v')g(v)\,dv}
      {p_i(f_i)\mu_i(v')}.
 \end{aligned}                                                    \tag{DI17}
\]
\(p_i\) 是从前缀预测新报告的 \(Q\) 密度，\(\mu_i=Q(V_i\mid f_{\le i})\)，\(\mathcal L_i1=1\)。这一步给了新报告和右余墙，往左作一次条件期望。对左端 \(x\) 定义
\[
 \begin{aligned}
 G_i^x(v)&=\frac{q(f_{\le i},v\mid x)}{q(f_{\le i})\,\mu_i(v)},&
 L_i^x&=\int G_i^x\,d\mu_i=\frac{q(f_{\le i}\mid x)}{q(f_{\le i})},\\
 \ell_i^x&=G_i^x/L_i^x=\frac{q(v\mid x,f_{\le i})}{\mu_i(v)},&
 G_i^x&=\mathcal L_i G_{i-1}^x .
 \end{aligned}                                                    \tag{DI18}
\]
首步把 \(\mu_0 G_0^x\) 解释为 \(\delta_x\)，故 \(G_1^x(v')=B_1(x;f_1,v')/[p_1(f_1)\mu_1(v')]\)，全程无须对连续点质量取平方。特别
\[
 e^J=\ell_n^X(Y),\qquad
 dQ_{X,F,Y}=\mu_0(dx)Q_F(df)\mu_n(dy)\,G_n^x(y).                \tag{DI19}
\]
为免混淆，后文以 \(\mathbb B=\mu_0\otimes Q_F\) 表**单独抽初态、再独立抽报告串**的底。真实的 \(Q_{XF}=L_n^x\,\mathbb B\)，两者不可混用。回程仍只由 DI2 引入。

## 5　把能够共同预测的部分逐步拿走

### 5.1　分段递推

对每个 \(x,f_{\le i}\) 给定一个非负数 \(b_i\)。可随裸格重选。开始时只送一根 \(\delta_x\)。在第 \(i\) 步算
\[
 T_1^x=G_1^x,\quad T_i^x=\mathcal L_i C_{i-1}^x\ (i>1),\qquad
 C_i^x=(T_i^x-b_i)_+,\quad m_i=\int T_i^x\,d\mu_i .             \tag{DI20}
\]
拿走的 \(T_i^x-C_i^x\) 不超过常数 \(b_i\)，对应的密度不超过 \(b_i\mu_i\)。\(m_i\) 是**这步拿走前**的质量。正性和 \(\mathcal L_i1=1\) 逐步给
\[
 0\le C_i^x\le T_i^x\le G_i^x,\qquad
 G_i^x\le C_i^x+\sum_{j\le i}b_j,\qquad m_i\le L_i^x.           \tag{DI21}
\]
没有按每步重新归一掉已拿走的份额。定义末端剩余量与总成本
\[
 A=E_{\mathbb B}\int C_n^x\,d\mu_n,\qquad
 B=E_{\mathbb B}\sum_i b_i .
\]
\(A\le1\)。\(b_i=a_i L_i^x\) 时 \(B=E_{Q_{XF}}\sum_i a_i\)，因为 \(a_i\) 只看 \(x,f_{\le i}\)。改成 \(b_i=a_i m_i\)，成本只有更低。于是 \(\sum a_i\le B_0\) 的逐路径限制就给 \(B\le B_0\)，且后者不必另算未删减的预测。

**真圆第一份的读法。** 以 \(T_i^X(V_i)=0\) 时取零的约定，写
\[
 S_*=\prod_{i=1}^n
       \left(1-\frac{b_i}{T_i^X(V_i)}\right)_+,\qquad
 E_Q[S_*\mid X,F,Y]=E_P[S_*\mid X,F,Y]=\frac{C_n^X(Y)}{G_n^X(Y)} .
                                                                    \tag{DI22}
\]
把 \(Q\) 的前缀联合乘上已走过的各因子，条件于 \(x,f_{\le i}\) 后相对未加权的底 \(\mu_i\) 留下 \(C_i^x\)，公共标度为 \(L_i^x\) 的倒数。归纳只用 \(t(1-b/t)_+=(t-b)_+\)。给三端读数后的桥在 \(P,Q\) 上相同。故 \(E_Q S_*=A,\ E_P S_*\le\Gamma A\)。

### 5.2　有限格信息上端

对一切这类规则，有
\[
 \begin{aligned}
 E_Q[(1-S_*)e^J]&\le B,\\
 \boxed{\quad E_P[(1-S_*)e^{W/2}]&\le\sqrt{\Gamma B} .\quad}
 \end{aligned}                                                    \tag{DI23}
\]
首行可直接把 \(G_n-C_n\le\sum b_i\) 放入 DI19。固定 \(x,F\) 时 \(\int e^Jd\mu_n=1\)。第二行保留了真圆边缘。给 \(F=f\) 后写 \(p(x,y)=p(x,y\mid f)\)，\(p_X,p_Y\) 为其真边缘。被拿走的次密度 \(d=p E_P[1-S_*\mid x,f,y]\) 满足
\[
 0\le d\le p,\qquad
 d(x,y)\le a_f(x)\mu_n(y),\qquad
 a_f(x)=\Gamma\,\frac{q(f)}{p(f)}\mu_0(x)\sum_i b_i(x,f_{\le i}).
\]
由 \(d^2\le p\,a_f\mu_n\)，
\[
 \int d\sqrt{\frac{p}{p_Xp_Y}}
 \le E_{p}\sqrt{\frac{a_f(X)}{p_X(X)}
                \frac{\mu_n(Y)}{p_Y(Y)}}
 \le\left(\int a_f\right)^{1/2}.
\]
先用真边缘 Cauchy，再按 \(P_F\) 积分就得 DI23。特别对任一实数 \(u\)，
\[
 \boxed{\begin{aligned}
 Q(J>u)&\le A+B e^{-u},\\
 P(W>u)&\le E_P S_*+\sqrt{\Gamma B}\, e^{-u/2}
       \le\Gamma A+\sqrt{\Gamma B}\,e^{-u/2}.
 \end{aligned}}                                                   \tag{DI24}
\]
若只在真圆上抽第一份，可把 \(E_P S_*\) 直接保留。无需在同一整行下再真补两墙。

### 5.3　反向与最优值

令 \(\Phi(C)\) 为 \(B\le C\) 时 \(A\) 的下确界，\(\Phi_P(C)\) 用同一成本，改以 \(E_P S_*\) 为目标。只在末端取 \(b_n=C L_n^x\)，\(S_*=(1-Ce^{-J})_+\)。因此对 \(C>0,v>0\)
\[
 \begin{aligned}
 Q(J>\log C+v)-e^{-v}
     &\le\Phi(C)\le Q(J>\log C),\\
 P(W>\log C+2v)-\sqrt\Gamma e^{-v}
     &\le \Phi_P(C)\le P(W>\log C-2v)+\sqrt\Gamma e^{-v}.
 \end{aligned}                                                    \tag{DI25}
\]
末行右端是 DI4 在同一 \(P\) 上的反向。两种试验均可单独反查。尤其 DI11 给
\[
 \boxed{\quad
 W\text{ 在真圆下具有紧的上尾}\quad\Longleftrightarrow\quad
 \lim_{C\to\infty}\limsup_* \Phi(C)=0
 \quad\Longleftrightarrow\quad
 \lim_{C\to\infty}\limsup_* \Phi_P(C)=0 .\quad}                  \tag{DI26}
\]
第一项开段检验只需内部有序正核及从其未读版本取得的 \(c\)。允许的成本固定后再取物理极限。单次选得不好的规则不能用来宣布信息逃逸。

还可直接指定误报率 \(0<t<1\)。允许任意 \(0\le H(x,f,y)\le1\)，要求每个 \(x,f\) 都有 \(\int H\,d\mu_n\le t\)。把 \(H\) 理解为看见 \(x,f\) 后猜 \(Y\) 的随机接受域。实得 \(Y\) 按 \(Q\) 的真实开段律。则
\[
 \boxed{\quad
 \mathcal D(t)=\sup_H E_Q H
       =\inf_{b_1,\ldots,b_n}(A+tB)
       =E_{\mathbb B}\inf_{a\ge0}
         \left[\int(G_n^x-a)_+\,d\mu_n+ta\right].\quad}         \tag{DI27}
\]
首个不等号方向由 DI21 对 \(H\) 积分。给 \(x,f\) 后取 \(G_n^x\) 的上 \(t\) 分位数 \(a\)，严格超过的全取，恰好相等的按余下比例取。其值正是右端，且选择 \(b_n=a\) 使递推达到。分位数用有理门槛取下确界，平局的随机化可测。这个反向允许读到行末，但仍不用补弧。若另有限制要求及早停止，通常只保留上界。

取 \(H=1_{\{e^J>1/t\}}\) 及按任一 \(0<\alpha<1\) 分开接受域，得
\[
 Q(J>\log(1/t))\le\mathcal D(t)
 \le Q(J>\alpha\log(1/t))+t^{1-\alpha}.                         \tag{DI28}
\]
这给出 DI26 中另一个等价条件 \(\lim_{t\downarrow0}\limsup_*\mathcal D(t)=0\)。如果要查 \(W\to+\infty\) 依概率成立，则等价于每个固定 \(t>0\) 有 \(\mathcal D(t)\to1\)。反向由 DI28 取任意小 \(t\) 且 \(\alpha=1/2\)，再用 DI11 后的双向搬运。

**已知前缀给出的任意预测也可作试验。** 若在每步先算一列 \(D_i'\) 来上控 \(C_i^x\)，只要
\[
 D_1'\ge(G_1^x-b_1)_+,\qquad
 D_i'\ge(\mathcal L_iD_{i-1}'-b_i)_+\quad(i>1),                 \tag{DI29}
\]
DI24、27 的上端可以用 \(E_{\mathbb B}\int D_n'd\mu_n\)。这是逐点次序，未给任意有符号近似同一待遇。只需验证不等式，不必先解最优分位数。

## 6　不用走到端点的检验

### 6.1　观察第一份墙，或只读前缀

给非负权 \(\pi_i=\pi_i(X,f_{\le i})\)，逐串 \(\sum_i\pi_i\le1\)。DI20 取 \(b_i=C\pi_i L_i^X\)。按真圆的同一第一份路径定义
\[
 D_*=\sum_i\frac{\pi_i}{\ell_i^X(V_i)},\qquad
 S_*\le \prod_i(1-C\pi_i/\ell_i^X(V_i))_+\le e^{-CD_*}.
\]
所以
\[
 \boxed{\quad
 P(W>u,\ D_*\ge t)\le
       \frac{\sqrt{\Gamma C}\,e^{-u/2}}{1-e^{-Ct}}
       \qquad(t,C>0).\quad}                                     \tag{DI30}
\]
第一处不等式由 \(T_i^X\le G_i^X\) 得到。可以沿任意一段内部位置均分权，再只看 \(\ell_i\) 不大的实际占比。也可以在 \(X\) 与前缀的一个停止时刻给全部权。选择权时没有给真实余墙 \(V_i\)，它只在最后评价 \(D_*\) 时被读。否则 \(b_i\) 会依 \(v'\) 而变，DI21 的常数传递失效。

另一种只依前缀的读法是选任一这样的停止步 \(\tau\)，给 \(b_\tau=C L_\tau^X\)，以后不再拿走。则
\[
 A=E_{Q_{XF}}\!\int(\ell_\tau^X-C)_+d\mu_\tau
 \le Q\{\ell_\tau^X(V_\tau)>C\}.                                \tag{DI31}
\]
对每一条已停前缀，把后续所有报告和余墙积分，因 DI16 是归一的，剩余质量正好守恒。可按前缀选首个右侧条件尾小的步，只用一套成本，不按尝试过的步数取并。真实 \(W\) 上端仍用 DI24。

### 6.2　只查步步重合的积累

预定 \(0\le a_i\le1\)，取 \(b_i=a_i m_i\)，总成本不超过 \(\sum_i a_i\)。定义
\[
 M_i=E_{\mathbb B} m_i,\qquad
 \theta_i=\frac{E_{\mathbb B}\int\min(T_i^x,m_i)d\mu_i}{M_i}.
\]
\(M_i=0\) 时以后质量全零。\(M_1=1\)，令 \(M_{n+1}=A\)。有
\[
 M_{i+1}=E_{\mathbb B}\int C_i^x d\mu_i
       \le M_i(1-a_i\theta_i),\qquad
 A\le \exp(-\sum_i a_i\theta_i).                                \tag{DI32}
\]
第一式先对下一报告积分，\(\mathbb B\) 上用的是 \(Q\) 的前缀预测，故恰抵消 \(\mathcal L_{i+1}\) 的报告分母。再用 \(\min(u,a_i m)\ge a_i\min(u,m)\)。\(\theta_i\) 是按**尚余质量**加权的重合率。若选固定成本 \(C\) 在 \(N\) 个位置均摊，\(N\ge C\)，则只需这 \(N\) 项的均值乘 \(C\) 在星限后随 \(C\) 增大趋无穷。用未删减的普通预测代替这里的剩余预测会失去递推关系。

### 6.3　严格内部的正宽也给双向判别

例如要求检验至迟于前半段末尾结束。选一串趋零的正物理宽度，每一宽度上只许在前半段拿走质量。这时 DI26 中的充分方向仍然成立。反过来，若真圆有趋零的宽度列 \(s_j\) 上的 \(W(s_j)\) 都上尾紧，则可在长 \(2s_j\) 的段上达到这个限制。以下是对一般内部切位的证明。

在距左端 \(r\) 步处，\(r\) 与 \(n-r\) 都为正物理宽度。可以先读本步纵键及保留整张 \(U_r\) 作余墙，下一次才揭开 \(R_r\)。这一揭示是余墙的一部分，DI17 用条件期望，仍保常。此时的前缀恰为 PA2 长 \(r\) 的报告。两个 \(Q\) 共用适合短段且 \(a\le2(n-r)\) 的同一列。长段在此前缀上的边缘相对短段的比值为
\[
 \frac{M_r}{M_n}\frac{(S_{n-r}c)(U_r)}{c(U_r)}
 \le Z_a^{3/2},\qquad M_l=\langle c,S_l c\rangle .              \tag{DI33}
\]
用 \(S_{a/2}\) 的行二范与其后收缩，以及 \(1\le M_n,\ M_r\le Z_a\)。短段的 \(J\) 在短 \(Q\) 上紧，换到长前缀并重算四个分母时仍紧，因 DI4 的证明对任意有界密度比均适用。故 \(\ell_r\) 在该步已满足 DI31。这样有
\[
 \begin{split}
 &\text{存在趋零的固定正宽列，使真 }W\text{ 逐宽上尾紧}\\
 &\quad\Longleftrightarrow\
 \text{存在趋零的固定正宽列，DI26 的开段剩余量在前半段内即可压低。}
 \end{split}                                                      \tag{DI34}
\]
前半段可换成预定的内部正比例。两边的宽度列允许相差固定比例。这里沿一次 \(Q\) 只付短段的上尾，无须预知真实的右端、余行或另一弧。没有从某个固定长宽反推任意更短宽度。

## 7　一步预测误差的二范传播

DI20 用正部，另给一项可以从局部算子直接上控的判据。在第 \(i\) 步前固定 \(f_{<i}\)，以 \(\mu=\mu_{i-1}\) 为旧余墙律。用 \(z\) 指尚未看到的新报告，\(p(dz)=p_i(z)dz\)，新余墙律为 \(\mu_z\)。对旧墙上的零均值 \(g\) 定义
\[
 \bar g_z=\int\mathcal L_{i,z}g\,d\mu_z,\quad
 C_z g=\mathcal L_{i,z}g-\bar g_z,\qquad
 G=\int C_z^*C_z\,p(dz).
\]
所有二范都用相应的 \(\mu,\mu_z\)。条件 Jensen 与平方展开给
\[
 \langle g,Gg\rangle+\int|\bar g_z|^2p(dz)\le\|g\|^2 .          \tag{DI35}
\]
\(G\) 作用在旧墙的零均值空间。去掉报告本身已说明的部分，是这里与直接拿普通转移奇异值比较的差别。

对一个实际左端令 \(g=\ell_{i-1}^x-1,\ d_i=\|\ell_i^x-1\|_2\)，\(i\ge2\)。新报告在给 \(x,f_{<i}\) 后的真 \(Q\) 分布为 \((1+\bar g_z)p(dz)\)。由 DI18
\[
 \ell_i^x-1=\frac{C_z g}{1+\bar g_z},\qquad
 E_Q[d_i\mid X,f_{<i}]=\int\|C_z g\|p(dz)
     \le\sqrt{\langle g,Gg\rangle}\le d_{i-1}.                  \tag{DI36}
\]
这是二范**本身**的条件均值。先平方再平均会多一个 \(1/(1+\bar g_z)\)，通常不能照抄。令 \(\eta_i\) 为中间积分除 \(d_{i-1}\)，或任意可预测上端，比如 \(\sqrt{\|G\|_{\rm op}}\)。零误差以后恒零。对只读 \(X\) 与前缀的任一停止步 \(1\le\tau\le n\)，
\[
 B_* = d_\tau\prod_{i>\tau}\eta_i,\qquad
 E_Q\frac{d_n}{B_*}\le1 .                                      \tag{DI37}
\]
零分母处取零，因为有零因子时以后误差几乎处处为零。正处逐步取条件期望即可。

对 \(v>1\)，令 \(q_*=Q(e^J>v\mid X,F)\)。在 \(x>v\) 上 \(x(v-1)^2\le v(x-1)^2\)，故 \(q_*\le\sqrt{q_*}\le\sqrt v\,d_n/(v-1)\)。得到
\[
 Q(e^J>v,\ B_*\le C)\le C\sqrt v/(v-1).                          \tag{DI38}
\]
DI37 的 \(B_*\) 在 \(Q_{XF}\) 上紧即足够。甚至只需它在 \(P_{XF}\) 上紧，因第二个事件的交集可用 DI3 付 \(\Gamma\)，\(W-J\) 只用 DI4。这里整串的 \(\eta_i\) 可由旧前缀和下一报告的积分计算，未给将来报告的值。

还可给每个前缀一份半正定二次型 \(Y_i\)，令末端 \(Y_n=I\)。若每个旧前缀有正权 \(v_z,\ \int v_z\,p(dz)=1\)，且
\[
 \int C_z^*Y_i(z) C_z\,\frac{p(dz)}{v_z}\ \preceq\
                       \eta_i^2 Y_{i-1},                       \tag{DI39}
\]
则 DI37 中 \(d_\tau\) 可改为
\(\langle\ell_\tau^x-1,Y_\tau(\ell_\tau^x-1)\rangle^{1/2}\)。
确实，DI36 的分母仍完全相消，剩余的一次范数用 \(v_z\) 加权 Cauchy。可在各裸格用有界的可测二次型，不要求各格统一有界。DI39 是逐步可查的算子不等式，尚无 Wilson 的统一取法。

**为何只扣报告可能仍很贵。** 令 \(n\) 个时刻都没有新报告，均匀 \(q\) 字母上的归一转移为
\(T=\Pi+\epsilon(I-\Pi)\)，\(\Pi\) 是独立重抽，\(0<\epsilon<1\)。端点对的比例
\[
 r=1+\epsilon^n(q\,1_{x=y}-1),\qquad d_n^2=(q-1)\epsilon^{2n}.
                                                                    \tag{DI40}
\]
取 \(\epsilon^n=q^{-1/4}\)。DI36 用准确系数取等，\(d_n\to\infty\)，可是 DI25 的末端 \(C=1\) 已使剩余量至多 \(q^{-1/4}\)。二范判据只有充分方向。

## 8　同一墙上两套奇异方向的重合

### 8.1　换成看过整行后的有序核

本节允许读完整 \(f\)。把开段分为 \(l\) 步或 \(l\) 个连续块，保留中间的余墙。在 \(Q\) 上给 \(f\) 后，每块核记 \(A_i\)，由内部未报变量的积分取得。按相应积分底记
\[
 u_0=c,\quad u_i=A_i^*u_{i-1},\qquad
 v_l=c,\quad v_{i-1}=A_i v_i,\qquad
 N_f=\int u_i v_i,\quad \rho_i=u_i v_i/N_f .                 \tag{DI41}
\]
此处 \(A_i\) 可用未作 DI16 末列校正的开核。两列从给定 \(f\) 的左右端相向扫入。定义相邻归一算子
\[
 \begin{aligned}
 T_i&=M_{\sqrt{u_{i-1}/v_{i-1}}}\, A_i\, M_{\sqrt{v_i/u_i}},\\
 T_i\sqrt{\rho_i}&=\sqrt{\rho_{i-1}},\qquad T_i^*\sqrt{\rho_{i-1}}=\sqrt{\rho_i},\\
 T=T_1\cdots T_l&=\sqrt{\rho_0(x)\rho_l(y)}\,e^{J(x,f,y)},\qquad
 E_Q(e^J\mid f)=\|T\|_{\rm HS}^2 .
 \end{aligned}                                                   \tag{DI42}
\]
各 \(T_i\) 是条件期望换到未加权的 \(L^2\) 后的收缩。中间的两次乘法精确抵消。若用 DI15，可以从第一步就积分 \(R_0,R_n\)，用相应两个局部端权。从 \(T_i\) 去掉保常的首方向后记 \(D_i\)，在 \(\sqrt{\rho_i}^\perp\to\sqrt{\rho_{i-1}}^\perp\) 上作用。于是
\[
 \|T\|_{S_p}^p=1+\|D_1\cdots D_l\|_{S_p}^p,\qquad p=1,2.       \tag{DI43}
\]
\(S_p\) 在范数下标指 Schatten 类。\(p=1\) 时以下至少两块。每块在有限原格上 Hilbert–Schmidt。这里的 \(\rho_i\) 用整行开段，通常不同于 DI17 的前缀 \(\mu_i\)，也不同于带回程的 \(P\) 后验。

### 8.2　相邻两步，任意位置子集

在共同墙 \(i\) 上定义
\[
 R_i=D_i^*D_i,\quad L'_i=D_{i+1}D_{i+1}^*,\qquad
 a_i(m)=\operatorname{Tr}\big(R_i^{m/2}(L'_i)^{m/2}\big)
     =\sum_{\alpha,\beta}\sigma_{i,\alpha}^{m}
          \sigma_{i+1,\beta}^{m}|\langle e_\alpha,f_\beta\rangle|^2 .
                                                                    \tag{DI44}
\]
局部记号 \(R_i\) 在此节仅指往返算子，\(e_\alpha,f_\beta\) 分别是左步右奇异列与右步左奇异列。只对去常数后的列计数。平方重合表行列和至多一，故
\[
 0\le a_i(m)\le
  \sqrt{\operatorname{Tr}R_i^m\ \operatorname{Tr}(L'_i)^m},\qquad
 2a_i(m)=\operatorname{Tr}R_i^m+\operatorname{Tr}(L'_i)^m
                   -\|R_i^{m/2}-(L'_i)^{m/2}\|_{\rm HS}^2.     \tag{DI45}
\]
若 \(m\) 是四的倍数，加回常数后，\(1+a_i(m)\) 是本墙出发、先在左边往返 \(m/4\) 次再在右边往返 \(m/4\) 次的端点归一二范平方。这里每次往返都按 DI41 **同一批开段边缘**重抽。联合密度相对于初末两个边缘的比例在实得对上取均值，就给这个值。

任选不同的位置 \(i\) 组成 \(I\)，每处取二幂 \(m_i=1,2,4,\ldots\)，满足
\(\sum_{i\in I}1/(2m_i)=1/p\)。则
\[
 \boxed{\quad \|D_1\cdots D_l\|_{S_p}^p
          \ \le\ \prod_{i\in I} a_i(m_i)^{\,p/(2m_i)}
          =:\mathcal M_p(f).\quad}                              \tag{DI46}
\]
例如 \(p=2\)，任意 \(m\) 处全用同一个二幂 \(m\)。\(p=1\) 则取 \(2m\) 处。位置可由本次整行选择，甚至先对全部位置算 \(a_i(m)\)，再取要求个数中最小的那些。没有在真实墙值上取并。

证明。将 \(D_i=|D_i^*|^{1/2}U_i|D_i|^{1/2}\) 作极分解，\(U_i\) 是部分等距。相邻的两个半幂在共同墙相乘，得到
\(B_i=R_i^{1/4}(L'_i)^{1/4}\)。其余因子都是收缩。对所选 \(B_i\) 用 Schatten Hölder，余下用算子范数。还要验证
\[
 \|B_i\|_{S_{2m}}^{2m}
   =\operatorname{Tr}[(R_i^{1/2}(L'_i)^{1/2})^m]\le a_i(m).     \tag{DI47}
\]
若 \(m=1\) 即等号。否则对 \(X=R_i^{1/2}(L'_i)^{1/2}\) 用
\(|\operatorname{Tr}X^m|\le\|X\|_{S_m}^m\)，右侧循环移项得 \(\operatorname{Tr}[(R_iL'_i)^{m/2}]\)。每次指数减半、两个底平方即可。所用 Schatten Hölder 也可由 [TB5](../physical-tube194/README.md) 的外幂前缀积支配得到。对数奇异值列的每个前缀和有序，对任意门槛 \(a\)，每项先减 \(a\) 再取最大前缀和，便得各项正部之和的次序。用 \(e^{px}=p^2\int e^{pa}(x-a)_+\,da\) 积分后，再对普通数列用 Hölder。先取有限个奇异值，后单调放开，零根不进正部。这个论证不假定相邻奇异列能按编号对齐。

任意满足 DI46 上端的可测 \(\mathcal M_p\) 有
\[
 \boxed{\quad
 E_P\left(\frac{e^W}{1+\mathcal M_1(F)}\right)^{1/2}
       \le\sqrt\Gamma,\qquad
 E_P\left(\frac{e^W}{1+\mathcal M_2(F)}\right)^{1/3}
       \le\Gamma^{2/3} .\quad}                                  \tag{DI48}
\]
括号幂都在期望里。第二项由 DI4、42 和 Hölder 的 \(2/3,1/3\) 份额得到。第一项固定 \(f\)，以实奇异列 \(a_j,b_j\) 展开 \(T\)，则
\[
 q(x,y\mid f)\le
   \left[\rho_0(x)\sum_j s_j(T)a_j(x)^2\right]^{1/2}
   \left[\rho_l(y)\sum_j s_j(T)b_j(y)^2\right]^{1/2}.
\]
两个因子各自积分至多 \(\|T\|_{S_1}^{1/2}\)。给 \(f\) 的真联合至多再乘 \(\Gamma/w_f\)，按 DI23 的两边缘 Cauchy 即得。若已积端角，先把独立局部的 \(Q\) 角核乘回上述两项，各自积分不变。两式均只需 \(\mathcal M_p\) 在实得 \(P_F\) 上紧。特别在给定行的某一正比例步上检验足够小的高幂迹，就可控制端点，未对每一格步分别收费。

### 8.3　给每堵墙一份二次型，得到精确的谱最小值

DI46 是可单独核验的相邻上端。若要保留全部方向信息，还有下面的精确变分式。取分块数 \(l=2^d\ge2\)，令 \(G_0=G_l=I\)，内部每个 \(G_i\) 是对应零均值空间上有界、严格正、逆有界的自伴算子。定义
\[
 B_i=G_{i-1}^{1/2}D_iG_i^{-1/2}.
\]
允许一般二次型，不能把它当作逐点改权。在每个 \(f\) 上，
\[
 \boxed{\quad
 \|D_1\cdots D_l\|_{S_p}^p
   =\inf_{\{G_i\}}\frac1l
       \sum_{i=1}^l\operatorname{Tr}\big[(B_i^*B_i)^{pl/2}\big],
                   \qquad p=1,2 .\quad}                         \tag{DI49}
\]
右侧取任何一组试矩阵即可给 DI48 的上端，不需实际取得极小。端点相消后用 Schatten Hölder 和算术几何平均给一个方向。另一个方向先证对任意两个 Hilbert–Schmidt 因子 \(A,B\) 及整数 \(r\ge1\)，
\[
 \|AB\|_{S_r}^r=\frac12\inf_{G>0}\!
 \left[\|A G^{-1/2}\|_{S_{2r}}^{2r}
              +\|G^{1/2}B\|_{S_{2r}}^{2r}\right].             \tag{DI50}
\]
有限中间空间取 \(C=A^*A+\epsilon I,\ D=BB^*+\epsilon I\)，令
\(G=D^{-1/2}(D^{1/2}CD^{1/2})^{1/2}D^{-1/2}\)。有 \(GDG=C\)，故两项分别不超过
\(\operatorname{Tr}[(G^{1/2} D G^{1/2})^r]
=\operatorname{Tr}[(D^{1/2} C D^{1/2})^{r/2}]\)。
令 \(\epsilon\downarrow0\) 即得，因为极限中的非零根正是 \(AB\) 的奇异值平方。无限维时取中间有限秩投影 \(P_j\uparrow I\)，先对 \(AP_j,P_jB\) 作上述选择，再在补空间用恒等。被补入的 \(A(I-P_j),(I-P_j)B\) 的 Hilbert–Schmidt 范数趋零，乘积的迹范数误差也趋零。这样避免在无限维加 \(\epsilon I\) 后取迹。最后对整串中点用 DI50，左右各自把中点的半幂并入相接的一端，递归到单步，指数逐次加倍即 DI49。固定格上若需选择，可以按可数基的有限有理矩阵和补空间恒等逼近，正下界按每个候选分别保持，HS 因子的强逼近给所用范数的收敛。

**逐接点的近似平衡。** 若有
\[
 e^{-\delta_i}B_i^*B_i\preceq B_{i+1}B_{i+1}^*
       \preceq e^{\delta_i}B_i^*B_i,\quad
 H=\sum_{i<l}(l-i)\delta_i,\qquad \delta_i\ge0 ,
\]
则
\[
 e^{-pH/2}\|B_1\|_{S_{pl}}^{pl}\le
 \|D_1\cdots D_l\|_{S_p}^p\le
 e^{pH/2}\|B_1\|_{S_{pl}}^{pl}.                               \tag{DI51}
\]
上端逐接点按特征值比较，再作 Hölder。下端从任一单位列 \(u_0\) 开始，逐次取 \(r_i=\|B_i^*u_{i-1}\|\)，\(u_i=B_i^*u_{i-1}/r_i\)。若 \(r_1>0\)，则
\[
 r_{i+1}\ge e^{-\delta_i/2}\|B_i u_i\|
          \ge e^{-\delta_i/2} r_i .
\]
连乘给 \(\|(B_1\cdots B_l)^*u_0\|\ge e^{-H/2}\|B_1^*u_0\|^l\)，首步为零时也成立。取前 \(j\) 根左奇异列的张成空间，再用极小极大原理即可逐根求和。此条件对不满秩的相邻支撑很严，DI49 的下确界并不要求它。

### 8.4　两个严格正反查

**方向完全错开。** 在 \(q^2\) 个等权状态上，\(P_1,P_2\) 分别保留第一、第二坐标并把另一坐标独立重抽，\(\Pi=P_1P_2\)。两种步都是
\(T_i=(1-q^{-2})P_i+q^{-2}\Pi\)，正半定且每个条目严格正。每步去常后有 \(q-1\) 个相同的正奇异值 \(1-q^{-2}\)。取 \(2q\) 步，单看每步的 \(4q\) 次迹均为
\(1+(q-1)(1-q^{-2})^{4q}\sim q\)。只要有一次从第一种换成第二种，DI44 的该处为零，端点独立。全用第一种时以趋一概率保留第一坐标，端点分数为 \(\log q+o(1)\)。所以即使局部所有奇异值逐项相同，结论也能相反。三坐标每步保留不同的两项，三步轮换，则每个相邻对还共有一个坐标，整串却可独立。DI46 也会高估，DI49 保留全部次序。

**不能省去真圆归一条件。** 再取 DI40 的 \(n=1,\epsilon=q^{-1/2}\)，余弧也一步。开段均匀起点给 \(E_Qe^J=1+(q-1)/q<2\)，真圆对角的质量却为
\[
 \frac{[1+(q-1)\epsilon]^2}{q[1+(q-1)\epsilon^2]}
   \longrightarrow \tfrac12 .
\]
真圆两边缘仍均匀，对角上 \(W=\log(q/2)+o(1)\)。对角热列取 \(c^2=T(x,x)\) 时 \(\Gamma=[1+(q-1)\epsilon]/[1+(q-1)\epsilon^2]\to\infty\)。这可把一步细分成任意多步 \(\Pi+\epsilon^{1/k}(I-\Pi)\) 而保持该差异，短热长的迹仍超界。第一例检验方向，第二例检验真圆条件，均未声称是原 Wilson 场。在普通热迹本身受控时仍能给行后放大，见同轮 [EP1–2](../physical-shadowrow217/README.md)。这也说明 DI3 不能单独给 DI26 或 DI48 右侧的预测紧性。

## 9　三份自由 Maxwell 的单行检查

以下给一次独立的有界上端。用 [EM8–10](../physical-matchfree216/README.md) 的非紧线性场强商，去点规，取零总磁通，常数势另说明。报告也按各自图的规范不变量取。此操作使零测度的无限点规体积不进入分母，所验量与未取商的紧群 PA2 有不同的坐标约定。

### 9.1　读数和两个开段

沿 \(y,z\) 取实正交 Fourier 基，包括共轭对的两份实重数。格长 \(L_t=4k,L_y=8k,L_z=32k\) 或其它固定正比例，设
\[
 m^2=4\sin^2(\pi p_y/L_y)+4\sin^2(\pi p_z/L_z),\qquad
 \nu=|p_y|_{L_y}+|p_z|_{L_z}.
\]
这里 \(m\) 是横向频率。在 \(m>0\) 处，把横势分解为沿横梯度的 \(L\) 与垂直的 \(T_0\)，使相位选取下梯度符号为 \(m\)。令 \(C=m A_\parallel-\nabla L\)，\(A_\parallel\) 是 \(x,t\) 的边势。在商上二倍作用分为独立的
\[
 \|\nabla T_0\|^2+m^2\|T_0\|^2,\qquad
 \|C_x\|^2+\|C_t\|^2+m^{-2}\|\nabla_x C_t-\nabla_t C_x\|^2 .
                                                                    \tag{DI52}
\]
这也可直接由横面、混合面和 \(xt\) 面的平方和得到。全墙在本频率读 \(T_0,C_t\) 的全 \(t\) 列。行读 \(t=0\) 上 \(x=1,\ldots,n-1\) 的 \(T_0\)，以及起于 \(x=1,\ldots,n-2\) 的 \(C_x\)。两根进出直键原来在行图上，但行图没有它们外端的横键。各自作点规时外端自由，不能单独构造该根的 \(C_x\)。因此本节把这两根在行图中的纯规价值积掉。若还要保留该键相对于两侧横键的方向，可把相应的两根 \(C_x\) 分给各自那侧私墙，下面也验这一读法。

\(m=0\) 时有两个独立无质量横标量，各以行内同一个预选点为零点，行给其余已报的值。每张墙的这两个读数也相对该点。平行势的二维旋度是给全平面总和零的标准高斯。行上的开放直路没有环量，故不给它的任何旋度。对各自墙取商后再去平坦时间势时，单根时间绕行的绝对值不计。下面也给实际保留一个共同锚的版本。这个约定不把常数模当作有概率 Haar 的实数。

**扩大两边。** 把左边增到 \(x=0,1\) 两列，右边增到 \(x=n,n-1\) 两列。给行后，已给的坐标从这两组私读数中删去。两边中间有长 \(d=n-2\) 的段，外面是长 \(b\) 的普通回程，另有两层一格宽的连接只在各组内部。以下只算变分精度矩阵，实际报告引起的线性项不会改变条件协方差。两组的互信息上控原来两墙，密度比相对于边缘积的二阶矩也可用条件期望收缩搬回。

令 \(D\) 为周期 \(t\) 点差到边差，\(D_0\) 表删去第零列。每个段上写二倍作用为
\[
 \sum_{j=0}^{d-1}\langle v_{j+1}-v_j,K(v_{j+1}-v_j)\rangle
    +\sum_{j=0}^d{}'\langle v_j,M v_j\rangle ,
\]
撇号表示两端各半权。回程用自己的长度。各矩阵如下。

| 变量 | 中段 \((K,M)\) | 回程与每个端组内的一步 \((K,M)\) |
|---|---|---|
| \(T_0\)，含 \(m=0\) 的两份 | \(I,\ m^2I+D_0^*D_0\) | \(I,\ m^2I+D^*D\) |
| \(C_t,\ m>0\) | \((m^2I+D_0D_0^*)^{-1},\ I\) | \((m^2I+DD^*)^{-1},\ I\) |

对 \(T_0\)，在端组内的一步中已给位置的变分置零。对 \(C_t\)，积分待消去的 \(C_x\) 就是对 \(u\) 极小化
\(\|u\|^2+m^{-2}\|v_{j+1}-v_j-D_0u\|^2\)
或它的周期版。高斯行列式与端值无关。每组内一步给半正定的附加精度，不产生两组间的混合项。

### 9.2　真回程加进来后仍有统一二范界

对一个共同本征方向，写 \(K=\kappa,M=\omega\)，
\(2(\cosh\theta-1)=\omega/\kappa\)。
把内部极小值的二阶差分方程解为两条双曲正弦插值，得两个端点的精度
\[
 \begin{pmatrix}a&-c\\-c&a\end{pmatrix},\qquad
 a=\kappa\sinh\theta\coth(d\theta),\quad
 c=\frac{\kappa\sinh\theta}{\sinh(d\theta)},\quad
 c/a=\operatorname{sech}(d\theta).
                                                                    \tag{DI53}
\]
具体地，左端导数按二倍作用的一半算为
\((\kappa+\omega/2)v_0-\kappa v_1\)，在
\(v_1=[\sinh((d-1)\theta)v_0+\sinh\theta\,v_d]/\sinh(d\theta)\)
代入即可。零频的 \(a=c=\kappa/d\) 取连续延拓。中段的 \(D_0^*D_0\) 根为 \(4\sin^2(\pi j/(2L_t)),\ 1\le j<L_t\)，在边空间 \(D_0D_0^*\) 多一根零。普通段用周期根 \(4\sin^2(\pi j/L_t)\)。所以在两种物理极化上都有
\[
 2(\cosh\theta-1)=m^2+\lambda_j,\qquad
 \min(n-2,b)\,\theta\ge c_0(\nu+j_*) .                           \tag{DI54}
\]
\(j_*\) 在中段取 \(j\)，回程取周期距离。\(c_0>0\) 只需 \(t,y,z\) 各向比例上端及 \(s,T-s\) 的正下端，由 \(\sin\) 的弦下界与 \(\operatorname{arsinh}\) 在有界区间的线性下界得到。

把同一频率两组精度写为
\(\left(\begin{smallmatrix}A&-B\\-B^*&A'\end{smallmatrix}\right)\)，
归一混合阵 \(R=A^{-1/2}B(A')^{-1/2}\)。没加端组内的一步前，两段作用在各自独立的端坐标上，归一混合阵就是两个 DI53 比例表的直和 \(R_0\)。加上端组内的半正定精度后，\(R\) 为 \(R_0\) 两侧各乘一个收缩。的确 \(A\ge A_0\) 给 \(\|A^{-1/2}A_0^{1/2}\|\le1\)，右侧同理。故所有频率合起来
\[
 \sum_{\rm 实模}\|R\|_{\rm HS}^2
 \le C\sum_{p_y,p_z,j_*}\exp[-2c_0(\nu+j_*)]<\infty .           \tag{DI55}
\]
常数含三色和极化重数。非零根给出统一小于一的算子范数。

还须处理 \(m=0\) 标量的周期常数。回程这一根恰为一。对任一端组的两列变分 \(x,y\)，给 \(y\) 在报告处补零，回程常数方向的端精度 \(d_0\) 满足
\[
 d_0(x)\le b^{-1}\|x\|^2
 \le \frac2b(\|x-y\|^2+\|y\|^2)\le C_1 d_{\rm rest}(x,y).
\]
因为中段 Dirichlet 最低端精度 \(\sinh\theta\coth(d\theta)\ge c_1/k\)，而同组的一步另有 \(\|x-y\|^2\)，\(b/k\) 有正下界。余项的混合范数至多某个 \(\rho_0<1\)。对两端的常数项及其余项分别 Cauchy，或用正负两个二次型并取极大，得到
\[
 \|R\|\le 1-\frac{1-\rho_0}{1+C_1}<1 .                          \tag{DI56}
\]
例如把两端各自的总精度归一到一，\(d_{\rm rest}\ge1/(1+C_1)\)，两项各取算术平均即得。这个步骤用了真实端组内的一步。

对双端高斯先各作可逆变换使精度对角块为恒等，再作交叉奇异分解，各标准二元高斯的相关系数就是 \(R\) 的奇异值。条件均值不影响密度比的分布。每个相关 \(\rho\) 直接高斯积分得
\[
 E e^{i}=(1-\rho^2)^{-1},\qquad E i=-\tfrac12\log(1-\rho^2).
\]
例如以两边缘积为基，第二矩积分的二次型特征值为 \(2/(1\pm\rho)-1\)，均为正，乘积为一。于是以 \(W_{\rm free}\) 表上述三份读数在**真普通圆**中只给指定行后的分数，
\[
 \boxed{\qquad \sup E e^{W_{\rm free}}<\infty .\qquad}          \tag{DI57}
\]
对扩大组用 DI55–56 的乘积界。缩回原两墙时，在给相同行的边缘积下对密度比作条件期望，二次矩不增。上端适用于固定比例，亦适用于固定横截面与正 \(s\) 后放长余弧。它没有要求在裸格上对每个邻接墙信息作统一估计。

**保留进出直键相对于墙的读数。** 在 \(m>0\) 的每个频率上，还可给两端私墙分别加上本侧的 \(C_x(0,0)\) 与 \(C_x(n-1,0)\)，第一个坐标是 \(x\)。这是额外保留墙与行接触处的相对横梯度信息。证明时把两侧各自一整列 \(C_x\) 都加到扩大端组。由 DI52，给两组的 \(C_t\) 和原报告后，新加的两列独立，条件密度各自只依本侧两列 \(C_t\)。双方的局部条件密度在联合和两边缘积中恰好抵消，扩大组的分数逐点不变。再取每侧的私墙及上述一根，DI57 仍成立。这里没有把两根相对信息共同放进行条件。

**平坦势的参考位置。** 若还报告相对某一回程列的两根时间环量，在 \(m=0\) 的平行势上，每两近列时间环量之差就是一列面旋度之和。其联合是独立方差 \(L_t\) 的高斯给全圈和为零。故参考列沿回程到两端各隔 \(b_1,b_2\) 步，\(b_1+b_2=b\)，此对的相关系数绝对值为
\[
 \sqrt{\frac{b_1 b_2}{(n+b_1)(n+b_2)}} .                         \tag{DI58}
\]
可直接在长 \(n+b\) 的零和增量桥上取两个累积和。固定形状仍可加进 DI57。若 \(b_1\le n\)，放长另一端仍有统一上端。若参考列一直在回程中点而 \(b/n\to\infty\)，这一额外共同参考会使相关趋一。因此 DI57 明确采用了去平坦势的各墙读数，未把不同的锚定混成同一问题。

### 9.3　其它物理反查

* 紧致 \(U(1)\) 上的面卷积也由非负角色系数给出正性。展开
  \(e^{\beta(z+z^{-1})/2}\) 的两个指数，任意整数频率都得到非负幂和。DI2–51 的条件核计算沿用相应的普通迹和图，正性单独不给这些迹的统一界。紧致绕数、平坦角和磁通仍在，DI57 不对它们作线性化。作为尺度对照，热转子 \(e^{-j^2/N^2}\) 的 \(|j|\le N\) 已有 \(2N+1\) 项各不小于 \(e^{-1}\)。
* 自由 Maxwell 每色两横振子。用物理长 \(x,Y,Z\) 和格距 \(a_{\rm lat}\)，最低非零纵模满足 \(4\sinh^2(a_{\rm lat}E/2)=4\sin^2(\pi a_{\rm lat}/x)\)。方盒 \(x=Y=Z\) 同增、相对格距趋零时 \(YE\to2\pi\)。固定 \(Y,Z\) 先细化再令 \(x\to\infty\)，则 \(YE\to0\)。相同频率上的三份分配因子是 \((1-e^{-uE})^{-6}\)。DI57 的固定正距预测上端与无体积一致的正隙相容，非零隔时场强信号也不能作为 BU28 的实例。
* 固定形状的热迹有界允许共形尺度 \(E_j=c_j/Y\)，对 \(u\propto Y\) 的普通热因子仍为常数。Banks–Zaks 与热边界的 \(\mathcal N=4\) 需要各自的物质场、反周期条件、平坦方向、反射和换轴检查。DI11 的热比较以这些普通核前提为限。
* 三维 Ising 解禁闭临界厚度若固定为 \(Z_c\)，则增层时 \(Z_c/u_m\to0\)，不属于本轮预定的正比例宽度。DI5 的幂、DI7 的节点数以及 DI54 的常数都会受比例影响。
* \(\beta\asymp\log k\) 时，格上最低 \(4\sin^2(\pi/k)\ll1/\beta\)，而 \(p=\pi/2\) 的正余弦对给 \(8\sin^2(p/2)=4\)。裸格平方质量变为物理量还要乘 \(a_{\rm lat}^{-2}\)。双模 \(f=Ae^{-us}+Be^{-vs}\) 满足 \(ff''-(f')^2=AB(u-v)^2e^{-(u+v)s}\)。即使一次拟合的斜率为正，首根仍可为零。各项谱界没有把条件奇异值换作裸质量或真实激发能。

## 10　不求条件边缘的双向谱检验

前缀法在 DI18 需要递推一个未给 \(X\) 的边缘。DI41 又要把报告从两侧读进来。这里给出另一种等价检验。它接受完整的行，输入只需该行的一个正积分核。它也适用于两行同读时 [RB1](../physical-ribbon217/README.md) 的另一个方向。

### 10.1　只准保留算子范数小的部分

取两个概率空间上的非负实核 \(L\in L^2\)。以下的平方与正部全是逐点运算。设
\[
 \mathcal R_t(L)=
 \max_{0\le B\le L,\ \|B\|_{\rm op}\le t}
        \int L B,\qquad t>0 .                                  \tag{DI59}
\]
\(\|B\|_{\rm op}\) 是以 \(B(x,y)\) 为核的两空间间算子范数。\(0\le B\le L\) 指逐点次序。一个操作上的读法是对密度 \(L^2\) 的每对端点保留 \(B/L\) 的比例，\(L=0\) 处取零。检验要求保留后的核在任意两根单位试列间的积分都不大。高分表示可以保留大部分质量，同时所有这类积分都小。

精确对偶只要一对试列，有
\[
 \boxed{\quad
 \mathcal R_t(L)
    =\inf_{\substack{u,v\ge0,\ \|u\|_2=\|v\|_2=1\\c\ge0}}
       \left\{\int L(x,y)\big(L(x,y)-c\,u(x)v(y)\big)_+
                         +tc\right\} .\quad}                  \tag{DI60}
\]
这个式子允许左右列任意改变形状，给定任一对就得上端。单个奇异方向一般解不了原算子的低秩逼近问题。此处单个乘积足够，关键是逐点次序和只罚超出部分。

**证明。** \(0\le B\le L\) 是实 Hilbert 空间里的弱紧凸集，算子范数限制是所有双线性试验给的弱闭半空间的交，故 DI59 取到。先不加范数限制。令 \(a,b\) 是左右的非负可积函数，考虑
\[
 f(B,a,b)=\int LB-\int B\sqrt{a(x)b(y)}
              +\tfrac t2\left(\int a+\int b\right).
\]
固定 \(B\)，若 \(\|B\|_{\rm op}\le t\)，其下确界恰为 \(\int LB\)，由算术几何平均和 \(a=b=0\) 可知。若超过 \(t\)，可取非负单位列 \(u,v\) 使 \(\int Buv>t\)，因为对实试列取绝对值不会减小绝对配对上端。取 \(a=\lambda u^2,b=\lambda v^2\) 后令 \(\lambda\) 增大，下确界为负无穷。

为说明极值次序可换，取 \(h>\mathcal R_t(L)\)。每个 \(B\) 都在某个 \(f(B,a,b)<h\) 的弱开集里。取有限子覆盖，记对应函数为 \(f_i\)。像集 \(\{(f_i(B))_i\}\) 紧凸，与 \([h,\infty)^N\) 不交。由两集合间最近点的连线严格分离，可取非负且和一的权 \(w_i\) 使 \(\sup_B\sum w_i f_i(B)<h\)，非负性来自后一个集合沿正坐标无界。由于
\[
 \sum_i w_i\sqrt{a_i b_i}
     \le\sqrt{\left(\sum_i w_i a_i\right)
                  \left(\sum_i w_i b_i\right)},
\]
取平均的 \(a,b\) 使 \(\sup_B f(B,a,b)<h\)。对固定 \(a,b\) 逐点取最大值，再平衡两列的积分以使成本最小，便得 DI60 的右边不超过 \(h\)。反向直接用
\((L-cuv)B\le L(L-cuv)_+\) 及 \(\int uvB\le t\)。这也给了零列的情形。固定格的可分 \(L^2\) 可按非负单位列的可数稠密集和有理 \(c\) 计算下确界，故随整行可测。这里未要求对偶取到。

**一个可解的有限例子。** 用计数测度，\(L_{ij}=l_{j-i}\)，在长 \(q\) 的循环上取标号。对所有平移同作平均保持目标、次序及范数上端。循环非负 \(B\) 的算子范数就是行和。因此将允许的行和 \(t\) 按 \(l_j\) 从大到小依次填入 \(0\le b_j\le l_j\)。最后一个未填满的水平为 \(h\)，填满所有项则取零。两根常单位列和 \(c=qh\) 达到 DI60。若早已用完行和，平局任意分配。这个例子可以直接查对偶的系数。

### 10.2　同一事件，换真分母

设 \(q(x,y)\) 为任意正联合概率密度，边缘为 \(q_X,q_Y\)，信息为 \(j\)。令 \(p\le kq\) 为另一正概率密度，信息 \(i\) 用它自己的两个边缘。对任意可测事件 \(E\subset X\times Y\) 记 \(L=\sqrt q\,1_E\)。任意 \(0<t<1,\ 0<\alpha<1\) 有
\[
 \boxed{\quad
 \frac1k P_p(E,\ i>2\log(1/t))
       \le\mathcal R_t(L)
       \le P_q(E,\ j>2\alpha\log(1/t))+t^{1-\alpha} .\quad}    \tag{DI61}
\]
左端的可行核为
\[
 B=\frac p{k\sqrt q}\,1_{E\cap\{i>2\log(1/t)\}}
       \le L,\qquad
 B\le\sqrt p\,1_{\{i>2\log(1/t)\}}
       \le t\,\frac p{\sqrt{p_Xp_Y}} .
\]
最后的归一核是条件期望，范数为一。对非负核，逐点支配给出算子范数支配，直接对试列取绝对值即可。以 \(L\) 配对就是左端。右端在 DI60 用 \(u=\sqrt{q_X},v=\sqrt{q_Y},c=t^{-\alpha}\)。只在证明中用了真边缘。

回到 DI1–3，取逐点正平方根
\[
 L_f(x,y)=
 \sqrt{\frac{c(x)K_f(x,y)c(y)}{\int c(x')K_f(x',y')c(y')\,dx'dy'}} .
\]
若已知一个事件 \(E(X,Y,F)\)，在下式均可把 \(L_f\) 换成 \(L_f1_{E_f}\) 并把两端概率都限在 \(E\) 上。给 \(f\) 用 \(k=\Gamma q(f)/p(f)\)，得到
\[
 \boxed{\quad
 P(W>2\log(1/t))
 \le \Gamma E_{Q_F}\mathcal R_t(L_F)
 \le\Gamma\big[Q(J>2\alpha\log(1/t))+t^{1-\alpha}\big] .\quad}  \tag{DI62}
\]
真实回程和两个真分母都在第一项保留。与 DI11 合起来，\(W\) 上尾紧当且仅当
\(\lim_{t\downarrow0}\limsup_* E_{Q_F}\mathcal R_t(L_F)=0\)。
若问 \(W\) 依概率趋正无穷，则等价于任意固定 \(0<t<1\) 该期望趋一，使用 \(p=q,k=1\) 的 DI61 及 DI11。即使期望本身不易计算，DI60 允许只积分一对试列超出的质量，DI59 允许从任意一个成功保留的核给反向证据。**不能**直接把 \(L_f\) 写成 DI14 各因子逐点开方后的乘积。

同一判据也能完全不做中间归一。因
\(\mathcal R_t(aL)=a^2\mathcal R_t(L)\) 对一般 \(a\) 并不成立，若直接用
\(L'_f=\sqrt{c K_f c}\)，应采用
\[
 E_{Q_F}\mathcal R_t(L_F)
     =M^{-1}\int\mathcal R_{t\|L'_f\|_{\rm HS}}(L'_f)\,df .     \tag{DI63}
\]
这里 \(cK_fc\) 表左右端逐点乘权。只要一个总积分和每个已读行的同一正核，不要给这一行后任何一个端墙的后验密度。若只取 \(L'_f1_{E_f}\) 的质量，门槛仍用未截事件的整根 \(L'_f\)。

### 10.3　逐步预测和逐点开方的直接比较

DI27 的误报率记为 \(t^2\)。对任意 DI20 的规则，保留同一 \(A,B\) 记号，有
\[
 \boxed{\quad
 \mathcal D(t^2)\le E_{Q_F}\mathcal R_t(L_F)
       \le A+t\sqrt B,\qquad
 E_{Q_F}\mathcal R_t(L_F)\le\mathcal D(t^2)+\sqrt{\mathcal D(t^2)} .
 \quad}                                                         \tag{DI63a}
\]
由此可用前缀递推直接控制 DI59，省去对数信息的尾估计。

给定 \(f\)，记 \(q=L_f^2\)。任一 DI27 的试验 \(H\)，取 \(B'=L_f H\)。对单位试列 \(u,v\)，
\[
 \left|\int u B'v\right|^2
   \le \int u(x)^2H(x,f,y)q_Y(y)\,dxdy\;\cdot
       \int v(y)^2H(x,f,y)q(x,y)/q_Y(y)\,dxdy\le t^2 .
\]
所以 \(B'\) 可用于 DI59，配对积分就是成功概率。反向用 DI21 写
\[
 q\le r_f+a_f(x)q_Y(y),\qquad
 r_f=\mu_0(x)\mu_n(y)C_n^x(y),\qquad
 a_f(x)=\mu_0(x)\sum b_i .
\]
这里 \(\mu_n=q_Y\)，且按 \(Q_F\) 平均的两项质量为 \(A,B\)。DI60 试乘积取 \(\sqrt{a_f q_Y}\)，因为对 \(x,y\ge0\) 有 \(x(x-y)_+\le(x^2-y^2)_+\)，第一项只需 \(\int r_f\)，第二项为 \(t\sqrt{\int a_f}\)。取均值即得。最后选 DI27 中 \(A+t^2B=\mathcal D(t^2)\) 的规则。

## 11　在同一条真圆上合并判据

### 11.1　短行上端的用途

对 [PA11](../physical-path213/README.md) 中每个要付的轴 \(a\)，以该轴的实际宽度和横截面做 DI16–22，分别选 \(B_a\le C\) 的规则。对每个固定 \(d,C\)，
\[
 \liminf_*\Big[P\{U(I_1,I_2)>d\}
             +\sum_a s_a \Phi_{P,a}(C)\Big]\ge p_{\rm vis}.    \tag{DI64}
\]
先在 PA11 对固定门槛 \(b_0\) 用 DI24 的真圆第一份上端，再送 \(b_0\) 到无穷。固定宽度下 \(\Gamma_a\) 有界，故误差消失。每项也可换成 \(\Gamma_a\Phi_a(C)\)。用 DI62 时，对任意固定 \(0<t<1\)，还可换成
\(\Gamma_a E_{Q_{F,a}}\mathcal R_t(L_{F,a})\)，这次直接在 PA11 取 \(b_0=2\log(1/t)\)。若某种开段上端可以对趋零的宽度列逐宽压小，DI34 和 PA11 可用于任意预定有限菜单。先选择几何再取星限，不需要对所有趋零宽度有同一常数。

### 11.2　两端墙与两条行互换角色

现取 \(T=4,s=2\)。所有符号按 [RB1–4](../physical-ribbon217/README.md)，两头完整 \(x\) 墙为 \(Z=(X,Y)\)，半圈内的两条实际行是 \(F,G\)，位于 \(t=0,2\)。令 \(D=i_P(F:G\mid Z)\)，\(P_Z\) 是原圆的联合端墙律。以下第二个核的两个端点是 \(f,g\)，不再是 \(x,y\)：
\[
 L_Z^\circ(f,g)=
 \sqrt{\frac{M_+(f,g)M_-(f,g)}{N_Z}} .
\]
只有给 \(Z\) 后的联合密度可如此写。没有把这两个开积分当成同一正核，也未把 \(Z\) 的律换成两张独立墙。设 \(V_\epsilon=V_\epsilon(Z)\) 为 RB4 的同一非零标记。对任意固定 \(t,r\in(0,1)\)，
\[
 \boxed{\begin{split}
 \lim_{\epsilon\downarrow0}\limsup_*
  \bigg[&E_{P_Z}\big[1_{V_\epsilon}(1-\mathcal R_r(L_Z^\circ))\big]\\
   &-\Gamma\sum_{H=F,G}
         E_{Q_H}\mathcal R_t(L_H1_{V_\epsilon})\bigg]\le0 .
 \end{split}}                                                   \tag{DI65}
\]
若标记极限只在选定列上成立，左端外层取相应上极限。最后一项中 \(L_H=L_h(x,y)\) 总是 DI62 的单行开核，\(G\) 用平移过的相同行图，端墙坐标相应对齐。\(Q_H\) 是该次开段的报告边缘。两个开段不必耦合。

确实，DI61 给 \(P(D>2\log(1/r)\mid Z)\le\mathcal R_r(L_Z^\circ)\)。在有标记、\(D\) 未过线且两行各自 \(W_H\le2\log(1/t)\) 时，由 RB3，
\[
 U_0\le 4\log(1/t)+2\log(1/r)+\log J_{\rm RB}+9v
\]
除去概率至多 \(8e^{-v}\) 的事件，\(J_{\rm RB}\) 是 RB3 的固定热迹商上端。按 RB4，先取星限，再送标记门槛到零，再送 \(v\) 到无穷，该交集消失。对两条实际行用带事件的 DI62 即证。去掉单行项中的事件限制只增大其上端，故特别有
\[
 \liminf_*\left[
  E_{P_Z}\mathcal R_r(L_Z^\circ)+
     2\Gamma E_{Q_F}\mathcal R_t(L_F)\right]\ge p_{\rm vis}.
                                                                    \tag{DI66}
\]
可把 \(p_{\rm vis}\) 换成普通量 \(\lim_* Z_8/Z_4^2\)，因为归首普通谱在 \([0,1]\)，\(Z_8\le Z_4\)，再用 [EV17](../physical-reflect209/README.md) 的 \(p_{\rm vis}\ge1/\lim_* Z_4\)。若单行 \(W_F\) 上尾紧，送 \(t\) 到零，DI65 迫使任意固定 \(r>0\) 下两行核的可保留质量在可见部分趋一。相反，若某个固定 \(r\) 上有可见的正损失，所有固定 \(t\) 的单行检验都有正下端。没有将普通热谱本身当成这个损失。

### 11.3　同一真圆上只验一次交换

还有更直接的必要条件。取 \(x\) 另一半圈反射对齐的 \(F',G'\)。给 \(Z\) 后两对独立同律，记 \(p_Z=(L_Z^\circ)^2\)。作真交换的截短比例
\[
 A=\min\left(1,\frac{p_Z(F',G)p_Z(F,G')}{p_Z(F,G)p_Z(F',G')}\right),
 \qquad E_P[A\mid Z,F,G]\le e^{-D}.                             \tag{DI67}
\]
去掉截短后条件积分就是等号。\(N_Z\) 完全抵消，可以按 RB1 用四对开积分直接计算。这个上端只用一份真圆。若要反向判定 \(D\) 的逃逸，区分单次值与条件平均，见 [DQ19–30](../physical-quartet216/README.md)。

第一种取法在两条行各自用 DI22 的 \(H_F=1-S_{*,F},H_G=1-S_{*,G}\)，成本有共同有限上端。第二种取法先选 DI46 或 DI49 的任一可测上端及 \(p\in\{1,2\}\)，对两行分别取
\[
 H_F=\min(1,h(1+\mathcal M_p(F))^{-1/(p+1)}),\quad
 H_G=\min(1,h(1+\mathcal M_p(G))^{-1/(p+1)}),\qquad h>0 .
\]
第二种要求选法在两行平移下对应。两种都有固定 \(\lambda>0,C<\infty\)，使
\(E_P H_F e^{\lambda W_F},E_P H_G e^{\lambda W_G}\le C\)，分别由 DI23 和 DI48 给出，第二种可用 \(\lambda=1/(p+1),C=h\Gamma^{p/(p+1)}\)。于是
\[
 \lim_{\epsilon\downarrow0}\limsup_*E_P[1_{V_\epsilon}H_FH_G A]=0,
 \qquad
 \limsup_*E_P[H_FH_G A]\le1-p_{\rm vis}.                       \tag{DI68}
\]
事实上，三项信息均不过门槛 \(d\) 的有标记部分按 RB3–4 消失，余下加权积分至多 \(2Ce^{-\lambda d}+e^{-d}\)。这里各自的 \(H\) 可与 \(A\) 任意相关。

只有第二种取法直接只看行，给 \(t=1,3\) 两张整墙后，两半时间反射对齐，\(F,G\) 条件独立同律，故 \(E H_FH_G\ge(E H_F)^2\)。用 \(H_FH_G+A-1\le H_FH_G A\)，有
\[
 \boxed{\quad \limsup_*[(E_P H_F)^2+E_P A]\le2-p_{\rm vis} .\quad} \tag{DI69}
\]
第一种通常还读了墙内隐藏变量，不能原样平方。这里的条件与 DI67 的 \(Z\) 也没有同时给。更能利用两种接法的逐段检验见 [RB5–11](../physical-ribbon217/README.md)。在 RB10 中对任意固定 \(t\) 也可直接代入 DI62 的上端。

## 12　复算与证明边界

在本目录运行

```bash
OPENBLAS_NUM_THREADS=1 python3 -IB check.py
OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean
```

首条只用标准库和 NumPy，自造有限表与已知几何，固定种子，不下载、不抽取物理历史、不写数据。第二条先做同一批复算，再以项目已有的 `VerifiedCore` 数学库运行 Lean 4.32.0，使用 `-DwarningAsError=true`。逐条对照声明、`#print axioms` 名单与实际输出，允许的标准依赖只有 `propext`、`Classical.choice` 与 `Quot.sound`。共 **121 条 theorem**，无占位证明或自设公理。

| 内容 | 有限复算 |
|---|---|
| 原边与框架 | 非交换四元数和紧致圆各 12600 张面，逐面比改框架前后及 DI13 分组。 |
| 两弧比较 | 7840 个端对与平滑比较，1092 个整步节点，36 组移位多项式在 73764 个格点值上核误差。 |
| 逐步试验 | 24 套正表，1920 串报告，221184 条隐路径，10752 个相邻谱量与 23040 行分位对偶，另用有理数核 2916 组。 |
| 对称夹积与两端角 | 24 个隐藏系统的 648 串顺序，核实每一夹入项半正定、开段乘积、角边缘与真回程。所取表中最大反对称差除以最大条目约为 0.972。 |
| 奇异方向与变分 | 5 组方向对照和 12 组环检验，去常数后 480 次相邻幂上界，192 次真律矩，144 个平衡乘积、528 个接点与 612 个扰动后的逐根下界。 |
| 自由场与尺度 | 84 个有限格对两端直接作 Schur 消元，再按两段和各端一步分别重建，其中 36 个另保留进出直键并比较两端组，另核 48 个共同锚几何、4 个转子、20 组 Maxwell 纵长与 128 个双模恒等式。 |
| 逐点开方与交换 | 384 个带事件及换底的算子范数和乘积上端，108 个循环表分别求两边最优值并与逐行误报试验对照，96 个双弧表直接枚举 126965 对。 |

Lean 覆盖有限实标量与求和步骤，包括热列重合、插值误差合成、真分母换底、按步数归纳的删减上端、终端分位、剩余质量与预测误差、奇异值重合、二次型平衡的标量式、Schur 消元与零频余量、逐点开方后的试列上端和有限双弧换配。连续 Haar 条件化、谱定理与无穷维逼近、弱紧分离、Maxwell 图的商与整套物理极限由正文及所引上游给出论证，未在 Lean 中形式化。有限例证不判定原 Wilson 裸史。尤其仍缺指定分支上 DI26、DI62 所需的实际单行上端，或 DI65 中足以迫使该上端失效的原场损失。
