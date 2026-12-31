# 第 192 轮 EX　固定外部重抽整道切口，只比较两段桥

2026-12-18 初稿，2026-12-20 复核，式号 FCV。沿[共同输入](../physical-stride168/INPUT.md)、[NC4、36–41](../physical-corridor189/README.md)、[FC18–20](../physical-cap190/README.md)、[NP28–32](../physical-perimeter190/README.md)、[FXI4–11](../physical-incline191/README.md)、[SH4–9](../physical-shield191/README.md)。以下检验只用正边和普通条件积分，不需要各交点给出有限消息。

## 核心结果

**同根两向。** 在普通方圆上取一个固定双厚内室。若可辨一次变号权 \(W\) 发散，在按越线权抽号、给号抽普通场的试验中，以至少 \(\delta-\epsilon-o(1)\) 的概率，两个方向同时有以下性质。固定一条侧带，向外放两道切口，每道含一对相对的墙。给定侧带后，两道切口的真联合律对条件边缘积的密度至少为 \(c_\epsilon W\)。允许把切口的**全部交点一同重抽**，同时原封保留外切口及其以外的场。独立化重抽改变真律，改变量就是上述密度的倒数。

**消去同源因子。** 再按同一侧带的真条件律取一个副本。交换两根的内块，两根的外部各自保留，两道切口之间重新填桥。两种接法的原权比只剩左右两段桥的交叉比之积。每个端点本身的权、所有共用角边的单独权、中央和外部的完整核逐点抵消。对上述根，副本使这个乘积至少达到 \(c_\epsilon W^2\) 的条件概率有固定正下端。一对切口可取固定正间距，短程共边没有计入信息量。FCV7–9 给整张网共用一根、每条侧带只配一根副本的版本，可用到实际偶格步。它允许事后取任意正比例的切口。

**缩到两张独立短带。** 对有限格紧端点空间上的严格正连续桥核 \(M\) 置
\[
 \kappa(M)=
 \left[\sup_{r,u,r',u'}
       \frac{M(r,u)M(r',u')}{M(r,u')M(r',u)}\right]^{-1/2}\in(0,1] .
 \tag{FCV1}
\]
取固定相距 \(d_\nu>0\) 的两面侧墙。只读每面长度 \(h/(3n)\) 的一段切向原边，另两周 \(y,z\) 绕满。每向每个 \(n\) 预选一处标准位置，记给原号 \(i\) 后该处的单段律为 \(\tau_{i,n}^\nu\)。从 \(P_i\otimes P_i\) 的**两根独立的场**各取一段，保持正向搬到两墙上。在这两段之间按作用填宽 \(d_\nu\)、长 \(h/(3n)\) 的柱，构成沿 \(\nu\) 的两端原核 \(M^\nu_n\)。这一步只共用号，FCV8 的两根还共用外带。定义
\[
 b^\nu_{i,n}(z)=
  \int\min(1,\sqrt z\,\kappa(M^\nu_n))\,d(\tau^\nu_{i,n}\otimes\tau^\nu_{i,n}),
       \qquad \nu=t,x .
 \tag{FCV2}
\]
这里 \(h,d_t,d_x\) 按下文固定两框选。对 \(z\ge1\)，\(1\le N\le c(\log X)^{1/3}\)，有
\[
 \boxed{\displaystyle
 \sum_{\substack{i\in S_\delta:\ \exists\,\nu=t,x,\ 1\le n\le N\\
                         n b^\nu_{i,n}(z)>128\delta^{-3/2}}}a_i
       \le C_\delta\big(z+\exp(C_\delta N^3)\big).}
 \tag{FCV3}
\]
右侧常数也可依赖所选正余隙。特别，若 \(W\to\infty\)，可取 \(z=W/\log W,\ N=\lfloor c'(\log W)^{1/3}\rfloor\)，其中 \(c'\) 足够小，使 \(N\) 在许可范围内且 \(C_\delta N^3\le(\log W)/2\)。除 \(O_\delta(W/\log W)\) 权外，**每一个**越线号、两个方向、所有这些 \(n\) 同时有
\[
 (\tau^\nu_{i,n})^{\otimes2}
   \left\{\kappa(M^\nu_n)>\frac{v}{\sqrt z}\right\}
       \le\frac{128\delta^{-3/2}}{nv}\qquad(0<v\le1).          \tag{FCV4}
\]
因而只需在某个固定 \(z,n\) 上，给除常数权外的越线号证明至少一向 \(n b^\nu_{i,n}(z)>128\delta^{-3/2}\)，便得固定双厚室 \(W=O_\delta(1)\)。单侧加强式 FCV30 可把 \(\sqrt z\) 改成 \(z\)，要另付保留三面墙的预测。尚未在真实加细史上得到所需反向估计。

### 原输入及整网读法

四维基本表示 \(SU(2)\) 纯 Wilson，正边概率 Haar，负向取逆，正向基本面一次，\(\Re\) 为半迹。保留同裸历史、同提取、指定相、共同四体积减法、全 Gauss 热迹及实际动量、通量、重数和尾。在 \(u_k=2^k u_0\) 层取空间 \(u_k(4,8,32)\) 的首根归零迹 \(K_k\)。普通 S1 全尾，四边 \(La_{\rm lat}=16u_k\) 的方圆每周计一，
\[
 dP=Z^{-1}e^{-\beta\sum_p(1-\Re U_p)}dU,\qquad
 X=K_k(1)^2/K_k(2)\to\infty,\qquad
 X\{K_k(1)K_k(3)/K_k(2)^2-1\}=O(1).                             \tag{FCV5}
\]
先定有限物理前缀、精度、布局与公倍数，取充分晚的参考外盒及相容细格，按原序加细、扩外盒，再增长物理层。热估计只用允许的实际正整步。有限前缀中所有 \(n\le c(\log X)^{1/3}\) 的等分可一次预排，取 \(8\mid L\)，各标准位置与实测位置相差偶格平移，预留舍入余量。网内相邻平行切口可近到两格，逐格塔式只在有限原格内做。\(X\) 与 \(W\) 均由该历史给出，不把裸格边数当成物理层数。

令 \(T=(Z_0,Z_{1/8})\) 为两张完整时间片，\(F_t=F(T)\) 为 [SS12](../physical-sheet186/JUMP.md) 的等变原号。\(P_i=P(\cdot\mid F_t=i)\)，\(P_T=P(\cdot\mid T)\)。\(Y\) 是严格内室的全边，\(\sigma_i=P_i^Y,\ \rho_T=P_T^Y\)。各密度对相应原边概率 Haar 取。\(g\) 为作用在本室的平坦中心翻转，\(a_i=a_{gi}\) 为 [SS21、27](../physical-sheet186/RATES.md) 的真实一次权，只计移动号，\(\sum_i a_i^2=O(1)\)。小先验及搭档按 [NT4](../physical-transfer188/README.md) 先付常数。TV 为事件上确界，\(0<\delta\le1\)，
\[
 S_\delta=\{i:gi\ne i,\ {\rm TV}(\sigma_i,\sigma_{gi})\ge\delta\},
 \quad W=\sum_{S_\delta}a_i\le C\sqrt X,\qquad
 \Sigma=W^{-1}\sum_{S_\delta}a_iP_i .                             \tag{FCV6}
\]
只在 \(W>0\) 用 \(\Sigma\)。它改变的权仅依赖 \(T\)。条件行只用正先验号。若 \(g\) 仅翻 \(x\)，在室外留缝即可得 \(S_\delta=\varnothing\)。其余情形在室和各框使用同一条 \(y\) 或 \(z\) 截口，或同时翻两者。

按 SH5 取闭框 \(R_{j\ell}=I_j\times J_\ell\) 乘 \(y,z\) 两周，\(1\le j\le m,\ 1\le\ell\le p\)，分别严格从内向外，\(m,p\ge2\)。\(I_m\Subset(0,1/8)\)，两边最大宽均小于 \(1/16\)。\(Y\Subset R_{11}\) 四侧仍有固定正余量。框上读全部切向边，给其后 \(Y\) 的 Wilson 内核记为 \(K_{j\ell}\)，\(K_*=K_{mp}\)。用 \(e\) 编号方向和固定的一对侧墙。给定的外带 \(E_e\) 含下表记录和 \(T\)，省略 \(y,z\) 两周。闭弧上原边计两端。每个切口 \(B_a\) 去掉已经给 \(E_e\) 的边。
\[
\begin{array}{c|c|c|c}
 e & E_e\text{ 中的带} & B_a\text{ 切向支撑} &
       1\le a<b\le k_e \\ \hline
 (t,\ell)& I_m\times(\mathbb T\setminus J_\ell^\circ)
          &\partial I_a\times J_\ell & k_e=m\\
 (x,j)&(I_m\setminus I_j^\circ)\times\mathbb T
          &I_j\times\partial J_a & k_e=p
\end{array}
\tag{FCV7}
\]
固定 \(e\) 和 \(\alpha=(a,b)\)，写
\[
 d_{e\alpha}=\frac{p_e(B_a,B_b)}{p_e(B_a)p_e(B_b)},\qquad
 J_{e\alpha}(U,U')=
 \frac{p_e(B_a,B_b)p_e(B'_a,B'_b)}
      {p_e(B_a,B'_b)p_e(B'_a,B_b)} .                              \tag{FCV8}
\]
\(p_e\) 是给 \(E_e\) 的普通真条件密度，\(U\) 为本根，\(U'\) 是给同一 \(E_e\) 独立另取的原根。角边已固定，无相互奇异的共边积。FCV13 会把 \(J\) 改写成仅用两段桥的式子。

给每个 \(e\) 一组预定非负权 \(w_{\alpha|e}\)，和为一。取 \(0<\eta<\delta/12\)，令 \(Q_e(U)\) 是 \(\sum_\alpha w_{\alpha|e} J_{e\alpha}(U,U')^{-1/4}\) 对该副本的下 \(\eta\) 分位数，即分布函数首次达到 \(\eta\) 处。同一 \(e\) 的整塔只抽一份副本。再给 \(e\) 权 \(w_e\)，每向各占一半，令 \(D_e=\sum_\alpha w_{\alpha|e}/d_{e\alpha}\)。在 \(W\to\infty\) 时，对任意这样的预定网和权，存在 \(b_\eta>0\)，记 \(\Lambda=b_\eta W/2\)，有
\[
 \boxed{\displaystyle
 \Pr_\Sigma\!\left\{
 \sum_e w_eD_e\le\frac1{\eta\Lambda},\qquad
 \sum_e w_e Q_e^4\le\frac1{\eta^5\Lambda^2}\right\}
                   \ge\delta-6\eta-o(1).}                       \tag{FCV9}
\]
固定每向一对切口，令 \(6\eta\le\epsilon\)。在 FCV9 的同一根上，每向 \(d\ge\eta\Lambda/2\)，各自的副本使 \(J\ge\eta^5\Lambda^2/2\) 的条件概率至少为 \(\eta\)。给根后分向独立抽副本，二者同时成功的概率至少为 \(\eta^2\)。这里可以在最内框与最外框间各取固定正空档。若改用相邻切口、各方向内均匀权，记 \(\mathscr D_e\) 为给 \(E_e\) 后所有 \(B_a\) 的联合律对各自条件边缘积的密度。则在同一事件上
\[
 \sum_{\ell=1}^p\log\mathscr D_{t,\ell}\ge p(m-1)\log(\eta\Lambda/2),
 \qquad
 \sum_{j=1}^m\log\mathscr D_{x,j}\ge m(p-1)\log(\eta\Lambda/2).     \tag{FCV10}
\]
两行是不同给法的检验，不将相加结果解释成一个联合信息量。没有要求 \(m,p\) 跟着 \(\log W\) 变慢。

---

## 证明附录

### 一　分隔与重抽，外部保留到哪一层

在 \(t\) 向把 \(R_{a\ell}\) 简记为第 \(a\) 个框，\(x\) 向用 \(R_{ja}\)。令 \(O_b\) 为除第 \(b\) 个框严格内部变量外的**整场**。内部变量的两个端点都在闭框中，至少一个严格在内。触及这种边的基本面全部在闭框内，纯边界切向边已归墙。因而 \(E_e\subset O_b\)，\(O_b\) 含最外框，可读整个 \(K_*\)。记 \(P_e=P(\cdot\mid E_e),\ \rho_e=P_e^Y\)。由原面分解和两次塔式，
\[
 {\cal L}(B_a\mid O_b)={\cal L}(B_a\mid E_e,B_b),\qquad
 {\cal L}(Y\mid O_b,B_a)={\cal L}(Y\mid E_e,B_a).                \tag{FCV11}
\]
后者正是第 \(a\) 框的真内核。特别 \(a=1\) 且固定最内侧墙时，后者为 \(K_{11}\)。\(E_e\) 中的延长段只在外部。保留原外带及实得 \(B_b\)，在 \(B_a\) 上改抽 \(P_e^{B_a}\)，其余变量按给 \(O_b,B_a\) 的真桥补回。原本该抽 \(p_e(B_a\mid B_b)\)，故新律对真律的密度为 \(1/d_{e\alpha}\)。在新律中给 \(O_b\) 后 \(Y\) 的边缘恰为 \(\rho_e\)。于是
\[
 \boxed{\displaystyle
 E\left[\left.
     \frac{K_*(Y)}{\rho_e(Y)}\,\frac1{d_{e\alpha}}\right|O_b\right]=1 .}
 \tag{FCV12}
\]
这里 \(K_*\) 可换成由 \(O_b\) 选择的任意归一内室密度。即使 \(B_b\) 并非最外层，仍可在所有位置使用同一 \(K_*\)。本式对普通、\(\Sigma\) 和每个 \(P_i\) 都成立。

取最外一对侧墙时，重抽的横切口可包含与所有较内竖墙的交点，连这些交点的原边一起抽。与固定外带共用的边保留。经过交点的其余竖墙内段须补抽。若把每一条竖墙的旧读数也钉住，重抽就改变了条件，FCV12 不能沿用。给 \(O_b\) 直接做真热浴仍服从原律，那时也没有把 \(Y\) 从外部预测中分开。

沿法向按实坐标次序将外、内、内、外四张单切口写成 \(r,u,v,s\)。给 \(E_e\)，将其余原场积分。按法向一步分配基本面，切片内面任选相邻一段只计一次，得到严格正核 \(A(r,u),D(u,v),B(v,s),F(s,r)\)。\(A,B\) 是两条空档的传递核，\(D\) 在中间，\(F\) 含外部剩余积分。\(F\) 允许连通两端，故空间轴的回程也适用。核乘用中间切口的概率 Haar。各切口只变动未归 \(E_e\) 的原边，固定角上的共同边后，剩余端点空间为紧群的直积。每段由 \(N_p\) 张原面给出的权在 \([e^{-2\beta N_p},1]\) 中，积分后仍连续且有相同上下界。因此在该格每种交叉配对都合法，FCV1 的上确界可取到。此处无需随加细一致的正下界。写 \(Z_e\) 为四核相乘的积分，则
\[
 \begin{split}
 p_e(r,u,v,s)&=A(r,u)D(u,v)B(v,s)F(s,r)/Z_e,\\
 d_{e\alpha}&=\frac{Z_e A(r,u)B(v,s)}
                    {(ADB)(r,s)\,(BFA)(v,u)},\\
 J_{e\alpha}&=
 \frac{A(r,u)A(r',u')}{A(r,u')A(r',u)}
 \frac{B(v,s)B(v',s')}{B(v',s)B(v,s')}.
 \end{split}                                                     \tag{FCV13}
\]
第二行去掉了 \(D,F\) 在该点的值，仍含对它们的积分。第三行连这些积分也消掉了。给两根的外部和两份内块后，比较原配与整块对调，两道间隙各自用新两端重抽。原配对换配的积分权比正是 \(J_{e\alpha}\)，两种接法等先验时换配热浴票的概率为 \(1/(1+J_{e\alpha})\)。内外块与固定边的面各出现一次。没有强行保留桥中旧场，切口上乘任意单端正因子也不改变该比值。每个 \(\alpha\) 单独定义这种换配，不同时执行互相交叠的交换。


### 二　一次同时化及副本分位数

先核对最外的信息来源。对最外框律 \(Q_i^*=P_i^{\partial R_{mp}}\)，用 [FP12](../physical-polar189/README.md) 的无侧信息式，在两张框上试 \(\int\min(K(r,y),K(r',y))\,dy\)，其中 \(K\) 为最外框内核。把较小者按共同阈值展开，按 [NP29–31](../physical-perimeter190/README.md) 得
\[
 \begin{split}
 V_i&=\int dy\int_0^\infty
     \left[(Q_i^*-Q_{gi}^*)\{r:K(r,y)>l\}\right]^2 dl,\quad
      \sum_i a_i V_i\le C,\\
 2\,{\rm TV}(\sigma_i,\sigma_{gi})
    &\le\sqrt{2zV_i}+b_i(z)+b_{gi}(z),\qquad
 b_i(z)=P_i\{K_*(Y)>z\sigma_i(Y)\}.
 \end{split}                                                     \tag{FCV14}
\]
低段止于 \(z(\sigma_i+\sigma_{gi})(y)\)，以 Cauchy 支付。高段用两张正表。中心等变对整室和整框给 \(b_i=b_{gi}\)。此处无下标方向的 \(b_i\) 与 FCV2 的短带量不同。换到 \(\rho_T\) 用 [FXI5](../physical-incline191/README.md) 的整窗同号分开，\(\sum_i a_i P_i\{\rho_T(Y)>2\sigma_i(Y)\}\le C\)，故
\[
 \Pr_\Sigma\{K_*(Y)>b_\eta W\rho_T(Y)\}
             \ge\delta-C\sqrt{b_\eta}-C/W .                     \tag{FCV15}
\]
只用一个固定最外框。取 \(0<b_\eta\le1\) 使中间损失至多 \(\eta\)。

在每一方向，\(E_e\) 由外向内嵌套增加。最大外带记为 \(E_{\max}\)。有
\[
 E_{\Sigma^{E_{\max}}}{\rm TV}(\rho_{E_{\max}},\rho_T)=o(1).
 \tag{FCV16}
\]
沿 \(t\)，先以 [XD67](../physical-diagonal176/MULTI.md) 或 [NT7](../physical-transfer188/README.md) 在给号后将 \(T\) 与整段 \(I_m\) 分开。沿 \(x\) 取外部补弧与 \(Y\) 的支撑，两边有固定正隙，二者时间支撑都在短弧中，按 NC4、39 分开。再换回真实边缘及 \(\rho_T\)。沿 \(x\) 的切口对应外带是两条时间带，直接在给号后按 NT7 用固定正余隙分开 \(Y\) 与两带、\(T\)，给号时外带和 \(T\) 可合回真实联合。零宽墙可先加宽固定小量。NT7 的无权平方和与 \(\sum a_i^2\) 给 \(O(1/W)\)，NC4 的固定精度坏号只有常数个，降精度后即得 FCV16。更精确地，对这两种固定最大外带中任一种，
\[
 \sum_{\{i:\ E_{P_i}{\rm TV}(\rho_{E_{\max}},\sigma_i)>\xi\}}a_i
           \le C_\xi\quad(\xi>0).                               \tag{FCV17}
\]
因为 \(F_t\) 已是 \(E_{\max}\) 的函数，左边使用的行误差正是给号的联合到两边缘积的 TV。

把 \(Y\) 给 \(T\) 后另取一份独立 \(\rho_T\)，外带照真律给。在从外向内的每一步，真联合相对该参考的密度为 \(\rho_e(Y)/\rho_T(Y)\)。首次超过二的事件在本步可读，终步 TV 因此上控其总真概率的一半。结合 FCV15–16，记
\[
 G=\{K_*(Y)>2\Lambda\rho_T(Y),\quad
            \rho_e(Y)\le2\rho_T(Y)\ \text{对全部 }e\},\qquad
 \Sigma(G)\ge\delta-\eta-o(1).
 \tag{FCV18}
\]
FCV12 先给 \(O_b\) 再给 \(E_e\)，按 \(\alpha\) 加权，便有
\[
 E_\Sigma[{\bf1}_G D_e\mid E_e]\le1/\Lambda .                    \tag{FCV19}
\]
这一步没有将保留 \(E_e\) 的 \(p_e\) 换成未给它的条件律。按 \(e\) 加权再 Markov，\(G\) 内 FCV9 第一个上端失败至多 \(\eta\)。令 \(g_e=P_e(G)\)。在每向首次 \(g_e<2\eta\) 的事件上，真根同时落在 \(G\) 的概率至多 \(2\eta\)，因为该首次事件对当时的外带可测。两向总计再失 \(4\eta\)。所余事件记为 \(G_0\)。

固定 \(U\in G_0\) 和 \(e\)，取一根 \(U'\sim P_e\)。令
\(r_\alpha(i,o)=p_e(i,o)/(p_e(i)p_e(o))\)，此处 \(i,o\) 仅是内切口与外切口的值。分别把交叉项记作 \(r_\alpha(B_a,B'_b),r_\alpha(B'_a,B_b)\)。每一项对副本的期望都为一，纵使所有 \(\alpha\) 用**同一副本**也成立。FCV8 中 \(J^{-1}\) 是两份 \(d^{-1}\) 与这两个交叉项的乘积。在 \(\alpha,U'\) 的积上取四因子 Hölder，第一项用 \(D_e(U)\)，第二项用 FCV19，后两项放掉 \(G(U')\)，得
\[
 E_{P_e}\!\left[{\bf1}_{G(U')}
       \sum_\alpha w_{\alpha|e}J_{e\alpha}(U,U')^{-1/4}\right]
       \le (D_e(U)/\Lambda)^{1/4},\qquad
 \eta^4 Q_e(U)^4\le D_e(U)/\Lambda .                             \tag{FCV20}
\]
第二式用 \(g_e\ge2\eta\)，其中足有 \(\eta\) 的质量在分位点或更高。按 \(e\) 求和即证 FCV9。

FCV11 对任意切口子列都给从外向内的 Markov 链，联合密度对条件边缘积为该子列所有相邻 \(d\) 的乘积。FCV9 第一式分向、用几何平均不小于调和平均，得到 FCV10。对于任何在看完根后选的 \(e,\alpha\) 子集，总预定权为 \(q>0\)，其归一加权平均 \(\log d\) 同时至少 \(\log(q\eta\Lambda)\)。在某个 \(e\) 下若副本的 FCV20 内部和不超过 \(Q_e\)，则其任意条件权 \(q>0\) 的子集上，归一加权平均 \(\log J\) 同时至少 \(4\log(q/Q_e)\)。这类副本的条件概率至少 \(\eta\)。允许少数极差的单项，未断言所有裸格位置的最小值都有同一下端。

**不输入真号的上端。** 令 \(H=(\sum_e w_e Q_e^4)^{-1/2}\)，只需原场上的框、真桥、按 \(E_e\) 另抽的条件律及预定 \(\eta\)。选择 \(\eta=\delta/24\)。按 [FC18–19](../physical-cap190/README.md) 取实际四片 \(0,1/8,3/8,1/2\)，后两片再平移 \(h_0=1/8\) 反读，闭合缝在 \(7/8\)。两张扭转推前 \(\omega\) 皆用普通分母。\(\mathcal X\) 为普通调平迹，先在四片上取正部再投到 \(T\)，
\[
 \mathcal B=\frac{\mathcal X}{h_0}
       [(\omega_{r+h_0}-\omega_r)_+]_T\,P_T,\qquad
 W\le C_\delta\left(1+x+
   \min\{\mathcal B(H\ge x),\sqrt{X P(H\ge x)}\}\right)\quad(x\ge1).
 \tag{FCV21}
\]
确实 \(\|\mathcal B-\sum_i a_iP_i\|_{\rm var}\le C\)。若 \(x\le\eta^{5/2}\Lambda\)，充分大的 \(W\) 下 FCV9 给 \(\Sigma\{H\ge x\}\ge\delta/2\)。用非负性放到全部移动号，或者用 NT4 和 Cauchy，得到两项。反之由 \(x\) 直接支付。较小的 \(W\) 并入常数。粗网或细网均可，使用固定一对宏观切口时完全没有短时热谱输入。

### 三　侧墙的短段怎样控制两端传递

将严格正连续核视为相邻切口概率 Haar 间的积分核，FCV1 在有限原格上严格为正。若 \(M=M_1M_2\)，有
\[
 \kappa(M)\ge
 \frac{\kappa(M_1)+\kappa(M_2)}{1+\kappa(M_1)\kappa(M_2)},\qquad
 \kappa(M)\ge\frac{\sum_{l\in I}\kappa(M_l)}
                       {1+\sum_{l\in I}\kappa(M_l)}
 \quad(M=M_1\cdots M_s,\ I\subset[1,s]).                        \tag{FCV22}
\]
第二式对任意保留的若干段成立，段间仍乘回真实核。为自含起见，给第一式的标量证明。令 \(r=1/\kappa(M_1),s'=1/\kappa(M_2)\)。在中间边值上按 \(M_1(x',\cdot)M_2(\cdot,y')\) 归一。四角比为 \(E[UV]/(EU\,EV)\)，两变量由两段的端点比再分别除以各自下确界，故 \(1\le U\le r^2,\ 1\le V\le s'^2\)。若一项恒一，比为一。否则令 \(a,b\in[0,1]\) 分别是两项减一、除以量程后的均值。设 \(a\le b\)，交换两项覆盖反向。归一变量之积的均值不超过 \(a\)，故
\[
 \frac{E[UV]}{EU\,EV}
 \le 1+\frac{(r^2-1)(s'^2-1)a(1-b)}
               {(1+(r^2-1)a)(1+(s'^2-1)b)}
 \le \frac{(1+rs')^2}{(r+s')^2}.                                 \tag{FCV23}
\]
末步先把 \(b\) 降到 \(a\)，再用
\((1+(r^2-1)a)(1+(s'^2-1)a)-(r+s')^2a(1-a)=(1-(1+rs')a)^2\)。
于是得第一式。将第一式两边过 \(x\mapsto x/(1-x)\)，所得下端至少为两段各自的该值之和，故有第二式。有 \(\kappa=1\) 的因子时整乘积也取一。

现在固定 \(m=p=2\)，令 \(I_2,J_2\) 各自在两个端点向内移动相同的小正长度 \(h\) 得 \(I_1,J_1\)，仍为 \(Y\) 留固定余量。沿 \(t\) 取侧墙 \(J_2\) 的两端，\(d_t=|J_2|\)，沿 \(x\) 取 \(I_2\) 的两端，\(d_x=|I_2|\)。每向只看 \(\alpha=(1,2)\)，略去 \(e,\alpha\)。在 FCV13 中记 \(\gamma=\kappa(A)\kappa(B)\)，只依赖给定侧墙的两段。由 \(J\le\gamma^{-2}\)，给 \(E_e\) 抽独立两根，对两个交叉密度作 Cauchy，
\[
 (E_e\sqrt d)^2
   \le\gamma^{-1}E_e\sqrt{r(B_a,B_b')r(B_a',B_b)}
   \le\gamma^{-1},\qquad
 P_e\{d\ge L_0\}^2\le\frac1{\gamma L_0}.                         \tag{FCV24}
\]
这里 \(E_e\sqrt d\) 表按该外带的条件期望。由此也可在 FCV21 把 \(H\) 换成
\((\sum_e w_e(\sum_\alpha w_{\alpha|e}\sqrt{\gamma_{e\alpha}})^4)^{-1/2}\)，因为每个 \(J^{-1/4}\ge\sqrt\gamma\)。这一较弱事件只需两段侧墙上的实得边，余下端点取上确界。无需同时采两根。

**恢复逐号费用。** 由 FCV14、两端等变，越线号中 \(b_i(z)<3\delta/4\) 者满足 \(8z V_i>\delta^2\)，总权 \(O_\delta(z)\)。由 FCV17 对两向各去 \(O_\delta(1)\) 权，则每个余号都满足
\[
 P_i\{K_*(Y)>z\rho_e(Y)/2\}\ge\delta/2,\qquad
 P_i\{d\ge\delta z/16\}\ge\delta/4 .                              \tag{FCV25}
\]
第一式用 \(P_i\{\rho_e(Y)>2\sigma_i(Y)\}\le 2 E_{P_i}{\rm TV}(\rho_e,\sigma_i)\)。第二式把 FCV12 用在前一事件与 \(d<\delta z/16\) 的交上，所失至多 \(\delta/8\)。给 \(E_e\) 后仍为真实普通条件律。FCV24 给
\[
 P_i\{\kappa(A)\kappa(B)\le 1024/(\delta^3 z)\}\ge\delta/8 .
 \tag{FCV26}
\]
具体地在其补集上，\(P_e\{d\ge\delta z/16\}\le\delta/8\)。这一步免去对实际号选择独立两根时误把 \(E_e\) 也重抽的风险。

令 \(C_*=32\delta^{-3/2}\)，先取 \(\sqrt z\ge2C_*\)。在 FCV26 事件上两臂中至少一臂有 \(\kappa\le C_*/\sqrt z\)。沿这条臂分 \(3n\) 等段，取每三段的正中一段。任意 \(n\le N\) 的这 \(n\) 个子核在同一真实场上都有
\[
 \sum_{l=1}^n\kappa_l\le 2C_*/\sqrt z,\qquad
 \sum_{l=1}^n\min(1,\sqrt z\,\kappa_l)\le 2C_* .                 \tag{FCV27}
\]
用 FCV22 即得。这里每个 \(\kappa_l\) 只用在两面侧墙上截出的两条切向短带。将该段的法向端面权归左或归右，只改变端点乘子。段内每张触及活动变量的面都在该段内，若触及固定变量，则其值由两条侧墙或端点供给。故 FCV2 规定的两份记录确实足够。端面变量在取上确界时固定其与侧墙共用的角边。


### 四　两个方向都可用 \(n\asymp(\log W)^{1/3}\) 个短段

记单臂对应 \(2n\) 条实得短带按号的联合律为 \(\pi_i\)。对每个固定 \(\xi>0\) 和两向各两臂，都有
\[
 \#\{i:{\rm TV}(\pi_i,(\tau^\nu_{i,n})^{\otimes 2n})>\xi\}
       \le \exp(C_\xi n^3),\qquad n\le c(\log X)^{1/3}.           \tag{FCV28}
\]
以下各次分开都在同一有向号 \(F_t=i\) 下做。

1. 沿 \(t\) 走，固定的两个 \(x\) 值相隔正距。先按 NC4 在共同短时间弧内将两侧各自的整段记录分开，固定精度坏号数有常数上端。再对每一面用 NT7。每面有 \(O(n)\) 个时间分点，最短间距至少 \(c_h/n\)，保留各自的真桥。在比较律中 \(n\) 条短段独立。将其边缘改回真实边缘，TV 至多多付 \(n\) 倍联合误差。NT7 的平方 Hellinger 总和和 \({\rm TV}\le H\) 给 FCV28。
2. 沿 \(x\) 走，先按 NT7 或 XD67 把两张固定相隔的时间片分开。**每一张**单片只占零时间厚度。可在 NC36、41 取 \(w=g_0=c'_h/n\)，按 \(x\) 同时分出 \(n\) 条短带。\(\widehat\alpha\) 有与 \(n\) 无关的正下端。在任意 \(r\) 个号上误差平均至多 \(\exp(C n^3)r^{-\widehat\alpha}\)，故超线号数至多 \(\exp(C_\xi n^3)\)。若把两张时间片事先包成一条固定厚弧，这一步会损失指数。
3. 由 [XD9](../physical-diagonal176/CUTS.md)、SS12 和 NT4，每个合法偶移在正常号上将反读后的单段律换成同一个 \(\tau_{i,n}^\nu\)，所费无权 TV 和有常数上端。两面侧墙在同一个正坐标方向反读。共 \(2n\) 次改边缘，超线数仍可并入 FCV28。全部间距及 NC36 的 \(v\) 由取小 \(c\) 保证。这个比较没有先要求交叉墙报告独立。

对 \(1\le n\le N\) 及两臂两向取并，另失 \(O_\delta(\exp(C_\delta N^3))\) 权。对每个余号、每向，FCV26 至少有一臂使 FCV27 的第二个事件有 \(P_i\) 概率 \(\ge\delta/16\)。在 FCV28 取 \(\xi=\delta/32\)，换到积后至少 \(\delta/32\)。积律下各段取值于 \([0,1]\)，均值为 \(b^\nu_{i,n}(z)\)，故总和 \(S\) 的方差至多其均值 \(m_0=n b^\nu_{i,n}(z)\)。于是
\[
 (\delta/32)(m_0-2C_*)_+^2\le{\rm Var}(S)\le m_0,\qquad
 m_0\le\max(4C_*,128/\delta).
 \tag{FCV29}
\]
这给出 FCV3，其余 \(1\le z<4C_*^2\) 可用 \(4C_*^2\) 的结果和单调性。按 Markov 得 FCV4。\(n\) 个小段在真律下不曾被逐项当成独立。只有最后的有界小和事件换到积律。

### 五　只重抽一面，另一面给定

保持 FCV13 的四个端点记号。保留整个 \(O_b\)，其中含原 \(r,s,E_e\)。给 \(E_e,s\)，从 \(P(du\mid E_e,s)\) 重抽内切口的一面。按原 \(r\) 和新 \(u\) 填 \(A\) 段，按新 \(u\) 和原 \(s\) 填 \(DB\) 段，后者包括 \(v,Y\)。令
\[
 d^-=\frac{p_e(u\mid r,s)}{p_e(u\mid s)},\qquad
 \rho_{e,s}=P^{Y\mid E_e,s},\qquad
 E\!\left[\left.\frac{K_*(Y)}{\rho_{e,s}(Y)d^-}\right|O_b\right]=1 .
 \tag{FCV30}
\]
给 \(u,s,E_e\) 后 \(v\) 和中央室不再受 \(r\) 影响。确实 \(p_e(u\mid r,s)\) 正比于 \(A(r,u)(DB)(u,s)\)。给 \(O_b\) 后新律对真律的密度为 \(1/d^-\)，其 \(Y\) 边缘为 \(\int P_e(dy\mid u,s)P_e(du\mid s)=\rho_{e,s}(dy)\)。对两根共同保留 \(E_e,s\)，交叉比只剩 FCV13 第三行中的 \(A\) 项。也可先保留 \(E_e,r\) 得 \(B\) 项。

**旧端点的反查。** 在二态链 \(r,u,Y,v,s\) 上，初态均匀，每步留在原位的概率为 \(3/4\)。给 \(r=s=0\)，有 \(P(Y=0\mid r,s)=25/34\)，只给 \(s=0\) 时是 \(5/8\)。若抽新 \(u\) 却保留旧 \(v\)，两者为零的概率分别是 \(9/16,27/34\)，给这两个端点再抽 \(Y\) 得到的零概率为 \(437/680\)。这份错误新律下 \(K_*(Y)/\rho_{e,s}(Y)\) 的均值为 \(1457/1445>1\)。FCV30 需要连同 \(v\) 重填整段。

固定每向的一个保留端。若另将满足
\[
      P_i\{\rho_{e,s}(Y)>2b\sigma_i(Y)\}>\delta/4
        \quad\text{的号计入额外费用},\qquad b\ge1,                \tag{FCV31}
\]
则在 FCV2 中将 \(\sqrt z\) 改成 \(z\)，在 FCV3 中将左侧门槛改成 \(4096\delta^{-3}\)、右边的 \(z\) 改成 \(bz\)，再加两向 FCV31 的总权即可。证明用 FCV14 的 \(bz\) 门槛，FCV25 仍用 \(z\)，FCV24 改给 \(E_e,s\) 且只用 \(\gamma=\kappa(A)\)。所以一条指定臂便有 \(\kappa(A)\le 1024/(\delta^3 z)\) 的固定概率，FCV27–29 以 \(1024\delta^{-3}\) 代 \(C_*\) 即得。FCV31 中保留的端和两面侧墙会相交，FCV17 没有控制这一额外费用。

### 六　正热核的反查及有效门槛

取 \(q\ge2\) 个顶点的完全图在 \(t>0\) 时的热核。状态为 \(\mathbb Z/q\)，\(\Pi\) 为均匀投影，生成元 \(\Pi-I\) 给
\[
 P_\lambda=\lambda I+(1-\lambda)\Pi,\quad
 \lambda=e^{-t},\quad P_\lambda P_\mu=P_{\lambda\mu},\quad
 \kappa(P_\lambda)=\frac{1-\lambda}{1+(q-1)\lambda}.              \tag{FCV32}
\]
这是实对称正定热半群。最后一式取不同的两个对角元对两个非对角元即达到上确界。令 \(\varepsilon_q=q^{-q-3}\)，时间按 \(-\log\varepsilon_q\) 倍加速。每个固定 \(t>0\) 的普通迹 \(1+(q-1)\varepsilon_q^t\to1\)。单位一步的增量可分成两个独立热增量，参数 \(\varepsilon_q/\lambda,\lambda\)，其中 \(\varepsilon_q\le\lambda<1\)。侧带只报第一份增量。给侧带后按所报位移平移各时刻坐标，剩下核精确为 \(P_\lambda\)。这是同一热核的正分解，报告为路径上的标记，未假定每个固定标记的未搬运核自伴。

在均匀起点上取五段
\[
       r\longrightarrow u\longrightarrow y\longrightarrow z'
          \longrightarrow v\longrightarrow s,\qquad Y=(y,z').
 \tag{FCV33}
\]
中央一步不报，左右各两步可报。报出的臂取 \(\lambda=3/4\)，其余取 \(\varepsilon_q\) 且侧带为空。令报出的臂数为 \(f=1,2\)。给标记后 \(Y\) 的原坐标律仍为 \(q^{-1}P_{\varepsilon_q}(y,z')\)，因首点均匀、中央增量独立。给定标记，再给 \(r,s\) 时在搬运坐标中
\[
 \frac{P(Y\mid r,s,\text{标记})}{P(Y\mid\text{标记})}
 =\frac{q\,P_{\lambda_-^2}(r,y)P_{\lambda_+^2}(z',s)}
             {P_{\lambda_-^2\varepsilon_q\lambda_+^2}(r,s)} .
 \tag{FCV34}
\]
报出的臂上两次残余热都不刷新，概率至少 \((3/4)^4\)，此时 FCV34 及 FCV8 的 \(d\) 均为 \(\asymp q^f\)。再取同标记独立副本，同样不刷新且对应臂与第一根有不同端值，仍有固定正概率。各报出臂的交叉比为 \((1+3q)^2\)，未报出臂为 \(1+o(1)\)。所以 \(J\asymp(q^f)^2\)。两臂都报时 \(\kappa\asymp(q^f)^{-1/2}\)，只报一臂则那一臂 \(\kappa\asymp(q^f)^{-1}\)。这显示 FCV9 的平方和 FCV26 两臂取一的平方根量级。一般报出臂的精确门槛是 \(q\lambda/(1-\lambda)\) 是否有界，直接见 FCV32。此项界定端点最坏交叉比，若 \(\lambda\to0\)，不刷新事件本身可能趋零。

这个真热例没有 Wilson 的多向几何、指定中心及原史。它只反驳由未报侧带的正热谱直接推出给标记后小交叉比的推理。尤其不能将 \(q^f\) 当成真实的 \(W\)。

### 七　物理边界与复算

对照沿 [NP §九](../physical-perimeter190/README.md)、[FXI §8](../physical-incline191/README.md) 和原式 (29)、(54)–(60)。

* 紧 \(U(1)\) 每个固定物理盒先按 \(\beta=B_0\log(1/a_{\rm lat}), B_0>8\) 加细，保留磁分量。令 \(v_s=\coth(\pi s/32)\)，一色或三独立色 \(r=1,3\) 的 \(\limsup K(2)/\sqrt{K(1)K(3)}\le[4v_1v_3/(v_1+v_3)^2]^r<1\)，不满足 FCV5。
* 固定耦合三色 Maxwell 取空间 \((x,Y_1,Z_1)\)、热周 \(\rho x\)，逐形状连续化，保留整数电磁通量。去谐和首模 \(a_{\rm lat}E_\gamma=2\operatorname{arsinh}\sin(\pi a_{\rm lat}/x)\)。同比方盒 \(Y_1E_\gamma\to2\pi\)，反动量双模 \(4\pi<32\)。固定 \(Y_1,Z_1\) 仅延长 \(x\) 时热秩有界且 \(Y_1E_\gamma\to0\)。固定 \(Z_1\) 令 \(x=Y_1\to\infty\)，有 \(Y_1E_\gamma\to2\pi\)，通量因子按 \([x/(\rho Z_1)]^3\) 增长，三时比趋 \(64/27\)。
* 两味伴随 Dirac 形式两圈因子 \(2-40u\) 在 \(1/20\) 消失，不决定 Banks–Zaks 相。固定形状有限归零共形正热迹的热秩有限，两不同正热根 \(u,v\) 和重数 \(p,q\) 给三迹差 \(pquv(u-v)^2>0\)。热 \(\mathcal N=4\) 的平坦方向、正迹和换轴反周期自旋结构另核，周期超迹不能代替。积掉物质后须重查原面分解。
* 固定 \(Z_c=1/T_c\) 的解禁闭三维 Ising 临界几何有 \(Z_c/u_k\to0\)，固定裸热层数给 \(N_\tau a_{\rm lat}\to0\)。两者均离开同比形状。
* \(\beta\asymp\log L\) 时 \(4\sin^2(\pi/L)\ll1/\beta\)，物理平方单位还要乘 \(a_{\rm lat}^{-2}\)。\(k=\pi/2\) 双模的 \(8\sin^2(k/2)=4\) 不控制最低模。保留原同参两根、整色保和、共同 Gram、辅助扩散与热时间的区别、\(d\chi\)、有序色括号和全部混合项。本文的 \(\kappa\)、条件票和图热参数没有物理质量单位。

在项目根或本目录分别执行

~~~sh
python3 -IB math_tools/handoffs/2026-12-15/physical-cavity192/check.py --lean
python3 -IB check.py --lean
~~~

[check.py](check.py) 仅用标准库，逐面核对四维切口，含两格间隔和过周期缝的布局。正核表、双面与单面重抽、交换、共同外部、条件分位数、核乘及图热均用整数或有理数。四次根向上取有理包络，恰能表示时保留等号。物理超越函数仅作浮点核对。[Audit.lean](Audit.lean) 由 Lean 4.32.0 和只读 Mathlib 单线程检查 65 条有限和及标量引理，含重抽预测归一、FCV23 末步、FCV24 双根平均和 FCV30 旧端点反查，警告作错，逐项核公理。原面条件积分、上游谱论、条件测度和限序仍由正文与所引条目承担。复算不写项目文件，没有生产样本。未证固定双厚室的越线权一致有界、全部移动权有界、普通 S1 无界支退出、单尺度 32 或指定相物理正隙。

