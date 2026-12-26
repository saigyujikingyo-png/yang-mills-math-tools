# 第 192 轮狄拉克　双厚室的中心方向、实环区传递与有限读数

2026-12-18 初稿，2026-12-20 复核。式号 DD。接[共同输入](../physical-stride168/INPUT.md)、[原行双窗平方 FP12–14](../physical-polar189/README.md)、[真边分隔 WR4–8](../physical-window189/RIM.md)、[两段差 FC18–22](../physical-cap190/README.md) 及[同根反查 DM5–16、45](../physical-mesh191/README.md)。

## 短报告

四维普通 \(SU(2)\) Wilson 方圆。内室在 \(t,x\) 两向各有固定正宽，绕满 \(y,z\)，在给外面两张片的真号 \(i,gi\) 后有整室 TV \(d_i\)。中心作用 \(C=C_g\) 在室上至少翻一条绕向。\(a_i\) 是一次变号的真实权，\(W=\sum_{d_i\ge\delta}a_i\)，\(0<\delta\le1\) 固定。下列三个检验都允许固定的双厚室，沿用短时间包络及一条空间开口。

**一枚方向位怎样穿过所有闭框。** 取从内室边界到固定外框的 \(m+1\) 张嵌套闭框，允许 \(m\asymp L\)。每框只给点规和 \(C\) 的轨道，另留一枚在共同满测集上逐场计算、遇 \(C\) 必反号的位 \(\Theta_j\)。对第 \(j\) 个环区，将两个框的代表按同向和反向钉住，用两份真实内部配分函数算
\[
             F_j=\log(Z_j^+/Z_j^-),\qquad
             R=\prod_{j=1}^m|\tanh(F_j/2)|.
\]
每个号都有 \(d_i\le E_{P_i}R\)。若 \(d_i\ge\delta\)，则以至少 \(\delta/2\) 的原行概率，**同一根**满足
\[
 \sum_{j=1}^m e^{-|F_j|}\le\tfrac12\log(2/\delta),
 \qquad \Theta_{j-1}\Theta_j=\operatorname{sgn} F_j\quad(1\le j\le m).
\]
因此给外框一位后，按相邻框的中性记录同时译回所有实际方向位，成功率至少为 \(d_i\)。差 \(Z_j^+-Z_j^-\) 中每项存活的奇表示支撑都含贯通的半整数表示面，跨 \(h\) 格至少占 \(Lh\) 张基本面。这里只数支撑，不假设各项同号。

**在普通原律上看多少条中心奇通道。** 令 \(T_j^-\) 为从内框函数到相邻外框的普通条件期望，限于点规不变、\(C\) 奇的空间。两侧用各自的普通原边缘定 \(L^2\)。它是环区真实转移，包含角上的公共边。若 \(W\) 足够大，存在 \(r\ge c_\delta W\)，使
\[
 \begin{split}
 s_r(T_m^-\cdots T_1^-)&\ge c_\delta\sqrt{W/X},\\
 \sum_{j=1}^m\sum_{k=1}^r-\log s_k(T_j^-)^2
       &\le r\log(C_\delta X/W).
 \end{split}
\]
这里 \(s_k\) 是按降序的奇异值。还可把内端同一批 \(r\) 维逐层送过去，第二式对每步在所送子空间上的奇异值仍成立。若 \(m/\log(X/W)\to\infty\)，则除 \(o(m)\) 个环区外，每层都有至少 \(r/2\) 个平方留存率为 \(1-o(1)\) 的方向。对跨越**固定正物理宽**的整个环区，改用 FC18 的四片真差筛选后，一次往返在奇空间的迹至少 \(c_\delta W\)。同根还要兼有大的奇密度和上面的方向刚度。筛选及两个转移检验都可不输入号名。

**中性读数可确定地分箱。** 在单框的 \(V\) 个点上，按 \(2\times2\times2\) 小块选树和两个局部圈，固定共轭标架。共报 \(6V\) 个各 \(K\) 档的实坐标、\(O(V)\) 个局部离散符号，另报三枚周期位。整理三位后，只有一枚遇 \(C\) 反号。这个分解使用 \(SU(2)\) 的非交换共轭及剩余中心。任意整组框合计 \(n\) 根边时，同一解码核在每个正先验行下恢复原框**分布**的 TV 误差至多 \(24\sqrt{\beta n}/K\)。只取内框便足以将完整双厚室的判别损失压到 \(o(1)\)，可取 \(K/\sqrt{\beta L^3}\to\infty\)。全组只交中性表和最外一位时，译回全部真方向的成功率至少 \(d_i-192\sqrt{\beta n}/K\)，解码时也不用 \(i\)。数据来自各框自身，没有横跨环区的校验位。

[DM15、45](../physical-mesh191/README.md) 的保真反例仍成立。这里把中心号在完整闭框间的传递单独量出，得到了必要的真积分和谱下端。未证明它们与四维普通 S1 无界支矛盾。有严格正隙的一轴模型也能同时达到方向数及往返迹的量级。下文把要检验的上端、反例和物理单位逐项列出。

---

## 证明附录一　几何和逐场的方向

正边独立概率 Haar 为底，反边取逆，\(\Re\) 是基本表示半迹，正向面计一次。给定相、同一裸历史及提取、共同四体积减法，保留完整 Gauss 迹、动量、通量和整数重数。\(u_\ell=2^\ell u_0\)，用 \(u_\ell(4,8,32)\) 上真空首根归零的 \(K_\ell\)。四边 \(La_{\rm lat}=16u_\ell\)，\(8\mid L\)，一周计一，沿[普通 S1 及 UV 口径](../physical-string190/README.md)
\[
 P(dU)=Z^{-1}e^{-\beta S}\,dU,\quad S=\sum_p(1-\Re U_p),\quad
 X=\frac{K_\ell(1)^2}{K_\ell(2)}\to\infty,\quad
 X\left(\frac{K_\ell(1)K_\ell(3)}{K_\ell(2)^2}-1\right)=O(1),
 \quad\beta\to\infty,\quad\beta=O(\log L).                     \tag{DD1}
\]
每个有限物理前缀先定布局、精度及分母，取充分晚参考外盒的相容细格，按原序加细、扩盒，最后增物理层。只在固定余隙上调用上游热估计。新增的逐格剖分、实际框和分箱全在有限格上做。未把 \(X\) 当成任取的裸格函数。

用 \(T=(Z_0,Z_{1/8})\) 两片上的[等变真号 \(F_t\)](../physical-sheet186/ORBITS.md)。\(P_i=P(\cdot\mid F_t=i)\)，\(p_i=P(F_t=i)\)。\(R_j=I_j\times J_j\times\mathbb T_y\times\mathbb T_z\) 严格嵌套，\(D_j\) 是四侧的全部切向原边，\(Y\) 是 \(R_0\) 中的全部原边，计两个端点。\(R_m\) 放在 \((0,1/8)\) 内一段宽 \(<1/16\) 的弧中，\(x\) 留固定正开口。\(R_0,R_m\) 之间四侧均留固定正宽，层间每一侧至少一格。取同一 \(y\) 或 \(z\) 截口，或同时翻两者。\(g_x\) 的截口放在开口。只翻 \(x\) 时 \(d_i=0\)。记
\[
 \begin{gathered}
 C_*P_i=P_{gi},\quad d_i={\rm TV}(P_i^Y,P_{gi}^Y),\quad
 a_i=a_{ig}{\bf1}_{gi\ne i}=a_{gi},\quad
 \sum a_i^2\le C_a,\quad W=\sum_{d_i\ge\delta}a_i .              \tag{DD2}
 \end{gathered}
\]
TV 取事件上确界。按 [SS15–17](../physical-sheet186/JUMP.md)、[SS21、27](../physical-sheet186/RATES.md)，移动号上 \(a_i=\mathcal X\mu_g\{N_g=1,A_0=i\}\)，其中 \(\mathcal X=\operatorname{Tr}W_1=X+O(1)\) 是调平普通迹，\(\mu_g\) 以普通圆配分作分母。\(A_0\) 是重复窗号，\(F_t\) 是本室外两片号，两者沿用同一两端函数。固定号上 \(a_i=0\)，不计 SS21 的对角项。只在正先验行上取条件律。若 \(p_i=0\)，该两端函数取 \(i\) 的集合为两片 Haar 零集，扭转圆下每个小段端点律也对这一底绝对连续。于是 \(A_0=i\) 为零测且 \(a_i=0\)。由 [NT4](../physical-transfer188/README.md)，\(p_i<c/X\) 的号连搭档共 \(O(1)\) 个，所占权至多 \(O(1)\)，且 \(W\le C\sqrt X\)。

框上点规商为紧可测空间。取一条目标绕向直圈的半迹符号作 \(\Theta_j\)，也可用附录四给出的周期位。零半迹可在零测例外另作规定。令 \(N_j\) 为模点规及 \(C\) 的轨道。给 \(N_j,\Theta_j\) 即给有向点规商。因为两截口之差是顶点中心规变，这个位对同方向的每个截口都在同一根上反号。各框顶点互不相交，点规可分别平均。给定 \(F_t\) 不破坏这个平均。

若一张面接触严格内点，它全部在闭矩形内。角上取共同边一次。故给 \(D_j\) 后内外独立，\(Y\) 比 \(D_0\) 多出的内边按公共核生成。于是
\[
 d_i={\rm TV}(P_i^{D_0},P_{gi}^{D_0}),\qquad
 D_m\longrightarrow D_{m-1}\longrightarrow\cdots\longrightarrow D_0
                                                               \tag{DD3}
\]
在 \(P_i\) 及任何只由 \(T\) 改权的原律下，都是同一组向内转移。矩形四角处，端点都在边界且沿边界的原边归框。每条边长均超过两格，不存在跨过拐角的一步弦。

给 \(N_j,N_{j-1}\) 都选正代表，负代表由同一个 \(C\) 生成。闭环区同时钉住两框，按原作用积分其它边。每张面只计一次，纯框面的归属可预定，它们在两种钉法下同值。只受点规代表改变的积分可用自由边换元还原。把整个环区同时翻转也保面权，故按外、内位排列的四个正配分为
\[
 \begin{pmatrix}Z_j^+&Z_j^-\\ Z_j^-&Z_j^+\end{pmatrix},
 \qquad Z_j^\pm>0 .
\]
底 Haar 在给定各中性轨道后给两位等权，各框独立。更内部分积分只依赖 \(N_{j-1}\)。将各位改写成 \(\Theta_m\) 及 \(\xi_j=\Theta_{j-1}\Theta_j\) 是双射。给全部 \(\boldsymbol N=(N_0,\ldots,N_m)\) 后，外方向及各增量条件独立，外方向的条件律只看 \(N_m\)，且
\[
 \begin{split}
 F_j&=\log(Z_j^+/Z_j^-),\qquad
 b_j=E(\xi_j\mid\boldsymbol N)
     =\frac{Z_j^+-Z_j^-}{Z_j^++Z_j^-}=\tanh(F_j/2),\\
 R&=\prod_j|b_j|,\qquad
 d_i=E_{P_i}|E_{P_i}(\Theta_0\mid N_0)|
     \le E_{P_i}\left[|E_{P_i}(\Theta_m\mid N_m)| R\right]
     \le E_{P_i}R .                                             \tag{DD4}
 \end{split}
\]
具体地，若外权为 \(H_i(\Theta_m,N_m)\)，条件表的分母是 \((H_i(+,N_m)+H_i(-,N_m))\prod_j (Z_j^++Z_j^-)\)，分子为外权乘 \(\prod_j Z_j^{\xi_j}\)，上标只选两种钉法。\(P_i\) 与 \(P_{gi}\) 在 \(N_0\) 上同律，给 \(N_0\) 后交换两位，故 TV 等于 DD4 中内端偏差绝对值的均值。这里未把实得内外框在给号后当成独立。若一框重选正方向，两侧相应的 \(F_j\) 和增量一起换向。

对 \(0<s<\delta\)，因 \(-\log|\tanh(F/2)|\ge2e^{-|F|}\)，以及选各增量众数的联合成功率为 \(\prod_j\frac{1+|b_j|}{2}\ge R\)，得
\[
 P_i\left\{\xi_j=\operatorname{sgn}F_j\ \forall j,\quad
          2\sum_j e^{-|F_j|}\le\log(1/s)\right\}
       \ge E_{P_i}[R{\bf1}_{R\ge s}]\ge d_i-s.                 \tag{DD5}
\]
零值的众数预定，\(R\ge s\) 上用不到。标量式取 \(u=e^{-|F|}\)，积分 \(2/(1-u^2)\ge2\) 即得。比如 \(s=\delta/2\)，在这同一事件上 \(|F_j|\le (1-\gamma)\log m\) 的层至多 \(\tfrac12\log(2/\delta)m^{1-\gamma}\)，\(0<\gamma<1\)。只用给出的最外一位和相邻两轨道即可递推。没有断言不读方向位能预测绝对中心。

### 奇项必须跨多少面

在环区按每面
\[
 e^{\beta\Re U_p}=\cosh(\beta\Re U_p)+\sinh(\beta\Re U_p)
                 =\sum_{n\ge0}\frac{\beta^n}{n!}(\Re U_p)^n     \tag{DD6}
\]
展开，略去两边相同的逐面常数。记 \(\chi_k\) 为自旋 \(k/2\) 的字符，\(\Re U=\chi_1(U)/2\)。由 \(\chi_1\chi_k=\chi_{k+1}+\chi_{k-1}\)（\(\chi_{-1}=0\)，也可在对角元上乘有限几何和），\((\Re U)^n\) 的展开系数非负，只出现 \(k\equiv n\bmod 2\)。用 \(|\chi_k(U)|\le k+1=\chi_k(1)\) 求和，每一幂的绝对上端是一，每面的总上端为 \(e^\beta\)。故逐个有限格可逐项积分。记 \(S_1\) 为选了奇次的面，等价于自旋在 \(\frac12+\mathbb Z_{\ge0}\) 的面。

每根自由边可在自身 Haar 积分中单独翻转，故非零积分要求 \(S_1\) 在该边的关联数为偶。按共边相连分解 \(S_1\) 后，各分量在每根自由边仍满足这个要求。模二链的边界再取边界为零，两框又无公共顶点，所以每个分量在两框上分别给闭链。内框负代表只把相应项乘以 \((-1)^{g_y n_y+g_z n_z}\)，其中 \(n_y,n_z\) 是全体内框闭链与两向截口的模二交数。故同时翻两向时两次奇交会抵消，只有总交数奇的项进入差 \(Z_j^+-Z_j^-\)。

取内框总交数奇的一个分量，再选所翻而交数奇的一轴，设为 \(y\)。任一 \(y\) 截口 \(c\) 的交数相同，因两截口之差为余边界。在矩形提升中取格距 \(d(t,x)=\max\{\operatorname{dist}(t,I_{j-1}),\operatorname{dist}(x,J_{j-1})\}\)，\(h\) 为四侧外移格数的最小值。\(d\) 每步最多变一，转角也如此。对 \(0\le r<h\)，将该分量边界与位于截口 \(c\) 而 \(d\le r\) 的 \(y\) 边相交。结果为一。按面重算，只有一根 \(y\) 边在 \(d=r\)、另一根在 \(d=r+1\) 的面可贡献。因此每个 \((c,r)\) 至少有一面，彼此不同。对整个环区取同一截口则内外总交数为零，这一分量确实到达外框。于是
\[
              \#S_1\ \ge\ Lh .                                 \tag{DD7}
\]
该限制适用于积分后尚存的每个奇项，不能由此把一项的衰减当成整张表的面积律。面上的矩阵仍按原序相乘。

## 证明附录二　普通环区上的奇异值和同一批方向

所有算子暂用**普通** \(P\) 的边缘。写 \(\rho_j=P^{D_j}\)，\(T_j f=E_P[f(D_{j-1})\mid D_j]\)，\(T_j^-\) 是它在中心奇空间的限制。算子对易于 \(C\)，各范数不超过一。按 DD4，在奇函数 \(\Theta_{j-1}f(N_{j-1})\) 上正是
\[
 T_j^-:\ f\longmapsto
       \int b_j(N_j,n) f(n)\,P(dN_{j-1}=dn\mid N_j).           \tag{DD8}
\]
给定层上用概率的 \(L^2\)，算子保留符号。内外两套点规独立，原边核只在点规不变部分有非零奇异值。各层有限格密度正且有界，故是紧算子。\(K^-=T_m^-\cdots T_1^-\) 在偶空间补零。

下面用 [FP12–14](../physical-polar189/README.md) 两处。写 \(\eta_{ij}=(P_i^{D_j}-P_{gi}^{D_j})/2\)，以 \(\|\cdot\|_{\rm var}\) 记变差质量，取固定 \(C_0\ge1\) 足够大。有
\[
 \begin{split}
 G_j&=\sum_i a_i\,\eta_{ij}\otimes\eta_{ij},\qquad
               \|G_j\|_{\rm var}\le C_0,\\
 q_{ij}&=dP_i^{D_j}/d\rho_j,\qquad
 \int \max_i a_i d_i^2 q_{ij}\,d\rho_j\le C_0 .                  \tag{DD9}
 \end{split}
\]
第一式可将最外时间包络整张记录的平方投影，因而常数与网格无关。第二式把单个 \(D_j\) 用作侧信息，取 \(D_0\) 作两份短窗。先取三个完整外包络，时间各宽 \(<1/16\)，可分别平移到相隔 \(1/4\) 的位置，空间共用固定开口。按 [SS12](../physical-sheet186/JUMP.md) 和 NT4 将 FP12 的基准片对改回 \(T\)，无权行差和为 \(O(1)\)。平移整段也只按段付费。随后投影到所需框，故费用与内部分层数无关。对每号取 \(f_i=\operatorname{sgn}(d\eta_{i0}/d\rho_0)\)，有 \(\int f_i\,d\eta_{i0}=d_i\)。按侧信息 \(d\) 选使 \(a_i d_i^2q_{ij}(d)\) 最大的号 \(i(d)\)，用同一个 \(f_{i(d)}\otimes f_{i(d)}\) 测两窗。各号积分成非负平方后才可只留所选号。这里用的是 FP12 中给号后另取的乘积行，原位置即便 \(j=0\) 也未把一根实得框当成独立副本。

设 \(S\) 是剔除小先验后的越线集，\(w=\sum_S a_i=W-O(1)>0\)，\(\pi_i=a_i/w\)。先给输出端另选一张概率
\[
 \lambda=\frac{\rho_0+C_0^{-1}|G_0|_1}{1+C_0^{-1}\|G_0\|_{\rm var}},
 \qquad B:L^2(\lambda)\to\ell^2(S),\quad
 (Bf)_i=\sqrt{\pi_i}\int f\,d\eta_{i0}.                          \tag{DD10}
\]
\(|G_0|_1\) 是取变差后再投到第一坐标。于是 \(\rho_0\le2\lambda\)，且
\[
                 \|B\|_{\rm HS}^2\ge\delta^2,\qquad
                 \|B\|^2\le2C_0/w.                             \tag{DD11}
\]
第一式由每行的 \(L^2\) 范数不小于一范数。第二式对实函数先补全所有号的平方，再用 \(|f(x)f(y)|\le(f(x)^2+f(y)^2)/2\) 及 \(G_0\) 对称。只在这个二次型上补回批外号，不要求取变差后仍可逐项减权。

令 \(J:L^2(\lambda)\to L^2(\rho_0)\) 为读同一函数，\(\|J\|\le\sqrt2\)。在第 \(j\) 层置 \((A_jf)_i=\sqrt{\pi_i}\int f\,dP_i^{D_j}\)。由 \(p_i\ge c/X\)、\(\sum_i p_i q_{ij}=1\) 和 DD9，
\[
 \begin{split}
 B&=A_m K^- J,\qquad
 \|A_j\|_{\rm HS}^2
   =\frac1w\int\sum_S a_i q_{ij}^2\,d\rho_j
   \le\frac{C X}{\delta^2 w}.                                   \tag{DD12}
 \end{split}
\]
等式用 DD3 及对合推前。最后一步在每点用 \(\max_S(a_i q_{ij})\sum_S q_{ij}\)。若丢掉侧信息的后验预算，右端会失去分母 \(w\)。

取 \(r=\lfloor\delta^2 w/(4C_0)\rfloor\)，大 \(W\) 时 \(r\ge c_\delta W\)。任一秩 \(<r\) 的近似 \(B'\) 都有 \(\|B-B'\|_{\rm HS}^2\ge\delta^2/2\)，只要左乘到其像的正交补，丢掉的平方至多 \(r\|B\|^2\)。把 \(K^-\) 截到前 \(r-1\) 项代入 DD12，得
\[
 \delta^2/2\le2\|A_m\|_{\rm HS}^2 s_r(K^-)^2,\qquad
               s_r(K^-)^2\ge c_\delta W/X .                     \tag{DD13}
\]
这里不需要给原根加任何筛选权。若 \(s_k(K^-)^2\le A e^{-\gamma k^\nu}\) 且三个常数均为正且统一，则已经有 \(W=O_\delta(1+(\log X)^{1/\nu})\)。这个例子中的谱上端尚无原律证明。

取 \(K^-\) 前 \(r\) 个右奇异向量之张成 \(E_0\)，依次置 \(E_j=T_j^- E_{j-1}\)，各维数仍为 \(r\)。以 \(s_{jk}'\) 表限制 \(E_{j-1}\to E_j\) 的奇异值，在这批空间的正交基中取行列式绝对值相乘，得
\[
 \begin{split}
 \prod_j\prod_{k=1}^r s_{jk}'&=\prod_{k=1}^r s_k(K^-),\\
 0\le\sum_{j=1}^m\sum_{k=1}^r-\log s_k(T_j^-)^2
     &\le\sum_{j=1}^m\sum_{k=1}^r-\log(s_{jk}')^2
       \le r\log(C_\delta X/W).                                 \tag{DD14}
 \end{split}
\]
这里用了奇异值的极小极大原理，限制到子空间后的第 \(k\) 个奇异值不超过原值。于是对任意 \(0<\epsilon<1\)，除 \(\epsilon m\) 层外，至少半数方向在本步的平方留存不低于
\(\exp[-2\log(C_\delta X/W)/(\epsilon m)]\)。在 \(m/\log(X/W)\to\infty\) 时取 \(\epsilon=\sqrt{\log(C_\delta X/W)/m}\)。这是同一列子空间逐层推进，各层所选的最优正交基可以改变。

## 证明附录三　一次真实往返在中心奇空间的迹及同根刚度

先给可不用原号表的底测度。按 [FC18–21](../physical-cap190/README.md)，留片 \(0,1/8,3/8,1/2\)，后两片一起后移 \(1/8\) 并反读，闭合缝置 \(7/8\)。两份扭转推前 \(\omega_{1/4},\omega_{3/8}\) 都以普通配分作分母。取 \(\lambda_T=8\mathcal X[(\omega_{3/8}-\omega_{1/4})_+]_T\)，按普通桥补根得 \(\mathcal B=\lambda_T P(\cdot\mid T)\)。正部在投影之前取，只投前两片会丢掉后两片上的符号。定义
\[
 \begin{gathered}
 d(T)={\rm TV}(P^Y_T,C_*P^Y_T),\qquad
 G={\bf1}_{d(T)\ge\delta/2},\qquad
 M=\mathcal B(G),\qquad Q=G\mathcal B/M,\\
 w_i=a_i E_{P_i}G,\qquad
 M\ge W-C_\delta,\quad
 \sum_i w_i=M+O(1),\quad
 \sum_i w_i d_i\ge(\delta/2)M-C_\delta,\\
 \left\|M Q^{R_m}-\sum_i w_iP_i^{R_m}\right\|_{\rm var}\le C .
                                                                  \tag{DD15}
 \end{gathered}
\]
\(P_T=P(\cdot\mid T)\)。中行由 FC20、21 及 \(\sum_i a_iE_{P_i}|d_i-d(T)|\le C\) 得到。末行先用 FC18 的原两片比较，再按 [XD67](../physical-diagonal176/MULTI.md) 对给号的两片及 \(R_m\) 用固定余隙分离，付无权行误差和 \(O(1)\)。四片两种摆法分别对同时中心翻转不变，\(d(CT)=d(T)\)，所以 \(Q\) 中心不变。\(M=0\) 时直接有 \(W\le C_\delta\)，以下涉及 \(Q\) 的式子只在 \(M>0\) 时使用。

写 \(\mu=Q^{D_m},\ \nu=Q^{D_0}\)，令 \(k(d,y)\) 是给 \(D_m=d\) 后 \(D_0\) 内核对 \(\nu\) 的密度。此处 \(y\) 指内框值。置
\[
 k^-=\tfrac12(k(d,y)-k(d,Cy)),\qquad k^+=\tfrac12(k(d,y)+k(d,Cy)),
 \quad H_\Lambda=\{|k^-|>\Lambda\},\quad b_\Lambda=\int_{H_\Lambda}|k^-|\,d\mu\,d\nu .
                                                                  \tag{DD16}
\]
这里 \(\Lambda>0\) 为截断值。若 DD3 从外到内的核对内框 Haar 的密度为 \(p(y\mid d)\)，则 \(k(d,y)=p(y\mid d)/\int p(y\mid d')\,d\mu(d')\)。分母是**筛选后的内框边缘密度**。有限格原作用的正上下界使此分母严格正，核有界，常数可随格变化。因而 \(\int k(d,y)\,d\nu(y)=\int k(d,y)\,d\mu(d)=1\)，两式各对余下一元成立。由中心不变性 \(k(Cd,y)=k(d,Cy)\)，故 \(k^-\) 对两端分别奇，每行每列的一范数均不超过一。令 \(k_s=k^-{\bf1}_{H_\Lambda^c}\)。在 DD9 的外框平方表上使用共同有界测试 \(\int k_s(d,y)k_s(d',y)d\nu(y)\)，其模至多 \(\Lambda\)。由于 \(k_s\) 对外框为奇，平方非负，得
\[
      \sum_i w_i\left\|\int k_s(d,\cdot)\,P_i^{D_m}(dd)
                       \right\|_{L^2(\nu)}^2\le C_0 \Lambda.           \tag{DD17}
\]
又 \(\int k^-(d,\cdot)P_i^{D_m}(dd)=d\eta_{i0}/d\nu\)。截去部分先取行一范数，以不超过一的外框函数用 DD15。故
\[
   \tfrac{\delta}{2}M-C_\delta
       \le\sqrt{C_0 \Lambda(M+C)}+M b_\Lambda+C .                           \tag{DD18}
\]
取 \(\Lambda=c_\delta M\) 且 \(c_\delta\) 足够小，\(M\) 足够大时 \(b_\Lambda\ge\delta/4\)。与 [NP28–32](../physical-perimeter190/README.md) 的全密度检验不同，这里先把所有中心偶的涨落从核中减掉。

令 \(\mathsf K:L^2(\nu)\to L^2(\mu)\) 为该条件期望，\(\mathsf C f(y)=f(Cy)\)。普通闭合与翻动一次内框闭合给
\[
 \boxed{\quad
 \tfrac12\{\operatorname{Tr}(\mathsf K^*\mathsf K)
          -\operatorname{Tr}(\mathsf C\mathsf K^*\mathsf K)\}
 =\|\mathsf K^-\|_{\rm HS}^2
 =\int (k^-)^2\,d\mu\,d\nu
 \ \ge \Lambda b_\Lambda\ge c'_\delta M .\quad}                             \tag{DD19}
\]
这是用外框真边缘反向条件化的一次往返。未把它当成周期物理热迹。给 \(M\le C_\delta\) 留常数，有 \(W\le C_\delta(1+\|\mathsf K^-\|_{\rm HS}^2)\)。只要右侧迹差一致有界就足够。若核算不用四片差，DD17 也可对 \(\nu=P^{D_0}\) 逐字使用。在正常越线集上取 \(\Lambda=c_\delta w\)，则 \(\sum_S a_i E_i\ell\ge\delta w/2\)，其中 \(\ell(d)=\int_{H_\Lambda}|k^-|d\nu\le1\)。用 DD2、NT4 及 Cauchy 得
\[
      c_\delta w^2\le X E_P\ell^2\le X E_P\ell,\qquad
      W\le C_\delta\left(1+(X\|K^-\|_{\rm HS}^2)^{1/3}\right).  \tag{DD20}
\]
此处 \(E_i\) 指 \(P_i\) 下期望，\(K^-\) 是 DD13 的普通算子。两种上端不能互换。

**分母反查。** 在四状态表 \(i,j=0,1,2,3\) 上取 \(Ci=i+2\bmod4\)，向内转移 \(P_{ij}=(1+4{\bf1}_{i=j}+{\bf1}_{i\equiv j\bmod2})/10\)。普通底均匀，改取 \(\mu=(1,3,1,3)/8\) 后，\(\nu=\mu P=(7,13,7,13)/40\)。用 \(\nu_j\) 作分母，\(\sum_{ij}\mu_i(P_{ij}-P_{i,Cj})^2/(4\nu_j)=136/455\)，与真实反向条件核算出的 DD19 左端相等。若仍除以 \(1/4\)，误得 \(8/25\)。还有一个投影次序反查，差表两行为 \((1,-1),(-3,3)\)，先取正部再投到行得 \((1,3)\)，顺序交换则为零。两表只检查有限代数。

**同一根上检验。** 在 \(Q\) 下，给两端中性轨道，端位积的条件均值正是 \(k^-/k^+\) 在两正代表处的值。再给中间轨道则是 \(\prod b_j\)。由于 \(H_\Lambda\) 对每端都中性，
\[
 E_Q[{\bf1}_{H_\Lambda} R]\ge b_\Lambda,\qquad
 Q\{H_\Lambda,\ R\ge\delta/8,\ \xi_j=\operatorname{sgn}F_j\ \forall j\}
                  \ge\delta/8 .                                \tag{DD21}
\]
故奇核的大值和 DD5 的刚度在同一份原桥试验里出现。即使两端的中性轨道本身携带大量短程信息，它们也不能单独支付 DD19。

**有符号近似要多少项。** DD19 的大迹可能受少量尖峰支配。DD18 还给出更稳定的要求。若用有符号可积分的 \(r\) 项乘积和 \(F(d,y)\) 逼近 \(k^-(d,y)\)，记总一范误差为 \(e\)。则
\[
                 b_\Lambda\le e+r/\Lambda .                    \tag{DD21a}
\]
因此即使允许 \(e\le\delta/8\)，对 \(\Lambda=c_\delta M\) 仍需 \(r\ge c''_\delta M\)。特别，若在任一中间框把 DD8 的一段换成秩 \(r\) 的有符号算子，左右仍用真核，也必须支付这笔秩或误差。这项比较只针对翻转差，任意精确的中心偶部分可另外免费给出。

证明沿 [SH20–21](../physical-shield191/README.md)，此处把概率行改成奇行的绝对值。因 \(|k^-|\le k^+\)，每行每列的一范数都不超过一。\(H_\Lambda\) 的两向截面质量分别至多 \(1/\Lambda\)。在 \(F\) 的行空间内取单位一范数的最大绝对行列式基 \(v_l\)。逐行除以本行一范数，所有系数模至多一。于是
\(\xi_d=\int_{(H_\Lambda)_d}|F(d,y)|d\nu/\int|F(d,y)|d\nu\)
不超过各 \(|v_l|\) 在该截面的质量和，零行置零。反向截面给 \(\int\xi_d\,d\mu\le r/\Lambda\)。以 \({\bf1}_{H_\Lambda}-\xi_d\) 测 \(|k^-|-|F|\)，后者的 \(|F|\) 部分积分为零，前者补回至多 \(r/\Lambda\)，即证。近似秩的要求不从 DD19 单独推出。

**任意阶往返。** 以 \(Q\) 的层边缘定义 \(\mathsf T_j^-\)，按 DD3、8 组成 \(\mathsf K^-\)。任取 \(1\le p\le m\) 个不同层 \(J\)，记 \(B_j(p)=\operatorname{Tr}[((\mathsf T_j^-)^*\mathsf T_j^-)^p]\)，星指伴随。则
\[
         \prod_{j\in J} B_j(p)^{1/p}
                \ \ge\ \|\mathsf K^-\|_{\rm HS}^2 .            \tag{DD22}
\]
其余层只用收缩。具体可对每个秩 \(r\) 用 DD14 的体积证明，给各层前 \(r\) 大奇异值之积，取对数得到各前缀和上端。故平方和也受逐项乘积的平方和控制。确实对数序列 \(x\) 递减时，\(\sum(x_k-t)_+\) 是前缀和减项数乘 \(t\) 的最大值，乘 \(4e^{2t}\) 后从负无穷积到正无穷即得 \(\sum e^{2x_k}\)。零奇异值按极限。最后用数列 Hölder 即证。因此至多 \(p-1\) 层会有 \(B_j(p)<c'_\delta M\)。不能只从大迹断言固定数量的奇异值接近一，DD14 另用了逐号输入。

## 证明附录四　两个局部圈、一枚带电位及统一分箱误差

### 1　逐场的有限记录

一张框的图是长方形周边环 \(a\) 与 \(y,z\) 两环的乘积。边按图正向读，周边逆向原边取逆。内在三环的长度均为偶。\(V\) 个顶点，\(E=3V\) 根边，分成 \(B=V/8\) 个不交的 \(2\times2\times2\) 顶点块。所选 \(y,z\) 截口均在块间。块内以坐标最小点为根，取一棵树，先连根的三个邻点，再各连一个两步顶点，最后连最远点。取两根非树边，使其基本路分别是两个不同的根面。

以树规将各块树边化成一。用块根处的同时共轭，把两只根圈摆成
\[
    (\cos\alpha+\mathbf i\sin\alpha,
      \cos\gamma+(\mathbf i\cos\psi+\mathbf j\sin\psi)\sin\gamma),
                 \qquad \alpha,\gamma,\psi\in(0,\pi).          \tag{DD23}
\]
约定根圈按其非树边正向绕。设两圈虚部为 \(v,w\)。\(\alpha,\gamma\) 各为群元的极角，\(\psi=\operatorname{atan2}(|v\times w|,v\cdot w)\) 是**两虚部的相对角**。两虚部不平行时，由 \(v\)、\(w\) 在 \(v^\perp\) 上的投影及它们的叉积定唯一有向标架。点规的剩余自由度是每块一个中心号。底 Haar 下两圈独立，例外为零测，每个正先验行亦然。在锚圈退化的例外上，统一报特殊中性符号并置 \(\Theta=0\)，使中性不变和方向反号对每根都成立。二元译码在共同不变的满测集合上使用。若中心像和自身点规等价，就不存在处处严格反号的二元点规不变量。

其它非树边包括所有跨块边。记其定框四元数为 \(q_e\)。取最大绝对坐标编号 \(a_e\)，并列取最早。记该坐标符号 \(s_e\)，其余三个坐标除以所选坐标，得 \(x_e\in[-1,1]^3\)。于是
\[
 q_e=s_e\frac{(1,x_e)_{a_e}}{\sqrt{1+|x_e|^2}},\qquad
              3B+3(E-V+B-2B)=3(E-V)=6V.                        \tag{DD24}
\]
下标表示把一放回相应位置。树边及两根锚边令 \(s_e=1\)，不另编码。换根标架的二重提升或作任意原点规变，\(s\) 只乘块中心号的顶点差。给 \(a_e\) 和各实坐标，并给每张框内基本面的四符号积。另沿 \(a,y,z\) 三条预定基圈给符号积。两表的符号若给出同值，则其商沿每个方格的积为一，按方格交换相邻异向步、删来回步，在整数覆盖上可沿路径积分得到顶点符号。三个周期积为一使它下降到框，树边使它在块上常值。故这些数据已恢复点规商。余下三枚周期位在所选 \(C\) 下至少一枚反号。取一枚反号位为 \(\Theta\)，其余若反号则先乘 \(\Theta\)，所得两位均中性。除三个周期位外，所有读数只需有界格径。换 \(C\) 的截口只是作点规变。

把每个实坐标在对应区间等分为 \(K\) 档。编号、符号积均不改。保留方向位的整表记 \(\mathcal U_K\)，只取中性部分记 \(\mathcal N_K\)。这是确定性的逐场标签，\(\mathcal N_K(CU)=\mathcal N_K(U),\ \Theta(CU)=-\Theta(U)\)。总字表对数至多 \(6V\log K+O(V)\)。这只是一个上端，没有声称所有保住中心行距的编码都需要这么多字。

### 2　无需除以锚圈夹角的精度估计

任取上述若干框的联合 \(D\)，有 \(n\) 根边。给 \(\mathcal U_K\) 后以原积 Haar 在本箱条件重建，核记 \(S_K\)。框可只取一张。每个 \(P_i^D\) 绝对连续，密度记 \(p\)。有
\[
 \boxed{\quad
 {\rm TV}(P_i^D,P_i^D S_K)\le
    \epsilon_n:=\min(1,24\sqrt{\beta n}/K),\qquad
 0\le d_i-{\rm TV}(P_i^{\mathcal U_K(D_0)},P_{gi}^{\mathcal U_K(D_0)})
                     \le 2\epsilon_{|D_0|} .\quad}              \tag{DD25}
\]
第二式只取内框，用 DD3 及收缩。原场的精确中性轨道恢复与这一格上的有限字近似具有不同的量词。

先算密度的梯度。每根框边都避开读 \(F_t\) 的两整片。对该单边在全场积分分部，再用条件平均的 Jensen 取边缘，有
\[
 \int|\nabla_e\sqrt p|^2\,dU_D
  \le\frac{\beta^2}{4} E_{P_i}|\nabla_e S|^2
  =\frac\beta4 E_{P_i}\Delta_e S\le\frac92\beta .               \tag{DD26}
\]
单位三球上的线性坐标拉普拉斯为其负三倍，六面给 \(\Delta_e S=3\sum_{p\ni e}\Re U_p\)。这是给号后的逐边积分，未以先验概率放大。

在底 Haar 下先固定块树。树规保留其余边为积 Haar。两只独立三球点的极角各有密度 \(2\sin^2\alpha/\pi\)、\(2\sin^2\gamma/\pi\)，虚部方向是独立均匀二球点，故 \(\cos\psi\) 在 \([-1,1]\) 均匀。摆正后的三角密度为 \(2\sin^2\alpha\sin^2\gamma\sin\psi/\pi^2\)，其余边仍为独立 Haar。DD24 的每个三维箱底密度正比于 \((1+|x|^2)^{-2}\)，在平底上最大最小比不超过十六。未给的符号选择只差块中心，密度 \(p\) 逐点相同。故给整表后，计算 \(\sqrt p\) 的箱内方差可在任选一份相容符号表上用上述积坐标。

长度 \(a\) 的区间上取单峰概率密度 \(v\)。有
\[
 {\rm Var}_v f
 \le a\int |f'(t)|^2
        \left(\int_{x<t<y}v(x)v(y)\,dx\,dy\right)dt
 \le a^2\int |f'|^2v.                                          \tag{DD27}
\]
首式沿段用 Cauchy，末式在峰左用左积分不超过 \(a v(t)\)，峰右用右积分。三角各用该式，三维箱先用均匀积律再比密度，常数至多 \(16(2/K)^2\)。按独立坐标逐次条件化张量化，取总常数 \(64/K^2\)。

关键在导数方向。已摆正的锚圈直接在 DD23 中变角，其余已定框的群元保持原值。两根锚边上的三个参数方向的 Gram 矩阵是 \(\operatorname{diag}(1,1,\sin^2\gamma)\)，特别是 \(\psi\) 方向只付 \(\sin\gamma\) 的长度。DD24 对 \(x\) 的微分范数至多一。因此对点规不变密度，箱内平方导数和只需按各非树边的原球梯度付费。取任何点规代表，后者的模不变。没有在未定框的场上对几乎平行的两虚部做求逆微分。故
\[
 \int{\rm Var}(\sqrt p\mid\mathcal U_K)\,dU_D
        \le\frac{64}{K^2}\frac{9\beta n}{2},
 \qquad
 \int(\sqrt p-\sqrt{S_K p})^2\,dU_D
        \le2\int{\rm Var}(\sqrt p\mid\mathcal U_K)\,dU_D .     \tag{DD28}
\]
第二式将每箱中 \(E\sqrt p\) 与 \(\sqrt{Ep}\) 比较。TV 不超过未除二的平方根密度距离，得到 DD25。锚圈不对易的满测性只用于算积分，常数没有依赖最小夹角。

### 3　只用一次最外方向，预测整串真实增量

取 \(D=(D_0,\ldots,D_m)\)。在轨道坐标中，DD25 的重建将每个 \(N_j\) 在中性箱内按底 Haar 重取，保留方向。底 Haar 的方向在给轨道后公平，故新轨道只用中性箱。令
\[
 {\cal L}(\boldsymbol N)=\bigotimes_j
         {\rm Bern}_{\pm}\bigl((1+b_j)/2\bigr),\qquad
 \widehat{\cal L}(u)=\int{\cal L}(\boldsymbol n)\,
          d\Lambda(\boldsymbol n\mid \mathcal N_K=u),           \tag{DD29}
\]
\(\Lambda\) 为框积 Haar 的轨道底，正负伯努利参数是正号概率。DD4 给原增量的真条件律。取 \(\widehat{\cal L}\) 的整串众数，固定次序破并列。这份预定表不依赖号。

具体误差如下。写 \(L_i(u)=P_i(\boldsymbol\xi\in\cdot\mid u)\)。在原联合律与 \(S_K\) 重建律间先投到 \((\boldsymbol N,\boldsymbol\xi)\)，其条件律分别为 \({\cal L}(\boldsymbol N),L_i(u)\)。改一遍轨道边缘再用 DD25，有
\[
 E_{P_i}{\rm TV}({\cal L},L_i)\le2\epsilon_n,\qquad
 E_{P_i S_K}{\rm TV}({\cal L},L_i)\le2\epsilon_n,\qquad
 E_{P_i}{\rm TV}({\cal L},\widehat{\cal L})\le4\epsilon_n.       \tag{DD30}
\]
末式对第二项按箱用凸性。众数决策的成功率损失至多两倍 TV。给最外一位，递推译回其余各方向。于是
\[
    P_i\{\widehat\Theta_j=\Theta_j\ \forall j\}
                       \ge E_{P_i} R-8\epsilon_n
                       \ge d_i-8\epsilon_n .                    \tag{DD31}
\]
同理在 DD5 的附加事件 \(R\ge s\) 上仍保住 \(d_i-s-8\epsilon_n\) 的成功质量。这里传的是框的逐场方向，与识别 \(F_t\) 本身分开。DD29 可以很大，未给高效算法。

### 4　连谱测试也可只用有限标签

普通 \(P\) 下在每张框上将 \(\Pi_j\) 定为给完整 \(\mathcal U_K(D_j)\) 的条件期望。它与 \(C\) 对易。由 DD23–24，同一满测集内同箱的两份框可在点规代表中逐边相距 \(\le C/K\)。每根涉及六面，\(F_t\) 不读框边。用相同的其余场作积分比较，一个框的 \(P_i\) 和 \(P\) 原边缘密度在任一正质量箱内各自相差的比值至多 \(\exp(C\beta |D_j|/K)\)。这里用点规不变性先选代表。给
\(n_*=\max_j |D_j|\)，\(\zeta=\exp(C\beta n_*/K)-1\)，放大绝对常数以覆盖两个密度，DD12 给
\[
 \|A_j(I-\Pi_j)\|_{\rm HS}
      \le\zeta\|A_j\|_{\rm HS}\le \zeta\sqrt{C X/(\delta^2 w)} . \tag{DD32}
\]
这是 \(q_{ij}\) 与本箱条件均值的相对误差。令
\(\widetilde K^-=\Pi_m T_m^-\Pi_{m-1}\cdots\Pi_1 T_1^-\Pi_0\)。
从右到左逐次在精确乘积中加入投影。左段仍有 \(A_m T_m^-\cdots T_{j+1}^-=A_j(I-C)/2\)，空段直接用 \(A_m\)，右段范数至多一。故
\[
 \|B-A_m\widetilde K^- J\|_{\rm HS}
     \le (m+1)\zeta\sqrt{2C X/(\delta^2 w)} .                   \tag{DD33}
\]
取 \(K\ge C_\delta(m+1)\beta n_*\sqrt X\)，大 \(W\) 时右端小于 \(\delta/4\)。在 DD13 的残差范数下端中扣掉它，DD13–14 对这串有限条件矩阵仍成立，常数稍改。每步只需相邻两张有限记录的普通联合律。这里按算子插入投影，没有断言原始有限记录本身构成马尔可夫链。

## 证明附录五　反查和限序

**保真与读漏。** 去掉 \(\Theta\) 的整张中性记录，在 \(P_i,P_{gi}\) 两行完全同律。给任一确切奇绕圈位 \(A\) 及额外中性位 \(A\Theta\)，逐根又有 \(\Theta=A(A\Theta)\)。在同一张框上，\(A\) 可来自与周期位定义不同的绕圈。附录四的联合精度上端允许这种恢复。附录一只给框间原面权，未给横跨环区的附加位。若给这类乘积，DD4 的条件独立可能立刻消失。对固定正隙的多个室，[NC4、30](../physical-corridor189/README.md) 只把给号的联合律换成各室条件边缘积，不能将相交框的两对墙依此拆开。

**带正隙的高斯反查。** 标准正态底的实转移 \(X'=r X+\sqrt{1-r^2}\,Z\)，\(Z\) 独立标准正态，\(r=e^{-\mu t},\mu>0\)。取 \(C:x\mapsto-x\)，外号为最外端符号，方向也取符号。则
\[
       F=\frac{2r |X X'|}{1-r^2},\qquad
       d=\frac2\pi\arcsin(e^{-\mu t_{\rm total}})>0 .           \tag{DD34}
\]
第一式由同反向密度相除。第二式因给内端后的最佳测试为内端符号，两端正态是平面各向同性正态的两个投影，方向夹角为 \(\arccos(e^{-\mu t_{\rm total}})\)。固定总长细分仍满足 DD5。转移对生成函数 \(e^{zX-z^2/2}\) 的作用是 \(z\mapsto rz\)。比较系数，得到次数 \(k\) 的 Hermite 根 \(r^k\)。完备性也可将与全部多项式正交的平方可积函数乘正态底，所得有限测度的整 Laplace 变换各阶导数在零点消失，故 Fourier 变换为零。真实隙为 \(\mu\)。独立 \(N\) 份同时反号便有 \(N\) 条一次奇方向，热表 \((1-e^{-\mu t})^{-N}\) 不满足 DD1 的无界平坦条件。局部强方向预测、大重数或短距离的近一留存单独都不能判定质量。此对照不实现原非阿贝尔点规和磁缝。

**许多方向仍容许正隙。** 再把 [NP46](../physical-perimeter190/README.md) 的字符行放到有严格正核的整串层上。取 \(N=2^k,\ x\in\mathbf F_2^k,\ \theta=\pm1\)，中心翻 \(\theta\)，均匀底 \(u\)。号为 \((j,\sigma,c)\)，其中 \(j\in\mathbf F_2^k,\ \sigma=\pm1,\ 1\le c\le N\)，各先验 \(1/(2N^2)\)，各权 \(1/(2N)\)。给号后取外框密度及向内核
\[
 \frac{dP_{j,\sigma,c}}{du}=1+\sigma a\theta(-1)^{j\cdot x},
 \qquad T_t=e^{-\mu t}I+(1-e^{-\mu t}){\bf1}\otimes u,
 \qquad 0<a<1,\quad \mu>0.                                      \tag{DD35}
\]
\(T_t\) 满足半群律，全体非常数方向的隙都是 \(\mu\)。总长 \(t\) 固定时 \(d_i=a e^{-\mu t}\)，门槛低于它便有 \(W=N,\sum_i a_i^2=1/2\)。每个内框奇部有 \(N\) 个奇异值 \(e^{-\mu t}\)（这里 \(t\) 取该段时长），一次往返在奇空间的迹是 \(Ne^{-2\mu t}\)。外端 DD9 的 \(G_m\) 对 \(u\otimes u\) 的密度为 \(Na^2\theta\theta'{\bf1}_{x=x'}\)，变差质量恰为 \(a^2\)。把整串层另取一次给号后的独立读数作 FP12 侧信息，因两符号的差平方相同，侧信息两行平均正好为普通串律。故这份带侧信息的平方预算也成立。给任一既定层可从外框按共同核生成，故该层的无侧信息预算仍成立。这一表同时实现 DD13 的秩量级和 DD19 的迹量级。它没有四轴面分隔、真一次权来源或 DD1 的热迹，不能用其号数冒充 \(X\)。

**物理标尺。** 沿 [NC42 及其前后](../physical-corridor189/README.md)、[FC §7](../physical-cap190/README.md)、[NT §7.3](../physical-transfer188/README.md)。

* 紧致 \(U(1)\) 的连续平坦位移保面。逐个固定物理盒先取 \(\beta=B_0\log(1/a_{\rm lat}),\ B_0>8\) 的连续极限，保留磁分量。写 \(v_s=\coth(\pi s/32)\)。一色及三独立色 \(q=1,3\) 的 \(\limsup K(2)/\sqrt{K(1)K(3)}\le[4v_1v_3/(v_1+v_3)^2]^q<1\)。两只圈不能在阿贝尔群里固定 DD23 的非交换标架。
* 三色自由 Maxwell 固定耦合，保留整数电磁通量。空间 \((x,Y,Z)\)，热周 \(\varrho x\)，每个形状先连续化。去谐纵模 \(a_{\rm lat}E_\gamma=2\operatorname{arsinh}\sin(\pi a_{\rm lat}/x)\)。同比方盒 \(YE_\gamma\to2\pi,\ 4\pi<32\)。固定 \(Y,Z\) 拉长 \(x\) 时热秩有界且 \(YE_\gamma\to0\)。固定 \(Z\) 而 \(x=Y\to\infty\) 时 \(YE_\gamma\to2\pi\)，通量因子按 \([x/(\varrho Z)]^3\) 增长，三时比趋 \(64/27\)。长盒的高预测率不能代回方盒。
* 两味伴随 Dirac 形式两圈因子 \(2-40u\) 在 \(1/20\) 为零，不判定 Banks–Zaks 相。固定形状若有尺度不变且有限的归零共形热表，热秩有界。两不同正根 \(u,v\) 和重数 \(p,q\) 对三迹差贡献 \(pquv(u-v)^2\)。热 \(\mathcal N=4\) 的平坦方向、迹的有限性及换轴反周期自旋结构须另验，周期超迹不能代入正热比较。积掉物质后的 DLR 与 DD26 也需另证。
* 固定解禁闭厚度 \(Z_c=1/T_c\) 的三维 Ising 临界几何有 \(Z_c/u_\ell\to0\)。固定裸热层数则 \(N_\tau a_{\rm lat}\to0\)。都离开了本题四向同比序列。UV 下 \(4\sin^2(\pi/L)\ll1/\beta\)。\(k=\pi/2\) 正余弦对的逐点平方和与最低模对一样，\(8\sin^2(k/2)=4\) 不能给最低模正下端。DD14 的层数和 DD19 的往返次数都没有热时间单位。
* 保留[原式 (29)、(54)–(60)](../physical-stride168/INPUT.md) 的同参两根、整色逐对保和、共同 Gram、两种时间、乘子导数、有序色括号和全部混合项。本稿没有构造 [SH31](../physical-shield191/README.md) 所需的廉价横竖独立摘要。DD25 在整框上作商，允许角区合用。未证无界支退出、\(D_g=O(1)\)、单尺度 32 或指定相物理正隙。

## 复算

在项目根和本目录分别运行

~~~sh
python3 -IB math_tools/handoffs/2026-12-15/physical-detour192/check.py --lean
python3 -IB check.py --lean
~~~

[check.py](check.py) 用 Python、NumPy 及上游所用的 SciPy 检验矩形角边与跨层面、单截口和双截口的四元数标架、相对角、有限格奇面、方向后验、奇核谱与有限读数，另复用 [DPL](../physical-pulse186/check.py) 的物理对照。字符幂的 Laurent 系数、模二链、\(Q_8\) 条带及分母反查用精确算术。有限群只核代数。超越函数、球面和实矩阵部分是数值反查。无生产链。[Audit.lean](Audit.lean) 用 Lean 4.32.0 及只读 Mathlib 缓存，逐条核公理，警告作错。仅形式化 56 条有限和与标量步骤，其中跨层计数以不同面选取的单射为前提。原条件积分、点规商、谱论和上游热表及限序由正文与所引材料承担。
