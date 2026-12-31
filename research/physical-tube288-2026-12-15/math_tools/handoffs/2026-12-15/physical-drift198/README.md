# 第 198 轮　短段的两层条件热流与普通圆的三步回读

2026-12-20。狄拉克路，式号 DDR。接 [LK4–14](../physical-link197/README.md)、[本轮输入](../physical-collar198/INPUT.md)、[DBD16–21、33–36](../physical-band196/README.md) 与 [DEC61–68](../physical-echo197/README.md)。

**结果。** 一段原片 \(G\) 与小圈 \(B\) 之间只钉薄墙上伸出的两截 \(R\)。沿这个间隙排 \(n\) 个格步。每步取相邻两层原边和中间连接键，在给 \(R\) 后这两层的真实边缘上作单位系数可逆扩散。用相对于平衡律的热核。若 \(U=\log W\) 发散，则除指数小的环境概率，每个 \(20\log(2L)\le s\le n/4\) 满足

\[
 \#\{j: E_{x\mid R,H}\log p^{(j)}_s(x,x)<D-2\}<4s,
 \qquad n\asymp aL,\quad D=t/5\asymp U^2 .                 \tag{DDR1}
\]

这里 \(a\) 是小圈与缺段的物理间距量级，可取固定小常数，\(H\) 是可选的同号开口记录。按主控的整批布局，\(k\) 处一起只读这两层，右边仍为 \(4s\)，门槛中改用 \(D=kt/5\)。可在更大的原场上扩散而只验这两层，或只验逐面的两条路径的一个四元数线性组合。实际检测无需高斯变量。时间 \(s=\alpha n\) 时，低于门槛的位置比例小于 \(4\alpha\)，没有检验矩阵分解常数，也没有 \(\log L\) 的分母。

* 下端是**条件平均对数**。同一根上有 DDR29 的高概率版，须按真实桥作条件平均。也有一项直接只测原场的整带下端，见 DDR33。
* 关键是 DDR17 的矩阵不等式。对整组正交函数付一次谱熵。然后在径向传递中按任意势重权，用正交化后的平方长度损失支付扩散能量。选势为局部回读的条件对数，使重权后两端的平方积分至多 \(1+o(1)\)。这一步将热迹换成平均对数，避免由极罕见点的大对角独自支付费用。
* 输出与 DEC67 的下游字母不同。若坚持用远端 \(B\) 直接作冷却后的输出，§7 给出两类单位系数可逆扩散反例。在两层上可早至 \(o(n)\) 失效，在整带上可早至 \(o(n^2)\) 失效。反例检验一般的分隔、局部 Hessian 与信息输入，未实现四维 Wilson 原律。

**普通圆的另一条结果。** §8 直接用 FN32b 的原几何，完全不要求可辨号。若有正峰，单处相邻双片的单位系数热流须有至少 \((1-\eta)K_N\) 个点规不变的低根，计数阈值为 \(C_\eta T/N\)。把带宽改成 \(T^2\) 个裸步，首片报告与冷却 \(N\) 后的首片报告在实际联合下必须以趋一概率支付 \(cT\) 的对数费用，见 DDR55、62。更短的三步带冷却同样的时长，原限内首片轨道平均回读对数至少为 \(\log K_N-o(1)\)，这条有限盒比较无需正峰，见 DDR70。首片压缩根数及实际冷却配对的有界判别见 DDR72–74。\(T\) 是原圈一边的物理长度参数，\(N\) 是时间格步数。

## 1　原提取与单段的独核

沿[原输入](../physical-stride168/INPUT.md)的普通 S1 无界支，同一裸历史、指定相、共同四体积减法，保留 Gauss 全热迹、整数重数、动量和通量。四维基本表示 \(SU(2)\)，正边概率 Haar，反向取逆，\(\Re\) 取半迹，正面各一次。\(u_m=2^m u_0\)，\(K_m\) 为空间 \(u_m(4,8,32)\) 上首根归零全迹，工作方圆 \(La_{\rm lat}=16u_m\)，周长计一。
\[
 P(dU)\propto e^{\beta \sum_p\Re U_p}\prod_e dU_e,\qquad
 X=K_m(1)^2/K_m(2)\longrightarrow\infty,\qquad
 X\{K_m(1)K_m(3)/K_m(2)^2-1\}=O(1).                        \tag{DDR2}
\]
先固定有限物理前缀的精度、整数、布局和正余量，再取足够晚外盒、足够细的相容偶格，先加细扩盒再增长物理层。可取 \(8\mid L, L\ge X^4\)，\(\beta\to\infty, \beta=O(\log L)\)。平移及物理分点留取整余量，格内逐步拆原面。

取 [RC1–4](../physical-recurrence196/README.md) 的外两片硬号 \(I=F_t(Z_0,Z_{1/8})\)、平坦空间中心 \(g\)、固定双厚内室 \(Y_0\) 和固定 \(\delta>0\)。内室在 \(0<t_{\rm coord}<1/8\)，绕满 \(y,z\)，时间和 \(x\) 宽各小于 \(1/16\)。先按 RC2 删去低先验号与伙伴及常数个例外。真实一次变号权 \(a_i=a_{gi}\ge0\)，固定号置零，\(\sum a_i^2\le C\)。令
\[
 \begin{gathered}
 P_i=P(\cdot\mid I=i),\quad S_\delta=\{i:\operatorname{TV}(P_i^{Y_0},P_{gi}^{Y_0})\ge\delta\},
 \quad W=\sum_{S_\delta}a_i\to\infty,\quad U=\log W,\quad W\le C\sqrt X,\\
 \pi_i=a_i{\bf1}_{S_\delta}/W,\quad \Sigma=\sum_i\pi_i P_i,\quad
 r=\lfloor\kappa U\rfloor,\quad t=\delta rU/1024,\quad
 H_*U^{-1/3}\le v\le a\le a_0 .
 \end{gathered}                                               \tag{DDR3}
\]
TV 取事件上确界，\(\kappa,a_0\) 充分小，\(H_*\) 充分大。先按 \(\pi\) 抽一个号，给号后主根与至多 \(r-1\) 份独立开口记录 \(H\) 各按真行取。每份在宽严格小于 \(1/8\) 的时间窗，沿 \(x\) 留固定正宽开口。以下不把抽到的号交给热流或预测。常数 \(C,c>0\) 可以改变。

### 1.1　四段换单段

在 [CL3–9](../physical-collar198/README.md) 的布局中，原大框 \(d=50a,h=30a\)，短端为 \(A\)，中央截面为 \(V\)。两臂半径 \(25a\) 处的两时间墙上删去长度 \(10v\) 的四段 \(\mathbf G=(G_l)_{l=1}^4\)，含一端在该段的片内边。其余周界 \(C\) 包含 \(A\)。各段向外扩展 \(b\in[a,2a]\) 形成矩形圈 \(B_l\)，绕满 \(y,z\)，只读切向原边。在原时间墙上从段到圈各有左右两截，合记 \(R_l\subset C\)。共边归 \(R_l\)。用同一空间方向平移，不反行其中两段。小圈只钉 \(R_l\) 和 \(B_l\)，内部其它边按原作用积分。

核对 LK5 的平方。给号、\(H\)、中心余墙和 \(V\) 后，条件独立抽两份剩余框。若两次各自的对数分子减对数预测均小于 \(t\)，相加知两个交叉差至少一个也小于 \(t\)。对称及 Jensen 给低率平方至多两倍交叉低率。第二框只读外弧，按 LK6 用给号后中心与外弧的真信息密度上尾，把外弧换成最后一份开口记录。不能先给整墙。用 LK4 的共同真预测及一次 Bayes，有
\[
 \frac{p(V\mid\mathbf G,C,H)}{p(V\mid C,H)}
   =\frac{p(\mathbf G\mid V,C,H)}{p(\mathbf G\mid C,H)}
   \ge e^t
 \quad\text{除去 }Ce^{-cU}.                                  \tag{DDR4}
\]
这里及下文 \(p\) 取含 \(H\) 的真实混合律。再给四圈，DLR 使 \(\mathbf G\) 的条件核恰为 \(\prod_l k_l\)，其中 \(k_l=P(G_l\mid R_l,B_l)\)。保留共用的 \(H\)，给 \(R_l,H\) 的同一共同预测平移为 \(q_l\)。将 DDR4 右侧分数分别在分子加给四圈、在分母改用 \(\prod q_l\)，每次密度负尾只付 \(e^{-U}\)。因此
\[
 \Pr\left\{\sum_l\log(k_l/q_l)<t-2U\right\}\le Ce^{-cU}.
                                                                    \tag{DDR5}
\]
在未固定整条 \(C\) 的边缘上，给号后按 RC28 分开这四个含残段的矩形。两行包络可各取时间宽 \(6a\)，行内两矩形的空间隙至少 \(30a\)。整个开口只影响 LK4 中 \(v\) 处的估计。RC28 的行间和行内比较分别付至多 \(Ce^{C/a^3}/W\) 与 \(Ce^{C/a^3}W^{-\eta}\)，\(\eta>0\) 固定。按该处的原移位估计把四者移回同一个标准位置，选大 \(H_*\) 后合计指数小。给号后 \(H\) 独立于主根，可以原样保留。写 \(e(i,H)\) 为标准单段在给 \(i,H\) 下低于 \(t/5\) 的概率。因 \(4t/5<t-2U\)，
\[
        (E e)^4\le E e^4\le Ce^{-cU},\qquad
 \Pr\{\log[k(G)/q(G\mid R,H)]<t/5\}\le Ce^{-cU}.              \tag{DDR6}
\]
四次方所用的是给同一号及同一份 \(H\) 的四个条件副本。只知四项和很大且可交换并不够。

### 1.2　端点信息和旧的距离估计

标准单段取 \(q=p(G\mid R,H)\)，记 \(\omega=(R,H)\)。也可按 CL14–16 同时放 \(k\asymp a^{-2}\) 个分隔的圈，\(H\) 至多 \(r/4\) 份，\(\omega\) 给全部残段及 \(H\)。此时 \(G,B\) 分别合读这 \(k\) 段与圈。给圈以后各段的真核为积。给圈以前把 \(p(G\mid\omega)\) 按固定次序分解，所读其它圈的资料可按 RC28 一次换为给号独立记录再换回。只检验预定的概率比事件，\(k=O(U^{2/3})=o(r)\)。同号重复多圆时按 CL15 每一其它圆只占一份记录。统一记 \(k\) 为总位置数，单段取一。下文仅需
\[
 w_\omega=\frac{dp(G,B\mid\omega)}{dp(G\mid\omega)\,dp(B\mid\omega)},
 \quad D=kt/5,\qquad
 \Pr\{\log w_\omega<D\}\le Ce^{-cU}.                           \tag{DDR7}
\]
所有原边密度和后验先在真格下计算。

复核 [DEC61–67](../physical-echo197/README.md)。对 \(Z_i=e^{-\sigma\rho_i}\) 和截断 \(\chi\)，远端的任意非局部项两端权相同。剩余共面块上
\[
 \frac{(Z_i-Z_j)^2}{2Z_i Z_j}\le\cosh\sigma-1,\qquad
 |\chi_i Z_i-\chi_j Z_j|^2
 \le 2\chi_i^2|Z_i-Z_j|^2+2Z_j^2|\chi_i-\chi_j|^2 .          \tag{DDR8}
\]
第一项换邻边权时再用 \(\chi_i^2\le2\chi_j^2+2|\chi_i-\chi_j|^2\)。后一差非零时两处距离至少 \(r_0/2-1\)，故余量 \(Cr_0^{-2}e^{-\sigma r_0}\)。用全一形式的非负性后先积梯度平方的时间费用 \(\le\beta/2\)，再在两半分别作 Cauchy，确有 DEC62 的 \(\sqrt s/w\) 前因子。DEC65 的逆向桥不能把两次噪声平均的向量直接相乘。写 \(q_j=v_j+(q_j-v_j)\)，两项分别付 \(48s\sqrt{\Delta_j^H\Delta_j^B}\) 和 \(\sqrt{48s\Delta_j^H\Delta_j^B}\)，共用帧才可分别望远镜。以上两法最后都要乘检验的 Hilbert 分解常数。下文改测每步自身能回读多少，远端只用于迫出这个下端。

## 2　每个格步实际测什么

以段所在时间为零，在 \(t_{\rm coord},x\) 平面按到 \(\{0\}\times[-5v,5v]\) 的最大范数格距分层。沿各圈用同一批半径。在 \(aL/4\) 到 \(3aL/4\) 之间预取 \(n\asymp aL\) 个连续格步，两端各留两格取整余量。将圈内这些层上的未钉切向原边合读为 \(F_0,\ldots,F_n\)，\(S_j\) 含 \(F_{j-1},F_j\) 及其间全部未钉连接键。角上 \(y,z\) 边只算一次。两截 \(R\) 只固定**薄墙上**原有的边，不固定任何新面。给 \(\omega\) 后
\[
           G\longrightarrow F_0\longrightarrow\cdots
             \longrightarrow F_n\longrightarrow B .           \tag{DDR9}
\]
每张面顶点的最大与最小格距差至多一。投影在 \(t_{\rm coord},x\) 的单位方形与内矩形共有的顶点只可能为零个、一个、相邻两个或全部。一个内顶点时，跨面作用没有内层切向边，可与连接键一同归外侧。两个相邻内顶点时，内侧单边记 \(a_p\)，另一条同起终点的三边路径记 \(b_p\)。投影为线段的跨面也是后一情形。反行用逆，已钉边取原值。连接键及只用本侧的面归相应一侧。于是每步可插入
\[
 m_{j,u}(x)=((1-u)a_p+u b_p)_p,\qquad
 Z_{j,u}=m_{j,u}(x)+\sqrt{u(1-u)/\beta}\,N,\qquad 0<u<1 .       \tag{DDR10}
\]
用单位四元数，\(N\) 是 \(d_j\) 维标准高斯，\(d_j\le CkL^3\)。对固定原场，各步独立，各面用方差率 \(1/\beta\) 的真欧氏布朗桥。每面有 \(\beta(1-\Re U_p)=\beta|a_p-b_p|^2/2\)。分成任意多段卷积后，在 DDR9 中按 \(u\) 的次序插入所有这些变量仍为 Markov 链。桥的前因子只读内层，后因子可含本步的连接键。没有对转移核取分数格幂。内切向边至多在两个朝外方向作 \(a_p\)，因为正半径矩形的每个顶点至多有两个外邻点。外侧每条路径有三边，每边至多进六面，且每一步的搬运等距。两部分边集不交，故
\[
                    \|d_xm_{j,u}\|_{\rm op}^2\le c(u)=2(1-u)^2+18u^2\le18 .           \tag{DDR11}
\]

给定 \(\omega\)，令 \(x=x_j\) 为 \(S_j\) 自身，或包含 \(S_j\) 的预定原边集。可取整条带，或容下它的时间窗中的全部未给边。所取原边不碰读硬号的外片。以 \(\mu\) 为 \(x\mid\omega\) 的真实边缘，未给的其它原边按实律积分。密度在每张有限格光滑严格正。用单位三球积度量和可逆热核
\[
 \mathcal G=\beta^{-1}\nabla_\mu^*\nabla,\quad
 P_s=e^{-s\mathcal G},\qquad P_s(x,dy)=p_s(x,y)\mu(dy).
                                                                    \tag{DDR12}
\]
紧连通空间上的严格椭圆热核在固定 \(s>0\) 有正下界和有限上界，不用跨格一致常数。令 \(Y=Y_{j,u}(x)\) 为任何能读出 \(m_{j,u}\) 的资料。可以是 \(S_j\) 自身，或仅取 \(m_{j,u}\)。测
\[
 R_{j,u}(x)=\int p_s(x,x')\,\mu(dx'\mid Y(x)),\quad
 f_{j,u}=\log R_{j,u},\qquad
 \ell_{j,u}(\omega)=E_\mu f_{j,u}.
                                                                  \tag{DDR13}
\]
这是在 \(x\) 出发冷却后读到原来 \(Y(x)\) 的条件密度与平衡边缘密度之比。用显示式的正则条件积分定义，连续读数不需人为设正概率的相等事件。\(Y=S_j\) 时可省下标 \(u\)。若 \(x=Y=S_j\)，则
\[
 R_j(x)=p_s(x,x)=\int p_{s/2}(x,y)^2\mu(dy)\ge1 .
                                                                  \tag{DDR14}
\]
两个独立半程从同一点出发正好给这个往返对角。一般 \(Y\) 只读部分资料时 \(R\) 可小于一。

## 3　把一个回读对数给整组正交函数用

本节先不给辅助变量。在 DDR12–13 的任意一份边缘上记 \(Y\) 为输出，\(R(x)=\int p_s(x,y)\mu(dy\mid Y(x))\)。令 \(\psi_l\) 为一组有限实正交单位函数，均只读 \(Y\)，有有限型。任取 \(b_l>0,\sum_l b_l=1\)，令
\[
 \Psi=(\sqrt{b_l}\psi_l)_l,\quad q=|\Psi|^2,\quad
 M=E\Psi\Psi^\top=\operatorname{diag}(b_l),\quad
 \mathscr S(b)=-\sum_l b_l\log b_l .
                                                                  \tag{DDR15}
\]
对任意 \(\epsilon>0\)，设 \(A(y)=\Psi(y)\Psi(y)^\top+\epsilon\,1\)。取 \(\nu\) 为输出边缘，\(\mu_y\) 为给 \(Y=y\) 的条件律。对所有向量函数 \(v\)，有算子序
\[
 P_s\otimes(M+\epsilon\,1)^{-1}
          \ \preceq\ R(x)\,A(Y(x))^{-1}.                         \tag{DDR16}
\]
右侧为点乘。证明中令 \(v_y(z)=\int p_{s/2}(z,x)v(x)\,\mu_y(dx)\)。对每个 \(z\)，写 \(\bar v=\int v_y\,d\nu\)。以 \(\int A\,d\nu=M+\epsilon\,1\) 得
\[
 \begin{aligned}
 \bar v^\top(M+\epsilon\,1)^{-1}\bar v
 &\le\int v_y^\top A(y)^{-1}v_y\,d\nu(y),\\
 \mathscr S(b)+\int q\log q\,d\mu
 &\le s\sum_l b_l\mathcal E(\psi_l)+\int q\log R\,d\mu ,
 \qquad \mathcal E(\psi)=\|\mathcal G^{1/2}\psi\|_2^2 .
 \end{aligned}                                                    \tag{DDR17}
\]
首式的差为 \(v_y-A(y)(M+\epsilon\,1)^{-1}\bar v\) 的 \(A(y)^{-1}\) 平方积分。对 \(z\) 积出 \(p_s\)，在每条纤维的对称底 \(p_s(x,x')\mu_y(dx)\mu_y(dx')\) 上用同一矩阵范数的两倍内积界，得到 DDR16。

由加正数后取逆反序再积分，DDR16 可取对数。具体用
\(\log t=\int_0^\infty((1+r)^{-1}-(t+r)^{-1})\,dr\)，先在两头截断。作用到 \(\Psi\) 上，左侧为
\(-s\sum b_l\mathcal E(\psi_l)-\sum b_l\log(b_l+\epsilon)\)。
右侧为 \(\int q(\log R-\log(q+\epsilon))\,d\mu\)，因 \(A\Psi=(q+\epsilon)\Psi\)。左端有限保证右端负部可积，截断极限由谱上端和负部单调收敛。最后令 \(\epsilon\downarrow0\)，得 DDR17 次式。这里 \(0\log0=0\)。若逐个 \(\psi_l\) 用标量版，就会漏掉整个 \(\mathscr S(b)\)。

还会用到
\[
                E_\mu R^{-1}\le1,\qquad
                E_\mu f_-\le1,\qquad E_\mu f\ge0,\quad f=\log R .
                                                                  \tag{DDR18}
\]
在 DDR16 的标量版取 \(\Psi=1\) 得 \(P_s\preceq R\)。对移正后的逆作用于常数再取极限，得第一式。其余由 \((-\log r)_+\le1/r\) 和 Jensen。

### 3.1　怎样消去桥变量的谱费用

令 \(\mathcal N\) 为标准高斯底上的非负 Ornstein–Uhlenbeck 生成元，型为梯度平方积分。对第 \(j\) 步任一 \(u\in(0,1)\)，在 \((x,N)\) 上临时用正算子。固定 \(\tau=\log(2L)\)，将时间收入生成元
\[
 \mathcal L=s\mathcal G\otimes1+1\otimes\tau\mathcal N/[u(1-u)],
 \qquad Z_0=\operatorname{Tr} e^{-\tau\mathcal N/[u(1-u)]}
       =(1-e^{-\tau/[u(1-u)]})^{-d_j}.
                                                                  \tag{DDR19}
\]
Hermite 多项式积给整数根 \(|m|\)，\(m\in\mathbb N^{d_j}\)，故迹由各坐标的几何和相乘。只需标准高斯的多项式稠密性，也可由正交于全部多项式时带高斯权的傅里叶变换整且在零点各导为零直接看出。把第 \(m\) 个正交系数除以 \(\sqrt{\nu_m}\)，\(\nu_m=e^{-\tau|m|/[u(1-u)]}/Z_0\)，等距搬到 \(\mu\otimes\nu\)。此时热核为
\[
       p_s(x,x') Z_0 {\bf1}_{m=m'} .
\]
这张正核有可用的半步平方根，按同一个 \(\nu\) 写半步核时其对角系数为 \(Z_0 e^{\tau|m|/(2u(1-u))}\)。可逐个 \(m\) 分部求和，或先用有限支撑向量验证 DDR16 再以有界算子延拓。这里不要求搬过来的核保常数。输出取 \((Y(x),m)\)，相应回读为 \(Z_0 R(x)\)。任一只读 \(Z_{j,u}\) 的 \(\psi_l\) 搬过来都只读此输出，因为 \(Y\) 给出整个 \(m_{j,u}(x)\)。用 DDR17 后放掉非负的 \(\int q\log q\)，把仅依赖 \(x\) 的乘子 \(f=\log R\) 按正交等距搬回，得
\[
 \boxed{\quad
 \mathscr S(b)\le \sum_l b_l\mathcal E_{\mathcal L}(\psi_l)
        +E_{x,N}\!\left[f(x)\sum_l b_l|\psi_l(Z_{j,u})|^2\right]
        +\log Z_0 .
 \quad}                                                         \tag{DDR20}
\]
此处 \(\psi_l\) 在 \(Z_{j,u}\) 的真实边缘上正交归一。DDR11 与链式微分还给
\[
 \mathcal E_{\mathcal L}(\psi)\le
 \frac{s c(u)+\tau}{\beta}E|\nabla_z\psi(Z_{j,u})|^2,\qquad
 0\le\log Z_0\le 2d_j e^{-4\tau}.
                                                                  \tag{DDR21}
\]
其中 \(s c(u)\) 来自原边，余下 \(\tau\) 来自 \(N\)。若先把 \(\psi\) 对噪声取平均再正交化，平方长度可能严重缩水，不能据此写 DDR20。

## 4　径向传递的重权及正交化

先固定 \(\omega\)。让 \(V_j(u,z)\) 为有界实势，可正可负。各处都沿 DDR10 的整条布朗桥积分，预先指定势。定义从 \(G\) 到 \(B\) 的算子
\[
 T_V h(B)=E\left[h(G)
       \exp\left(-\sum_j\int_0^1 V_j(u,Z_{j,u})\,du\right)\biggm|B\right].
                                                                  \tag{DDR22}
\]
Hilbert 空间取两端未改的真边缘。此算子的核是 \(w_\omega\) 乘以给两端后的指数条件均值，有限格下有界。取任意有限组正奇值 \(\sigma_l\)，相应的实正交归一输入为 \(h_l\)，输出相互正交，长度 \(\sigma_l\)。由有界核及伴随方程每个输入有界。

到第 \(j\) 步的 \(u\) 时，令 \(g_l(u,z)\) 为给 \(Z_{j,u}=z\) 后 \(h_l(G)\) 乘以前面至此的指数的条件均值，\(\eta_u\) 为 \(Z_{j,u}\) 的未改边缘。固定实系数 \(c_l\) 及 \(g=\sum_l c_lg_l\)，有
\[
 -\frac d{du}\int g^2\,d\eta_u
   =\frac1\beta\int|\nabla_zg|^2\,d\eta_u
         +2\int V_j g^2\,d\eta_u .                               \tag{DDR23}
\]
先对有界光滑势证明。未改的前后高斯卷积写成 \(p_u,q_u\)，乘积为 \(\eta_u\) 的密度。带输入和过往指数的前因子为 \(p^*_u\)，\(g=p^*_u/p_u\)。在该步内
\[
 2\beta\partial_u p_u=\Delta p_u,\quad
 2\beta\partial_u q_u=-\Delta q_u,\quad
 \partial_u p^*_u=(2\beta)^{-1}\Delta p^*_u-V_j p^*_u .
                                                                  \tag{DDR24}
\]
末式可在该步起点把指数展开为有序单纯形积分，逐段用高斯卷积，绝对值由 \(\exp(\|V_j\|_\infty)\) 控制。于是对 \((p^*_u)^2/p_u\) 求热导数，再乘 \(q_u\) 分部即得 DDR23。内闭区间上高斯输入支撑紧，前后核尾为高斯，光滑势可先取紧支撑，桥插值求导给核比的一阶导上界。耗尽区间时势项有界，非负的能量项用单调极限。势为零时即 DBD18 的平方版。

按给定顺序把 \(g_l\) 对前列作正交化，令
\[
 \begin{aligned}
 r_l(u)&=\min_{c_1,\ldots,c_{l-1}}\left\|g_l-\sum_{h<l} c_h g_h\right\|^2_{\eta_u},
 &\psi_l&=\left(g_l-\sum_{h<l}c_h g_h\right)/\sqrt{r_l(u)},\\
 -(\log r_l)'&=\beta^{-1}E|\nabla_z\psi_l|^2
                    +2 E[V_j(u,Z_{j,u})\psi_l^2] .
 \end{aligned}                                                    \tag{DDR25}
\]
最小点给出的残差与前列正交，所以求导时系数导数的贡献全为零。前向到最终 \(B\) 的每段算子范数至多 \(e^{\sum_j\|V_j\|_\infty}\)，由条件 Jensen 及 Markov 分隔。最终距离为 \(\sigma_l\)，故沿途平方距离至少为 \(\sigma_l^2 e^{-2\sum\|V_j\|_\infty}\)，Gram 矩阵可逆。桥之间过整片时，条件平均使上述距离只能减小。严格地，先只跟踪各步 \([\epsilon,1-\epsilon]\)，余段合计的对数平方增长至多 \(4\epsilon\sum_j\|V_j\|_\infty\)。输入距离为一。相加后令 \(\epsilon\downarrow0\)，得到
\[
 -\log\sigma_l^2\ \ge
 \sum_j\int_0^1\left(\frac{\mathcal E_{\mathcal L}(\psi_l)}{s c(u)+\tau}
                  +2 E[V_j(u,Z_{j,u})\psi_l^2]\right)du .
                                                                  \tag{DDR26}
\]
没有把带势时的条件平均当成概率 Markov 转移。

### 4.1　同一真根上的检测

对各 \(j,u\) 可取不同的固定热时间 \(s_{j,u}\ge1\)，先取有限上界。令 \(d\lambda\) 是 \(j\) 计数乘 \(du\)，\(a_{j,u}\ge0\) 为给 \(\omega\) 后确定的权，和 DDR3 的一次权无关。以下所有规则可测。取
\[
 \begin{gathered}
 \int a_{j,u}\,d\lambda=1,\quad a_{j,u}(s_{j,u}c(u)+\tau)\le1,\quad
 \gamma_{j,u}(z)=E[f_{j,u}(x_j)\mid Z_{j,u}=z,\omega],\\
 V_j(u,z)=a_{j,u}\gamma_{j,u}(z)/2,\qquad
 \Delta=\int 2 a_{j,u} d_j e^{-4\tau}\,d\lambda .
 \end{gathered}                                                   \tag{DDR27}
\]
取真格的 \(x_j\) 边缘及热核，\(\gamma\) 不读实抽号或实抽端点。给 \(Z\) 后再抽的原场中包含真实的 \(R\)，无需给整条墙。

在 DDR26 对 \(l\) 用权 \(b_l=\sigma_l^2/\sum_h\sigma_h^2\)，再逐处用 DDR20 和 \(a(sc(u)+\tau)\le1\)。因 \(|\psi_l|^2\) 只读 \(Z\)，势项中 \(\gamma\) 可精确换成 \(f\)。由
\(\log\sum_l\sigma_l^2=\mathscr S(b)+\sum_l b_l\log\sigma_l^2\)，得到
\[
                          \|T_V\|_{\rm HS}^2\le e^\Delta .       \tag{DDR28}
\]
这里先对任意有限组证明，再取上确界。对 DDR27 中的一般有界可测势，可在 \(du\,d\eta_u\) 中取同上界的光滑紧支撑势逼近。为避免让奇向量随逼近改变，固定目标算子的有限个奇输入，对逼近算子的最终列取各自前列距离。终点列按有界收敛和条件 Jensen 在平方积分下趋近，距离最终有共同正下端。全程 Gram 的最小根也有正下端，由到最终端的算子范数上端及最终 Gram 的最小根给出。故这些固定有界输入形成的 \(\psi_l\) 一致有界，DDR26 的势项把逼近势换回目标只费趋零误差。用目标的 \(b_l\) 取限，得同式。这处理了按环境选位置、按 \(u\) 选权以及非连续的条件核版本。

令 \(\mathcal E=\{\log w_\omega\ge D\}\)。对实际原场只读所用的各 \(S_j\)，定义
\[
 \begin{aligned}
 \mathcal A
 &=\int a_{j,u}\, E_N\gamma_{j,u}
       \left(m_{j,u}(x_j)+\sqrt{u(1-u)/\beta}\,N\right)\,d\lambda ,\\
 \boxed{\qquad
 E[\exp\{(\log w_\omega-\mathcal A)/2\}\mid\omega]
       \le e^{\Delta/2}.\qquad}
 \end{aligned}                                                    \tag{DDR29}
\]
第二行先给整根，对桥噪声用 Jensen 将负指数移进期望。所得是 DDR22 的核乘以 \(\sqrt{w_\omega}\) 后按两边缘积的积分。后者的平方积分恰为一，由 Cauchy 及 DDR28 即证。给环境后有 \(\Pr\{\mathcal A<\log w_\omega-\Delta-2z\mid\omega\}\le e^{-z}\)。特别地
\[
 \begin{aligned}
 \Pr\{\mathcal A<D-\Delta-2z\}
       &\le Ce^{-cU}+e^{-z},\\
 E[\mathcal A\mid\omega]&=\int a_{j,u}\ell_{j,u}(\omega)\,d\lambda,\qquad
 E[(\mathcal A)_-\mid\omega]\le1 .
 \end{aligned}                                                    \tag{DDR30}
\]
末式用 DDR18。这里 \(E_N\) 只取各处一时的标准高斯。跨处噪声的整条布朗桥只在证明 DDR28 和移入指数时需要。同一根的高概率式测重新给桥后再平均的回读，不断言每根的原始 \(f_{j,u}\) 接近 \(\gamma_{j,u}\)。

## 5　条件均值的计数与整带

设 \(p_\omega=\Pr(\mathcal E\mid\omega)\)。令 \(I_\omega=E[\log w_\omega\mid\omega]\)。DDR29 直接用 Jensen，DDR7 的负部按积底以 \(-u\log u\le1/e\) 支付，得
\[
 \int a_{j,u}\ell_{j,u}(\omega)\,d\lambda
 \ \ge\ I_\omega-\Delta\ \ge\ p_\omega D-1/e-\Delta .                    \tag{DDR31}
\]
实际负部还至多为 \(-(1-p_\omega)\log(1-p_\omega)\) 当 \(p_\omega\ge1-e^{-1}\)。这是在低于一的密度集上用凹性，令其真质量为 \(r\le1-p_\omega\)，再用 \(-r\log r\) 的单调区间。DDR7 和 Markov 给 \(p_\omega\ge1-Ce^{-cU}\) 除去 \(Ce^{-cU}\) 的环境概率。\(D\) 只为 \(U\) 的多项式，\(\Delta\le Ck/L=o(1)\)。于是在每个这样的环境，所有容许的 DDR27 权的平均都大于 \(D-2\)。这是对环境内的确定积分应用不等式，不把许多依赖实根的选择取并。

取 \(Y=S_j\)，令同一 \(j\) 的热流及时间 \(s_j\ge1\) 不随 \(u\) 改。给低于 \(D-2\) 的各位置集 \(\mathcal J\) 在其全区间上配权，正比于 \(1/(s_j c(u)+\tau)\)。若归一前总质量至少一，则可用 DDR27，矛盾。于是
\[
 \boxed{\quad
 \sum_{j\in\mathcal J}\int_0^1\frac{du}{s_jc(u)+\tau}<1,\qquad
 \mathcal J=\{j:\ell_j(\omega)<D-2\}.
 \quad}                                                         \tag{DDR32}
\]
当 \(Y=m_{j,u}\) 时直接对低的 \((j,u)\) 集作同一积分。只按层数计时，\(c(u)\ge9/5\)，以 \(z=3u/(1-u)\) 得
\(\int_0^1du/c(u)=\pi/12\)，故同一 \(s\) 时
\(\#\mathcal J<(12/\pi)(s+5\tau/9)\)。当 \(s\ge20\tau\) 即得 DDR1。这里 \(\pi\) 表圆周率。第一行的量词也允许同一环境里每步选不同的原边集 \(x_j\)。若对各 \(j\) 规定若干可选的 \(s_j\) 并按环境积分找出失守位置，同样只收这一次逆时长费用。

特别，取 \(x\) 为整条带的所有未给原边（相邻步的共边只存一次），\(s=n/4\)。所有位置用同一扩散及 \(Y=x\)。在充分晚层至少有一个位置合格，而此处所有 \(\ell\) 相同。事实上由 DDR31 及上述趋零的负部，
\[
 \boxed{\qquad E_{\mu}\log p_{n/4}(x,x)\ge D-o(1),\qquad
   \log\operatorname{Tr}P_{n/4}\ge D-o(1) .\qquad}             \tag{DDR33}
\]
也可在整带只读 \(S_j\) 并按 DDR32 计可用的层数。一般 \(Y\) 的压缩迹为
\[
 E_\mu R=\operatorname{Tr}(C_Y^* P_s C_Y)
   =\sum_\lambda e^{-s\lambda}
       \|E[\varphi_\lambda(x)\mid Y]\|_2^2,\quad
 C_Y h=h(Y(x)),\qquad \log E_\mu R\ge\ell .                     \tag{DDR34}
\]
用 \(P_{s/2}\) 的平方及纤维积分即可，\(\varphi_\lambda\) 为带重数的真实条件正交本征基。各式以平均对数为主，压缩迹只是单向推论。例如取 \(m^3\) 个总质量 \(1/m\) 的稀有点和一个普通点，热核为以率一从平衡律重抽。时长一的迹为 \(1+m^3/e\)，平均对数却至多 \(O((1+\log m)/m)\)，逐点取 \(p_1(x,x)=1-e^{-1}+e^{-1}/\mu(x)\) 即得。

**可核的上端。** 取 \(a\) 固定、\(s=\alpha n\)，\(0<\alpha<1/4\)。若在固定正比例的环境上，有比例高于 \(4\alpha\) 的位置在两层真实热核下满足 \(E_\mu\log p_s(x,x)=o(U^2)\)，就排除 DDR3 的这条发散子列。也可只验整带 DDR33。整批取 \(a=v\asymp U^{-1/3}\)，单位系数的同一个 \(s\asymp L U^{-1/3}\) 给出的必要对数下端在单圆为 \(cU^{8/3}\)，同号重复 \(l\asymp U\) 份为 \(cU^{11/3}\)。后者要在全部 \(l\) 份的共同真边缘上扩散，保留共同号导致的相关。没有将每个局部生成元的热迹相乘。

**回到 DBD。** [DBD11、13](../physical-band196/README.md) 中取 DEC67 的共用下游帧 \(B\)、内伴随帧作 \(G\)，在半径中间保留总长 \(n'\asymp n\) 个步骤。由 DBD11 先得 \(\log r_A(G)\ge2t_d\) 除去 \(\epsilon_0\)，按 DEC54 在下游完整片和 \(B\) 上各扣 \(t_d/4\)。故 DDR7 可取 \(D=3t_d/2\)，例外为 \(\epsilon_0+Ce^{-t_d/4}+CL^2X L^{-60}\)。普通双臂格步内边只朝一个方向，DDR11 仍成立。只给墙时，DDR32 直接给这些两层在 \(s=\alpha n'\) 的条件平均对数下端。若加近片，先保留 DDR31 的实际 \(p_\omega\)，所得门槛为 \((1-o(1))D\) 且好环境率趋一。这里冷却后所验仍是每处自己的原边，未证明 DEC67 对固定远端帧可以无条件省去分解常数。

## 6　只报点规不变的一个带噪读数

还可把 \(Y\) 缩到看不全 \(m_{j,u}\)。固定紧的点规变群 \(\mathcal K\)，在所有参与的格步上同时作用，固定读号外片、\(G,B,R\) 上的各顶点。可取其它内顶点上的全积。给 \(\omega\) 后各真边缘和热核都在此作用下不变，因可在整个原样本上作此规变，\(H\) 留在另外的原根。两路径同起终点，故 \(m_{j,u}\) 及 \(Z_{j,u}\) 上诱导同一正交作用。给一份 \(x\)，只报
\[
 [Z]=[m_{j,u}(x)+\sigma N]_{\mathcal K},\qquad
 \sigma^2=u(1-u)/\beta,\quad
 Q_z(x)=\int_{\mathcal K}\phi_\sigma(gz-m_{j,u}(x))\,dg,\quad
 p(z)=\int Q_z\,d\mu ,                                           \tag{DDR35}
\]
其中 \(\phi_\sigma\) 是各向同性、每坐标方差 \(\sigma^2\) 的高斯密度。用 \(Q_z(x)\) 也可理解为对 \(Z\) 施独立均匀规变后报全向量，\(p(z)\) 为未变的真密度。

本节的新读数为
\[
 F(x,z)=\log\frac{P_s Q_z(x)}{p(z)},\qquad
 \ell_{j,u}^{\rm inv}=E_{x,N}F(x,m_{j,u}(x)+\sigma N).             \tag{DDR36}
\]
分子先在原 \(x\) 空间按 DDR12 走 \(s\)，再按 DDR35 给一份新报告，分母为给 \(\omega\) 的原边缘。实得 \(z\) 从未动的同一根报出。\(F\) 在 \(x,z\) 各自的轨道上均不变。按 \(x,z\) 的联合律提升热核为 \(p_s(x,x')\)，输出取 \(z\)，DDR18 的逆界仍有效，因为提升核有常数本征向量和正的半步核。于是 \(E F_-\le1,\ \ell^{\rm inv}\ge0\)。

**结论。** DDR31 中改用 \(\ell^{\rm inv}\)，把 \(\Delta\) 增至 \(C k(1+\beta)/L\)，仍成立。因此
\[
  \int_{\{\ell^{\rm inv}_{j,u}<D-2\}}
          \frac{d\lambda}{s_{j,u}c(u)+\tau}<1,\qquad
 \log\operatorname{Tr}\big(C_Z^* P_s C_Z\big)
       \ \ge\ \ell_{j,u}^{\rm inv},\quad
 C_Zh(x)=\int Q_z(x)h(z)\,dz .                                  \tag{DDR37}
\]
后式的输出底为 \(p(z)\,dz\)。对热根的投影只留点规不变部分，因为 \(C_Zh\) 本身点规不变。先以条件 Jensen 得 \(\ell^{\rm inv}\le\log E e^F\)，再积两份 \(Q\) 即得该迹。\(C_Z\) 为压缩，\(P_s\) 在本格可迹，因而此处迹有限。取共同热流 \(x\) 时也可直接用其点规不变子空间上的迹作上端。

**证明。** 这次对 \(e^{-\mathcal L}\) 保留真实高斯坐标，在 DDR16–17 取输出 \([Z]\)。所有势都预取轨道不变，故源在任一桥上的带权条件均值及正交化列只读 \([Z]\)。对 \(z=m(x)+\sigma N\)，写 \(m=m_{j,u}\)，\(\rho=e^{-\tau/[u(1-u)]}\)。增广热核从 \(N\) 走到均值 \(\rho N\)、方差 \(1-\rho^2\) 的高斯，故增广版的 DDR13 为
\[
 R^{\rm aug}(x,N)=
 \frac{\displaystyle
   \int P_s(x,dx')\int_{\mathcal K}
   \phi_{\sigma\sqrt{1-\rho^2}}(gz-m(x')-\sigma\rho N)\,dg}{p(z)} .
                                                                  \tag{DDR38}
\]
给轨道后的代表点按紧群的 Haar 轨道测度分布，此式也适用有稳定子的轨道。增广半步核未必全空间有界，但固定 \([z]\) 的纤维有紧支撑，DDR16 可先在有界轨道半径上验证再作型极限。更具体地，取 \(v\) 截于有限半径，首行 Cauchy 后只在同一纤维上分部。对任意右侧有限的 \(v\) 令截断半径增长，左侧有界算子连续，右侧为非负积分。再用逆算子的二次变分式取移正逆。下式还保证对有界的 \(\Psi\) 所需的对数有限。

令 \(w=(gz-m(x'))/\sigma\)。高斯商的对数恰为
\[
 -\frac{d_j}{2}\log(1-\rho^2)+
 \frac{2\rho w\cdot N-\rho^2(|N|^2+|w|^2)}{2(1-\rho^2)} .
\]
以 \(|m|^2\le d_j,\ |w|^2\le2|N|^2+8d_j/\sigma^2\)，充分晚层有
\[
 |\log R^{\rm aug}-F(x,z)|\le
 \delta_{j,u}(N):=C\rho\{d_j+|N|^2+d_j/\sigma^2\},\qquad
 E_N\delta_{j,u}\le C d_j(1+\beta)e^{-4\tau} .                    \tag{DDR39}
\]
最后用 \(r e^{-\tau r}\le4e^{-4\tau}\) 对 \(r=1/[u(1-u)]\ge4\)。\(F\) 介于原热核上下界的对数之间。

在 DDR27 把 \(\gamma\) 换成 \(E[F+\delta_{j,u}\mid[Z]]\)，并在 DDR20 处直接用增广热核的 DDR17 和 DDR39。此处无需再加 \(\log Z_0\)。势有一致下界，可从上截断再按 DDR28 后的固定输入逼近，以紧群平均保持不变性。截断时指数有共同上界，Gram 下端只用势的负部，\(\delta\) 可积，故同样取到原势。得到 DDR28 的上端一，DDR31 左端先包含附加项 \(\int a E\delta\,d\lambda\)，移到右端只损失 \(Ck(1+\beta)/L\)。DDR29 的同根版本把新增项作条件平均后期望也至多此量，故再付 \(Ce^{-cU}\) 的例外就可在门槛中只多扣一。以上没有把未给 \(R\) 的热核移到给 \(R\) 的试验。

### 6.1　与两份交换配对的关系

给 \(\omega\) 抽两份独立真端点样本，一票保留配对，另一票只交换 \(B\)，两票分别记为 \(\mathbb P,\mathbb Q\)。令 \(\mathcal P_\omega\) 为亲和度，\(\mathcal R_\omega=\int\min(d\mathbb P,d\mathbb Q)\) 是两倍等先验最优错误率。以两端真边缘作底，\(S\) 为核 \(\sqrt{w_\omega}\) 的算子，\(\|S\|_{\rm HS}=1\)。用 DDR31 得
\[
 \begin{aligned}
 \tfrac12\mathcal P_\omega^2\le\mathcal R_\omega\le\mathcal P_\omega,\qquad
 \mathcal P_\omega&=\operatorname{Tr}((S^*S)^2),\\
 \exp\!\left[-2\left(\int a\ell\,d\lambda+\Delta\right)\right]
   &\le e^{-2I_\omega}\le\mathcal P_\omega
     \le\left(e^{-D/2}+\sqrt{1-p_\omega}\right)^2 .
 \end{aligned}                                                   \tag{DDR40}
\]
首行以最小及最大密度乘积开根后用 Cauchy，再展开四个核。下端用 \(\|S\|_{\rm op}\ge\int\sqrt w\,dp_- = E_+e^{-\log w/2}\)，其中 \(p_-\) 是给 \(\omega\) 的两端边缘积，\(E_+\) 用真联合。上端将 \(S\) 切在 \(w\ge e^D\)，该处每个横截、纵截的一次积分至多 \(e^{-D/2}\)，故由两次 Cauchy 得算子范数同样小。余下部分用平方积分。再以 \(\operatorname{Tr}((S^*S)^2)\le\|S\|_{\rm op}^2\) 即得。取 DDR37 的观测时把 \(\Delta\) 换为该节修正。

这与 [FN32b](../physical-front164/README.md) 用相同的交换判别。这里给了残段，几何和抽样权也已改变，未将 \(S^*S\) 的谱等同于 FN32b 普通圆的热权。右端只保证指数 \(U\) 量级的判别精度，DDR31 直接用真信息保留 \(U^2\)。在 FN32b 原几何，若欲用此类下端，仍须在那只普通圆对真对径片有足够小的平均回读上端，并沿原来的先物理层下极限、后重复次数增长的次序验证。

## 7　两类可复算的反例

要把 DDR32 中测的读数直接换回远端 \(B\)，会遇到以下障碍。例子有正的平滑密度、真实逐层分隔、单位系数可逆扩散、归一化后有界的局部 Hessian。端点和层内的维数都是步数的多项式。自变量取实直线，未使用紧群或四维 Wilson 权。这些例子只否定由上述一般条件推出目标结论。

### 7.1　模型及公用计算

取 \(n\) 步、\(N=n^2\) 条独立同分布的标准化高斯链，每个 \(X_j\) 合读 \(N\) 个坐标。暂用 \(\beta=\log n\)，参数 \(0<\rho_j<1\) 递减或相等，\(v_j=(1-\rho_j^2)^{-1},\ v_0=v_1\)。每条链
\[
 X_0=\sqrt{v_0/\beta}\,\xi_0,\qquad
 X_j=b_j X_{j-1}+\beta^{-1/2}\xi_j,\qquad
 b_j=\rho_j\sqrt{v_j/v_{j-1}},\qquad \xi_j\ \text{独立标准正态}.
                                                                  \tag{DDR41}
\]
各点方差 \(v_j/\beta\)，相邻标准化相关为 \(\rho_j\)。一步作用为 \(\beta(X_j-b_j X_{j-1})^2/2\)，归一化 Hessian 三对角，绝对行和至多四。连续子带的真边缘只要把左端方差换为该层方差。取 \(G=X_0,B=X_n\)。可给独立的 \(R,H\) 及任意共同预测。两端相关 \(r_0=\prod_{j=1}^n\rho_j\)。用独立的标准化和、差 \(U_l,V_l\)，真根上
\[
 \imath(G:B)=-\tfrac N2\log(1-r_0^2)
              +\tfrac{r_0}2\sum_{l=1}^N(U_l^2-V_l^2),\qquad
 \Pr\{\imath<Nr_0^2/4\}\le e^{-7Nr_0^2/240}.                    \tag{DDR42}
\]
在负参数 \(-1/4\) 处中心项的指数矩为 \((1-r_0^2/16)^{-N/2}\le e^{Nr_0^2/30}\)。将分母改成任一预定共同预测，再扣 \(Nr_0^2/8\) 只付 \(e^{-Nr_0^2/8}\)。实得强度可远高于 \((\log n)^2\)。同时对任意 \(c=\Gamma\langle u(G),v(B)\rangle\)，两向量范数至多一，
\[
             |E_+ c-E_-c|\le\Gamma r_0 .                        \tag{DDR43}
\]
标准化后 Hermite 多项式的条件期望在总次数 \(m\) 上乘 \(r_0^m\)，由正态指数生成函数直接展开，常数抵消后用 Cauchy 即得。故任一固定区分度的检验都要付发散的分解常数。

在任一真子带上按 DDR12 作热流，记单链该子带精度矩阵除 \(\beta\) 为 \(J\)，最小根为 \(\lambda\)。给定子带 \(x\) 后 \(B\) 只需最右点 \(X_j\)，标准化相关为 \(r_j=\prod_{i>j}\rho_i\)。在子带平衡坐标白化后，热流的条件均值是 \(e^{-sJ}\) 乘初值。记冷却后子带与一维输出的最大线性相关为 \(q_s\)（逐链），\(w_b(x)=p(b\mid x)/p(b)\)。则
\[
 \begin{gathered}
 q_s^2\le r_j^2e^{-2s\lambda},\qquad
 I(x_s:B)=-\tfrac N2\log(1-q_s^2),\\
 E_B\langle w_B,P_{2s}w_B\rangle
       = E_{x,B}(P_{2s}w_B)(x)=(1-q_s^2)^{-N}.
 \end{gathered}                                                   \tag{DDR44}
\]
末式先用可逆性，再把各白化空间旋到相关方向，用一维 Hermite 平方系数的几何和。若 \(Nq_s^2\to0\)，则实际冷却信息趋零，在原根回读远端 \(B\) 的密度比与从 \(B\) 出发再回到 \(B\) 的对角比达到任一发散对数门槛的概率都趋零。后一比为 \(\langle w_B,P_{2s}w_B\rangle\)，没有对 \(x\) 自己的热核对角作此断言。

### 7.2　整条带上的平方时长

取 \(\rho_j=\rho=e^{-\log n/(2n)}\)。则 \(Nr_0^2=n\)。取 \(x=(X_1,\ldots,X_{n-1})\)。端点对角为一，内部为 \(1+\rho^2\)，邻项 \(-\rho\)，故
\[
 \lambda\ge(1-\rho)^2\ge \frac{(\log n)^2}{16n^2},\quad
 s=64n^2/\log n,\quad e^{-s\lambda}\le n^{-4},\quad
 \operatorname{Tr}P_s\le (1-n^{-4})^{-N(n-1)}=1+o(1).
                                                                  \tag{DDR45}
\]
最后按每个高斯模的整数根取迹。此时 DDR44 也已失去端点信息。故一般分隔和有界的归一化 Hessian 不足以把 DEC62 中的检验代价直接删掉，甚至整带的全部热迹在 \(o(n^2)\) 也可趋一。这里 \(s/n\to\infty\)，与 DDR33 的线性时间相容。

### 7.3　只有两层时的线性时长

仍用 DDR41，令
\[
 A_0=4\log\log n,\quad A_n=2\log n,\quad
 g=\log(A_n/A_0),\quad A_j=A_0e^{gj/n},\quad
 \rho_j=e^{-(A_j-A_{j-1})/2}.
                                                                  \tag{DDR46}
\]
充分大的 \(n\) 下 \(g\sim\log\log n\)，\(\rho_j\) 递减，\(Nr_j^2=e^{A_j}\)。故端点 \(Nr_0^2=(\log n)^4\)。取 \(x=(X_{j-1},X_j)\)，\(1\le j<n\)。其协方差迹乘 \(\beta\) 为 \(v_{j-1}+v_j\)。对于 \(i=\max(1,j-1)\)，有
\(A_i-A_{i-1}=A_i(1-e^{-g/n})\ge A_j g/(4n)\)，且所有该差都趋零。于是
\[
 \lambda_j\ge1/(v_{j-1}+v_j)\ge A_jg/(16n),\qquad
 s=16n/g=o(n),\qquad
 Nq_s^2\le e^{-A_j}\le(\log n)^{-4}.                            \tag{DDR47}
\]
在所有这些位置共用同一个远端 \(B\)，每处远端的 DDR44 均趋于无信号。取任意固定小 \(\alpha>0\)，最终 \(s<\alpha n\)，故固定比例线性时间也同样失效。这否定一般情形下把 DEC67 原输出、原时长和高通过率全保留而删除分解条件的推断。它没有否定只验两层自身的 DDR1，也未证明 \(n/\log n\) 是最优时长。

## 8　直接回到 FN32b 的普通圆，只用一个预定位置

本节换成 [FN32b](../physical-front164/README.md) 原几何及其完整同史前提，保留普通 S1 全尾，**不用** DDR3 的可辨变号假设。时间长 \(4u_m\)，空间为 \(u_m(T,8,32)\)，\(T\ge1\) 为先给的整数。此处 \(N\) 是一周的时间格步数，取相容偶格，先沿原历史加细扩盒，再令物理层 \(m\) 增长，最后增 \(T\)。只读普通 Wilson 圆，硬号、残段及辅助样本均不用。

### 8.1　用一条正核的归一化列

记 \(\mathsf T\) 为含半磁权和点规投影的普通一步真核，已除自己的最大根。取正根 \(z_i\in(0,1]\) 及实正交本征函数 \(\phi_i\)，令
\[
 K_p=\operatorname{Tr}\mathsf T^p,\quad
 d_p(x)^2=\mathsf T^p(x,x),\qquad
 u_p(x)=\frac{(z_i^{p/2}\phi_i(x))_i}{d_p(x)},\quad
 \delta_j=K_{N-j}/K_N-1 .
                                                                  \tag{DDR48}
\]
\(p\) 取正整数。\(z_i^{p/2}\) 只在系数空间出现。按 [CI1–2](../physical-circle163/README.md)，\(u_N\) 是对径条件密度正平方根的本征基坐标。片边缘 \(\pi_N=d_N^2/K_N\)，每个 \(u_p\) 范数为一，点规不变。有
\[
 E_{\pi_N}|u_N\rangle\langle u_N|=\operatorname{diag}(z_i^N/K_N)
              \preceq K_N^{-1}1,\qquad
 E_{\pi_N}|u_N-u_{N-j}|^2\le\delta_j .                            \tag{DDR49}
\]
事实上内积至少 \(d_N/d_{N-j}\)，用 \(2(1-(1+r)^{-1/2})\le r\) 即得。核展开可先按有限格紧正核用对角展开，也可按乘积 Haar 的几乎处处版本作下列积分。

取相距 \(j\) 步的两片 \(X_0,X_j\)，真联合为 \(\mu_j\)。暂取正测度
\[
 d\nu_j=\frac{d_{N-j}(x)\mathsf T^j(x,y)d_{N-j}(y)}{K_N}\,dx\,dy,
 \quad
 \frac{d\mu_j}{d\nu_j}=\langle u_{N-j}(x),u_{N-j}(y)\rangle\in[0,1],
 \quad 1\le\|\nu_j\|\le1+\delta_j .                              \tag{DDR50}
\]
中间等式保留另一弧的真实核，质量上端来自 \(\|\mathsf T^j\|=1\)。这与 [WD11](../physical-ward130/README.md) 的相邻片比较同源。两片向量差平方的 \(\nu_j\) 积分为 \(2(\|\nu_j\|-1)\)。在 \(\mu_j\) 上给两端分别换回 \(u_N\)，用 DDR49 和三项平方界，得
\[
             E|u_N(X_0)-u_N(X_j)|^2\le12\delta_j .              \tag{DDR51}
\]

在 \(j=1\) 时将中间的时间连接键按同一个真实一步条件核补回 \(\mu_1,\nu_1\)。两测度的比仍为 DDR50。只在 \(\nu_1\) 下插入 DDR10，朝前或朝后均可，\(a_p\) 是旧片上的一条空间键，\(b_p\) 为经两条时间键搬回的下一片键。令 \(b_u(Z)=E_{\nu_1}[u_{N-1}(X_0)\mid Z]\)，条件期望按归一化后的 \(\nu_1\) 定义。给 \(Z\) 后，前因子依赖旧片，后因子依赖新片和时间键，故两端独立。用 \(u_{N-1}(X_1)\) 作外端预测，正交投影差给
\[
 \begin{aligned}
 \int|b_u(Z)-u_{N-1}(X_0)|^2\,d\nu_1 &\le 2\delta_1,\\
 \int_0^1\beta^{-1}\int|\nabla_z b_u|^2\,d\nu_1\,du&\le 2\delta_1 .
 \end{aligned}                                                    \tag{DDR52}
\]
次行是 DDR23 的零势版逐坐标求和。输入到终片的平方投影损失至多两片向量差平方积分。非概率底的质量两端同时保留。把 \(b_u(Z)\) 依给原格一步后的高斯噪声和 \(du\) 积掉，所得 \(B_1\) 只读相邻两片及连接键。因 \(\mu_1\le\nu_1\)，用 DDR11 的粗界 24 和 Jensen，
\[
 |B_1|\le1,\qquad
 E_{\mu_1}|B_1-u_N(X_0)|^2\le6\delta_1,\quad
 \beta^{-1}E_{\mu_1}|\nabla B_1|^2\le48\delta_1 .                 \tag{DDR53}
\]
\(B_1\) 在各点规变下不变，因 \(u_{N-1}\) 不变而桥的两条路径同向变换。以上可先对有限坐标使用，再按非负和取限。整段证明只用 \(\nu_1\) 制作列，下一步扩散的平衡律始终是真律。

### 8.2　原场的谱计数、原根回读及实际冷却

从任一预定位置起取连续 \(1\le l\le N/2\) 步。\(x\) 为这条时间带上的全部原边，每一片只保留一份。也可取任何包含它的原边集。令 \(\mu\) 为普通圆的真实边缘，\(\mathcal G,P_s\) 按 DDR12。把 DDR53 同移到各步取算术平均 \(B_l\)，置 \(F(x)=u_N(X_0)\)。每根边至多在两步的微分中出现，由 DDR51、53 得
\[
 E_\mu|B_l-F|^2\le36\delta_l,\qquad
 \mathcal E(B_l)\le96\delta_1/l,\qquad
 \varepsilon_\lambda:=72\delta_l+192\delta_1/(l\lambda).
                                                                  \tag{DDR54}
\]
这里 \(\mathcal E\) 对全部向量坐标相加。设 \(P_{\le\lambda}\) 为 \(\mathcal G\) 在点规不变空间的低谱投影，秩 \(N^{\rm inv}(\lambda)\) 含常数。由 DDR54，\(E|F-P_{\le\lambda}F|^2\le\varepsilon_\lambda\)。再由 DDR49，
\[
 \boxed{\qquad N^{\rm inv}(\lambda)\ge K_N(1-\varepsilon_\lambda).\qquad}
                                                                  \tag{DDR55}
\]
因为每个归一低根与 \(F\) 的向量内积平方至多 \(1/K_N\)。这是真正的根数下端，未用热迹代替低谱维数。

仅报**第一张片的点规轨道** \(Y=Y(X_0)\)，令 \(R_s(x)\) 为 DDR13 的本根回读。即使 \(l=1\)，此时也只在输出读第一片。对于任意 \(\lambda,s,M>0\)，
\[
 \boxed{\quad
 \Pr_\mu\{R_s(x)\le M\}
     \le4\varepsilon_\lambda+4M e^{s\lambda}/K_N .
 \quad}                                                         \tag{DDR56}
\]
给 \(Y=y\) 的纤维底为 \(\mu_y\)，在其上限制 \(R_s\le M\)。从 \(L^2(\mu)\) 以 \(P_{s/2}\) 到此限制底的算子乘其伴随，核为 \(p_s(x,x')\)，行和至多 \(M\)。对称及 Cauchy 给范数至多 \(M\)，故在低谱上反乘半步有
\(\int_{\{R_s\le M\}}|P_{\le\lambda}h|^2\,d\mu_y\le M e^{s\lambda}\|h\|^2\)。
低根连续，纤维条件底可以奇异。对 \(h(x)=\langle F(y),F(x)\rangle\) 使用，DDR49 给 \(\|h\|^2\le1/K_N\)。在该纤维上 \(h=1\)，且 \(P_{\le\lambda}h=\langle F(y),P_{\le\lambda}F\rangle\)。积分后若投影值小于 \(1/2\)，另由平方误差付 \(4\varepsilon_\lambda\) 即得。

令 \(x_s\) 为实际冷却场，\(Y_s\) 是它第一片的同一报告。在条件于共享起点后，亦可向两边各走独立的 \(s/2\)，两端的联合律相同。由平稳性，
\[
 \begin{aligned}
 E|F(x_s)-F(x_0)|^2&\le216\delta_l+576s\delta_1/l,\\
 \Pr\{\imath(Y_0:Y_s)<\log K_N-z\}
       &\le216\delta_l+576s\delta_1/l+4e^{-z}.
 \end{aligned}                                                    \tag{DDR57}
\]
首行在两端换成 \(B_l\)，用 \(2s\mathcal E(B_l)\) 及三项平方界。两单位向量若内积低于 \(1/2\)，平方差大于一。在独立积底，内积至少 \(1/2\) 的概率由 DDR49 至多 \(4/K_N\)，换回真联合的低信息事件即证。这里的 \(Y_0,Y_s\) 同时只是第一片报告，时间和 DDR56 不宜等同选取。

### 8.3　普通圆上的物理量词

以下用 [#107 (3)](../../2026-12-14/physical-mark107/README.md)、[M1–2](../physical-move119/README.md)、[FN1、32b](../physical-front164/README.md) 的全部前提。写 \(Z_m(t,x)\) 为以 \(u_m\) 计时长 \(t\)、空间 \((x,8,32)\) 的同史配分，\(A_m(x)\) 为其首指数。原限后
\[
 \log(K_{N/2}/K_N)\ \longrightarrow
 2A_m(T)+\log[Z_m(T,2)/Z_m(T,4)]\le C T \qquad(T\ge1).          \tag{DDR58}
\]
确实 M2 给 \(A_m(T)=q_m T+B_m(T)\le C T+C/T\)。以真谱得
\(Z_m(T,2)\le e^{(T-1)A_m(2)} Z_m(1,2)\)。由对数凸性，
\(Z_m(T,4)\ge Z_m(1,4)[Z_m(1,4)/Z_m(1/2,4)]^{2(T-1)}\)。
上述短盒普通配分均为 \(h_m+O(1)\)，各有下界一，故两比值一致有界。平台可很高，未将其加到 \(CT\)。在充分细格以放大后的常数覆盖取限余量，按归零热迹的对数凸性，
\[
 0\le\delta_j\le e^{C Tj/N}-1,\quad 1\le j\le N/2,\qquad
 \delta_1\le C' T/N .                                          \tag{DDR59}
\]

若 \(\limsup_m b_m>0\)，其中 \(b_m=u_m^4P(\infty,u_m,u_m,u_m)\)，按 FN32b 取共同子列 \(A_m(4)\ge a_*>0\)。每一固定整数 \(T\) 在这条子列上有
\[
 \lim_{\rm orig}\log K_N
       =\log Z_m(T,4)-4A_m(T)
       \ge 47a_* T/64-C/T .                                    \tag{DDR60}
\]
因此有固定 \(\gamma>0\)，对所有充分大固定 \(T\)，在此列的充分细相容格 \(\log K_N\ge\gamma T\)。给出三种**普通圆上的必要读数**。

1. 在一处预定的相邻双片及连接键上取 \(l=1\)。给任何固定 \(\eta>0\)，用 \(\lambda=C_\eta T/N\) 有 \(N^{\rm inv}(\lambda)\ge(1-\eta)K_N\)。在 DDR56 取 \(M=e^{\gamma T/2}\)，\(s=\alpha N\)，\(\lambda=\gamma T/(4\alpha N)\)，得
\[
   \Pr\{\log R_{\alpha N}\le\gamma T/2\}
        \le C_\gamma\alpha+4e^{-\gamma T/4}+o_{\rm orig}(1).
                                                                  \tag{DDR61}
\]
2. 取 \(l=T^2\)，每个固定 \(T\) 都只是有限个裸格步，物理宽度在原限内趋零。实际冷却时长直接取 \(s=N\)，输出仍只读首片。DDR57 给
\[
 \boxed{\quad
 \Pr\{\imath(Y_0:Y_N)<\gamma T/2\}
       \le C/T+4e^{-\gamma T/2}+o_{\rm orig}(1).
 \quad}                                                         \tag{DDR62}
\]
3. 取 \(l=\lfloor c_\eta N/T\rfloor\)，先取 \(c_\eta>0\) 充分小，再取 \(C_\eta\) 充分大，DDR55 给 \(N^{\rm inv}(C_\eta T^2/N^2)\ge (1-\eta)K_N\)。实际冷却在 \(s=c'_\eta N^2/T^2\) 可把 DDR62 的 \(C/T\) 换成 \(\eta\)，只需再选小 \(c'_\eta\)。

例如第 2 项给一条充分上端。令 \(I_{m,T,N}^{\rm cool}=I(Y_0:Y_N)\)，用两张报告的真联合和真边缘。若
\[
 \liminf_{T\to\infty}\ \limsup_{m\to\infty}
       \liminf_{\rm orig} I_{m,T,N}^{\rm cool}/T=0,              \tag{DDR63}
\]
就排除正峰，因为 DDR62 和真信息密度的负部至多 \(1/e\) 给同一物理子列上相反的固定正下端。亦可在 DDR63 只用 \(N^{\rm inv}(C T/N)\) 的对数，要求对任意固定大 \(C\) 均成立，测量支撑改为第 1 项。沿 [L1](../physical-scaling115/CLOSE.md) 所需全套假设，普通 S1 及 \(b_m\to0\) 才接回指定相。未证 DDR63，亦未从 \(b_m\to0\) 逆推辅助热流有此上端。此处不对 \(T\) 与裸格同时取极限，也不把普通圆对径片直接当成冷却场。

### 8.4　三个裸格步，保住普通圆的整个对数

这里进一步利用点规不变性。**在原限内，任一预定位置的三步时间带（四片及中间连接键），按单位系数冷却 \(N\)，只报第一片轨道，平均对数至少为 \(\log K_N-o_{\rm orig}(1)\)。** 一步带冷却 \(N/3\) 也成立。这个结论不要求正峰。关键是把移去一格的谱损失交给同一普通圆的谱熵，不必使时长依赖未知的峰高。

**把能量常数降到三。** 在 DDR52 中先卷去高斯，记
\(g_u(m)=E_N b_u(m+\sqrt{u(1-u)/\beta}\,N)\)。此处 \(E_N\) 仅表示高斯期望。把 \(l\) 步的 \(g_u(m_{j,u})\) 先作算术平均。对 \(u\) 使用下式中的密度 \(a\)，记加权平均为 \(\widetilde B_l\)。
\[
 t(u)=2\min(u,1-u),\qquad a(u)=\frac{2}{(1+t(u))^2},\quad
 \int_0^1 a=1,\quad
 \int_0^1 \frac{a}{1+t}=\frac34,\qquad
 \int_0^1 \frac{ta}{1+t}=\frac14 .                             \tag{DDR64}
\]
这里 \(t(u)\) 在 \(du\) 下均匀。DDR52 首行逐 \(u\) 成立，故仍有
\(E|\widetilde B_l-F|^2\le36\delta_l\) 及 \(|\widetilde B_l|\le1\)。

每步令 \(D_j\) 为 \(g_u\) 在 \(m_{j,u}\) 对整个四元数列的微分，置 \(H(u)^2=\sum_j\|D_j\|_{\rm HS}^2\)，先在固定的原格场计算。对空间键的微分，分前片与后片两个和，各和中每根空间键至多出现一次，权为 \(1-u,u\)，搬运等距。故 \(l\) 步**和**的空间微分范数至多 \(H(u)\)。对时间键的微分，固定一整步，右片每根空间键有两个端点，每点有六根邻接空间键，故时间键到三边搬回路径列的微分范数至多 \(\sqrt{12}\)。若 \(J_a,J_b\) 为按旧片顶点的无穷小点规变作用于前后两个路径列，时间键左乘的变化正为 \(J_b\)，而
\[
 D_j[(1-u)J_a+uJ_b]=0,\qquad
 \|D_j u J_b\|_{\rm HS}\le
       \sqrt{12}\min(1-u,u)\|D_j\|_{\rm HS}.                    \tag{DDR65}
\]
等式来自 \(g_u\) 在旧片点规变下不变。其后验输入 \(u_{N-1}(X_0)\) 不变，两条路径同时变换，高斯卷积亦等变。每个时间键只在一步中出现，故时间微分在 \(l\) 步之和中至多 \(\sqrt3\,t H(u)\)。

平方前先对 \(u\) 积分。分别对两项用 Cauchy，权为 \(a/(1+t),ta/(1+t)\)，得
\[
 \begin{aligned}
 l^2|\nabla\widetilde B_l|^2
 &\le \left(\int aH\right)^2+3\left(\int taH\right)^2
 \le\frac34\int a(1+t)^2H^2=\frac32\int H^2,\\
              \mathcal E(\widetilde B_l)&\le 3\delta_1/l .
 \end{aligned}                                                    \tag{DDR66}
\]
次行用 DDR52、条件 Jensen 及 \(\mu_1\le\nu_1\)，先在内闭区间积分再取型极限。DDR54–57 中相应的 \(96,192,576\) 可改成 \(3,6,18\)。

**谱熵支付这笔费用。** 取 \(p_i=z_i^N/K_N\)，\(\mathcal S_N=-\sum_i p_i\log p_i\)，\(b\ge1\)，\(L_b=\log K_N+b\)，\(\epsilon=e^{-L_b}\)，\(r=36\delta_l\)。对原本的 DDR13 首片轨道回读有
\[
 \begin{aligned}
 E_\mu\log R_s\ \ge\ \mathcal S_N-\frac{3s\delta_1}{l}
 &-2 e^{-b/2}K_{N/2}/K_N\\
 &-L_b(2\sqrt r+r)-2\sqrt{2r} .                               \tag{DDR67}
 \end{aligned}
\]
证明时用 \(F\) 构造 DDR16 的 \(A=FF^\top+\epsilon 1\)，\(M=E FF^\top=\operatorname{diag}(p_i)\)，对数算子序却作用在可微的 \(\widetilde B_l=B\) 上。前者只读首片，后者可读整带。系数 Hilbert 空间可分，\(\epsilon>0\) 固定，DDR16 的向量平方证明直接适用。令 \(D=-\log(M+\epsilon 1)\)，则 \(\|D\|\le L_b\)。得到
\[
 E\langle B,DB\rangle
 \le s\mathcal E(B)+E|B|^2\log R_s+
          L_b E|B-\langle F,B\rangle F|^2 .                      \tag{DDR68}
\]
右端沿 \(F\) 的 \(-\log(1+\epsilon)\) 已舍掉。左端由 \(B\) 换回 \(F\) 至多损失 \(2L_b\sqrt r\)。由 \(\log(1+y)\le2\sqrt y\)，
\(E\langle F,DF\rangle\ge\mathcal S_N-2\sqrt\epsilon\sum_i\sqrt{p_i}\)。
最后一项的平方期望至多 \(r\)。中项换到无权平均只须上控 \((1-|B|^2)(\log R_s)_-\) 的期望。DDR18 给负部二阶矩至多二，且 \(1-|B|^2\le2|B-F|\)，得 DDR67。

写 \(W_i=-N\log z_i\ge0\)。在每个固定 \(m,T\) 上 \(E_p e^{W/2}=K_{N/2}/K_N\) 有界，故
\[
 \mathcal S_N=\log K_N+E_p W,\qquad
 0\le N\delta_1-E_p W
 \le\frac1{2N}E_p(W^2 e^{W/N})
 \le \frac{C}{N} K_{N/2}/K_N,\quad N\ge4 .                    \tag{DDR69}
\]
最后一步只用 \(\sup_{w\ge0}w^2 e^{-w/4}<\infty\)。此处不可用一个平台相关的大常数让 \(T\) 追随裸格。固定 \(m,T\)，令 \(l=o(N)\) 为正整数，\(0<\theta\le1\) 固定，则 \(\delta_l\to0\)，\(\log K_N\) 有界。先取原限再令 \(b\to\infty\)，得
\[
 \boxed{\quad \liminf_{\rm orig}
   \left[E_\mu\log R_{\theta lN/3}
          -\log K_N-(1-\theta)E_p W\right]\ge0 .\quad}           \tag{DDR70}
\]
若取原限时格距和外盒有嵌套次序，先以固定 \(b\) 在各层用 DDR67–69，按相同嵌套次序最后删 \(b\)。对角发散也不妨碍此单向式。

可把检验进一步写成只见首片两份报告的回读。按 DDR13 设
\(\overline R_s(y)=\int R_s(x)\,d\mu_y(x)\)。这是从首片条件平衡启动后再报首片的密度对角，\(\overline R_s\ge1\)，由半步平方可见。再由 Jensen，\(E\log\overline R_s\ge E\log R_s\)，DDR70 同样成立。特别，固定三步及 \(s=N\) 后，下式是排除正峰的一个充分条件。
\[
 \liminf_{T\to\infty}\limsup_{m\to\infty}
      \liminf_{\rm orig}\ T^{-1} E\log\overline R_N=0 .         \tag{DDR71}
\]
此时 \(N\) 是时间格数，DDR60 给相反方向的严格正下端。也可把 \(E\log\overline R_N\) 换为较小的 \(E\log R_N\)，这里没有逐点大小关系。两者指在本报告处评价的密度，实际冷却两端的联合信息用 DDR62 的另一带宽。不曾证明 DDR71，尤其未由第一片的低根数上端反推 DDR71。

### 8.5　只在首片上计数，或对实际冷却作有界判别

**压回首片的根数。** 在 DDR55、66 中令
\(Q_\lambda=C_Y^*P_{\le\lambda} C_Y\)，仍取第一片轨道 \(Y\)。这是有限秩正压缩。令
\(\varepsilon=72\delta_l+6\delta_1/(l\lambda)\)。则每个 \(0<\eta<1\) 有
\[
 \#\{\operatorname{spec}(Q_\lambda)\ge1-\eta\}
     \ge K_N(1-\varepsilon/\eta).
                                                                  \tag{DDR72}
\]
按重数计。将 \(F_i\) 除以 \(\sqrt{p_i}\) 就是 \(Y\) 上的一组正交单位列 \(f_i\)，由 DDR49。DDR54 及 DDR66 表明 \(\sum_i p_i\langle f_i,(1-Q_\lambda) f_i\rangle\le\varepsilon\)。故 \(1-\eta\) 以下的谱投影只占至多 \(\varepsilon/\eta\) 的这部分总权，余下每个方向至多占 \(1/K_N\)。又 \(C_Y^*P_s C_Y\succeq e^{-s\lambda} Q_\lambda\)，故首片真正的冷却转移算子至少有同样多数的根不小于 \((1-\eta)e^{-s\lambda}\)。未假定压回的转移算子按 \(s\) 组成半群。

**有界判别。** 在 DDR57 的实验上抽两份独立的 \((Y_0,Y_s)\)，分别记作 \((Y_0,Y_s),(Y'_0,Y'_s)\)。判别保留配对和只交换冷却后两份报告的两张表，令 \(\mathcal R^{\rm cool}\) 为其两倍等先验最优错误率。给任意 \(0<d<1\)，有
\[
 \mathcal R^{\rm cool}\le
 \frac{216\delta_l+18s\delta_1/l}{2d}
       +\frac{1}{K_N(1-d)^2}.                                  \tag{DDR73}
\]
只考察第一行，若两列 \(F\) 内积至少 \(1-d\) 就判原配对。真配对的失守率由 DDR57 首行和 DDR66 给出，换配对后这一行独立，DDR49 和临界内积的平方给后项。最优错误率的定义不要求实际算出 \(F\)。

例如 \(s=N,\ l=\lfloor\sqrt N\rfloor\)，在固定 \(m,T\) 先取原限再送 \(d\downarrow0\)，得
\[
 \limsup_{\rm orig}\mathcal R^{\rm cool}
           \le \lim_{\rm orig} K_N^{-1}
           = e^{4A_m(T)}/Z_m(T,4).                              \tag{DDR74}
\]
若有正峰，沿 DDR60 的同一物理子列，右侧随 \(T\) 至多 \(e^{-\gamma T}\)。固定 \(l=T^2\) 取 \(d=1/2\) 也有 \(C/T+4e^{-\gamma T}\) 的上端。因此在任一种带宽上，如能证明
\(\limsup_{T\to\infty}\liminf_{m\to\infty}\limsup_{\rm orig}\mathcal R^{\rm cool}>0\)，亦足以排除正峰。这里仅有一个方向。冷却后仍保留的细格资料可能额外帮助判别，未证普通圆无正峰时这个新误差趋一。

## 9　物理边界与复算

以下对照依 [DBD §10](../physical-band196/README.md)、[DEC §7](../physical-echo197/README.md) 的各自历史。没有从非紧实链外推四维结论。

* 紧致 \(U(1)\) 在逐固定盒先取 \(\beta=B_0\log(1/a_{\rm lat}),\ B_0>8\) 的对照中，伴随作用平凡。保留磁分量，\(c_j=\coth(\pi j/32)\) 时一色和三独立色的三时归一比上端分别为 \([4c_1c_3/(c_1+c_3)^2]^q<1\)，\(q=1,3\)。故该标定没有 DDR2 的平坦输入。
* 三色自由 Maxwell 固定耦合并保留整数电磁通量。空间 \((x,Y_0,Z_0)\)、热长 \(\rho x\) 下先逐形状连续化。纵模有 \(a_{\rm lat} E=2\operatorname{arsinh}(\sin(\pi a_{\rm lat}/x))\)。同比方形时 \(Y_0 E\to2\pi\)，反动量对 \(4\pi<32\)。固定 \(Y_0,Z_0\) 仅增 \(x\) 时 \(Y_0 E\to0\) 而热秩有界。固定 \(Z_0\) 同增 \(x=Y_0\) 时通量约为 \([x/(\rho Z_0)]^3\)，三时比 \(64/27\)。三种几何不能换用。
* 等边共形窗口若归零普通热迹有正有限极限，则 \(X\) 有界。两根 \(u,v>0\) 重数 \(a,b\) 对三迹差的贡献为 \(abuv(u-v)^2\)。形式两圈 \(2-40u\) 的零点 \(1/20\) 不确证伴随 Banks–Zaks 相。热边界 \(\mathcal N=4\) 还要检查平坦方向、普通迹及换轴反周期条件。有效物质行列式和超迹均未代入 DDR9。
* 三维 Ising 解禁闭临界中 \(Z_c=1/T_c\) 固定，\(Z_c/u_m\to0\)。固定裸层数则 \(N_\tau a_{\rm lat}\to0\)。两者都少了同比例的四边工作圆。
* UV 下 \(4\sin^2(\pi/L)\ll1/\beta\)，换回物理平方单位还乘 \(a_{\rm lat}^{-2}\)。波数 \(\pi/2\) 的正余弦对平方和相同，辅助根仍可为 \(8\sin^2(\pi/4)=4\)。径向桥、条件热流和物理热时间分开。原 (29)、(54)–(60) 的同参双根、整色逐对保和、原号减交换号、共同 Gram、两片可见、正窗与乘子导数、按面次序的色括号及混合项都保留。DDR11 的局部微分界不给 (59) 的带乘子平方距离矩，DDR33 不给 (60) 在 \(XL^2\) 时的原号失配。

仍未证任一所需四维热流上端。未排除全部不可辨号、固定号或三维零动量堆积，未越过单尺度 32，未证明指定相质量间隙。

## 10　离线复算

同目录运行

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean
~~~

[check.py](check.py) 复核四次方、三表后验比、矩形角点和有序四元数路径，另用非对易矩阵验 DDR16–20。连续一维高斯桥用线性势的精确条件指数矩和数值微分交叉核 DDR23–25。在独立的有限可逆链上通过矩阵指数与差商积分复算带势传播、同根指数矩和交换配对。再验两元轨道上的软报告、计数积分、两类实链的真实精度矩阵和物理标定。另在首根非常数的正核上复算普通圆真联合、归一化列、条件桥、首片纤维限制、谱熵修正、压缩根数和配对错误率，在三维周期片上核点规微分，并核 DDR66 两次 Cauchy 同时取等的权。数值检查不模拟无界的四维原历史。

[Audit.lean](Audit.lean) 用 Lean 4.32.0 核查 122 条标量与有限和结论，含四次方合并、分隔费用、加权熵及谱和、逆时长选组、实链常数、普通圆投影损失、点规加权、谱熵和冷却时长。脚本将警告作错，逐条核对公理，只准标准环境的命题外延、选择与商。算子序、测度、布朗桥方程、极限及物理适用性由正文论证。
