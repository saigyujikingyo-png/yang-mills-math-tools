# 第 495 号　原立方末下穿的选址与压强回升

2026-12-31。条件稿。设 A277.4 低窗计数发散。在同一史上保留实际 \(Z=2X\) 的末下穿。

**[附页的逐类计数 (18)–(19)](Sharp.md)。** 原峰上只需 \(a-b\to0\)，可保留 Transfer486 (47) 的全部模数和平方指数。若缺压不小，附页另按 \(b\) 计热时一的权，区分原峰位置和同一高秩段内改选 \(b\) 的末下穿。

* 对固定整数 \(m\)，若该点的 \(B(1)=a-b\) 有正下端，三向无限压强 \(p\) 在随后一段**有固定宽度**的实尺度上必须亏损，式 (4) 给显式宽度和积分。式 (5) 允许从一批末下穿中选出同一个固定实参数反复使用，另给出进入 #324 的速率条件。
* 每次从低压回到标记上升所需的高度，都要支付 \(\int p(u)\,du/u\) 的固定正量。即使 \(p\) 不可积，若它在一列回升区间上一致趋零，每个中间高度 \(\lambda\) 都必须在同一列区间内出现，且有整张 \(Q(y,z)=\lambda/(yz)^2\) 的固定形状极限。式 (11) 用有限倍率、有限形状给出排除这种回升的条件。
* 对这种极限，给出 \(a-b\) 的上端和两端取等的后果。式 (13) 还给出无需整史平台的局部排除。仅用尺度上界无法强迫某个原立方接触，第六节给出单一标量压力反例。

## 一　前件与所用限序

沿 [#277 A277.1–7](../physical-peakrelay277/README.md)。四维各向同性纯基本表示 \(SU(2)\) Wilson 史，正边概率 Haar，反边取逆，每个正面一次 \(\exp[-\beta_{\rm W}(1-\operatorname{ReTr}U_f/2)]\)。保留真实时间键、完整 Gauss 迹、整数重数、真平移、通量、换轴和指定支撑相。各行按实际四体积乘同一密度减法。用普通 S1 全尾、A277.2 固定正紧盒上端、A277.4 堆积反设，以及带标记聚点谱和 [#116 R18](../physical-pos116/README.md)、[S5](../physical-spectra116/RECORDS.md) 的上升引理。相应上游若要求无严格有限初值，沿用该反设。

每批先固定有限物理菜单、分母、同奇偶整步、精度。依原提取在各原外盒内加细，再扩外盒。得到相容实表后才升物理层。在表上用 [#85 P1–3](../../2026-12-12/physical-thermal85/PRESSURE.md) 及其横轴条件读连续尺度和相继无限边。每个紧段上的积分、最值可在表上用有限网逼近。各固定形状子列先过层极限，后取辅助长边极限。P3 的平方衰减保证这些连续极限的无穷端与各层已取的无穷端相合。这里没有在一只原格上使用分数步核。

写 \(P_u(\ell)=u^4P(u\ell)\)，
\[
 a(u)=P_u(\infty,1,1,1),\quad b(u)=P_u(\infty,\infty,1,1),
 \quad p(u)=P_u(\infty,\infty,\infty,1),\quad B_u(1)=a(u)-b(u).
\]
于是 \(0\le p\le b\le a\le C\)。本文的 \(b\) 是 S5 的 \(q\)，勿与 A277.3 的短时校准差混用。立方用自身边长计时，\(X(u)=Z_u(1)^2/Z_u(2),\ L(u)=\log X(u)\)，首热指数为 \(a(u)\)。令 \(u_j=2^ju_0\)，在 \([u_j,2u_j]\) 一致有 \(X=h_j+O(1)\)。

由 A277.4–7 与 S5，可取任意晚的闭区段 \([H_n,E_n]\)，满足
\[
 b(H_n)\ge\eta>0,\quad a(E_n)\to0,\quad
 \inf_{[H_n,E_n]}X\to\infty.                                      \tag{1}
\]
确实在移过固定层的低压终点，整数 \(M_j=h_j+O(1)\) 发散，增量有界。向前回溯最后一个 \(M_r\) 不超过终点一半的层，\(M_{r+1}>M_r\)，S5 给 \(b(u_{r-k})\ge\eta\)。直接取这个起点。可以归纳地令 \(E_n<H_{n+1}\)。回升段 \([E_n,H_{n+1}]\) 的内部尚无发散秩下端。

## 二　直接在原立方选末下穿

选固定 \(0<c_0<c_1<\eta\)，\(1/c_1\) 充分大。每个 \(c\in I=[c_0,c_1]\) 对应 \(m=1/c\)。先固定 \(m\)，用 [#302 Heat (13)](../physical-peakturn302/Heat.md) 的连续位置
\[
 U_n(c)=\max\{u\in[H_n,E_n]:Z_u(L(u)/c)=2X(u)\}.                 \tag{2}
\]
开头超过、末端低于，且在整段 \(Z_u(2)<2X(u)\)。证明见 A277.9–10，\(F\) 换成 \(Z\) 的对数费用 \(O_I(L/X)\)。各估计对 \(I\) 一致。由热时凸性，较小的 \(c\) 对应严格较后的末点，参见 [#319 Selection](../physical-coldgap319/Selection.md)。设 \(U=U_n(c)\)，则
\[
 |a(U)-c|\le C_I/L(U),\qquad
 a(v)\le c[1+\log 2/L(v)]\quad(U\le v\le E_n).                    \tag{3}
\]
第一条由 A277.9，第二条只保留第一根。每个固定 \(c\) 用最近的 A277.8 网格点及该层定时，空间相对误差 \(O(1/X)\)，\(T=L(U)/c+O_I(1/X)\)，\(a,b,p\) 误差均 \(O(1/X)\)。后者由 \(xyzP_u(\infty,x,y,z)\) 的逐轴凸性和统一紧盒割线，依次除旁观长边再取极限也给 \(yzP_u(\infty,\infty,y,z)\)、\(zP_u(\infty,\infty,\infty,z)\) 同一性质。因此三量对 \(\log u\) 在尾部都有共同 Lipschitz 上端 \(K\)。

**固定整数也能检验的条件。** 固定 \(W>0\) 足够小，逐层均有 \(U e^W\le E_n\)，由 (3)、\(a(E_n)\to0\) 和 \(K\) 即得。对 \(0<d<W\) 取
\[
 D_n(c)=\int_0^W[c-p(Ue^s)]_+\,ds,\quad
 \Delta=[c-p(U)]_+ .
\]
由 P3，\(p(Ue^s)\le e^{2s}p(U)\)，故有
\[
\begin{split}
 a(U)-p(U)&\le C_I/L(U)+c-e^{-2d}p(Ue^d),\\
 D_n(c)&\ge c w-\tfrac12(c-\Delta)(e^{2w}-1)
                 \ \ge\ \tfrac12\Delta w,\quad
 w=\min\{W,\tfrac12\log[c/(c-\Delta)]\}.
\end{split} \tag{4}
\]
第二行在 \(\Delta=0\) 时读零，在 \(\Delta=c\) 时取 \(w=W\)。最后一步用凹函数 \(c-(c-\Delta)e^{2s}\) 在 \([0,w]\) 上的端点弦。于是
\(0\le B_U(1)\le a(U)-p(U)\le C_I/L(U)+C_{I,W}\sqrt{D_n(c)}\)，因 \(w\ge\min(W,1/2)\Delta/c\)。若 \(B_U(1)\ge\epsilon\)，充分晚时 \(\Delta\ge\epsilon/2\)，上述区段前半的亏损至少 \(\epsilon/4\)。这条下端也适用于缓慢降低的 \(p\)，没有以 \(p\) 的单调性代替 \(p(u)/u^2\) 的单调性。

**从一段可选位置中固定参数。** 若只愿使用整数 \(m\)，取 \(I\) 中允许的倒整数上的非空有限概率分布 \(\nu\)。若允许实数，取 \(I\) 上归一 Lebesgue 测度。令 \(U=U_n(c)\)，有
\[
\begin{array}{ll}
 \liminf_n\int_I D_n(c)\,d\nu=0
     &\Longrightarrow\quad a(U)-p(U)\to0,\\
 \liminf_n\int_I L(U)^2 D_n(c)\,d\nu<\infty
     &\Longrightarrow\quad T[a(U)-p(U)]=O_c(1).
\end{array}                                                         \tag{5}
\]
第一行对几乎每个固定 \(c\) 沿一个公共子列成立，第二行对几乎每个固定 \(c\) 沿可依赖它的子列成立。\(U_n\) 单调可测。第一行取积分可求和的子列，第二行用 Fatou 于达到下极限的子列，均代入 (4)。实数版本取实 \(m\) 只在标量时长 \(mL\) 与网格定时的乘数上使用，(2)–(4) 和 #302 的末下穿论证均无需其为整数。连续平均不能单凭零测集论证选出预定整数。若随后送 \(m\to\infty\)，须对趋零的各段 \(I\) 分别核对前件，再在每个固定参数选足够晚的峰。

第一行让 [#329 Pressure (1)](../physical-propagate329/Pressure.md) 的启动条件 \(b\ge b_0>0,\ RB(1)\le C_0\) 成立，可取 \(R=1/B(1)\) 或在零差时任意大。第二行经取子列还给 [#324 Contact (C1)–(C2)](../physical-contact324/Contact.md) 的有限两级速率。各处保留所引稿的其余输入。只得第一行不能把固定形状谱的重数移到 \(1/T\) 窗。

## 三　大缺压的后续代价

令点表示对 \(\sigma=\log u\) 求导。[#108 P2](../../2026-12-14/physical-windcheck108/PRESSURE.md) 已给二进倍率上界。由 P3 逐边取凸组合，任意实 \(r\ge1\)、\(q=r^{-2}\) 都有
\[
 \begin{split}
 p(ru)&\le r^2p(u),\\
 b(ru)&\le b(u)+2(r^2-1)p(u),\\
 a(ru)&\le q a(u)+3(1-q)b(u)+3r^2(1-q)^2p(u).
 \end{split}
\]
因此几乎处处
\[
 \dot p\le2p,\qquad \dot b\le4p,\qquad \dot a+2a\le6b.              \tag{6}
\]
将第二式积分，代入第三式的积分因子解，得对任意 \(v>u\)、\(q=(u/v)^2\)
\[
 \begin{split}
 b(u)&\ge b(v)-4\int_u^v p(s)\,d\log s,\\
 a(v)&\le q a(u)+3(1-q)b(u)+
     12\int_u^v[1-(s/v)^2]p(s)\,d\log s.
 \end{split} \tag{7}
\]
以 \(p(s)\le(s/u)^2p(u)\) 代回，最后一项恰是 P2 的末项。完整曲线有时给严格改进。

例如在同段固定 \(c>c'\) 的两只末下穿 \(u=U_n(c),v=U_n(c')\) 上，若第一只的 \(b/a\le\rho<1/3\)，末项是 \(o(1)\)，且 \(c'/c>3\rho\)，则
\[
             \limsup_n v/u\le\sqrt{(1-3\rho)/(c'/c-3\rho)} .
\]
这时 [#319 Cold §3](../physical-coldgap319/Cold.md) 所需的紧倍率由压力本身保证。此推论没有把固定跨度上 \(p\) 小当成未知跨度上积分小。

**回升积分的下端。** (1) 的未来有反复的高点。故每个晚点均有 \(a,b,p>0\)，否则 (6) 与 \(p\le b\le a\) 断绝未来回升。例如 \(p=0\) 后 \(p\) 恒零，\(b\) 非增，遇到趋零的 \(a(E_n)\) 后不可能再达 \(\eta\)。对任意 \(u<v\)，直接积分有
\[
 \begin{split}
 4\int_u^v p/b\,d\log s&\ge\log[b(v)/b(u)],\\
 \int_u^v(6b/a-2)\,d\log s&\ge\log[a(v)/a(u)].
 \end{split} \tag{8}
\]
特别地，从实际末点 \(U=U_n(c)\) 至后一个 \(H_{n+1}\)，第一行右端至少
\(\log[\eta/(a(U)-B_U(1))]\)。在 \(B_U(1)\ge\theta a(U)\) 的分支，较只用 \(b(U)\le a(U)\) 多出 \(\log[1/(1-\theta)]\)，\(0<\theta<1\)。不必有紧倍率。再取 \(u=E_n,v=H_{n+1}\)，结合 (7) 得
\[
 \begin{split}
 \int_{E_n}^{H_{n+1}}p(s)\,d\log s&\ge(\eta-a(E_n))/4,\\
 \int_{\{E_n<s<H_{n+1}:\ b(s)>a(s)/3\}}d\log s
                          &\ge\tfrac14\log[\eta/a(E_n)] .
 \end{split} \tag{9}
\]
因为第二行所用的正部至多 4。各区间互不相交，故
\(\int^\infty p\,d\log s=\infty\)，等价于 \(\sum_{j\gg1}p(u_j)=\infty\)。在每个二进段内，\(p(u_{j+1})/4\le p(s)\le4p(u_j)\)。于是可排除任何对数可积的尾支，包括 \(p(s)\le C(1+\log(s/u_0))^{-1-\epsilon}\) 及按二进层求和有限的稀疏尖峰。即使把检验限制在这些回升段上，只要有一子列积分上极限小于 \(\eta/4\) 也已矛盾。

## 四　回升时 \(p\) 一致小时的形状

设一列回升段 \(J_n=[E_n,H_{n+1}]\) 上 \(\epsilon_n=\sup_{J_n}p\to0\)。全尾 \(p(u)\to0\) 是充分条件。固定任意 \(0<\lambda<\eta\)，任选 \(0<\delta<\min(\lambda-a(E_n),\eta-\lambda)\)。取 \(b\) 首达 \(\lambda+\delta\) 的位置 \(v\) 和在此之前末达 \(\lambda-\delta\) 的位置 \(u\)。由 (6)
\[
 \log(v/u)\ge\delta/(2\epsilon_n),\qquad |b(s)-\lambda|\le\delta
 \quad (u\le s\le v).
\]
取 \(\delta=\sqrt{\epsilon_n}\)，令 \(V_n=\sqrt{uv}\)，则 \(b(V_n r)\to\lambda,\ p(V_n r)\to0\) 在 \(0<r<\infty\) 的每个紧段一致。每个固定有限批不同的 \(\lambda\) 可在同一列 \(J_n\) 中按升序同时实现。任意两只这样选的中心倍率趋无穷。这里没有让每个 \(\lambda\) 共用一只空间。

更定量地，记 \(Q_V(y,z)=P_V(\infty,\infty,y,z)\)，\(F_V(y,z)=(yz)^2 Q_V(y,z)\)。固定 \(R>1\)，在 \(V[R^{-1},R]\subset[u,v]\) 时，对 \(R^{-1}\le y,z\le R\) 有
\[
             |F_V(y,z)-\lambda|
             \le\delta+2(R^4-1)\epsilon_n.                        \tag{10}
\]
确实由 P3，在 \(t\le y\) 时
\[
 F_V(y,z)-F_V(t,z)
      \le (y^2-t^2)z^2P_V(\infty,\infty,\infty,z)
      =(y^2-t^2)p(Vz)/z^2 .
\]
从左下角逐边走到目标点给上端，再走到右上角给下端。角点即 \(b(V/R), b(VR)\)。由此
\[
                Q(y,z)=\lim_n Q_{V_n}(y,z)=\lambda/(yz)^2
                         \quad(y,z>0).                             \tag{11}
\]

**有限形状可以排除的分支。** 例如给定一个中间高度 \(\lambda\)、\(R>1\)、精度 \(\tau>0\)，固定有限个边对 \(\mathcal F\subset[R^{-1},R]^2\)。若每个充分晚的 \(V\) 只要 \(|b(V)-\lambda|\le\tau\)，就有
\(\max_{\mathcal F}|F_V(y,z)-b(V)|\ge\tau\)，则每个晚回升段的 \(\sup p\) 必有统一正下端。显式地，取 \(0<\delta<\min(\lambda/2,\eta-\lambda,\tau/4)\)，若
\[
 0<\epsilon_n<\min\{\delta/(4\log R),\ \tau/[4(R^4-1)]\},
\]
则上述中点 \(V_n\) 已违反该检验。甚至只取一对 \((1,R)\) 即可。仅有 \(p\) 积分发散并不提供此正下端。检验若只在 \(h\to\infty\) 的层上成立，仍须另处理 \(J_n\) 内秩有界的中心列。


## 五　缺压端点与一个局部排除

在 (11) 中另取共同紧盒子列，记
\[
 A(x,y,z)=\lim_n P_{V_n}(\infty,x,y,z),\qquad
 a_*(r)=r^4A(r,r,r).
\]
由 P3，\(x^2[A(x,y,z)-Q(y,z)]\) 随 \(x\) 非增。因此
\[
 \mathcal D(x,y,z)=\lambda(x^2+y^2+z^2)-(xyz)^2 A(x,y,z)
\]
逐轴非减。趋原点的对角值为 \(r^2(3\lambda-a_*(r))\to0\)，因 \(a_*\le C\)。又 \(A\ge\max\{Q(y,z),Q(x,z),Q(x,y)\}\)。于是
\[
 \begin{split}
 0\le\mathcal D&\le\lambda(x^2+y^2+z^2-\max\{x^2,y^2,z^2\}),\\
 \lambda\le a_*(r)&\le3\lambda,\qquad
                   0\le a_*(r)-\lambda\le\tfrac23 a_*(r).
 \end{split} \tag{12}
\]

**大缺压端。** 若某个 \(r\) 有 \(a_*(r)=3\lambda\)，则 \(\mathcal D=0\) 在 \((0,r)^3\) 上成立。若用 A277.2 的普通正谱和 [#302 Cone §3](../physical-peakturn302/Cone.md)、[Stratum483 §三](Stratum.md) 的固定形状行列式，则事实上 \(\mathcal D\equiv0\)。在该开立方内
\[
        f(x,y,z)=\lambda\big[x/(yz)+y/(xz)+z/(xy)\big]
\]
是首热指数。正解析图在全正域处处远离局部的零窗。将图代入正谱的行列式，逐轴用恒等定理可延拓为全域的一份根。具体地，可用 [#319 Exchange §2](../physical-coldgap319/Exchange.md) 的无标记行，取 \(F(t)=e^{\gamma t}(1-e^{\gamma t})^2\)，代入 \(w=1/F(f)\)。在每个目标点预选 \(\gamma>0\) 使 \(F(f)\) 不等于别的极限指数之像，禁值至多可数，按该 \(\gamma\) 再提取。正指数的上端 (12) 保证这份根仍为首根。整个延拓只需固定形状正谱，未将零窗写成离散迹。

**接触端及局部排除。** 以下可脱离回升段，直接在某一只原立方末下穿的单位 \(V_n\) 上使用。设某一开段 \(J\ni s>0\) 内有 \(b(V_n r)\to\lambda>0,\ p(V_n r)\to0\) 对每个 \(r\in J\) 成立。紧段 Lipschitz 与 (10) 的角点论证给 \(Q(y,z)=\lambda/(yz)^2\) 于 \(J^2\)。在 [Stratum483 §§二至五](Stratum.md) 的固定形状谱前件下有
\[
  s^4A(s,s,s)=\lambda
    \quad\Longrightarrow\quad
  Q(y,z)\ge \lambda/(yz)^2\quad\text{对全部 }y,z>0.                \tag{13}
\]
确实，左式为正接触。Stratum483 的邻域结论给 \(y,z\) 在 \(s\) 附近时，\(xyzQ(y,z)=\lambda x/(yz)\) 对所有 \(x>0\) 是热指数。按上段行列式先后沿 \(y,z\) 延拓，故所有 \(x,y,z>0\) 都有此根。先用 \(A\) 上控密度，后送 \(x\to\infty\) 即得 (13)。即使中心取自回升段，Stratum483 该步也仅用正接触、紧盒谱、真换轴和 P3，未用末下穿斜率或热秩发散。必要时逐点用进一步子列反证。若还用其标记输入，三组轮换图都有真全零动量，一般点互异，碰撞点由连续性计足重数。

因此若在另一个固定倍率 \(t>0\) 上 \(\limsup b(V_n t)<\lambda\)，则原位置 \(V_n s\) 的缺压有严格正下端。否则沿缺压趋零子列提取，(13) 给 \(t^4Q(t,t)\ge\lambda\)，矛盾。这条排除不要求 \(t\) 在平台邻域内。反过来如果仅在中间高度看到 (11)，还不能选出接触点。回升段和末下穿段须分别验明。

## 六　单张标量表的检验

下例在整条实轴上同时具有 \(p(u)\to0\)、\(a\) 的任意晚低点、\(b\) 的任意晚高点、P3、逐轴凸性和同一压力的单位变换，却有 \(B_u(1)/a(u)\ge1/3\) 处处成立。它没有提供四向整数热谱、真实标记上升或 Wilson 历史。它只检验单靠压力尺度和选址能走到哪里。

对 \(t,s\in\mathbb R\) 定义
\[
 \begin{split}
 N(t)&=100+\log(1+e^t),\quad g(t)=10/N(t),\\
 h(t)&=(1+\sin(\log N(t)))/2+10/N(t),\\
 m(t,s)&=\begin{cases}
       \min(t,s),& |t-s|\ge1,\\
       (t+s)/2-[1+(t-s)^2]/4,& |t-s|<1 .
       \end{cases}
 \end{split}
\]
此处 \(h,m\) 只表示两个函数。四根边 \(x_i\) 上写 \(t_i=\log x_i\)，取
\[
 P(\mathbf x)=\sum_i g(t_i)x_i^{-4}
       +\sum_{i<j}h(m(t_i,t_j))(x_i x_j)^{-2}.
\]
放长一边删去含该边的各项。核对 \(x=e^t\) 这一边。因 \(N\ge100,\ 0<N'<1,\ 0<N''\le1/4\)，
\[
 g'\le0,\quad |g''|\le g,\quad
 h\ge10/N,\quad |h'|\le0.6/N,\quad |h''|\le0.2/N.
\]
又 \(0\le m_t\le1,\ |m_{tt}|\le1/2\) 在各开片成立，一阶导连续。\(m_t\ne0\) 时 \(t-s\le1,\ 0\le t-m\le1\)。对 \(x^2(P-P|_{x=\infty})\) 求 \(t\) 导并乘 \(x^2\)，单项给 \(g'-2g\le-20/N(t)\)，各对项给
\(e^{2(t-s)}h'(m)m_t\le 6/N(t)\)，至多三项。因此 P3 成立。对 \(xP\) 求 \(x\) 二阶导，单项的符号由 \(g''-7g'+12g\) 给出，对项由
\(h''(m)m_t^2+h'(m)(m_{tt}-3m_t)+2h(m)\) 给出，均为正。其余项为仿射。跨片处一阶导连续。

在 \(t=\log u\) 写 \(H=h(t-1/4)\)，则
\[
 p=g(t),\quad b=2g(t)+H,\quad a=3g(t)+3H,\qquad
                 \tfrac13\le b/a\le\tfrac23 .
\]
沿 \(\log N(t-1/4)\) 使正弦取正负极值的两列分别出现高、低点。在 \(a\to c>0\) 的每条晚列上，\(b/a\to1/3\)，\(p\to0\)。故即使可任选实 \(c\)、任选标量水平的最后下降位置、任意晚复用该水平，仍达不到固定正高度的接触。这也核对了 (12) 上端的常数。

## 七　与旧稿的分界及三类对照

* [#108 P2](../../2026-12-14/physical-windcheck108/PRESSURE.md) 已含逐倍率估计，(6) 是其实轴微分形式。[#302](../physical-peakturn302/Heat.md) 与 [#319](../physical-coldgap319/Selection.md) 已有末下穿及排序。多峰和改形选址另计。本稿保留原立方，按同一史上实际末下穿的随后实段检验 (4)–(5)，并在各次堆积之后反向检查标记上升的回升段 (8)–(11)。
* [Stratum483](Stratum.md) 已处理正接触后邻域和计重。这里 (13) 多用局部平台给出的显式解析式，将一侧压力的下端移到全部正倍率。[#324](../physical-contact324/Contact.md)、[#329](../physical-propagate329/Pressure.md) 与 [Transfer486](Transfer.md) 的各级小差前件仍须逐一核对。
* 紧致 \(U(1)\) 需保留平坦角和通量。三色自由 Maxwell 的纵模 \(2\pi/x\) 在固定热时令 \(x\to\infty\) 时趋零，同比放大后的 \(xE=2\pi\)。不能把纵模的前一极限当作同一史的 A277.4。
* Banks–Zaks 与热边界的 \(\mathcal N=4\) 如有界同比热迹，缺少 A277.4 的发散计数。尺度律本身不能据此排除共形行为。
* 三维 Ising 型解禁闭临界盒固定物理厚度 \(1/T_c\)，未按同一正紧形状同比增长四边，故 (1) 的同史回升选择不适用。

在本目录执行 `python3 -IB actualcheck.py`。复算仅查代数、有限检验和标量例。本文未验证原 Wilson 史满足 S1，未证明 (5) 的小亏损必然出现，也未排除一般 A277.4、证明单尺度 32 或指定相正隙。

