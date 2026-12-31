# 固定横向有限群上，近有理纵角的整段比较和纵向总变差

2026-12-31。沿 [Near](Near.md) 的同史、记号和限序。另沿 [#310 Pressure 页首](../physical-longangle310/Pressure.md) 及 [#320 Subarc](../physical-subarc320/Subarc.md)，在**无空间横移的斜矩形**上使用纵向真整数与相容有理平移。不要求有空间横移的斜切谱有整数。定义
\[
 R_q(z,\omega)=e^{-aP}\left[
  \sum_i e^{qx\mu_i(Y/q)}
   e\big(q^2 z k_i(Y/q)/Y+q\omega\cdot\ell_i(Y/q)\big)-h\right].
\]
这是一张固定普通空间 \((Y/q,1,1)\) 的真实热表。纵向周数与 \(z\) 严格成正比。对任意固定 \(0<\eta<1/2\)，在
\[
 2\le q\le B,\quad(p,q)=1,\quad
 1\le d\le Y^{1/2-\eta},\qquad(d,q)=1,\qquad |z|\le Z
\]
一致有
\[
 \boxed{\quad
 \|F(p/q+z/Y,\cdot)-R_q(z,\cdot)\|_{\mathrm A(G_d)}
       \ll_{\eta,Z} d/Y+Y^{-2}.\quad}                              \tag{L1}
\]
尤其对任一固定光滑紧支撑 \(\phi\) 及 \(G_d=(d^{-1}\mathbb Z/\mathbb Z)^2\)，
\[
 \boxed{\quad
 \left\|\sum_{n\in\mathbb Z}\phi(Y(\theta-p/q+n))
                    [F(\theta,\omega)-C]\right\|_
                 {\mathrm A(\mathbb T\times G_d)}
        \ll_{\eta,\phi} Y^{-\sigma}+ (d/\sqrt Y)\sqrt{\log Y}.
        \quad}                                                     \tag{L2}
\]
其中 \(\sigma\) 取 [Near (N2)](Near.md) 的固定指数。左侧包含**全部**纵向真整数的绝对和，两横只取余类。特别 \(d=1\) 已给该纵角段的标量反演。这里没有乘无速率的主项余量。

## 1　斜矩形纵整数的截断上端

在 Three §3 的 \(V\asymp Y,\ 2-C_0/V\le U\le C_1\) 上，置 \(P=UV/2\)。对无空间横移的 \(D\)，记 \(\Lambda_i(V),n_i\) 为该方向热指数和纵向真整数。以下用
\[
 e^{-aP}\sum_{|n_i|\ge K}e^{U\Lambda_i(V)}
        \le C V^4\exp[-c\min(K^2/V^3,V)]\quad (K>0).             \tag{L3}
\]
只需要 \(K\) 为充分大常数乘 \(V^{3/2}\sqrt{\log V}\)。给出 [#320 Full](../physical-subarc320/Full.md) 与 [#325 Three §3](../physical-twoarc325/Three.md) 对接的细节，特别是多项式前因子的位置。

取 \(k=\lceil V/U\rceil,\ Q=k+2\delta,\ t=V/Q,\ P_0=tV/2\)，\(0\le\delta\le1\)。先取有理 \(\delta\)。用 Three §3.2 的 \(A,F,W=G+(F+kA)/2\) 及 \(B_y(w),B'_y(w)\)，节点 \(w\in\delta+\mathbb Z\)，另查零点。令
\[
       s=t/(1-4w^2/Q^2),\qquad h_w=2w/(Q^2-4w^2).
\]
因为 \(Q-2w\in k+2\mathbb Z\)，整个 \(|w|\le\rho V\) 内的节点都有 Three (8) 前的两个读法，其中一张恰为 \(D^{h_w,0}(s,V)\)。这次只用
\(s\ge2-O(V^{-1}),\ s-t=O(w^2/V^2)\)，允许 \(s>U\)。
在 \(L=8\lceil P_0\rceil\)，\(i=-1,0,1\) 上有
\[
 \begin{split}
 |B_{1+i/L}(w)-h|&\le C V^4 e^{aP_0+Cw^2/V},\\
 |B'_y(w)-h|&\le C V^4 e^{ayP_0+Cw^2/V}\qquad (3/4\le y\le1),\\
 |B_1(0)-D(t,V)|&\le C e^{aP_0-cV}.                              \tag{L4}
 \end{split}
\]
首行先沿长热时 \(V\) 用 Three (5)–(6)，再用 Three (2) 在 \(s\) 的短二差控制纵移。\(g=1+i/L\) 略小于一时，(5) 的普通压强紧段 Lipschitz 只加 \(O(1/V)\)，(6) 的紧盒截根与 POWER 不变。次行沿 \(V/2\) 用 \(g=2y\)，再用相同二差。次数四仅出现一次。零点用 Three (7)。同理对 \(u\) 在 \(t\) 或上述 \(s\) 处，
\[
  |D(u,V)-h|+\sum_{n_i\ne0}e^{u\Lambda_i}
       \le C V^4 e^{auV/2}.                                     \tag{L5}
\]
所有点的 \(B_{1/2},B_{1/4}\le e^{CV}\)，由固定相对长度的普通表读法去缝和 \(\log(2+h)=O(V)\) 即得，整段小实径也成立。

### 复盘去平台

Three §3.3 的普通双行读法和同一半周插入给 Full (F6) 前的两只解析收缩算子，以 \(P_0,L\) 代该页的 \(Y,L\)。参数 \(w/Q\) 与 \(w/P_0\) 比例在正紧段，复盘统一。按 Full (F4) 的多项式 \(Q_*\) 作
\[
  \mathcal G=B_1-\sum_j [z^j]Q_*(z)\, B'_{1-jd_*/L}.
\]
此处 \(d_*\) 为该页固定大整数。实节点与零点上由 (L4) 及 Full (F4) 有
\[
          \mathcal G=B_1-h+O(e^{aP_0-cV+Cw^2/V}).
\]
全纯内盘上有
\[
          |\mathcal G(w)|\le C V^4 e^{aP_0+C|w|^2/V}.           \tag{L6}
\]
确实 \(\mathcal G\) 是两倍负号迹加 Full 的 \(\mathcal F\)。其 \(\mathcal F\) 的证明中，(F3) 由 (L4) 的三热时正二差给 \(V^4\) 因子，仅沿 (F6) 进入 (F11) 一次。半时和四分之一时的粗上端给 (F7)，小模与中心的指数小界不动，余下 Schur 对角元用 (F8)–(F10) 的方差分部求和。负号迹在实节点由 (L4) 控制，在实径上用算子与最近节点的距离 \(O(1/V)\) 逐序比较 \(r_i\ge b_0\) 的 \(L\) 次幂，较小根由半时界支付。复盘上对 \(|r_i|\ge b_0\) 的全部 Schur 对角元直接用 (F8) 和实点 Jensen，小模仍用 (F7)。没有对带平台的正号中心取全迹上端。这里 \(Q_*,L\) 可随 \(\delta\) 变化，所有节点所用插入角色不变。

设 \(B^\circ_0(s)=D(s,V)-h-\sum_{n_i\ne0}e^{s\Lambda_i}\)。在 \(|w|\le\rho V\) 缩盘后，复数 \(s\) 满足 \(|s-t|\le C|w|^2/V^2\)。为免在 \(\Re s<2-C_0/V\) 处误用 (L5)，沿 \(V\) 用紧段首指数 Lipschitz，(L5) 右端改为 \(CV^4 e^{aP_0+CV|\Re s-t|}\)。总迹扣平台由实割线、步 \(1/V\) 的中心二差及竖线积分两次，附加的 \((1+V|\Im s|)^2\) 可吸入 \(e^{C|w|^2/V}\)。因此
\[
   G_\delta(w)=e^{-aP_0}(\mathcal G(w)-B^\circ_0(s))
\]
同样全纯，上端为 \(CV^4e^{C|w|^2/V}\)。在零点和节点的值分别是非零纵行在热时 \(t, s\)，缝 \(0,h_w\) 处的同归一和，加 \(O(e^{-cV+Cw^2/V})\)。

### 取样与消混叠

此时 [#320 Subarc §5](../physical-subarc320/Subarc.md) 的 (9)–(11) 逐项适用，其中把原 \(Y,x,q,j,\mu,k_i\) 依次改为 \(V,U,Q,k,\Lambda,n_i\)，读数统一以 \(e^{-aP}\) 归一。\(P-P_0=O(1)\)，若先取 \(e^{-aP_0}\)，在逐个 \(\delta\) 进入积分前乘 \(e^{a(P_0-P)}\)。给出应用处以明确误差。
取 \(K_0/\sqrt V\le u\le1/32\)，用该页 \(W_u\) 和 \(L_0(w)=\zeta(w/V)e^{-D_0w^2/V}\)。全纯取样给
\[
  \sum_{w\in\delta+\mathbb Z}W_u(w)L_0(w)G_\delta(w)
       =G_\delta(0)+O(V^4e^{-cu^2V}).
\]
删去 \(\Lambda<-D_1 V\) 的根用半时 \(e^{CV}\)，选择 \(D_1\) 大于该常数的足够大倍数。留下者 \(|\Lambda|\le C_{D_1}V\)，因为 [#310 (L1)](../physical-longangle310/Pressure.md)。代回真实纵角值后只剩普通有理变量的连续标量式，按绝对可和性延至实 \(\delta\)。单项是该页的
\[
 e^{(t-U)\Lambda}
 \left[1-\Re\sum_{w\in\delta+\mathbb Z}
   W_u(w)L_0(w)e^{(s-t)\Lambda} e(n h_w)\right].
\]
其在 \([0,1]\) 的积分总是 \(\ge-Ce^{-cV}\)，当 \(|n|\ge2u(k+2)^2\) 时 \(\ge c\)。实际依赖只有 \(Q/V\) 在正紧段、\(|\Lambda|/V\) 有界、\(e^{(t-U)\Lambda}\) 有双边常数及一致一阶导、\(\partial_\delta h_w=2/(Q+2w)^2,\ \partial_\delta s=-2V/(Q+2w)^2\) 在固定格指标处成立。三段依次用原 (11) 的实正鞍点估计、冻结频率后的 \(e(l\delta)\) 平均和一次分部积分，不依赖 \(U\to1\)。单项的负误差只乘 (L5) 的 \(CV^4\)。这给 (L3) 在所述阈值上的界，两端由单调性和 (L5) 补齐。

## 2　普通表沿等面积的实径比较

当 \(u,u'\in[3/2,2B+1]\)，\(S=P/u,\ S'=P/u',\ h_0=|u-u'|\) 充分小，在任意固定有理纵周数 \(\lambda\) 及任意 \(d\) 上，
\[
 \left\| e^{-aP}
    [Z^0(u,S;(\lambda,q\cdot))-Z^0(u',S';(\lambda,q\cdot))]
       \right\|_{\mathrm A(G_d)}\ll h_0.                          \tag{L7}
\]
这里每个空间有自己的热表。给出减法后速度只付常数的理由。

首先普通无缝 \(H\) 在两方向的对数长度导数均有界。一般设热时 \(u\)、空间 \(S\) 两者均至少 \(3/2\)，面积与 \(T\) 同阶，允许换序。取 \(t=7u/8\)，\(d_i=aS-\mu_i(S)\ge0\)。在 \(t,t\pm1/S\)，Quant Q1 的无缝上端及实割线、正二差给
\[
 |Z(t,S)-h|+S^{-1}|\partial_t Z(t,S)|
       +S^{-2}\sum_i\mu_i^2e^{t\mu_i}\le C e^{atS}.
\]
在 \(\mu_i\ge aS/2\) 上，\(\sum e^{-td_i}\le C\)，所以 \(\sum u d_i e^{-u d_i}\le C\)。删去这些根后，扣平台余迹在 \(t\) 处的初值、一阶导和二阶和仍满足同一上端。余下二阶和在 \(t+s\) 处至多再乘 \(e^{saS/2}\)。积分给 \(u\) 处归一余量及其对数热时导数至多 \(C(1+P)^3e^{-aP/16}\)。换轴得另一方向的界，因而 \(H(u,S)-H(u',S')=O(h_0)\)。

有缝部分用自身减无缝。在 [#308 Transfer §2–3](../physical-rootmarks308/Transfer.md) 将变化的长空间坐标直接记为 \(s>1\)。不带插入的幂和在 \(\Re s>1\) 上满足
\[
 |e^{-a s l\epsilon}Z(l\epsilon,s)|
   \le e^{-a\Re s\,l\epsilon} Z(l\epsilon,\Re s)
   \le e^{-a\Re s\,\epsilon} Z(\epsilon,\Re s)
   \quad(l\ge1).
\]
第一步把 \(s\) 作时间，第二步在实点以 \(l\epsilon\) 作时间用 \(A(\Re s)\le a\Re s\)。故可在 Transfer (5) 用 \(g=1,\tau=1,L=a\)。每个有限群角色仍由总行的无零单位盘控制，(6) 在每一角色中按同序配对，
\[
    r^{-1}d_i\le d_i'\le r d_i,\qquad
       r=\max\{(S-1)/(S'-1),(S'-1)/(S-1)\}=1+O(h_0).
\]
选有限群同时包含纵缝及两个 \(G_d\) 横移。于是 \(|e^{-u d_i}-e^{-u'd'_i}|\le C h_0 e^{-7u d_i/8}\) 当 \(h_0\) 充分小。减无缝后只有该群的非平凡角色参加，权和在 \(7u/8\) 由 Quant Q1 有界。每份乘子在 \(G_d\) 上绝对和至多二。这给 (L7)，与纵角的分母无关。实角可在普通表上取限。

## 3　两次高阶实插值

以下固定 \(N>12/\eta\) 为正整数。只需在 \(z\ge0\) 证明，负半段用原表和冷表同时反号。用 [Near §2](Near.md) 的 \(j,l,U,V,\beta\)，此处仅需 \((d,q)=1\)。取 \(j\) 及依次减 \(qd\) 得到的前 \(N\) 个正候选，记
\[
 z_j=Y/(qj)-x,\qquad
 \theta_j=p/q+z_j/Y=l/j-x/Y .
\]
这些 \(z_j\ge z\)，距 \(z\) 至多 \(C_N d/Y\)，两两间距至少 \(c d/Y\)。对每个这样的 \(j\) 单独作第一次插值。

记 \(M_*=j/q\)。令 \(M\) 取从 \(d\lceil M_*/d\rceil\) 起、步长 \(d\) 的 \(N\) 个点。沿用
\[
 X(M)=jx/M,\quad S(M)=MU,\quad
 b(M)=U/V-1/M,\qquad g(M)=(U-X(M))/S(M).
\]
在这些整数点，\(d\mid M,j\)。于是对于每个 \(\omega\in G_d\)，两次横向空间移都是整周期，直接用 [Near (N7)](Near.md) 的实际时间位移得精确恒等式
\[
     B_{b(M)}(q\omega)
        =e^{-aP}[Z^0(X(M),S(M);(g(M),q\omega))-h].                \tag{L8}
\]
空间横移清零后，时间横周数恰为 \(q\omega\)，这里没有沿用清零前的列系数。将右边换到 \((qx,Y/q)\)，由 (L7) 在每点的 \(\mathrm A(G_d)\) 代价至多 \(C_N d/Y\)。目标实参数满足
\[
 b(M_*)=\beta,\quad g(M_*)=q^2 z_j/Y,\quad X(M_*)=qx,
 \quad S(M_*)=Y/q .
\]
对 \(M_*\) 不使用整换基。

说明两边各自插值到 \(M_*\) 的误差。截去 \(|n|>K_*=C_* Y^{3/2}\sqrt{\log Y}\) 的纵行，由 (L3) 和 Full (F1) 使两边所有实 \(M\) 的 \(\mathrm A(G_d)\) 误差 \(O(Y^{-4})\)。冷表以 \(aS-\mu_i(S)\ge0\) 比到一时的同归一权。斜表非零纵行总权 \(O(Y^4)\)，冷表 \(O(1)\)。纵零项在两边各自是常数，插值精确。对 \(f=b,g\)，在这些点的凸包及目标点之间，
\[
       |f^{(r)}(M)|\le C_{r}Y^{-1-r}\qquad(1\le r\le N).
\]
故 \(e(n f(M))\) 的 \(N\) 阶导模至多
\(C_N Y^{-N/2}(1+\log Y)^{N/2}\)，由链式法则中至多 \(N\) 个 \(n\) 因子得到。固定阶外插权绝对和有界，余项对各根取绝对值再加即得
\[
   O_N(Y^4(d/\sqrt Y)^N(1+\log Y)^{N/2}+Y^{-4})=O(Y^{-3}).
\]
左边在 \(M_*\) 恰为 \(F(\theta_j,\omega)\)。所以这些 \(j\) 点上的比较误差不超过 \(C_N d/Y+O(Y^{-3})\)。

最后在 \(z_j\) 上向 \(z\) 作第二次插值。两张普通表的参数分别是 \(p/q+z/Y,\ q^2z/Y\)。两边均由 Full (F1) 在 \(K_*\) 截断，\(N\) 阶导上端 \(C_N(Y\log Y)^{N/2}\)。权绝对和有界，节点距离 \(O_N(d/Y)\)，余项仍为 \(O(Y^{-3})\)。这给 (L1)。实长先保持所用的有限 \(d\) 及横角，按 [Near §3](Near.md) 的实径逼近，允许把 \(d\le Y^{1/2-\eta}\) 临时放宽固定倍数。两侧都是普通热表，取限无需识别不同斜形状的谱。

## 4　纵向一次反演

令 \(W(\theta)=\sum_n\phi(Y(\theta-p/q+n))\)，则 \(\widehat W(k)=Y^{-1}e(-kp/q)\widehat\phi(k/Y)\)，\(\|W\|_{\rm A}\le C_\phi\)，尾 \(|k|>Y^{3/2}\) 为任意负幂。将冷表写成 \(\theta\) 的一周期函数
\[
    \widetilde R(\theta,\omega)=R_q(Y(\theta-p/q),\omega).
\]
因为 \(q^2 k\) 是整数，这一定义在周期化窗口中相容。由 (N2)–(N3) 的逐根论证，
\[
       \|\widetilde R-C\|_{\mathrm A(\mathbb T\times G_d)}
          \ll Y^{-\sigma}.
\]
这里纵标记为 \(q^2k\)，横标记为 \(q\ell\bmod d\)。每个真角色只进入一个格点。于是主比较项乘 \(W\) 后只付同阶误差。

对 \(W(F-\widetilde R)\) 先取横 Fourier 系数。固定纵整数的横绝对和至多
\[
     C_\phi Y^{-1}(d/Y+Y^{-2})
\]
由 (L1) 及窗口长度。两张普通表本身在三角度的系数绝对和均有界。原表由 [#322 Shortfilter (5)–(7)](../physical-hardzero322/Shortfilter.md) 或三非零角色权及无缝扣平台上端，冷表由 (N2)。纵尾均由 Full (F1) 控制，冷表取截点时要除以 \(q^2\)。用卷积和 \(W\) 的尾，在 \(|k|>2K_*\) 之外的联合绝对和为 \(O(Y^{-3})\)，增大固定 \(C_*\) 即可。内部按上式乘 \(4K_*+1\)，得 (L2)。

本页没有把 \(G_d\) 的余类无损地提升到所有横整数。一般 \(d\ll\sqrt Y\) 不足以用二阶矩去混叠。若把 (L1) 的插值余项直接用在 \(d\gg\sqrt Y\)，其中 \((d/\sqrt Y)^N\) 不再小。这是此处实插值方法的尺度限制。[Joint](Joint.md) 改用两张阶数不同的横网，消除了这个限制。
