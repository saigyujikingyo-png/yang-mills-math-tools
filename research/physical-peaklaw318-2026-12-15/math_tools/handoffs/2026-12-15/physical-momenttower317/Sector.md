# 用复谱的方向代替重数，并同查一段倾角

本页只用 #316 Mixed M5–6、#317 Rough R2、Prune P1、P7、P8，最后的显式幅度阈值另用 Filter §3.2 的平方和。记 \(y_n(w)=(F-h)(b,n-w)\)，前移记作 \(E\)。下文 \(b\) 是一个固定的正有理倾角。一个候选多项式只服务于此点和此时长。

## 1　单点判据

固定 \(j\ge0,\epsilon>0\)。有 \(\eta>0,D>0\)，只要首一多项式 \(Q\) 满足
\[
 d=\deg Q\le\eta N,\quad x^4(x-1)\mid Q(x),\quad
 |\text{每个零点}|\le e^a,
\]
且存在相位 \(\chi\) 使
\[
 \sum_{l:\,|\arg(e^{-i\chi}Q(r_l))|>\pi/8}|Q(r_l)|\le e^{-DN},       \tag{S1}
\]
就有 \(|\partial_t^j(F-h)(b,N)|\le C e^{(a+\epsilon/4)N}\)。零值视为好项。S1 中好的方向不论重数、个数和半径都不付费用。尤其允许用 \(Q\) 先删去整簇。常数与平台无关。

**Prune P4 只须一次。** 设 \(P\) 如 P4，只取一个 \(m\ge2\)，满足 \(\deg P+3m\le\eta N\) 和 \(\sum|P(r_l)||f(r_l)|^m\le e^{-DN}\)。则 \(Q=(-1)^mP f^m\) 满足 S1。若只证这个特例，M6、P1 直接给 \(|[Q(E)y]_n(w)|\le C e^{an-DN}\) 于 \(5\le n\le N,\ |w|\le1/4\)。令 \(q=\lceil e^{BN}\rceil\)，对 \(u_n^*=q^j(S_{1/q}-1)^j y_n(0)\) 得 \(|[Q(E)u^*]_n|\le C_j e^{an+(jB-D)N}\)。先取 \(B\) 支付下文最后一步的余项，再取 \(D>jB+1\)，直接用 P7 还原 \(Q\) 即可。原 P4 的最大值与 P6 换元均可免去。P2、P9 可取 \(m=\lceil\alpha N\rceil\)，令原次数比例与 \(3\alpha\) 之和严格小于这里的 \(\eta\)。

**证明。** 不失一般性设 \(\eta\le1/8\)。记 \(g_l=e^{-i\chi}Q(r_l)\)。由 M6 和 \(Q(1)=0\)，
\(\sum g_l=e^{-i\chi}[Q(E)y]_0(0)\)。
这里只出现 \(n\ge4\) 的迹，用 R2 和 \(\|Q\|_1\le (1+e^A)^d\) 得右端模至多 \(e^{C d}\)。取实部，S1 给
\[
  \sum |g_l|+\sum |g_l|^2\le e^{C d},\qquad
  |g_l|\le e^{C d}\min(1,|r_l|^4).                                \tag{S2}
\]
后一个逐根界用 \(x^4\mid Q\)，也用于前式的平方和。绝对可和先由每层 M5。

取整数 \(q=\lceil e^{BN}\rceil\)，\(B\) 稍后固定。对 \(w=k/q,|k|\le j\)，M6 在该分母上用同一列 \(\rho_l^q=r_l\)。置
\[
  X_l=2-\rho_l-\rho_l^{-1},\quad u_l=\log|r_l|,\quad
  D_l=|1-\rho_l/|\rho_l||,\quad V_l=|u_l|e^{|u_l|/q}/q .
\]
当 \(j\ge1\)，有
\[
 q^{2j}\Big|\sum_l g_l^2 X_l^j\Big|\le e^{C_j d}.                   \tag{S3}
\]
这是把 \(q^{2j}(2-S_{1/q}-S_{-1/q})^j\) 作用在
\(e^{-2i\chi}[Q(E)^2y]_0(w)\)，再取 \(w=0\)，其中 \(S_s\) 使 \(w\) 增加 \(s\)。R2 的 \(2j\) 阶实导数控制中心差商，成本与 \(q\) 无关。对 \(j=0\) 用 S2 即可。

由 \(X_l=(1-\rho_l)(1-\rho_l^{-1})\) 有 \(|X_l-D_l^2|\le 2D_lV_l+V_l^2\)。故
\[
 |X_l^j-D_l^{2j}|\le \tfrac14 D_l^{2j}+ C_j V_l^{2j}.
\]
可按 \(V_l/D_l\) 足够小或其余两种情形直接证。好项 \(\Re(g_l^2)\ge |g_l|^2/\sqrt2\)，坏项 \(D_l\le2\) 且 \(\sum_{\rm bad}|g_l|^2\le e^{Cd-DN}\)。另由 S2，当 \(q\ge2j\) 有
\[
 \sum_l |g_l|^2(q V_l)^{2j}
 \le \Big(\sup_l |g_l| |u_l|^{2j}e^{2j|u_l|/q}\Big)\sum_l|g_l|
 \le e^{C_jd}.
\]
取 S3 的实部，令 \(D>2jB+2\)，得到
\[
 \sum_l |g_l|^2 q^{2j}|1-\rho_l^{-1}|^{2j}\le e^{C_j d},          \tag{S4}
\]
因为 \(|1-\rho_l^{-1}|\le D_l+V_l\)。这一步只在当前分母上取差，免除逐根时间频率上界。

令 \(u_n^*=q^j(S_{1/q}-1)^j y_n(0)\)。由 S2、S4、P1、M6 和 Cauchy–Schwarz，
\[
 |[Q(E)^2u^*]_n|
 =q^j\Big|\sum_l Q(r_l)^2 r_l^n(\rho_l^{-1}-1)^j\Big|
 \le e^{a n + C_j d}\quad(n\ge5).
\]
首 \(2d\) 个 \(u_n^*\) 从 \(n=5\) 开始由 R2 上控为 \(e^{C_jd}\)。按 P7 在 \(R=e^{-a-\epsilon/8}\) 的圆上还原 \(Q^2\)，分母下端 \((1-e^{-\epsilon/8})^{2d}\)，右端只截取至所求次数。得
\[
     |u_N^*|\le C_{j,\epsilon} e^{(a+\epsilon/8)N+C_{j,\epsilon}d}.
\]
选 \(\eta\) 充分小。由 R2 的 \(j+1\) 阶界，\(u_N^*\) 与 \((-1)^j\partial_t^j(F-h)(b,N)\) 的差至多 \(C_j q^{-1}e^{C_jN}\)。先取 \(B>C_j+1\) 再按上式取 \(D\)，即证。没有坏项时也可直接让 \(q\to\infty\)。

## 2　具体角度后果

令 \(f(r)=r^2(1-r)\)，任取四的正倍数 \(L\le\eta N/3\)。置
\[
 \delta_{N,L}=\left(\frac{e^{-(D+1)N}}{2+ah}\right)^{1/(L-2)}.
\]
对 \(|f(r)|>\delta_{N,L}\) 的相位 \(\arg f(r)\bmod(\pi/2)\)，若在这个周长 \(\pi/2\) 的圆上用 \(K\) 个半径 \(1/N\) 的弧可覆盖，且 \(3L64^K\le\eta N\)，则满足 S1。确实，对弧中心 \(\theta_s\)，将单位立方体各坐标切成 64 等份，对 \(v=0,\ldots,64^K\) 的点 \((vL\theta_s/(2\pi)\bmod1)_s\) 用抽屉原理。得 \(1\le q'\le64^K\) 使 \(m=Lq'\) 在各中心同时有 \(\operatorname{dist}(m\theta_s,2\pi\mathbb Z)\le\pi/32\)。弧内只多 \(m/N\le\eta/3\)，故 \(Q=f^m\) 在这些值上已落入目标扇区。它首一。余项由 \(\sum_l |f(r_l)|^2\le C(2+ah)\) 得到
\[
 \sum_{|f|\le\delta_{N,L}}|f|^m
 \le C(2+ah)\delta_{N,L}^{L-2}\le e^{-DN}.
\]
特别地，若考察全部非零 \(f\) 的方向，可完全省去幅度阈值。若单点结论失效，就对每个上述 \(L\) 同时迫使覆盖数大于 \(\log_{64}(\eta N/(3L))\)。取 \(L\asymp \sqrt N\) 时有 \(\gtrsim\log N\) 个分散方向。若只取全部非零值的相位，还可将 \(N\) 换成任一充分大的 \(M\le N\) 来检验 \(1/M\) 分辨率的覆盖，因可相应限制 \(m\le\eta M/3\)。

## 3　从一次混导失效到整段倾角

下面也适用于 Prune 的原始单点判据 P4。若
\[
 |\partial_b^i\partial_t^j(F-h)(0,N)|> e^{(a+\epsilon)N},
\]
取 \(0<\gamma_0<\gamma_1, i\gamma_1<\epsilon/4\)。在
\(e^{-\gamma_1N}\le b\le e^{-\gamma_0N}\)
上，所有满足任何一种单点判据的有理倾角，都集中在至多固定 \(s\) 个区间，每个区间在 \(\log b\) 坐标的长度至多 \(C e^{-cN}\)。

令 \(P_N\) 为 \(b\mapsto \partial_t^j(F-h)(b,N)\) 的 \(s\) 次 Taylor 多项式，取 \(s\ge i, (s+1)\gamma_0>C_j+1\)。由 P8 全段误差至多 \(C_s e^{-N}\)。任一上述好点有 \(|P_N(b)|\le C e^{(a+\epsilon/4)N}\)，但
\[
 \max_{|z|=b}|P_N(z)|\ge b^i e^{(a+\epsilon)N}/i!
                        \ge e^{(a+3\epsilon/4)N}/i!.
\]
将 \(P_N\) 分解为线性因子，设根为 \(z_k\)。则
\[
 \prod_k \frac{|b-|z_k||}{b+|z_k|}
 \le \frac{|P_N(b)|}{\max_{|z|=b}|P_N(z)|}
 \le C_i e^{-\epsilon N/2}.
\]
常数多项式时无好点。否则至少一因子不超过 \(C e^{-\epsilon N/(2s)}\)，相应根非零，故 \(|\log b-\log |z_k||\le C'e^{-\epsilon N/(2s)}\)。根至多 \(s\) 个。若沿反例子列令各根的归一对数半径收敛到扩充实数，则除至多 \(s\) 个固定比例指数 \(\gamma\) 外，每个 \(b=e^{-(\gamma+o(1))N}\) 的有理点最终都违反单点判据。

本页的检验没有证明 Wilson 复谱在任一角度上满足 S1。

在当前目录运行 `python3 -IB sectorcheck.py`。用有理复数核对中心差、相位误差、单幂前移与实区间多项式不等式，合计 2,049 项。未假定谱支高频对数存在统一上界。
