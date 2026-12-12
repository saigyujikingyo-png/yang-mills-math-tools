# 一条空间圆上的真场阳性对照

取紧连通群的原酉表示，使用该表示的像群和 [BOUNDED](BOUNDED.md) 的度量。现在空间只有一个周期 \(P\)，时间周期 \(R\)，普通 Wilson 作用的裸参数为 \(\beta=\kappa/a^2\)。\(L=P/a\)，\(N=R/a\) 均取整数且 \(N\) 偶。这里只检验真实删片在物理极限中的量级，四维的裸轨迹和物理谱不由这一模型给出。

## 一　删片与带导数极限

按不同不可约表示 \(\tau\) 计数，令 \(c_\tau\) 为非负 Casimir 即 \(-\Delta\) 本征值，\(d_\tau\) 为表示维数。设
\[
  r_\tau(\lambda)=\int\frac{\Re\chi_\tau(x)}{d_\tau}\,d\mu_\lambda(x),
  \quad w_\tau(s)=r_\tau(\beta/s)^L,\quad
  w_\tau(0)=1,\qquad E_\tau=\frac{P c_\tau}{2\kappa}.
\]
在这条空间圈上，真实 Gauss 片空间就是总平行输运的共轭类函数。沿空间生成树取单位规，余下站点作用为共轭。每一独立电边卷积在表示 \(\tau\) 上乘 \(r_\tau\)。中心性与取逆对称给实标量，正定性由原表示和其共轭特征的正系数幂级数得 \(0\le r_\tau\le1\)。所有 \(L\) 条边在同一个闭圈里，给 \(r_\tau^L\)。故保留两条独立改动层的配分为
\[
    Z(s,t)=\sum_{\tau} r_\tau(\beta)^{L(N-2)}w_\tau(s)w_\tau(t).      \tag{18}
\]
这里已除掉每层纯标量。原时间圆是 \(s=t=1\)，删一层为 \(s=0,t=1\)，删两层为 \(s=t=0\)。没有独立的 \(d_\tau^2\) 重数。该归一的环面状态求和可同 [Lemoine 与 Nohra，§3.1](https://arxiv.org/pdf/2608.15923#page=16) 对照。接下来的计算直接核对两层参数的导数。

取 \(\nu_R(\tau)\propto e^{-R E_\tau}\)。当 \(a\to0\)，在整个单位方形上一致有
\[
       a^{-2}\,\partial_s\partial_t\log Z(s,t)
            \longrightarrow\operatorname{Var}_{\nu_R} E.             \tag{19}
\]
因此令 \(\mathcal L\) 为同一原时间圆的双删对数比，
\[
 \frac{\mathcal L}{a^2}\longrightarrow\operatorname{Var}_{\nu_R}E,
 \qquad
 \frac1{a^2}\left(\int_0^1
       \sqrt{(\partial_s\partial_t\log Z)(s,s)}\,ds\right)^2
        \longrightarrow \operatorname{Var}_{\nu_R}E .               \tag{20}
\]
此处未除额外的常数 4。沿固定 \(P\) 再令 \(R\to\infty\)，最低正能为 \(E_1>0\)、重数为 \(g_1\) 时，右端等价于 \(g_1 E_1^2e^{-R E_1}\)。

## 二　级数余量

写 \(D\) 为像群维数。令 \(f_\tau=\Re\chi_\tau/d_\tau\)，在单位元邻域用正规坐标 \(x=\exp X\)。令 \(Q_\tau(X)=-\operatorname{tr}(d\tau(X)^2)/d_\tau\)，其二次型迹为 \(c_\tau\)。由酉性、\(1-\cos y\le y^2/2\) 及紧性，
\[
  0\le1-f_\tau(x)\le C c_\tau V(x).
\]
常数表示单独处理，其他表示的 \(c_\tau\) 由紧连通流形的第一正本征值隔开零。固定 \(\tau\) 时 \(1-f_\tau(\exp X)=Q_\tau(X)/2+O_\tau(|X|^4)\)。在 \(\sqrt\lambda X\) 坐标下密度趋于单位高斯，任意固定次矩的尾由局部二次下端及补集正价控制。于是
\[
 \lambda(1-r_\tau)\to c_\tau/2,\quad
 \lambda^2 r_\tau'=\lambda^2\operatorname{Cov}_{\mu_\lambda}(1-f_\tau,V)
       \to c_\tau/2,\qquad
 |\lambda^2 r_\tau'|\le C c_\tau .
\]
第二个极限使用标准高斯 \(Y\) 的 \(\operatorname{Cov}(Q_\tau(Y),|Y|^2)=2c_\tau\)。所以 \(w_\tau(s)\to1,\ w_\tau'(s)/a\to-E_\tau\)，对每个表示在 \(s\in[0,1]\) 一致，且 \(|w_\tau'|/a\le C_P c_\tau/\kappa\)。在零端取右导数，无需除以趋零的高表示系数。

以下常数依赖固定群与表示。由 \(\Delta f_\tau=-c_\tau f_\tau\) 及 Haar 分部积分，
\[
 |r_\tau(\beta)|\le \frac{E_{\mu_\beta}\!\left|\beta^2\|\nabla V\|^2-\beta\Delta V\right|}{c_\tau}
     \le C\beta/c_\tau \qquad(c_\tau>0).
\]
选 \(A>2C\)。在 \(0<c_\tau\le A\beta\) 部分，取 \(|X|\le \delta/\sqrt\beta\)，使所有 \(d\tau(X)\) 的特征值模至多一，因 \(\|d\tau(X)\|_{\rm op}\le\sqrt{c_\tau}|X|\)。故 \(1-f_\tau\ge Q_\tau/4\)，积分得 \(1-r_\tau\ge c_A c_\tau/\beta\)。这一段的 \(r_\tau^{L(N-2)}\) 可用 \(e^{-c_{P,R,\kappa}c_\tau}\) 支配。表示数量的多项式上端也可由球内积分取得。取 \(\lambda=C'(1+x)\)，使 \(c_\tau\le x\) 时 \(1-r_\tau(\lambda)\le1/2\)，则由 Plancherel
\[
 \sum_{c_\tau\le x}d_\tau^2
       \le4\sum_\tau d_\tau^2 r_\tau(\lambda)^2
       =4Z_{2\lambda}/Z_\lambda^2\le C''(1+x)^{D/2},
\]
其中本行 \(Z_\lambda=\int e^{-\lambda V}\)。另一段 \(c_\tau>A\beta\) 用 \(r_\tau\le1/2\)。令 \(q=L(N-2)\)，
\[
    \sum_{c_\tau>A\beta}(1+c_\tau^2)r_\tau^{q}
       \le C 2^{-(q-4)}(1+\beta^2)\sum_\tau d_\tau^2 r_\tau^2
       \le C' 2^{-(q-4)}(1+\beta^2)\beta^{D/2}.
\]
因此 (18) 以及分别除以 \(a,a,a^2\) 的两个一阶与一个混合导数均可逐项取极限。分母至少含平凡表示的一项。代入 \(\partial_s\partial_t\log Z=Z_{st}/Z-Z_s Z_t/Z^2\) 即得 (19)。端点曲率与速度平方的两种积分给 (20)。

## 三　复算

基本 SU(2) 有 \(c_j=j(j+2)\)，球面积分给 \(r_j=I_{j+1}/I_1\)。[torus.py](torus.py) 以 \(P=\kappa=1,R=2\) 检查两个独立参数。对数导数里两项在大参数时接近，普通双精度的相减没有通过 \(2\times10^{-7}\) 的积分容差。复算版用 65 位十进精度先算 Bessel 比及其导数，再转浮点。截断 \(j=24\) 配 20 点积分，与 \(j=16\) 配 12 点积分对前三项作一致性检验，未把这一数值对照说成有理误差证书。

[结果](TORUS.txt) 在 \(1/a=64\) 给曲率与有符号积分同为 \(0.109036721\)，对角路径长度平方 \(0.109036908\)，连续目标 \(0.106560512\)。再取 \(R=16\) 时连续方差乘 \(e^{3R/2}\) 为 \(2.2499999998\)，符合 \(E_1^2=9/4\)。这里先固定了空间周长。没有扩为三维空间的张量乘法，也没有以这个模型提供弱裸耦合四维上端。
