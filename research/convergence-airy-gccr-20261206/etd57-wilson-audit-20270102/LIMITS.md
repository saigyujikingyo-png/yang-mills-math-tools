# LS · 由一条早时割线直接控制四维立方差

**PROVED-DRAFT，条件推论。** 沿用 ETD56 的同一裸作用、四轴置换、各轴正传递普通周期迹及完整重数。调用 ETD56 DL3–4 和 RF1 的有限格递推。下证无须 UV1–3、EN2–4、预先给出每个固定物理边的一致上界或交换极限。未证明 Wilson 轨道有正隙或满足起点条件。

## LS1 · 可用的低值条件

令 $n=1/a_N\to\infty$，$E_1(j)$ 是 $j^3$ 截面去掉一份首根后的第一相对格能。记
$$
 m_* = \liminf_{R\to\infty}\liminf_N n E_1(\lfloor nR\rfloor).
$$
同一截止的每点压力为 $\pi=\log Z/\mathrm{Vol}$，令
$$
 C_j=(2j)^4[\pi(j^4)-\pi((2j)^4)],\qquad
 A_t=2\log Z(t,(2t)^3)-\log Z((2t)^4).
$$
上标 $+$ 表示在对应格边 $\lfloor nR\rfloor$ 上取 $\limsup_N$。若 $m_*>0$，下列任一条件均足以推出存在固定物理边 $R_0$ 使 $A^+(R_0)<23/1000$。
$$
 \boxed{\liminf_{R\to\infty} A^+(R)/R < 2m_*}
 \quad\text{或}\quad
 \boxed{\liminf_{R\to\infty} C^+(R)/R < (14/3)m_*}. \tag{LS}
$$
第一项的系数 2 在固定格距的 CO1 方向模型上恰好取到。这里不主张连续极限上的最优性。两项都是充分条件，仍须独立证明正隙下界。已知小于纯度阈值时可直接用 DL，不需正隙输入。

## LS2 · 有限格上延长四条边

固定另外三边 $L$，体积为 $V$。按重数写 $F_L(v)=\log\sum_i e^{-vE_i(L)}$，$E_0=0$，于是
$\pi(v,L)=\log\lambda_0(L)/V+F_L(v)/(vV)$。
对 $s<j\le u$，$F_L$ 非负、非增、凸，故
$$
 0\le\pi(j,L)-\pi(u,L)
 \le \rho [\pi(s,L)-\pi(j,L)],\qquad
 \rho=\frac{s(u-j)}{u(j-s)}. \tag{1}
$$
乘清分母后即 $F_L(j)-F_L(u)\le (u-j)[F_L(s)-F_L(j)]/(j-s)$。

令 $D_k=\pi(j^4)-\pi(u^k,j^{4-k})$，$d=\pi(s,j^3)-\pi(j^4)$。第 $k+1$ 轴用 (1)，早时项的其他边缩回 j，得 $D_{k+1}\le(1+\rho)D_k+\rho d$。由 $D_0=0$ 得
$$
 D_4\le[(1+\rho)^4-1]d,\qquad
 C_j\le U(s/j)F_{j^3}(s),\quad
 U(z)=\frac{16}{z}\left[(1-z)^{-4}-1\right]. \tag{2}
$$
第二式取 $u=2j$ 后放宽 $\rho\le s/(j-s)$，用 $d\le F_{j^3}(s)/(sj^3)$。若取 $u\to\infty,j=2s$，则 $K_{2s}\le15 C_s$，其中 $K_j=j^4[\pi(j^4)-\pi_\infty]$。由 $C_s=16K_s-K_{2s}$ 得 $K_s\le C_s\le16K_s$。每点共同平移全部消去。

固定截面 $j^3$，下略 F 下标。取 $t<s<j$，令
$$
 W(t,j)=F(t)-(t/j)F(j)=tj^3[\pi(t,j^3)-\pi(j^4)].
$$
只对非首根求和，用 $F(s)\ge(t/j)F(j)$ 即得
$$
 1-e^{-F(s)}
 \le \exp\{W(t,j)-(s-t)E_1(j)\}. \tag{3}
$$
若右端为 $q\le1/2$，则 $C_j\le2U(s/j)q$。没有将不同空间截面的真空能混用。若无第二正根，(3) 的左端为零。

## LS3 · 在有限多个固定物理边上选点

取 $0<A<H<m_*$，允许 $m_*=\infty$。固定 $p>1$，$y$ 充分大，$j=\lfloor ny\rfloor$，$t=\lfloor ny/p\rfloor$。若
$$
 W(t,j)\le (1-1/p)Ay,\qquad nE_1(j)\ge H, \tag{4}
$$
取 $s=\lfloor(1-\delta)j\rfloor$，$0<\delta<(1-1/p)(1-A/H)$。则 (3) 的指数至多
$-[(1-1/p)(H-A)-\delta H]y+2H/n$。
故 $C_j\le M e^{-cy}$，$M,c>0$ 只依赖固定参数，对每个充分大的 y 从足够细的截止起有效。

**由末方向起步。** 取 $p=2,y=2R,t=\lfloor nR\rfloor,h=2t$，则 $j\in\{h,h+1\}$。在 (2) 第一式用短边 t、基边 h、终边 j，得
$$
 W(t,j)\le tj^3[\pi(t,h^3)-\pi(j^4)]
 \le (j/h)^3(1+1/t)^4 A_t/2 .
$$
因此 LS 第一项成立时可取 $\liminf A^+(R)/R<2A$。选一次足够大的固定 R 有严格余量，则所有足够细的截止均满足 (4)。取 R 大到 $Me^{-2cR}<23/1000$ 即可。此处没有把 $E_1(2\lfloor nR\rfloor)$ 与 $E_1(\lfloor2nR\rfloor)$ 当成同一根。

**由立方窗口起步。** 固定 $b>1$，令 $j_0=\lfloor nR\rfloor$，$j_d=\lfloor nbR\rfloor$，
$D_b^+(R)=\limsup_N j_d^4[\pi(j_0^4)-\pi(j_d^4)]$。若
$$
 \liminf_{R\to\infty}D_b^+(R)/R < (b^4-b)m_*/3 ,
$$
可先选 A、H，再选固定整数 d 充分大，令 $p=b^{1/d}$，使左边小于 $A(b^4-b)(p-1)/(p^3-1)$。选一次足够大的固定 R 满足此严格界。写 $y_i=p^iR$、$j_i=\lfloor ny_i\rfloor$。在所有充分细的截止，有限个 $1\le i\le d$ 的间隙条件同时成立。若某截止所有点都违反 (4) 的 W 上界，逐轴单调给
$$
 j_d^4[\pi(j_0^4)-\pi(j_d^4)]
 > A(1-1/p)\sum_{i=1}^d\frac{j_d^4 y_i}{j_{i-1}j_i^3}
 \ \longrightarrow\ AR(b^4-b)\frac{p-1}{p^3-1}
$$
（箭头只作用于右端）。依严格余量，这种截止至多有限个。故每个充分细的 N 至少有一个 $i=i(N)$ 给 $C_{j_i}\le Me^{-cR}$。取 R 大到该上端小于 $(23/1000)e^{-1}$。逐截止应用 DL3 的任意格边估计 $C_y\le30e^{-y/j_i}$，取 $y=\lfloor10nbR\rfloor$，即得 $A^+(10bR)\le30e^{-10}<23/1000$。

LS 第二项只需取 $b<2$ 充分靠近 2。由单调性 $D_b^+(R)\le(b/2)^4 C^+(R)$，严格余量保留。如此完全避开 $2j_0$ 与 $\lfloor2nR\rfloor$ 的对齐假设。

## LS4 · 速率与任意空间长宽比

一旦存在起点，DL3 对所有充分细的 N 和所有 $j\ge2\lfloor nR_0\rfloor$ 给 $C_j\le30e^{-\eta j/\lfloor nR_0\rfloor}$，其中 $\eta>0$ 固定。取 $j=\lfloor nR\rfloor$，$t=\lfloor\epsilon j\rfloor$，$s=\lfloor(1-\delta)j\rfloor$，$0<\epsilon<1-\delta<1$。由 (2) 后的 K 界，
$$
 W(t,j)\le F(t)\le (j/t)^3 K_t\le(j/t)^3 C_t .
$$
第二步用 $\lim_{u\to\infty}\pi(u,j^3)\ge\pi_\infty$。故对固定 $\epsilon$ 右端在大 R 一致趋零。对任意 $0<H<m_*$，先在每个充分大的固定 R 取 N 极限，(2)–(3) 给 $\sigma(C^+)\ge(1-\delta-\epsilon)H$，其中 $\sigma(f)=\liminf_{R\to\infty}[-\log f(R)]/R$。由
$C_j\ge8F(j)\ge4e^{-jE_1(j)}$ 得反向界。又 $K_j\le C_j\le16K_j$，且
$F(j)\le S_j=F(j)-jF'(j)\le W(t,j)/(1-t/j)$。
对熵的上界另取 $t/j\to\epsilon\uparrow1$，用 $C_t$ 时可取 $t=\lfloor n\epsilon R\rfloor$。于是
$$
 \sigma(C^+)=\sigma(Q^+)=\sigma(S^+)=m_*,
 \qquad Q_N(R)=(n/j)^4 K_j.
$$
若有一个固定参考边的 $C^+$ 有界，则 K 界和单调性已给大盒 $Q^+=O(1)$、$C^+,S^+=O(R^4)$。故 $m_*=0$ 时由同样下界三率都为零。无参考界时不声称零隙推出非负率。

再将全率送回 RF1。任取 $0<c<m_*$，在某充分大的固定 T 有 $A^+(T)\le C^+(T)<(23/1000)e^{-cT}$。对全部足够细的 N 和 $\min L_i\ge 2\lfloor nT\rfloor$ 同时有 $nE_1(L)\ge c$。取逆向比较时只需包括每个固定 $y>R$ 的立方边 $\lfloor ny\rfloor$。故通过起点时
$$
 \lim_{R\to\infty}\liminf_N\inf_{\min L_i\ge nR} nE_1(L)=m_* .
$$
未从这里识别无限体积连续态的 Hamiltonian 谱。

## LS5 · 回查

原 GA2 的 $\delta$ 必须严格小于 $(1-1/p)(1-B/H)$，GA4 的 d 必须先固定。保留这两个条件后没有发现推翻 GA 的反例。EN4 的导数仅用于同一收敛子列。UV1–2 所依赖的场论输入未作独立认证。CO2 的五矩不等式和 $1/40000$ 拒绝余量成立。若只给取整时间，转至五个对齐幂需另用邻近时间割线，故“五盒”指对齐观测，单凭五个取整值的有限误差不可直接代入。

## LS6 · 单个参考盒下，真空概率趋一多快便够

另假设仅有一个固定 $R_a>0$ 满足 $C^+(R_a)<\infty$。记 $F^+(R)=\limsup_N F_{j^3}(j)$，即真空概率负对数的上极限。则无需预先知道 $m_*$，
$$
 \boxed{\liminf_{R\to\infty} R^{12}F^+(R)=0
 \quad\Longleftrightarrow\quad \exists R_0>0,\ A^+(R_0)<23/1000.}
$$
把 F 换成 S 也成立。幂 12 来自粗界，未作最优性主张。

取 $r=\lfloor nR_a\rfloor$。在 (2) 第一式将短边设为 r、基边设为 $j\ge 2r$，终边趋于无穷。则
$$
 K_j\le(j/r)^4\big[(1-r/j)^{-4}-1\big]K_r
 \le128(j/r)^3 C_r .
$$
固定大 R，令 $t=\lfloor j/2\rfloor$、$s=\lfloor(1-R^{-3})j\rfloor$、$\theta=(j-s)/(j-t)$。由 LS4 有 $F_{j^3}(t)\le M R^3$，M 与 R 无关。对去掉一份真空后的和用 Hölder，
$$
 F(s)\le e^{F(s)}-1
 \le (e^{F(j)}-1)^{1-\theta}\,e^{\theta F(t)} .
$$
取 N 上极限时 $\theta\to2R^{-3}$，由 (2) 得
$$
 C^+(R)\le 32 e^{2M} R^{12}\,[e^{F^+(R)}-1]^{1-2R^{-3}} .
$$
沿 $R^{12}F^+(R)\to0$ 的序列，右端趋零，因为 $R^{24/R^3}\to1$。反向由 DL 及 LS4，且 $F(j)\le S_j$。故若不起步，$C^+\ge23/1000$，$F^+,S^+$ 也都有大 R 的正数倍 $R^{-12}$ 下界。结合以上多项式上界，不起步时四个率 $\sigma(C^+),\sigma(Q^+),\sigma(F^+),\sigma(S^+)$ 全为零。通过起点时由 $F(j)\ge e^{-jE_1(j)}/2$ 和 LS4 四率均等于 $m_*$。
