# 外部只给角度时，任意本地轴线上的公平正负号

接 [O1–9](Axes.md) 与 [O10–15](External.md)。这一步不要求下端点规把局部轴化成均匀球面。即使每条轴只沿同一条无向直线取两个相反方向，只要符号有足够的独立性，仍有指数衰减。

## 1　结论

选一个 O10 布局，全部穿面位于 \(X\)。可在 [O2](Axes.md) 里加入任意其它顶点的独立点规。按给定原片 \(q\) 后抽点规、再按实得片抽操作的顺序，要求

1. 这次试验的**角表联合边缘**限于 \(A=\{D>L/10\}\) 后，可写成 \(\lambda_Y(d\theta)\)。
2. 存在一份辅助资料（可以为空），给定 \(q,\theta\) 和这份资料后，非中心处的回拉轴 \(N_i\) 逐点独立且各自均值为零。实际只用在每个预置匹配的端点上联合独立。

则两个正热窗间有
\[
     \boxed{\displaystyle \|\Pi K_>\Pi\|
           \le C\sqrt{H\mathfrak B}\,e^{-c\sqrt L}.}               \tag{O16}
\]
若还对各非中心轴的条件律有统一球帽上端
\[
          \Pr\{|N_i-n|\le r\}\le C_0 r^\eta
                \quad(n\in S^2,\ 0<r<1,\ \eta>0),                 \tag{O17}
\]
则 \(\sqrt L\) 可换成 [O12](External.md) 的 \(\rho=\sqrt{L\log(2+\beta)}\)。例如条件于本地任意选定平面后，轴在其单位圆上均匀，\(\eta=1\) 可用。各轴方向的条件分布和辅助资料可读取本地未改键。实际换元始终由未改键核给定。若 \(\lambda\) 与场无关，无需真空的换轴热迹，直接在原圆用下面的面矩估计，把 \(\mathfrak B\) 换成一即可。

## 2　匹配上先积轴

用 [O4 证明](Axes.md) 的记号，\(a_e^2=(r_i-r_j)^2+(b_i-b_j)^2\)，\(v_e=v(P_e)\)，\(w_e=\beta v_e\)。固定角表，让 \(Z_G\) 只对探测匹配求和。目标端误判所用的 \(Z_G(q)\) 或源端误判所用的 \(-Z_G(S_Gq)\) 均为若干实量之和，逐边写成
\[
  Y_e=-d_e^2/2+d_e^2 v_e/2+X_e,\qquad
  E_N X_e=0,\quad |X_e|\le d_e\sqrt{2v_e},\quad
  a_e^2\le d_e^2\le 2u_e,\quad E_N d_e^2=u_e.                     \tag{O18}
\]
\(E_N\) 始终先给 \(q,\theta\) 和辅助资料。条件 2 使同一匹配各项独立。对任意小固定 \(\lambda>0\)，误判概率不超过各边 \(E_N\exp(\lambda\beta Y_e)\) 的乘积。下面逐边给它们找只看 \(w_e,\theta\) 的非负上端 \(F_e\)。省略边标，置 \(T_*=\lambda\beta u\)，\(y=\lambda\beta Y\)。选小常数 \(t_0\in(0,1)\)，随后再选 \(\lambda\)。

**当 \(T_*\le t_0\)。** 有
\[
 |y|\le T_*+2\sqrt{\lambda T_* w},\qquad E_N y=-T_*/2+T_* w/(2\beta).
\]
用 \(e^y\le1+y+y^2 e^{|y|}/2\)，由 \(2\sqrt{\lambda T_*w}\le w/16+16\lambda T_*\) 及 \(w e^{w/16}\lesssim e^{w/8}\) 得
\[
   E_N e^y\le F=1-T_*/2+C(t_0+\lambda+\beta^{-1})T_* e^{w/8}.
                                                                    \tag{O19}
\]
绝对常数 \(C\) 可对 \(0<\lambda,t_0\le1\) 固定。在复算使用的 \(t_0=10^{-4},\lambda=t_0/2048,\beta\ge10^4\) 下，可取 \(C=50\)。这是因为 \(e^{t_0+16\lambda t_0}\le2\)，\(w e^{w/16}\le6e^{w/8}\)。

**当 \(T_*>t_0\)。** 因 \(d^2\le4\)，O18 给 \(Y\le-d^2/4+4v\)。由 \(d^2/u\in[0,2]\) 和均值一，在该区间给凸指数取弦上端，得到
\[
  E_N e^y\le F=e^{4\lambda w-\lambda\beta a^2/8} f(T_*),
  \qquad f(T_*)=(1+e^{-T_*/4})/2 .                                \tag{O20}
\]
在 O17 下，\(f\) 还可与 \(C'(1+T_*)^{-\eta/2}\) 取最小。确实 \(d^2=a^2+b_i b_j |N_i-\operatorname{Ad}_{V_e}N_j|^2\)，\(u=a^2+2 b_i b_j\)。若 \(a^2\ge u/2\) 直接有指数衰减。否则给定 \(N_j\) 用 O17 得 \(\Pr(d^2/u<s)\le C s^{\eta/2}\)，按 \(s\) 分部积分即得所需的 \(E_N e^{-T_*d^2/(8u)}\) 上端。

## 3　穿面按真实原作用积分

写 \(F_e^2\le A_e+B_e e^{w_e/2}\)，\(A_e,B_e\ge0\) 只看角。对确定表用 [单轴减权 A1](../physical-allspin280/Local.md) 展开子集，有
\[
 E_{\mathbb P_{2d}}\prod_{e\text{ 在匹配}} F_e^2
                     \le\prod_e(A_e+2^{3/2}B_e).                  \tag{O21}
\]
同样适用于原圆。具体地，O19 可取 \(A=(1-T_*/2)^2\)，\(B\le C'(t_0+\lambda+\beta^{-1})T_*\)。先取 \(t_0\) 足够小，再取 \(\lambda\) 足够小、\(\beta\) 足够大，使单边因子至多 \(1-T_*/2\)。O20 用 \(e^{8\lambda w}\le1+16\lambda e^{w/2}\)（\(\lambda\le1/16\)），单边因子至多
\[
   (1+16\cdot 2^{3/2}\lambda)e^{-\lambda\beta a^2/4}f(T_*)^2 .
\]
取 \(\lambda\) 时另要求 \((1+16\cdot 2^{3/2}\lambda)f(t_0)<1\)，即可保留一份 \(f(T_*)\) 的衰减。故两档一致有
\[
      A_e+2^{3/2}B_e\le
        \exp\{-c[\beta a_e^2+\min(1,\beta u_e)]\}.                \tag{O22}
\]
在 O17 下，右端可将 \(\min(1,\beta u_e)\) 换成 \(\log(1+\beta u_e)\)。小 \(T_*\) 处由 \(\log(1+\beta u)\le T_*/\lambda\)，大 \(T_*\) 处结合常数收缩与幂衰减即可。全程都没有把 \(v_e\) 的实得值视作相互独立，O19 和 O20 已经不含给定角后可能有偏的局部轴。

## 4　两种尺度

记 \(W_s=\sum_e[\beta a_e^2+\min(1,\beta u_e)]\)。有
\[
                      D>L/10\ \Longrightarrow\ W_s\ge c\sqrt L .
                                                                    \tag{O23}
\]
设 \(W_s\le\sqrt L\)，置 \(V=\beta U\)。由 O5 和 Cauchy，
\[
 V^2\le W_s(V+\beta^2\sum_e u_e^2)
        \le C W_s(V+V W_s+k^{-2}V^2).
\]
吸收末项得 \(V\le C(W_s+W_s^2)\)，又因 \(u_e\le4\)，有 \(V\le4\beta W_s\)（\(\beta\ge1\)）。由 \(|r_i-r_j|\le a_e(b_i+C a_e)\)，
\[
   \beta\Big(\sum_e|r_i-r_j|\Big)^2
          \le C(V W_s+W_s^2)/\beta\le C W_s^2.
\]
每层取实部中位数的符号，用 [A1 尺度证明](Scale.md) 的逐点角界与 [SKT14](../physical-socket261/README.md) 二维中位数不等式，\(D\le C(V+W_s^2)\)。这证明 O23。对数档中 \(u_e\ge 2 b_i b_j\)，所以总费用至少等于 R1 的 \(W\)，其下端为 \(c\rho\)。

给定角表，在预置七色中选 O22 费用最大的一色。由 O21–23，\(F_\theta(X)=\prod_e F_e\) 对确定表的二阶矩至多 \(e^{-c\sqrt L}\)，对数档为 \(e^{-c\rho}\)。在实际原律中先按 O2 平均点规和表。给定原片、角及辅助资料，两头错误各至多 \(F_\theta(X)\)。积掉辅助资料后，只剩给定原片时的角边缘 \(\lambda_Y\)。用 O10 积外段，再如 O4 按两端 Cauchy，得到 O16。这一步只在估计原律错误概率时更改积分次序。实际 Haar 换元仍使用原表。

若角边缘相对于 \(\lambda_Y\) 的密度在除去 \(\delta\) 质量后至多 \(e^a\)，按 O14 的两端付费即可。具体上端为 \(C\sqrt H(\sqrt\delta+\sqrt{\mathfrak B}\,e^{a/2-c\sqrt L})\)，对数档仍可把 \(\sqrt L\) 换成 \(\rho\)。条件 2 须对去除前的实际轴律核查。

## 5　两张当地标架均能限制角度

设改层互不相邻，取 [O15](External.md) 的两张完整局部标架 \(F_i^-,F_i^+\)。每点预定一个实验室单位轴 \(n_i\)，可由外段决定。允许角表按任意核联合读取
\[
        Y,\qquad (F_i^+)_i,\qquad
        (\mathbb R (F_i^-)^{-1} n_i)_i .
\]
最后一项只读射影直线。取实际 \(g_i=\cos\theta_i+n_i\sin\theta_i\)。给定原片，对上下端点同时平均。上端标架为独立 Haar，下端标架中的 \((F_i^-(q^s))^{-1}n_i\) 各自球面均匀。外段原键不受该平均影响。抽角所见变量的联合律与当地原片无关。给定这些资料后，回拉轴
\[
     \operatorname{Ad}_{s_i^{-1}}n_i
         =F_i^-(q)(F_i^-(q^s))^{-1}n_i
\]
仍各有独立公平正负号。因此 O16 适用。这里可按全部射影方向和上端标架同时设约束，实际角可为确定连续函数。若改读下端完整有向坐标，这个公平符号论证就不成立。
