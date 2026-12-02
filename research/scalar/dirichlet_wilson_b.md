# Dirichlet GRH、同余素时距与 Wilson 静止剪切

2026 年 12 月 2 日。对同一冻结的静止 Wilson 源，Dirichlet GRH 提供了一个带显式范围的取样定理。每个充分大的倍距尺度可选同余类中一个素时距 \(k_jh\)，使 \(2^j\le k_j<k_{j+1}\le2k_j\)。若原场在每个这样的窗口有一条满足临界预算的曲率行，重叠递推可传回全部倍距尺度。在真正的有限空间 Wilson 强耦合盒，把裸对角源投影到立方群 \(E\) 分量后，可确定证明任意时距都有 \(1\le R_E,\kappa_E<1+2\cdot10^{-30}\)。后一个界来自 Wilson 转移算子与该源的重叠。现有输入允许的 \(\beta\) 区间随体积收缩。[同一 Wilson 源的原定义](ward_diagonal_stencil.md) · [有限盒输入](rest_overlap_strong_box.md) · [精确复算](dirichlet_wilson_b.py)

## 原始定理和独立核验

2026 年 11 月 20 日，Levent Alpöge 公布了他与 Claude 的 Lean 证明，四页说明末附原始档案分卷。原版使用 Lean 4.33.1 和 Mathlib `0df444a3`。11 月 25 日，Luke Sernau 与 Anthropic 同事及 Claude 公布精简证明 `72fead10`，使用 Lean 4.35.0 和 Mathlib `56a00585`。同一提交中，可读版有 803 个 Lean 源文件、299,902 行非空非注释代码，紧凑版为 794 个、76,149 行。Sutherland 对比的五个定理和顶层数学定义在两个 Mathlib 版本中相同，底层库的全部定义并未逐对形式化为等价。[Alpöge 原始说明](https://alpo.ge/remark.pdf) · [Sernau 固定提交](https://github.com/lsernau/grh-lean/commit/72fead10) · [Sutherland 对两版的核验](https://math.mit.edu/~drew/shortgrh/)

五个形式化结论可逐个读出。`riemannHypothesis` 证明 Mathlib 的 RH，`riemannZeta_eq_zero_re` 以排除负偶数与极点 \(1\) 的定义重述。`LFunction_ne_zero_of_half_lt_re` 给每个整数模数 \(q\ge1\)、每个复 Dirichlet 特征 \(\chi\bmod q\) 的 \(\Re s>1/2\) 无零性，平凡特征的 \(s=1\) 除外。`LFunction_eq_zero_re` 断言 \(0<\Re s<1\) 内的零点全部满足 \(\Re s=1/2\)，包含非本原特征。`LFunction_eq_zero_re_of_isPrimitive` 是本原特征特例。对非本原 \(\chi\)，与本原诱导特征相比多出的有限 Euler 因子的零点可在 \(\Re s=0\)，开带边界必须保留。[定理入口](https://github.com/lsernau/grh-lean/blob/72fead10/grh/src/Main.lean) · [定义与量词](https://github.com/lsernau/grh-lean/blob/72fead10/grh/src/Statements.lean) · [函数方程推导](https://github.com/lsernau/grh-lean/blob/72fead10/grh/src/New/Main.lean)

MIT 的 Andrew Sutherland 在两页核验记录中标出的最后更新时间均为 2026 年 11 月 27 日 17:27 UTC。原版 175,187 个模块编译并逐个回放，nanoda、con-leche 检查完整导出，con-leche 与 con-ron 核对五个挑战陈述。五个证明只用 `propext`、`Classical.choice`、`Quot.sound`。短版两个版本都通过 `lake comparator --paranoid`，紧凑版在两台机器通过，可读版在内存充足的一台完整通过。这里核读固定源码、定理与公开日志，本机运行本文的有理证书。[原版核验记录](https://math.mit.edu/~drew/grh/) · [原版公理日志](https://math.mit.edu/~drew/grh/audit.log) · [短版完整核验记录](https://math.mit.edu/~drew/shortgrh/)

精简证明的中间量也有明确对象。定理 `star_inequality` 给 \(m\,\mathrm{totalRemainder}\le f a(\log b)^5\)。这里 \(m\in[\sqrt{x},2\sqrt{x}]\) 是 theta 提升链长度。定理 A 控制短整形式和格指数，B 保证足够多的独立形式，C 给提升后的同一 Gram 行列式与指数之和的下界。两端消掉共同主项，才得到上述不等式。`Data.primeRemainder_le` 中对应的算术余项是
\[
 \sum_{\substack{n\le x\\n\equiv1\bmod q}}\Lambda(n)(1-\chi_K(n))
       (1/n-1/x)-\log x/\varphi(q)-c_q .
\]
Wilson 反射给 \(G_{ij}=C(s_i+s_j)\ge0\) 的矩阵意义，而 \(\det G\) 可随两个正谱质量接近而任意小。例如两个时移 \(0,h\) 的行列式为 \(\omega(1-\omega)(x-y)^2\)，\(x,y\in(0,1)\) 是转移值，\(0<\omega<1\)。要在这里使用 A–C 的余体积比较，还需同一个 Wilson 行列式的定量下界、受控的整格指数及与两边余项相同的主项。[固定源码的主不等式](https://github.com/lsernau/grh-lean/blob/72fead10/grh/src/New/Reduction/MainInequality.lean) · [算术余项与尺度](https://github.com/lsernau/grh-lean/blob/72fead10/grh/src/New/Reduction/OneSidedBound.lean)

## 已经解除假设的算术界

- 令 \(\psi(x)=\sum_{n\le x}\Lambda(n)\)，其中 \(\Lambda(p^r)=\log p\)（\(r\ge1\)），其他整数的值为零。Schoenfeld 1976 年定理 10 式 (6.2) 的 RH 假设已可代入，给每个实数 \(x\ge73.2\) 的严格不等式 \(\lvert\psi(x)-x\rvert<\sqrt{x}(\log x)^2/(8\pi)\)。Sutherland 将紧凑短版与等价式项目 `0e52d7b1` 联合重建，11 月 26 日 19:51:20 UTC 对无 RH 假设的结论完成核验。[Schoenfeld 原文](https://www.ams.org/mcom/1976-30-134/S0025-5718-1976-0457374-X/S0025-5718-1976-0457374-X.pdf) · [端到端核验日志](https://math.mit.edu/~drew/shortgrh/schoenfeld-bound-lake-comparator-paranoid.log)
- Dudek、Grenié 与 Molteni 的定理 1.1 表 1 第一行给出，对 \(q\ge3,\ (a,q)=1,\ x\ge (23\varphi(q)\log q)^2\)，若 \(H\ge\varphi(q)(\tfrac12\log x+\log q+12)\sqrt{x}\)，则 \((x-H,x+H)\) 含素数 \(k\equiv a\bmod q\)。该文第 2 节写出本原 Dirichlet \(L\) 函数与补回有限 Euler 因子的公式，因而所用 GRH 精确落在已核验的范围内。这里使用 2019 年 1 月 14 日的修订版 v2，其常数与早期版本不同。[作者原文，定理 1.1 与表 1](https://arxiv.org/pdf/1606.08616v2) · [版本和期刊记录](https://arxiv.org/abs/1606.08616v2)
- 原版证明与 `Robin1984` 提交 `5ce18bf3` 组合后，核验了 \(\sigma(n)<e^\gamma n\log\log n\) 对 \(n>5040\) 成立，以及 \(\sigma(n)\le H_n+e^{H_n}\log H_n\) 对 \(n\ge1\) 成立。对每个 \(K=\mathbb Q(\zeta_q)\) 也得到有场依赖起点的修正理想除数和界，其右侧含 \((12+3\log|D_K|)/\sqrt{\log N\mathfrak a}\)。有限阿贝尔扩张 \(K/\mathbb Q\) 的 \(\zeta_K\) 可分解为本原 Dirichlet \(L\) 函数之积，因而继承临界带结论。一般数域的 Dedekind \(\zeta\)、一般 Hecke \(L\)、非阿贝尔高维 Artin \(L\) 或自守 \(L\) 仍需各自的假设或额外分解。[MIT 组合证明及独立检查](https://math.mit.edu/~drew/grh/) · [修正版定义与等价范围](https://github.com/kimihiro64/Robin1984/tree/5ce18bf3) · [阿贝尔分解与 Kronecker–Weber 定理](https://ocw.mit.edu/courses/18-785-number-theory-i-fall-2021/mit18_785f21_lec20.pdf)

## 可直接作用于实际相关函数的算术求积

冻结原静止应力或其非零纯剪切准备，写 \(c(s)=C(t_0+s)/C(t_0)=\int e^{-s m}\,d\nu(m)\)，\(\nu\) 是概率测度。固定 \(h>0\)，对 \(73.2\le X<Y\)，设 \(B_Y=\sqrt{Y}(\log Y)^2/(8\pi)\)。把 \(F(u)=c(hu)\) 与 \(D(u)=\psi(u)-u\) 作 Stieltjes 分部积分，得到
\[
\left|\sum_{X<n\le Y}\Lambda(n)c(hn)-\int_X^Y c(hu)\,du\right|
 \le 2 B_Y c(hX).
\]
边界项分别至多 \(B_Y F(Y),B_Y F(X)\)，积分项至多 \(B_Y[F(X)-F(Y)]\)。这对每个冻结源、每个真空相都成立，无需辨识 \(d\nu\) 的形状。例取 \(X=2^{30},Y=2X\)，两边除以 \(Y-X\) 后，误差严格小于 \(961\,c(hX)/262144<c(hX)/256\)。误差单位是左端相关 \(c(hX)\)，在深时区不能把它换成积分平均的任意小相对误差。[Schoenfeld 定理及再核验](https://math.mit.edu/~drew/shortgrh/) · [有理常数复算](dirichlet_wilson_b.py)

## 同余素时距的临界曲率判据

令 \(R(s)=c(2s)/c(s)^2,\ \kappa(s)=R(2s)/R(s)\)。由 \(\ell(s)=\log c(s)\) 的凸性，
\[
 (\log R)'(s)=2[\ell'(2s)-\ell'(s)]\ge0.
\]
对同一正谱，这给一般时距的单调量。取 \(p=2n+3\)，其中 \(n\) 是固定准备中的时间差阶数。可用 \(w_j=j+1\) 或 \(w_j=(j+1)H_{j+1}\)。对每个充分大的 \(j\)，若在一个同余素数 \(k_j\) 上证得
\[
 2^j\le k_j<k_{j+1}\le2k_j,\qquad
 \kappa(k_jh)\le K_j=2^p\,w_{j+1}/w_j,
\]
则
\[
 R(2^jh)\le R(k_jh)
 \le R(k_Jh)\,2^{p(j-J)}w_j/w_J\qquad(j\ge J).
\]
只使用了 \(R(k_{j+1}h)\le R(2k_jh)\)。起始常数 \(D=R(k_Jh)/(2^{pJ}w_J)\) 有限；如需预先指定的 \(D\)，还要支付该起点。对原静止应力，Ward 逆矩给 \(\sum_j2^{pj}c(2^jh)<\infty\)。结合该包络及 \(w_j\) 的对数凹性和 \(\sum 1/w_j=\infty\)，可按平方递推推出正的静止质量下缘。对带剪切的混合源，或规范匹配后的纯 \(E\) 源，这又给完整谱隙至少为相应静止下缘的一半。[Ward 尾部递推](ward_overlap_tail.md) · [剪切阈到全谱](shear_gap_transfer.md)

**一个整端点窗口。** 取 \(q\ge3,\ (a,q)=1,\ Q=\lceil\log_2(2q)\rceil,\ N_j=2^j\)，定义
\[
 H_j=\varphi(q)(j+2Q+32)\lceil\sqrt{N_j}\rceil,\qquad
 I_j=(N_j+8H_j,\ N_j+10H_j).
\]
从 \(j\ge16,\ 10H_j\le N_j,\ N_j\ge(23\varphi(q)Q)^2\) 起即可。窗口中心 \(x=N_j+9H_j<2N_j\)。用 \(\sqrt2<3/2,\ \log2<1,\ \log q\le Q\) 得 \(H_j\ge\varphi(q)(\tfrac12\log x+\log q+12)\sqrt{x}\)，上引定理保证每窗有素数 \(k\equiv a\bmod q\)。对这些 \(j\)，
\[
 \frac{H_{j+1}}{H_j}
 \le\frac{49}{48}\left(\frac32+\frac1{256}\right)<\frac85 .
\]
因此一窗中任一候选都小于下一窗中任一候选，且下一窗上端不超过本窗下端的两倍。后续尺度自动满足起始条件。这里的相对时间偏移为 \(O_q(j2^{-j/2})\)。对 \(q=4,\ a=1\)，上述保守条件从 \(j=21\) 成立，前三窗的首个合格素数为 3,465,029、6,160,393、11,216,113。直接取倍距时刻也可做原来的试验，同余素窗适用于只掌握特定时间平移的情形。[2019 年定理的参数](https://arxiv.org/pdf/1606.08616v2) · [四组同余类的试除复算](dirichlet_wilson_b.py)

在只做全局重叠检验时，还可定量控制时间位移对临界常数的影响。令 \(r(s)=\log R(s)\)，用 \(\ell'(s)\ge\ell(s)/s\) 及 \(\ell'(2s)\le[\ell(4s)-\ell(2s)]/(2s)\) 得
\[
 0\le r'(s)\le[r(s)+r(2s)]/s.
\]
若 \(s=2^jh\) 处有原临界包络，则 \(r(4s)=O(j)\)。在上述窗口统一有 \(0\le r(kh)-r(s)\le2r(4s)\log(k/2^j)=O_q(j^2\,2^{-j/2})\)。因此已有原包络时，换到素时距的相对代价趋于零，整个尾部该项误差之和也有限。反向从素时距读出 \(R(2^jh)\) 时只需单调性。

要送给原 Wilson 环方程，可取每窗有限个合格素数，分别选有理 \(z_k>0\)，用预定的正有理权 \(a_k\) 提交一个线性行
\[
 \sum_{k}a_k\left(2z_k c(kh)-3c(2kh)+\frac{c(4kh)}{K_j z_k^2}\right)\le0.
\]
至少一项非正，三项算术–几何均值不等式给这个 \(k\) 的 \(\kappa(kh)\le K_j\)。于是每窗允许选择实际通过的 \(k_j\)，几何嵌接对全部候选同时成立。各项乘同一 \(C(t_0)>0\) 即得到未归一单副本读数。时间圆上仍须处理返回跃迁，按原顺序取连续、扩盒、静止涂抹与指定真空的极限。直接的全局重叠版本只需 \(2^j\le k_j\) 再以单调性向左传递。[原 Wilson 有理尺规与热圆实测](ward_overlap_attack/REPORT.md)

**素数跨得过远时的反例。** 在转移值 \(1/2,1/8\) 分别放质量 \(4^{-12},1-4^{-12}\)，于是 \(c(s)=4^{-12}2^{-s}+(1-4^{-12})8^{-s}\)。\(5,13\) 都是 \(1\bmod4\) 的素数，而 \(13>2\cdot5\)。精确交叉相乘得
\[
 184<R(13)/R(10)<185,\qquad 54645<\kappa(5)<54646,\quad 1<\kappa(13)<2.
\]
这解释了局部曲率行为什么需要上述嵌接条件，也给独立的正谱例子说明素时距本身不能保证曲率小。这个两原子例有正隙，样例的谱权完全给定，与真实作用中的谱权分开处理。[两原子有理证书](dirichlet_wilson_b.py)

## 纯 \(E\) 裸 Wilson 源的全时距确定界

取普通四维各向同性 \(\mathrm{SU}(2)\) Wilson 模型，固定三维周期空间边长 \(L\ge5\) 格、\(V=L^3\)，时间先取真空。沿一个格步的时带，用空间端片等权、全空间求和的三个对角差 \(D_i\)，令 \(D_i^E=D_i-\frac13\sum_{r=1}^3 D_r\)。这正是档案里立方双重态的一个分量（整体号和尺度在比值中消去）。旋转协变确保标量扣除在每个 \(\beta\) 都是精确投影。取 \(t_0=b=n=1\) 格，\(0<\beta\le10^{-12}V^{-2}\)。本节物理输入是既有强耦合盒的确定算子估计。[强耦合投影与向量估计](rest_overlap_strong_box.md) · [裸剪切的原定义与两档读数](shear_wilson_archive.md)

写 \(T\) 为真空本征值归一后的转移，\(q_\beta=(I_2(\beta)/I_1(\beta))^4>0,\ A=(T-P_\Omega)/q_\beta,\ \delta=3V\beta\)。令 \(P_4\) 为零动量的三个基本方环取向在 Haar 空间上的投影，\(Q_{\rm low}\) 为 \(A\) 靠近 1 的谱投影。强耦合估计给
\[
 \|A-P_4\|\le1000\delta,\qquad
 \|Q_{\rm low}-P_4\|\le4000\delta,\qquad q_\beta\le\delta .
\]
\(Q_{\rm low}\) 的立方群表示为一份标量与一份 \(E\)。在这一份 \(E\) 内，\(T\) 只有一个本征值 \(x_E>0\)，其余 \(E\) 态的转移值更小。设 \(g=P_E K_i\Omega\) 是实际向量，\(g_0=P_E K_{i,0}1\) 为同一纯 \(E\) 源的 Haar 向量。三个取向及 Haar 正交性给 \(P_4g_0=g_0,\ \|g_0\|^2=1/(24V)\)。由于投影不扩大范数，\(\|g-g_0\|\le60\delta\)。故设 \(\eta=\delta(4000+60\sqrt{24V})\) 后有
\[
 \|(1-Q_{\rm low})g\|\le\eta\|g_0\|,\qquad
 \|Q_{\rm low}g\|\ge(1-\eta)\|g_0\|.
\]
冻结读者的权去掉公共 \(q_\beta\) 后是 \(A(1-q_\beta A)^2\)。在高能群，\(A\) 的谱在 \([0,1000\delta]\)，该权至多 \(1000\delta\)。在低群其下界为 \((1-1000\delta)[1-q_\beta(1+1000\delta)]^2>1/2\)。因此最高可见转移值所占归一权 \(w_E\) 满足
\[
 \frac1{w_E}-1
 \le2000\delta\left(\frac{\eta}{1-\eta}\right)^2
 \le\frac{25947}{15624999994187500000540562500000000}
 <2\cdot10^{-30}.
\]
这里用了 \(V\ge125,\ \delta\le3/(125\cdot10^{12}),\
\eta\le(3/10^{12})(4000/125+30)=186/10^{12}\)。这给的是权重误差。\(x_E\) 自身随耦合变化，\(q_\beta\sim(\beta/4)^4\)。[原估计的常数及 Haar 归一化](rest_overlap_strong_box.md)

现对任意实 \(s>0\)，\(w_E x_E^s\le c_E(s)\le x_E^s,\ c_E(2s)\le x_E^s c_E(s)\)。故 \(R_E(s)\le1/w_E\)，又由 \(R_E\ge1\) 和单调性得 \(1\le\kappa_E(s)\le1/w_E\)。整数 \(s\) 是原格时距，实数是同一正转移的谱插值。另一路保守复核只用原文公布的三项 \(10^{-5}\) 误差，低 \(E\) 权在原混合 Haar 范数平方单位下至少 \(1/3-10^{-5}\)，所有高群权之和至多 \(3\cdot10^{-5}\)，从而 \(1/w_E\le100006/99997=:T_0\)。[独立有理复核](dirichlet_wilson_b.py)

令有理二进尺规 \(z=\alpha x_E^s\) 满足 \(1/2\le\alpha\le1\)。对全部 \(K_R\ge3/2,\ K_\kappa\ge32\)，归一线性行有严格余量
\[
 \frac{L_R}{c_E(s)}\le T_0\alpha+\frac1{K_R\alpha}-2
 \le-\frac{49985}{299991}<-\frac17,\qquad
 \frac{L_\kappa}{c_E(2s)}\le2T_0\alpha+\frac1{K_\kappa\alpha^2}-3
 \le-\frac{3099331}{3199904}<-\frac{19}{20}.
\]
凸函数在两个端点取最大值。所需二进数总存在，若做有限阶搜索，可枚举 \(2^{-r}\) 再检查实际行。因此 \(p=5,\ D=3/2\) 的起始全局预算和全部局部临界预算，在该固定强耦合盒的裸纯剪切均得到支付。极小耦合区间、真空优先及有限盒是这一步的条件。原连续轨迹的归一 Ward 截面、生产耦合和扩盒后需再次给出所选行的动力学符号。[原格族的截面选择](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Cross.lean#L43-L55) · [实际三个热圆的边界](ward_overlap_attack/REPORT.md)

运行 `python3 -B -m scalar.dirichlet_wilson_b` 可同时复核四个同余类各 12 个短窗、两条谱的递推、有限盒有理余量及求积常数。素数用整数试除验证，谱比与各上界用精确分数。本次没有把有限盒的 \(\beta\) 区间外推到连续质量隙。[复算程序](dirichlet_wilson_b.py)
