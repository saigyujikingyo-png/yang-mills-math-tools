# 最低根窗内不同纵整数的计数与窗外增长

2026-12-31。沿用 [Omni](../physical-omni328/Omni.md)、[Difference](../physical-omni328/Difference.md)、[Edge](../physical-omni328/Edge.md) 同一原史和全部物理前件。本页只用其中给出的换基矩、参考表和一时热权上界。所有对数均为自然对数。

## 1　结论

设 \(A>1\) 固定，\(H=\log Y,\ d_L\le AH\)，\(\Delta_i=d_i-d_L\)。一致于 Edge (E8) 的窗口
\(CH^3/Y^2\le\delta\le 1/H\)，记
\[
 U=Y\sqrt{H\delta},\quad v=1/\sqrt{H\delta}\ge1,\qquad
 K_L(\delta)=\#\{k_i:i\in I_L,\ \Delta_i\le\delta\}.
\]
只用原有前件就有
\[
 \boxed{\quad K_L(\delta)
 \ \gg_A\ \frac{U}{H}\frac{\log H}{\log\log H}.
 \quad}                                                     \tag{R1}
\]
常数允许依赖原固定前件，且只论充分晚层。特别在下端有
\(\gg H\log H/\log\log H\) 个不同纵整数，在 \(\delta=H/Y\) 时有
\(\gg\sqrt Y\log H/\log\log H\) 个。计重下界仍用 (E8)。

更细地，按真重数记窗外各段
\[
 M_j=\sum_{i\in I_L:\ 4^j\delta<\Delta_i\le4^{j+1}\delta}
                       e^{-v\Delta_i},\qquad
 h_j=\log\max(1,M_j/U),\qquad
 \Lambda=1+\sum_{j\ge0}2^{-j}h_j.
\]
有
\[
 \boxed{\quad
 K_L(\delta)\gg_A
  \frac{U}{\Lambda}\,
   \frac{\log(2+\Lambda)}{\log\log(e^e+\Lambda)} .
 \quad}                                                     \tag{R1a}
\]
因为 \(M_j\le G_L(1)/P_L\ll Y^A\)，
\(\Lambda\le1+2\log\max(1,G_L(1)/(U P_L))\ll_A H\)。
(R1a) 右端关于 \(\Lambda\) 的因子在充分大处递减，在任意固定正紧段有正下界，故蕴含 (R1)。在 \(d_L\le H+O(\log H)\)、\(\delta=1/H\) 时已有
\[
 K_L(1/H)\gg \frac{Y}{\log H}\,
                      \frac{\log\log H}{\log\log\log H}.
\]

**达到计重尺度的充分条件。** 若有与层无关的 \(B,C_1>0\) 使
\[
 \#\{i\in I_L:\delta<\Delta_i\le r\delta\}
        \le C_1 U r^B\qquad(1\le r\le4H^2),                 \tag{R1b}
\]
则 \(K_L(\delta)\gg_{A,B,C_1} U\)。确实 \(2^j\le H\) 时 \(h_j\ll_{B,C_1}1+j\)，其余 \(j\) 的加权总和为 \(O_A(1)\)。条件只涉及窗外。反过来若沿子列 \(K_L(\delta)=o(U)\)，必有 \(\Lambda\to\infty\)，且某个随层而变的 \(2^j\le H\) 满足 \(h_j\gg\Lambda 2^j/(1+j)^2\)，由 \(\sum(1+j)^{-2}<\infty\) 即得。原史下尚未证明 (R1b)。

## 2　按窗外各段的实权分配多项式次数

先定充分大的 \(C_*\) 只依赖 \(A\)，再取
\(E>2A+C_*\log3+100\)，接着按 Omni 选 \(D\)、\(R=D!\)，按 Edge 放大 \(C\)。最后定足够大的固定 \(\lambda_0\ge2\)，可依赖 \(D\)。置
\[
 \lambda=\max(\lambda_0,\min(H,\Lambda)),\quad
 s=\lambda v,\quad Q'=Y/(D^2s)=U/(D^2\lambda),\quad
 n=2\lfloor C_*sH/2\rfloor .
\]
晚层上 \(1\le s\le Hv=\sqrt{H/\delta}\)，故 \(Q'\ge C_D H\)。有 \(\Lambda\ll_A\lambda\) 且 \(\lambda\le\lambda_0\Lambda\)。Difference §3 在这批模数中给含最大节点的可用参考表 \(\mathcal E_0\)，模数 \(q_0\in[Q'/2,Q']\)。在 \(L=0\) 时，这里用到最大节点可取 \(0<|k|\le Y^2\)。

记 \(B_*=n/s\)、\(T_0=\sqrt{B_*/\delta}\)。对满足 \(4^j\delta<B_*\) 的非负整数 \(j\) 置
\[
 m_j=\lceil8\pi T_0\,2^{-j}\rceil,\qquad
 l_j=\lceil16(\lambda+j+1+h_j)\rceil .
\]
用归一 Dirichlet 和 \(D_m(z)=m^{-1}\sum_{b=0}^{m-1}\exp(ibz)\)，构造
\[
     F(\cos\theta)=\prod_{j:\,4^j\delta<B_*}
                        |D_{m_j}(\theta)|^{2l_j}.
\]
这是实偶三角多项式，Fourier 系数非负且总和为一。次数至多
\[
 \sum_j (m_j-1)l_j
   \le 8\pi T_0\sum_j2^{-j}l_j
   \ll_A T_0\lambda\le n.
\]
末式由 \(n/T_0=\sqrt{ns\delta}\ge\sqrt{C_*/2}\,\lambda\) 及先取 \(C_*\) 充分大得到。\(\Lambda\ll_A\lambda\) 的常数与 \(C_*,D,\lambda_0\) 无关。Chebyshev 递推给 \(F\) 的幂基系数绝对和至多 \(3^n\)。

取同一行上
\[
 \xi_i=e^{-s\Delta_i},\qquad
 \theta_i=\arccos(e^{-s\Delta_i/n}),\qquad
 f_i=\xi_i F(\cos\theta_i)\in[0,1].
\]
在最大节点有 \(f_i=1\)。若 \(4^j\delta<\Delta_i\le\min(4^{j+1}\delta,B_*)\)，由 \(1-\cos\theta\le\theta^2/2\) 及 \(1-e^{-x}\ge x/2\) 于 \([0,1]\)，有
\(\theta_i\ge\sqrt{\Delta_i/B_*}\ge2^j/T_0\)。故
\( |D_{m_j}(\theta_i)|\le\pi/(m_j\theta_i)\le1/8\)。
当 \(\Delta_i>B_*\) 时直接用 \(e^{-s\Delta_i}\le e^{-(s-1)B_*}e^{-\Delta_i}\)。因此
\[
 \sum_{i\in I_L:\,\Delta_i>\delta} f_i
    \le \sum_j M_j8^{-2l_j}
       + e^{-(s-1)B_*}G_L(1)/P_L
    \le Ue^{-64\lambda}+O(Y^{-80}).                           \tag{R2a}
\]
用到 \(32\log8>66\)、\(s\ge2\) 及 \(B_*\ge(C_*/2)H\)。这是全行的上界，下面单独处理各模数中可能受窗外项影响的余类。

## 3　固定同一批实权，逐模删去少数余类

取 \(J=\lfloor\lambda\rfloor\)，\(d\) 为不超过 \(Q'/J\) 的最大正整数且 \(d\equiv1\bmod R\)，取
\(\mathcal P=\{p\text{ 素数}:J/16<p\le J\}\)。
由 \(Q'/J\ge C_D\ge 2R+2\)，有
\[
        Q'/(2J)\le d\le Q'/J,\qquad Q'/32<dp\le Q'.
\]
取 \(\lambda_0\) 足够大使 \(p>D\)。对每个 \(p\) 单独用 \(q=dp\)，允许 \(p\mid d\)。其全部素因子均大于 \(D\)，故 \(1\le j<dp\) 时，\(j/(dp)\) 约分后的分母在 \((D,Q']\) 内。由 Omni §2 的 (5) 逐项换基，每个热时取同一 \(C_t\)。按 (6) 反演，\(L\ne0\) 可用全部余类，\(L=0\) 只用非零余类。用 \(q_0/(dp)\le32\) 和 Omni (7) 对 \(F\) 作线性组合，得
\[
      \sum_{i\in I_L:\, k_i\equiv r\ ({\rm mod}\ dp)} f_i
                =B_0/p+O(Y^{-80}),\qquad
 B_0=\frac{q_0}{d}\sum_{i\in\mathcal E_0}f_i\ge J/2.             \tag{R2b}
\]
这是逐个可用余类的式子。这里没有用模 \(dpp'\) 的信息。

对窗内每个不同纵整数记 \(u_k=B_0^{-1}\sum_{i\in I_L:\, k_i=k,\ \Delta_i\le\delta}f_i\)。
对某个固定 \(p\)，若一可用余类中删掉的 \(f_i\) 总和超过 \(e^{-16\lambda}\)，称这个余类有损。由 (R2a)，这样的余类至多
\[
        U e^{-48\lambda}+O(Y^{-64})\le dp/1000,
\]
末步用 \(dp>U/(32D^2\lambda)\) 并在 \(D\) 之后取 \(\lambda_0\) 充分大。所有其余可用余类满足
\[
             \left|\sum_{k\equiv r\ ({\rm mod}\ dp)} u_k-1/p\right|
                    \le e^{-15\lambda}.                        \tag{R2}
\]
同一个 \(k\) 在所有模数上使用同一个 \(u_k\)。只把原热矩的高精度用于 (R2b)，删窗后另计误差。

取 \(a\bmod d\)，若 \(L=0\) 要求 \(a\ne0\)。令 \(S_a\) 为窗内属于该类的不同纵整数。每个 \(p\) 按 \(r=a+jd\pmod{dp}\)，\(0\le j<p\)，把 \(S_a\) 分成 \(p\) 个互不相交的组。它们全可用，这一点不需要 \(p\) 与 \(d\) 互素。若有损组多于 \(p/4\)，就从该 \(a\) 删去素数 \(p\)。对每个 \(p\) 至多 \(d/250\) 个 \(a\) 需删。故至少 \(d/4\) 个可用的 \(a\) 留下了至少一半的素数，记为 \(\mathcal P_a\)，因可用的 \(a\) 原有至少 \(d/2\) 个。下节证明每个这样的 \(S_a\) 均有 \(\gg J\log J/\log\log J\) 个元素。不同 \(a\) 的集合不交，且 \(dJ\ge Q'/2\)，求和即得 (R1a)。

## 4　从同一组实数中取出许多不同的有理和

先记两个初等界，取 \(\lambda_0\) 充分大，使以下关于 \(J\) 的大数估计在全部 \(J\ge\lfloor\lambda_0\rfloor\) 时成立。此时
\[
         \sum_{p\in\mathcal P}\log p\ge J/4,
         \qquad P:=\prod_{p\in\mathcal P}p\le e^{3J}.            \tag{R3}
\]
确实记 \(\mathcal U(n)=\operatorname{lcm}(1,\ldots,n)\)。对每个素数，二项式系数 \({n\choose\lfloor n/2\rfloor}\) 中的指数按各素数幂相加，每项为零或一，故该系数整除 \(\mathcal U(n)\)。而新增于 \((\lceil n/2\rceil,n]\) 的每个素数幂都贡献一项，故 \(\mathcal U(n)/\mathcal U(\lceil n/2\rceil)\) 整除该系数。由最大二项式系数的均值下界和上端递推，
\[
             n\log2-\log(n+1)\le\log \mathcal U(n)\le3n.
\]
扣除指数至少二的素数幂，费用至多 \(\sqrt n\log n\)，故 \(\sum_{p\le n}\log p\ge n/2\) 于晚层。再删去 \(p\le J/16\) 即得 (R3)。

固定上节留下至少一半素数的任一 \(a\)。有 \(|\mathcal P_a|\ge J/(8\log J)\)。设 \(S=S_a,\ N=|S|,\ \tau=\log J/\log\log J\)，反设 \(N\le J\tau/512\)。对每个 \(p\in\mathcal P_a\)，至少一半的组既无损且大小不超过 \(4N/p\le\tau/8\)。以概率 \(\rho=(\log J)^{-3}\) 逐元素独立抽取 \(S'\subset S\)。对某个固定 \(p\)，这些小组被完整抽中的事件相互独立，每个事件的概率至少
\[
                 \rho^{\tau/8}=J^{-3/8}.
\]
因此完整抽中的小组数 \(X_p\) 满足 \(\mu_p=\mathbb E X_p\ge J^{5/8}/32\)。取 \(M=\lfloor\sqrt J\rfloor\)，由 \(\mathbb E e^{-X_p}\le e^{-(1-e^{-1})\mu_p}\)，有
\[
       \Pr(X_p<M)\le\exp(M-(1-e^{-1})\mu_p)=o(1/J).
\]
只对各 \(p\) 用并集界，再对抽中元素数用 Markov 不等式，故可同时有
\[
              |S'|\le2\rho N,\qquad X_p\ge M\quad(p\in\mathcal P_a).
\]

为每个 \(p\) 选定 \(M\) 个完整抽中的小组并排序。任取向量 \(c=(c_p)\)，\(0\le c_p\le M\) 为整数，把各 \(p\) 的前 \(c_p\) 个组相加。记每个 \(k\in S'\) 被使用的次数为 \(m_k(c)\)，同一 \(p\) 至多用一次，故 \(0\le m_k(c)\le |\mathcal P_a|\)。由 (R2)
\[
   \sum_{k\in S'}m_k(c)u_k
         =\sum_{p\in\mathcal P_a} c_p/p+O(J^2 e^{-15\lambda}).            \tag{R4}
\]
若 \(c\ne c'\)，右端的两个有理主项之差至少为 \(1/P\)。因为 \(M<p\)，乘以 \(P\) 后模任一有差别的 \(p\) 即可辨别。由 (R3) 及 \(J\le\lambda\)，两份误差之和小于 \(1/P\)，故 \(m(c)\ne m(c')\)。于是
\[
 \underbrace{|\mathcal P_a|\log(M+1)}_{\ge J/16}
      \le |S'|\log(1+|\mathcal P_a|)
      \le 2\rho N\log(1+J)=o(J),
\]
矛盾。这个论证只用了同一素数下各组互不相交，不要求不同素数下独立。

## 5　范围与复算

\(|k|\le Y^2\) 在原菜单的零横行中保证参考表命中最大节点，新增的分组下界不需要对窗内其余整数另加大小假设。没有把 (R2) 的误差当作零，没有在每模设定不同实权，也没有用 \(dpp'>Q'\) 的联合余类。(R1) 距计重下界还差 \(H\log\log H/\log H\) 的量级。未构造排除全段 \(K_L(\delta)\gg_A U\) 的同史例。

在本目录运行 `python3 -IB residcheck.py`。标准库整数与有理数检查共 18,179 项。最小公倍数与素数积 6,081 项，模数与可用余类 11,772 项，核多项式 90 项，同模抽样母函数 3 项，跨模计数向量 233 项。模数样例包括 \(p\mid d\)。母函数检查枚举每个样例的全部子集。计数向量检查允许不同素数的组在同一整数处重叠，并给同一批整数权加固定微扰。有限复算不检验原史前件或渐近估计。
