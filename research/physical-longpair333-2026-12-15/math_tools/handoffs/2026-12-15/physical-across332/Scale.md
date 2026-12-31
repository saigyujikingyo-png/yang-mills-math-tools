# 在多数窗口取得与计重相同阶的不同纵整数下界

2026-12-31。沿 [Omni](../physical-omni328/Omni.md)、[Difference](../physical-omni328/Difference.md)、[Edge](../physical-omni328/Edge.md) 的原史、峰列、有限菜单、真三整数、归一和限序。只用 Omni (5)–(7)、一时行总权有界、[Full (F1)](../physical-subarc320/Full.md) 及 Difference 的最小公倍数估计。下文另选辅助次数常数。设 \(H=\log Y\)，固定 \(A>1\)，取任意 \(d_L\le A H\) 的横行。记
\[
 \Delta_i=d_i-d_L,\qquad U(r)=\#\{i\in I_L:\Delta_i\le r^2/H\},
 \qquad V(r)=\#\{k_i:i\in I_L,\ \Delta_i\le r^2/H\}.
\]
这里 \(r\) 为窗宽乘 \(H\) 后开方。对 \(0<r\le H\) 有
\[
 1\le U(r)\le C Y^{A+1},\qquad
 \sum_{i\in I_L}e^{-s\Delta_i}\le C Y^A\quad(s\ge1).           \tag{1}
\]
二式均由 \(\sum_L G_L(1)\ll1\) 和 \(P_L\ge Y^{-A}\) 得到。

## 1　结论

取 \(r_j=2^{-j}\)，\(j=0,1,\ldots\)，只取 \(r_j\ge C_A H^2/Y\)。则
\[
 \boxed{\qquad\sum_j\frac{Y r_j}{V(r_j)}\ll_A H.\qquad}          \tag{2}
\]
允许将全部 \(r_j\) 同乘一个 \([1/2,1]\) 内的固定因子，仍按改后下端截止。特别对每个固定 \(0<\epsilon<1\)，除去至多 \(\epsilon\) 比例的这些尺度，其余各窗在 \(\delta=r_j^2/H\) 有
\[
      V(r_j)\gg_A \epsilon Y\sqrt{H\delta}.                       \tag{3}
\]
确实总尺度数与 \(H\) 同阶，直接对 (2) 计数即可。对连续窗宽也有
\[
 \int_{4C_A^2H^3/Y^2}^{1/H}
   \frac{Y\sqrt{H\delta}}
   {\#\{k_i:i\in I_L,\ \Delta_i\le\delta\}}
                         \frac{d\delta}{\delta}\ll_A H,             \tag{4}
\]
在 \(r\in[r_j,2r_j]\) 用单调性即可。结论按每一行分别成立，例外尺度可以依赖横行。没有从平均推到任意预先指定的一只窗。

## 2　逐窗按外部根数选择热幂

固定 \(C_A H^2/Y\le r\le1\)，令 \(m=\lfloor\log_2(H/r)\rfloor\)、\(r_i'=2^i r\)，包括 \(r_{-1}'=r/2\)。先取只依赖 \(A\) 的充分大常数 \(B\)。定义
\[
 \begin{split}
 L_i&= B+2i+\log\frac{U(r_{i+1}')}{U(r/2)}
                                     &&(0\le i<m),\\
 L_m&=B+2m+(A+2)H,\qquad
 J=\sum_{i=0}^m 2^{-i}L_i,\qquad s=J/r.                         \tag{5}
 \end{split}
\]
由 (1)，\(1\le J\le C_0 H\) 于晚层成立，可取 \(C_0=4(A+3)\) 先于 \(B\) 固定。下证
\[
                         V(r)\gg_A Yr/J.                         \tag{6}
\]
它还给出单个窗口的判据。例如若对全部 \(0\le i<m\) 有 \(U(2^{i+1}r)\le C2^{b i}U(r/2)\)，其中 \(C,b\) 固定，则 \(J\ll_{A,C,b}1\)，因末项中 \(2^{-m}H\le2r\)，故 (3) 可在这只窗中取常数。

## 3　构造各外层的正多项式

给定 \(0\le\alpha<\beta\le\pi/2\)、\(L\ge1\)，存在次数至多 \(C L/(\beta-\alpha)\) 的实偶三角多项式 \(F\)，在圆上介于零与一，在 \(|\theta|\le\alpha\) 至少 \(1-e^{-L}\)，在 \(\beta\le|\theta|\le\pi\) 至多 \(e^{-L}\)。

为核验，取 \(h=(\beta-\alpha)/2\)，\(d=\lceil8\pi/h\rceil\)，\(l=\lceil C' L\rceil\)，将 \(|D_d|^{2l}\) 除以其归一圆积分，其中 \(D_d(z)=d^{-1}\sum_{a=0}^{d-1}e^{iaz}\)。在 \(|z|\le1/(d\sqrt l)\) 用 \(|D_d|^2\ge1-(dz)^2/2\)，积分下端为 \(c/(d\sqrt l)\)。在 \(|z|>h\) 用 \(|D_d|\le1/8\) 和 \(\int|D_d|^2=1/d\)，故归一尾至多 \(C\sqrt l\,8^{-2l+2}\le e^{-L}\)，先取绝对常数 \(C'\) 足够大。与 \(\mathbf1_{[-(\alpha+\beta)/2,(\alpha+\beta)/2]}\) 卷积即得 \(F\)，次数至多 \(l(d-1)\)。

取足够大的固定 \(C_*\ge4\)，再定
\[
 n=2\lfloor C_*sH/2\rfloor,\qquad
 \theta(v)=\arccos\exp(-s v^2/(nH)),\qquad
 \xi_i=e^{-s\Delta_i}.
\]
在 \(0\le v\le H\) 上，\(\theta'(v)\asymp 1/(\sqrt{C_*}H)\)，常数绝对。确实令 \(b=s/(nH)\)，导数为 \(2bv/\sqrt{e^{2bv^2}-1}\)，零端取右极限，且 \(bH^2\le2/C_*\)。第 \(i\) 个多项式 \(F_i\) 取
\[
 \alpha=\theta(r_{i-1}'),\quad \beta=\theta(r_i'),\quad L=L_i
                                \qquad(0\le i\le m).
\]
因此 \(P(\cos\theta)=\prod_{i=0}^m F_i(\theta)\) 的次数至多
\[
 C\sqrt{C_*}\,(H/r)\sum_{i=0}^m2^{-i}L_i
             =C\sqrt{C_*}\,sH\le n
\]
只须 \(C_*\) 绝对充分大。整个乘积仍在零与一间，对乘积一次使用 Chebyshev 递推有 \(\|P\|_1\ll3^n\)，没有按各因子分别损失首常数。

## 4　正权集中和余类

用 \(w_i=\xi_i P(\xi_i^{1/n})\)，\(T=\sum_{I_L}w_i\)。在 \(\Delta_i\le (r/2)^2/H\) 上，乘积至少 \(1-\sum_j e^{-L_j}\ge1/2\)，而 \(\xi_i\ge e^{-Jr/(4H)}\ge e^{-C_0/4}\)。故 \(T\ge c_0 U(r/2)\)，\(c_0=e^{-C_0/4}/2\)。若 \(r_j'<\sqrt{H\Delta_i}\le r_{j+1}'\)，用 \(F_j\le e^{-L_j}\)。若 \(\sqrt{H\Delta_i}>r_m'\)，用 \(F_m\le e^{-L_m}\) 和 (1) 的第二式。合计
\[
 \sum_{\Delta_i>r^2/H} w_i\le
 U(r/2)\sum_{j<m}e^{-B-2j}+ C e^{-B-2m}Y^{-2}
                                  \le T/8.                      \tag{7}
\]
这里 \(B\) 依 \(c_0\) 固定。估计只在实节点用非负性。

按 Omni §2 取 \(E>2A+C_*\log3+30\)，再定 \(D,R=D!\)，取
\[
 Q=Y/(D^2s)=Yr/(D^2J),\qquad
 \mathcal Q=[Q/2,Q]\cap(1+R\mathbb Z).
\]
增大窗宽下端的 \(C_A\)，使 \(Q\ge C_D H\)，其中 \(C_D\) 可依赖 \(R\) 充分大。对同模任两可用表，由 (7) 号矩式即 Omni (7) 合并系数，\(w_i\) 的表和相差至多 \(O(Y^{-30s})\)。同模求和至多 \(T\)，故每个可用余类的正权至多
\[
                       T/(q-1)+O(Y^{-30s})\le 3T/q.              \tag{8}
\]
若 \(L\ne0\)，固定该模，(7)、(8) 已给 \(V(r)\gg Q\)。

若 \(L=0\)，须另付 \(q\mid k_i\) 的遗漏。按升序对 \(q\in\mathcal Q\) 设
\[
 b_q=\log\frac{\operatorname{lcm}\{u\in\mathcal Q:u\le q\}}
                    {\operatorname{lcm}\{u\in\mathcal Q:u<q\}},
 \qquad B_*=\sum b_q\ge\gamma Q,\quad \gamma=\log(2)/(3R).
\]
空集的最小公倍数取一，末式由 Difference §3。对任意子集 \(S\) 有 \(\sum_{q\in S}b_q\le\log\operatorname{lcm}(S)\)，因为按素数逐个比较最高幂次，删去先前模数只会增加当前增量。由 Full (F1)，窗内每份 \(0<|k_i|\le Y^2\)，故按概率 \(b_q/B_*\) 选择模数时
\[
        \mathbb P(q\mid k_i)\le\log|k_i|/(\gamma Q)
                        \le2H/(\gamma Q)\le1/8
\]
只须 \(C_D\ge16/\gamma\)。按正权求和，有一模在窗内的可用表中保留至少 \(3T/4\)。由 (8) 至少 \(q/4\) 个可用余类各有窗内一份，给不同纵整数。故 (6) 对两种横行均成立。选 \(s\) 所需的 \(U\) 仅来自同一张普通表，也可在各层先对所有允许的 \(s\) 作一致证明。

## 5　尺度求和

记 \(F_h=\log U(2^{-h})\)，允许负整数指标直到 \(2^{-h}\le H\)。在所用区间 \(F_h\) 非增，总变差 \(O_A(H)\)。令 \(J_j,m_j\) 为 (5) 代入 \(r=r_j\) 的值。每个固定 \(i\ge0\)，
\[
 \sum_{j:m_j>i}\big(F_{j-i-1}-F_{j+1}\big)
                  \le(i+2)\operatorname{Var} F\ll_A(i+2)H.
\]
逐个一阶差至多出现 \(i+2\) 次。乘 \(2^{-i}\) 对 \(i\) 求和，即得 (5) 中全部对数比的总费 \(O_A(H)\)。\(B+2i\) 每窗总计有界，末项另付 \((A+2)H\sum_j2^{-m_j}\le 2(A+2)\sum_j r_j=O_A(1)\)。于是 \(\sum_j J_j\ll_A H\)，(6) 给 (2)。整体平移这组二进尺度照样成立。

该证法允许某些窄段根数突增，未排除在这些段的不同整数损失。没有用各余类内每份的动量互异性，也未控制零标记平台的重根分裂或核验 Wilson 物理前件。

## 6　两项补充

**非零横行。** 当 \(L\ne0\)，原证明不需遗漏估计，只要求 \(Q\ge12R\) 即能选取模数。(2)、(6) 可一直用到 \(r\ge C'_A H/Y\)，相当于 \(\delta\ge (C'_A)^2H/Y^2\)。在所有更小的二进尺度，单用 \(V\ge1\) 就给 \(\sum_{r_j<C'_A H/Y} Yr_j/V(r_j)\le 2 C'_A H\)。故 (2) 在非零横行甚至可以对全部 \(j\ge0\) 求和。

**和 [Resid §§3–4](Resid.md) 的分组结论合用。** 在原 (2) 段，令 \(R_j=Yr_j/V(r_j)\)，\(\tau(z)=\log(2+z)/\log\log(e^e+z)\)。合用可得
\[
                        \sum_j R_j\tau(R_j)\ll_A H.               \tag{9}
\]
具体把 (5) 中的 \(J\) 放大成 \(\max(J,\lambda_0)\)，\(\lambda_0\) 为充分大固定数，在 \(D\) 后选择。所有核所用的 \(L_i\) 再各增 \(64J\)，不回代 (5)。次数总成本只多绝对固定倍，预选 \(C_*\) 足够大即可。(7) 右端变为 \(Te^{-64J}/8\)，且 (8) 的表和比较误差可取 \(O(Y^{-(100C_0+100)s})\)，通过预先放大 \(E\)。下端常数使 \(Q/J\ge2R+2\)，因 \(J\le C_0H\)。

由第 4 节的遗漏估计选一参考模 \(q_0\) 的可用表总权至少 \(3T/4\)。同模误差给任一可用参考表 \(T_0\gg T/q_0\)。用 Resid 的 \(J'=\lfloor J\rfloor\)，取 \(d\equiv1\pmod R\) 为不超过 \(Q/J'\) 的最大整数和 \(p\in(J'/16,J']\) 各素数，\(q=dp\)。虽 \(q\) 不必在原数列中，各非零频率约分分母均大于 \(D\)，Omni (7) 仍可用，\(q_0/q\le32\)。每个可用余类总权为 \(B_0/p+O(Y^{-(100C_0+100)s})\)，其中 \(B_0=q_0 T_0/d\gg T/d\)。把有损阈值改成 \((T/q)e^{-16J}\)，则每模有损组数至多 \(q e^{-48J}/8\)。删窗后除以 \(B_0\)，误差不超过 \(e^{-15J}\)，因 \(T\ge c_0\)、\(d\le Y\)、\(J\le C_0 H\)。这样同一整数的权保持不变，满足 Resid (R2) 的分组前件。由其 §§3–4 得 \(V(r)\gg_A Q\tau(J)\)。所以 \(R_j\ll_A J_j/\tau(J_j)\)，且 \(\tau(R_j)\ll_A\tau(J_j)\)，对 \(J_j\) 求和即给 (9)。这项合并只覆盖原 (2) 段。

## 7　横标为零时也可对全部尺度求和

本节用 [Visible (V1)](Visible.md) 和 [Transfer (T2)](Transfer.md) 的第二行，将 (2) 推至
\[
 \boxed{\qquad\sum_{j\ge0}\frac{Y2^{-j}}{V(2^{-j})}\ll_A H
                     \qquad\text{对全部横行}.\qquad}             \tag{10}
\]
其中 \(L\ne0\) 已由第 6 节给出。现在固定 \(L=0\)，仍只在 \(I_0\) 上数 \(U,V\)，故不包括 \(k_i=0\)。下面把 (6) 推至 \(C'_A H/Y\le r\le1\)。在更小的二进尺度直接以 \(V\ge1\) 合计，费用小于 \(2C'_A H\)。本节不必调用 (9)。

**一只固定模给出任意固定数目的根。** 给定任意固定 \(M\)，只须放大 \(C'_A\)，就有 \(U(r/2)\ge M\)。为证此点，先固定 [Edge §§2–3](../physical-omni328/Edge.md) 的热矩常数和对应整数 \(D_0\)。取固定 \(q_0\equiv1\pmod{D_0!}\)，大于 (V1) 的分母下端且 \(q_0-1\ge M\)。取 \(\delta_0=r^2/(4H)\)，\(s_0=\sqrt{H/\delta_0}=2H/r\)。由 \(r\ge C'_A H/Y\)，可同时使
\[
         q_0\le Y/(D_0^2s_0),\qquad
         C_{\rm V1}H q_0^2/Y^2\le\delta_0/8 .
\]
于是 (V1) 给某个非零余类在 \(\delta_0/8\) 内有一份。(E13)、(E14) 在该单模的所有非零余类间成立，因为全部非零频率约分分母在 \((D_0,Y/(D_0^2s_0)]\)，且 \(\sqrt{n s_0\delta_0}\asymp H\)。这里不做模数平均，故无须模数下端随 \(H\) 增长。该份给 \(T_{\mathcal E}(3/4)\ge1/(2e)\)，故每个非零余类在 \(\delta_0\) 内至少一份。这就给 \(U(r/2)\ge q_0-1\)。

**使截断多项式在比较表上有界。** 回到 (5) 的 \(s=J/r\) 及第 3 节，先取 \(C_0=4(A+3)\)、Twist 的固定 \(K\ge1\)、\(B\ge2\) 充分大，再将 \(C_*\) 放大，使 \(P\) 的次数至多 \(n/8\)。取 \(E>2A+C_*\log9+100\)，再选对应的 \(D,R=D!\)。令
\[
 Q=Y/(D^2s),\quad q\in[Q/2,Q]\cap(1+R\mathbb Z).
\]
因 \(J\le C_0H\)，放大 \(C'_A\) 使 \(Q\ge12R\) 即有此模。这里允许 \(Q\) 有界。

将 (T2) 第二行的基点取成 \(d_0=d_L\)，次数改用本页的 \(n=2\lfloor C_*sH/2\rfloor\)。记
\[
 x_i=e^{(s/n)(d_L-d_i)},\qquad b_a=e^{(s/n)(d_L-Dd_a^0(Y/D))}
                  \quad(1\le a\le K)
\]
缺位 \(b_a=0\)。第二行在 \(s\ge2\) 仍成立，因仅取普通表的横零 Fourier 系数，不用斜空间去缝的 \(e^{-cY\log t}\)。Twist (8) 在 \(t\ge s\ge2\) 选固定 \(v<3/2\)，有 \(t-v\gg t\)。其余换基和指数截断只要求 \(s\le t\le2s\)，由 (T2) 的证明即得。故对 \(0\le j\le n\)，
\[
 \sum_{i\in J^0,\ \ell_i=0} x_i^{n+j} =
 \sum_{a\le K}b_a^{n+j}
    +\sum_{i\in I_0}(1-\cos(2\pi k_i/q)) x_i^{n+j}
    +O(Y^{-(E-2A)s}).                                            \tag{11}
\]
其中 \(J^0\) 是 \(\mu_i\ge aY/2\) 的高谱集合，\(a\) 在这一不等式中为原压强斜率。

取 \(m_0=\lfloor n/(8K)\rfloor\ge n/(16K)\)，置
\[
 R_0(x)=T_{m_0}(2x-1),\qquad
 Z(x)=\prod_{b:\ b>1,\ R_0(b)>2}
                 (1-R_0(x)/R_0(b))^2,\qquad W(x)=P(x)^2Z(x).
\]
乘积遍历比较表的相应节点，重合照数。对 \(0\le x\le1\)，\(4^{-K}\le Z(x)\le(9/4)^K\)。全部实点有 \(W\ge0\)，次数至多 \(n/2\)，幂基范数 \(\|W\|_1\le C_K9^n\) 来自 \(\|P\|_1\ll3^{n/8}\) 及 \(\|R_0\|_1\le9^{m_0}\)。有统一的固定上端
\[
                 \sum_{a\le K} b_a^n W(b_a)\le C_K'
              :=2K\,4^K T_{2K}(2)^2 .                           \tag{12}
\]
确实乘积中已取作因子的点贡献零。其余 \(b>1\) 有
\(\operatorname{arcosh}(2b-1)\le\operatorname{arcosh}(2)/m_0\)，故 \(b-1=O_K(n^{-2})\)，晚层 \(b^n\le2\)，并有 \(Z(b)\le4^K\)。因 \(|P|\le1\) 于 \([-1,1]\)，有
\[
 |P(b)|\le T_{\deg P}(b)\le
 \cosh\!\left(\frac{n}{8m_0}\operatorname{arcosh}(2)\right)
                           \le T_{2K}(2).
\]
第一步对非常数多项式可由交错点证明。若在 \(b>1\) 超界，先缩放 \(P\) 使之在 \(b\) 等于对应的 Chebyshev 值，差多项式在每对相邻交错点间各有一根，另有外点根，矛盾。\(b\le1\) 的比较点直接用单位区间界即可。

**正权留在非零余类。** 写 \(w_i=x_i^n W(x_i)\)，\(T=\sum_{I_0}w_i\)。第 4 节给
\[
 T\ge c_1 U(r/2),\qquad
 \sum_{i\in I_0:\ \Delta_i>r^2/H}w_i\le T/16,
                  \qquad c_1=4^{-K-1}e^{-C_0/4}.
\]
第一式用内窗 \(P\ge1/2\)，第二式用 \(W\le(9/4)^K P\) 于 \([0,1]\) 和 (7) 的尾部证明，在一开始把 \(B\) 依 \(A,K\) 取充分大即可。取第一段的 \(M\ge8(C'_K+1)/c_1\)，最后放大 \(C'_A\) 使 \(U(r/2)\ge M\)。

将 (11) 按 \(W\) 的系数合并，误差 \(O(Y^{-30s})\)。左侧包含 \(k_i=0\) 的非负贡献，\(I_0\) 在 \(J^0\) 外的遗漏至多 \(C_K Y^{As}e^{-(s-1)aY/2}\sum_{I_0}p_i=O(e^{-csY})\)。由 (12) 得
\[
             T\le C_K'+2\sum_{i\in I_0:\ q\nmid k_i} w_i +o(1).
\]
故窗内非零余类至少保留 \(T/4\)。由 Omni (7) 在同一模的非零余类上合并 \(W\)，各表上端仍为 (8) 的 \(3T/q\)。于是至少 \(q/12\) 个不同余类有窗内根，得 (6)。照第 5 节求和即得 (10)。用于取得任意固定 \(M\) 份的 \(q_0\) 与最终给出 \(q/12\) 个不同余类的 \(q\) 可以不同。

**有限复算。** 在本目录运行 `python3 -IB scalecheck.py`。共 4,788 项整数和有理数检查，其中合并次数与系数 36 项，单位区间乘积 1,188 项，含重比较点 108 项，余弦亏量矩 3,324 项，保留权和逐类上端 108 项，二进尾 24 项。取三、四、六阶循环群是为了使余弦亏量可用分数精确表示。这些小群只核验 (11) 以后的有限代数，不承担 \(q>D\) 的几何前件。样例包括低于一且纵整数为 \(2q\) 的漏计比较点、纵整数零的外点、重合外点和靠近一而未消去的外点。有限复算不验证同史输入或极限估计。
