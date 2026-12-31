# 按不同步计费的双路时钟

## SP1　删去总长上限

沿 [Sequence](Sequence.md) 的同一原 Wilson 圆、相同 \(N,N_*,h,h'\)、预定号序和每步真实三路。两张表总长只要求 \(k\le N\)，不限制 \(k\) 的增长率。令
\[
 s_a=(\sigma_a-\tau_a)/2,\quad d=\sum s_a^2,\qquad
 E=\mathcal D_k(s)=\sum_{a,b<k} s_as_b\delta_{|a-b|}.
\]
假设 \(N_*/\beta^{1/10}\to\infty\)。对任意固定非平凡最高权 \(i\)，有
\[
 \boxed{ \quad
 q_i=\exp(-4c_i E/\beta^2)+o(1).\quad}                             \tag{SP1}
\]
只要 \(\liminf d/\beta^2>0\)，相对与联合 Haar 密度分别与 \(k_{4E/\beta^2}(x)\) 及 \(k_{4E/\beta^2}(xy^{-1})\) 一致相差 \(o(1)\)，包括一整周。若 \(d/\beta^2\to0\) 则相对元依概率趋一。对任意 \(d\)，相对律趋 Haar 等价于 \(d/\beta^2\to\infty\)，也等价于联合律趋积 Haar。Haar 收敛时都可用一致密度。全部 \(o(1)\) 按上述量词作序列理解。

未加横周期条件时，仍保留 SP1 的绝对值上端。下端及两种密度结论另有三个替代条件，见 SP6。任意号序另有 SP7 的必要速率。

先设 \(N/\beta\to\infty,\ d\le C_0\beta^2\)。其余情形随后处理。不管 \(k\) 多大，所有高阶矩只作用于 \(O(\beta)\) 长度的段，并且每一个没有不同步的段在两槽上逐场同步。这一点要同时用于条件积分和切口误差。

## SP2　短段的支撑大小

取固定 \(A_0>0\)，任意长 \(m\le A_0\beta\) 的子段 \(J\)。设 \(t=t_J=\sum_{a\in J}s_a^2\)，\(E_J\) 为限制在该段的二次型。没有不同步时取误差为零。其余情形，在 [Sequence (6)–(9)](Sequence.md) 的写法下
\[
 E_\rho\left|\sum_{a\in J}s_a f_a\right|^2=6 E_J+o_{A_0}(t),
 \qquad
 \left\|\sum_{a\in J}s_a f_a\right\|_p\le C_{A_0,p}\sqrt t.        \tag{SP2}
\]
确实按每个滞后数有序对时每个方向至多 \(t\) 对。只用 \(t\) 项的确定支撑，作 \(l\) 列鞅差的分列损失至多 \(C_p\sqrt{lt}\)，对每列的实际项数开根后 Cauchy。平滑项及条件偏差用
\(t(R^{-5}+o(\beta^{-1/2}))=o_{A_0}(\sqrt t)\)。其余 \(O(tR)\) 个近距替换项每对损失 \(O(R^{-5}+\varepsilon)\)，为 \(o(t)\)。这也给出所有前缀对应的界。

在主稿 (10) 作同一 \(b\) 步分段。去掉段内两侧酉因子，误差 \(O_p(tb/\beta^2)\)。分段后对 \(s_a f_a\) 的前缀求和分部，小段内任一单表（允许两表共同偏置）相对一的变化按 \(C_p\sqrt b/\beta\) 付，固定 \(b\) 后过 \(\beta\) 极限。于是剩余成本除以 \(\sqrt t/\beta\) 的上极限至多 \(C_p A_0/\sqrt b\)。再放开 \(b\) 即得
\[
 \begin{split}
 \|\ell_J\|_p&\le C_{A_0,p}\sqrt t/\beta,\\
 E_\rho(1-r_J)&=4c_i E_J/\beta^2+o_{A_0}(t/\beta^2),\\
 E_\rho(1-r_J)^2&\le C_{A_0,i}\,t^2/\beta^4 .                    \tag{SP3}
 \end{split}
\]
\(\ell_J\) 与 \(r_J\) 分别为两条路的弦距与归一角色。所有 \(o_{A_0}\) 对支撑相对段的密度无要求。

## SP3　共同段不占预算

令 \(b=\lfloor\beta\rfloor\)。在主稿 (13)–(15) 的细条件下，取任何完整 \(b\) 步段 \(I\)，定义
\[
 x(I)=\max(\|QK_I P\|_{L^2},\|PK_I Q\|_{L^2}).
\]
式 (SP3) 给 \(x(I)\le C\sqrt{t_I}/\beta\)，对不足 \(b\) 的尾段也成立。
对某个与 \(A_0\) 无关的固定 \(\rho_0<1\)，完整 \(b\) 步段还满足
\[
       \|(\|QK_IQ\|-\rho_0)_+\|_2\le C\sqrt{t_I}/\beta.            \tag{SP4}
\]
沿 (14) 只在本段做例外并界；共同步在补空间的确定上端是 \(r_2(6\beta)\)。若 \(t_I=0\) 根本没有例外。首次插 \(P\) 的和项用 (SP3) 的四范和单步四范，至多
\(C t_I\sqrt{t_I}/\beta^2\)，因 \(t_I\le b\) 足够。固定 \(\rho_0\) 取在纯补空间的整段上端与一之间即可。

在任意切口 \(c\) 把左右两侧各从近到远按 \(b\) 分段，末段截断。两侧的 \(t\) 记为 \(t_j^\pm,\ j\ge0\)，空处记零。对左端用 \(\|PK_{<c}Q\|_{L^2}\)，对右端用 \(\|QK_{\ge c}P\|_{L^2}\)，可任意缩短两边，远离切口的端点可以是预置的其它切口。按最近段先插 \(P+Q\)，每侧有递推 \(x_{\rm all}\le C\sqrt{t_0}/\beta+\rho_0 x_{\rm far}\)。这里左、右分别用对应的方向，(SP4) 的余项只乘收缩。两界相乘用 Cauchy，在原平均中把该切口换成 \(P\) 的代价至多
\[
       C\beta^{-2}\sum_{j\ge0}\rho_0^j(t_j^-+t_j^+).              \tag{SP5}
\]

## SP4　切口均移

令 \(A\ge1\) 为固定整数，在全整数线上每隔 \(A b\) 放一个切口，均匀取相位，仅保留路段内部的切口。对每个不同步及每个 \(j\)，它在左右第 \(j\) 档的切口数期望各至多 \(1/A\)。故沿每个切口投影的期望总代价至多
\[
                   C\,d/(A\beta^2).
\]
这里的期望是对确定的切口平移求平均，未按原场改选。段内展开用 (SP3)，每步只属一段，\(\sum_J t_J=d,\ \sum_J t_J^2\le Ab d\)，所以
\[
 q_i\ge E_{\rm shift}\exp[-4c_i\sum_J E_J/\beta^2]
               -C d/(A\beta^2)-o_A(1).
\]
这是在切口插单态后，在原场对指数用 Jensen。离距 \(r\) 的一对被切断的概率至多 \(\min(1,r/(Ab))\)，故
\(E_{\rm shift}|\sum E_J-E|\le (2d/(Ab))\sum r\delta_r\)。先令 \(\beta\to\infty\)，后 \(A\to\infty\)，即得下端。

## SP5　小盒上端与闭合

取固定整数 \(l>2(h+h'+2)\)。用周期 \(l+2\) 的均移小盒和两个留白步，只纳入路段内完整盒，另在两物理端各留至少两步。若 \(k\) 短至容不下，全部留白。只对含不同步的盒用 [Alternating (E)](../physical-alternating304/Alternating.md)，至多 \(d\) 次，故总正部截断误差为 \(o_l(d/\beta^2)\)。
每盒内的能量损失常数改用
\[
       C_i\sum_{a\in J} s_a^2(1+\operatorname{dist}(a,\partial J))^{-2}.
\]
这是 [Alternating (G)](../physical-alternating304/Alternating.md) 的同一预测界。按 \(a\) 保留 \(|s_a|\)，二范和至多 \(C\sum_a |s_a|(1+\operatorname{dist})^{-2}\)，再平方用总和有界及 \(|s_a|=s_a^2\)。均移后的总费用为 \(O_i(d/l)\)。端部删项影响 \(O(l+1)\)，中间每个不同步成为留白的概率 \(2/(l+2)\)，距离 \(r\) 的一对在中间落到不同盒的概率至多 \((r+4)/(l+2)\)。所以 (A) 的指数损失平均至多 \(C_i(d/l+l)/\beta^2\)。可用指数在负半轴的 Lipschitz 界，或直接选使总损失最小的确定相位。先过原极限再放开 \(l\) 得 SP1 绝对值上端，未用额外周期条件。

若 \(N/\beta\) 有界，固定短段再用主稿第 5 节的三角估计。若 \(d/\beta^2\to\infty\)，[TW1、TW9](../physical-order293/TwoWords.md) 直接给两种密度趋一，且 \(E\ge dD_{\rm alt}\)。其余按子列原理处理。\(d/\beta^2\) 有正下端时，(SP5) 和两端递推给每侧非对角 \(O(\beta^{-1/2})\)，因为 \(t_j\le b\)。补空间到补空间只展开首 \(A b\) 步，后段用收缩，按主稿第 5 节消失。所有异阶消失和联合截尾仍按不同步数，故适用于满周。反向若相对律趋 Haar 但 \(d/\beta^2\) 有有界子列，在这条子列 \(E\le dD_{\rm const}\)，第一个非平凡角色由 SP1 有正下端，矛盾。

## SP6　短横周期上的替代输入

原 \(N_*\) 条件下，以下各项独立即足够，若 \(N/\beta\) 有界无需这些条件。

* [Spectral (30)](Spectral.md) 成立并有该节所用的 \(N\ge c_0\beta^2\)。
* 对所有子段 \(I\) 有 \(|\sum_I s_a|\le C\)。不要求最大空档受控。
* 更一般地，令 \(t_I=\sum_I s_a^2\)，假设
\[
       \left|\sum_I s_a\right|\le C(t_I)t_I^{11/12}\quad(t_I>0),
       \qquad C(n)\to0 .                                         \tag{SP6}
\]
例如可对删去零位后的序列检验，只需检查不超过 \(A\beta\) 的原子段，对每个固定 \(A\) 作此假设。
 
证明第一项用其绝对滞后和，在每个滞后保留 \(t\) 对。对第三项，按 [Spectral (27)](Spectral.md)，对补零子段的滑动和有
\[
 V_l\le C_\epsilon l t+\epsilon l^{11/6}t\quad(1\le l\le m).
\]
因每个窗口的平方不超过 \(C_\epsilon t_I+\epsilon t_I l^{5/6}\)，而 \(\sum_I t_I=lt\)。总段平方同理为至多 \(C_\epsilon t+\epsilon t m^{5/6}\)。于是 (27) 中分母 \(m\) 换成 \(t\) 后，正端仍用原估计。负轴按每滞后 \(t\) 对估计，二阶 (SP2) 不变。第二项在第三项内。

对所有这些替代输入，任意有限 \(p\) 有
\[
 \left\|\sum_{a\in J}s_a f_a\right\|_p
   \le C_{p,A_0}(\sqrt t+t R^{-5})
   \le C'_{p,A_0}\sqrt t\,\beta^{1/12}.
\]
独立于平衡，用 (6) 的分列和均值部分直接估计。在 (10)–(11) 依 [Spectral 第 3 节](Spectral.md) 用小段 \(b'=\lfloor\beta^{1/4}\rfloor\)，任一单表仍以 \(C_p\sqrt{b'}/\beta\) 控制小段酉偏差。段内误差除以 \(\sqrt t/\beta\) 至多 \(C\sqrt t b'/\beta=o(1)\)。分部累积误差同样相除后为 \(O_{A_0}(\beta^{1/12}/\sqrt{b'})=o(1)\)。所以弦距二范仍为 \(O(\sqrt t/\beta)\)，高阶范数至多 \(C_p\sqrt t\,\beta^{1/12}/\beta\)，(SP3) 中平方余项改为至多 \(C t^2\beta^{1/3}/\beta^4\)，合计仍趋零。

对 (SP4)，中途插 \(P\) 的和的四范至多 \(C\sqrt{t_I}\,\beta^{1/12}/\beta\)，用有不同步的单边四至八阶原矩及 \(t_I\le b\)。超过固定余量后的正部二范至多 \(Ct_I\beta^{1/6}/\beta^2\)，被 (SP4) 右端吸收。(SP5) 只用短段二范和 (SP4)，因此不变。

## SP7　无附加条件的短周期必要速率

设 \(R,\eta,L_\beta\) 如 [ShortPeriod](ShortPeriod.md)。全体预定表在 \(d\le C_0 L_\beta\) 时一致满足
\[
        q_i\ge e^{-C_i d/L_\beta}-o(1).                           \tag{SP7}
\]
事实上，(19) 的配对绝对和只按有不同步的 \(a\) 计行，得 \(Ct\beta R^{-10}\)。对每个固定 \(A\) 和 \(m\le A\beta\)，弦距平方的均值上端为 \(C t(1+\beta R^{-10})/\beta^2+o_A(t/\beta^2)\)。这里首项常数与 \(A\) 无关，因为 (19) 按完整指数尾，正交差按绝对滞后和；有序积的余项按 SP6 已为 \(o_A(\sqrt t/\beta)\)。平方余项仍按 SP6，图中 \(P,Q\) 的切口递推改为
\[
     \frac{C(1+\beta R^{-10})}{\beta^2}
            \sum_{j\ge0}\rho_0^j(t_j^-+t_j^+).
\]
故对照 SP4，切口误差 \(O_i(d/(A L_\beta))\)，先取原极限再 \(A\to\infty\) 得式。\(1+\beta R^{-10}\asymp\beta\eta^2\) 保持同一序列上常数。

从而若相对律弱趋 Haar，必有 \(d/L_\beta\to\infty\)，在最窄横周期这要求 \(d/\beta^{11/6}\to\infty\)。这里没有把 \(11/6\) 宣称为最优。