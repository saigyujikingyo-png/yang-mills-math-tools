# MC · 真 Wilson 的累计重数、有限能窗与加倍正变差

**PROVED-DRAFT / CONDITIONAL。** 本页把两项任务接起来。MC1–2 在 [SH](SHIFT.md) 的窗口内给出**含重数**的计数渐近。MC3–5 不用高斯近似，在余下各档给出与目标等价的有限能窗检验。没有证明红外各档通过检验。

对固定空间格与裸参数，$F(s)=\log\sum_i e^{-s E_i}$，$E_i=-\log(\lambda_i/\lambda_0)$，零根略去。$N(E)=\#\{i:E_i\le E\}$ 包含真空、所有动量、中心扇区和重数。令 $w_s=V/s^3$，$q(s)=F(s)/w_s$，$A(s)=\mathcal D(s)/w_s=2q(s)-q(2s)/8$。记 $c_*=\pi^2/15$。

## MC1 · 从交换费恢复除首根的热迹

采用 SH 的 $\ell,R,H_+$ 及空间大小条件。对整数 $4\le s\le 2H_+$，
$$
 q(s)=c_*+O\left(s^{-2}+s/R+(s/H_+)^4\right).\tag{MC1}
$$
先不需要首根的数值。取偶数 $m=2\lfloor R/4\rfloor$。[SH1](SHIFT.md) 的各块高斯对数由 [CH5](../etd51-cycle-distinguishability-20270101/CHANNEL.md) 分解为
$$
 \sum_\Lambda \log G_\Lambda(s)=s B+
 3\sum_{\Lambda,k:\,d(k)\ge2}(d(k)-1)[-\log(1-e^{-s\omega_k})]
 =s B+P(s).
$$
纵向及归一化项并入与 s 无关的 B。由分壳 $P(m)=O(V/m^3)$，而 $F(m)\le\mathcal D(m)=O(V/H_+^3)$，这里用 F 非增和 [DY4](DYAD.md) 的长圆上界。由 $\log\mathcal Z_m=m\log\lambda_0+F(m)$ 得
$$
 |\log\lambda_0-B|\le C V/H_+^4+[P(m)+F(m)]/m=O(V/H_+^4).
$$
这一步避免逐档机械累加同一真空误差。

于是 $F(s)=P(s)+O(sV/H_+^4)$。同 [DY1–3](DYAD.md) 的网格夹逼和近原点展开，改用 $f(r)=-\log(1-e^{-r})$，归一后边界项为 $O(s/R)$，色散修正为 $O(s^{-2})$。具体地 $s\omega(x/s)\ge c|x|$，$|s\omega(x/s)-|x||\le C|x|^3/s^2$，而 $|f'(r)|=1/(e^r-1)$，故径向误差积分有限。连续首项为 $3\pi^{-2}\int_0^\infty r^2 f(r)\,dr=6\zeta(4)/\pi^2=c_*$。检验 $(2-1/8)c_*=\pi^2/8$。

## MC2 · 移动能量阈值的双向计数

令 $E_s=3c_*V/s^4$。在 $4\le s\le H_+$ 的整数上，
$$
 \boxed{\left|\frac{\log N(E_s)}{w_s}-4c_*\right|
 \le C\left[s^{-1}+\sqrt{s/R}+(s/H_+)^2+w_s^{-1/2}\right].}\tag{MC2}
$$
故沿 $s\to\infty,\ s=o(H_+)$，
$\log N(E_s)\sim 4(c_*/27)^{1/4}V^{1/4}E_s^{3/4}$。
该区间的能量**密度**趋零，$E_s$ 本身仍可很大。对任意加倍子列，右端四项各为几何级数，因而归一计数的总变差截至 $H_+$ 一致有界。

上端由 $N(E_s)\le e^{sE_s+F(s)}$。下端给出细节以说明可在变格家族中使用。置 $a=s^{-2}+s/R+(s/H_+)^4$，$h=\lceil K s\sqrt{a+1/w_s}\rceil$，K 为充分大的固定常数。若 $h/s>1/10$，由 $h/s\le(K+1)\sqrt{a+1/w_s}$，放大 MC2 常数后 $N\ge1$ 已足够。否则令 $t=s+2h$，在正权 $e^{-t E_i-F(t)}$ 下，阈值 $E_s$ 以上的概率至多
$$
 \exp[F(t-h)-F(t)-h E_s]\le
 \exp[-c w_s(h/s)^2+C w_s a].
$$
因为对主项 $c_*V/t^3$，相邻差为 $3c_*V\int_{t-h}^t u^{-4}du$，比 $hE_s$ 少至少 $c w_s(h/s)^2$。同样 $E_{s+4h}$ 以下的概率至多 $\exp[F(t+h)-F(t)+h E_{s+4h}]$，有同一上界。各次调用 MC1 所用格数均在 $[s,1.3s]$ 内。由 $w_s(h/s)^2\ge K^2(w_s a+1)$，两个尾和不超过 $1/2$，所以
$$
 \log N(E_s)\ge F(t)+tE_{s+4h}-\log 2
 \ge 4 c_* w_s-Cw_s(h/s+a)-\log 2 .
$$
结论不要求能级连续或微正则密度存在。


## MC3 · 在整条加倍链上可逆的变换

固定一族格子，取偶数 $s_0\ge4$，$s_i=2^i s_0$ 到 $s_M\asymp n$，$V\asymp n^3$。以下常数不依赖档数。记 $P(x)=\sum_{i<M}(x_{i+1}-x_i)_+$。假设 $q_0$ 一致有界，本轮可以取 $s_0\asymp H_+$，也可从更短的锚点起。记 $w_i=V/s_i^3$，$q_i=q(s_i)$，$A_i=A(s_i)$，$w_i\ge w_{\min}>0$。有
$$
 P(A)=O(1)\quad\Longleftrightarrow\quad P(q)=O(1).
$$
事实上 $q_i\le A_i\le2q_i$，$P$ 有界加首项有界即给出非负列的上界和总变差界。$q_{M+1}\le8q_M$。由 $A_i=2q_i-q_{i+1}/8$，一向直接成立。另一向对差分用 $|\Delta q_i|\le|\Delta A_i|/2+|\Delta q_{i+1}|/16$，求和移项即可。此处不能把 $A$ 与 q 的逐点倍数比较当成总变差的证明。

## MC4 · 每档只读有限个累计态数

设 K 为固定常数，$K\ge 2\sup q_0+4$，并选得足够大使
$$
 1+[1+\log(16 K u+3)]/u\le K/2\qquad (u\ge w_{\min}).
$$
对 $1\le i\le M$ 置
$$
 d_i=M-i,\qquad h_i=\max\{1,w_i/(1+d_i)^2\},\qquad
 m_i=\lceil16K w_i/h_i\rceil,
$$
$$
 G_i=\frac1{w_i}\max_{0\le k\le m_i,\ k\in\mathbb Z}
 \left[\log N(kh_i/s_i)-kh_i\right],\qquad G_0=0 .
$$
**有限能窗判据**为
$$
 \boxed{P(A)=O(1)\quad\Longleftrightarrow\quad
 \text{存在上述固定 K，使所有 }G_i\le K/2,\quad P(G)=O(1).}\tag{MC4}
$$
等价号两边均指同一加细族的一致界。以 0 代替锚点的 $G_0$ 只付一个有界差。每档最多 $2+16K(1+d_i)^2$ 个读数。全链只需 $O_K((1+M)^3)$ 个阈值。在最后固定档数内，$s_i\asymp n$，$w_i=O(1)$，**连最大的格能量阈值也是 $O_K(1/n)$**。若只关心所有档 q 有界，去掉两边的正变差要求，保留左边 $\sup q_i<\infty$ 和右边的上限检验，同样等价。

证明先假设上一档 $q_{i-1}\le K$。能量变量写成 $x=s_i E$。因 $w_{i-1}=8w_i$，高于 $m_i h_i$ 的全部态（按重数）满足
$$
 \sum_{x>m_i h_i} e^{-x}\le
 \exp[F(s_i/2)-m_i h_i/2]\le1 . \tag{MC5}
$$
下方分成 $x=0$ 和半开区间 $((k-1)h_i,kh_i]$。每份至多 $e^{w_iG_i+h_i}$，直接给出
$$
 0\le q_i-G_i\le
 \frac{h_i+\log(m_i+2)}{w_i}=:\eta_i .\tag{MC6}
$$
左边用每个阈值的单独下界。由 K 的选取得 $\eta_i\le K/2$。由 $w_i=8^{d_i}w_M$，
$$
 \sum_{i\ge1}\eta_i\le\sum_{d\ge0}\left[
 (1+d)^{-2}+\frac{1+\log(16K(1+d)^2+3)}{8^d w_{\min}}\right]<\infty .
$$
若通过上限检验，递推得 $q_i\le K$，随后 $|P(q)-P(G)|\le q_0+2\sum\eta_i$。反过来若 $P(A)$ 有界，MC3 给 $\sup q_i<\infty$，一次选 K 足够大，所有 (MC5) 成立且 $G_i\le q_i\le K/2$。从而双向成立。对更保守的首档检验可直接给定 $q_0$ 的上端，不能由有限样本猜出适用于整个加细族的 K。

这比用同一个短圆上端一次剪去所有长圆高能尾更节省。后者在物理末档仍支付 $O(V/H_+^3)$ 的无量纲截止。本式的常数截止**依赖前面诸档通过**。若某档失败，必须回到该档或提高 K 重查，不能继续假定 (MC5)。

## MC5 · 同一个有限 Wilson 算子即可检验

用 [FT](FINITE.md) 的 d 次核，$\epsilon=n^{-4-p},p>0$ 固定，$\beta\asymp\log n$。取 $d=O(\log n)$ 满足 FT1。由 FT2–3，有限 q 的锚点与真值差为 $O(n^{-p})$ 或更小，且全链 $|P(A)-P(A_d)|=O(n^{-p})$。所以 (MC4) 右边可**整体**改成对这个矩阵的全部能级计数，K 允许重新选取。无需声称每个阈值上两个不连续的计数相等，尤其无需假定阈值正好避开大量重根。对固定末档亦可用 FT2 的双向稍扩窗计数。

有理实现可把 d 次传递的谱比较改为 [FT3](FINITE.md) 的惯性计数。对非代数阈值需给误差，不能无凭证四舍五入。一个简便替代为每个 $x=kh_i$ 用 $x'\in[x,x+1]$，使归一根阈值 $e^{-x'/s_i}$ 为有理数，$x=0$ 保持精确，评分用原 x。这时每项评分不超过 $w_i q_i+1$，向上的估计仍可用原网格的覆盖，故 MC6 左端放宽为 $-1/w_i$，全链仍可求和。必要时给 K 留出 $2/w_{\min}$ 余量。阈值个数随档数为多项式，**矩阵维数对空间体积仍为指数级**。

**给现场的检查顺序。** 先固定裸耦合与空间盒，按同一传递取加倍列。可用 [DY](DYAD.md) 短段和锚点。后面按 MC4 先验上限，再查评分正变差。只关心最终一个热迹有界时，全程正变差是更强的充分条件。若保留 [ST](SECTOR.md) 的零动量中心偶部分，必须另付 ST3 的扇区余量。不能把此检验当作已经通过的红外计数定理。
