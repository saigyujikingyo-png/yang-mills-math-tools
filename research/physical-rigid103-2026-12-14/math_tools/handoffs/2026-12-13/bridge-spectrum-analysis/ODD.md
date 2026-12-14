# 第 89 轮低温谱复核与奇次体积项的限制

输入取[固定 b28a1ef9](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/b28a1ef956a6e784145f0cd4689b4fbb8700b548/research/physical-elimination89-2026-12-13/math_tools/handoffs/2026-12-13/physical-elimination89)。本页只在**普通实形状表**上讨论低温谱。采用第 88 轮平台假设、固定紧长宽比上的换轴谱展开和原场传递前提。以下复核没有单独建立十月轨道或低温平台，结论不能用来反证自身前提。

## 1. 原证明中容易改变结果的三步

在 [SMOOTH (39)–(40)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b28a1ef956a6e784145f0cd4689b4fbb8700b548/research/physical-elimination89-2026-12-13/math_tools/handoffs/2026-12-13/physical-elimination89/SMOOTH.md) 中，长时矩在 \(j\in[\theta R,R]\) 的误差必须有某个**不随 \(\theta\) 消失**的指数。先用交换后时长至少 \(R\) 的统一尾隙去掉高根，随后低根的展开次数可依赖 \(\theta\)。对 \(x=e^{-E}\) 先乘二项分布的上尾多项式，既让最低幂不低于 \(\lceil\theta R\rceil\)，又以 \(x^{\lceil A_0\log R\rceil}\) 支付有号总变差。再对任意固定光滑测试用余弦截断才得到分布误差。若将 \(\theta\) 与低根截断次数一同送极限，此处没有相同的常数。

在 [VOLUME (41)–(43)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b28a1ef956a6e784145f0cd4689b4fbb8700b548/research/physical-elimination89-2026-12-13/math_tools/handoffs/2026-12-13/physical-elimination89/VOLUME.md) 中，沿任一轴的 Newton 递推按该轴次数加权齐次。设平台重数至多 \(k\)，则非零项 \(X^aY^bZ^c\) 有 \(a\le k\min(b,c)\) 及轮换式，故极端斜率可在有限下标内取到。取斜率 \(p/q>1\) 的极端射线，所有乘积仍在该面。把非零分布的幂局部化再取域商，需先排除非零幂零元。截断到 \(E<T\) 的分布若 \(n\) 次卷积在此段为零，其 Laplace 整矩的 \(n\) 次方为 \(O_\epsilon(j^C e^{-(T-\epsilon)j})\)。矩生成的 Cauchy 变换解析越过 \(e^{-T/n}<x\le1\)，边值差给原分布在 \(E<T/n\) 为零。这里是紧支分布作用于 Poisson 逼近的极限，不假定正测度。由此存在保住这一坐标的特征零域。若 \((pj)!c_j,(qj)!c_j\) 都是有限指数和，第一组的首一平移递推阶数 \(d\) 放入第二组，乘清分母后各项次数 \(qd+(p-q)i\) 互异，最高项不消。不同非零底数的指数多项式独立，得矛盾。故只留体积幂。含通量时要在每个轴取完整可逆变换后的幂和，不能给单个有符号分量直接赋予普通重数。

在 [RATES (45)–(47)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b28a1ef956a6e784145f0cd4689b4fbb8700b548/research/physical-elimination89-2026-12-13/math_tools/handoffs/2026-12-13/physical-elimination89/RATES.md) 中，固定 \(t\) 后的长边误差来自 FROZEN (B4)，为 \(O(e^{-cR})\)，且 \(R\ge t\)。各换轴表在 \((t,R,R)\) 也需 WIDE (T139) 对窄盒的尾估计。固定宽高比的结果不能在这里直接代用。取 \(R=e^{\lambda t}\) 后，原空间体积 \(V=R^3\)。测试 \(\zeta(E)e^{-tE}\) 的固定阶导数在 \((-1,U+1)\) 至多 \(O((1+t)^j e^t)\)。因此先选足够高的固定余量阶数，再取 \(t\to\infty\) 合法。偶次差分保正，奇次必须另查。以上检查在所列纸面输入下未见换轴归一或阶乘系数问题。

## 2. 一个奇次幂的计数结论

记 \(k\) 为普通平台低根数，\(m<\infty\) 为首个非平台阈值，\(\gamma\) 为普通热压指数，\(0<m/2\le\gamma\le m\)。写
\[
 \mu_V=k\delta_0+\sum_{j\ge1}V^j D_j+O_{\mathcal D'}(R^{-\infty}),
 \qquad \alpha_j=\inf\operatorname{supp}D_j .
\]
空支撑取 \(+\infty\)。采用 (45) 给出的 \(\alpha_j\ge j\gamma\)，偶数时等号。按 \(1,3,5,\ldots\) 排序，称 \(\alpha_j>j\gamma\) 的奇数为例外。若非所有奇数都是例外，则例外只有有限多个。令 \(b_0\) 为起始连续例外数，起始正常时取零，\(b_1,\ldots,b_r\) 为以后各段连续例外数。得到
\[
 \boxed{\, b_0+2\sum_{i=1}^r\lceil b_i/2\rceil\le
                     \left\lfloor\frac{k-1}{2}\right\rfloor .\,}       \tag{O1}
\]
连续指在奇数表内相邻，例如 3 和 5 连续。若 \(m=\gamma\)，则 \(b_0=0\)。这时 \(k\le4\) 没有例外，\(k\le8\) 至多一段且长度至多二。若所有奇数都是例外，Newton 齐次递推还给统一正的超额
\[
      \alpha_{2r+1}\ge(2r+1)\gamma+
          \min_{\substack{1\le j\le k\\j\ {\rm odd}}}(\alpha_j-j\gamma).
\]
这是因为每个奇总次数的乘积必含至少一个奇因子，支撑相加给下端。全空则按无穷解释。

### 2.1. 对任意有限批幂统一选盒

取一批任意有限的正整数 \(j\)，用 (46) 的换轴参数
\[
 s_i=R[B(t,R,R)-E_i(t,R,R)],\qquad
 x_i=s_i/s_1,\quad i\le k .
\]
由 (B4) 与头部估计，\(s_1/V=e_P(t)+O(e^{-cR}/V)=e^{-\gamma t+o(t)}\)，
\(x_1=1,\ |x_i|\le C_k\)。记 \(S_j=\sum_i x_i^j\)。每个固定 \(j\) 的 (47) 无需 \(j\) 偶数就给**带符号**等式。再展开 \(e^{s_i}(e^{s_i}-1)^j=s_i^j+O_j(s_1^{j+1})\)。对任意 \(0<\eta<\gamma\)，先把 \(\lambda>0\) 取得充分小，再把截断上端 \(U\) 取得充分大，得
\[
 (s_1/V)^j S_j =
 j!\langle D_j,\zeta e^{-tE}\rangle+
           O\big(e^{-[(j+1)\gamma-\eta]t}\big).                   \tag{O2}
\]
这里 \(\zeta=1\) 于 \([0,U]\)。细节是高次项 \(l>j\) 的上端为
\(C_\epsilon(1+t)^d e^{[3\lambda(l-j)-l\gamma+\epsilon]t}\)，以 \(l=j+1\) 最弱。低根 Taylor 余项按 \(V e^{-(j+1)\gamma t+o(t)}\) 计。可以同时满足 \(3\lambda<\eta/2\) 及 \(V e_P(t/2)=o(1)\)。高能尾和分布余量按第一节处理。此步不从 \(o(1)\) 误差中辨指数。

因高次项支撑更远，\(D_j\) 在 \(E<(j+1)\gamma\) 为正测度，证明是用非负测试，除 \(V^j\) 后取极限。故对于所选有限批，在同一列盒子上有
\[
 \begin{array}{ll}
 \alpha_j=j\gamma &\Rightarrow\quad S_j>0,\quad
                                      S_j=e^{-o(t)}\ \text{至对数精度},\\
 \alpha_j>j\gamma &\Rightarrow\quad |S_j|\le Ce^{-ct}
                              \quad\text{对某个共同 }c>0 .
 \end{array}                                                     \tag{O3}
\]
第一行只要求 \(\log S_j=o(t)\)，不要求有正极限。对 \(m=\gamma<2\gamma\)，(45) 给 \(\alpha_1=m\)。

### 2.2. 用真实根的符号限制排列

只看奇数 \(j\)。在 \([0,C_k]\) 引入整数阶梯函数
\[
 D(v)=\sum_{i\le k}\operatorname{sgn}(x_i)\mathbf1_{v<|x_i|},
 \qquad S_j=j\int_0^{C_k}v^{j-1}D(v)\,dv .
\]
从右向左跳入，起始非零至少花一根，此后每次跨过零换号至少再花两根。忽略零区间，换号数 \(d\le\lfloor(k-1)/2\rfloor\)。若有一个正常的奇次项，把它放进同一批，由 (O3) 有 \(\int|D|\ge e^{-o(t)}\)。故至少一段恒号非零区间长度 \(e^{-o(t)}\) 或更大。

给任一例外项可以暂标正或负，正常项只能标正。断言所有交替符号子列至多有 \(d\) 次换号。反证，若有 \(d+2\) 个交替标记，取连续的前 \(d+1\) 个或后 \(d+1\) 个，使最后一个标记与 \(D\) 最右非零段符号相反。在这 \(d+1\) 个不同次数 \(j-1\) 上构造多项式 \(P\)，令每个换号间隙有一个正根，可取交接点，正比例归一为最大绝对系数 1，最高次符号与 \(D\) 最右段相同。这只需解 \(d\) 条齐次方程。按 Descartes 符号律，正根已用满，因此均为单根，系数全非零而且交替。于是 \(PD\ge0\)，每个系数都与暂标符号相反。

从 (O3) 得 \(\int PD\le C e^{-ct}\)。另一方面，在长度 \(\ell\) 的非零段上 \(\int PD\ge\int|P|\ge c_M\ell^{M+1}\)，其中 \(M\) 是本批最大次数。最后一步可把区间仿射移到 \([0,1]\)，固定次数的系数范数由一范数控制，再移回原区间最多付 \(C_M\ell^{-M}\)。常数只依赖 \(M,C_k\)，即使换号点靠得很近也适用。矛盾。\(d\) 可随 \(t\) 改变，只有有限种次数表和两种符号，上述估计一致。

若有无穷个例外，任取足够多个交替标记就矛盾。起始例外段可以倒推交替符号至首个正常的正号，花 \(b_0\) 次。以后每段先给负号再交替，允许跳过重复的正号，最后回到正常正号，每段花 \(2\lceil b_i/2\rceil\) 次。得 (O1)。

### 2.3. 两根时的每个能窗

若 \(k=2\)，则每个 \(r\ge0\) 有
\[
 \begin{cases}
  \alpha_{2r+1}=2r\gamma+m,& m<2\gamma,\\
  \alpha_{2r+1}\ge(2r+2)\gamma,&m=2\gamma .
 \end{cases}                                                     \tag{O4}
\]
当 \(m<2\gamma\)，有 \(\alpha_1=m\)，在 (O2) 取 \(\eta<2\gamma-m\) 得 \(1+x_2=e^{-(m-\gamma)t+o(t)}>0\)。因 \(-1<x_2\le1\)，奇数 \(j\) 时
\((1+x_2)/2\le 1+x_2^j\le j(1+x_2)\)。再用 (O2)，主项指数恰为 \((j-1)\gamma+m<(j+1)\gamma\)，在该段正测度的 Laplace 指数只能为此值。第二行用首个非平台极限及光滑展开的系数唯一性得 \(\alpha_1\ge m=2\gamma\)，随后两根的 Newton 递推每个奇次都含第一幂。

于是从平台后开始计数，固定上端 \(U\)，在 \(2r\gamma<U<2r\gamma+m,\ r\ge1\) 时为 \(\Theta(V^{2r})\)。在 \(2r\gamma+m<U<(2r+2)\gamma\) 时为 \(\Theta(V^{2r+1})\)，适用于 \(r\ge0\) 且该区间非空。\(U<m\) 时最终为空。用略大及略小的固定光滑窗夹逼，阈值恰好相等时无此断言。本页给热能级**累计数**，不能直接当局域源谱测度。

## 3. 可打破更强猜想的例子

只保留实根和奇幂和非负，\(k=5\) 已可在第三幂单独消失。取
\(22,13,8,-21,-16\) 并除以 22，首幂正、三次为零、所有更高奇次正。也能让第三和第五同时为零。取
\(1,x,x,-y,-y\)，\(y^3=1/2+x^3\)。在 \(x=.60,.61\) 两端第五幂和异号，且 \(2y^7<1\)。故区间内有根，第一及七以上奇幂都正。它们只是换轴后实数幂和的反例，尚无相应的完整 Wilson 热表。

[odd.py](odd.py) 独立枚举 48,619 组带符号整数根表、8,191 个例外排列、2,541 项两根递推和 5,984 项阶乘清分母检查。有限枚举不承担分布极限的证明。
