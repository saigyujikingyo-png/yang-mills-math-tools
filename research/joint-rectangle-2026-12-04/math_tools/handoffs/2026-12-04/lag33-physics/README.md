# 有限周期静止剪切的单一正时距与空间斜镜反例

取普通各向同性四维 SU(2) Wilson，\(\beta\ge2\)，偶空间立方边长 \(L\ge4\)，先对同一空间盒取时间真空，\(0\le P\le I\)。写
\[
 h=L^{-3/2}\sum_x (B_{xz,x}-B_{yz,x})/\sqrt2,\quad
 W_n=\langle h,P^n h\rangle,\quad G=W_0-W_2,\quad
 C_k=\sum_{i=0}^{k-1}W_i/G .
\]
基本面取同起点半迹。[真实面损失界](../../2026-12-03/edge-residual/SPLIT.md) (10)–(11) 给
\[
       (81\beta^2)^{-1}\le G\le104/\beta^2.                         \tag{1}
\]
这里 \(h\) 已按立方对称去均值。零动量旧空间面表中的另一个无迹方向可取 \((B_{xz}+B_{yz}-2B_{xy})/\sqrt6\)，同样求和。轴置换使这两个正交方向在每一时间矩上的 Gram 都是 \(W_n I_2\)。下列估计对同一极化的整张静止旧表成立，也可同时用于这两个方向。

## 一个正时距等价于截断逆矩增长条件

设 \(k\to\infty\)，整数 \(n\ge2\) 且 \(n/k\to\alpha\in(0,\infty)\)。允许 \(L,\beta\) 随 \(k\) 一起变。则
\[
 \boxed{\quad C_k=o(k^2)
   \iff C_1=o(k)
   \iff W_n/(kG)\longrightarrow0
   \iff \beta^2 W_n/k\longrightarrow0 .\quad}                       \tag{2}
\]
因此在 \(ka\to b>0,\;na\to\tau>0\) 时，只读同一旧源在严格正物理时距 \(\tau\) 的 \(\beta^2 aW_n\) 即可检验这一条件，单时距可以长于缓冲。

令 \(R=W_0/G\ge1\)。在 \(d\mu_h/W_0\) 上以 \(s^2\) 为变量作 Jensen，因 \(W_2/W_0=1-1/R\)，得可逐盒反解的夹逼
\[
 R(1-1/R)^{n/2}\le W_n/G\le R,\qquad n\ge2 .                       \tag{3}
\]
左端对 \(R\ge1\) 严格递增，单谱点取等。若沿子列 \(R\ge\epsilon k\)，则 \(W_n/(kG)\) 的下极限至少为 \(\epsilon\exp[-\alpha/(2\epsilon)]>0\)。又 \(C_k\le kR\) 且 \(C_k\ge kW_k/G\)，取 (3) 中 \(n=k\) 即得前两项等价。(1) 给最后一项。若 \(W_n/G\le r\)，可直接求 (3) 左端等于 \(r\) 的唯一根，给 \(R\) 的上端。

## 物理缓冲后的旧投影直接由这个相关函数支付

设 \(D^2=I-P^2\)，\(\Pi\) 投向 \(Dh\)，或同时投向上的两个静止剪切列。对任意中央输入 \(v\) 定义
\[
    A_q=\langle v,P^{2q}(1-P^{2m})v\rangle,\qquad
    O_j=\sum_{i=0}^{m-1}\|\Pi DP^{j+i}v\|^2 .
\]
若目标也为静止剪切，[旧表的立方归约](../../2026-12-03/rest-coercivity/APERTURE.md)使 \(O_j\) 恰为全空间线性旧基本面表的份额。对 \(1\le\ell,\;d\ge1,\;\ell+d\le j\) 有
\[
 \boxed{\quad
 O_j\le {W_{2\ell}\over G}(A_{j-\ell}-A_{j-\ell+1})
      \le {W_{2\ell}\over dG}(A_{j-\ell-d}-A_{j-\ell}) .\quad}      \tag{4}
\]
将 \(\ell\) 个时间步从新输入移给旧列。每步响应为
\(\langle P^\ell h,D^2P^{j+i-\ell}v\rangle\)，而 \(\|P^\ell h\|^2=W_{2\ell}\)。双极化时两列的这一 Gram 为 \(W_{2\ell}I_2\)，Bessel 仍给同一常数。求和用
\(\sum_{i<m}s^{2i}(1-s^2)^2=(1-s^{2m})(1-s^2)\)。
正谱保证 \(A_q-A_{q+1}\) 非负且随 \(q\) 递减，向前取 \(d\) 次差的平均即得右式。结论对一组输入的任意同一系数组合成立，包含全部交叉项。

特别地，令 \(ja\to t,\ \ell a\to u,\ da\to\delta,\ 2ma\to h_*>0\)，且 \(0<u,\delta,\ u+\delta<t\)。两条目标损失窗都处在正物理缓冲后。若 \(A_j>0\) 且 \((A_{j-\ell-d}-A_{j-\ell})/A_j\) 有界，则 \(\beta^2 aW_{2\ell}\to0\) 使相对旧份额 \(O_j/A_j\to0\)。若 \(\beta^2W_{2\ell}\) 有界，这个份额就是 \(O(a)\)。\(\beta^2 W_{2\ell}\) 是同一旧源在真实有限盒的量，尚无全物理格族的无条件上界。

不使用目标的曲率数据时，单列还可在每步对未平滑 \(v\) 作 Cauchy，得到
\[
 O_j\le {\|v\|^2\over G}
       \int s^{2j}(1-s^{2m})(1-s^2)\,d\mu_h(s)
 \le {2W_n\over (2j-n+1)G}\|v\|^2,\qquad 0\le n\le2j .             \tag{5}
\]
末步用 \(s^q(1-s^2)\le2/(q+1)\)。双极化也有后一上端，直接对 (4) 第一项的证明取 \(\ell=\lfloor n/2\rfloor\) 即得偶 \(n\)；奇 \(n\) 可在两侧用 \(P^{n/2}\) 的谱分数幂再按同一几何和计算。因此固定 \(na<2ja\) 且相差固定正物理量时，\(\beta^2 aW_n\) 线性控制相对于缓冲前输入平方的绝对旧贡献。目标 \(\|v\|\) 趋零时仍可用同一齐次式。标量端点对照取 \(P=e^{-c/k}I,\;m=j=k\) 且 \(h=v\) 为单位列。此时 \(W_n/(kG)\to e^{-\alpha c}/(2c)>0,\;O_j=A_j\)。这一对照检验正谱归约，未赋予其 Wilson 原场。

### 只读一对局域剪切时，周期修正须小到什么量级

令 \(g=(B_{xz,0}-B_{yz,0})/\sqrt2,\ V=L^3,\ w_{n,L}=\langle g,P_L^ng\rangle\)。空间零模投影满足 \(E_0g=h/\sqrt V\)，与 \(P\) 对易，故 \(W_n\le Vw_{n,L}\)。同一 \(\beta\) 取任一上游所用无限格平移不变 Wilson 态，写 \(w_{n,\infty}\) 为其同点时间配对。取 \(q=\lfloor n/2\rfloor\ge1\)，[无限格局域镜奇界 (4)](../../2026-12-03/mirror-state/ODD.md) 的 \(W=2,\ C_2=994555\) 及[单面二矩](../../2026-12-03/face-polynomial/WILSON.md) 的 \(\|g\|^2\le25/(4\beta^2)\) 给 \(\beta^2w_{n,\infty}\le150C_2/q^4\)。代回有限盒得
\[
 \frac{W_n}{kG}
 \le\frac{81 V}{k}
 \left(\frac{150C_2}{q^4}+\beta^2[w_{n,L}-w_{n,\infty}]_+\right).
 \tag{5a}
\]
也可把括号内第二项换为 \([\beta^2 w_{n,L}-150C_2/q^4]_+\)，只需有限盒数据。固定物理盒边 \(La\to D>0\)，\(k,n\asymp a^{-1}\) 时，第一项总计 \(O_D(a^2)\)。单一正物理时距的局域周期修正只须满足 \(\beta^2[w_{n,L}-w_{n,\infty}]_+=o_D(a^2)\)，即可先在这个物理盒得到 (2) 的消失，随后才扩物理体积。更直接的充分输入是同盒 \(\beta^2 w_{n,L}=o_D(a^2)\)。归一全空间和多付了 \(V\)，已在 (5a) 中明列。该充分条件保留别的空间动量，可能严格强于静止源本身的条件。同一裸耦合下局域弱收敛只控制固定格步，未支付此随 \(n\) 增长的修正。

## 普通空间圆上的斜镜在切向零动量也有严格负平方

记 \(H=L/2,\ \theta(x,y,z,t)=(y,x,z,t)\)。以 \(x-y\) 模 \(L\) 的 \(0,\ldots,H\) 为闭正半侧。近墙 \(x-y=0\) 逐点固定。远墙 \(x-y=H\) 上，\(\theta\) 沿切向 \((1,1)\) 平移 \(H\) 格。取
\[
 A_s(t)=\tfrac12\operatorname{tr}\!\prod_{z\ {\rm cyclic}}U_z(s,s,z,t),
 \qquad B_s(t)=\tfrac12\operatorname{tr}\!\prod_{z\ {\rm cyclic}}U_z(s+H,s,z,t).
\]
两者为真正的闭空间环。令
\[
            F_t={1\over\sqrt L}\sum_{s\bmod L} A_s(t)[B_s(t)-B_{s+H}(t)] .
\]
该词只读两张边界，在 \((1,1)\) 平移和 \(z\) 平移下都不变。近墙上 \(\theta A_s=A_s\)，远墙上 \(\theta B_s=B_{s+H}\)，故 \(\theta F_t=-F_t\)。

置 \(c_\beta=3/[(4+6\beta)(3+12\beta)]\)。对一根原边给定其余全部原场，Wilson 四元数外场长度至多 \(6\beta\)。[单边协方差](../../../../scalar/shear_temporal_noise.md) §1 对任一单位线性泛函给条件方差至少 \(c_\beta\)。每个 \(A_s\) 取一根指定高度的 \(z\) 边，彼此沿对角平移，无作用面同时读取其中两根。给定其余边后，这些边独立，各闭环对自己的私边都是单位四元数线性泛函，各 \(B\) 全部已知。进而
\[
 E|F_t|^2\ \ge {c_\beta\over L}\sum_s E|B_s-B_{s+H}|^2
 \ \ge 2c_\beta^2.
\]
在最后一步，每对远墙环也各取一根 \(z\) 边，两者在平面坐标的两个方向都相距 \(H\ge2\)，给定其余边后相互独立。由于 \(\beta^2 c_\beta\ge1/36\)，
\[
              E[(\beta^2F_t)\,\theta(\beta^2 F_t)]\le-1/648.         \tag{6}
\]
任意 \(N\) 层的 \(N^{-1/2}\sum_{t=0}^{N-1}F_t\) 保持此负上端，因为普通真空时间配对 \(\langle F,P^{|t-u|}F\rangle\ge0\)。在偶热圆 \(N_t\ge4\) 上同样取 \(N=N_t\) 就是精确欧氏时间零频。各时间相关非负直接由 \(\operatorname{Tr}(T^r F T^{N_t-r}F)\) 按正时间转移的本征基展开得到。故将斜镜的全部三个切向频率取零，仍不足以给普通方形绕接盒的斜反射正性。这个非线性、绕空间圈的边界见证否定该半盒代数的反射正性。静止裸基本面剪切单列的增长仍由 (2) 判定。

关于这一几何，Biskup 在 §5.4 及其后文专门区分普通方形和斜向绕接环面。上面的 (6) 在原 Wilson 律中给定量见证。[Biskup，*Reflection positivity and phase transitions in lattice spin models*](https://arxiv.org/pdf/math-ph/0610025)

## 对同轮二步反向矩的独立核查

在[反向二矩稿](../lag33-contact/README.md)中，\(Q_\epsilon(X_0,X_1)\) 已分成换端奇偶 \(\epsilon=\pm1\)。依该稿的约定，\(H^-\) 给定中央私边以外数据时可换为 \(Q_\epsilon(X_1,X_0)\)，其给定 \(X_1\) 的均值正是 \(f_\epsilon(X_1)\)。由 Markov 性可得 \(E[H^-\mid X_0]=P^{-1}f_\epsilon\)。在远位移的交乘中依次换端，得到 \(Q_{\epsilon,x}(X_1,X_0)Q_{\epsilon,y}(X_{-1},X_0)\)，两词给定 \(X_0\) 独立，各给 \(\epsilon f_\epsilon\)。乘积中的 \(\epsilon^2=1\) 给该稿 (11)。若定义 \(H^-\) 时换回 \(Q_\epsilon(X_0,X_1)\)，两个符号会转移到 \(P^{-1}f_\epsilon\) 一侧，平方结论相同。

四个私边彼此不同，作用在每一根上分别仿射。对 \(\Phi^k\) 的任一球谐指标至多 \(k\)，先乘一个坐标后至多 \(k+1\)。所以 DtN 插值在 \(k<J\) 的两个端臂都精确。共轭 \(\Delta_e\) 的逐次增度上端为 \(2\deg\Phi=8\)。截断误差须对 \(U^-_{p,J}-G^-_p\) 与 \(W^+_{p,J}-B_p(y)\) 分别使用，以便两臂负一次成本均可乘其各自的阶乘小量；二者相减的误差另由保条件零的有限重叠支付。这给 \(32\theta<1\) 的比值级数。对应的高能尾是
\(\int_{s<r}s^{-2}d\nu\le r^{2\theta}\|P^{-\theta}(P^{-1}-P)h\|^2/(1-r^2)\)。
上端 \(s>b\) 在 \(A=D_2-2D_1\) 中则至多损失 \(((1-b)/b)^2 \nu_0\)；中窗内用 \(((1-a)/a)^2\) 把带权量还原为普通 \(\nu\)。这两个费用适用于固定正耦合紧集，未给同步 \(\beta\to\infty\) 时内窗的统一端点。

[全动量回传](../shear-shift/RANGE.md)用两极化 \({\cal B}\)。逐位置的三向系数平方为 \(|b_1|^2+|b_2|^2+|b_1+b_2|^2\)，故在 \(\|b\|^2\) 与 \(3\|b\|^2\) 之间。无限格的两次镜奇预算由平方三角合并，常数为 \(2\cdot 2^4\cdot4\cdot994555\)。接触系数只有固定有限个位移，局部连续配对沿收敛子列逐个收敛，所以相应 \(2\times2\) Hermitian 矩阵值三角多项式在整个环面一致收敛。无限格的连续符号由 Parseval 从几乎处处延到每一点，包括移动的有限盒动量。设所得共同内窗为 \([u,b]\)，下端 \(c\)，则正幂乘子在窗上至少为 \(u^n(1-b)^k\)，包括 \(n=k=0\)。这一步没有反演正时间算子。

### 内窗对全部旧剪切投影的晚缓冲推论

在上段的紧 \(K\subset[2,\infty)\) 内，记 \(G_{\cal B}={\cal B}^*D^2{\cal B}\preceq M_KI,\ \eta=c/M_K\)。例如 (1) 所用原三向上端给 \(M_K=312/(\min K)^2\)。记 \(\Pi_{\cal B}\) 为全部平移旧剪切的损失投影。对每个中央输入 \(v\)、每个 \(m\ge1,j\ge0\)、所有上述 \(L,\beta\) 有
\[
 \boxed{\quad\sum_{i<m}\|(I-\Pi_{\cal B})DP^{j+i}v\|^2
 \ \ge\ \frac{\eta}{2}A_j-\left(\frac2\eta-1\right)b^{2j}\|v\|^2.\quad} \tag{7}
\]
事实上，\(U=D{\cal B}G_{\cal B}^{-1/2}\) 等距，且 \(U^*{\bf1}_{[u,b]}(P)U\succeq\eta I\)，所以 \(\|\Pi_{\cal B}{\bf1}_{(b,1]}(P)\|\le\sqrt{1-\eta}\)。将 \(Y=(DP^{j+i}v)_{i<m}\) 分在 \([0,b]\) 和 \((b,1]\) 两侧。前者平方和至多 \(b^{2j}\|v\|^2\)，后者平方和至多 \(A_j\)。逐步投影的直和范数因此至多 \(\sqrt{(1-\eta)A_j}+b^j\|v\|\)。平方用 Young 即得 (7)；\(\eta=1\) 可直接取极限。所有量都在同一普通周期盒。若 \(A_j/\|v\|^2\) 比 \(b^{2j}\) 衰减更慢，旧剪切的正交补就保留一个共同正份额。静止剪切目标可换成全部三向旧面；任意动量的结论只扣上述两种剪切。这一结论在固定耦合紧集上控制任意长的格步缓冲，未证明所保留损失由某个给定新局域词实现。

## 复算

从仓根运行下面的只读标准库命令，可核对 720 个标量转移的投影估计、(3) 取等、负平方常数、六个偶盒的近远墙置换，以及 175 个两谱点组合下的 (7)。脚本只验证代数与几何，单边条件积分和有限盒普通时间正性使用上述来源。

~~~sh
python3 -B -m doctest math_tools/handoffs/2026-12-04/lag33-physics/README.md
~~~

    >>> from fractions import Fraction as Q
    >>> from itertools import product
    >>> checks = 0
    >>> for z,j,d,ell,m in product(range(1,11),(4,5,6),(1,2),(1,2),(1,2,3,4,5,6)):
    ...     s=Q(z,11)
    ...     g=1-s*s
    ...     w=lambda n:s**n
    ...     a=lambda n:s**(2*n)*(1-s**(2*m))
    ...     o=a(j)
    ...     assert o == w(2*ell)/g*(a(j-ell)-a(j-ell+1))
    ...     assert o <= w(2*ell)/(d*g)*(a(j-ell-d)-a(j-ell))
    ...     assert o <= 2*w(2*ell)/((2*j-2*ell+1)*g)
    ...     assert w(2*ell)/g == (1-g)**ell/g
    ...     checks += 1
    >>> checks
    720
    >>> all(Q(3*b*b,(4+6*b)*(3+12*b)) >= Q(1,36) for b in range(2,200))
    True
    >>> 2*Q(1,36)**2 == Q(1,648)
    True
    >>> for L in (4,6,8,10,12,14):
    ...     H=L//2
    ...     a=[(s,s) for s in range(L)]
    ...     b=[((s+H)%L,s) for s in range(L)]
    ...     assert all(a[s][::-1]==a[s] and b[s][::-1]==b[(s+H)%L] for s in range(L))
    ...     assert set(a).isdisjoint(b)
    >>> low, high, eta = Q(3,5), Q(12,13), Q(9,25)
    >>> for j,m,t in product(range(7),range(1,6),range(-2,3)):
    ...     ys = [(Q(4,5)*low**i,t*Q(5,13)*high**i) for i in range(j,j+m)]
    ...     a = sum(x*x+y*y for x,y in ys)
    ...     o = sum((Q(3,5)*x+Q(4,5)*y)**2 for x,y in ys)
    ...     assert a-o >= eta*a/2-(2/eta-1)*low**(2*j)*(1+t*t)
