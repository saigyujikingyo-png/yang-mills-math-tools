# 第 128 轮 P2　原电面与跨缝磁力的平方逼近

主结论取四维各向同性、基本表示 \(SU(2)\) 的普通 Wilson 表。实部为半迹，面价 \(1-\operatorname{Re}P\)，三根虚单位为正交李基。保留完整 Gauss 迹、原历史、整步与 [#117 A20](../physical-action117/README.md) 的共同四体积减法。先固定物理层与有限组形状，沿原历史加细、扩外盒，最后才放大物理层。本文不动原表、证明文件和快照。

本页从原作用得出以下结果，并给出可检验的条件与反查。

* 一个电面相对于独立单面律的实部增量，可由一族**跨缝磁力**作平方逼近，见 (B5)–(B12)。留下 §2 指定的边和时间键，给定任意外场，每侧保留 \(m\) 根隐藏时间键后的误差至多 \(C\beta q^{2m}\)，其中 \(q=6\beta/(4+6\beta)\)。普通圆上有单调变分下界。用正转移可将需要的单侧长度从 \(O(\log^2(1/a))\) 减至 \(O(\log^{3/2}(1/a))\) 格，误差仍可付任意固定次的格点数。磁力乘积两端始终隔开至少一格。
* 同一张短圆的每个足够低的真实本征态都有一个非负的磁力二次型 \(Q_i\)。对不同热时长，只需改变**同一组** \(Q_i\) 的权重。式 (B20) 把 \(XJ\) 和首指数的两个检验写成两笔带符号的费用，式 (B21) 给出不同能级之间所需的符号。所丢高能尾已付四体积。这里的带色传播用未投影转移的单点伴随荷，中心电通量各扇区都留在外面的 Gauss 迹内。
* 对作用在整个固定物理低能子空间上的单边磁力，(B25)–(B29) 给出带色谱测度的极限，容许一直到二阶极点的权。靠近首根的极限密度以五次幂消失。这里证明的是**紫外**读数，对趋窄区间另给不交换极限的上端。特别 \(Q_i=3+o(\beta^{-1})\) 一致成立。该精度尚不足以付 (B20) 的四体积。
* (B31)–(B39) 给出另一组正协方差上端。只用一条实际的纵向平移缝即可检验有限纵长版单尺度 32。式 (B36) 的位移在只给欧氏锥标记范围时，使最坏的低能标记有最大共同权。式 (B47)–(B48) 将任意近的能级对与相隔固定能量的非对角项分开。
* §9 给出严格正、非均匀的四维周期 Wilson 反查。普通与半周期闭合的作用均值差会变号，某个三位置协方差差值也会变号，符号由整数包络验证。在单方格柱的真弱耦合极限，§10 的三位置组合消掉一阶换基，九位置组合达到所有此类上端的最佳首项。这些对照没有证明各向同性四维运行满足 (B20) 后所需的两项控制或 (B36) 的上端。

## 1　中间那一个电面的核

空间正边 \(e=xy\)，时刻 \(t\) 的空间场 \(X_t\)，时间边 \(g_{t,x}\) 从 \(t\) 指向 \(t+1\)。以
\[
 P_t=g_{t,x}X_{t+1,e}g_{t,y}^{-1}X_{t,e}^{-1},\qquad z_t=\operatorname{Re}P_t
\]
记对应电面。\(V\) 是一片上的全部磁面价之和，
\(D_e\) 在 \(X_e\) 上左乘，\(F_t=D_eV(X_t)\) 为三维向量，变换按 \(x\) 处的伴随表示，\(|F_t|\le4\)。在反向边上用逆边作变量也取左乘。写
\[
 k(z)=e^{\beta(z-1)},\qquad
 a_\beta=\frac{\int z k(z)\,dg}{\int k(z)\,dg},\qquad
 q=\frac{6\beta}{4+6\beta}.
\]
这里 \(dg\) 为概率 Haar，\(z=\operatorname{Re}g\) 的密度为 \(2\sqrt{1-z^2}/\pi\)。下文的 \(C\) 为绝对常数，估计取 \(\beta\ge1\)。

取唯一在 \(-1\) 为零的光滑径向解
\[
 -\Delta l=(z-a_\beta)k,\qquad
 l'(z)=\frac{\int_{-1}^z(a_\beta-t)k(t)\sqrt{1-t^2}\,dt}
                   {(1-z^2)^{3/2}},\qquad
 \Delta=(1-z^2)\partial_z^2-3z\partial_z .                         \tag{B1}
\]
也可在分子改用 \(\int_z^1(t-a_\beta)k(t)\sqrt{1-t^2}\,dt\)。两端展开给光滑性，两种写法给 \(l'\ge0\)。有
\[
 0\le l'/k\le C,\qquad
 0\le l/k\le C/\beta,\qquad
 0\le l(z)/k(z)\le C/\beta^2\quad(z\ge1/2).                         \tag{B2}
\]
确实 \(1-a_\beta\le C/\beta\)，由 \(u=\beta(1-z)\) 的积分即得。\(z\le0\) 用下端积分和 \(\sqrt{1-t^2}\le\sqrt{2(1+t)}\)。当 \(z\ge0,\ 1-z\ge1/\beta\)，以 \(t=z-v\) 和 \(a_\beta-t\le 1-z+v\) 得分子至多
\(C k(z)[(1-z)^{3/2}/\beta+\beta^{-5/2}]\)。余下区间用上端积分，\(k(t)\le e k(z)\)。故非负半轴上 \(l'/k\le C/\beta\)，从左积分给 (B2)。

令 \(K\) 是每根空间边上以 \(k\) 作卷积的张量积，\(L_e\) 把其中一根换成 \(l\)。有比逐点上端更好的算子序
\[
       0\preceq L_e\preceq (C/\beta^2)K .                           \tag{B3}
\]
在该边的非常数表示上，可以取系数 \((1/2+O(\beta^{-1}))/\beta^2\)。

给出证明以固定正性。标号 \(j\ge0\) 的正 Casimir 为 \(j(j+2)\)，\(k\) 的 Fourier 特征值除以常数特征值后为 \(I_{j+1}(\beta)/I_1(\beta)\)。这也可直接把 \(\sin((j+1)\theta)/\sin\theta\) 乘径向 Haar 积分，再分部一次。对 \(j>0\)，由 (B1)，\(l\) 与 \(k\) 的特征值比为
\[
 w_j=\frac{\partial_\beta\log(I_{j+1}/I_1)}{j(j+2)}
     =\frac{\sum_{h=1}^j(\log R_h)'}{j(j+2)},\qquad R_h=I_{h+1}/I_h .
\]
\(R_h\) 是密度正比于 \(k(z)(1-z^2)^{h-1/2}\) 的 \(z\) 均值，导数为方差。分部积分或 Bessel 递推给
\(R_h=\beta/[2(h+1)+\beta R_{h+1}]\) 和
\(R_h'=1-R_h^2-(2h+1)R_h/\beta\)。故 \(0<u=(\log R_h)'\le1/\beta\)，
\(u'=-(R_h+1/R_h)u+(2h+1)/\beta^2\)。从 \(\beta/2\) 积到 \(\beta\)，用 \(R_h+1/R_h\ge2\)，得
\(u\le(2h+1)(1/2+O(1/\beta))/\beta^2\)，对 \(h\) 一致。常数标号处用 (B2) 及 \(z<1/2\) 的指数小质量，\(0\le\int l/\int k\le C/\beta^2\)。这证明 (B3)。选定 \(l(-1)=0\) 在逐场估计中有用，随意加常数可能破坏 (B2)。

## 2　两侧各只留一条边

记 \(O_{r,s}=\operatorname{Ad}(g_{r,x}\cdots g_{s-1,x})\)，把时刻 \(s\) 的向量搬到 \(r\)，反向用逆。中心电面在 \(0,1\) 之间。取 \(m\ge1\)，时间周期 \(n\ge2m+3\)，各空间周期至少四格。对实多项式 \(P(u)=\sum_{j=0}^{m-1}p_j u^j\) 写
\[
 \begin{split}
 A_-&=\sum_{j=0}^{m-1}p_j O_{0,-j}F_{-j},\qquad
 A_+=\sum_{j=0}^{m-1}p_j O_{0,1+j}F_{1+j},\\
 H(P)&=\beta^2(l/k)(z_0)\, A_-\cdot A_+,\\
 B_+(P)&=\beta(l'/k)(z_0)\,\operatorname{Im}P_0\cdot A_+,\qquad
 B_-(P)=-\beta(l'/k)(z_0)\,\operatorname{Im}P_0\cdot A_- .
 \end{split}                                                     \tag{B4}
\]
\(P_0\) 是原电面，\(P(u)\) 是多项式。这里与下文均不把 \(H\) 当成逐场正数。

取 \(P^{\rm g}_m=1+u+\cdots+u^{m-1}\)。给定任意外部原边，须留下 \(X_{t,e}\) 对 \(-m+1\le t\le m\)，及 \(g_{t,x}\) 对 \(-m+1\le t\le-1\) 和 \(1\le t\le m-1\)。可再留下任意其他边。对条件期望有
\[
 \boxed{\left|E\big[z_0-a_\beta-B_+(P^{\rm g}_m)-B_-(P^{\rm g}_m)
                         +H(P^{\rm g}_m)\mid\text{外部}\big]\right|
                   \le C\beta q^{2m-2}.}                          \tag{B5}
\]
长度按磁力样本数计，故两端各有 \(m-1\) 根隐藏的时间键。开头按隐藏键计数时，用每侧 \(m+1\) 个磁力样本及 \(n\ge2m+5\)，即给 \(q^{2m}\)。只用 \(H(P^{\rm g}_m)\) 也有误差 \(C\beta m q^{m-1}\)。

**双侧分部积分。** 暂定全部时间键，沿左、右各条活动边同时作无穷小左乘，方向为 \(O_{t,0}\xi\)。记两侧导数为 \(D_-,D_+\)，按三根 \(\xi\) 求和。各段内部电面价严格不变。中心面上 \(D_- z_0=\operatorname{Im}P_0=-D_+ z_0\)。故
\(D_-\cdot D_+ l(z_0)=(z_0-a_\beta)k(z_0)\)。
在去掉中心面的其余作用 \(S\) 上，\(D_\pm S=A_\pm+E_\pm\)，这里 \(p_j=1\)，\(E_\pm\) 为该侧最外端电面导数搬回到零，模至多一。两段没有第二张共同面，\(D_-\cdot D_+S=0\)。方向不读活动空间边，所以没有 Haar 散度项。将两导数同时转移，或只转移其中一个，依次得到条件期望内的替换
\[
 \begin{array}{rl}
 z_0-a_\beta &\rightsquigarrow \beta^2(l/k)(A_-+E_-)\cdot(A_++E_+),\\
 B_+&\rightsquigarrow \beta^2(l/k)(A_-+E_-)\cdot A_+,\\
 B_-&\rightsquigarrow \beta^2(l/k) A_-\cdot(A_++E_+).
 \end{array}                                                     \tag{B6}
\]
故 (B5) 左端只余 \(E_-\cdot E_+\)。注意 \(D_-A_+=D_+A_-=0\)。

最后给定全部空间边和其余时间键，只积分上面列出的 \(2m-2\) 根时间键。它们各在不同的时隙，独立，每一根 \(g\) 的密度正比于 \(\exp(t h\cdot g)\)，\(h\) 为单位四元数，\(0\le t\le6\beta\)。移到 \(h=1\)，\(E\operatorname{Ad}g=\alpha I\)，\(\alpha=(4E z^2-1)/3\ge0\)，非负性由偶倾斜 \(\cosh(tz)\) 得。对 \(1,z\) 作一次径向分部积分给
\[
 Ez=t(1-\alpha)/4,\qquad
 \alpha=t E[z(1-z^2)]/3\le Ez .
\]
故范数至多 \(q\)。搬运端点时，每一根恰出现一次，端点电面本身不含这些键。(B2) 给出 (B5)。只用第一行时每个混合项也至少含一整侧的 \(m-1\) 根键。此证明同时适用于与活动边和隐藏键不相交的任意可测条件，未对条件律使用反射正性。

## 3　普通圆上的单调下界与较短的截断

令 \(M=e^{-\beta V/2}\)，\(B=MKM\)，\(T=B\Pi\)，\(\Pi\) 为整片 Gauss 平均。记 \((\lambda_i,f_i)\) 为 Gauss 空间中的正根及标准正交本征函数。最高根 \(\lambda_0=\|B\|\)，由核严格正及规变对称得。记
\[
 \rho_i=\lambda_i/\lambda_0,\quad K_n=\sum_i\rho_i^n,\quad
 \pi_i(n)=\rho_i^n/K_n,\quad
 B_x=B\big|_{\text{仅在 }x\text{ 按伴随表示等变的向量场}},\quad
 R_i=B_x/\lambda_i,\quad \mathcal A_e=M L_e M .
\]
算子逐色作用。对等变场 \(v\)，在 \(Bv\) 的右片上插一份规变平均，再只看 \(x\) 的时间键，§2 的估计给 \(|Bv|\le q T|v|\)。因此
\[
        0\preceq B_x\preceq q\lambda_0 I .                         \tag{B7}
\]
也可用 [#102 GAUSS (46)](../../2026-12-14/physical-relative102/GAUSS.md) 的较细分型估计。这里用单点伴随荷，不把全局中心号当成这种荷。

令 \(v_e=\beta F_e/2\)，\(U_i=(D_e-v_e)f_i\)。卷积与 \(D_e\) 交换，故
\[
 (D_e+v_e)B=B(D_e-v_e),\qquad
 (I-R_i)U_i=-\beta F_e f_i,\qquad
 M U_i=D_e(M f_i).                                                \tag{B8}
\]
\(D_e f_i,F_e f_i,U_i\) 都是上述等变场。有限格上核光滑，非零根的本征函数光滑。(B8) 不要求 \(I-R_i\) 可逆。

置 \(\delta_{e,n}=E z_0-a_\beta\)，\(G_n(P)=E H(P)\)，\(b_n(P)=E B_+(P)=E B_-(P)\)，本节 \(b_n(P)\) 只记线性泛函。写 \(W_i=P(R_i)F_e f_i\)。则
\[
 \begin{split}
 \delta_{e,n}&=\sum_i\frac{\pi_i(n)}{\lambda_i}
                 \langle U_i,\mathcal A_e U_i\rangle,\\
 G_n(P)&=\beta^2\sum_i\frac{\pi_i(n)}{\lambda_i}
                 \langle W_i,\mathcal A_e W_i\rangle,\\
 b_n(P)&=-\beta\sum_i\frac{\pi_i(n)}{\lambda_i}
                 \operatorname{Re}\langle U_i,\mathcal A_e W_i\rangle .
 \end{split}                                                      \tag{B9}
\]
第一行沿缝把电核换成 \((z-a_\beta)k=-\Delta l\)，两边各分部一次。第二行以左端 \(-r\)、右端 \(1+s\) 的磁力为例，外弧给 \(T^{n-1-r-s}\)，中间为 \(B_x^r\mathcal A_e B_x^s\)。确实每一时隙积分相应规变后，等变场把时间键变成 \(O\)，中间一缝再把 \(k\) 换成 \(l\)。由此得到 (B4) 的原场读数。第三行从中心缝 \(D_-l=l'\operatorname{Im}P_0\) 将导数转给左片的 \(Mf_i\)，另一端同理。这个论证也说明为何不能先在中间各步插 Gauss 投影。

写 \(J_P(u)=1-(1-u)P(u)\)。由 (B3)、(B8)–(B9)，
\[
 \boxed{\quad
 \delta_{e,n}-2 b_n(P)+G_n(P)=
 \sum_i\frac{\pi_i(n)}{\lambda_i}
 \|\mathcal A_e^{1/2} J_P(R_i) U_i\|^2\ge0 .\quad}                  \tag{B10}
\]
特别 \(G_n(P)\ge0,\ b_n(P)^2\le\delta_{e,n}G_n(P)\)，且
\(0\le\delta_{e,n}\le1-a_\beta\)。在所有实系数上取
\[
 D_m=\sup_{\deg P<m}\{2b_n(P)-G_n(P)\}.
\]
它只用 \(m\) 个一次矩和一张 \(m\times m\) 实对称矩阵。矩阵可奇异，取其 Moore–Penrose 逆即可，因为线性项在零空间消失。在允许的长度内 \(D_m\) 单调不降，且由 (B5)
\[
        0\le\delta_{e,n}-D_m\le C\beta q^{2m-2}.                   \tag{B11}
\]
还可只用 \(G_n(P)\)，误差在**平方根**上由 (B10) 右端的平方根控制。对 \(P^{\rm g}_m\) 有 (B5)，对下面的多项式有 (B12)。固定有限圆只能取不绕回的 \(m\)，没有在固定 \(n\) 送 \(m\to\infty\)。

**长度改进。** 设 \(n\) 为偶数，\(m<n/4\)，\(r_*=\sqrt q\)。因 \(D_e\) 与卷积交换，
\[
 \sum_i\frac{\pi_i(n)}{\lambda_i}\langle U_i,B_x U_i\rangle
    = E[3\beta z_0-\beta^2(1-z_0^2)]\in[0,3\beta] .
\]
这次在中间用原来的 \(k\)，即 \(-\Delta k/k=3\beta z-\beta^2(1-z^2)\)。同式适用于半圆的整数长度。对 \(\rho_i\ge r_*\)，\(0\preceq R_i\preceq r_* I\)。对其余根，
\(\|J_P(R_i)\|\le\|J_P\|_{\rm coeff}\rho_i^{-m}\)，其中 \(\|\cdot\|_{\rm coeff}\) 是系数绝对值和。用 (B3)，把高能部分移至长度 \(n/2\) 的热权，得
\[
 0\le \delta_{e,n}-2 b_n(P)+G_n(P)
 \le \frac C\beta\left[
   \max_{[0,r_*]}|J_P|^2+
   \|J_P\|_{\rm coeff}^2\,q^{n/4-m}\frac{K_{n/2}}{K_n}\right].       \tag{B12}
\]
不需限制高根的带色相对谱。取第一类 Chebyshev 多项式
\[
 J_P(u)=\frac{T_m(2u/r_*-1)}{T_m(2/r_*-1)},\qquad
 P(u)=\frac{1-J_P(u)}{1-u}.
\]
因 \(J_P(1)=1\)，\(P\) 次数至多 \(m-1\)。由递推，\(\|J_P\|_{\rm coeff}\le10^m\)，首项的最大模至多 \(2e^{-m\gamma}\)，\(\gamma=\operatorname{arcosh}(2/r_*-1)\asymp\beta^{-1/2}\)。两点需明确。

1. 记原格物理步长为 \(a\)，随后 \(a\downarrow0\)。固定物理正紧形状及紧裸位移段，\(\beta\asymp\log(1/a)\)，\(n\asymp a^{-1}\)。使用原热表在这些形状和位移段的紧上端，\(K_{n/2}/K_n=O(1)\)。给任意固定 \(p>0\)，取 \(m=\lceil(p+6)\log(1/a)/\gamma\rceil\)。即便只用 \(G_n(P)\)，(B10)–(B12) 和 \(\delta_{e,n}\le1\) 也给每面误差 \(o(a^{4+p})\)。不使用热表上端时，(B5) 以 \(m=O(\beta\log(1/a))\) 也给任意幂精度，且允许外场。
2. (B12) 依赖普通圆正转移，不能直接用于任意外场。Chebyshev 系数可能很大，这里只证期望的精度，未证抽样复杂度。任意实系数的整个二次型半正定，不声称每个交叉矩都非负。

取每条轴为时间一次，每个物理面恰被两次当作电面。记每格点六个面价的和为 \(L\)，\(d,i\) 是不同的轴。于是
\[
 E L=6(1-a_\beta)-\tfrac12\sum_{d}\sum_{i\ne d}\delta_{d,i}.
                                                                    \tag{B13}
\]
各项都能用上述只有**严格正时间间距**的 \(G\) 代替。由 [#117 A20](../physical-action117/README.md)，记 \(N=\ell V_s\) 为基准短圆格点数，时间乘子为 \(t\)，则 \(I_t\) 的被积式可用
\(\frac{c_G N}{2}\sum_{d,i\ne d}(G_{1,d,i}-G_{t,d,i})\)。
每个 \(G\) 在自己的普通圆上取，沿物理前缀按原顺序取限。共同的 \(6(1-a_\beta)\) 逐格抵消。这个读法无需真空根。下面给只用一条时间方向和同一组带色传播的另一种读法。

## 4　一条时间方向上的真实能级响应

现在固定一条时间方向。令 \(\rho_i\ge r_*\)，写
\[
 \mu_{i,e}(du)=\beta\langle F_e f_i,d\mathbf1_{\{R_i\le u\}}F_e f_i\rangle,
 \quad
 C_{i,e}(s)=\int u^s\,d\mu_{i,e},\qquad Z_e=\sum_{p\ni e,\ {\rm 磁}}\operatorname{Re}P_p .
\]
令 \(\langle\cdot\rangle_i\) 在单片乘法量上按 \(|f_i|^2\) 平均。跨一缝的量则用两端 \(f_i\) 和中间 \(B\) 的核除以 \(\lambda_i\)，这一般是有符号的。由 (B8)
\[
 D_e f_i=-\tfrac{\beta}{2}\frac{I+R_i}{I-R_i}F_e f_i,\qquad
 U_i=-\beta(I-R_i)^{-1}F_e f_i .
\]
先用 \(2\operatorname{Re}\langle D_e f_i,F_e f_i\rangle=-3\langle Z_e\rangle_i\)，再用 (B12) 之前的电面计算，得到
\[
 \begin{split}
 C_{i,e}(0)+2\sum_{s\ge1} C_{i,e}(s)
        &=\int\frac{1+u}{1-u}\,d\mu_{i,e}=3\langle Z_e\rangle_i\le12,\\
 \sum_{s\ge1}s C_{i,e}(s)
        &=\int\frac{u}{(1-u)^2}\,d\mu_{i,e}
          =\langle 3 z_0-\beta(1-z_0^2)\rangle_i\le6/\rho_i .
 \end{split}                                                       \tag{B14}
\]
第二行非负，因为它是 \(\langle M f_i,(-\Delta_e K) M f_i\rangle/(\beta\lambda_i)\)。上端对有符号缝也成立。先取核的绝对值，用 \(|f_i|\) 代 \(f_i\)。由 \(-\Delta_e K\succeq0\)，对 \(|f_i|\) 的正权，\(\beta(1-z^2)\) 的未归一积分至多 \(3\lambda_0\)，另一个绝对值项同样至多 \(3\lambda_0\)。真空可取上端 3。于是 \(C_{i,e}(s)\le24/[\rho_i(s+1)^2]\) 对 \(s\ge1\) 成立，只需最大化 \(u^{s-1}(1-u)^2\)。这项距离估计的常数不随 \(\beta\) 增长。

**不同方向的符号。** 在顶点 \(x\) 统一取六根向外边，\(a,b\) 在这里编号这些边。令
\[
 \mathcal C_{ab}=\beta\operatorname{Re}
  \langle F_a f_i,(I+R_i)(I-R_i)^{-1} F_b f_i\rangle .
\]
单点荷相同，故这是实半正定矩阵。对 \(D_a\) 作与上面相同的分部积分，得
\[
 \mathcal C_{aa}=3\langle Z_a\rangle_i,\quad
 \mathcal C_{a,-a}=0,\quad
 \mathcal C_{ab}=-3\langle\operatorname{Re}P_{ab}\rangle_i
                              \quad(a\perp b).                     \tag{B15}
\]
因为同一顶点相邻两边在共同的唯一磁面中一进一出，混合导数的三色迹为 \(-3\operatorname{Re}P_{ab}\)。故六行的行和为零，也可直接用 \(\sum_a F_a=0\)。这是按整个带色传播求和后的符号，不是把每个时距的交叉相关指认为负。

把磁面均值和电面增量合在一起，记 \(V_s\) 为空间格点数，
\[
 \begin{split}
 m_{i,e}&=\tfrac1{12}\int\tfrac{1+u}{1-u}\,d\mu_{i,e},\\
 d_{i,e}&=\frac{\beta^2}{\lambda_i}
       \left\|\mathcal A_e^{1/2}(I-R_i)^{-1}F_e f_i\right\|^2,\\
 Q_i&=\frac1{V_s}\sum_{e\ {\rm 正}}(m_{i,e}+d_{i,e}).
 \end{split}                                                       \tag{B16}
\]
有 \(0\le m_{i,e}=\langle Z_e\rangle_i/4\le1\)，\(d_{i,e}=\langle z_0\rangle_i-a_\beta\ge0\)。由 (B3)、(B14)，\(d_{i,e}\le C/(\beta\rho_i)\)。实际上 \(MU_i\) 在边 \(e\) 上无常数分量，故可用 (B3) 较小的系数。每个磁面恰在四根边中出现，逐项求导得
\[
 \frac{\langle f_i,(\partial_\beta T) f_i\rangle}{V_s\lambda_i}
             =-6+3a_\beta+Q_i .                                  \tag{B17}
\]
式中 \(m,d,Q\) 都来自真实的原 \(F_e\) 和同一单点伴随荷传播。即使在重根处，迹的微分只需要对整个本征空间求和。

对 \(\rho_i<r_*\) 先用 (B17) 定义未经截断的 \(Q_i^{\rm raw}\)。由有界插入和严格正核，\(|Q_i^{\rm raw}|\le C/\rho_i\)。此后把这些根的 \(Q_i\) **置为 3**。对短圆 \(\ell\) 格、任何 \(t\ge1\)，有
\[
 \sum_i\pi_i(t\ell)|Q_i-Q_i^{\rm raw}|
     \le C K_{\ell/2}\,q^{\ell/4-1/2},                            \tag{B18}
\]
这里低根处 \(Q_i=Q_i^{\rm raw}\)。只需用 \(\rho_i^{t\ell-1}\le\rho_i^{\ell/2}r_*^{\ell/2-1}\)。因而热表紧上端下，这个误差乘任意固定次格点数后仍趋零。该截断没有删除热迹中的任何根，也不对截断点求导。

## 5　两笔费用及其所需符号

此节 \(n\) 改记物理层，\(u_n=2^n u_0\)，空间 \(u_n(4,8,32)\)。按 [#91 R1](../../2026-12-13/physical-renorm91/SCALING.md) 及 [#117 §4.3](../physical-action117/README.md) 在同一原格用
\(x=\log(u/u_0)\)，\(\beta=B_{N_{\rm fine},p}-c_G x\)。仅沿紧前缀积分。写
\[
 k_t=K_{t\ell},\quad A=k_1,\quad X=k_1^2/k_2,\quad
 p_i=\rho_i^\ell/A,\quad z_i=Xp_i-1,\quad
 \epsilon=\sum_i p_i z_i^2,\quad S=X\epsilon,\quad d=\log(X/A).
\]
\(z_i\) 是热权偏差，与前面按时刻编号的电面实部分开。以 \(\mathbb E\) 记 \(p_i\) 平均，\(\widetilde Q_i=Q_i-3\)。在下式微分时先使用 (B17) 的未截断值，
\[
 \begin{split}
 \partial_x\log k_t &=-c_G Nt[\mathbb E_t\widetilde Q-\widetilde Q_0],
       \qquad N=\ell V_s,\quad \mathbb E_t\text{ 用 }\pi_i(t\ell),\\
 \partial_x\log X&=2c_G N\mathbb E[z\widetilde Q],\\
 \partial_x S&=c_G NX\,\mathbb E[\Phi_\epsilon(z)\widetilde Q],\\
 \partial_x d&=c_G N\{\mathbb E[(1+2z)\widetilde Q]-\widetilde Q_0\},
      \qquad \Phi_\epsilon(z)=(-2+6\epsilon)z-3(z^2-\epsilon).
 \end{split}                                                       \tag{B19}
\]
确实 \(\mathbb E z=0\)，第二、三时长的权重相对 \(p_i\) 为 \(1+z_i,\ (1+z_i)^2/(1+\epsilon)\)，且 \(1+\epsilon=k_1 k_3/k_2^2\)。\(Q_0\) 为真空首根的值。固定前缀 \(X\le A^2\)、\(|z_i|\le1+X\) 一致有界，故 (B18) 同时支付各式截断。

令 \(S_n,d_n\) 是沿原历史取限的相应量，\(S_{\rm init},d_{\rm init}\) 为 \(x=0\) 的值。得到
\[
 \boxed{\begin{split}
 S_n-S_{\rm init}
   &=\lim_{\rm orig}\int_0^{n\log2}c_G NX\,
             \mathbb E[\Phi_\epsilon(z)\widetilde Q]\,dx,\\
 d_n-d_{\rm init}
   &=\lim_{\rm orig}\int_0^{n\log2}c_G N
             \{\mathbb E[(1+2z)\widetilde Q]-\widetilde Q_0\}\,dx .
 \end{split}}                                                      \tag{B20}
\]
先在有限格求导、积分和扣除共同项。没有把裸导数与极限交换，亦不需要沿 \(x\) 给碰撞的能级选连续编号。第一笔上有界等价于 [#116 S1](../physical-spectra116/RECORDS.md)，也就等价于 \(X_n J_n=O(1)\)，其中
\(J_n=\tfrac12\log[K_n(1)K_n(32)]-\log K_n(33/2)\) 用原物理热表。再有第二笔趋于 \(-d_{\rm init}\)，就有 \(\log[K_n(1)/K_n(2)]\to0\)。由 [#115 L8 与 L1](../physical-scaling115/CLOSE.md) 得立方首指数 \(b_n\to0\) 及严格初值。这里 \(d_n\) 与立方首指数是两个不同量。沿用那些定理的换轴、标记、真实历史与原相接口。

第一笔中的符号可逐对核查，
\[
 \mathbb E[\Phi_\epsilon(z)\widetilde Q]=
 -\frac12\sum_{i,j}p_i p_j(z_i-z_j)
       [\,2-6\epsilon+3(z_i+z_j)\,]\,(Q_i-Q_j).                     \tag{B21}
\]
例如 \(z_i,z_j\ge-1/3+\epsilon\) 时方括号非负，\(Q\) 随 \(z\) 同增的这类对只会降低第一笔。低热权一端能变号，不能用一个全局单调猜想丢掉该端。这里仍须比较真实能级的磁力响应。仅有 (B16) 的半正定性不决定 (B21) 的符号。

## 6　磁力所激发的带色谱

### 6.1　固定模板先压到整个低能空间

这里使用 [#69 TRANSFER (3)](../../2026-12-12/variance69/TRANSFER.md) 与 [CASIMIR §1](../../2026-12-12/variance69/CASIMIR.md) 的原格结论。固定短路搬运到同根的 \(\sqrt\beta\,\operatorname{Im}P\) 有联合高斯矩极限，逐色协方差是无限四维格上二形式到 \(\overline{\operatorname{im} d_1}\) 的正交投影。有限批彼此相距趋于无穷的固定模板有独立极限。只用固定模板，没有给增长中的平行移动路径套用高斯律。

用 \(T_0=T/\lambda_0\)。对固定宽度 \(r\) 的规不变原场读数 \(H\)，写 \(T_H\) 为相应的 \(r\) 步插入核，已除以 \(\lambda_0^r\)，\(r=0\) 表乘法。设 \(H\) 和它的相距趋无穷的有限批平移有上述矩收敛，均值极限为 \(h\)。取固定物理盒、偶数格步 \(\ell\) 的普通圆，令格子随原历史加细，\(\ell\to\infty\)。有
\[
 \frac1{K_\ell}\sum_{i,j}(\rho_i\rho_j)^{\ell/2-r}
       |\langle f_i,(T_H-hT_0^r) f_j\rangle|^2=o(1).                \tag{B22}
\]
证明如下。在长 \(\ell/2\) 的路径中，将 \(H-h\) 放到关于中点对称、彼此相距趋无穷的 \(k\) 个位置，取平均 \(J\)。\(k\) 可取任意固定偶数。所得核的 \((i,j)\) 元是 (B22) 中矩阵元乘
\[
  \frac1k\sum_s\rho_i^s\rho_j^{\ell/2-r-s}
     \ \ge\ (\rho_i\rho_j)^{(\ell/2-r)/2}.
\]
在固定两端的正路径积分内用 Cauchy，再对两端积分，核的 Hilbert–Schmidt 范数平方至多 \(K_\ell E_\ell |J|^2\)。先加细，右端除 \(K_\ell\) 后上极限至多极限方差除 \(k\)，再送 \(k\to\infty\)。即得 (B22)。

固定 \(C_0<\infty\)，令 \(P_{\rm lo}\) 是 \(\rho_i\ge e^{-C_0/\ell}\) 的整块 Gauss 谱投影。由固定物理盒 \(K_\ell=O(1)\)，有
\[
 \|P_{\rm lo}(T_H-hT_0^r)P_{\rm lo}\|=o(1).
\]
(B22) 的对角部分还给按 \(\pi_i(\ell)\) 加权的均方结论，后者不需热迹上端。这里需先排掉靠近 \(z=-1\) 的尾。记 \(c_b=\int e^{b(z-1)}dg\)，固定 \(0<\tau<1\)。由 §1 的 Fourier 乘子 \(I_{j+1}(b)/I_1(b)\) 对 \(b\) 单调，单边卷积有
\[
 K_{(1-\tau)\beta}\preceq(c_{(1-\tau)\beta}/c_\beta)K_\beta .
\]
沿该面的一个方向取时间，在普通圆转移迹中替换这一根电面的卷积。其他边的正半定卷积、两侧同一磁权及 Gauss 压缩保序，余下普通转移幂为正半定，故
\(E e^{\tau\beta(1-z)}\le c_{(1-\tau)\beta}/c_\beta=O_\tau(1)\)。
于是任意固定 \(1\le p<\infty\) 有 \(\|\beta(1-z)^2\|_{L^p}=O_p(\beta^{-1})\)，固定批平移的乘积可用 Hölder。取 \(H=\beta(1-z)\)，由 \(2(1-z)=|\operatorname{Im}P|^2+(1-z)^2\) 得极限均值 \(3/4\)。又 \(\beta(1-a_\beta)\to3/2\)。电面、磁面各有此极限，故 (B16) 中一根边的
\[
 \beta(m_{i,e}-1)\longrightarrow-3/4,\qquad
 \beta d_{i,e}\longrightarrow 3/4\qquad(\rho_i\ge e^{-C_0/\ell})
\]
一致成立，在各自缝宽上也成立相应压缩。逐边平移，按 (B17) 相加得到
\[
 \boxed{\quad
 \sup_{\rho_i\ge e^{-C_0/\ell}}\beta|Q_i-3|=o(1),\qquad
       \beta^2\sum_i\pi_i(\ell)|Q_i-3|^2=o(1).
       \quad}                                                     \tag{B23}
\]
第二式先用全部未截断值，空间平均用 Jensen，不付空间体积。再将远端置 3 只会减小左边。这种一致消去没有给 \(N(Q_i-3)\) 的上端。

### 6.2　一直到二阶极点

令 \(\psi\) 遍历 \(P_{\rm lo}\) 内单位向量。这次在每个态上使用同一个 \(R=B_x/\lambda_0\)，置
\[
       \mu_\psi(du)=\beta\langle F_e\psi,d\mathbf1_{\{R\le u\}}F_e\psi\rangle .
\]
对每个固定 \(s\ge0\)，\(\int u^s d\mu_\psi\) 是 (B22) 的读数
\(H=\beta F_0\cdot O_{0,s}F_s\) 的压缩二次型，收敛对 \(\psi\) 一致。令 \(i\) 为这根边的空间方向，
\[
 p_j=4\sin^2(k_j/2),\quad \sigma=\sum_{j=1}^3p_j,\quad
 \omega=\operatorname{arcosh}(1+\sigma/2),\quad r=e^{-\omega},\quad
 dk_*=\frac{d^3k}{(2\pi)^3},\quad k\in[-\pi,\pi]^3 .
\]
极限测度 \(\mu_\infty\) 为
\[
 \int f(u)\,d\mu_\infty=3\int f(r)\,
             \frac{\sigma(\sigma-p_i)}{2\sinh\omega}\,dk_* .       \tag{B24}
\]
确实磁力是空间曲率的空间余微分。空间 \(d^*d\) 的 Fourier 矩阵为 \(\sigma I-vv^*\)，\(|v_j|^2=p_j\)，其平方为自身乘 \(\sigma\)。用上述四维投影，单色协方差的被积函数为
\(\sigma(\sigma-p_i)/(p_0+\sigma)\)，\(p_0=4\sin^2(k_0/2)\)。在时间方向取第 \(s\) 个 Fourier 系数得到 \(r^s/(2\sinh\omega)\) 的因子。三色相加，紧区间上的多项式稠密给弱收敛。

更强地，对任何在 \([0,1)\) 连续且 \((1-u)^2 f(u)\) 有界的 \(f\)，
\[
 \boxed{\quad
 \sup_{\psi}\left|\int f\,d\mu_\psi-\int f\,d\mu_\infty\right|
                   \longrightarrow0 .\quad}                     \tag{B25}
\]
关键是没有一阶时距矩逃到 \(u=1\)。先对 \(U=(D_e-v_e)\psi\) 用 (B8)，按本征分解，
\[
 \|U+\beta(I-R)^{-1}F_e\psi\|
 \le4\beta\sum_{s\ge0} q^s(e^{C_0s/\ell}-1)
             =O_{C_0}(\beta^3/\ell)=o(\sqrt\beta).
\]
这里 \(F_e\) 先作用于 \((T_0^{-s}-I)\psi\)，逆幂仅在低能空间用。按 (B22) 取一缝读数 \(3z-\beta(1-z^2)\)，极限均值 \(3/2\)。因此
\[
 \begin{split}
 \int\frac{u}{(1-u)^2}\,d\mu_\psi
 &=\beta^{-1}\|R^{1/2}U\|^2+o(1)\\
 &=\frac{\langle M\psi,(-\Delta_e K)M\psi\rangle}
                     {\beta\lambda_0}+o(1)=3/2+o(1).              \tag{B26}
 \end{split}
\]
反过来 (B24) 中 \(r/(1-r)^2=1/\sigma\)，故该积分为 \(3\int(\sigma-p_i)/(2\sinh\omega)\,dk_*=3/2\)。最后一个积分除以 3 后是四维 \((\sigma-p_i)/(p_0+\sigma)\) 的平均，为两根坐标的贡献。同理 \(\int(1+u)/(1-u)\,d\mu_\infty=12\)。用连续截断并扣除极限总量即得 (B25)。特别由 \(D_e\psi=U+v_e\psi\) 有
\[
    \sup_\psi\left|\frac{\|D_e\psi\|^2}{\beta}-
                   \left(\frac32+\frac14\mu_\infty([0,1])\right)\right|
                   \longrightarrow0 .                             \tag{B27}
\]

### 6.3　靠近带色首根的质量

在 \(k=0\) 附近取径向积分。因 \(\omega=|k|+O(|k|^3)\)，径向导数为 \(1+O(|k|^2)\)，\((\sigma-p_i)/|k|^2\) 的球面平均趋于 \(2/3\)，(B24) 在 \(u\uparrow1\) 的密度等价于 \((1-u)^5/(2\pi^2)\)。故
\[
 \mu_\infty([1-h,1])\sim\frac{h^6}{12\pi^2},\qquad
 \int u^s\,d\mu_\infty\sim\frac{60}{\pi^2 s^6}.                    \tag{B28}
\]
这两条先取原格极限。若 \(h=h(a)\downarrow0\) 与格距一起变，只由 (B25) 的一致可积性推出
\[
 \sup_\psi\beta\|\mathbf1_{[1-h,1]}(R) F_e\psi\|^2=o(h^2).         \tag{B29}
\]
例如 \(h=C/\beta\) 时平方范数为 \(o(\beta^{-3})\)。不声称在这个窗口保留六次幂。带色首根 (B7) 在原格物理时间单位下已经很重，(B29) 说的是原磁力向其附近送入多少谱权。它没有给 Gauss 空间中的质量下端。

## 7　正协方差判据，保留或删除全零动量

本节给 (B20) 之外的一个非负检验。固定目标物理形状的**同一个有限格**，空间格点数 \(V_s\)，时间 \(\ell\) 为偶数，\(N=\ell V_s\)。暂以 \(b\) 记可变 Wilson 面参数，在格数不变下从 0 变至本格的实际 \(\beta_*\)。只有末点用原历史。中间积分是有限格恒等式，不对中间值假设连续极限或低温形状定理。

记 \(\mathcal L_j\) 为时隙 \(j,j+1\) 的全部电面实部加两端各半份磁面实部，除以 \(V_s\)。置
\[
 m=E\mathcal L_0,\qquad U_j=\mathcal L_j-m,\qquad
 A=(\partial_b T)/V_s+(6-m)T .
\]
因此 \(A\) 是 \(U_0\) 的一缝插入，实对称，且与所有空间平移交换。以下 \(\Pi_D\) 可取恒等投影、沿纵向整数动量非零的投影、或三维动量向量非零的投影。后两者为
\(I-|H|^{-1}\sum_{g\in H}S_g\)，\(H\) 分别为一条轴或所有空间方向的平移群。令 \(Z_g=\operatorname{Tr}S_g T^\ell\)，\(R_g=Z_g/Z_0\)，\(E_g\) 为平移闭合的原正圆，\(0<R_g\le1\)。后两个投影用
\[
 \begin{split}
 p_D&=\operatorname{Tr}(\Pi_D T^\ell)/Z_0=1-\frac1{|H|}\sum_g R_g,\\
 V_D(s)&=E[U_0U_s]-\frac1{|H|}\sum_g R_g E_g[U_0 U_s]
      =\frac{\operatorname{Tr}\Pi_D T^{s-1}A T^{\ell-s-1} A}{Z_0}.
 \end{split}                                                       \tag{B30}
\]
恒等投影只留第一项。各闭合律使用同一个普通均值 \(m\)。空间平均后可把平移闭合缝放在两读数之外。沿圆的 \(1\le s<\ell\) 均可用，反射给 \(V_D(s)=V_D(\ell-s)\)。

### 7.1　相距固定正比例的两张薄带

取实系数 \(c_j\)，只用整数 \(|j|\le\ell/8\)，\(\sum c_j=1\)。令
\[
  \mathcal V_D(c)=\sum_{j,k}c_j c_k V_D(\ell/2+j+k).
\]
所有间距在 \([\ell/4,3\ell/4]\) 内。取平移与 \(T\) 的共同标准正交基，\(b>0\)，展开得
\[
 \begin{split}
 \mathcal V_D(c)
 &=\sum_{i,l\in D}
 \frac{(\lambda_i\lambda_l)^{\ell/2}}{Z_0\lambda_i\lambda_l}
 |\langle f_i,A f_l\rangle|^2
 \left(\sum_j c_j(\lambda_i/\lambda_l)^j\right)^2\\
 &\ge\sum_{i\in D}\pi_i(\ell)
        \left|\frac{\langle f_i,A f_i\rangle}{\lambda_i}\right|^2 .
 \end{split}                                                       \tag{B31}
\]
故可取只读对径的 \(c_0=1\)，也可最小化这个正二次型。\(A\) 已经减去普通均值，不再把闭合律分别中心化。设 \(r_i=\langle f_i,A f_i\rangle/\lambda_i\)。对任一非零动量投影，
\[
 \partial_b p_D=N\sum_{i\in D}\pi_i(\ell)r_i,\qquad
             |\partial_b\sqrt{p_D}|\le (N/2)\sqrt{\mathcal V_D(c)}.
\]
对恒等投影，取真空概率 \(p_0=1/K_\ell\)。首根简单，
\(\partial_b p_0=N p_0 r_0\)。因 \(\sum\pi_i r_i=0\)，
\(p_0^2r_0^2\le p_0(1-p_0)\mathcal V_I(c)\)。在 \(b=0\) 为秩一的 Haar 核，\(p_0=1,\ p_D=0\)。先从任意正下端积分再趋零，即得
\[
 \boxed{\begin{split}
 \mathcal B_D&=\frac N2\int_0^{\beta_*}\sqrt{\mathcal V_D(c)}\,db,\\
 \arccos K_\ell(\beta_*)^{-1/2}&\le\mathcal B_I,\qquad
 \sum_{i\in D}\rho_i(\beta_*)^\ell\le K_\ell(\beta_*)\,\mathcal B_D^2
                               \quad(D\ne I).
 \end{split}}                                                      \tag{B32}
\]
无需沿参数追踪交叉本征态。式中 \(K_\ell\) 只出现在目标参数。即使中间某个参数处热秩很大，也没有在那一点乘 \(K_\ell\)。

特别在无严格初值且 \(K_\ell\) 趋无穷的层列，普通圆的 \(\mathcal B_I\) 必须达到至少 \(\pi/2-o(1)\)。反向有一个只需普通圆的独立充分条件。取空间立方边长 \(T\)，时间 \(T/2^{19}\)。若在任一固定物理盒 \(\liminf_{\rm orig}\mathcal B_I\le\pi/4\)，则 \(K\le2\)，\(2^{19}=65536\cdot2^3\)。由 [#88 (53)](../../2026-12-13/physical-scale88/CUBIC.md) 的全部纸面输入即得
\(T\Delta_\xi\ge48\sqrt8\)。在 \((1,4,8,32)\) 上也可用 [#116 W5](../physical-weak116/README.md)，令 \(a_0=\sec^2(\liminf_{\rm orig}\mathcal B_I)\)，角须小于 \(\pi/2\)，只要 \(a_0^8(a_0-1)\le2^{-53}\) 即够。这些是充分门槛，不是已验证的上界。

### 7.2　(B32) 可以只读短的磁力相关

下面把取平方根、积分和乘 \(N\) 的损失也付清。将正向电面或磁面各自任选一条面内轴作新时间方向。对每面把 \(z\) 换成
\[
         \widehat z=a_b+B_+(P^{\rm g}_m)+B_-(P^{\rm g}_m)-H(P^{\rm g}_m).
                                                                    \tag{B33}
\]
此处 \(m\) 改指磁力样本数，(B30) 中的中心取替换后的普通均值。对 \(0\le b\le1\)，(B1) 直接给 \(l/k,l'/k\le C\)，故全参数段 \(|\widehat z|\le C(1+\beta_*)^2(m+1)^2\)，(B5) 的误差统一由 \(C(1+\beta_*)^2 q_*^{2m-2}\) 控制，\(q_*=6\beta_* /(4+6\beta_*)\)。这里沿用 (B5) 的外场形式。两张薄带即使各按不同方向替换，沿原时间轴的支撑各至多向外增大 \(m+2\) 格。取 \(m=o(\ell)\) 时彼此不碰。先给定第二个读数的全部边替换第一张，再反过来替换第二张。故在每种闭合下，均值及二阶乘积误差至多
\[
                 C(1+\beta_*)^4(m+1)^2 q_*^{2m-2}.
\]
沿平移缝可先挪到两张带外再作替换。两处空间全平均不随缝搬动改变。给每个面固定平移协变的轴选择即可。

若需要 \(R_g\)，也可用
\[
 \log R_g(b)=N\int_0^b (E_{g,v}\mathcal L_0-E_v\mathcal L_0)\,dv .
\]
替换后将右端截在不大于零，取指数的误差不超过对数误差。给定固定 \(d\ge0\)，可在 \(\sum_j|c_j|\le\ell^d\) 下逐个 \(b\) 选最小值。令
\[
       m=1+\left\lceil
          (20+2d)\log(1/a)/(-\log q_*)\right\rceil .
\]
\(\beta_*=O(\log(1/a))\)，故 \(m=O(\log^2(1/a))\)。用上面的误差，换 \(R_g\) 最多再乘 \(N\beta_*\)，二次型再乘 \(\ell^{2d}\)。估计对允许的 \(c\) 一致，取正部平方根的代价至多误差平方根。最后还乘 \(N\beta_*/2\)，总误差仍 \(o(1)\)。因此 (B32) 的物理检验可用 (B33) 完成。若只愿读磁力与磁力的乘积，可在 (B33) 直接用 \(a_b+H(P^{\rm g}_m)\)，把 \(20+2d\) 改成 \(40+4d\)。用 (B5) 后面的一侧余项估计，多出一个 \(m\) 不妨碍相同精度。这里仍有中心电面标量权 \(l/k\) 以及搬运用的时间键。

两张带都读空间平均时，由共同空间平移不变性，可固定第一张带的空间原点，第二张带只抽一份均匀相对位移。对两处的面类型及各自半权也可按它们的固定系数抽样，乘回权重总和。这是均值恒等式，不改变相减后所需的绝对精度。没有对非普通闭合断言独立的反射正性。正性是在 (B30) 的相减之后由 (B31) 得到的。

### 7.3　接到纵向标记的单尺度 32

这里明确多加 [#114 的同表标记与剩余谱输入](../physical-boundary114/README.md) 和单尺度 32 的外部实表比较（主项目封存的 Scale114.Table.finite_gap，见 [X4](../physical-extend114/README.md) 与 [C35](../physical-cusp114/README.md)，此包不另收 Lean 封箱）。只在那张表的适用分支读以下结论。记 \((t;x,Y,Z)\) 的纵向非零标记热和为 \(P(t;x,Y)\)，三维非零标记热和为 \(M(t;x,Y)\)。对任意固定 \(t>0\)，(B32) 给
\[
 \begin{split}
 P(t;x,Y)&\le \liminf_{\rm 同表}\liminf_{\rm orig}
               K_\ell(\beta_*)\,\mathcal B_{D_x}^2,\\
 M(t;x,Y)&\le \liminf_{\rm 同表}\liminf_{\rm orig}
               K_\ell(\beta_*)\,\mathcal B_{D_{xyz}}^2 .
 \end{split}                                                       \tag{B34}
\]
这里 \(D_x\) 留纵向标记非零，\(D_{xyz}\) 留三维向量非零。先固定有限个有标记的极限副本。共同整数标记使这些副本在足够细格上都过相应有限平移投影，随后按同表提取。因该分支的首指数在固定形状趋零，首根归零不改变它们的极限热权。最后穷尽有限列表即可。若另用未消失的首指数，必须在右端乘回对应的 \(e^{ta_n}\)，并另行证明有该剩余表的接口。不能把被减去的无标记平台当成非零动量副本。

具体固定 \(Z>0,\ Y\ge7Z\)，令 \(\rho=100/121\)，\(a_*=2^{-256}(1-\rho)^{32}\)。在形状 \((\rho Y/6;Y/6,Y/6,Z)\) 用第二行给 \(A(Y/6)\) 一个有限正上端 \(F\)。选整数 \(j\ge0\) 满足 \(j+1>31\log(F/a_*)\)，再取一根**固定有限**纵长 \(x\ge4\cdot6^jY\)。若在这只盒上对某一固定 \(t>0\)，第一行右端至多 \(e^{-32t/Y}\)，则
\[
       Y e_*(x,Y,Z)\ge32 .
\]
确实每一个非零纵向标记副本独自贡献 \(e^{-tE_i}\)。在上游非空族及其余全部输入下，可由所引有限长度版本推出
\(m_G(Z)\ge \min(c_*,32\log 2)/(6^jY)>0\)。两次使用 (B34) 的热权必须保留 \(K_\ell\)，不可只看归一化的投影概率。没有证明这两项协方差上端，也没有用这个标记结论约束全零三动量。

## 8　每只盒只用一条平移缝及纵向位移的选择

### 8.1　正权不必是投影

对占各轴周长比例 \(\theta\) 的平移（原格取趋于该比例的整步），用
\[
          D_\theta=I-\tfrac12(S_\theta+S_\theta^*)\succeq0 .
\]
本征值 \(\delta_\theta(\mathbf m)=1-\cos(2\pi\mathbf m\cdot\theta)\)。由反射及空间平均，(B30) 中的群平均只需一次平移闭合。把 (B31) 中每个 \((i,l)\) 项乘 \(D_\theta\) 在 \(i\) 上的非负本征值即可。\(p_\theta=1-R_\theta\in[0,1)\)，Cauchy 仍给 (B32) 的第二个上端。

还可把末端的 \(K_\ell\) 换成普通纯度倒数 \(X_\ell\ge K_\ell\)。固定格从 \(b=0\) 积分给
\[
 \log X_\ell(\beta_*)=2N\int_0^{\beta_*}
      (E_{\ell,b}\mathcal L_0-E_{2\ell,b}\mathcal L_0)\,db .
\]
右侧也适用 (B33)。沿 (B34) 的同一剩余谱表，定义
\[
 W_\theta(t)=\liminf_{\rm 同表}\liminf_{\rm orig}
                    X_\ell(\beta_*)\,\mathcal B_{D_\theta}^2 .
\]
于是对于该形状上真实的非零标记副本，
\[
      \sum_i\delta_\theta(\mathbf m_i)e^{-tE_i}\le W_\theta(t).
                                                                    \tag{B35}
\]
只需有限个固定标记先过限，平移比例可以是无理数。下文把一根的权乘二时，在同一张剩余表中还须保留反号副本，两次下极限都沿承载这批固定标记副本的同一提取。这样可用两只普通圆和其中短圆的一种平移闭合完成读数，末点也无须测真空本征函数。若已知真空归一热迹，仍可用它代替 \(X_\ell\)。

### 8.2　纵向单缝

在 §7.3 的目标有限 \(x,Y,Z\) 取
\[
 q_0=\max\{2,\lceil16x/(\pi Y)\rceil\},\qquad
 \theta=(1/q_0,0,0),\qquad \delta_0=1-\cos(2\pi/q_0).
\]
只需
\[
 \boxed{\qquad W_\theta(t)\le2\delta_0 e^{-32t/Y}
             \quad\Longrightarrow\quad Y e_*(x,Y,Z)\ge32 .\qquad} \tag{B36}
\]
由 [#110 K42](../physical-cone110/EUCLIDEAN.md)，小于 \(32/Y\) 的任何纵向非零副本满足 \(1\le|m_x|<q_0\)，所以权至少 \(\delta_0\)。空间反射给另一个反号副本，故 (B35) 与低于门槛矛盾。若不调用反射，可删去右端系数 2。对只知 \(1\le|m_x|<q_0\) 的情形，\(\delta_0\) 是**单条纵向缝**能保证的最佳共同权。因为圆周上 \(0,\alpha,\ldots,(q_0-1)\alpha\) 必有两点的短距离至多 \(1/q_0\)，取其标号差即可。选择 \(1/q_0\) 使该界取等。

若另用 [#114 B29–B35](../physical-boundary114/BESSEL.md) 的非空纵向族及相应最低能量结论，则在先固定 \(Y,Z\) 再取 \(x\to\infty\) 的版本，始终取半缝也够。纵标记 \(1,-1\) 的最低能量都趋 \(\gamma(Y,Z)\)。由 (B35)，任取固定各 \(x\) 时的有限 \(t_x>0\)，有
\[
 \limsup_{x\to\infty}\frac{Y}{t_x}
                  \log\frac{4}{W_{(1/2,0,0)}(t_x)}
                 \ \le\ Y\gamma(Y,Z).
\]
因此左侧若超过 \(3994089/125000\)，即可走所引单尺度极限版。不能在有限纵长把标记 1 直接当作全纵向族的最低根。

### 8.3　参考热和的一条例子

在 §7.3 的参考盒也可只取一条斜缝，代价是常数较大。令 \(a_0=2^{1/4}\)，
\(\theta=(a_0,a_0^2,a_0^3)\bmod1\)，\(H=\max |m_i|\ge1\)。若 \(p\) 是最近整数，
\(\sum_{j=1}^3m_j a_0^j-p\) 有非零整数范数，因为 \(x^4-2\) 在有理数上不可约。另三个共轭的模各小于 \(10H\)，所以
\(\|\mathbf m\cdot\theta\|_{\mathbb R/\mathbb Z}\ge(10H)^{-3}\)。
令 \(L\) 是最长空间边，在 \(0<t'<t\) 上由 K42 及 \(\sin\pi r\ge2r\)（\(0\le r\le1/2\)）得
\[
 M(t)\le \frac{10^6}{8}
        \left(\frac{3L}{\pi e(t-t')}\right)^6 W_\theta(t').          \tag{B37}
\]
这里用 \(E_i\ge2\pi H/L\)，最大化 \(H^6 e^{-2\pi(t-t')H/L}\)。故参考盒只需在稍短时刻给出一个有限上端即可。所需的 \(j\) 和纵长仍按 §7.3 计算。上述不同读数可在各自固定形状使用同一原提取，未允许把两张剩余表的好点拼起来。

### 8.4　一个有方向的协方差差值

对一条缝还可不读中途的 \(R_\theta\)。在 (B31) 的同一组实系数下，令 \(V=\mathcal V_I(c)\)，\(C_\theta\) 为平移闭合下各自减去该闭合均值后、用相同系数得到的协方差组合。\(C_\theta\) 本身可有两种符号。写 \(\Delta=E\mathcal L_0-E_\theta\mathcal L_0\)，\(p=1-R_\theta\)。则
\[
 p'=N(1-p)\Delta,\qquad
 \mathcal V_{D_\theta}=V-(1-p)(C_\theta+\Delta^2),\qquad
 (1-p)\Delta^2\le p\,[V-(1-p)C_\theta].                            \tag{B38}
\]
末式用 \(p'^2\le N^2p\mathcal V_{D_\theta}\)。因而 \(\alpha=\arcsin\sqrt p\) 满足
\[
 |\alpha'|\le\frac N2\sqrt{p V+(1-p)(V-C_\theta)}
       \le\frac N2\left(\alpha\sqrt V+\sqrt{(V-C_\theta)_+}\right).
\]
从零参数积分得到一侧上端
\[
 \sqrt{p(\beta_*)}\le
 \frac N2\int_0^{\beta_*}\sqrt{(V-C_\theta)_+(b)}
 \exp\left(\frac N2\int_b^{\beta_*}\sqrt{V(v)}\,dv\right)db .        \tag{B39}
\]
非平凡平移在 \(b>0\) 若有非平凡标记，则 \(p>0\)，由正根和标记分解即得。空族时上式直接成立。这里选有界可测的系数，亦可一直取 \(c_0=1\)。这一版本只向普通协方差**高于**平移闭合协方差的部分收费。只要末端有正错开，沿参数就必须出现这种符号。代价是指数因子。若用 (B33) 代入 (B39)，须在开方前将明确的误差上端加回，或另给指数的一致控制，不能把前文的 \(o(1)\) 直接乘未知指数。(B32) 没有这项代价。

## 9　严格正的四维 Wilson 反查，两种符号都能出现

这里改变原来的各向同性，**只作反查**。可以保持基本 \(SU(2)\)、周期边界、每个面都有严格正耦合、沿第三轴有真实平移、原时间 Gauss 投影和实际的局部磁面。以下三种额外猜想在这类表上不能成立。

* 随着所有正耦合按固定比例同增，\(X\) 或 \(S=X\epsilon\) 必然单调。
* 普通圆与半周期平移闭合圆的作用均值差固定同号。
* 对 (B31) 容许的实系数，(B39) 中 \(V-C_\theta\) 固定同号。

最后一项并不与 (B31) 矛盾。\(V-C_\theta\) 用各自的中心，且没有乘闭合配分比。下面第三个例子确实使用有负号的系数，未断言只取 \(c_0=1\) 时该例也变号。

### 9.1　一张空间方格的准确转移

空间先取有四条边的一张方格，时间周期 \(n\)。四个电面和一个磁面都用参数 \(b>0\)。规不变函数只有绕方格一圈矩阵 \(W\) 的共轭类变量。取 \(z=\operatorname{Re}W\)，以
\(\chi_i=\sin(i\vartheta)/\sin\vartheta,\ i=1,2,\ldots,\ z=\cos\vartheta\)
为 Gauss 正交基。四根边各贡献一次电卷积特征值。去掉逐步共同正标量，设
\[
 K_{ii}=I_i(b)^4,\quad M=e^{bz/2},\quad
 V=M^2,\quad V_{ij}=I_{|i-j|}(b)-I_{i+j}(b).
\]
此处的 \(i\) 等于 §1 的表示标号加一。转移为 \(M K M\)，其一阶导数为 \(M L M\)，
\[
 L_{ii}=2I_i^3(I_{i-1}+I_{i+1}),\qquad
 L_{i,i+1}=L_{i+1,i}=(K_{ii}+K_{i+1,i+1})/4 .
\]
因为乘 \(z\) 的相邻元为 \(1/2\)。写 \(A=K V,\ B=L V\)。置
\[
 \begin{split}
 Z_n&=\operatorname{Tr} A^n,\qquad
 X_n=Z_n^2/Z_{2n},\qquad S_n=X_n(Z_nZ_{3n}/Z_{2n}^2-1),\\
 C_n(s)&=\frac{\operatorname{Tr}B A^{s-1} B A^{n-s-1}}{Z_n}
             -\left(\frac{\operatorname{Tr}B A^{n-1}}{Z_n}\right)^2 .
 \end{split}                                                       \tag{B40}
\]
\(C_n\) 是该方格时隙的四个电面实部与两端各半磁面实部之和的真实协方差。去掉共同标量只给每缝导数增加同一个常数，已在中心化时消掉。以下均是**开区间**，由复算中的整数包络给出。

| \(b\) | \(10^8(X_4-1)\) | \(10^8 S_4\) |
|---|---:|---:|
| 2 | \((45,47)\) | \((22,24)\) |
| 3 | \((400,402)\) | \((200,202)\) |
| 4 | \((468,469)\) | \((234,235)\) |
| 6 | \((309,310)\) | \((154,155)\) |

再取 \(n=8\)，\((c_{-1},c_0,c_1)=(6,1,-6)\)。对
\(D_s=C_8(s)-C_{16}(s)-C_{16}(8-s)\)，有
\[
 \begin{array}{c|c|c}
   b&D_4&10^{15}(72D_2-71D_4)\\\hline
   3 &>0&(-102,-100)\\
   4 &>0&(684,686)
 \end{array}                                                       \tag{B41}
\]
\(72D_2-71D_4\) 正是 \(\sum c_j c_k D_{4+j+k}\)，用 \(D_{8-s}=D_s\)。

### 9.2　从方格回到整只周期盒

在 \(4^3\times n\) 周期格，每张 \(xy\) 平面只选左下角两坐标都为偶数的正向 \(xy\) 面。总共每片 16 张互不共顶点的方格，占满全部顶点。所选磁面和沿它们四条边的电面都用 \(b\)，全部其余面用 \(\eta b\)。第三向平移两格的闭合为 \(\theta\)。读作用导数时，弱面的实部也须乘 \(\eta\)。

先令 \(\eta=0\)。普通圆分成 16 份独立方格圆。半周期闭合把它们两两接成长 \(2n\) 的 8 份圆。因此整盒
\[
 X^{\rm box}_n=X_n^{16},\quad
 S^{\rm box}_n=(X_n+S_n)^{16}-X_n^{16},\qquad
 Z_\theta/Z_{\rm ord}=X_n^{-8}.
\]
前两量按表中 \(2,4,6\) 先升后降，最后一量先降后升。故沿用 §8.4 的差值方向，\(\partial_b\log(Z_\theta/Z_{\rm ord})=-64n\Delta\) 有两种符号。交换闭合下，同一对方格的两次读数来自长圆相差 \(n\) 的位置。因而 \(n=8\) 上 (B39) 的
\[
              V-C_\theta=\frac{16}{64^2}(72D_2-71D_4).
\]
这里的 \(V\) 是 §8.4 的普通协方差组合。以上两种变号用的是同一个耦合族。

现在取具体的 \(\eta=10^{-32}\)。上述严格不等式保留。事实上 \(n\le16,\ b\le6\)，略去面价中无场常数，任一闭合的对数权变化至多 \(4\cdot10^4\eta\)，归一密度比距 1 至多 \(10^5\eta\)。各时隙均值读数的模至多 6，读数变化至多 \(6\eta\)。所以各中心协方差变化小于 \(10^8\eta\)，乘 \((\sum|c_j|)^2=169\)，两份相减的变化仍小于 \(10^{11}\eta\)。这比 (B41) 乘 \(16/64^2\) 后的两端余量小。各个对数迹比用同一 \(4\cdot10^4\eta\) 和系数绝对值和即够，(B40) 表内相邻比较也不变。这个例子有严格正的横向耦合，但没有原运行的统一各向同性，不能当作原四维表的反例。

### 9.3　尾项和整数复算为何足够

(B40)–(B41) 采用非负矩阵逐项算上下界。令 \(J=36,\ S=10^{78}\)，将
\[
       I_i(b)=\sum_{r\ge0}\frac{(b/2)^{2r+i}}{r!(r+i)!}
\]
截在 \(r=85\)，乘 \(S\) 向下取整给下端分子，分子加二给上端。对 \(b\le6\)，所丢尾和至多 \(2\cdot3^{172}/(86!)^2<1/S\)。\(V_{ij}>0\) 由相差二的 Bessel 递推逐项得出。故矩阵元都可向外取整。截矩阵时先算 \(A_{ij},B_{ij}\) 的**完整**元，特别 \(B_{J,j}\) 还读 \(V_{J+1,j}\)。

令 \(d\) 为 \(I_0\) 上端的向上取整，所有 \(I_i\le d\)，且 \(V\) 行和至多 \(e^b<3^b\)。两种矩阵行和都至多 \(W_0=5\cdot3^b d^4\)。又
\(\sum_{i\ge J} I_i\le 4\cdot3^J/J!\)，由 \(I_i\le3^i e^{9/(i+1)}/i!\) 和几何和得。故每种矩阵所有 \(i>J\) 的行和合计至多 \(5\cdot3^b(4\cdot3^J/J!)^4\)。在积迹中选一个越界位置，再沿其余 \(n-1\) 个位置逐行求和，任何长度 \(n\) 的词所丢部分至多
\[
             n W_0^{n-1}\,5\cdot 3^b(4\cdot 3^J/J!)^4 .
\]
复算在每个上端加这一项。矩阵乘法按同一整数精度上下取整，最后除法和小量相减用有理数完成。特别 (B41) 的符号不依赖浮点相消。

## 10　真磁面弱耦合下，三个时间位置能消去哪一项

在 §9.1 的单方格柱上还可解析地区分两种费用。四个电面与一个磁面的参数始终相同。令
\[
       r=3-2\sqrt2,\qquad s=r^2,\qquad
       c^\#_{-1}=c^\#_1=-1/32,\quad c^\#_0=17/16 .
\]
对任意固定偶数 \(n\ge8\)，使用单方格时隙的面实部总和，(B31) 的恒等投影版本有
\[
 \boxed{\begin{split}
  b^2\mathcal V_I(c_0=1)
      &\longrightarrow
      \frac{(1-s)^2 s^{n/2-1}(3+s^n)}{4(1-s^n)^2}>0,\\
  \mathcal V_I(c^\#)&=O_n(b^{-4}),\\
  \int_b^{2b}\sqrt{\mathcal V_I(c^\#)}\,dv&\asymp_n b^{-1}.
 \end{split}}                                                      \tag{B42}
\]
积分行的内部参数是 \(v\)。所以对径一处的平方根积分在弱耦合端按对数发散，三个位置组合后的同一上端在该端可积。全部系数与 \(n,b\) 无关。这是原群、原电核和一个真实磁面的计算，没有把原电核换成热核。还会得到对一切充分大 \(b\) 及全部整数 \(n\ge2\)，同时有
\[
              X_n(b)>X_n(2b),\qquad S_n(b)>S_n(2b).                \tag{B43}
\]

### 10.1　径向核的展开

从 §9 的类函数基乘以径向 Haar 密度的平方根，得到 \((0,\pi)\) 上的正弦基。选共同标量使
\[
 T_b=M_b K_b M_b,\quad M_b(\vartheta)=e^{-b(1-\cos\vartheta)/2},
       \qquad K_b(j)=(I_j(b)/I_1(b))^4,\quad j\ge1 .
\]
变换 \(x=\sqrt b\,\vartheta\)，含 \(L^2\) 等距因子，延零到半轴，记共轭后的算子为 \(\bar T_b\)。半轴与整轴奇函数等距识别。写 \(p=-i\partial_x\)，偶 Fourier 乘子均限于奇函数。令 \(M=e^{-x^2/4}\)，有 Hilbert–Schmidt 范数下的展开
\[
 \begin{split}
 \bar T_b &=G+b^{-1}G_1+O(b^{-2}),\qquad G=M e^{-2p^2}M,\\
 G_1&=(x^4G+Gx^4)/48+
            M e^{-2p^2}(p^4-6p^2+12)M/6,\\
 b\,\overline{\partial_b T_b}
     &=-\tfrac14(x^2G+Gx^2)+M(2p^2)e^{-2p^2}M+O(b^{-1})
        =\tfrac12[\mathcal D,G]+O(b^{-1}),\qquad
          \mathcal D=x\partial_x+\tfrac12 .                       \tag{B44}
 \end{split}
\]
第三行是**先在原坐标求导**，再作同一个等距变换。若直接对第一行的缩放算子求导，就漏掉这项交换子。

核对余项。以 \(y=j/\sqrt b\)，用 \(I_j\) 的余弦积分，等距缩放后把 \(e^{-b(1-\cos\vartheta)}\) 在原点展开，
\[
 e^{-b}\sqrt{2\pi b} I_j(b)
  =e^{-y^2/2}\left(1+\frac{y^4-6y^2+3}{24b}\right)+O(b^{-2}).
\]
右端的绝对误差对 \(j\) 一致。确实在 \(|x|\le b^{1/10}\) 余项由 \(C b^{-2}(x^6+x^8)e^{-c x^2}\) 控制，外部用 \(1-\cos\vartheta\ge 2\vartheta^2/\pi^2\)。同一估计用于 \(M_b\) 的展开，任意固定多项式权下成立。在 \(j=1\) 分母的修正为 \(-3/(8b)\)。相除取四次幂即得 \(G_1\) 的 Fourier 项。对电核的导数，在原积分中插入 \(-b(1-\cos\vartheta)\)，得
\(b\,\partial_b(I_j/I_1)=(y^2/2)e^{-y^2/2}+O(b^{-1})\)，同样一致。

将这些绝对误差求和时，记 \(a_j=I_j/I_1\)，有 \(0<a_j\le1,\ \sum a_j=O(\sqrt b)\)，后一式由 \(e^b=I_0+2\sum_{j\ge1}I_j\) 得。四次幂差保留三次幂因子，导数项也保留可和的幂或高斯因子，故乘 \(1/\sqrt b\) 求和后的误差仍为所写量级。两端乘 \(M_b\) 后，缩放正弦的 \(L^2\) 范数一致有界。对各个高斯乘多项式的主项，正弦求和转成整轴的差核，即自由 Fourier 核在 \(x-y\) 与 \(x+y\) 的差，再加 \(2\pi\sqrt b\) 周期像。此式可由周期化高斯直接取 Fourier 系数。两端乘高斯后，非零周期像在 Hilbert–Schmidt 范数中指数小，因 \(x,y\) 同在 \([0,\pi\sqrt b/4]\) 时像距为 \(\gtrsim\sqrt b\)，其余区域至少一端有高斯尾。最后整轴 \(G\) 的核为
\[
       (8\pi)^{-1/2}\exp[-3(x^2+y^2)/8+xy/4].
\]
对该核直接求导验证 (B44) 的交换子。

### 10.2　先去掉换基造成的速度

用参数 \(\alpha\) 的 Hermite 函数，基态正比于 \(e^{-\alpha x^2/2}\)。整轴 \(G\) 的参数为 \(1/\sqrt2\)，特征值依次为 \(\lambda_k=\lambda_0 r^k\)。可把生成函数
\(\exp(-\alpha y^2/2+2\sqrt\alpha\,y z-z^2)\) 代入整轴核积分，所得为同一生成函数的 \(z\mapsto rz\) 乘常数。保留 \(k=1,3,5,\ldots\)。本段 \(\lambda_0\) 只表示整轴最低 Hermite 态的根，单方格的 Gauss 首根为奇部第一根。

\(\mathcal D\) 在此基中只接通 \(k,k+2\)，元的绝对值是 \(\sqrt{(k+1)(k+2)}/2\)。由 (B44)，缩放后的一缝导数乘 \(b\) 的首项 \(H=[\mathcal D,G]/2\) 没有对角元。减热均值时，\(\operatorname{Tr}HG^{n-1}=0\)，故中心化后的 \(b A\) 仍为 \(H+O_n(b^{-1})\)。把它代入 (B31)，两种次序的相邻奇根贡献相同，总和为
\[
       (1-s)^2 s^{n/2-1}
       \frac{\sum_{j\ge0}(2j+2)(2j+3)s^{nj}}{8\sum_{j\ge0}s^{nj}} ,
\]
即 (B42) 第一行。

另一方面，
\(\sum c^\#_j u^j=(34-u-u^{-1})/32\)，恰在 \(s,1/s\) 为零。为保住平方误差，取 \(h=\lfloor(n/2-1)/2\rfloor\)，\(e=n/2-1-2h\)，令
\[
        D_b=\sum_{j=-1}^1 c^\#_j T_b^{h+j}(bA)T_b^{h-j}.
\]
(B31) 乘 \(b^2 Z_n\) 后恰为 \(\operatorname{Tr}T_b^e D_b T_b^e D_b^*\)，此处 \(Z_n=\operatorname{Tr}T_b^n\) 用本节归一。\(h\ge1\)，没有逆幂。按 (B44) 缩放后，\(D_b\) 的首项严格为零，Hilbert–Schmidt 范数为 \(O_n(b^{-1})\)，得第二行。这说明用正协方差控制真实热权导数时，完全可以先消掉一部分非对角元。它们会改变正上端但不进入本征值的一阶导数。

### 10.3　首个非零的热权变化

对奇编号 \(k\)，(B44) 的一阶修正除以 \(\lambda_k\) 为
\[
 \kappa_k=\frac5{64}(2k^2+2k+1)-\frac{k+1/2}{2\sqrt2}+2 .
\]
核对方法如下。设 \(J=e^{-p^2}M\)，则 \(G=J^*J\)。归一化的 \(J h_k/\sqrt{\lambda_k}\) 在 Fourier 坐标是 \(JJ^*\) 的相同编号 Hermite 态，该核正比于
\(\exp[-3(p^2+q^2)/2+pq]\)，参数 \(2\sqrt2\)。在参数 \(\alpha\) 下二、四矩分别为 \((k+1/2)/\alpha,\ 3(2k^2+2k+1)/(4\alpha^2)\)，用 Hermite 三项递推即得。分别取两个参数代入 \(G_1\)。特别
\[
 \kappa_{2j+1}-\kappa_1
     =\tfrac58 j^2+(\tfrac{15}{16}-1/\sqrt2)j =:d_j>0
                                                       \quad(j\ge1).
\]
记 \(\bar d(y)=(1-y)\sum_{j\ge0}d_j y^j\)，其各次正幂系数为正。由 (B44) 展开积迹，对每个固定 \(n\ge2\) 有
\[
 \log\frac{\operatorname{Tr}T_b^n}{\|T_b\|^n}
       =-\log(1-s^n)+\frac n b\,\bar d(s^n)+O_n(b^{-2}).             \tag{B45}
\]
这里只展开积迹和隔离首根。迹中任取两因子用 Hilbert–Schmidt 估计即可控制误差，不对一列高根逐根交换一阶展开。(B45) 在 \(b,2b\) 给出真空概率所成角度的变化量 \(\asymp_n b^{-1}\)，用 (B32) 的微分不等式在这段积分，给 (B42) 第三行的反向下端。

令 \(y=s^n\)。\(\log X_n\) 的 \(b^{-1}\) 系数为 \(2n[\bar d(y)-\bar d(y^2)]>0\)，而 \(\log(Z_nZ_{3n}/Z_{2n}^2)\) 的系数为 \(n[\bar d(y)+3\bar d(y^3)-4\bar d(y^2)]>0\)，因为 \(\bar d(y^2)\le y\bar d(y)\) 且 \(4y<1\)。这证明每个固定 \(n\) 的 (B43)。

**统一到任意时间长度。** 记单方格归零转移的第二根为 \(s_b\)，由前两根的隔离与 (B44)，
\(s_b=s[1+d_1/b+O(b^{-2})]\)。从归零转移扣去前两根及相应谱投影，余部记 \(L_b\)，均在缩放后的半轴上比较。有 \(\|L_b\|,\|L_{2b}\|\le c s_b\)，某个固定 \(c<1\)，且 \(\|L_b-L_{2b}\|_{\rm HS}\le C/b\)。确实两个有限秩投影在各自隔离圆周上用预解式之差即可，第三根极限为 \(s^2\)。于是
\[
 |\operatorname{Tr}(L_b^n-L_{2b}^n)|\le (C n/b)(c s_b)^{n-2},\qquad
 s_b^n-s_{2b}^n\ge (c'/b)s_b^n .
\]
第一式将幂差逐项拆开，另留一个因子用一致 Hilbert–Schmidt 上端。故充分大 \(n\) 时，归零热和的变化为
\((s_b^n-s_{2b}^n)(1+O(nc^{n-2}))\)。在 \(2n,3n\) 上的变化至多是该主量的 \(O(s_b^n)\) 倍，用幂差分解即得。三个归零热和都为 \(1+O(s_b^n)\)，而 (B40) 的 \(X,S\) 作为这三个量的函数，在 \((1,1,1)\) 处对第一变量的导数分别为 2 和 1。故 (B43) 对所有足够大 \(n\) 一致，其余有限项已证。这个弱耦合结论仍只在方格柱上使用，不把它移到各向同性四维周期盒。

### 10.4　九个位置达到所有这种组合的最佳首项

有一个更精确的最小化结论。固定偶数 \(n\ge32\)，仍只用 (B31) 的 \(|j|\le n/8\)，不限制系数大小。取 Laurent 多项式
\[
  P_*(u)=
   \left(\frac{34-u-u^{-1}}{32}\right)^2
   \frac{1154-u-u^{-1}}{1152}\,
   \frac{39202-u-u^{-1}}{39200}=\sum_{j=-4}^4 c_j^*u^j .
\]
常数分别为 \(s^i+s^{-i}\)，\(i=1,2,3\)，且 \(P_*(1)=1\)。令 \(\nu_n(j)=(1-s^n)s^{nj}\)，\(j=0,1,\ldots\)，则
\[
 \boxed{\quad
  \lim_{b\to\infty} b^4\inf_{\sum c_j=1}\mathcal V_I(c)
    =\lim_{b\to\infty} b^4\mathcal V_I(c^*)
    =\operatorname{Var}_{\nu_n}(d_j)>0 .\quad}                    \tag{B46}
\]
也就是说，这九个位置把主项一直减到各热根自身的速度方差。这里的 \(s\) 是单方格真磁面弱耦合的频率比，原四维格不能直接沿用这些数值。

证明。写 \(\varepsilon=1/b\)，用 (B44) 的同一定标。原坐标导数有下一项
\[
 b\,\overline{\partial_b T_b}
    =H+\varepsilon H_1+O_{\rm HS}(\varepsilon^2),\qquad
 H_1=\tfrac12[\mathcal D,G_1]-G_1 .
\]
为避免对大 \(O\) 求导，先按 §10.1 对插入 \(-b(1-\cos\vartheta)\) 的余弦积分保留到 \(\varepsilon\) 项。该因子在缩放后为
\(-x^2/2+\varepsilon x^4/24+O(\varepsilon^2 |x|^6)\)，余项仍由多项式乘高斯控制，电核相乘时有三次幂因子可和，故存在这样的 Hilbert–Schmidt 展开。再对半轴内部紧支光滑测试作弱微分，
\[
       b\partial_b\bar T_b
          = b\,\overline{\partial_b T_b}-[\mathcal D,\bar T_b]/2 .
\]
从 \(b\) 到无穷按 \(dv/v\) 积分，比较 (B44) 的 \(\varepsilon\) 项即得 \(H_1\)。交换子在此先将导数转给测试，所涉及的极限核均为多项式乘高斯。

在奇 Hermite 基中 \(G_1\) 只接通下标差至多 4 的元。第一项由乘 \(x^4\) 可见，第二项用 §10.3 的另一套 Hermite 基，两侧由同一个 \(J\) 连接。故 \(H_1\) 的下标差至多 6。令
\[
       K_{kl}=(G_1)_{kl}/(\lambda_l-\lambda_k)\quad(k\ne l),
       \qquad K_{kk}=0 .
\]
以下只算一阶系数，逐元均为有限和，不主张 \(K\) 有界。形式上左乘 \(I-\varepsilon K\)，右乘 \(I+\varepsilon K\)，将 \(\bar T_b\) 的一阶项化为对角 \(G_{\rm d}=\operatorname{diag}(\lambda_k\kappa_k)\)。同一变换把未中心化的一阶导数项化为
\[
 H_1+[H,K]=-G_1+\tfrac12[\mathcal D,G_{\rm d}]
                          +\tfrac12[[\mathcal D,K],G] .
\]
因此该项的对角为 \(-\lambda_k\kappa_k\)，其余仍只在下标差至多 6。中心化后对角变成 \(\lambda_k(\bar\kappa-\kappa_k)\)，其中 \(\bar\kappa=\kappa_1+\bar d(s^n)\)。也可先展开
\(\operatorname{Tr}(b\,\overline{\partial_b T_b})\bar T_b^{n-1}\)，交换子部分的迹恰好抵消。各迹在这一基中以几何权乘多项式绝对可和。

将 §10.2 的 \(D_b\) 中 \(c^\#\) 换成 \(c^*\)，其零阶系数已为零，故做上述形式共轭不改变一阶系数。一阶非对角导数元乘 \(P_*(\lambda_k/\lambda_l)\)，由于下标差为 2、4 或 6，全部消失。来自零阶导数元的比值漂移只涉及下标差 2，\(P_*\) 在 \(s,1/s\) 的**二重零点**也将其消掉。剩下的一阶系数为
\[
        \operatorname{diag}\big(\lambda_k^{2h+1}
                              (\bar\kappa-\kappa_k)\big).
\]
有限幂积本身有 Hilbert–Schmidt 一阶展开，故逐元计算已确定整项。用 §10.2 的平方迹及 \(4h+2+2e=n\) 得 (B46) 的第二个等号。对任何其他系数，用 (B31) 只保留前有限个隔离根的对角。每一根的一阶本征向量修正正是上面的 \(K\) 对应列，亦可直接对本征方程求一阶差。于是下极限至少为对应的有限个中心平方项之和。再穷尽这些编号，即得第一个等号。

## 11　原四维表上可消去哪些非对角项

这里回到各向同性的原有限格。上一节的频率与多项式不作输入。(B31) 另有一个在固定物理前缀上适用的精确刻画。它将要求四分之一圆上端**有限**和要求对角附近的费用**小**分开。

令 \(D\) 为 §7 或 §8 的任一正平移权，记其共同基中的本征值为 \(d_i\)。定义有限对称正测度
\[
  \nu_b=\sum_{i,l}
       d_i\frac{(\lambda_i\lambda_l)^{\ell/2}}{Z_0\lambda_i\lambda_l}
       |\langle f_i,A f_l\rangle|^2\,
            \delta_{\ell\log(\lambda_i/\lambda_l)} .
\]
对称性因 \(A\) 与平移交换，在非零元上 \(d_i=d_l\)。频率变量 \(v\) 是乘了本盒时间长度的能量差。对 \(b>0\)，
\[
  V_D(\ell/2+j)=\int\cosh(jv/\ell)\,d\nu_b,\qquad
  \mathcal V_D(c)=\int\left|\sum_j c_j e^{jv/\ell}\right|^2 d\nu_b.
\]
令
\[
 \mathcal U=\frac N2\int_0^{\beta_*}
      \sqrt{V_D(\ell/2+\lfloor\ell/4\rfloor)}\,db,\qquad
 \mathcal N_\delta=\frac N2\int_0^{\beta_*}
                      \sqrt{\nu_b([-\delta,\delta])}\,db .
\]
\(\mathcal N_\delta\) 包含任意接近的两根，不能预先只留严格相等的根。

取 \(L\ge1\)。令 \(\mathcal B^{(L)}\) 为 §7 中 \(\sum c_j=1,\ \sum|c_j|\le L\) 的最小积分，甚至可要求用一套系数走完整个 \(b\) 区间。对每个固定 \(\delta,\epsilon>0\)，有有限 \(L_{\delta,\epsilon}\) 使充分细格上
\[
 \begin{split}
  (1-L\delta e^{\delta/8}/8)_+\,\mathcal N_\delta
       &\le \mathcal B^{(L)}\qquad(L\ge1),\\
  \mathcal B^{(L_{\delta,\epsilon})}
       &\le \mathcal N_\delta+\epsilon\,\mathcal U .
 \end{split}                                                       \tag{B47}
\]
上端只需有限个预定比例的时间位置，与 \(b\)、空间体积、动量选择和热谱细节无关。若 \(\limsup_{\rm orig}\mathcal U<\infty\)，便有
\[
 \lim_{L\to\infty}\limsup_{\rm orig}\mathcal B^{(L)}
       =\lim_{\delta\downarrow0}\limsup_{\rm orig}\mathcal N_\delta .
                                                                    \tag{B48}
\]
两处都改用下极限也成立，允许在每个 \(b\) 另选系数也不改变这两个极限。若不知 \(\mathcal U\) 的上端，(B47) 仍成立，例如可以先对三项同除 \(1+\mathcal U\) 再用 (B48)。在 (B34)–(B36) 中按每个固定物理形状先取原限序时，末点的热迹或 \(X_\ell\) 另按原表保留。

证明。下端只用 \(|j|\le\ell/8\) 及指数函数的中值定理。上端令 \(w(v)=\sqrt{\cosh(v/5)}\)，取连续函数 \(0\le f\le1\)，\(f(0)=1\)，在 \([-\delta,\delta]\) 外为零。存在有限和
\(P(v)=\sum_{a}p_a e^{a v}\)，\(a\) 可取 \((-1/12,1/12)\) 内的有理数，满足
\[
        P(0)=1,\qquad \sup_{\mathbb R}|P-f|/w<\epsilon/2 .
\]
确实 \(e^{a v}/w(v)\) 的实线性张成在 \(C_0(\mathbb R)\) 中稠密。否则有非零有限实符号测度消灭该张成。将它除以 \(w\) 的双边 Laplace 变换在 \(|\operatorname{Re}z|<1/10\) 解析，在指定有理点为零，故也在虚轴恒零。有限测度 Fourier 唯一性给矛盾。先逼近 \(f/w\)，再把零点误差加回常数项即可。也可对 \(v,-v\) 平均。

以最接近 \(a\ell\) 的整数 \(j_a\) 代替位置，\(\sum|p_a|\) 不变或因合并减小。因
\(\sup |v|e^{|v|/11}/w(v)<\infty\)，充分细格时总的加权误差小于 \(\epsilon\)。当 \(\ell\ge20\) 时，
\(\int w^2 d\nu_b\le V_D(\ell/2+\lfloor\ell/4\rfloor)\)。
在 \(L^2(\nu_b)\) 用三角不等式再积分就得到第二行。先对固定 \(L\) 让 \(\delta\downarrow0\) 得一侧，再让 \(L\) 足够大覆盖各个 \(L_{\delta,\epsilon}\) 即得另一侧。原顺序下每套系数都是固定有限的，(B33) 的截断仍足够。这个论证没有断言 \(L_{\delta,\epsilon}\) 随精度有小的增长率，也没有证明四分之一圆的真上端。

## 12　反查、范围和复算

* 在圆群 \(U(1)\)，伴随作用恒为 1，(B7) 的单点带色收缩步骤失效。对三色 Maxwell 的非零动量振子，也不能给时间柱硬加这一项阻尼。方盒 \(x=Y\) 的最低纯纵模为 \(2\pi/Y\)，\(Y E=2\pi\)。固定 \(Y,Z\) 再送纵长 \(x\to\infty\) 时，零旁观动量的纵模为 \(2\pi/x\)，\(Y E\to0\)。二者都不触发单尺度 32。紧圆在采用相应 Maxwell 极限的非零动量通道上作此核对，平坦角与通量另计，参见 [#106 CONTROLS](../../2026-12-14/physical-neutral106/CONTROLS.md)。不能把 (B24) 的固定模板高斯极限延长到物理时距。
* 固定形状的共形热表可以有 \(X\) 有界而 \(d=\log(K_1/K_2)\) 不消失。沿物理比例的导数甚至能为零。这正是 (B20) 要保留初值和第二笔费用、(B32) 若从零开始必须实际走完同一格的原因。没有由此排除 Banks–Zaks 共形窗或热边界的 \(\mathcal N=4\) 对照。另在有限 \(Z=Z_c\) 的三维 Ising 临界情形，先保持临界周期，再伸两根空间边，不能用所有边同比放大的普通估计替代。本文也没有对这种情形断言正隙。
* (B5)、(B10)–(B12)、(B14)–(B18)、(B30)–(B33)、(B38)–(B39)、(B47) 的有限格计算和 (B41) 的反查彼此可分开使用。(B23)–(B29) 另用原固定模板和热迹输入。未对原运行证明 (B20) 的两个所需上端、(B32) 的阈值、(B36) 的纵向条件或 (B48) 的有限性。也未从有限格条件热浴或局部非零荷首根推出 Gauss 谱的四维质量隙。
* 复算在本目录执行下式，只需 Python 标准库。

~~~sh
python3 -I -B check.py
~~~

本版共 4,393 项断言，检查非交换时间搬运、两段导数与六臂混合 Hessian、径向核及伴随平均、单方格的普通与带色转移、短圆通量系数、投影协方差、各自中心化的平移闭合比较和时间多项式、Fourier 首矩、单缝选择及弱耦合趋势。九位置组合还以有理数在二次域中核对零点，并用另一组几何谱在一阶展开中逐项复算。(B40)–(B41) 使用有理区间和无穷尾界。小矩阵与积分的浮点复核只检验公式，原历史的冷端费用没有用有限数值代替。

