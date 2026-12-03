# 二元 Wilson 格上，磁倾斜传递序号判据的临界尺度

沿用[原热圆的序号检验](../rank-shift/RANK.md)和[近纯电算例](../rank-shift/ELECTRIC.md)的两次极限。这里改用有限群 \(\mathbb Z_2\)，保留三维周期空间的全部链接、空间磁面、时间电面与 Gauss 投影。这个例子检验从排序概率比较能推出什么。它不对 \(SU(2)\) 的磁响应作反向推断。

设 \(N=P/a\) 为偶数，\(N\ge4\)，\(V=N^3\)。每个固定 \(P\) 先取 \(N\to\infty\)，再令 \(P\to\infty\)。取
\[
 \beta_t=\kappa/a,\quad \kappa>0,\qquad
 \beta_s=u=\sqrt{A(P)/3}\,N^{-5/2},\qquad A=3VN^2u^2 .
\]
每个固定 P 上 \(A\) 有限，外极限允许它任意增长。将 N 步物理热态的本征概率按非增序计重，写作 \(p_i^u\)，越过维数补零。对固定物理 \(E>0\) 和整数 \(M=M(P)\ge2\)，令
\[
 \epsilon^u_{M,E}=\sum_{i:p_i^u>0}p_i^u
                         {\bf1}\{e^{PE}p^u_{Mi}\ge p_i^u\}.
\]
下列各式均沿上述次序成立。

* 纯电端 \(\lim_a\epsilon^0_{M,E}=1/M\)。
* 若 \(A=\alpha\log P,\ \alpha>0,\ M=\lceil P^b\rceil,\ b>0\)，则
\[
 \boxed{\displaystyle
 \lim_P\lim_a\epsilon^u_{M,E}=
 \begin{cases}
 0,&\alpha<2b,\\
 1/2,&\alpha=2b,\\
 1,&\alpha>2b.
 \end{cases}}                                                       \tag{1}
\]
* 若 \(A/\log P\to\infty\)，则每个固定多项式上端内的 M 都给 \(\lim_P\lim_a\epsilon^u_{M,E}=1\)。即使 \(A\) 增长快于 \(P^2\)，这一结论仍成立。
* 对每个固定 P 和 \(r>1\)，同序概率比较矩与配分函数上端的对数之差趋零。优化 r 后，对 (1) 的衰减一侧连幂指数也取到。

## 1　物理空间与逐序号比较

每根空间链接取 \(\sigma_e=\pm1\)，参考律为均匀乘积。顶点号 g 的作用为 \(\sigma_{xy}\mapsto g_x\sigma_{xy}g_y\)。图连通，稳定子正好是两个常号，全部轨道大小 \(2^{V-1}\)。物理空间是轨道上的函数空间，维数为
\[
                          D=2^{3V-(V-1)}=2^{2V+1}.
\]
将单根时间电核除以 \(\cosh\beta_t\)，在均匀两点参考律上，该核为 \(1+\sigma\sigma'\tanh\beta_t\)。积分时间链接相当于在端片对所有顶点号求平均，得到 Gauss 投影。空间边电卷积乘积与这个投影对易。单边的两个本征值为 \(1,\tanh\beta_t\)，故在物理空间有
\[
       d_N I\preceq T_0\preceq I,\qquad d_N=(\tanh\beta_t)^{3V}.
\]
每个正向空间基本面只计一次，置
\[
 Y(\sigma)=\sum_{f}\prod_{e\in\partial f}\sigma_e,\qquad
 T_u=e^{uY/2}T_0e^{uY/2},\qquad Z(u)=\operatorname{Tr}T_u^N .
\]
磁面函数规范不变。对称分摊至两片后，周期迹恰为原各向异性 Wilson 积分除掉共同电核常数。任意另加的作用常数只给对数配分的仿射项，在下面的配分比中消去。

令 \(y_1\ge\cdots\ge y_D\) 为轨道上的 Y 值，每个轨道计一次。由 \(d_Ne^{uY}\preceq T_u\preceq e^{uY}\) 及极小极大原理，按序号比较本征值，再对各标量取 N 次方，得到
\[
 \begin{aligned}
 \rho_N&=-N\log d_N=O(N^4 e^{-2\kappa N/P})\longrightarrow0,\\
 -\rho_N&\le\log Z(u)-\log\sum_{i=1}^D e^{Nuy_i}\le0,\\
 q_i^u&=\frac{e^{Nuy_i}}{\sum_j e^{Nuy_j}},\qquad
                  \big|\log(p_i^u/q_i^u)\big|\le \rho_N.             \tag{2}
 \end{aligned}
\]
这里没有对不对易算子直接取 N 次方比较。两张表只按大小序号配对，可以有不同的本征向量。特别地，\(q_i^0=1/D\)，当 \(2\rho_N<PE\) 时，纯电端只要 \(Mi\le D\) 就触发。触发质量夹在 \(e^{\pm\rho_N}\lfloor D/M\rfloor/D\) 两端，遂得纯电极限。

## 2　真实空间面的高斯极限与倾斜代价

写 \(z_i=y_i/\sqrt{3V},\ h=\sqrt A=Nu\sqrt{3V}\)，\(G_N\) 表示在 D 个序号上均匀选取的 \(z_i\)。轨道大小相同，可用独立公平的空间链接计算 \(G_N\) 的律。每个面号均值为零，任意两不同面号的乘积仍有只出现一次的边，故方差恰为 \(3V\) 除以 \(3V\)，即一。

以共边相邻定义面依赖图，最大度至多 12。一组面若分裂成两个互不共边的子组，其联合累积量为零，因为联合矩母函数分解，取对数后没有跨组混合项。每个固定 r 阶联合累积量由有限个有界矩的乘积控制。按一棵标号生成树依次选面，允许重复，连通的有序 r 元组只有 \(O_r(V)\) 个。因此
\[
                   \operatorname{cum}_r(G_N)=O_r(V^{1-r/2})
                             \quad(r\ge3).
\]
逐阶矩于是趋向标准正态的矩。另改变一个链接号至多改变 Y 的 8，逐边揭示的条件鞅及区间指数界给
\[
       \mathbb E e^{sG_N}\le
       \exp\!\left(\frac{3V\cdot 8^2s^2}{8\cdot3V}\right)=e^{8s^2}.
\]
对每个固定 s，该上端在 \(\pm2|s|\) 也成立，可一致截断指数级数或作一致可积收敛。于是
\[
 G_N\ \Longrightarrow\ \mathcal N(0,1),\quad
 \psi_N(s)=\log\mathbb E e^{sG_N}\to s^2/2,\quad
 \mathcal L_{i\sim p^u}(z_i)\ \Longrightarrow\ \mathcal N(h,1).        \tag{3}
\]
末项先由 \(q_i^u=D^{-1}e^{hz_i-\psi_N(h)}\) 作指数倾斜，再用 (2)。此处对每个 P 固定 h，未交换两次极限。

由 (2) 同时比较 \(u,0,ru\)，得
\[
 \begin{aligned}
 \log\sum_i\frac{(p_i^u)^r}{(p_i^0)^{r-1}}
       &=\psi_N(rh)-r\psi_N(h)+O_r(\rho_N),\\
 \log\frac{Z(ru)Z(0)^{r-1}}{Z(u)^r}
       &=\psi_N(rh)-r\psi_N(h)+O_r(\rho_N).
 \end{aligned}                                                       \tag{4}
\]
故两量的对数在内极限中都等于 \(r(r-1)A/2\)，原量之比趋一。相对熵也满足 \(\sum_i p_i^u\log(p_i^u/p_i^0)\to A/2\)，因为倾斜后的 \(z_i\) 均值趋 h。这里的取等是在固定 P 的细化极限上取得。

## 3　简并块的边界与精确分位公式

记 \(\phi,\bar\Phi\) 为标准正态密度和上尾。设 \(A>0\)，写 \(d=PE/h\)。先证明每个固定 P 的精确式
\[
 \boxed{\displaystyle
 \lim_a\epsilon^u_{M,E}=\bar\Phi(z_*-h),\qquad
       \frac{\bar\Phi(z_*-d)}{\bar\Phi(z_*)}=M.}                      \tag{5}
\]
令 \(H_N^\ge(z)=D^{-1}\#\{i:z_i\ge z\}\)，\(H_N^>(z)\) 同样取严格大于。正态分布连续，故由 (3)，这两个经验上尾均一致趋于 \(\bar\Phi\)。可先在两尾取小，再将中间分为有限个正态质量很小的区间，用单调性夹住。记两项最大一致误差为 \(\delta_N\)。任意等值块首尾满足
\[
 H_N^>(z_i)<i/D\le H_N^\ge(z_i),\qquad
                 |i/D-\bar\Phi(z_i)|\le\delta_N .
\]
特别地，每块占整个序号表的比例至多 \(2\delta_N\)。这没有要求 \(\delta_N\) 比 \(1/D\) 更小。

在有限格上，若 \(Mi\le D\)，由 (2)
\[
       \left|\log(p_i^u/p_{Mi}^u)-h(z_i-z_{Mi})\right|\le2\rho_N .
\]
若 \(Mi>D\)，直接判为不触发。令 \(b_N=2\rho_N/h\)。以下两边对超出 D 的序号都自动为假，且保留了等号，
\[
 \frac{Mi}{D}\le H_N^\ge(z_i-d+b_N)
 \quad\Longrightarrow\quad\text{触发}\quad\Longrightarrow\quad
 \frac{Mi}{D}\le H_N^\ge(z_i-d-b_N).
\]
因此触发与 \(\bar\Phi(z_i-d)-M\bar\Phi(z_i)\ge0\) 只能在该差的绝对值至多
\((M+1)\delta_N+b_N/\sqrt{2\pi}\) 时不同。M 在内极限固定。

函数
\[
 R_d(z)=\frac{\bar\Phi(z-d)}{\bar\Phi(z)}
       =\mathbb E[e^{dG-d^2/2}\mid G\ge z],\qquad G\sim\mathcal N(0,1),
\]
严格递增，左端极限为一，右端极限为无穷。故等号唯一发生在 \(z_*\)。由 (3)，上述收缩误差集在倾斜律下的质量趋零。严格地说，可先限制到固定紧区间，在 \(z_*\) 的任意邻域外有正间隔，再用紧性去掉两尾。没有把有限格某个简并块的第一个序号代替整块。这证明 (5)。

## 4　临界尺度、次阶项和强倾斜

对 \(B\ge2\) 记 \(r_B=\bar\Phi^{-1}(1/B)\)。总有 \(z_*\ge r_M\)。若 \(d\ge r_{2M}\)，则 \(R_d(r_{2M})\ge M\)，从而
\[
                     r_M\le z_*\le r_{2M}.
\]
对 \(x>0\)，分部积分给
\(\phi(x)x/(1+x^2)\le\bar\Phi(x)\le\phi(x)/x\)。于是
\[
        r_B=\sqrt{2\log B}
                  +O\!\left(\frac{\log\log B}{\sqrt{\log B}}\right).
\]
当 \(A=\alpha\log P,\ M=\lceil P^b\rceil\) 时，\(d\gg r_{2M}\)，\(z_*-h=(\sqrt{2b}-\sqrt\alpha)\sqrt{\log P}+o(1)\)，代回 (5) 即得 (1)。换回 \(u=c\sqrt{\log P}\,N^{-5/2}\)，临界幂为 \(b=3c^2/2\)。

**仅知幂相等时。** 若 \(A\to\infty,\ A=o(P)\) 且
\[
                   \log M=A/2+s\sqrt A+o(\sqrt A),
\]
则 \(d\gg r_{2M}\)，\(z_*-h=s+o(1)\)，触发质量趋 \(\bar\Phi(s)\)。在 \(\alpha=2b\) 处若仅写 \(M=P^{b+o(1)}\)，上述 s 可以任意，不能断言极限为 \(1/2\)。还可取 \(\log M=A/2\pm A^{3/4}+o(1)\)，分别得到零和一。

**任意强的倾斜。** 设 \(A/\log P\to\infty\) 且 \(M\le P^{b+o(1)}\)。此时 d 未必大。置 \(d'=4\log M/h\)，因 \(PE>4\log M\) 最终有 \(d'\le d\)。由条件期望表达式，
\[
 R_d(h/2)\ge R_{d'}(h/2)
   \ge \exp\!\left(2\log M-\frac{8(\log M)^2}{A}\right)>M .
\]
故 \(z_*\le h/2\)，(5) 至少为 \(\bar\Phi(-h/2)\to1\)。若 M 在细化时也变化，但对每个固定 P 最终有同一多项式上端，可将 M 换为这个上端的整数上取整，以触发概率对 M 的单调性得到同一结论。

**优化比较指数的极限。** 触发必有 \(i\le\lfloor D/M\rfloor\)。按这个初段与纯电权作 Hölder，由 (4) 对任意 \(r>1\) 得
\[
 \lim_a\epsilon^u_{M,E}
     \le\exp\big((r-1)A/2-(1-1/r)\log M\big).
\]
当 \(\log M>A/2\) 时取 \(r=\sqrt{2\log M/A}\)，得
\(\exp[-(\sqrt{\log M}-\sqrt{A/2})^2]\)。在 (1) 的 \(\alpha<2b\) 区，由 (5) 和正态尾界同时取得
\[
 \lim_a\epsilon^u_{M,E}
             =P^{-(\sqrt b-\sqrt{\alpha/2})^2+o(1)} .
\]
因此对这族真实离散规范模型，即便能按 P 调整 Hölder 阶数，幂代价也已尖锐。若试图仅凭纯电序号小量、一般中心号指数矩上端和同序概率比较，把结论推广到 \(VN^2u^2\gg\log P\)，本例的最终序号概率本身就趋一。进一步改进需要使用额外动力学输入，例如具体群的非平凡电表示在物理时距上的衰减。本例没有证明任何 \(SU(2)\) 运行失效。
