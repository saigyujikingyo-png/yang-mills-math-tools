# 紧圆群的反向检验也在原 Wilson 格上做

这里只取标准 \(U(1)\) 表示。它不满足十月的单李代数条件。
本页的对照是四维一般周期场，含所有通量和绕圈，
没有另换成 Villain 权或非紧高斯模型。
为给出自足的弱耦合证据，裸常数取明确范围
\[
  n=R/a\in\mathbb N,\qquad
          \beta=B\log(1/a),\qquad B>8,\qquad
          b=C\log R+O(1),\ C>0,\quad M=R/b .                      \tag{20}
\]
四根轴都是 \(n\) 格，\(b\) 以物理单位计并用整数格步逼近。
先固定 \(R\) 细化，再令 \(R\to\infty\)。以下的 \(o(M^3)\) 按此顺序。
这个斜率是对照选择，不是十月 \(c_G\) 的声明。

令 \(P\) 为两张完整原空间片的真律。任取
\({\rm TV}(Q_{XY},P)\le\varepsilon<1\)，
\(H_Q=I_Q(J:X,Y)\)，\(D_Q=I_Q(X:Y\mid J)\)。
用[第 98 轮 LIMIT](../../2026-12-13/physical-source98/LIMIT.md)
中 \(d=1\) 的高斯支撑函数
\[
 {\cal F}_s=\frac{2}{(2\pi)^3}\int_{\mathbb R^3}
 \left[\operatorname{atanh} r-\operatorname{atanh} t
                      -\frac{\log(1-t^2)}{2s}\right]\,d^3k,\qquad
 r=e^{-|k|},\quad t=\min(s,r),\quad 0<s<1 .
\]
则有
\[
 \boxed{\begin{split}
   I_P(X:Y) &\ge [\pi^2/720-o(1)]\,M^3,\\
   H_Q+D_Q/s &\ge [(1-\varepsilon){\cal F}_s-o_s(1)]\,M^3,\\
   \log r_\varepsilon(P)&\ge[\pi^2/48-o(1)]\,M^3.
 \end{split}}                                                       \tag{21}
\]
\(r_\varepsilon\) 只计概率乘积混合的项数。
在 \(D_Q=o(M^3)\) 时第二行可把 \({\cal F}_s\) 换成 \(\pi^2/48\) 后取下极限。
这里只给下端，未去掉任何静态绕圈信息。
(21) 的测试只读两片的空间磁面，第一步已经放到任意给定的物理对数时距。

## 1　真实角度的正确分支

记主面角 \(\theta_p\in(-\pi,\pi]\)，\(v(t)=1-\cos t\)，密度正比于
\(\exp[-\beta\sum_p v(\theta_p)]\) 对积 Haar。取固定
\(0<\theta_*<\pi/3\)，使 \(B v(\theta_*)>4\)。这样的角度正由 \(B>8\) 保证。
有
\[
        \Pr\{\max_p|\theta_p|\ge\theta_*\}
                     \le C n^4 \sqrt\beta\,e^{-\beta v(\theta_*)}=o(1)
                                                             \tag{22}
\]
于固定 \(R\) 后细化成立。证明只需删除一面。
\(e^{\beta\cos t}\) 的 Fourier 系数全非负，由
\(e^{\beta e^{it}/2}e^{\beta e^{-it}/2}\) 的绝对收敛展开可见。
对其余面及该面插入的任一整数角色逐边积分，保留下来的项非负。
所以放回面权的平均至少为其常数系数
\(\int e^{-\beta v(t)}dt/(2\pi)\ge c/\sqrt\beta\)。
在尾部把面权上控为 \(e^{-\beta v(\theta_*)}\)，对 \(6n^4\) 面取并集即得。

好区内每立方的六角有向和是 \(2\pi\) 的整数倍且绝对值小于 \(2\pi\)，
故作为实二形式严格闭合。记 \(V=\operatorname{im}d_1\)
为周期格上实一形式的旋度像，正向面用计数内积。
实闭二形式属于 \(V\oplus{\cal H}\)，\({\cal H}\) 为六维常二形式。
这是因为每个非零频率的微分是非零向量 \(\eta\) 的外乘，
与其伴随之和式为
\((\eta\wedge)(\eta\wedge)^*+(\eta\wedge)^*(\eta\wedge)=|\eta|^2 I\)。
沿每个坐标二环面求和，周界相消，所以
\[
       \theta=x+h_m,\qquad x\in V,\qquad
       (h_m)_{ij}=2\pi m_{ij}/n^2,\quad m\in\mathbb Z^6,\qquad
                        \|h_m\|^2=(2\pi)^2|m|^2 .                  \tag{23}
\]
反过来，这些扇区在主角区内都可实现。
对 \(i<j\) 令 \(H=2\pi m_{ij}/n^2\)，取每点的 \(j\) 向边相位 \(H x_i\)，
在 \(x_i=n-1\) 额外取 \(i\) 向边相位 \(-nH x_j\)，其余为零。
四边绕行在每张 \(ij\) 面给 \(H\bmod 2\pi\)。六种场逐边相乘，
再乘任意实一形式的指数即得所需场。

从链接到面场是紧交换群同态，积 Haar 推到像群的概率 Haar。
指数图的切空间为 \(V\)，在每个仿射片的主角区内，体积元都是
同一个常数乘 \(V\) 的 Lebesgue 体积。
确实局部平移保体积，主角区内指数单射。
(23) 的任何两种像可以在像群内相乘移到彼此邻域。
这一步保住通量的相对权，未把非零扇区直接删掉。

## 2　凸延拓只用于证明主角区占优

把 \(v\) 在两侧 \(\pm\theta_*\) 外按端点值、一阶导数和二阶导数接成二次函数，
记为 \(\psi\)，\(\sigma=\cos\theta_*>1/2\)。
于是 \(\sigma\le\psi''\le1\)。置
\[
   Z(h)=\int_V \exp[-\beta\sum_p\psi(x_p+h_p)]\,dx,\qquad h\in{\cal H}.
\]
正交性和 Prékopa 的边缘对数凹定理给
\(e^{\beta\sigma\|h\|^2/2}Z(h)\) 对数凹。
具体地可从被积函数的负对数中减去
\(\beta\sigma\|h\|^2/2\)，得到关于 \(x,h\) 的联合凸函数。
偶性给 \(Z(h_m)\le Z(0)e^{-\beta\sigma(2\pi)^2|m|^2/2}\)。
若对边缘定理要求联合可积，可先少减一任意小的正数倍 \(\|h\|^2\)，最后取极限。

在 \(Z(0)\) 下，任一非恒定坐标 \(x_p=t\) 的密度正比于
\(e^{-\beta\psi(t)}g(t)\)，\(g\) 为偶的对数凹函数。
这是在仿射超面 \(x_p=t\) 积掉其余 \(\psi\) 项所得，
先线性分解出 \(t\)，再用同一边缘定理。
故 \(g\) 在正半轴不增，绝对值尾部不超过仅按 \(e^{-\beta\psi(t)}\) 的尾部。
由分母下端 \(c/\sqrt\beta\) 及 \(\psi'(\theta_*)>0\)，
\(\Pr(|x_p|>\theta_*)\le C\sqrt\beta\,e^{-\beta v(\theta_*)}\)。
恒零坐标不必计。
结合 (22)，真实主角场与 \(Z(0)\) 在 \(V\) 上的凸场的总变差至多
\[
       C n^4\sqrt\beta\,e^{-\beta v(\theta_*)}
                           +C e^{-2\pi^2\sigma\beta}=:\tau_n=o(1).   \tag{24}
\]
严格地，比较两者都在零通量好区的条件律，它们相等，
非零通量好区的质量与零通量好区之比由 \(\sum_{m\ne0}Z(h_m)\)
除以 \((1-o(1))Z(0)\) 控制。
(24) 的比较对象是凸场，还未换成高斯。

## 3　只比较用得到的线性方向

令 \(W=\sqrt\beta x\) 在上述凸律下取样，\(P_V\) 为正交投影。
任一 \(D\) 个正交单位方向排成 \(T:V\to\mathbb R^D,\ TT^*=I\)，
均有
\[
       D_{\rm KL}(\mathcal L(TW)\Vert{\cal N}(0,I_D))
                         \le \frac{3D}{8\sigma^3\beta^2}.           \tag{25}
\]
这里完全没有格点数的额外乘子。

证明如下。令 \(L(W)=\beta\sum_p\psi(W_p/\sqrt\beta)\)，
梯度和 Hessian 限于 \(V\)。有
\(\sigma I\le\nabla^2 L\le I\)。
强对数凹的 Poincaré 界给 \(\operatorname{Var}(F)\le\sigma^{-1}E|\nabla F|^2\)。
在线性倾斜后仍然如此，故
\(\log E e^{z W_p}\le z^2/(2\sigma)\)。
为保留精确常数，四阶矩可用更直接的估计。
第 2 节的单坐标密度除以 \(e^{-\sigma W_p^2/2}\) 是偶的对数凹函数，
所以 \(E W_p^4\le3/\sigma^2\)。

对 \(u\in V,\ \|u\|=1\)，
\(\langle u,W-\nabla L(W)\rangle\) 是均值零的奇函数，
其梯度为 \(P_V\operatorname{diag}(1-\psi''(W_p/\sqrt\beta))u\)。
因 \(0\le1-\psi''(s)\le s^2/2\)，Poincaré 给
\[
   E\langle u,W-\nabla L(W)\rangle^2
       \le \frac1{4\sigma\beta^2}\sum_p |u_p|^2 E W_p^4
       \le \frac{3}{4\sigma^3\beta^2}.
\]
\(TW\) 对标准高斯的相对对数密度梯度，
由沿 \(T^*\) 方向分部积分，是 \(E[T(W-\nabla L)\mid TW]\)。
条件 Jensen 后对 \(D\) 行相加，再用高斯对数 Sobolev 的 \(1/2\) 即得 (25)。
上述 Poincaré、边缘及高斯熵不等式的出处见[来源页](SOURCES.md)。
二次延拓有高斯尾，所有分部积分可先紧支再撤去。
用 \(D\) 个非正交测试时，先取它们投到 \(V\) 后的行空间，
(25) 和数据处理给对同测试的标准高斯推前的上端，\(D\) 可换成行秩。
即使白化系数发散，也没有额外误差。

## 4　原格同一两张片的磁面

取非零空间频率 \(k\)，\(\eta_i=e^{2\pi\mathrm i k_i/n}-1\)，
\(\lambda=|\eta|^2\)。只用各片上的空间二形式，
在 \(\operatorname{im}(\eta\wedge:\mathbb C^3\to\wedge^2\mathbb C^3)\)
内取两个正交极化。它们分别在另一张片取同一个测试。
由 (23) 前的投影公式，时间频率 \(j\) 上每个极化的方差乘子为
\[
                  \frac{\lambda}{\lambda+4\sin^2(\pi j/n)} .
\]
该式针对 \(V\) 上的标准高斯。
记两片间隔 \(b_{\rm lat}\) 个格步，\(\omega=2\operatorname{arsinh}(\sqrt\lambda/2)\)。
单片各自白化后，两片在该极化上的相关为
\[
     r_{k,n}
      =\frac{e^{-b_{\rm lat}\omega}+e^{-(n-b_{\rm lat})\omega}}
                   {1+e^{-n\omega}}
       \longrightarrow
        \frac{e^{-2\pi |k|/M}+e^{-2\pi |k|(1-1/M)}}{1+e^{-2\pi|k|}} .
                                                                    \tag{26}
\]
第一式可把 \(\lambda I+\Delta_{\rm time}\) 的逆直接代回差分方程。
每对正负频取一个代表，分实虚，乘两个极化，
相当于全频率格每个 \(k\) 两个独立实高斯对。
只取固定环带 \(\alpha M\le |k|\le\Lambda M,\ 0<\alpha<\Lambda<\infty\)，
对固定 \(R\) 先取 \(n\) 充分大，无自共轭端点。
实际观测是 \(\sqrt\beta\theta_p\) 的上述线性测试，
对不在好区的场也照样定义。圆群的磁面不需选色框架。

## 5　支撑直线以及局部检验的否证

把任意试律 \(Q\) 先压到这些测试，标签 \(J\) 仍保留。
两项信息均不增。记 \(\nu\) 为凸场测试律，
\(G\) 为 (26) 的相应高斯律。
与试测试律取归一重合部分 \(L\)，质量 \(\eta\ge1-\varepsilon-\tau_n\)，
按 \(Q\) 的测试后验补 \(J\)。
维数 \(D=O_{\alpha,\Lambda}(M^3)\)，且
\[
  D_{\rm KL}(L_{\rm test}\Vert G)
      \le \log(1/\eta)+
        \eta^{-1}\big[3D/(8\sigma^3\beta^2)+1/\exp(1)\big].           \tag{27}
\]
因 \(L_{\rm test}\le\nu/\eta\)，把对数比拆成对 \(\nu\) 的一项
与 \(\log(d\nu/dG)\)，后者的负部在 \(\nu\) 下积分至多 \(1/\exp(1)\)。
在规定的先后极限下 (27) 为 \(o(M^3)\)。
按[第 98 轮 TRADE (24)](../../2026-12-13/physical-source98/TRADE.md)，
\(L\) 的支撑价 \(H_L+D_L/s\) 至少是该环带高斯支撑价减 \(o_s(M^3)\)。
接受位给 \(\eta H_L\le H_Q+\log2,\ \eta D_L\le D_Q+\log2\)。
若用 \(r\) 项真乘积混合，则 \(H_L\le\log r,\ D_L\le\log(1/\eta)\)。
未加标签时直接用同页互信息差界。
(26) 在该环带的极限与 \(e^{-2\pi|k|/M}\) 一致相差指数小量。
按 \(M^3\) 归一，先取大盒再放开环带，Riemann 和即为 (21) 的积分。
\(\operatorname{atanh}r\) 展开的奇次幂和给 \(\pi^2/48\)，
\(-\tfrac12\log(1-r^2)\) 给 \(\pi^2/720\)。

**对 [LOCAL](LOCAL.md) 的严格排除。**
假定 (20) 的真实圆群上也有该页同一固定 \(d,h,\gamma>0\)、
(11)–(13)、(16)，用第一片覆盖的所有小胞作源。
则在给 \(J\) 后独立生成第一片和第二份场的第二片，总变差至多
\(2\zeta+C_1 R^3e^{-\gamma b/h}\)，由 (14) 对整张目标片取并集即得。
这里每个物理小胞一次读出全部细边，因而没有 \(a^{-3}\) 个事件。
\(C>3h/\gamma\) 时误差趋零，标签费用至多
\(2I(U:J)\le R^{\alpha+o(1)}\)，与 (21) 矛盾。
该否证完全不借助十月粗化或相选择。
它只针对所列大斜率的紧圆群，不能由此认定其它斜率、其它群或任意四维模型的相谱。

## 6　允许外壳例外后，圆群仍给出固定物理胞上的严格反例

对任意固定 \(h,d,\gamma>0\)，取 [AVERAGE (38)](AVERAGE.md) 的图及判据，
(13) 有共同严格余量，允许合格测试。
沿 (20) 的真实紧圆群，有更强的限制
\[
 \boxed{\quad I(U:J)=o(R^3),\ \zeta=o(1)
    \quad\Longrightarrow\quad
     \liminf_{R\to\infty}\liminf_{a\to0}\overline b>0 .\quad}          \tag{49}
\]
这里仅沿满足前提的格和盒取极限。无需标签有任何下降幂。
与 [FLOOR (48)](FLOOR.md) 不同，\(h\) 可以是任意大的固定物理数。
这一步不能从两片大信息直接推出，因为 (42) 的例外费在整片并集上会放大。
我们改用固定支架，不假设已有圆群相谱定理。

**局部观测。** 取实 \(f\in C_c^\infty(\mathbb R^3)\) 积分非零，支架固定。
在时刻 \(t\) 的每个平移 \(u\) 处读
\[
   Z_{u,t}=a\sum_{x\in(\mathbb Z/n)^3}
                 f_R(ax-u)\sqrt\beta\,\theta_{12}(x,t),
   \qquad V_{u,t}=\sin Z_{u,t},
\]
\(f_R\) 为 \(R\) 周期化。取 \(m=\lfloor R\rfloor\)，
\(u\in(R/m)(\mathbb Z/m)^3\)，用最近原格点作平移。
对先固定的物理间隔 \(b>0\) 读 \(t=0,b\)，用最近格步。
总行数 \(2m^3\) 在固定 \(R\) 后为常数，由 (24)–(25) 和 Pinsker，
整份读数与相同格上 \(V\) 空间标准高斯场的同一组读数总变差 \(o_{a\to0}(1)\)。
下文用 \(G\) 记该场的 \(Z\) 读数，\(\sin G\) 逐分量计算。

记 \(p=2\pi k/R,\ k\in\mathbb Z^3\)，
\(\widehat f(p)=\int f(x)e^{-\mathrm i p\cdot x}d^3x\)。
先细化后高斯 \(G\) 在间隔 \(b\in[0,R]\) 的协方差为
\[
 R^{-3}\sum_{k\ne0} e^{\mathrm i p\cdot(u-u')}
  |\widehat f(p)|^2
  \frac{p_1^2+p_2^2}{2|p|}
  \frac{e^{-b|p|}+e^{-(R-b)|p|}}{1-e^{-R|p|}} .                      \tag{50}
\]
为核对原尺度，取有符号频率代表 \(|k_i|\le n/2\)，每个只取一次。
格上以 \(a^3\sum_x f_R(ax)e^{-\mathrm i p\cdot ax}\) 替换变换，
以 \((|\eta_1|^2+|\eta_2|^2)/(2a\sinh\omega)\) 替换中间因子，
最后的三个指数用格步数乘 \(\omega\)。这是第 4 节同一个投影和周期逆，
只取 \(12\) 分量。空间零频无此分量。
格上变换对每个固定 \(R\) 按 \(C_{R,N}(1+|p|)^{-N}\) 控制，
沿 \(|p_i|\) 最大的轴分部求和 \(N\) 次即可。
中间因子至多 \(C|p|\)，且 \(n\omega\ge c|k|\)。
故逐项收敛可积，得到 (50)。\(a\) 的一次前因子正好抵掉了剩余格距。

**一栏的联合代价。** 取 \(b=0\)。
(50) 中除 \(R^{-3}\) 和相位外的权由 \(C_f(1+|p|)^{-6}\) 控制，
常数对 \(R\ge2\) 一致。对 \(m^3\) 个平移做离散 Fourier，
单栏协方差矩阵的特征值等于按 \(k\bmod m\) 各类分别求权和再乘 \(m^3/R^3\)。
因每个余类中的频率间距 \(2\pi m/R\ge\pi\)，其最大值至多 \(C_0\)，与 \(R\) 无关。
每个 \(R\) 的充分深格上可用 \(2C_0\)。
对任一实向量 \(s\)，以独立标准高斯为底，\(s\cdot\sin G\)
是中心化的 \(\sqrt{2C_0}\|s\|\)-Lipschitz 函数。
故单栏
\(\log E\exp(s\cdot\sin G)\le C_0\|s\|^2\)。
这里直接在高斯对数 Sobolev 中代入 \(e^{\lambda s\cdot\sin G}\) 的密度，
得到 \((\lambda\phi'-\phi)/\lambda^2\le C_0\|s\|^2\)，
\(\phi=\log E e^{\lambda s\cdot\sin G}\)，从零积到一即得。

在真实单栏 \(V_t\) 后用最大耦合补 \(\sin G_t\)，这个补核只读本栏，
所以 \(I(J:\sin G_t)\le I(J:U)\)。由上述矩母界及熵变分，
\[
   E\|E[V_t\mid J]\|^2
      \le 8C_0 I(U:J)+8m^3 o_{a\to0}(1).
\]
第二项只用两向量各坐标至多一。
这样不需要对全指数矩直接应用总变差连续性。

**下端和矛盾。** 对 \(u=u'\)，在 (50) 令 \(R\to\infty\)，
得到积分
\[
   c(b)=(2\pi)^{-3}\int
         |\widehat f(p)|^2\frac{p_1^2+p_2^2}{2|p|}e^{-b|p|}\,d^3p .
\]
非零格频时 \(R|p|\ge2\pi\)，故可先截去零点小邻域与大频尾，
再按 Riemann 和放回。\(c(0)<\infty\)，并且
\(c(b)\ge c_1 b^{-4}\) 对所有充分大 \(b\) 成立，
在 \(1/b\le |p|\le2/b,\ |p_1|\ge |p|/2\) 积分即可。
高斯正弦乘积矩为 \(e^{-c(0)}\sinh c(b)\)，
故真实 \(E[V_{u,0}V_{u,b}]\) 的先后极限至少 \(c_2 b^{-4}\)。

现在用 (42) 以 \(t=0\) 为源，\(r=\lceil b/h\rceil\)。
每个 \(V_{u,b}\) 只读固定大小的支架，
平均平移并照 (19) 换到第二份场，有
\[
 c_2 b^{-4}
 \le C_h\left[e^{-\gamma b/h}
      +(1+b)^4\liminf_R\liminf_a\overline b\right] .
\]
这里对每个固定 \(b\) 先细化再扩盒，\(\zeta\) 和标签项消失。
常数与 \(b\) 无关。取充分大的一个固定 \(b\)，即得 (49)。
这项检验保留了局部、真实、紧圆群三项性质，
没有把 (39) 中的原支撑相输入外推到圆群。
