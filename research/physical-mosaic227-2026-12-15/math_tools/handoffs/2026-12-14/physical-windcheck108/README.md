# 第 108 轮整数绕数的独立核查

**结论。** 在同一张 Wilson 实表、完整 Gauss 谱、共同四体积减法、整数平移、原轴与斜轴正转移及[原相接口](../physical-roofaudit100/BRIDGE.md)的上游条件下，[绕数稿 (W1)](../physical-winding108/README.md) 成立。若 \(X_nJ_n=O(1),\ b_n\to0\) 且无严格初值，每张剩余聚点都满足 \(C_G(t)>0\) 于全部 \(t>0\)。(W15) 两边的网格宽度相同，(W16) 的 \(1/p\) 另由频率伸缩给出。下文给出独立的变式。只用一条旁观轴的整数标记，强收敛后只用两种符号的分子，最终伸长倍率可全取二进幂。

* [压强补篇](PRESSURE.md)将必要下界推广到仅假设 \(X_nJ_n=O(1)\) 的情形。若无严格初值，则
  \[
    \liminf_n X_n(p_n+q_n^3)
                   \left(p_n+\frac{q_n^3}{\log^2(2X_n)}\right)>0,
      \qquad \liminf_n X_nb_n^2>0 .
  \]
  这里 \(p_n,q_n,b_n\) 依次为三向、两向、一向无穷的压强读数，所用 \(X_n\) 在空间 \((4,8,32)\) 读取。推广只涉及这两个必要下界。下文对每张聚点的原子判断用到全部固定层移上的首指数消失。
* [长轴补篇](CUSP.md)核对 (3)–(5)、Mellin 取限及一次体积系数，给出不依赖收缩常数选择的证明。[单立方补篇](CUBE.md)另核[单立方判据](../physical-bulk108/CUBE.md)与[作用积分](../physical-bulk108/ACTION.md)。后者使用立方上自己的热秩。
* 在单立方有界费用分支，[最大热概率 (S2)、有限次迹 (S5)](CUBE.md)给出同一只短圆的另一项必要下端。不要求费用有界时，[指数积分 (I2)](ACTION.md)允许直接读当前热秩并保留有符号作用差。[任意实区间 (J1)、(J6)](INTERVAL.md)把左侧逆热秩延到整边长时长，右侧只付略长时长的左端和逐尺度可选的短圆相对费用积分。

以下均为条件定理。原运行的费用和大体积读数尚未证实。所有几何先在同一历史按原先后限序提取，再取物理层的聚点，最后才在这张聚点表上放大分母、长度和能窗。

## 1　只用半移就能取得旁观轴下端

采用[长轴稿 (1)–(9)](../physical-cusp108/README.md)的记号。反设无严格初值且一张聚点 \(G=\lim(Z_n-h_n)\) 满足 \(A_G\equiv0\)。由[一阶和 (27)](../physical-cusp108/MELLIN.md)和[三角比较 (T9)](../physical-flataudit103/TRIANGLE.md)，在固定旁观边 \(Y,Z>0\) 和正紧时间段上有
\[
 |G(t;L,Y,Z)|+M(t;L,Y,Z)\le C(1+L),\quad L\ge1, \tag{1}
\]
\(M\) 计全部非零整数动量。常数在所有无原子的固定层移聚点上统一。空间的一根边放大 \(r\ge1\) 后，正能量可按全部标记及重数配对，满足 \(E/r\le E'\le rE\)。这是先在有限窗取层极限、再将 [R2](../../2026-12-12/physical-thermal85/ROOTS.md) 的固定短端送到零所得。任一固定空间非零标记有严格正能量下端。

沿长轴设
\[
 \alpha(t,Y,Z)=\lim_{L\to\infty}G(t;L,Y,Z)/L,\qquad
 d(t,Y,Z)=\alpha(t,Y,Z)-\alpha(2t,Y,Z)/2 .
\]
前者存在由凸性和 (1)。后者等于 \(H_L^{1/2}(t;L,Y,Z)/L\) 的极限，换轴后的余缝在固定空间 \((2t,Y,Z)\) 以 \(L/2\) 为时间，按上段的正能量间隔消失。由配对比较，\(t d(t,Y,Z)\) 非负非增。又有
\[
 d(1,1,1)\ \ge\ \tfrac14[G(4;1,1,1)-G(2;2,1,1)]>0 . \tag{2}
\]
第一步是[等面积 (19)](../physical-dilate106/AREA.md)在 \(x=Y=Z=1,q=2\) 的非减性，第二步用[第 107 轮 (32)](../physical-mark107/README.md)。

若在所有二进形状 \(t,Y,Z\) 上，\(H_Y^{1/2}(t;L,Y,Z)/L\) 的极限都为零，则换轴的两份旁观缝都消失，故
\(\alpha(t,Y,Z)=\alpha(2t,Y/2,Z)\)。这些极限存在，因为沿 \(L\) 作时间后，带旁观缝的读数仍凸且为 \(O(L)\)。交换 \(Y,Z\) 后同理。取 \(r=2^{-j}\)，两根旁观边各折半 \(j\) 次，得
\[
 0<d(1,1,1)\le r^3 d(r^3,1,1)=r^3 d(r,r,r)\le C r^2 .
\]
末步把四边除以 \(r\)，移到固定的 \(-j\) 层聚点再用 (1)。共同减法之差与 \(L\) 无关。令 \(j\to\infty\) 矛盾。因此至少一组固定的旁观边、时长有 \(H_Y^{1/2}\ge cL\)。在该处用 \(M(t/2)\) 删去足够高的能量，再按标记配对移至任意固定 \(t,Y,Z\)，有限窗留正比例。所以
\[
 \liminf_{L\to\infty}\frac1L
           \sum_{i:\ m_{i,Y}\ \mathrm{奇}}e^{-tE_i(L,Y,Z)}>0 . \tag{3}
\]
这里 \(m_{i,Y}\) 表示第 \(i\) 根的 \(Y\) 标记。这一证明不需要三根长轴的同时极限。

## 2　两个方向的紧性

写 \(m\) 为长轴标记，\(h\) 为 \(Y\) 标记。以下 \(K_{m,h}(t;L)\) 汇总所有 \(Z\) 标记，按整数重数计。只在 \(h\ne0\) 时使用这份热和。沿 \(Y\) 平移 \(\beta\) 周，记 \(G^\beta=G-H_Y^\beta\)。固定 \(L\) 时由热和可和，实角读数连续。沿 \(L\) 作时间，先对有理 \(\beta\) 用[真实倾斜截面 (17)–(19)](../physical-mark107/README.md)的凸性，再由连续性延至实角。

固定 \(t,Y,Z\)，任取 \(\epsilon>0\)，选 \(1<x<y\) 使 \(G\) 在 \(x,y\) 两点的割线斜率至少为 \(\alpha-\epsilon\)。在零角的一个小邻域，\(G^\beta\) 的同一割线斜率至少为 \(\alpha-2\epsilon\)。将割线向 \(L>y\) 外推，端点在角度上一致有界，因此
\[
 \lim_{\delta\downarrow0}\limsup_{L\to\infty}
     \sup_{|\beta|\le\delta} L^{-1}H_Y^\beta(t;L,Y,Z)=0 . \tag{4}
\]
在 \([-\delta,\delta]\) 均匀平均时，\(|h|\ge1/\delta\) 的单项亏量系数至少为 \(1-1/(2\pi)\)。对 \(Z\) 轴同理，两份相加得 (W4) 第一式。正紧时间段可只用左端时间。

长轴方向可加强到
\[
    \sum_{m_i\ne0} m_i^2 e^{-tE_i(L,Y,Z)}\le C_{t,Y,Z} L^3
                                      \qquad(L\text{ 充分大}). \tag{5}
\]
证明见[斜切补篇](DIAGONAL.md)。该处将 (W6) 的粗幂从五次降为三次，平均三个斜切点时只对时间求导，最后用二阶差分排除整段混叠。直接有 \(L^{-1}\sum_{|m_i|\ge BL}e^{-tE_i}\le C/B^2\)。若只用原稿的低能窗二阶矩，其先截能窗再去尾的次序也足够。

## 3　固定余类上的强收敛

写 \(e(x)=\exp(2\pi i x)\)。对 \(q\ge2,\ (a,q)=1\)，记 \(\bar a\) 为模逆。对任一 \(h\not\equiv0\bmod q\) 有
\[
 \sum_{m,\ g\equiv h(q)}e(am/q)K_{m,g}(t;L)
  =\sum_{m,\ g\equiv ah(q)}e(\bar a m/q)K_{m,g}(L/q;qt). \tag{6}
\]
确实旧时间向量为 \((t,aL/q,bY/q)\)，空间周期为 \(L,Y\)，未列的 \(Z\) 不变。新时间向量取旧时间向量的 \(\bar a\) 倍减整圈，新空间取纯 \(qt,Y\)。新时间长度 \(L/q\)，新缝为 \((\bar a,\bar a b)/q\)。新旧体积相同且所有新向量在旧格中，故是同格。对 \(b\bmod q\) 作 Fourier 投影，旧标记取 \(g\equiv h\)，新标记满足 \(\bar a g\equiv h\)。所有与 \(b\) 无关的项均消掉，包含可能发散的共同减法。相反联合标记同重数使实迹等于有向指数和。两旁观标记同时投影时即为 (W8)。

固定 \(h\ne0,\ d=|h|,\ R\ge1\)。取 \(RL<q\le16RL\) 的素数，\(L\) 足够大使 \(q>d\)。这一步仅用[初等素数界](../../2026-12-13/physical-seed89/LINEAR.md)。置
\[
 B(m)=\sum_{k\equiv m(q),\ g\equiv h(q)}K_{k,g}(t;L).
\]
反演 (6) 的 \(q-1\) 个非零频率，零频率保留原和。不同 \(a\) 的输出余类 \(ah\) 互不相交，故
\[
 0\le K_{m,h}\le B(m)\le
   \frac{M(t;L,Y,Z)+M(L/q;qt,Y,Z)}q\le C_{R,t}.
\]
若 \(m'=m+h\ell\)，输出的相位差模为 \(|1-e(-\ell g/q)|\)。对非零频率用 Cauchy 不等式，得到
\[
 |B(m')-B(m)|^2\le
 \frac{2 M(L/q;qt,Y,Z)\,H_Y^{\ell/q}(L/q;qt,Y,Z)}{q^2}. \tag{7}
\]
按 (4)，固定 \(R,t\) 时，\(|m'-m|\le\eta L\) 的同余节点差在先取 \(L\to\infty\) 上极限、再令 \(\eta\downarrow0\) 后趋零。向量版将 \(h\ell\) 改为 \(d\ell\)，把角度改成 \(v\ell/q,\ v\cdot h=d\)，仍得原稿 (W11)。

对 \(0\le r<d\) 在区间 \([m/L,(m+d)/L)\) 上取常值 \(K_{m,h}\)，其中 \(m\equiv r\bmod d\)，记为 \(F^L_{h,r}(u,t)\)。用 \(B(m)\) 替换该值所得 \(F^{L,R}\) 在固定紧段上有一致收敛子列，由 (7) 对节点间的线性插值应用紧性即可。比较 \([-D,D]\) 上的两者，取 \(R>2D+4\)。所有涉及节点的跨度至多 \(2DL+2d<q\)。多计的每个 \((k,g)\) 或有 \(|k|\ge RL/2\)，或有 \(|g|\ge RL/2\)，在这段内仅能归到一个节点。因此
\[
 \limsup_{L\to\infty}
 \|F^{L,R}-F^L_{h,r}\|_{L^1[-D,D]}\le C_{h,t}/R^2 . \tag{8}
\]
这里每个节点的权为 \(d/L\)。第一种多计用 (5)，第二种用 (4)，后者对每个固定 \(R\) 已给零上极限。这一步避免把余类热和的连续性误用到单个动量。

给定 \(L_j\to\infty\)，在所有 \(sL_j\) 上同时按正整数 \(s,R,D\)、非零整数 \(h\)、余类 \(r\) 和正有理 \(t\) 取对角子列。由 (8) 在每个紧段上 \(L^1\) Cauchy，再用 (5) 去实线远尾。取更稀子列使前 \(j\) 项的 \(L^1\) 误差各小于 \(2^{-j}\)，得
\[
 F_{h,r}^{sL_j}(\cdot,t)\longrightarrow f^{[s]}_{h,r}(\cdot,t)
                 \quad\text{在 } L^1(\mathbb R)\text{ 中及几乎处处}. \tag{9}
\]
固定满测集上的 \(u,s,h,r\)。各 \(j\) 的节点由 \(u\) 确定，与 \(t\) 无关。由 \(R=1\) 的单点上端，每个有限能窗内有一致有限个根。逐号抽取能量极限，缺席补 \(+\infty\)，高端用半个时间的一致上端截尾。因此正有理时间的全部极限值由同一份整数重数热和给出，允许零能量。这个临时抽取可以依赖 \(u\)。另由 (3)、(4) 和
\(\int F^L_{h,r}=(d/L)\sum_{m\equiv r(d)} K_{m,h}\)，存在固定奇数 \(h\) 使 \(\sum_{r<d}f^{[1]}_{h,r}(u,1)>0\) 的集合有正测度。

## 4　两种符号和任意整数倍率

保留这个 \(h\)。给任意整数 \(b\ge2\)，此处 \(b\) 与首指数 \(b_n\) 无关。任取 \(\xi\ne0,\ \sigma=\operatorname{sgn}\xi\)，取 \(q_0=L/(b|\xi|)+O(1)\) 为整数，\(q=bq_0-\sigma\)，\(L=L_j\)。于是
\[
 \frac{q_0}{q}=\frac1b+\frac{\sigma}{bq},\qquad
 q_0^{-1}\equiv\sigma b\bmod q,\qquad
 \left|\frac{\sigma b}{q}-\frac{\sigma}{q_0}\right|=\frac1{q q_0}.
\]
对 (6) 作以下两次代入。这里分母只需与各自分子互素。

| 输入时间与长度 | 输入标记、缝 | 输出时间与长度 | 输出标记、缝 |
|---|---|---|---|
| \(t,bL\) | \(bh,\ q_0/q\) | \(bL/q,qt\) | \(\sigma h,\ \sigma b/q\) |
| \(bt,L\) | \(h,\ \sigma/q_0\) | \(L/q_0,bq_0t\) | \(\sigma h,\ \sigma/q_0\) |

标记只在各自分母上同余。按 (4) 在四处都只留表中精确标记，损失 \(o(L)\)。两份输出的时间与长度相对变化都是 \(O(L^{-1})\)，全标记配对使热指数 \(x,y\) 满足 \(|y-x|\le Cx/L\)，故 \(|e^{-x}-e^{-y}|\le(C'/L)e^{-x/2}\)。由 (1) 总损失 \(O(1)\)。角度差为 \(O(L^{-2})\)，由 (1)、(5) 得 \(\sum |m_i|e^{-t'E_i}=O(L^2)\)，总损失亦为 \(O(1)\)。各界只在固定的 \(b,\xi,t\) 取极限，输出形状不需要单独抽取。

将两份输入都除以 \(bL\)，写 \(\widehat f(\xi)=\int f(u)e(\xi u)\,du\)。两边阶梯宽度分别为 \(bd/(bL)\) 和 \(d/L\)，故同有因子 \(1/(bd)\)。将节点相位换成整段相位的误差 \(O(L^{-1})\)，由 (9) 和极限函数 Fourier 变换的连续性，消掉共同因子得
\[
 \sum_{r<bd} e(r/b)\,\widehat f^{[b]}_{bh,r}(\xi,t)
     = \sum_{r<d} \widehat f^{[1]}_{h,r}(b\xi,bt). \tag{10}
\]
这已对正负两侧分别成立，零点由连续性补回。故在几乎每个 \(u\)
\[
 \boxed{\displaystyle
 \sum_{r<bd} e(r/b) f^{[b]}_{bh,r}(bu,t)
      =\frac1b \sum_{r<d} f^{[1]}_{h,r}(u,bt).} \tag{11}
\]
确实 \(\widehat f(b\xi)\) 对应 \(b^{-1} f(\cdot/b)\)。这就是 (W16) 中的尺度因子。原证明在正频率对全部非零素数余类求和，系数变为实数 \(p\mathbf1_{p\mid r}-1\)，此后再用共轭亦合法。

选一个 \(u\)，使基准热和在时间一严格正，(9) 的整数性与 (11) 对所有所需 \(b,t\) 在 \(u,bu\) 相应成立。伸缩零测集后仍为零测集，指标可数。取基准 \(d\) 份谱中一个有限能量 \(E\)，总重数 \(N>0\)。两边的能量系数逐一相等。否则取最小不同能量，乘回其热因子倒数，再令时间趋正整数无穷，较高能量由时间一的绝对收敛控制，得矛盾。故在 \(bE\) 上
\[
            \sum_{j=0}^{b-1} n_j e(j/b)=N/b,\qquad n_j\in\mathbb Z_{\ge0}.
\]
左边是整数矩阵 \(\sum_j n_j S^j\) 的特征值，其中 \(S\) 为 \(b\) 阶循环置换。整数首一多项式的有理根必为整数，所以 \(b\mid N\)。仅取 \(b=2^j>N\) 就矛盾。由此排除 \(A_G\equiv0\)，再用[长轴稿 (3)–(5)](../physical-cusp108/README.md)得到 (W1)。

## 5　边界和复算

若只有弱收敛，(9) 的格点热和可丢掉整数重数。若只保留整数平移标签，[放宽模型 (71)](../physical-cusp108/MODELS.md)的 \(\sigma_{-1}\) 权恰好满足 (11)，任意固定倍率不能把所有这些权化成整数。二次增长分支中，(6) 反演后单点上端可达 \(O(L)\)，无法保留 (9) 的有限能窗计数。本审计没有排除该分支。

从项目根执行

~~~sh
python3 -I -B math_tools/handoffs/2026-12-14/physical-windcheck108/check.py
~~~

只依赖 Python 标准库，离线只读。有限格基、位置和变换系数、非素数倍率、去混叠、压强缩放、收缩及单立方读数按整数和有理数核对。反向对照见脚本。有限复算不验证真实 Wilson 历史的上游正性、费用或无限极限。

~~~text
integer basis / incorrect spectator 1368 3188
signed / original matches 3600 207
cyclotomic / wrong scale / composite 775 775 500
aliases 10656
chirps / cuts / differences 232 522 276
pressure compositions 49
contraction parameters 769
cube spectra 216
clipped / profiles / signed squares 129 108 72
summation / reversed failures 6561 1048
finite power reconstructions 60
formulae / local links 41 94
all exact checks passed
~~~

第 1 行的 1368 组整基各读四个标记，误将新旁观缝保持原分子时有 3188 份不符。第 3 行直接在分圆多项式的商环内比较 (11)，775 组中 500 组为合数倍率，漏掉 \(1/b\) 后全部失败。第 10 行检验变权分部，若把正变差换成负变差，1048 组失败。第 11 行按有限谱逐根求值，再用不同次数的偶迹重建同一多项式读数。

核对时所读原稿本地 SHA-256 前 16 位如下。版本对应本页的公式号，后续修订可另行比对。

| 同日目录 | 文稿 | 指纹 |
|---|---|---|
| physical-winding108 | README.md | 9091ceadf6d64059 |
| physical-cusp108 | README.md | cd40646cbbc03457 |
| physical-cusp108 | MELLIN.md | 8987eb02741337af |
| physical-cusp108 | CUBIC.md | f5aa186ec5df963d |
| physical-cusp108 | QUADRATIC.md | 26241b62b38774ca |
| physical-cusp108 | BOOTSTRAP.md | d46fec06b8d1c323 |
| physical-bulk108 | CUBE.md | bf281b8e12d0423c |
| physical-bulk108 | ACTION.md | ef9f88b94dde068f |
| physical-bulk108 | RATIO.md | 68170fb9c52d5c7e |
