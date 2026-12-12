# 从有界源的原作用到三维位置的剩余方差

沿用[两片不等式](PROOF.md)的记号。下面的三个入口彼此独立。式 (15) 用原 Wilson 律条件独立，式 (18) 只用源的指数矩，式 (20) 直接指定试词。每个入口在原四维立方体计算，短圆只在热迹项出现。

## 1. 给定大盒外部

取物理边长 \(K\) 的四维盒 \(B_i(K)\)，把 \(U_i\) 完整放在盒内。记 \(\mathscr E_i\) 为其外部的全部原链接。活动链接和边界的归属事先确定。对空间中心按固定间距排放的 \(M\asymp R^3\) 个位置，可以用 \(\chi_K=O((1+K)^3)\) 种颜色分组，保证同色不同盒的活动链接不共原作用面。实际可用冲突图的最大度加一，包括周期绕回。定义
\[
  b_K={1\over M}\sum_i E\,|E[U_i\mid\mathscr E_i]|^2.
 \tag{14}
\]
只用原场在一张盒外配置下的两个条件独立内部副本，即可读出每个平方。必须保留整个边界给出的同一权重。

对任意 \(\tau>0\) 和每对端片有
\[
 \boxed{\quad
 1-\nu_{uv}\le {(\sqrt{b_K}+\sqrt{\chi_K}/\tau)^2\over D_{uv}} .\quad}
 \tag{15}
\]
证明时令 \(\Omega\) 表原完整路径，\(Y=(Y_1,\ldots,Y_M)\) 表全部带噪观测。比较 \(Y\) 与独立的 \(N(0,\tau^2 I)\)，有 \(I(\Omega;Y)\le M/(2\tau^2)\)。给定两端，\(Y\) 与实际路径独立，故对每个 \(i\)
\[
 \sqrt{D_{uv}}\,E[F_i\mid Y_{<i}]=E[U_i\mid Y_{<i}].
 \tag{16}
\]
固定一个颜色类 \(J\)，给定所有这些盒的共同外部 \(\mathscr E\)。原 Wilson 的局域作用使各盒内部条件独立，且 \(E[U_i\mid\mathscr E]=E[U_i\mid\mathscr E_i]\) 对 \(i\in J\) 成立。由有界性、Pinsker 和链式法则，
\[
 \sum_{i\in J}\|E[U_i\mid Y,\mathscr E]-E[U_i\mid\mathscr E]\|_2^2
 \le 2\sum_{i\in J} I(U_i;Y\mid\mathscr E)
 \le 2 I(\Omega;Y\mid\mathscr E)\le M/\tau^2 .
\]
最后一步用 \(\mathscr E\) 是原路径的函数。将 (16) 投影回此前读数，合并颜色并用直和三角不等式即得 (15)。这个证明允许端点落在活动盒内部。若将端点也先钉入外部，比较量就改变了。

所以在每个固定源上只要
\[
                 \lim_{K\to\infty}\limsup_{R\to\infty}
                      \limsup_{a\to0} b_K=0
 \tag{17}
\]
就有 \(\eta=1\)。对固定 \(A\) 先选大但有限的 \(K\)，再用 \(\tau=\log R\)。完全不要求 \(K\) 与 \(R\) 同时增长。更弱地，若能在任意大的固定 \(A\) 上给出某个固定 \(K(A)\) 使 \(b_K\le(1-\eta)q\)，即可取任意略小于该 \(\eta\) 的常数。时间差使每个平移不变相的均值为零。单凭极限相聚类不能推出 (17)，因为这里的最优条件预测能读随细化而增加的全部外部链接。

## 2. 两个实外场配分比

不使用局部条件律也可做以下比较。定义
\[
 p_{R,a}(\lambda)={1\over M}\max_{\xi_i=\pm1}
       \log E\exp\{\lambda\sum_i\xi_i U_i\},\qquad \lambda>0 .
\]
给定全部 \(Y\)，按 \(E[U_i\mid Y]\) 的符号逐项选 \(\xi_i\)，再对条件路径相对于原路径的熵变分式取期望。显式地，付费的是 \(E_Y D(\mathcal L(\Omega\mid Y)\Vert\mathcal L(\Omega))\)。由 \(|U_i|\le1\) 及 (16)，
\[
 \boxed{\quad
        1-\nu_{uv}
        \le {1/(2\tau^2)+p_{R,a}(\lambda)\over\lambda D_{uv}} .\quad}
 \tag{18}
\]
若 \(\liminf_{\lambda\downarrow0}\limsup_R\limsup_a p_{R,a}(\lambda)/\lambda=0\)，便有 \(\eta=1\)。外场强度在每个 \(A\) 上先固定。不能先在有限盒把导数置零。

**只需两种布局。** 用彼此不交的同一空间格室，每室一词，取真实空间镜像，保证排布由棋盘反射生成。可以同时选厚度固定的时间格室使 \(U_i\) 严格在室内。每轴室数均为偶数，原格墙沿站点镜面，格室内部不含穿墙链接，例如原 \(R\) 为四的倍数时取空间和时间各两物理单位。令 \(J\) 为四维总室数，\(U_c\) 是基本实源（包括全部时间差项）按几何反射到室 \(c\) 的词。沿各轴用同一普通原作用的 [棋盘估计，Biskup 定理 5.8](https://arxiv.org/pdf/math-ph/0610025#page=44)，得
\[
 p_{R,a}(\lambda)\le\max_{\pm}{1\over J}\log E
       \exp\{\pm\lambda\sum_{c=1}^J U_c\}.
 \tag{19}
\]
具体地，原先只放一层 \(M\) 个 \(e^{\pm\lambda U_i}\)，空室放 1。每个非空室的全反射积贡献其对数的 \(1/J\)，再除 \(M\)。反射正性来自未改权的原作用，只对各半盒的规范不变函数做 Cauchy–Schwarz。若只在空间复制，右侧也可用同一层两个全同号布局。复制时间差时其方向也要反射，不能把贴出的差当成同向望远镜和。

**固定格距对照。** 对固定有限正耦合、固定格室宽度和连续有界局域时间差，若任意周期无限格 Gibbs 态均时间平移不变，则 (19) 右侧除 \(\lambda\) 在大盒后趋零。若不然取 \(\lambda_j\downarrow0\) 和一组越来越大的盒。由凸性，沿一个符号的倾斜原律，室平均至少为某个正数。各室在完整反射排布下等价。弱聚点仍有固定有限周期，紧群上有限局部条件核随小倾斜一致回到原核，故该聚点满足原 DLR 方程。平移不变与时间差的非零均值矛盾。周期消除的固定 \(SU(2)\) 推导见[第 19 轮第 5 节](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/c4e6da85b88489c665ac2520fbe6a6a4f96969c5/research/mirror-state-2026-12-03/math_tools/handoffs/2026-12-03/corner-team/seed19-sources.md)。此处引用该前提，未把固定格距 DLR 结论搬到格室格步数无界的序列。

**十月的粗层推送。** 若同时有一个正的粗化核将粗词 \(V_i\) 送为 \(U_i(\Omega)=E[V_i\mid\Omega]\)，则对任意确定符号，
\(E\exp(\lambda\sum\xi_i U_i)\le E_{\rm push}\exp(\lambda\sum \xi_i V_i)\)。
这是一个可选的上端。组内若是若干单点条件均值的乘积，先核对共同核和相应作用域的条件独立性。只知道单个词近似或有限个分离矩吻合，无法控制指数矩。各细格可用的对齐平移也要与复制格室一致。

## 3. 直接检验新词

若有真实有界词 \(G_i\) 满足 \(|G_i|\le L\)，且对相应外部 \(\mathscr E_i\) 条件均值为零，则同样按颜色计算，
\[
 \sqrt{\nu_{uv}}\left({1\over M}\sum_i E|G_i|^2\right)^{1/2}
 \ \ge\
 \left|{1\over M}\sum_i E F_i G_i\right|-{L\sqrt{\chi_K}\over\tau}.
 \tag{20}
\]
直接从 \(F_i-E[F_i\mid Y_{<i}]\) 与 \(G_i\) 的配对减去可预测项，后者由 (15) 证明中 \(G_i\) 的条件预测平方和控制。允许在不同端点布局选不同试词，空间盒可以随固定 \(A\) 改变。若 \(G_i\) 的外部已包含两张完整端片，则主配对恒零。这一检验应让活动盒包含近端片的实际新变量。

## 4. 同一二点 Gram 可以给相反结论

取 \(M=L^3\) 个独立公平号，或取 \(F_{ijk}=a_i b_j c_k\)，其中 \(a,b,c\) 为三列独立公平号。二者二点 Gram 都恰为 \(I_M\)。第一种 \(\nu=1\)，第二种只用 \(3L\) 位生成。设
\(d_\tau=2\Phi(1/\tau)-1>0\)。由符号量化、Pinsker、
\(E[\mathrm{sign}(Y_i)\mid F_i]=d_\tau F_i\)，有
\[
 {M d_\tau^2\over 2}\nu
 \le\sum_i I(F;Y_i\mid Y_{<i})\le3L\log2 .
\]
故 \(\tau=\log L\) 时第二种 \(\nu\to0\)。全同号指数矩满足
\(p(\lambda)\ge\lambda-3L\log2/M\)，给定活动盒外还可用远端四点关系恢复内部符号。这个例子只否定从二点矩直接推断剩余信息量的步骤。保留四个方向反射的原对照见[第 54 轮 BORDER](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/94234b23ef0afc8e517051a7aa1ead2fdede31cb/research/thermal-entropy-2026-12-12/math_tools/handoffs/2026-12-12/thermal-entropy/BORDER.md)。
