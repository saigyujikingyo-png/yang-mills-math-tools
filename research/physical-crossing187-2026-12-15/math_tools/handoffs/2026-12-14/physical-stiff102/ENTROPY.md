# 每根时间键的条件熵

固定任意紧矩阵 Lie 群，允许不连通。\(D>0\) 为维数，
\(\mathcal V_G\) 是以给定忠实表示定义的双不变度量下**全群**的 Riemann 体积。
对归一 Haar 取微分熵 \(h\)，所以均匀律的熵是零。
\(\beta\to\infty\)，三个空间周期皆趋无穷，格点数 \(V=L_1L_2L_3\)，
\(\log\beta=o(V)\)。时间周期大于等于四，可在每盒取时间真空。
定义
\[
 \lambda(k)=2\sum_{i=1}^3(1-\cos k_i),\qquad
  b_3=\int_{[-\pi,\pi]^3}\log\lambda(k)\,{d^3 k\over(2\pi)^3}.
\]
给普通相邻空间片 \(X,Y\)，令 \(h_*(X,Y)\) 是全部时间键 \(q\) 的联合条件熵。
在真圆外层 \(L^1\) 中，
\[
 \boxed{\qquad
 {h_*(X,Y)\over V}+\frac D2\log\beta
   \longrightarrow
     \frac D2\log(2\pi e)-\log\mathcal V_G-\frac D2 b_3 .
 \qquad}                                                            \tag{17}
\]
这里 \(e\) 是自然对数的底。由两片之前的真边缘，\(q\) 服从积 Haar。
确实原配分允许在每个时间键的起点独立作规变。故左侧第一项平均的相反数
也是 \(I(q:X,Y)/V\)。这与 \(I(X:Y)/V\) 及 \(\log K/V\) 是三个量。

## 1　固定内盒

用 [WORK](WORK.md) 的符号。取固定边长 \(l\) 的空间格点立方 \(B\)，
\(v=l^3\)。给定两片和全部 \(B\) 外的时间键。
以 \(H_B\) 为三维自由格拉普拉斯在 \(B\) 中取零外延，包含连到外面的边。
此时内部联合熵 \(h_B\) 满足
\[
  h_B+\frac{Dv}2\log\beta
   =v\big(\tfrac D2\log(2\pi e)-\log\mathcal V_G\big)
                -\tfrac D2\log\det H_B+o_{L^1}(1).                 \tag{18}
\]
固定 \(l\) 的误差对所有足够容纳该盒的周期一致。

给 \(M=\log\beta,\ \epsilon=\beta^{-1/2}\)。
只要求在给定的数据下存在一份内部取值 \(\bar q\)，使
\(B\) 入射电面和填充盒内短树回路的 \(X\) 磁面满足弦距 \(\le M\epsilon\)。
可取使最大电面弦距最小的配置。因真 \(q\) 即为候选，
坏数据概率至多 \(C_l e^{-c M^2}\)，由 [单面估计](../../2026-12-12/variance69/TRANSFER.md)。
坏时只用 \(-C_l\beta\le h_B\le0\)。

在好数据下以 \(X\) 树路选各点左乘速度的共同标架 \(O_x\)。
取 \(q_x=\exp(\epsilon O_x u_x)\bar q_x\)，外面取 \(u=0\)。
在 \(|u|\le M^2\) 上，把有关作用记作 \(\mathcal A=\beta\sum_{e\sim B}\phi(P_e)\)，有
\[
 \mathcal A(q)-\mathcal A(\bar q)
      = c\cdot u+\tfrac12\langle u,(H_B\otimes I_D)u\rangle
                         +O_l(\epsilon M^6),\qquad |c|\le C_l M.
\]
因为树路补成的回路为 \(O_l(M\epsilon)\)，跨边界一端速度为零，
各面的一次余量、二次余量和三阶导数由紧性控制。
Haar Jacobian 为
\((\epsilon^D/\mathcal V_G)^v[1+O_l(\epsilon^2 M^4)]\)。
在这只坐标球外，至少一根 \(q_x\bar q_x^{-1}\) 弦距超过
\(c_l\epsilon M^2\)。两份电面弦距之和控制相邻两处相对元在 \(X\) 搬运后的差。
沿固定路径走到外面，至少一张新电面弦距超过 \(c'_l\epsilon M^2\)。
所以球外条件概率至多 \(C_l\epsilon^{-Dv}e^{C_lM^2-c_lM^4}\)，
即使乘最大对数密度 \(C_l\beta\) 也趋零。
在球内比较平移后的高斯，均值 \(O_l(M)\)，精度 \(H_B\otimes I_D\)；
对数误差乘球内二次式仍为 \(o(1)\)。取熵即 (18)。
这个论证没有要求给定数据有唯一极小点，也没有先将真场换成全格小场。

## 2　留下一张连通的分隔网

每轴重复留 \(l\) 个点、隔开一个点，余下不足一段的点也留在分隔网内。
留下的三个方向的整片之并 \(F\) 连通，\(|F|/V\le C/l+o(1)\)。
给 \(X,Y,q_F\) 后，内盒条件独立。条件熵链式等式的内盒部分按 (18) 求和；
只需 \(L^1\) 三角不等式，不需各盒误差独立。

分隔网部分有逐数据下端
\[
             h(q_F\mid X,Y)\ \ge\ |F|(-\tfrac D2\log\beta-C).
\]
事实上每个单键给定全部其余后，条件密度在极大点半径 \(\epsilon\) 球内
与最大值之比有常数下端，故密度全域至多 \(C\beta^{D/2}\)。
给较少变量是混合，界仍在。上端在 \(F\) 的一棵生成树上先读一根，最多收零。
其余每点相对父点按电面 \(P_e\) 用概率密度 \(e^{-\beta\phi}/z_\beta\) 试编码，
\(z_\beta=\int_G e^{-\beta\phi}\)。逐给定两片的交叉熵给
\[
   h(q_F\mid X,Y)\ \le\ (|F|-1)\log z_\beta+
                      \beta \sum_{e\in\mathrm{tree}} E_* \phi(P_e).
\]
各项已给的父点转为电面时保持 Haar。由 \(\log z_\beta=-\frac D2\log\beta+O(1)\)
及单面矩，付完 \(\frac D2|F|\log\beta\) 后，该部分 \(L^1\) 至多
\(C|F|+C\log\beta\)。没有给每格小盒分配独立的均匀根。

最后 \(v^{-1}\log\det H_B\to b_3\) 由三个正弦基的 Riemann 和，
频率 \(\pi j_i/(l+1)\)，\(1\le j_i\le l\)。
零附近的对数按二幂壳的 \(O(h^3)\) 点数比例可和。
先让 \(\beta,L_i\) 趋无穷，再令 \(l\to\infty\)，即得 (17)。

## 3　读费用

单根给齐所有其他时间键，(18) 取 \(l=1\)，每点的行列式项为 \(\log 6\)。
因此
\[
 \frac1V\left(h(q\mid X,Y)-\sum_x h(q_x\mid X,Y,q_{\ne x})\right)
                      \to\frac D2(\log6-b_3)>0.                    \tag{19}
\]
这是同一后验内的对偶总关联。按整张热圆给定所有空间片时，
各层时间键条件独立，故有相同的逐层结果。该常数仅由 \(D\) 决定，
同维数 \(SU(2)\) 与 \(U(1)^3\) 在这一差值上不分开。
