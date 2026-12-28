# 沿时间连续重抽后的有限点联合律

本页加强 [LINES (37)](LINES.md)。采用 [README (1)](README.md) 的条件。
给整只真圆的全部空间片 \(\mathcal X\)，独立重抽两次时间键。
选 \(1\le\ell\le n\) 条连续不同的缝。
预先选定有限个相异空间点，允许随格变化。按子列分成有限簇，
簇内相对位移固定，簇间格距趋无穷。每簇选一根，按固定有限空间路
从根走到各点 \(x_i\)，在时间 \(j\) 的运输为 \(L_{j,i}\)。
记
\[
 p_{j,i}=L_{j,i}q_{j,x_i}L_{j+1,i}^{-1},\qquad
 U_i=p_{0,i}\cdots p_{\ell-1,i},\qquad R_i=U'_i U_i^{-1}.
\]
中间的标架恰好相消。因此 \(R_i\) 是两条真实时间柱相对积，搬到初片的簇根。
不混同于逐步相对积按原顺序相乘。

## 1　结论

取任意有限个 \(SU(2)\) 酉不可约表示 \(\rho_i\)，
\(\rho=\bigotimes_i\rho_i\)，\(T_{i,a}\) 为第 \(i\) 因子的单位虚四元数导数。
令 \(G_{ik}=g(x_i-x_k)\) 于同簇，异簇取零，
\[
        H_\rho=-\sum_{i,k,a}G_{ik}T_{i,a}T_{k,a}\succeq0 .
\]
若 \(\ell/\beta\to\tau<\infty\)，则外层 \(L^1\) 中
\[
 \boxed{\quad
 E[\rho(\mathbf R)\mid\mathcal X]\ \longrightarrow\
 \begin{cases}
  e^{-\tau H_\rho},&\displaystyle\prod_i\rho_i(-1)=+1,\\
  0,&\displaystyle\prod_i\rho_i(-1)=-1 .
 \end{cases} \quad}                                                \tag{40}
\]
中心作用按标量相乘。奇扇区逐格严格零，因为任一步可将整层时间键变号。
等价地，取从单位元出发、生成元为
\(\sum_{i,k,a}G_{ik}\mathcal D_{i,a}\mathcal D_{k,a}\) 的群上扩散，
\(\mathcal D\) 为左乘导数，时间为 \(\tau\)，再给所有点同乘一个独立公平符号。
该扩散也可由每小步左乘指数高斯定义，李代数协方差为 \(2G\otimes I_3\)
乘步长。Taylor 展开后在每个表示上的一步均值为
\(I-H_\rho\,dt+o(dt)\)，独立相乘给上式。紧性保证子列极限，
表示系数的乘积包含矩阵坐标多项式，故决定概率律。条件下对任意连续函数
也有外层 \(L^1\) 收敛，由一致逼近即可。异簇间扩散独立，公平符号仍共用。

若 \(\ell/\beta\to\infty\)，各点联合趋于**独立 Haar**。
确实每簇 \(G\succeq I/12\)，由自由核 Fourier 分母至多 12 及各点不同。
故只要有一个非平凡因子，\(H_\rho\) 正定。
保留前 \(\lfloor T\beta\rfloor\) 步，余下用收缩，最后让 \(T\to\infty\)。
以下证明 (40) 的偶扇区。

## 2　同一组逐步群元适用于所有表示

简记单步条件核 \(M_j^\rho=E[\rho(\mathbf p_j)\mid\mathcal X]\)。
先给出两个估计，误差对步号一致。第一，
\[
 M_j^\rho(M_j^\rho)^*=I-\epsilon^2 H_\rho+o_{L^1}(\epsilon^2).      \tag{41}
\]
确实左边是单步相对积的条件表示均值。令
\(\sigma_i=\operatorname{sgn}s_{x_i}\)，把单步相对积各乘 \(\sigma_i\) 后取小半球对数，
再用 \(L_{j,i}\) 搬回。由 (23) 和 (24)，换成共同符号只有 \(o(\epsilon^2)\)
的例外概率。各对数 \(v_i^\circ\) 交换重抽次序时变号，且
\[
 E|v_i^\circ|^2=O(\epsilon^2),\quad E|v_i^\circ|^4=o(\epsilon^2),
 \quad
 \epsilon^{-2}E[v_i^\circ(v_k^\circ)^*\mid\mathcal X]\to 2G_{ik}I
                                \quad\text{于外层 }L^1 .
\]
理由是半球对数与 \(s v\) 之差为 \(O(|v|^3)\)，再用 (7)、(23)；
同簇各固定路径组成的闭路趋平，异簇用 \(g\) 趋零。
三阶绝对矩由 Cauchy 为 \(o(\epsilon^2)\)。
对 \(\exp(\sum_{i,a}v_{i,a}^\circ T_{i,a})\) 展开到二阶即得 (41)。

第二，可在辅助概率空间对每步选一组群元 \(\mathbf h_j\)，
同时对预先指定的有限批偶表示有
\[
 M_j^\rho=(I-\epsilon^2 H_\rho/2)\rho(\mathbf h_j)
                                      +o_{L^1}(\epsilon^2).         \tag{42}
\]
取第三份独立条件抽样 \(\mathbf p^0_j\)。对
\(\mathbf p_j(\mathbf p_j^0)^{-1}\) 逐点如上取半球对数 \(\mathbf V\)，
记 \(\bar{\mathbf V}\) 为给定 \(\mathcal X,\mathbf p_j^0\) 后的条件均值，
取 \(h_{j,i}=\exp(\bar V_i)p_{j,i}^0\)。
设 \(T(V)=\sum_{i,a}V_{i,a}T_{i,a}\)，用 \(E_0\) 表此条件期望。
二阶展开得
\[
 M_j^\rho\rho(\mathbf h_j)^*
   =I+\tfrac12\{E_0 T(V)^2-T(\bar V)^2\}
                                      +o_{L^1}(\epsilon^2).
\]
乘积中一阶项相消，同一共同符号在偶表示上消掉，异号例外按 (24) 计。
花括号为 Hermitian，平方范数的期望由四矩控制为 \(o(\epsilon^2)\)。
所有余项一致有界，故平方同样为 \(o_{L^1}(\epsilon^2)\)。
乘以伴随后对比 (41)，即得 (42)。
这里 \(\mathbf h_j\) 的定义没有读表示，后面可同时用于两点基本表示和待测表示。

## 3　真矩形迫使近点的累积旋转同步

先取同簇 \(i,k\) 的基本与共轭两点表示，其余取平凡。
写 \(e=I_2\) 为半迹范数单位向量，
\(H_\rho e=2a e\)，其中 \(a=3(g_3-G_{ik})\)。
记 \(P_r=M_0^\rho\cdots M_{r-1}^\rho\)，
\(B_r=\rho(\mathbf h_0\cdots\mathbf h_{r-1})\)。
对 \(0\le r\le\ell=O(\beta)\) 一致地，
\[
                 E|P_r^*e-e^{-ar/\beta}e|^2=o(1).                 \tag{43}
\]
确实 (41) 给一步算子范数 \(1-a/\beta+o_{L^1}(\beta^{-1})\)，
故 \(E\|P_r\|^2\le e^{-2ar/\beta}+o(1)\)。
而 \(E\operatorname{Re}\langle e,P_r e\rangle\) 正是沿簇根两条短路相接的真矩形读数，
按 [LINES (35)](LINES.md) 为 \(e^{-ar/\beta}+o(1)\)。
若 \(r\) 有界，直接用固定路趋平。对任意反例子列取 \(r\) 有界或发散即可得一致性。
两式展开平方给 (43)。

令 \(y_r=P_r^*e\)。由 (42)、(43) 及 \((H_\rho-2a)y_r=o_{L^1}(1)\)，
\[
 y_{r+1}=(1-a/\beta)\rho(\mathbf h_r)^*y_r+o_{L^1}(\beta^{-1}).
\]
逐次累加给 \(y_r=e^{-ar/\beta}B_r^*e+o_{L^1}(1)\)。
再用 (43)，得 \(B_r^*e=e+o_{L^1}(1)\)。
这恰为第 \(i,k\) 点各自累积的群元之差在基本矩阵范数下趋零，
误差对步数一致。只用逐个步数的期望上端，不需要随机路径上所有前缀的最大值。

## 4　乘回一般表示

仍记 \(P_r,B_r\) 为待测表示的相应积。同簇累积群元可在 \(L^1\)
中换成同一个根群元。\(H_\rho\) 对每簇的共同旋转不变，
因为颜色按正交基求和，且簇间 \(G_{ik}=0\)。
故 \(B_rH_\rho B_r^*=H_\rho+o_{L^1}(1)\) 一致。
由 (42)
\[
  P_{r+1}B_{r+1}^*
      =(P_r B_r^*)(I-H_\rho/(2\beta))+o_{L^1}(\beta^{-1}).
\]
至多 \(O(\beta)\) 步，故 \(P_\ell B_\ell^*\to e^{-\tau H_\rho/2}\) 于 \(L^1\)。
乘以伴随给 \(P_\ell P_\ell^*\to e^{-\tau H_\rho}\)，左侧恰为 (40) 的条件均值，
所有辅助抽样已消去。

## 5　正时长的条件密度及任意历史下的长柱

对固定点数 \(k\) 和任意固定整数 \(r\ge0\)，若 \(0<\tau<\infty\)，
(40) 可加强为条件密度的 \(L^1(C^r)\) 收敛，密度相对各点积 Haar。
若 \(\ell/\beta\ge1\)，记条件密度为 \(p_{\mathcal X}\)，则甚至有
\[
 \sup_{\mathcal X}\|p_{\mathcal X}-1\|_{C^r}
                   \le C_{k,r}e^{-c\ell/\beta}.                    \tag{44}
\]
(44) 只需 \(\beta\ge1,\ 1\le\ell\le n\)、周长至少三、各点相异。
它对一份时间柱积 \(\mathbf U\) 的条件密度也成立。不需面尾、小盒或长宽比假设。

证明用一次单点条件重抽。以非负整数 \(m_i\) 标记维数 \(m_i+1\) 的不可约表示，
令 \(m=\max_i m_i\ge1\)。在一步条件分布中再给除达到最大值的一点之外的时间键。
该点分布正比于 \(\exp(\kappa\operatorname{Re}(qg^{-1}))\)，其中
\(0\le\kappa\le6\beta\)，因为恰有六根空间边。其表示均值的算子范数为
\(I_{m+1}(\kappa)/I_1(\kappa)\)，在零点取连续延拓。
这由 \(SU(2)\) 角测度 \((2/\pi)\sin^2\theta\,d\theta\)
和角色 \(\sin((m+1)\theta)/\sin\theta\) 直接积分。
沿用 [第 97 轮 LOCK §1](../../2026-12-13/physical-positive97/LOCK.md)，
对 \(b_j=I_{j+1}/I_j\) 有
\(0<b'_j=1-b_j^2-(2j+1)b_j/\kappa\) 于正轴。
故 \(b_j\le\exp[-\operatorname{arsinh}((2j+1)/(2\kappa))]\)。
先用单调性取 \(\kappa\le 6\beta\) 上的最大值，再积分其余时间键，得
\[
 \|M_j^\rho\|_{\rm op}\le \prod_{s=1}^m b_s(6\beta)
       \le \exp[-c m\min(m/\beta,1)]\le e^{-cm/\beta}.
\]
各点不需互不相邻。两侧标架只作酉乘法。
按层合成后，一份积的系数范数至多 \(e^{-cm\ell/\beta}\)，
两份相对积有其平方。每个群导数只增加 \(C_k m\) 的因子，
因为第 \(m_i\) 个表示是基本表示的 \(m_i\) 次对称幂。
在 Peter–Weyl 反演中，计入迹、维数和同一 \(m\) 的多重指标，
非平凡部分的 \(C^r\) 范数由
\(C_{k,r}\sum_{m\ge1}(m+1)^{3k+r}e^{-cm\ell/\beta}\) 控制。
在 \(\ell/\beta\ge1\) 得 (44)，在 \(\ell/\beta\to\tau>0\)
则可按一致绝对收敛将 (40) 逐项反演。

这只刻画给全空间片历史后剩余的时间柱随机性。
完整片的中性可观测量在这项重抽下逐场不变，故独立 Haar 极限本身不给它们的衰减。
