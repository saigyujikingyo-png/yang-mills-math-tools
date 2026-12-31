# 把三条推导接在同一批原号上

2026-12-17。沿 [INPUT (29)、(54)–(60)](../physical-stride168/INPUT.md)。原四维基本 \(SU(2)\) 各向同性单面 Wilson，同一普通 S1 无界列。先固定各有限物理布局和精度，依原序加细、扩盒，再增长物理层。此页把 \(Z_*=XL^2\) 写全，和热配分区分。令 \(\ell=\log X\)，\(p(s)=\Pr(A(U_0)\ne A(U_s))\)，这里 \(s\) 为原 \(H_0\) 扩散时钟。每轮整色逐对保和用 [SC2](../physical-scales159/README.md) 的颜色和原 (29)。两份起点独立，核作用在同一双副本概率空间上。

## 1　先审正窗的两条排除证明

[EX96–109](../physical-press169/TRIPLE.md) 只需 B1、B11 或 CF1 的确定平移选择。另读 [EX110–118](../physical-press169/FOUR.md) 时用 B12 的固定正宽比较。这里按四项误用风险复核。

* **跨面等式。** \(Z=(1-\theta)x+\theta y+\sqrt{\theta(1-\theta)/\beta}N\)。\(\lvert Z-x\rvert^2/\theta+\lvert Z-y\rvert^2/(1-\theta)=\lvert x-y\rvert^2+\lvert Z-(1-\theta)x-\theta y\rvert^2/(\theta(1-\theta))\)。条件密度的常数与场无关，故内外预测在同一个原分母下作条件期望。内边界的两根向外时间键也在内腿内。不能把 \(Z\) 当成只在一张裸空间片上加噪。
* **带外权的方向。** 若 \(Y\) 是所有这些切口以外的非负有界量，给定内端层、桥、外端层的从内到外三次预测在乘 \(Y\) 后仍是原预测，因 \(Y\) 在各自分隔之后。以 \(H''=g\) 的凸函数计，负二倍热速率给 \(g|\nabla\pi|^2\)。跨 \(k\) 的和用相邻预测的望远镜消去，不能在各缝换 \(Y\)。同带源的错误位不在外侧，先给 \(Z\) 换为 \(1-\pi\)。两种读法都得到 \(1-t\) 的权。这是对数试函数有效的原因。
* **三带真迹。** 对固定 \(j\) 的三次稀有插入，空间片必须相同，读数不必互相独立。一次 \(\sum_j\|K_{h,k,j}\|_{\rm HS}^2\) 用 \(W^2\le2WV+(W-V)^2\)，最后一项只加一份。三处保留的总平方上端为 \(C/(\varepsilon X)\) 再乘 \(\sqrt\tau\)。两处没有这一个因子。三张取平均的位置独立于原场，所乘的三段读数在同一原场上。四带法中，给一段求导时用余下三段，同一个 \(\tau\) 要同时筛除四处坏号。
* **辅助谱域。** 三带法以 \(r(x)=\min(x,X/R)/x\) 先作全谱截平，法向是精确梯度。用确定时带权及其正交补同时在一形式上展开，梯度换向只产生相邻边权差平方。权在硬号读取边为零，给这些边后分部。四带法不需要一形式。两者均无随机截断 \(\chi\) 的交换假设。原 (58) 的四项与 \(A_{1b}\) 仍须同时保留。若用 \(R=X\)，EX108 的三笔平方费用依次是 \(O(X^{-3/4}),O(1/\ell),O(X^{-1/8})\)，另有 \(O(X^{-3/8})\) 的坏号端。四带法的 \(\sqrt{\tau}/\varepsilon^2=4 X^{-1/10}\)，坏号数 \(O(X^{7/10})\)。

因此在上述条件下
\[
 \boxed{\quad
 \sum_j\langle I_j,\min(Z_*H_0,X/R)I_j\rangle\le C/\log R
       \quad(R\ge2),\qquad
 p(s)\le {Cs\over Z_*\log(s/L^2)}\quad(s\ge 2L^2).
 \quad}                                                        \tag{QT31}
\]
取 \(s=Z_*\) 排除原 (60) 的固定正失配支。若 \(\sigma>0\) 固定，则 \(\inf\{s:p(s)\ge\sigma\}\ge c_\sigma Z_*\ell\)，空集视为无穷。原有 \(p(s)\le C/X\) 仍在 \(s\le2L^2\) 使用。若某固定正谱窗只含少数根，QT31 并不说其为空。

## 2　原号上的统一慢谱，不损失长时下端

记 \(J\) 为下述好号集，\(P_J\) 是系数坐标投影。用 \(R=X\) 的 EX116，取点规和全平移不变的互斥平台 \(h_j\)，记 \(a_j=I_j/\sqrt{p_j}\)。固定 \(0<\omega<1\)，可去掉 \(O(X^{7/10}+\omega X)\) 个号，使 \(J\) 上任意向量 \(z\) 同时有
\[
 \begin{split}
 a(z)&=\sum_{j\in J}z_j a_j,\qquad
 H(z)=\sum_{j\in J} z_j h_j/\sqrt{p_j},\\
 \|a(z)-H(z)\|^2&\le C\|z\|^2/(\omega X),\qquad
 \|\mathcal DH(z)\|^2\le C\|z\|^2/(\omega Z_*\ell).             \tag{QT32}
 \end{split}
\]
这就是 EX117 的两笔逐列估计。取足够小的固定 \(\omega\) 即可留任意固定比例。还可按原 EX118 同时保留与 \(\mathsf A'\) 的共同误差。若要 \(|J|=X-o(X)\)，可令 \(\omega\downarrow0,\ \omega\ell\to\infty\)。

令 \(H^o=\mathbf1_{[0,\tau]}(H_0) H\)，\(\tau>0\) 取 [OD51](../physical-order166/README.md) 的共同阈值。截高部分的平方不超过 \(C/(\tau\omega Z_*\ell)\)，故仍有 QT32 两式，且
\[
            (H^o)^*G_{\rm hb}H^o\preceq C I/(\omega Z_*\ell),
          \qquad G_{\rm hb}=\sum_e(1-E[\cdot\mid U_{e^c}]).
                                                               \tag{QT33}
\]
只在低带使用 OD51，不将每根单球的最坏对数 Sobolev 常数强行除以 \(\beta\)。

任一整色的双副本核记为 \(T\)。将 \(a\otimes a\)、\(H^o\otimes H^o\) 限到反对称系数，分别记为 \(B,B^o\)。\(B\) 是等距，标准列即原 \(b_{jk}\)。由 [D2](../physical-dirac168/REPLICA.md) 及 QT33，
\[
 \|B-B^o\|_{\rm op}^2\le C/(\omega X),\qquad
 (B^o)^*(1-T)B^o\preceq C I/(\omega Z_*\ell).
\]
在 \(I-T\) 的谱上截去 \(D/(\omega Z_*\ell)\) 以上部分，利用 \(\|\Pi_{>d}B\|\le\|B-B^o\|+\|\Pi_{>d}B^o\|\)，再以 [SC4](../physical-scales159/README.md) 扣尽固定空间，得到
\[
 \boxed{\quad
 B^*\mathbf1_{[1-D/(\omega Z_*\ell),\,1)}(T) B
       \succeq[1-C/D-C/(\omega X)-C X^2 e^{-cL^4}]I .
 \quad}                                                        \tag{QT34}
\]
SC4 用在原 \(B\) 的列组合，因给定原场只亮一个有序号对，\(\|Bz\|_\infty\le CX\|z\|\)。整色固定空间包含于单对固定空间。无需对低谱截断后的 \(B^o\) 作逐场有界假设。每个颜色可取同一 \(J,D\)，不要求四个谱投影交换。单份 \(H_0\)、\(G_{\rm hb}\) 也有相应估计，去常数时把系数限制到 \(\sum\sqrt{p_j}z_j=0\)。单份两个核的固定标量均为常数，因有限格原密度处处正，逐边条件不变即分别不读每根边。

取 \(\omega\) 足够小、\(D\) 足够大，均固定。QT34 对同一批原号上**所有反对称组合**保留固定正比例。故对所有 \(m\ge0\) 同时有
\[
 \begin{aligned}
  B^*(T^m-\Pi_{\rm fix})B&\succeq c_\omega
                  \exp[-C_\omega m/(Z_*\ell)] I,\\
 &\Gamma_m\ge c\exp[-C m/(Z_*\ell)],\qquad
 1-\Gamma_m\le C p(m).
 \end{aligned}                                                   \tag{QT35}
\]
第一式按 \(m=0\) 也使用同样去固定投影。第二式左侧对好号求迹，坏号及固定项按非负性舍去。同一编号的两符号票始终扣掉末号互换。右侧按 [SH38](../physical-shell169/DUAL.md)，小 \(m\) 也可只用 D2 和 OD51 作谱截断后取三角。若 \(\Gamma_m\le C' X^{-\kappa}\) 且 \(\kappa>0\) 固定，便须
\[
                  m\ge c_\kappa XL^2(\log X)^2 .               \tag{QT36}
\]
同理 \(p(s)\) 对应的原号中心化回归平方从同一量级以前不能降到 \(O(X^{-\kappa})\)。对任意时长，\(1-p(s)=\sum_j\langle I_j,e^{-sH_0}I_j\rangle\)；扣平衡值 \(\sum p_j^2\)，限制到 \(J\) 的去均值方向并按 \(\min_{j\in J}p_j\) 计即可。注意若用的是 \(E\|E[I\mid U_s]-p\|^2\)，上述时长须写 \(2s\)。

**典型能壳。** \(\mathfrak E=S(U)+S(U')\) 在 \(T\) 下严格不变。乘上 [SH30](../physical-shell169/SHELL.md) 的典型能壳指示，与 \(T\) 及所有谱投影交换，在 QT34 右端至多再扣 \(C X^2e^{-cL^2}\)，因为原 \(Bz\) 有上述 \(L^\infty\) 上端。故剩下的极慢根不能仅归因于 D1 的小能量稀壳。该结论是**在典型壳并集上的积分估计**，尚未在每个壳的条件谱上给出同样计数。由 SH30–36，线性面波本身有按系数平方归一的一步正损失，分母仍需控制。

## 3　原平台有同时的逐边 KL

对 EX116 的正号平台，取 \(t_0=\max(1,2\log(1+\beta)/\tau)\)、\(V_j=e^{-t_0H_0}h_j\)，再取 \(\widetilde w_j=\Phi(V_j)^2\)，台阶 \(\Phi\) 同 [CT43](../physical-cut169/CLOCK.md)。因为 \(h\) 逐点非负且和不超过一，\(V\) 也如此。由
\[
 E\sum_j|V_j-h_j|^2\le t_0\sum_j\|\mathcal D h_j\|^2
       =O(t_0/(Z_*\ell))
\]
及当前限序，所有好号中至少一个新平台与原硬号不一致的概率为 \(O(1/X)\)。在 [CT42](../physical-cut169/CLOCK.md) 中，高带用
\[
 \beta\sum_j\|\mathcal D\mathbf1_{(\tau,\infty)}(H_0)V_j\|^2
       \le \beta e^{-2\tau t_0}\sum_j\|\mathcal D h_j\|^2 .
\]
此处 \(\beta e^{-2\tau t_0}\le 1\)，低带不增。于是
\[
 \boxed{\quad
 \rho\{\exists j\in{\cal J}:\widetilde w_j\ne I_j\}
       + L^2\ell\sum_{j\in{\cal J}}
       \left(\|\mathcal D\sqrt{\widetilde w_j}\|^2+
                         \sum_e d_e(\widetilde w_j)\right)\le C/X .
 \quad}                                                        \tag{QT37}
\]
此处 \({\cal J}\) 为 EX116 好号，还没作固定比例筛选。按逐号再筛时要用**误差计数和**。除去 EX116 的异常场，\(h_j=I_j\) 对所有好号成立；有一个新台阶出错至少花固定的欧氏平方。每场原独热和新平台各至多有一个正号，故差号数至多二。按 CT43–44 即得对任意预定小比例删号后的同一批
\[
 E_{\widetilde\xi_j}[-\log P_j(U)]
                \le {C'(s+N/L^4)\over Z_*\ell},                  \tag{QT38}
\]
其中 \(\widetilde\xi_j=\widetilde w_j\rho/E\widetilde w_j\)，\(P_j(U)\) 是以 \(U\) 起步的原扩散总时 \(s\)、逐边真热浴总根次 \(N\) 按预定次序交错、在指定的观察时刻都留在新闭支撑的概率。连续监督适用原扩散段。时间和根数按各自原单位计算。还没证明对于这批同一平台有全体多尺度盒的同样改进。

## 4　收束和下一项反证

QT31–38 只用了 S1 在无界列上给出的 B1、B11、B12、FO1 及上述有限格输入。在 S1 每个无界子列，若能独立找一列 \(m=o(Z_*\ell^2)\) 使 \(\Gamma_m=O(X^{-\kappa})\)，则与 QT35–36 矛盾。也可找 \(m=o(Z_*\ell)\) 且有固定正比例的**原号**发生有符号损失，与 QT31、35 矛盾。两个目标不同。不能用任意线性面波的静态方差代替这批真号，也不能把所有原号先改成只读压缩报告的标签。排除 S1 无界子列以后还要处理 S1 本身和有界秩时的物理接口。
