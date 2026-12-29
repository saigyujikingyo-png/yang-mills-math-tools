# 第 282 轮　一个中片、三次切割与一对四向分离的盒

2026-12-29。四维各向同性基本表示 \(SU(2)\) 原 Wilson。[输入与限序](math_tools/handoffs/2026-12-15/physical-slab282/INPUT.md) · [原片细分](math_tools/handoffs/2026-12-15/physical-slab282/Setup.md) · [横向比较](math_tools/handoffs/2026-12-15/physical-slab282/Two.md) · [定量版](math_tools/handoffs/2026-12-15/physical-slab282/Rate.md) · [一份共同报告](math_tools/handoffs/2026-12-15/physical-slab282/Common.md) · [生成与多次试验](math_tools/handoffs/2026-12-15/physical-slab282/Generate.md) · [反查](math_tools/handoffs/2026-12-15/physical-slab282/Sharp.md)。

**结论。** 沿普通 S1 同一历史的无界热秩支取空间与时间均为一的普通圆。用立方短圆的逆纯度 \(X=K(1)^2/K(2)\to\infty\)，记 \(L=\log X\)。固定 \(d=1,2,3\)。在一个中片上作 \(d\) 次交错切割，另取两个在时间和前 \(d\) 个空间方向上均分开的盒。每次切割都允许知道两张完整时间端片。每一项读真信息密度和真交换对数中较小者，截在 \([0,L]\)。在**同一份原场**上
\[
     \boxed{\qquad S_{\rm box}+\sum_{j=0}^{d-1} S_j
                     \ge L-o_{\Pr}(L).\qquad}                      \tag{SG1}
\]
单中片和双中片都可用 B277.4。下文先用 P277.6，另给[只用 B277.4 的证明及定量误差](math_tools/handoffs/2026-12-15/physical-slab282/Posterior.md)。分割、留缝、两个盒的位置均可预先固定。用于实测的分数不读隐号。

* 取 \(d=1\)，只要一次桥和一对两向分离的盒。阈值 \((1-\epsilon)L/2\)，两项至少一项的两个读数同时过线，概率趋一。[SC3](math_tools/handoffs/2026-12-15/physical-slab282/Sharp.md) 说明若换成两个连通活动段，只凭同样的时间正半群与横向分离信息，原处一刀有正概率漏检。用[两次连通切法](math_tools/handoffs/2026-12-15/physical-slab282/Two.md)又可补上。
* 取 \(d=3\)，只用三次桥和一对四向都分离的可收缩盒。阈值 \((1-\epsilon)L/4\)，四项的过线概率之和至少 \(1-o(1)\)。捡出的那一项可依样本而异。可把小盒在各方向的宽度预定得任意小，切割次数仍为三。
* 记 \(I_j\) 为第 \(j\) 刀的条件互信息，\(I_{\rm box}\) 为盒间互信息。则 \(I_{\rm box}+\sum I_j\ge L-o(L)\)。若在每条发散列上能证一组预定检验的和至多 \((1-\delta)L\)，\(\delta>0\) 固定，便排除该支，包括 [A277.4](math_tools/handoffs/2026-12-15/physical-peakrelay277/README.md) 的全零动量计重堆积。**这些 Wilson 上端未证。**
* 取 #277 的普通峰圆，给原全片报告非空后，SG1 仍成立。计算分数和重抽仍用该峰圆的**未筛选**律。故在未筛选峰圆的成功概率至少 \(1/2-o(1)\)。不把短圆与峰圆的未截断互信息直接互换。

## 1　怎样在原场取数

空间坐标模一，空间正边按起点归入半开段。先取 \(a=1/32\)，
\[
       F=(x_0,x_{3a}),\qquad
       Y=x_a\quad\text{或}\quad Y=(x_a,x_{2a}).
\]
两个盒时间支架分别取
\([13/128,14/128]\)、\([15/128,16/128]\)，完全在桥外。若需缩小，可在上述区间内取固定正宽二进子段。第一盒取前 \(d\) 个空间坐标属于 \([0,1/4)^d\) 的全部片内空间正边，另一盒各移 \(1/2\)，其它轴绕满。空间盒宽也可用任意固定 \(\eta=2^{-a_0}\)，整数 \(a_0\ge2\)。以实际边支架计，充分细格仍保留正余量。

以 \(\eta\) 为格距，\(j=0,\ldots,d\) 的第 \(j\) 套网格沿这 \(d\) 根轴同时平移 \(j\eta/4\)。各轴上到此套最近网线的距离都至少 \(\eta/16\) 时归 \(H_j\)，都至少 \(\eta/32\) 时归 \(G_j\)。余下空间轴不设网。边界相等时上述规则优先。则
\[
 H_j\subset G_j,\quad \bigcup_{j=0}^d H_j=\mathbb T^3,\qquad
 {\rm dist}(H_j,G_j^c)\ge\eta/32 .                                \tag{SG2}
\]
确实每根轴使该点不在核心里的坏偏移至多一个。\(G_j\) 中的各小格沿每一切分方向都有固定宽缝。

令 \(E_0\) 是整张中片的空间位置。对 \(j<d\)，在 \(E_j\) 内令
\[
  A_j=E_j\cap H_j,\quad B_j=E_j\setminus G_j,\quad
  C_j=E_j\cap(G_j\setminus H_j),\quad
  E_{j+1}=B_j C_j,\quad T_j=A_j C_j.                               \tag{SG3}
\]
并写 \(T_d=E_d\subset G_d\)。串写表示并。各步只给 \(F,C_j\)，**此前移走的边全部积分**，\(C_j\) 内可有许多连通分量。下文区域也表示对 \(Y\) 的相应限制。桥端点给定后，中片的真密度分别正比于
\[
       W_a(x_0,y)W_{2a}(y,x_{3a}),\qquad
       W_a(x_0,y_1)W_a(y_1,y_2)W_a(y_2,x_{3a}).
\]
实际真转移已积分时间键。保留两个端片时开桥与整个补弧条件独立。

用 [SL2–3](math_tools/handoffs/2026-12-15/physical-slab282/Setup.md) 的一般读法。给 \(Z=(F,C_j)\) 后记 \(p\) 为 \(A_j,B_j\) 的条件密度。两盒则 \(Z\) 为空。给定第一份场，再从 \(p\) 独立重抽一对 \(A',B'\)，记
\[
 D=\log\frac{p(A,B)}{p_A(A)p_B(B)},\qquad
 D_\times=\log\frac{p(A,B)p(A',B')}{p(A,B')p(A',B)},\qquad
 S=\min(L,\max(0,\min(D,D_\times))).
\]
不同检验间不要求重抽相互独立。各自给第一份场后须有指定真律。若只测交换对数可用四个未归一权。给第一份场后 \(E(D-D_\times)_+\le3\)。以 \(R_i(t)=E(1-e^{t-D_{\times,i}})_+\) 记截断交换拒绝量。对任意固定 \(0<\epsilon<1\)，在短圆上
\[
      R_{\rm box}(t)+\sum_{j<d} R_j(t)\ge1-o(1),\qquad
      t=(1-\epsilon)L/(d+1).                                    \tag{SG4}
\]
这由 SG1 用半个 \(\epsilon\) 即得。特别可以把 \(t\) 改成任意固定常数。

## 2　同一组理想片与真实信息密度

在 [SL6](math_tools/handoffs/2026-12-15/physical-slab282/Setup.md) 理想律 \(P\) 里，隐号 \(J\) 在 \(N=X+O(L^4)\) 个值上均匀。给号后各张片独立同律。每张的分布对本次几何用到的固定有限有理平移不变，所用平移可事先加入 W2 的投影。对数均为自然对数，\(H=\log N=L+o(1)\)。在短圆上把 \(Q\) 取为未筛选真律，在峰圆上取原非空条件律。原格全部分数均按相应未筛选律 \(\mu\) 定义。只在 SL6 规定的那些原片上比较 \(P,Q\)。若需任意固定有限组有理位置，可在共同细网中增加预定分母。

对双中片，SL6 给 \(H_P(J\mid Y)+H_P(J\mid F)=o(L)\)。对于单中片，一条证明是用 P277.6 的最后求和
\[
 \frac1{|I|}\sum_{i\in I}\nu_i^0\{J_{\rm one}\ne i\}
       = O(cL^{-4/3}+X^{-1/2}).
\]
固定平移平均只付 \(O(X^{-1/2})\)。单片错率趋零，按有限字母的错位编码即得同样的熵界。端片仍有两张。这里用到了实际短时正核，热谱单独不能产生上述原片号。

在两盒时间段各取 \(k\) 份同型观察 \(R,R'\)，每份保留与中片相同张数，每张取宽 \(\eta\) 的终区模板。按号后，各份是独立重复。对任意固定大整数 \(r\)，由 [BR13](math_tools/handoffs/2026-12-15/physical-slab282/Common.md) 可预定 \(k\le2^{r-1}\)，同时满足
\[
       I_P(J:R\mid R')\le H/r,\qquad
       I_P(J:V\mid R)\le H/r                                      \tag{SG5}
\]
对每个终区 \(T_j\) 中任一格的任意部分 \(V\) 成立。确实将 \(V\) 向上扩大成一份完整模板即给上端。\(k\) 只在证明中使用，选择前可把全部候选时间位置都准备好。

令 \(\sigma(E)=i_P(J:Y_E\mid R)\)。[BR14](math_tools/handoffs/2026-12-15/physical-slab282/Common.md) 对 SG3 的每一刀逐点给
\[
  i_P(A_j:B_j\mid C_j,F)\ \ge\
   \sigma(E_j)-\sigma(E_{j+1})-\sigma(T_j)-e_j,\qquad
     e_j\ge0,\quad E_P e_j=o(L).                                 \tag{SG6}
\]
这些式子给的是同一份 \(R\)，每个 \(\sigma\) 只读原号与指定限制，因而中间项精确消去。

现在证明可以把每个 \(\sigma(T_j)\) 拆成格内项。沿一根轴把格分成两组 \(U,V\)，每组都能放在一个闭带中，两侧间隙为正。由条件独立，
\[
 \sigma(UV)=\sigma(U)+\sigma(V)+i_P(U:V\mid J)-i_P(U:V\mid R).        \tag{SG7}
\]
最后一个信息密度只付负部，均值至多一。第三项用 [SL7](math_tools/handoffs/2026-12-15/physical-slab282/Setup.md) 换成给 \(F\) 的信息密度，四份差项的绝对值各自均值至多 \(H_P(J\mid F)+2\)。将这个给 \(F\) 的信息密度换成真短圆的信息密度，只比较四个边缘的对数。短圆与理想律的 TV 为 \(o(1)\)，峰圆非空时理想表与同层短圆理想表相差的号只有 \(O(L^4)\) 个。两处都能作此比较。由 [BR3–4](math_tools/handoffs/2026-12-15/physical-slab282/Two.md)，真短圆该条件互信息为 \(o(L)\)。因此第三项正部是 \(o_{\Pr}(L)\)。此处不把 TV 用作无界 KL 期望的连续性。按各轴逐个二分，一共至多 \(\eta^{-d}-1\) 次，全部间隙在本层限前固定。这一步使任意有限小格数都只需同一刀。

## 3　单份付清共同信息

合并 SG6–7。取 \(j=0,\ldots,d\) 的全部终区，至多 \(B=(d+1)\eta^{-d}\) 个小格。再用
\[
   \sigma(Y)=H-i_P(J:R)+\log P(J\mid Y,R),\qquad
   i_P(J:R)=i_P(R:R')+i_P(J:R\mid R')
\]
及 SG5，得
\[
 \sum_{j<d}i_P(A_j:B_j\mid C_j,F)+i_P(R:R')
        \ge L-E-o_{\Pr}(L),\quad E\ge0,\quad
 E_P E\le (B+1)H/r+o_r(L).                                      \tag{SG8}
\]
最后一个对数所付均值至多 \(H_P(J\mid Y)\)。每份正部的期望至多互信息加一。按 SL7 前的换律引理改用 \(\mu\) 的各个密度，固定 \(r\) 时只涉及有限边缘。改回真第一份 \(Q\)，在完整两盒上使用 \(E_\mu\exp(i_\mu(R:R')-D_{\rm box})=1\) 与 \(Q\le C\mu\)。再将每个 \(D\) 换成 \(\min(D,D_\times)\)，总下端只损 \(O_{\Pr}(1)\)。各自截断后的和至少为总和截断。先取原限和物理层限，最后令 \(r\to\infty\)。这证明 SG1。其证明还给出不截断下端
\[
                 D_{\rm box}+\sum_{j<d}D_j\ge L-o_{\Pr}(L).       \tag{SG9}
\]
在 \(d=1\) 时也可压缩一半后重复两次原连通图案，取终区宽 \(5/16\)，两盒宽 \(3/8\)，见[交错反查](math_tools/handoffs/2026-12-15/physical-slab282/Local.md)。三维的网格分法为避免各母区分别计费，允许每个试验有多块共同活动区。没有宣称单只活动小格本身就得付 \(L/4\)。

## 4　对生成方案的限制

在 [SG10–15](math_tools/handoffs/2026-12-15/physical-slab282/Generate.md) 中，按时序给每段开桥分配一刀，给出所有时间端片、所有本刀的公共区后，才逐段给每一对原读数。生成器可以复用编号，也可读全部已公开记录。若输出律与未筛选短圆记录律的重叠 \(\int\min(dP,dQ)\) 有固定正下端，最坏对数预算至少 \(L-o(L)\)。若同层短圆的 \(I_{\rm box}=o(L)\)，则[一只未筛选长圆](math_tools/handoffs/2026-12-15/physical-slab282/Long.md)强制至少 \(L^{7/3}\) 量级。此处增长的是同史真实圆上的必要资源，未得生成器上界。

[固定和平均费用](math_tools/handoffs/2026-12-15/physical-slab282/Quantum.md)也涵盖两端持有量子记忆并相互通信。[I1–3](math_tools/handoffs/2026-12-15/physical-slab282/Information.md) 把平均成本按重叠部分逐项分开，给出初态谱尾的必要质量。[交叉核查](math_tools/handoffs/2026-12-15/physical-slab282/Crosscheck.md)记录峰支的量词与定量误差。完整的解析推导与[有限复算](math_tools/handoffs/2026-12-15/physical-slab282/INPUT.md)分列。
