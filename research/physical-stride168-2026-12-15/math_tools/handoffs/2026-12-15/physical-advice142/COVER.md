# 四道错开的断口足以给四只矩形室

下文为同轮 [AD1–16](README.md) 的几何加强，仍只用 FA1、原单面作用、连续群积 Haar 和同一普通历史。没有改变物理前缀或假设不同轴的编号互译。目标是把八室减少到四室。保留的代价是矩形室的三对侧面上，有些地方只给其中一部分墙。

## 1　位置和确切的壁

在四边 16 的同一普通圆上，取 \(0<a=r_0<r_1<r_2<r_3<r_4<2\) 且 \(a<1/8\)，留固定余量。例取 \(a=1/16,\ r_i=3i/8\)，\(i\ge1\)。各空间轴用相同四个断口位置 \(s_i=4(i-1)\)，\(1\le i\le4\)，圆距为 \(|\cdot|_{16}\)。记
\[
 d_i(x)=\min_{h=1,2,3}|x_h-s_i|_{16},\qquad
 C_i=\{|t|\le r_i,\ d_j(x)\le r_i\ \text{对每个 }1\le j\le i\}.
                                                               \tag{AC1}
\]
\(C_0\) 是整张初带。一个空间坐标最多照顾一个编号，三个坐标不能照顾四个，故 \(C_4=\varnothing\)。上一层的断口在以后各层略加宽。相邻层并非嵌套。

第 \(i\) 只开盒取全矩形
\[
 D_i=\{|t|\le r_i,\ d_i(x)\ge r_i\},\qquad
 W_i=C_i\cap D_i,\quad E_i=\partial D_i\setminus W_i,\qquad
 M_i=C_{i-1}\setminus C_i .                                     \tag{AC2}
\]
闭集取两个端点都在内的正向原边，壁只取各面内的切向边。在边集上作交差。\(D_i\) 的三根空间轴都取长度 \(16-2r_i\) 的完整长弧，时间取长度 \(2r_i\) 的短弧，故每只盒都可收缩。\(W_i\) 必在长弧端面上。事实上两个端点各须有一个空间坐标恰在当前断口的边界。若变化的坐标是唯一可能者，则一步不能从长弧此端跳到另一端。故总有共同静止的端点坐标使该边为切向。\(W_1\) 是三对全侧墙，\(W_2,W_3\) 只保留满足旧条件的部分，\(W_4\) 为空。余下侧面全部计入 \(E_i\)，不能免费删掉它们。

设 \(\ell=\min_i(r_i-r_{i-1})\) 并按相容整步取值，格距为 \(\tau\)。有
\[
 M_i\subset D_i\setminus\partial D_i,\qquad
 \operatorname{dist}_{\rm face}(M_i,E_i)\ \ge\ \ell/\tau-2.       \tag{AC3}
\]
第一式指内部**边**，允许某端点在墙上。证明取 \(M_i\) 中一条边，它的两个端点都满足上一层全部条件，故满足放宽后的旧条件。漏出 \(C_i\) 只能因为某端点 \(d_i>r_i\)。邻点 \(d_i\ge r_i\)，所以此边在 \(D_i\) 中，不在 \(W_i\)。对 \(E_i\) 中一条边，至少一个端点不在 \(C_i\)。若在时间端面上，则时间距 \(M_i\) 至少 \(\ell\)。若在某一侧面上，该端点 \(d_i=r_i\)，故有某个旧 \(j\) 使 \(d_j>r_i\)。因 \(d_j\) 对空间最大圆距为 1-Lipschitz，仍有至少 \(\ell\) 的间隔。取边中点最多损失一格，共面图每一步沿每根轴移动至多一格，得 AC3。尤其临近两条侧面交棱的部分没有零距漏口。

同一室的 \(V\) 仍在其时间外，\(C_i\) 只读盒外和 \(W_i\)。四维单面作用在给定切向壁后分开，得到
\[
 \rho(M_i\mid E_i,C_i,V)=K_i(M_i\mid E_i,W_i),\qquad
 C_{i-1}\subseteq M_i\cup C_i .                                 \tag{AC4}
\]
这就是 AD2，不要求任意两只 \(D_i\) 互不相交。若改用四组沿三轴同宽、同中心的断口，则 AC1 的末记录一般非空。若不逐层放宽早先的断口，AC3 中的空档就会消失。

## 2　四项上端足以排除原分支

取任意归一试律 \(G_i(dM_i\mid W_i)\)，可取给 \(W_i\) 的普通真实边缘。由 [FA5–6](../physical-faces141/README.md)，同一份场有
\[
 \begin{split}
 \Pr\left\{\sum_{i=1}^4\log {dK_i\over dG_i}(M_i)<L-\log6-4z\right\}
      &\le e^{-z}+O(e),\\
 \sum_{i=1}^4 I_\rho(M_i:E_i\mid W_i)&\ge L-O(1).
 \end{split}                                                      \tag{AC5}
\]
\(L=\log X\)，\(e\) 是 AD3 的错配上端。第一式用 FA1 的 \(p(V)\le3/X\) 在去掉 \(O(e)\) 质量后成立。故任意趋向无穷的 \(v_X\) 都有
\[
 \sum_{i=1}^4 \Pr\{\log(dK_i/dG_i)>L/4-v_X\}\ge1-o(1).
\]
候选矩形不必改变空间形状去寻找异常点，四只位置可以事前选定。单纯改变整壁的参考密度不自动改善 \(W_i\) 条件下的费用。

不筛时 [AD14–15](README.md) 的 \(i\) 只取 \(1,\ldots,4\)。按 \(C_i\) 的真实条件热浴计，四个慢窗截断计数的乘积仍至少为 \(\alpha_X X\)，概率趋一，对任意 \(\alpha_X\downarrow0\) 成立。筛选时取 AD4–10 的 \(N=4\)，为区分几何半径，以下用 \(k_i\) 代替秩阈 \(r_i\)。令 \(0<\varepsilon<10^{-4},\ e\le\varepsilon\lambda_1\lambda_2\)。有
\[
 \boxed{\quad
 \prod_{i=1}^4 k_i\le {\varepsilon^8\over4a_0}X\lambda_3\lambda_4
     \ \Longrightarrow\ \sum_{i=1}^4w_i\ge1-100\varepsilon .
       \quad}                                                     \tag{AC6}
\]
取 \(b=\lceil k_1/\varepsilon\rceil,\ \xi=e^{-z}=\varepsilon,\ 
 \eta_i=\varepsilon\lambda_i,\ R_i=k_i/(\varepsilon^2\lambda_i)\) 于 \(i=3,4\)。AD11 左端至多 \(4a_0\prod k_i/(\varepsilon^5\lambda_3\lambda_4)\)，右端为 \(\varepsilon^3 X\)。AD8 的放弃和误认费用逐项按 AD12 算即可。特别有
\[
 \begin{gathered}
 \lambda_1=\lambda_2=C X^{-1/2},\qquad
 \lambda_3=\lambda_4=X^{-b'},\qquad k_i=\lfloor c X^{a'}\rfloor,
 \qquad 4a'+2b'=1,\quad a',b'>0 .
 \end{gathered}                                                     \tag{AC7}
\]
先取 \(C\) 充分大、\(c>0\) 充分小，后沿层取列。可同时用 \(a'=b'=1/6\)。按原通过质量平均，四室中至少一室出现 \(c X^{1/6}\) 个近单位方向，亏损至多 \(O(X^{-1/6})\)。对应的内退热浴变分窗由 AD16 给出。这个结论比把四个事件各按边缘概率相乘要弱，但不需要额外假设。

同一删后记录可把 AD2 的 \(E_i\) 换成任意真正分开 \(M_i,V\) 的中间截面。**不得**在 AC5 里同时只保留那张截面和原来的 \(W_i\) 而丢掉 \(C_i\) 的其余边，除非仍能证明 AC4 的第一式。AC5 给的是自己的墙，AC6 的谱则用整个删后记录。

## 3　整盒在改周期以后仍须付费

再用 [CP2、CP5](../physical-compression129/README.md) 的同史紧形状假设。对 \(i\le3\) 可以在 \(W_i\) 中附加一只固定正边长的四维闭小立方 \(T_i\)，位于 \(C_i\) 内、\(D_i\) 外。取中心 \(t=0,\ x_j=s_j\) 对 \(j\le i\)，其余坐标任取，半边长 \(r_i/4\)。用 \(W_i^+=W_i\cup T_i\)，而 \(W_4^+=\varnothing\)。各 \(D_i\cup T_i\) 在四个轴上都留有空弧，空间轴分别可在第 \(i\) 个断口内挑避开小立方的空档。AC4 不变，FA5 允许分母用 \(W_i^+\)。也可以不加小立方。

固定首层这套原盒及边的实际大小，在 \(k=o(X)\) 个二进层后，放入边长 \(16u_{n+k}\) 的**普通**大圆，各盒可分别平移、换轴，不要求四者联合转移。大圆的预测律记为
\[
  G_i^+=\rho_{n+k}(M_i\mid W_i^+),\qquad
  J_i^+=\log\frac{dK_i(\cdot\mid E_i,W_i)}{dG_i^+}(M_i),\qquad
  [x]_L=\min\{L,\max\{0,x\}\}.
\]
把同一个 \(G_i^+\) 冻结在小圆的 AC5 里。对每个 \(z>0\)，在小圆上
\[
 \Pr\Big\{\sum_i[J_i^+]_L<L-\log6-4z\Big\}\le e^{-z}+O(e).
\]
理由是只要某项截到上顶，总和已经达到 \(L\)，否则截掉负值只抬高和。按缺额积分，在小圆得期望和至少 \(L-O(1)\)。CP5 逐层只比较每个盒的有界读数，付 \(O(kL/X)\)。故
\[
 \begin{split}
 \sum_i E_{n+k}[J_i^+]_L
      &\ge L-O(1)-O(kL/X),\\
 \sum_i I_{n+k}(M_i:E_i\mid W_i^+)
      &\ge L-O(1)-O(kL/X),\\
 \sum_i \Pr_{n+k}\{J_i^+\ge L/4-v_X\}&\ge1-o(1)
                 \qquad(v_X\longrightarrow\infty).              \tag{AC8}
 \end{split}
\]
第二行因大圆上 \(K_i\) 仍为真内桥，\(E_{n+k}\exp(-J_i^+)=1\)，每室去负尾至多一。第三行先在小圆用 AC5 再逐个转移事件。AC8 不声称在大圆中四项之和仍以高概率达线，更没有把小圆的后验认作大圆的真分母。对任意同一大圆中可容纳的有限组首层，可以同时用这一结论，只需按 CP5 的次序先做好整组有限层的相容细化。AD4 的实际筛选若依赖绕满的 \(C_i\)，不能用本节的改周期结论。
