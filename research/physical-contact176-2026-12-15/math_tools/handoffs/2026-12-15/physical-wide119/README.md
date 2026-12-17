# 第 119 轮　两端片读出宽带标签与原热浴的慢空间

## 1　结论、量词与已有上界

取 [#118 C2–C4](../physical-label118/CIRCLE.md) 的同一普通 Wilson 圆、空间形状、完整 Gauss 转移与全部上游条件，特别假定普通 [S1](../physical-spectra116/RECORDS.md)。圆周为一，空间与时间用相同物理尺度 \(u_n=2^n u_0\)，可取空间 \(u_n(4,8,32)\) 或同一历史的一只立方圆。保留原群、忠实表示、整数重数与标记、真实格基、共同四体积减法和原相接口。先固定每个有限物理前缀，依原历史加细、扩原外盒，最后才沿物理序列放大。以下研究
\[
  X=K(1)^2/K(2)\longrightarrow\infty,\qquad L=\log X .
\]
\(K\) 是所用空间上首根归零的普通热迹。由 [#107 (3)–(4)](../../2026-12-14/physical-mark107/README.md)，此处 \(X=X_n+O(1)\)，\(X_n\) 是标准空间上的量，且 \(X_n=O(1+n)\)。

取 \(0<s\le1/4\)，允许 \(s^{-3}=o(L)\)，实际格上选近邻整步。长 \(s\) 的闭带可读全部原场，含时间边。本页的标签只读闭带的**两个端点空间片**。记 \(X_t\) 为时刻 \(t\) 的配置。在每个有限格可取同一可测函数 \(a(x,y)=a(y,x)\)，只读规不变资料，取 \(m=X+O(1)\) 个值，记 \(A_t=a(X_t,X_{t+s})\)。有仅依赖共同上界的常数 \(C\)，记
\[
 \mathcal A=\exp\!\left[C\left(s^{-3}+
                       \frac{L}{\log(2+L)}\right)\right]=X^{o(1)} .
\]
以下增大 \(C\) 可吸收固定倍数及 \(L\) 的固定幂。按原先后限有
\[
 \boxed{\begin{aligned}
 &\sup_{t,t'}\Pr\{A_t\ne A_{t'}\}\le \mathcal A/X,\qquad
          \max_j|m p_j-1|=o(1),\\
 &\chi^2(p\Vert U_m)=m\sum_j(p_j-1/m)^2\le\mathcal A/X ,
       \qquad p_j=\Pr\{A_t=j\}.
 \end{aligned}}                                                     \tag{W1}
\]
\(U_m\) 为均匀律。特别，标签边缘的总变差至多 \(X^{-1/2+o(1)}\)，熵亏至多 \(X^{-1+o(1)}\)。上确界取同圆上的任意一对实际时刻，不把所有时刻同时无错当成 W1。对预定 \(k\) 个时刻，至少 \(1-(k-1)\mathcal A/X\) 的概率同号。有限格上还可用全时刻的众数作严格时间平移不变的标签，与任一固定时刻错配至多 \(2\mathcal A/X\)，因为平均离众数的比例至多为两独立均匀时刻的错配率。平票按固定顺序解决。

另有以下五个结论。

* 对任意 \(k\) 条带，带长与带间空弧各至少为 \(s\)，给定第一带能读到的标签，**各带全部原场**的条件总相关至多 \(k\mathcal A/X\)。§6 给同一套条件律的显式混合，前向相对熵也在这个量级。可把每条带缩到它所含的任意读数。
* 在 [#109 B1](../../2026-12-14/physical-bath109/CHAIN.md) 的真实局部热浴上，取 \(s=1/4\)。记 \(b\) 为相碰速率上界，\(d_{\rm b}\) 为该页划段数。则 \(bX^{-1+o(1)}/d_{\rm b}^2\) 的谱窗必须容纳 \((1-o(1))X\) 维。若只检验两端片的动力学，原热浴扩散时间前后的联合律与两独立副本的最优等先验来源错分率至多 \(X^{-1+o(1)}\)。仅需有界来源位，不必知道类别。§7 另给全场只保留两张冻结片的真条件重抽版本。
* §8 在一族具有全部正时间转移的对称链上证明，任意两条正距带即使读完带内的时间历程，错配也可被迫至少为 \(c/X\)。这说明 W1 的 \(X\) 指数不可再提高。这里仍有次幂因子损失。
* §9 用局部平滑同时控制圆上所有带和整个连续热浴时段。当更新块的时间支撑占圆周的比例趋零时，带可以取任意固定正宽。存在 \((1-o(1))X\) 个互斥的深区，每区平衡质量 \((1+o(1))/X\)，从各区条件平衡启动，首次有一带不再明显指向该编号的平均时间至少为 \(d_{\rm b}^2 X^{1-o(1)}/b\)。W36 给出各区容量的总上端。
* §10 的 W39 取真实混合权，把各个可见带的联合总变差压到 \(Ck\mathcal A/X\)。W40–W41 给两次真桥抽样的热浴检验，W42 直接比较原热轨道上的换箱率和同一构形的对径异箱率。这三式都允许用一个固定粗分箱的异常变化作排除见证。

**与已有结果的区别。** [#110 C4–C7](../physical-arc110/CLASSES.md) 和 [#118 C5–C10](../physical-label118/CIRCLE.md) 在单片得到对数级错配、原热浴慢窗与分点片的条件近似。[#111 E1–E6](../physical-cross111/ERASE.md) 给定全部分点后用真桥补全，将同阶误差带入删带比较。[#111 C3](../physical-cut111/README.md) 用两端预测读出一支半移奇的慢量。本页先在固定带宽上证明任意向量预测的二阶误差，再递归处理没有得到标签的部分，使接近整个热秩的偶方向都能在同一短带上读出。单片的 [R23a](../physical-rate118/README.md) 障碍依然成立。必要结构本身未排除真实历史上的高秩分支。

## 2　正核与弧上的二阶估计

### 2.1　记号与有限格输入

在原格上把时间以圆周为单位。按 [#118 C2](../physical-label118/CIRCLE.md) 对一步首根归零转移作共同标量平移，取
\[
 W_t=e^{ct}T_t,\qquad c=\log[K(1)/K(2)],\qquad Z(t)=\operatorname{Tr}W_t .
\]
\(Z(1)=X\)。以下只有在时间为实际整数步时才用 \(W_t(x,y)\ge0\)。\(W_0=I\)。零谱方向在任一正时长上贡献零。记 \(e^{t\lambda_i}\) 为各热根，取 \(\lambda_i\ge-1\) 的谱投影 \(P\)，\(m=\operatorname{rank}P\)。若要求各标签对预定有限有理空间平移不变，也可按 [#118 C5](../physical-label118/CIRCLE.md) 再取相应平移不变子空间。删去的有界能窗维数为 \(O(1)\)，在下述中间根数中另计。由同页 C2–C4，
\[
 \begin{gathered}
 m=X+O(1),\qquad c=O(1),\qquad
 \sum_{i\in P}\lambda_i^2+\left|\sum_{i\in P}\lambda_i\right|=O(1),\\
 |Z(v)-X|+\|W_v-P\|_{\rm HS}^2\le C e^{C v^{-3}},\qquad
 \|W_v\|_{\rm op}\le C\qquad (s/4\le v\le 2).
 \end{gathered}                                                     \tag{W2}
\]
只用有限个时间及其外侧割线。若需要连续的一致热界，先用短端的中心差控制 \(\lambda<-1\) 的尾，再用窗内平方和。因 \(s^{-3}=o(L)\)，需要的最短正时间最终长于 \(2^{1-n}\)。先选定物理层，实际格上 W2 的常数可放大固定倍。所用投影或标签无需在格距趋零时逐点收敛。连续配置空间的核、有限秩投影迹密度及条件积分均按 [R24–R26](../physical-rate118/README.md)。本文中的 \(Z\) 已作此处的共同标量平移。

令
\[
 U=W_s,\qquad B=W_{1-3s},\qquad J=UB=W_{1-2s},
 \qquad V=UJ=W_{1-s},\qquad D=V-U,\qquad
 K_*=1+C e^{C s^{-3}} .
\]
\(B,J,V\) 均与 \(P\) 相距有界的 Hilbert–Schmidt 范数，\(U\) 与 \(P\) 的平方误差及 \(\|D\|_{\rm HS}^2\) 至多 \(K_*\)。下面用 \(C\) 表示与 \(s\) 无关的共同常数。核乘积默认算子乘法，逐点乘用 \(\circ\)。四个点 \(x,y,z,w\) 在实际圆上的间隔依次为 \(s,s,1-3s,s\)。真联合密度为
\[
                  X^{-1} U(x,y)U(y,z)B(z,w)U(w,x).                \tag{W3}
\]
\(U\circ V\) 是一条带的两端未归一联合密度。即使 \(U\) 不是概率转移，W3 也准确成立。

### 2.2　任意有界向量读数

取有限维实向量 \(f(x,y)=f(y,x)\)，\(|f|\le1\)，维数任意。记 \(G_i=U\circ f_i\)，并定义
\[
 \mathcal E(f)=\frac X2 E|f(x,y)-f(y,z)|^2,\qquad
 \mathcal R(f)=\sum_i\|G_i(1-P)\|_{\rm HS}^2 .
\]
以下三式的常数均不依赖字母数。
\[
 \boxed{\quad K_*+\mathcal E(f)\asymp K_*+\mathcal R(f).\quad}   \tag{W4}
\]
若 \(g\) 也满足相同限制，\(H_j=U\circ g_j\)，则
\[
 \sum_{i,j}\|G_iH_j-U\circ(f_i g_j)\|_{\rm HS}^2
                    \le C[K_*+\mathcal E(f)+\mathcal E(g)].       \tag{W5}
\]
对同一 \(f\) 的任意两个时间平移，
\[
         X E|f_t-f_{t'}|^2\le C[K_*+\mathcal E(f)] .               \tag{W6}
\]

**证明。** 点态三角不等式给 \(\sum_i\|G_i h\|^2\le\|U|h|\|^2\)，故 \(\sum_i G_i^2\preceq C I\)。同理可对 \(H_j\) 用此界。若 \(|v(x,y)|,|u(x,y)|\le1\)，比较两种权有
\[
 \|U\circ v-V\circ u\|_{\rm HS}^2
       \le C\left[\int UV\,|v-u|^2+\|D\|_{\rm HS}^2\right].        \tag{W7}
\]
此处 \(\int UV\,h\) 指 \(\int U(x,y)V(x,y)h(x,y)\,dx\,dy\)，向量核用分量平方和。因两权逐点非负，\(|U-\sqrt{UV}|, |V-\sqrt{UV}|\le |D|\)，即得 W7。

给定 \(x,y\)，相邻带 \(f(y,z)\) 的条件均值乘 \(V(x,y)\) 是 \((J G_i)(x,y)\) 各分量。由 Jensen 和 W7，
\(\sum_i\|(1-J)G_i\|_{\rm HS}^2\le C(K_*+\mathcal E(f))\)。
在 \(\lambda<-1\) 上 \(1-J\ge1-e^{-1/2}\)，删去的有限维用 \(\sum G_i^2\preceq C I\)。这就给 W4 的一向。

反向令 \(F=\sum_i G_i^2,\ F'=\sum_iG_i B G_i\)。W3 展开给
\[
 \begin{split}
 \mathcal E(f)
 &=\int UV\,|f|^2-\operatorname{Tr}(JF)\\
 &=\langle D,U\circ |f|^2-F\rangle_{\rm HS}
                    +\operatorname{Tr}[(1-U)(1-J)F] .           \tag{W8}
 \end{split}
\]
最后一项为**正号**，因为 \(1-J=-D+(1-U)(1-J)\)。在 \(P\) 内，两因子的乘积逐根至多 \(C\lambda_i^2\)，在其余方向至多为常数，故该项至多 \(C[1+\mathcal R(f)]\)。

\(F'/V\) 是给定 \(x,y\) 后的 \(\langle f(y,z),f(w,x)\rangle\) 的条件均值。它和 \(|f(x,y)|^2\) 的平方差按 W3 付至多 \(8\mathcal E(f)/X\)，因为两侧邻带各付一次。W7 因而给
\[
 \|U\circ|f|^2-F'\|_{\rm HS}^2\le C(K_*+\mathcal E(f)).
\]
又由块行乘块列的 Cauchy 不等式，
\[
 \|F'-F\|_{\rm HS}^2\le
       \left\|\sum_iG_i^2\right\|_{\rm op}
                  \sum_i\|(B-1)G_i\|_{\rm HS}^2
              \le C[1+\mathcal R(f)] .
\]
末步写 \(B-1=(B-P)+(P-1)\)，只用固定正时长的 \(\|B-P\|_{\rm HS}\)。将两式代回 W8，吸收 \(\mathcal E(f)/2\) 即证 W4。这里没有按字母数相加同一个标量误差。

对 W5，\((G_i B H_j)/V\) 是给 \(x,y\) 后 \(f_i(x,w)g_j(z,y)\) 的条件均值。两向量的张量积在单位球上改变时，差的范数至多为两份差范数之和。按 W7 及 Jensen 付 \(C[K_*+\mathcal E(f)+\mathcal E(g)]\)。将 \(B\) 换成 \(1\) 的附加平方误差至多
\(C\sum_j\|(B-1)H_j\|_{\rm HS}^2\)，再用 W4。

两条不交带的补弧长记为 \(v,w\ge0,\ v+w=1-2s\)。两带向量内积期望乘 \(X\) 是 \(\sum_i\operatorname{Tr}(G_i W_v G_i W_w)\)。与相邻时的差按转移谱展开为
\[
 \tfrac12\sum_{i,p,q}|(G_i)_{pq}|^2
       (e^{v\lambda_p}-e^{v\lambda_q})(e^{w\lambda_p}-e^{w\lambda_q}).
\]
该式写的是相邻内积减分开的内积，非负。在 \(P\) 内用 \(C(\lambda_p^2+\lambda_q^2)\)，碰到外部则直接用常数，合计 \(O(1+\mathcal R(f))\)。零时长取单位算子。若两带交叠，再选第三条与二者都不交的等长带，应用二次三角不等式即可。这证明 W6。

## 3　阈值、近投影和秩的计数

### 3.1　从条件概率到标签

设 \(y_i\ge0,\ \sum_i y_i\le1\)，仍为端点交换不变的可测函数。记 \(G_i=U\circ y_i\)。假设有正半定算子 \(J_i\)，\(\operatorname{Tr}J_i=1\)，满足
\[
      K_*+\mathcal E(y)+\sum_i\|G_i-J_i\|_{\rm HS}^2\le A .
\]
对每个 \(i\)，在 \(4/5,9/10\) 中选择距 \(J_i\) 的谱至少 \(1/20\) 的阈值 \(q_i\)。可行是因为 \(J_i\) 的谱中大于 \(1/2\) 的根至多一份。给 \(y_i>q_i\) 报 \(i\)，其余报零。至多一个 \(i\) 通过，记这一分类的独热向量为 \(h\)。则
\[
                    \mathcal E(h)\le C A .                       \tag{W9}
\]

取 \(\delta=1/100\)，令 \(\phi_i\) 在距 \(q_i\) 至多 \(\delta\) 内为一，距 \(q_i\) 达 \(2\delta\) 以后为零，中间线性。记 \(H_i=U\circ\phi_i(y_i)\)。向量 \(\phi(y)\) 的模至多一，且 \(\mathcal E(\phi(y))\le\delta^{-2}\mathcal E(y)\)。用 W5 只留 \(i=j\) 的项，再以 \(J_i\) 替换 \(G_i\)，得
\[
         \sum_i\|H_iJ_i-U\circ(\phi_i(y_i)y_i)\|_{\rm HS}^2\le C A.
\]
另一方面
\[
 \tfrac1{20}\|H_i\|_{\rm HS}\le\|H_i(J_i-q_i)\|_{\rm HS}
 \le 2\delta\|H_i\|_{\rm HS}
          +\|H_iJ_i-U\circ(\phi_i(y_i)y_i)\|_{\rm HS}.
\]
故 \(\sum\|H_i\|_{\rm HS}^2\le C A\)。用 \(UV\le(3U^2+D^2)/2\) 的逐点式，落入任一阈值小区间的真概率至多 \(C A/X\)。若两邻带均不落入，分类变化须有某分量改变至少 \(2\delta\)。用 \(\mathcal E(y)\) 得 W9。这一步保留了概率向量的**平方**误差。

### 3.2　硬标签的秩

对任一互斥穷尽的分类 \(h\)，含尚未解决的零类，仍以 \(h_i\) 表示独热分量。记
\[
 H_i=U\circ h_i,\quad A=K_*+\mathcal E(h),\quad
 B_i=\mathbf1_{(1/2,\infty)}(H_i),\quad r_i=\operatorname{rank}B_i,
 \qquad p_i=X^{-1}\int UV\,h_i .
\]
\(H_i\) 自伴、逐点非负，允许有负特征值。由 W4、W5，
\[
 \sum_i\|H_i(1-P)\|_{\rm HS}^2+
 \sum_{ij}\|H_iH_j-\mathbf1_{i=j}H_i\|_{\rm HS}^2\le C A .
                                                                    \tag{W10}
\]
还有
\[
 \boxed{\begin{aligned}
 &\sum_i\|H_i-B_i\|_{\rm HS}^2+
       \left\|P-\sum_iB_i\right\|_{\rm HS}^2\le C A,\\
 &\left|m-\sum_i r_i\right|
       +\sum_i(\sqrt{Xp_i}-\sqrt{r_i})^2\le C A .
 \end{aligned}}                                                     \tag{W11}
\]
第一项逐根用 \(|x-\mathbf1_{x>1/2}|\le2|x-x^2|\)。为估计投影和，重复 W8 中对 \(F,F'\) 的估计，此时 \(|h|^2=1\)，所以 \(\|U-\sum_i H_i^2\|_{\rm HS}^2\le C A\)。由 \(B_i\preceq4H_i^2\) 得 \(\|\sum_i B_i\|_{\rm op}\le C\)。对
\(\sum_i(B_i^2-H_i^2)=\sum_i[B_i(B_i-H_i)+(B_i-H_i)H_i]\)
用块行与块列的范数比较，得第一行。又
\[
 \sum_{i\ne j}\operatorname{Tr}(B_iB_j)
         \le16\sum_{i\ne j}\|H_iH_j\|_{\rm HS}^2,\qquad
 \sum_i\operatorname{Tr}[(1-P)B_i]\le4\sum_i\|H_i(1-P)\|_{\rm HS}^2.
\]
展开 \(\|P-\sum B_i\|_{\rm HS}^2\)，扣掉这两项即给秩的偏差。每标签的两个平方根分别是
\(\|\sqrt{UV}\circ h_i\|_{\rm HS}\) 和 \(\|B_i\|_{\rm HS}\)，用逐点 \(|\sqrt{UV}-U|\le|D|\) 即得末项。

对未解类可取真正的子投影
\[
 R=\mathbf1_{(1/2,\infty)}(P H_0 P)\le P,\qquad
 \|H_0-R\|_{\rm HS}^2\le C A,\qquad
 r=\operatorname{rank}R\le4\|H_0\|_{\rm HS}^2.                     \tag{W12}
\]
确实 W10 先给 \(P H_0 P\) 与 \(H_0\) 的平方误差，两者的算子范数有界，再按 W10 的幂等误差逐根截断即可。

## 4　未解类仍能按相对秩重新划分

只用 [#118 R14](../physical-rate118/README.md) 估计整个 \(P\)，会在每次划分时重新支付全部 \(m\) 个方向。这里对 W12 的 \(R\) 只支付它自己的维数。置
\[
 D_0=\sqrt L,\qquad N_0=C e^{D_0},\qquad
  \mathcal T(R)=\iint |R(x,y)|^2(1-t_{xy})\,dx\,dy ,
\]
其中 \(l(x)=R(x,x)\) 用有限秩基的平方和定义，\(h_x=R(x,\cdot)/\sqrt{l(x)}\)，\(t_{xy}=\langle h_x,h_y\rangle\)，零行略去。保持 W10–W12 的 \(A\)。有
\[
           \boxed{\quad \mathcal T(R)\le C(r/D_0+N_0+A).\quad}    \tag{W13}
\]

### 4.1　高能方向

令 \(f\) 为 \(R\) 像上的标准实高斯，\(C_R\) 为 \(|f|\) 扣均值后的协方差。由 [R14 的证明](../physical-rate118/README.md)，
\[
 \|C_R\|_{\rm op}\le c_*:=1-2/\pi,\qquad
 \operatorname{Tr}[(1-R)C_R]\ge c_* \mathcal T(R)/2,\quad
 0\le C_R(x,y)\le c_*\sqrt{l(x)l(y)}\,t_{xy}^2.                  \tag{W14}
\]
在每个固定物理层取真实整步时长 \(q\in[1/D_0,2/D_0]\)。\(T_q=e^{-cq}W_q\) 保持逐点非负，故
\[
 E\langle |f|,(1-T_q)|f|\rangle
          \le E\langle f,(1-T_q)f\rangle\le C r/D_0 .
\]
末步只用 \(R\le P\)，不要求 \(R\) 与转移交换。\(P^\perp\) 上 \(\lambda\le-D_0\) 的全部方向有 \(1-T_q\ge1-e^{-1}\)，其余方向至多 \(N_0\) 个。事实上 \(\sum_{\lambda<-1}e^\lambda=O(1)\) 来自 W2 在 \(v=1/2\) 的 Hilbert–Schmidt 估计，再加平移删去的 \(O(1)\) 项。于是
\[
                 \operatorname{Tr}[(1-P)C_R]\le C(r/D_0+N_0).
\]

### 4.2　已经读出的方向

令 \(Q=P-R,\ H=U-H_0\)。\(H\) 与 \(H_0\) 都逐点非负，算子范数有界。由 W12 和 W2，\(\|H-Q\|_{\rm HS}^2+\|H_0-R\|_{\rm HS}^2\le C A\)。以下 \(|R|\) 表示**核逐点取绝对值**。对任意非负 \(z\in L^2\) 有
\[
                 \langle z,C_R z\rangle\le c_*\||R|z\|^2 .       \tag{W15}
\]
确实令
\[
 M_z=\int z(x)\sqrt{l(x)}\,h_x\otimes h_x\,dx.
\]
W14 给左侧至多 \(c_*\|M_z\|_{\rm HS}^2\)。由于
\(\int l(y) h_y\otimes h_y\,dy=R\)，有
\[
 \|M_z\|_{\rm HS}^2=\int l(y)\|M_z h_y\|^2\,dy,\qquad
         \sqrt{l(y)}\|M_z h_y\|\le (|R|z)(y).
\]
这证明 W15。将 W15 对非负核 \(H\) 的各列积分，
\[
 \begin{split}
 \operatorname{Tr}(Q C_R)
   &\le 2c_*\|Q-H\|_{\rm HS}^2+2c_*\||R|H\|_{\rm HS}^2\le C A,\\
 \||R|H\|_{\rm HS}
   &\le \||R|-R\|_{\rm HS}\|H\|_{\rm op}+\|R(H-Q)\|_{\rm HS}.
 \end{split}
\]
末步用 \(RQ=0,\ \||R|-R\|_{\rm HS}\le2\|R-H_0\|_{\rm HS}\)。结合上一段与 W14 即得 W13。这里没有用 \(\operatorname{rank}Q\) 上控已读部分。

## 5　迭代至只剩次幂个例外

### 5.1　一次划分

从一组硬标签出发，保留已经读出的正编号。初始仅有零类。令 \(A=K_*+\mathcal E(h)\)。第一次可直接取 \(R=P,\ H_0=U\)，以后取 W12 的 \(R\)。若 \(r=0\)，未解部分的 \(\|H_0\|_{\rm HS}^2\le C A\)，直接停止。否则按 [#118 R6–R7 及 §5.1](../physical-rate118/README.md) 用 \(R\) 将单片分为 \(r\) 组，在 \(l\,dx\) 下各重一。以 \(M_i\) 记这些指示函数的乘法算子。有
\[
 J_i=R M_i R\succeq0,\quad \operatorname{Tr}J_i=1,\qquad
   0\le r-\sum_i\|J_i\|_{\rm HS}^2\le C\mathcal T(R).              \tag{W16}
\]
末项正是 \(R\) 核平方在跨组集合的积分。若字母有原子，可先附加单片独立均匀坐标作划分；等价地取 \(0\le M_i(x)\le1,\ \sum M_i(x)=1\)，表示该点被分入第 \(i\) 组的比例。下述弧标签仍是原两端的确定性函数。对实际 Wilson 格，使用非平凡紧连通 Lie 群的无原子 Haar 即可。需要同时平移不变时，可用空间基本面实特征标之和切分剩余不变集。它在原有限空间片上非恒实解析，水平集为 Haar 零集。两片的对称切分用该坐标在两片上的和。

在未解部分形成一组概率
\[
 K_i=H_0 M_i H_0,\qquad
       y_i(x,y)=h_0(x,y)\frac{K_i(x,y)}{(H_0^2)(x,y)} .           \tag{W17}
\]
分子分母均为逐点非负，后者是算子平方的核。分母为零时商取任意固定的概率向量。\(y\) 对两端对称。第一步的商可解释为给两端后，在长 \(2s\) 的实弧内重抽中点，读其所属组。以后要求这两段长 \(s\) 的子弧均在未解类，按同一核作条件重抽。这个解释只用于计算两端函数。W3 上实际受检带的宽度始终是 \(s\)，没有将宽 \(s\) 的弧的中点律与 W17 混同。

置 \(G_i=U\circ y_i\)，有
\[
 \begin{split}
 \sum_i\|G_i-K_i\|_{\rm HS}^2&\le\|H_0-H_0^2\|_{\rm HS}^2,\\
 \sum_i\|K_i-J_i\|_{\rm HS}^2&\le C\|H_0-R\|_{\rm HS}^2,\\
 \sum_i\|G_i-J_i\|_{\rm HS}^2+\mathcal E(y)&\le C A .
 \end{split}                                                       \tag{W18}
\]
首行逐格把两个核乘同一概率向量。次行拆成
\((H_0-R)M_i H_0+R M_i(H_0-R)\)，用 \(\sum M_i^2\preceq1\)。末行用 W10、W12、\(J_i(1-P)=0\) 和 W4。

按 W9 接收 \(y_i>q_i\) 的那些编号，移至新标签，其余未解点仍属零类。若两邻带的新分类不同，原分类不同或 W9 分类不同。故
\[
           A'=K_*+\mathcal E(h')\le C_1 A .
\]
未解时 \(\sum_i y_i^2\le 9/10\)，所以
\[
 \begin{split}
 \|H'_0\|_{\rm HS}^2
   &\le10\left(\|H_0\|_{\rm HS}^2-\sum_i\|G_i\|_{\rm HS}^2\right)
       \le C\left(\mathcal T(R)+\sqrt{r A}+A\right).
 \end{split}
\]
第二步在两个平方上用 W12、W16、W18。新秩由 W12、W13 及 \(2\sqrt{r A}\le r/D_0+D_0 A\) 给
\[
        \boxed{\quad r'\le C_2\left(r/D_0+N_0+D_0 A\right),
                       \qquad A'\le C_1 A .\quad}               \tag{W19}
\]
这个顺序使误差的迭代倍数与 \(D_0,s\) 及字母数都无关。

### 5.2　迭代深度、标签数与质量

取 \(j_*=\lceil6 L/\log L\rceil\)（只考虑充分大的 \(L\)）。由 \(C_2/D_0\le L^{-1/3}\) 和 \(A_0=K_*\)，W19 给
\[
 \max_{j\le j_*} A_j\le C_1^{j_*}K_*,\qquad
 r_{j_*}\le m e^{-2L}+2 C_2(N_0+D_0 C_1^{j_*}K_*) .
\]
可增大 \(C_1\) 至至少二。两者均至多 \(\mathcal A\)。提前停止也一样。最终未解类的 Hilbert–Schmidt 平方由 W12 至多 \(C\mathcal A\)，其 W11 秩至多 \(4\|H_0\|_{\rm HS}^2\)。

每个正编号只在一轮产生，以 \(i\) 记其产生轮次内的编号。最终 \(H_i\) 是在门槛 \(q_i\) 上的硬截取。由 W17–W18，
\[
      \|H_i\|_{\rm HS}\le\tfrac54\|G_i\|_{\rm HS}
                  \le\tfrac54(1+e_i),\qquad
           e_i=\|G_i-J_i\|_{\rm HS},\qquad
                   \sum_{\text{全部新编号}} e_i^2\le C\mathcal A .
\]
这里跨轮次的 \(G_i,J_i\) 各用当轮余项。因为 \(\sqrt2>5/4\)，若 \(r_i\ge2\)，
\[
 (1-5/(4\sqrt2))\sqrt{r_i}
               \le \|B_i-H_i\|_{\rm HS}+\tfrac54 e_i .
\]
按 W11 求和，所有 \(r_i\ge2\) 的总秩至多 \(C\mathcal A\)。故秩一的编号数为 \(m+O(\mathcal A)\)，其余编号的总概率至多 \(C\mathcal A/X\)。在秩一的编号中再删 \(|\sqrt{Xp_i}-1|>1/L\) 者，仅多删 \(O(L^2\mathcal A)\) 个，总概率相应上控。余下各编号满足 \(Xp_i=1+O(1/L)\)，且
\[
                     \sum_{\rm 留}(Xp_i-1)^2\le C\mathcal A .    \tag{W20}
\]

若余下数超过 \(m\)，多出的任意若干组也归入待重配部分。设留 \(k\le m\) 组，合计质量 \(p_{\rm keep}\)。给 \(m-k\) 个新编号各 \(1/m\)，留组的目标质量为
\(\widetilde p_i=p_i k/(m p_{\rm keep})\)。所需挪动总概率至多
\(C[(m-k)/m+1-p_{\rm keep}]\le C L^2\mathcal A/X\)。可在实际原两端的规不变、交换不变坐标上切分到这些目标，一端指示集合的变动概率加到 W6 即可。由 W20，重配后也有 W1 的平方上端。这证明 W1。有限原子表若不能切分，只保留 W20 的标签和一个余项，余项的概率 \(X^{-1+o(1)}\)，不声称有限原子都可均分。

**与单片的对齐。** 第一轮取 \(R=P\)，记初始单片等 \(l\) 质量分组为 \(C_i\)。此时还有
\[
 \sum_i\|P M_i P-M_i P\|_{\rm HS}^2
          =m-\sum_i\|P M_i P\|_{\rm HS}^2\le C\mathcal T(P).
\]
由 W18、\(\|U-P\|_{\rm HS}^2\le K_*\)，第一次的 \(y(x,y)\) 与 \(x\) 的单片独热标签在 \(U^2\) 逐点权下的平方误差至多 \(C(\mathcal T(P)+K_*)\)，换到 \(UV\) 仍同阶。第一次若没有读到这个标签，误差向量的相应分量至少 \(1/10\)。所以即使后续分轮重新编号，也能按排列与单片标签对齐，代价
\[
        \Pr\{A_t\ne C(X_t)\}
                   \le C(\mathcal T(P)+\mathcal A)/X .            \tag{W21}
\]
具体地，保住第一轮中最终保留者的编号，余编号任意配成排列，另计 W20 的删组及重配概率。为使用 [#118 C5](../physical-label118/CIRCLE.md) 的原速率，第一轮直接取该页的单片划分，得到任意固定 \(0<\varepsilon<1/2\) 下 W21 右侧至多
\(C_\varepsilon[c L^{-4/3}+X^{-1+\varepsilon}+\mathcal A/X]\)。
故原先的单片类别可以和新带的标签相联系，单片错配本身依然只用原上端。

## 6　整组时间带的条件近似

### 6.1　两片真联合律随间距的变化

记 \(Q_v=X^{-1}W_v\circ W_{1-v}\)，
\[
     \mathcal L(v)=\int Q_v(x,y)\log W_v(x,y)\,dx\,dy.
\]
每一固定有限 Wilson 格上，核连续严格正，故对数可积。下文只比较同一格的差。对 \(s\le v,w\le1-s\)，
\[
       \|Q_v-Q_w\|_1\le C K_*/X,\qquad
          |\mathcal L(v)-\mathcal L(w)|\le C K_* L/X .            \tag{W22}
\]
先将两核的逐点积在实际正核 \(W_s\) 处展开。二次项在一范数上由 W2 的 Hilbert–Schmidt 平方上控。线性项为 \(W_s\circ R\)，其中
\[
           R=W_v+W_{1-v}-W_w-W_{1-w}.
\]
\(R\) 的迹范数至多 \(C K_*\)。窗内正指数和的常数和一次项同消，逐根余项为 \(O(\lambda_i^2)\)；窗外用 W2 在各个半时长的尾端平方和，删去的 \(O(1)\) 个平移根也计入其中。对 \(R\) 作谱展开，逐个单位向量 \(f\) 用
\(\langle |f|,W_s|f|\rangle\le\|W_s\|_{\rm op}\)，得
\(\|W_s\circ R\|_1\le C\|R\|_{\rm tr}\)。这给第一式。估计迹范数用的半时长只需其谱值。

为比较对数，令 \(D_1(x)=e^c W_s(x,x)\)。半程 Cauchy 与谱序给
\[
   0<R_v(x,y):=\frac{W_v(x,y)}{\sqrt{D_1(x)D_1(y)}}\le1,\qquad
 E_{Q_v}R_v^{-1}\le
            \|W_{1-v}\|_{\rm op}\operatorname{Tr}(e^c W_s)/X\le C.
\]
对角用谱平方和定义，\(W_v\preceq e^c W_s\) 在此范围内成立。不同 \(v\) 有相同边缘，故 \(\mathcal L\) 的差可改用 \(\log R_v,\log R_w\)。取两律的共同部分 \(q=\min(Q_v,Q_w)\)，余质量 \(\Delta\le C K_*/X\)。在余质量上用刚才的指数尾，每端损失至多 \(\Delta\log(Ce/\Delta)\)。在共同部分，
\[
 \begin{split}
  \int q\log(R_v/R_w)
  &\le\int q(W_v/W_w-1)\\
  &\le \Delta+\int Q_w(W_v/W_w-1)
    =\Delta+[Z(1+v-w)-X]/X .
 \end{split}
\]
末式使用 \(1+v-w\ge2s\)。交换两时长即得 W22。这个证明没有使用对数核的逐格一致界，也没有在连续极限先分别取两个 \(\mathcal L\) 的极限。

### 6.2　可见带内部的全部坐标

围一圈依次取 \(k\ge2\) 条闭带 \(Y_i\)，宽 \(a_i\ge s\)，相邻空弧 \(g_i\ge s\)。闭带含端片和其中所有时间跳，完整保留。记 \(\mathcal I(Y)=D(\mathcal L_Y\Vert\prod_i\mathcal L_{Y_i})\)。有
\[
 \boxed{\quad
 \mathcal I(Y)=(k-1)\log X+
           \sum_{i=1}^k[\mathcal L(g_i)-\mathcal L(1-a_i)]
        =(k-1)\log X+O(k K_* L/X).
 \quad}                                                           \tag{W23}
\]
事实上带内路径权连同两端磁面半权在联合律与各单带边缘之积中逐带抵消。联合分子留下 \(k\) 条空弧，单带边缘各有一条补弧。标量平移按各自的实际弧长一起分配，故保留 \(X^{k-1}\) 的归一。该比较不对接触的无间距原片付熵。

从各带的起点和距起点 \(s\) 的那张片读 W1 的标签 \(A_i\)。记 \(A=A_1\)。用 \(H\) 表示离散熵，\(h_2\) 表示二元熵。由 W1，
\[
 0\le\log m-H(A)\le\chi^2(p\Vert U_m),\qquad
 H(A\mid Y_i)\le h_2(\mathcal A/X)+(\mathcal A/X)\log m .
\]
由 \(A\) 是 \(Y_1\) 的函数及相对熵链式法则，
\[
 \boxed{\quad E_A D\left(\mathcal L_{Y|A}\,\middle\|\,
             \prod_i\mathcal L_{Y_i|A}\right)
      =\mathcal I(Y)-\sum_{i=2}^k I(A:Y_i)\le k\mathcal A/X .\quad}    \tag{W24}
\]
如前可在 \(\mathcal A\) 中增大固定常数。W24 的条件标签**只有一个**。若带内只保留一张片或任意其它通道，仍可先把条件标签保留后再用数据处理。

也有用各带自身条件律的生成版本。记
\[
 \mu_i=\mathcal L_{Y_i},\qquad
 \widetilde\mu_{ij}=(1-1/m)\mathcal L(Y_i\mid A_i=j)+\mu_i/m .
\]
先均匀抽一个 \(j\)，再按 \(\widetilde\mu_{ij}\) 独立生成各带。带长相同时各端使用同一平移律。真联合相对于此生成律满足
\[
 \boxed{\quad D\left(\mathcal L_Y\,\middle\|\,
         \frac1m\sum_{j=1}^m\prod_i\widetilde\mu_{ij}\right)
                                      \le k\mathcal A/X .\quad}   \tag{W25}
\]
在真律中同时保留 \(A\)，在生成律中同时保留 \(j\)。相应相对熵精确为
\[
 \mathcal I(Y)-(k-1)H(A)+D(p\Vert U_m)
     +\sum_i E\left[-\log\big((1-1/m)\mathbf1_{A_i=A}+p_A/m\big)\right].
\]
一致时最后的单项只花 \(O(1/m)\)，错配时因 \(p_A\ge1/(2m)\) 最多花 \(2\log m+\log2\)，证明 W25。少量无条件律防止支持不相交时的无穷对数。W25 给前向相对熵，没有作反向相对熵比较。

## 7　同一原圆上的热浴检验

### 7.1　局部时间支撑与硬谱窗

取 \(s=1/4\)，原圆时间步数 \(\ell=8d\)。沿用 [#109 B1–B5](../../2026-12-14/physical-bath109/CHAIN.md) 的平衡可逆真条件热浴
\[
 H=\sum_D c_D(I-E[\cdot\mid U_{D^c}]),\qquad
 d_{\rm b}=\lfloor d/w\rfloor,\qquad
 b=1+\max_D\sum_{D'\sim D}c_{D'} .
\]
其中 \(1\le w\le d\) 为每块所占相邻时间层数上端，相碰包括公共边或共面，取最大值时补入单边作为被碰对象。\(H\) 始终是原场上的生成元。令
\[
          Y=(X_{-d},X_d),\qquad Y'=(X_{3d},X_{5d})
\]
此处下标为格步数。它们正好是 B3 允许的两组冻结片。记 \(F=e_{a(Y)},G=e_{a(Y')}\) 为独热向量，\(\|F\|_2=\|G\|_2=1\)。由 W1 与 B5 可取同一线性平滑 \(h\)，使
\[
 \|F-h\|_2^2+\frac{d_{\rm b}^2}{b}\langle h,Hh\rangle\le C\mathcal A/X .
\]
原场从平衡出发，以 \(\omega_\tau\) 标记热浴时间 \(\tau\) 后的样本。用 \(1-e^{-x}\le x\) 和收缩性，
\[
 \boxed{\quad
 \Pr\{a(Y(\omega_\tau))\ne a(Y(\omega_0))\}
   =\langle F,(1-e^{-\tau H})F\rangle
   \le C(1+b\tau/d_{\rm b}^2)\mathcal A/X .
 \quad}                                                           \tag{W26}
\]
这包括 \(\tau=d_{\rm b}^2 X^\beta/b,\ 0\le\beta<1\) 的任意固定 \(\beta\)。

还可同时处理整个指标函数空间。第 \(i\) 类的条件错配记为 \(\epsilon_i=\Pr\{a(Y')\ne i\mid a(Y)=i\}\)。删去 \(\epsilon_i>\theta:=L^2\mathcal A/X\) 的类别，按 W1 至多删 \(O(X/L^2)\) 个。\(Y,Y'\) 在同圆上可交换。对余下指标的任意线性组合 \(f\)，
\[
  E|f(Y)-f(Y')|^2\le4\theta\|f(Y)\|^2 .
\]
应用 B5 于每个单位向量，取 \(\delta=bL^4\mathcal A/X\)，得到
\[
       \sup_f\|(1-\mathbf1_{[0,\delta/d_{\rm b}^2]}(H))
                       f(Y)\|^2\le C(1+b/\delta)\theta=o(1).
                                                                    \tag{W27}
\]
取上确界时 \(\|f(Y)\|=1\)。由此谱窗上端为 \(b X^{-1+o(1)}/d_{\rm b}^2\)，其中至少有 \((1-o(1))X\) 个线性独立方向。可另去掉常数方向。没有要求热浴谱为离散谱。

按 W21 还能把同一个谱窗投影回单片。再删去
\[
 \Pr\{a(Y)\ne C(X_{-d}),\
             i\in\{a(Y),C(X_{-d})\}\}>L^{-2/3}/X
\]
的编号。由 W21 这至多删 \(O(X L^{-2/3})\) 个。对所有余下系数，单片组合与相同系数的两端组合之差的平方范数至多是后者平方范数的 \(C L^{-2/3}\) 倍。故 W27 的近等距性也对这些单片指标张成的整个空间成立。这里的误差是 \(o(1)\)，并没有把 W26 的 \(X^{-1+o(1)}\) 翻转上端直接归给单片。

### 7.2　只保留两张片的真条件热浴

允许一个平衡更新保持任意一对相距 \(1/4\) 圆周的预定完整片，其他部分可全部更新。例如冻结这两张片，把两条开弧和各自全部时间键按原作用的真条件律独立重抽。设读数仍为固定的 \(a(Y)\)。将它与冻结对标签比较，更新前后各用一次 W1，一步翻转率至多 \(2\mathcal A/X\)。任意这些更新的平衡可逆混合也成立。若总速率为一，连续时间生成元 \(H_{\rm a}\) 满足
\[
  \langle F,H_{\rm a}F\rangle\le 2\mathcal A/X,\qquad
       \Pr\{a(Y_\tau)\ne a(Y_0)\}\le 2\tau\mathcal A/X .          \tag{W28}
\]
按每类逃逸率作同样删除，可得 \((1-o(1))X\) 维指标空间在 \(X^{-1+o(1)}\) 谱窗下近等距。W28 在真实平衡外端上平均。它没有给任意指定外端的条件收敛速率，也不把大弧重抽与 W26 的局部热浴视作同一更新。

### 7.3　不先寻找类别的来源位

给等先验，来源一取同一平衡热浴在时刻 \(0,\tau\) 的两份记录 \(Y\)，来源二用独立平衡样本。令 \(P_\tau,Q\) 为两种记录对的律，\(M=(P_\tau+Q)/2,\ p=dP_\tau/(2dM)\)。比较量
\[
  \mathcal B_\tau=E_M[2p(1-p)]
\]
在零与一半之间。它等于给同一记录对独立重抽两个来源位后两位不等的概率，介于最优等先验错判率与其两倍之间。用两记录同标签来猜来源一，独立律的同标签率 \(\sum p_i^2\le C/X\)。于是
\[
 \boxed{\quad
       \mathcal B_\tau\le C(1+b\tau/d_{\rm b}^2)\mathcal A/X
          \quad\text{或}\quad
       \mathcal B_\tau\le C(1+\tau)\mathcal A/X
       \quad}                                                     \tag{W29}
\]
分别对应 W26 与 W28。这个量不读 \(a\)，也不要求联合律都对积 Haar 有密度。固定原格时用递增的有限分箱，后验按条件期望在 \(L^2\) 收敛，所以各级真期望递减到 \(\mathcal B_\tau\)。单级的重抽可以按记录拒绝实现。应先在固定原格上取这一下确界，或另付分箱精度。没有给固定少量样本或预定粗分箱的保证。更新表若遗漏某些可完整识别的边，来源可能平凡可分，W29 此时很弱。

**一项充分检验。** 在标准短圆上，固定 \(0\le\beta<1,\ 0<\gamma<1-\beta\)。局部表取 \(\tau=d_{\rm b}^2 X^\beta/b\)，大弧表取 \(\tau=X^\beta\)，记各层在原限序上的 \(\mathcal B_\tau\) 上极限为 \(\mathcal B_n\)。取 \(H_n^*=\max_{j\le n}X_j\)，\(g(n)>0\) 为任意趋于无穷的函数。在普通 S1 下，若
\[
 \liminf_{M\to\infty}\frac1M
 \#\left\{n:\ M\le X_n\le2M,\quad H_n^*-X_n\le g(n),\quad
                  \mathcal B_n\le X_n^{-1+\beta+\gamma}\right\}=0,
                                                                    \tag{W30}
\]
则普通热秩有界。因为若无界，[#117 T11](../physical-heat117/TRANSITION.md) 给每个大区间至少 \(c_0 M\) 个满足前两项的层，W29 使其最终都满足最后一项。反向在有界时自动成立。若再有 [T13](../physical-heat117/TRANSITION.md)，同一原相接口给严格有限初值和指定支撑相的共同正隙。W30 也可只在 T11 所给的近峰层计数，须保留固定正余量。没有证明真实四维 Wilson 历史上 W30 成立。

## 8　整条正宽路径也可能错配 \(1/X\)

取 \(m\) 个点，\(\Pi_0=\mathbf J/m\) 为均匀投影。固定 \(\kappa>0\)。实际马尔可夫过程每次以速率 \(\kappa\) 独立重抽一个均匀点。其对称转移和共同移位为
\[
 T_t=e^{-\kappa t}I+(1-e^{-\kappa t})\Pi_0,\qquad
 \widehat W_t=e^{\kappa t}T_t=I+(e^{\kappa t}-1)\Pi_0 .
\]
任意正时逐项严格正。以长度一的闭合路径、对起点求迹来取平衡圆，记
\(\widehat Z(1)=m+e^\kappa-1\)。这里 \(\widehat W\) 采用便于路径计数的移位，圆律相同。\(X=m-(e^\kappa-1)^2+O(1/m)\)，
\(V\to e^\kappa(e^\kappa-1)^2,\ c\to\kappa\)。按 §2.1 的共同移位后也满足 W2。

任取两条不交闭带，补弧长度为固定 \(g_1,g_2>0\)。允许读取带内全部路径，甚至包括每次重抽的时刻与结果。两端任何标签只要有一侧最大质量趋零，就有
\[
 \boxed{\quad
  \Pr\{\text{错配}\}\ge
   (1-o(1))\,\frac{(e^{\kappa g_1}-1)(e^{\kappa g_2}-1)}
                        {m+e^\kappa-1}.
 \quad}                                                           \tag{W31}
\]
只保留两条可见带都无重抽、两条补弧各至少重抽一次的路径。用 \(\widehat W\) 计数，可见带各留下 \(I\)，补弧留下 \((e^{\kappa g_j}-1)\Pi_0\)，故该事件概率正是 W31 的分式。给定该事件，两带上各是独立均匀的常值路径。另一方面，整圈无重抽且常为点 \(i\) 的概率为 \(1/\widehat Z(1)\)。所以边缘最大质量趋零的一侧，在均匀常值路径上最大标签质量也趋零。于是条件同标签概率趋零。取每带一个固定时刻的状态作标签，若两时刻圆距为 \(v\)，则边缘严格均匀，错配率恰为
\[
              \frac{(1-1/m)(e^{\kappa v}-1)(e^{\kappa(1-v)}-1)}
                          {m+e^\kappa-1}.
\]
给定正比例的两条空弧，最佳量级因此是 \(1/X\)。固定离散时间观察是对全路径的资料缩减，同一下端也成立。

此例没有指定四维空间换基、Wilson 作用或原热浴局域性。没有用固定横长的传播谱代替同比放大的四维盒，也未声称这些必要结构足以区别紧圆单色与三色 Maxwell、四维共形窗口或热临界。真实热秩是否无界、上游费用能否通过以及 W30 能否在同一 Wilson 历史上验证，均未由本页解决。

## 9　全过程保持、局部读出与隧穿

### 9.1　同时控制原圆上的所有平移

单用 W1 就有一种严格带内的同时读法。在每个实际时刻 \(u\) 读取带内各个起点 \(v\in[u,u+s]\) 的 \(F_v=e_{A_v}\)，取平均 \(\bar F_u\)。用半开区间计数。要读的整带宽 \(2s\)。令 \(N\) 为一圆实际步数，则
\[
 E\max_u|\bar F_u-F_0|^2
    \le \frac{1}{sN}\sum_v E|F_v-F_0|^2
    \le 2\mathcal A/(sX).                                        \tag{W32}
\]
对每带挑最大分量，平票按固定次序。除概率 \(C\mathcal A/(sX)\) 外，**所有平移同时**选中同一标签，且相应分量都超过 \(9/10\)。用滑动积分或线性插值可令平均读数在时间上连续，端点至多多读一格。此处没有要求格距趋零后标签本身存在逐点极限。

### 9.2　将平滑限制在半圈内

在 W26 的一般局部表上，另取一个局部的概率向量 \(h_u\)，逼近对称中心为 \(u\)、端点为 \(u-d,u+d\) 的独热标签 \(F_u\)。这里和下两节的时间下标均用格步，\(N=8d\)。它满足
\[
 \begin{split}
 \operatorname{supp}_{\rm time}h_u &\subset [u-2d,u+2d],\\
 \|F_u-h_u\|_2^2+(d_{\rm b}^2/b)\langle h_u,Hh_u\rangle
                       &\le C\mathcal A/X .                      \tag{W33}
 \end{split}
\]
支撑表示只读这些起点层的边，最末层若含出发时间边，可在带长上另加一个格步。热浴表平移不变时可选相同平移的函数。

用 [#109 B1–B5](../../2026-12-14/physical-bath109/CHAIN.md) 的记号，令 \(M=d_{\rm b}\)，交错冻结层条件期望为 \(R_E,R_O\)，\(B_0=R_E R_O R_E,\ A_0=(1+H_O/b)^{-1}\)。取 \(F=F_u,\ G=F_{u+4d}\) 所在的同一组为 \(E\)，相距至少 \(2M\) 个分点。B3 和 B5 的 Fejér 估计给
\[
 \int_0^1\min(1,M^2(1-x))\,d\langle F,\mathbf1_{[0,x]}(B_0)F\rangle
                 \le C(1-\langle G,F\rangle)\le C\mathcal A/X.
\]
实际做平滑时，把 B5 的 \(B_0^{M^2}\) 换成有限次数的多项式
\[
 P_k(\cos^2\alpha)=\left(\frac{\sin((k+1)\alpha)}
                              {(k+1)\sin\alpha}\right)^2,\qquad
       k=\lfloor(M-1)/2\rfloor .
\]
\(0\le P_k\le1\)，且 \(P_k(x)\le1/((k+1)^2(1-x))\)。展开有限余弦和，使用
\(|\sin(j\alpha)|\le j|\sin\alpha|\)，得
\[
 (1-P_k(x))^2+M^2(1-x)P_k(x)^2
               \le C\min(1,M^2(1-x)).
\]
这里 \(k+1\ge M/2\)，\(M=1\) 时取 \(P_0=1\)。于是 \(v=P_k(B_0)F\) 的逼近平方误差与 \(M^2\langle v,(1-B_0)v\rangle\) 均为 \(O(\mathcal A/X)\)。由 B2，\(A_0v\) 满足 W33 的第二行。它可有负分量，故在每个构形上作到闭概率单纯形的欧氏最近点投影。该投影为一利普希茨且固定 \(F\)，也不增热浴能量，因为每项能量是给定补场后两次独立重抽之差的平方均值的一半。

为核对支撑，\(v\) 只依赖 \(E\) 分点层，按 B3 的条件独立最多从端点向两侧各传播 \(2k\) 个分点。\(H_O\) 的每次块更新保留全部 \(O\) 层。给定它们后，开段相互独立。一个更新块即便同时碰到若干开段，其条件律在给定冻结层和补场后仍按段分解。因而只读若干开段及其相邻冻结层的函数空间对每次更新不变，进而对 \(A_0\) 不变。施加 \(A_0\) 只需再向两侧扩至最近的 \(O\) 层。每连续 \(M\) 段的实际长度为 \(d\)，且 \(2k+1\le M\)。这就证明 W33 的第一行。

### 9.3　所有窗口在同一连续热浴时段上都读到一个标签

对任一固定 \(1/2<\theta<1\)，选 \(0<\eta<\theta-1/2\)。将 W33 的 \(h_u\) 在每连续 \(\lfloor\eta N\rfloor\) 个起点上平均，记为 \(\bar h_u\)。每个平移只需宽 \(\theta\) 的带。限于充分细格，记号上允许把窗口左端整体平移至对应起点。对原热浴的连续时间样本 \(\omega_t\)，
\[
 \boxed{\quad
 E\max_u\sup_{0\le t\le\tau}
      |\bar h_u(\omega_t)-F_0(\omega_0)|^2
       \le C_\theta(1+b\tau/d_{\rm b}^2)\mathcal A/X .
 \quad}                                                          \tag{W34}
\]
在此取 \(\eta=(\theta-1/2)/2\) 即可。W34 同时控制每一个实际带和每一个热浴时刻，包括发生跳跃的时刻。在右侧趋零的时长上，以 \(9/10\) 为门槛可要求全过程都读出同一编号。

证明用平衡可逆性。对有界向量值函数 \(f\)，正向鞅
\(M_t=f(\omega_t)-f(\omega_0)+\int_0^t Hf(\omega_v)\,dv\)
与 \([0,\tau]\) 上同样定义的反向鞅 \(\widehat M_t\) 满足
\[
        2(f(\omega_t)-f(\omega_0))
                  =M_t-(\widehat M_\tau-\widehat M_{\tau-t}).
\]
在确定的稠密时刻集上同时取该式即可。有限格总更新率有限，样本为分段常值。两鞅的终值二阶矩都是 \(2\tau\langle f,Hf\rangle\)，由每次跳跃平方差的条件均值积分得到。二阶最大不等式于是给
\[
       E\sup_{0\le t\le\tau}|f(\omega_t)-f(\omega_0)|^2
                           \le C\tau\langle f,Hf\rangle .        \tag{W35}
\]
对每个 \(h_v\) 应用 W35、W33 和 W1，再仿 W32，将窗口内的和用全圆和上控即可。没有对格步数或跳数作并集估计。

**任意固定正宽。** 当 \(w/N\to0\) 时，W34 对每个固定 \(0<\theta<1\) 都成立。此时 \(M\to\infty\)。把端点改为同一八分之一圆内相隔 \(2r\) 个等长段的两个分点，\(r=\lfloor\theta M/4\rfloor\)，可用每段长 \(w\) 的前 \(2r\) 段。物理间隔 \(s=2rw/N\to\theta/16\)，故 W1 仍适用。对端点组仍取平移 \(4d\) 的副本，分点距离至少 \(2M\)。取 \(k=\lfloor\theta M/8\rfloor\)，上面的多项式估计常数只多依赖 \(\theta\)。两侧各扩 \(2k+1\) 个分点，需读的宽度至多
\((2r+4k+2)w+2w\)，这里两边各至多多一个非等长末段的余量。该宽度除以 \(N\) 至多为 \(\theta/8+o(1)\)。因此可取 \(\eta=\theta/4\)。各平移使用同一端点间隔，W34 照旧成立。即使固定 \(\theta\) 很小，也先固定其物理宽度再加细。

### 9.4　深区容量与首次退出

固定上述 \(\theta,\eta\)。令
\[
   E_i=\{\min_u\bar h_{u,i}\ge1-\eta/16\},\qquad
   D_i=\{\min_u\bar h_{u,i}\le3/4\},\qquad
   \operatorname{Cap}_H(E_i,D_i)
      =\inf_{f|_{E_i}=1,\ f|_{D_i}=0,\ 0\le f\le1}
                                             \langle f,Hf\rangle .
\]
\(E_i\) 两两互斥。设 \(\mu\) 为原平衡场律。则
\[
 \boxed{\quad \sum_i|\mu(E_i)-p_i|
       +\frac{d_{\rm b}^2}{b}\sum_i\operatorname{Cap}_H(E_i,D_i)
                                  \le C_\theta\mathcal A/X .\quad} \tag{W36}
\]
第一项由 W34 取 \(\tau=0\) 得出。第二项取 \(z=N^{-1}\sum_u h_u\)。在 \(E_i\) 上 \(z_i\ge1-\eta/16\)，在 \(D_i\) 上至少有一整窗亏损四分之一，所以 \(z_i\le1-\eta/8\)。在这两个数之间作线性截断，区间外取相应的零与一。其利普希茨常数为 \(16/\eta\)，按 W33 和能量凸性求和即得。

丢弃 \(o(X)\) 个编号后，余下各有 \(\mu(E_i)=(1+o(1))/X\) 和
\(\operatorname{Cap}_H(E_i,D_i)/\mu(E_i)\le C_\theta b L^2\mathcal A/(d_{\rm b}^2 X)\)。例如删去质量偏差大于 \(1/(XL)\) 或容量大于 \(bL^2\mathcal A/(d_{\rm b}^2 X^2)\) 的编号。对每个余下的编号，记 \(\sigma_i\) 为首次进入 \(D_i\) 的时刻。将 W35 应用于容量试函数，再取下确界，得
\[
 \Pr_{\mu(\cdot\mid E_i)}\{\sigma_i\le\tau\}
          \le C\tau\,\frac{\operatorname{Cap}_H(E_i,D_i)}{\mu(E_i)},
 \qquad
 E_{\mu(\cdot\mid E_i)}\sigma_i
       \ \ge\ c_\theta\frac{d_{\rm b}^2 X}{b L^2\mathcal A} .       \tag{W37}
\]
这是从深区内**条件平衡**出发的首次离开上端与平均时间下端。已经跨到另一深区一定先触及 \(D_i\)，允许一次跳跃直接跨入。它没有要求每个起点都有这样的隧穿时间，也未由一次固定时刻的错配率直接推断首达时间。

## 10　真桥样本的整组总变差与可向下测量的检验

### 10.1　乘积律的一次展开

W24 经 Pinsker 会损失平方根。若可再按隐藏的端点条件独立，则一阶误差消去，能在真实混合权下保留同阶总变差。

设 \(P_i,Q_i\) 为任意成对概率律，\(P_{\otimes},Q_{\otimes}\) 是各自的乘积。记 \(d_{\rm H}^2(P_i,Q_i)=\|\sqrt{dP_i}-\sqrt{dQ_i}\|_2^2\)，右侧相对任一共同支配测度取密度。则
\[
 \boxed{\quad \left\|P_{\otimes}-Q_{\otimes}
       -\sum_i(P_i-Q_i)\otimes Q_{-i}\right\|_1
             \le C\sum_i d_{\rm H}^2(P_i,Q_i).\quad}              \tag{W38}
\]
\(Q_{-i}\) 是余坐标的乘积，各坐标按原位排列。这里是一范数，概率律的总变差为其一半。常数与因子个数无关。

写两份密度平方根为单位向量 \(u_i,v_i\)，令
\(u_i=a_iv_i+h_i,\ h_i\perp v_i,\ 0\le a_i\le1\)，置
\(S=2\sum_i(1-a_i)=\sum_i d_{\rm H}^2\)。令 \(U=\bigotimes u_i,\ V=\bigotimes v_i\)。
\[
 \left\|U-V-\sum_i(u_i-v_i)\otimes V_{-i}\right\|_2\le C S .
\]
按出现 \(h_i\) 的次数正交展开即可。零次系数误差至多 \(S\)，一次误差范数至多
\(\min(1,S/2)\sqrt S\)。二次及以上的平方和是独立成功率 \(1-a_i^2\) 下至少两次成功的概率，至多 \(\frac12 S^2\)。再用
\(U^2-V^2=2V(U-V)+(U-V)^2\)，其中
\(\|U-V\|_2^2=2(1-\prod_i a_i)\le S\)，逐个坐标也用同一平方差式，即证 W38。

### 10.2　原整带用真实权的生成

取 W23 的 \(k\) 条可见带 \(Y_i\)。为在间隙内另留一条带，本节改用 \(s'=s/4\) 作 W1、W24 的最短时间，可按整步微调，将相应常数吸收进 \(\mathcal A\)。在每条间隙的中央放一条宽 \(s'\) 的辅助带 \(Z_i\)，其两侧至相邻可见带各留至少 \(s'\)。记 \(Z=(Z_1,\ldots,Z_k)\)。给定 \(Z\) 后，各 \(Y_i\) 落在不同的真桥中，故严格条件独立。

在第一条辅助带读 W1 的标签 \(A\)，在各 \(Y_i\) 也读同一间距的标签 \(A_i\)。置 \(p_j=\Pr(A=j)\)，
\(K_i=\mathcal L(Y_i\mid Z),\ q_{ij}=\mathcal L(Y_i\mid A=j)\)，有
\[
 E d_{\rm H}^2(K_i,q_{iA})
      \le E D(K_i\Vert q_{iA})=I(Y_i:Z\mid A)\le\mathcal A/X.
\]
末步对 \(Y_i\) 与一条包含整个 \(Z\) 的闭带用 W24。后一带取 \(Y_i\) 的补弧两端各缩 \(s'\)；W24 的首带标签可置于它内部的任一长 \(s'\) 子带，证明只用 W1。条件熵据此再用数据处理。平方根距离的上端由 \(-\log x\ge 2(1-\sqrt x)\) 得到。

W38 中取 \(P_i=K_i,\ Q_i=q_{iA}\)，给定 \(A\) 取平均。每个一次项因 \(E[K_i\mid A]=q_{iA}\) 消去。因此
\[
 \boxed{\quad
 \left\|\mathcal L(A,Y)-\sum_j p_j\delta_j\otimes
                                \bigotimes_i q_{ij}\right\|_{\rm TV}
       \le C k\mathcal A/X,\qquad
 \left\|\mathcal L(Y)-\sum_j p_j
          \bigotimes_i\mathcal L(Y_i\mid A_i=j)\right\|_{\rm TV}
       \le C k\mathcal A/X .
 \quad}                                                           \tag{W39}
\]
后式在每个坐标上用 \((A,Y_i),(A_i,Y_i)\) 的现成耦合，按 W1 再付一次。这里保留真实边缘 \(p_j\)。若一并改成均匀权，需另付 W1 的边缘总变差。此处与 [#111 E1](../physical-cross111/ERASE.md) 的区别还在于，辅助分点之间并未预先假设给一个标签就独立。它们只用于原场的严格桥分解，误差在条件平均以后估计。

### 10.3　不同热浴时刻各独立补一次真桥

取 W26 的 \(Y=(X_{-d},X_d)\)，取对面的 \(Z=(X_{3d},X_{5d})\)，也可读对面两端之间的全部短闭带。令 \(K(y,dz)=\mathcal L(Z\mid Y=y)\)。在一次平衡轨道上取任意预定 \(0\le t_1,\ldots,t_k\le T\)，每次给 \(Y_{t_i}\) 用**独立私币**按 \(K\) 重抽对面读数。真桥按同一原作用条件律取，重抽只用于测量，无须改变受检轨道。记整组样本律为
\[
       J_{\mathbf t}=E\left[\bigotimes_{i=1}^k K(Y_{t_i},\cdot)\right].
\]
\(J_{\mathbf0}\) 表示只用同一份 \(Y_0\) 作 \(k\) 次独立真桥。记
\(A=a(Y_0),\ A_i=a(Y_{t_i}),\ q_j=\mathcal L(Z\mid A=j)\)。则
\[
 \boxed{\quad
 \left\|J_{\mathbf t}-\sum_j p_j q_j^{\otimes k}\right\|_{\rm TV}
    +\left\|J_{\mathbf t}-J_{\mathbf0}\right\|_{\rm TV}
     \le C k(1+bT/d_{\rm b}^2)\mathcal A/X .
 \quad}                                                           \tag{W40}
\]
W28 的大弧表把括号换成 \(1+T\)。时间可相同，样本给定轨道后仍须各自重抽。

事实上令 \(P_i=K(Y_{t_i},\cdot)\)。W24 对原互隔四分之一圆的两条短带给
\(E d_{\rm H}^2(P_i,q_{A_i})\le\mathcal A/X\)。把 \(A_i\) 换成 \(A\)，多付至多 \(2\Pr(A_i\ne A)\)，用 W26。W38 的一次项在这一步也可以直接估计。具体地，
\[
 E[(P_i-q_A)\otimes q_A^{\otimes(k-1)}]
    =E[P_i\otimes(q_A^{\otimes(k-1)}-q_{A_i}^{\otimes(k-1)})].
\]
这是因为平衡下 \(E[P_i\mid A_i]=q_{A_i}\)，且 \(A_i,A\) 同律。右侧一范数至多 \(2\Pr(A_i\ne A)\)，与 \(k\) 无关。对各 \(i\) 求和，再取一次 \(\mathbf t=\mathbf0\) 即得 W40。

### 10.4　粗分箱可以作排除方向的见证

特别取两时刻 \(0,T\)。任一可测函数 \(|f(Z)|\le1\)，记 \(\bar f(y)=\int f(z)K(y,dz)\)，直接有
\[
 0\le E_{J_{\mathbf0}} f(Z_1)f(Z_2)
             -E_{J_{(0,T)}} f(Z_1)f(Z_2)
     =\langle\bar f(Y),(1-e^{-TH})\bar f(Y)\rangle
       \le C(1+bT/d_{\rm b}^2)\mathcal A/X .                      \tag{W41}
\]
同样可用单位球中向量的内积。若只看某一分箱的同箱概率，这就是独热向量的情形。任意一次固定的联合分箱总变差也是 W40 左边全变差的下端。测量时只需比较**两次同端补桥**与**两次异时补桥**，既不用寻找 \(a\)，也不用恢复整份连续构形的密度。

按 W30 同一限序，可把 \(\mathcal B_n\) 换成两次补桥的任一这种有界差的绝对值上极限，或任何固定联合分箱的总变差上极限。时长仍取 \(T=d_{\rm b}^2 X^\beta/b\) 或 \(T=X^\beta\)，仍用 \(X_n^{-1+\beta+\gamma}\) 门槛。因为 W40 使这些差在无界分支上都满足原上端，T11 的逆否论证逐字适用。与 W29 相比，这一次**一个可验证的粗分箱下端**就足以向排除方向推进。任意一次小的差不足以证明无界。要用于真实历史，仍须在所需的近峰层上给出大于门槛的下端和真桥的误差控制。

### 10.5　只用原热轨道与同一构形上的两条带

还可免去两次额外真桥。取四分之一圆长的闭带 \(Z\) 和它的对径平移 \(Z'\)，两带按相同方向读取。取任一实向量值读数 \(|f|\le1\)。定义
\[
 C_f=E\langle f(Z),f(Z')\rangle,\qquad
 R_f(t)=E\langle f(Z(\omega_0)),f(Z(\omega_t))\rangle .
\]
则
\[
 \boxed{\quad
  \left[\sqrt{R_f(0)-R_f(t)}
       -\sqrt{R_f(0)-C_f}\right]_+^2
          \le C (1+bt/d_{\rm b}^2)\mathcal A/X .
 \quad}                                                          \tag{W42}
\]
对 W28 的大弧更新仍换成 \(1+t\)。例如 \(f\) 取任一固定分箱的独热向量，左侧只比较热浴前后换箱率与同场对径异箱率的平方根。W30 也可改用这个非负可观测量。这个读法不需要条件样本，也不假设热浴前后的带内快分量互相独立。

为证明，记 \(A,A'\) 是两带各自整段的两端标签，\(B,B'\) 是 W39 采用的短子带标签。两套标签各自对径错配至多 \(\mathcal A/X\)。用 W24 在给 \(A\) 后比较两条带，再作数据处理，
\[
 H(B\mid A)=I(B:B'\mid A)+H(B\mid B',A)\le C\mathcal A/X .
\]
最后一项用错配与字母数的熵上端，已吸收 \(L\) 因子。交换 \(A,B\) 同样成立。由 \(1-\max_j p_j\le H(p)\)，可用各自最大条件概率给对方作预测，总错率均在此阶。于是
\[
 \big|E|E(f(Z)\mid A)|^2-E|E(f(Z)\mid B)|^2\big|\le C\mathcal A/X.
\]
确实，把对方的条件均值用于本方的预测编号，只在编号预测错时需要多付至多四的平方损失。分别比较最优平方风险即可。W39 第二式在这两条同向、同长带上给
\(\big|C_f-E|E(f(Z)\mid B)|^2\big|\le C\mathcal A/X\)。

置 \(g=E[f(Z)\mid A]\)。对正收缩 \(S=1-e^{-tH}\)，
\[
 \sqrt{R_f(0)-R_f(t)}
       =\|S^{1/2}f(Z)\|_2
       \le \|f(Z)-g\|_2+\|S^{1/2}g\|_2 .
\]
第一项的平方至多 \(R_f(0)-C_f+C\mathcal A/X\)。第二项的平方由 \(|g|\le1\) 和 W26 至多为 \(C(1+bt/d_{\rm b}^2)\mathcal A/X\)，即得 W42。直接比较 \(C_f-R_f(t)\) 时可能另有交叉项，上式保留平方根的次序。

## 11　复算

在项目根目录运行

```sh
python3 -I -B math_tools/handoffs/2026-12-15/physical-wide119/check.py
```

脚本只用标准库与固定随机种子。36 组对称连续时间转移在 3–8 个状态上构造，允许不等对角势。用平面旋转求谱，另枚举四个时刻的联合律，核对 W3、W8、W6 的谱差公式和 W5 的条件均值。以脚本中四个平方误差之和加一代替 \(K_*\)，两边比值实测在 \(0.8230717\) 到 \(1.0214732\) 之间。这个范围仅描述该批样本。

加入 6 组完全图顶点和边的中间态模型后，共 42 个模型、90 次余秩检查，6 个模型在第二轮仍有正余秩。各轮复算绝对值协方差、投影与秩差、分数划组、中点条件律及双阈值，最多测三轮。另枚举 6 组整带的相对熵与混合链式恒等式。在 8 片二值圆上直接演化单位速率单点真条件热浴，复算 9 组时长的来源位与 24 组冻结重抽。W31 用 15 组有理参数精确核对。上述测试通过。数值检查不证明统一常数、渐近收敛或四维原格上的充分检验。

W32–W37 另核对 51 组二值圆上的线性条件传播、17000 个标量多项式界，以及 15 组从非空深区出发的首达检验。首达采用在目标集合上吸收的转移，未用终点事件替代。W38 的 90 组乘积展开含零支持及小扰动，实测一范数余项除以平方根距离平方和的最大值为 \(1.824125\)。W39 在每条间隙另置一个隐藏点，核对 6 组原律的桥分解和一次项消去。W40–W42 在上述 9 组热浴时长直接核对双桥抽样、条件读数与原端点平方根比较。这些测试同样通过。
