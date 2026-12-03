# 从对径处的局域时间差数低能输出

一个有限格上的普通 Wilson 热圆，任意一组同宽自伴局域词，在固定时距的交叉矩阵恰好是对径处各阶时间差的**正矩阵之和**。按阶数截断能读出局域词看得见的低能跃迁。固定物理盒先细化时，只须在对径两点各自一个收缩的时间邻域内平移原词。下文给出方向数下端、带余项的上端和双侧分组试验。尚未证明各向同性原运行满足所需上端。

## 1　原圆上的正拆分

沿用[热圆序号稿](../rank-shift/RANK.md)及[局域词矩阵 (8)–(15)](seed7-explore.md)。时间用物理长度。空间与圆周均为 \(P=Na\)，N 偶，\(T^u=e^{-uH}\) 含 Gauss 投影。\(Z=\operatorname{Tr}T^P\)。一组宽 w 的自伴带核 \(A_X\) 配概率 \(\pi_X\)，记
\[
 M(v)_{XY}=\frac{\sqrt{\pi_X\pi_Y}}{Z}
 \operatorname{Re}\operatorname{Tr}\!\left(T^{P-v-w}A_X T^{v-w} A_Y\right),
 \quad w<\tau<P/2,\qquad D=P/2-\tau .
\]
取实部后对实线性组合做比较，不改变同源的对角读数。将两个能量顺序配成一对，得实对称正矩阵值测度 \(\Sigma\) 和
\[
 M(v)=\int_0^\infty
 \frac{\cosh((P/2-v)u)}{\cosh(Du)}\,d\Sigma(u),\quad
 u=|E_i-E_l|,\quad M_0=M(\tau)=\Sigma([0,\infty)).
 \tag{1}
\]
每对的矩阵因子为向量 \((\sqrt{\pi_X}(A_X)_{li})_X\) 与自身外积的实部，乘以两项正热权。等能项按原迹重数计入。没有假定真空项占有正比例。记 \(N_E=\Sigma([0,E])\)，\(N_{<E}=\Sigma([0,E))\)。[交叉 Cauchy 界](seed7-explore.md)给 \(\operatorname{tr}M_0^2\le K_A(\tau)\)，以下可直接用左端作 K，也可用右端或另证的上界。

取 \(D=mh\)，h 为允许的正整数格步长度，m 为正整数。置
\[
 \Gamma_l=(\mathcal T_h+\mathcal T_{-h}-2)^l M(P/2)
   =\sum_{j=-l}^l(-1)^{l-j}{2l\choose l+j}M(P/2+jh),\qquad
 a_{ml}=\frac{m}{m+l}{m+l\choose 2l}.
\]
这里 \(\mathcal T_h\) 对时间参数平移 h。令 \(y=4\sinh^2(hu/2)\)，则
\[
 \boxed{\quad \Gamma_l=\int\frac{y^l}{\cosh(Du)}\,d\Sigma(u)\succeq0,\qquad
 M_0=\sum_{l=0}^m a_{ml}\Gamma_l.\quad}                              \tag{2}
\]
第一式直接作用于 (1)。第二式来自 \(\cosh(mx)=\sum_{l=0}^m a_{ml}[2(\cosh x-1)]^l\)，可用相邻三个 m 的递推和 \(m=0,1\) 验证。对 \(l>0\)，\(a_{ml}=\prod_{j=0}^{l-1}(m^2-j^2)/(2l)!\)，\(a_{m0}=1\)。

**实际读法。** 在时间 0 放反射词的第 j 次向后平移，在 \(P/2-lh\) 放另一词的第 k 次向前平移，二者平移量为 \(jh,kh\)。两边分别用 \((-1)^{l-j}\binom lj\)、\((-1)^{l-k}\binom lk\) 求和，实际间距 \(P/2+(j+k-l)h\) 给 \(\Gamma_l\)。即使 \(lh/2\) 不是格点，也无半格插入。最短间距为 \(P/2-lh\ge\tau>w\)。用除过 \(h^l\) 的差商读两端时，系数相应乘 \(h^{2l}\)。各阶的**期望矩阵**为正，不保证单份构型得分非负。

## 2　截到第几阶对应多大的能窗

令 \(H_L=\sum_{l=0}^L a_{ml}\Gamma_l\)，\(0\le L<m\)。其在 (1) 中的乘子为
\[
 g_L(u)=\Pr_u(J\le L),\qquad
 \Pr_u(J=l)=a_{ml}y^l/\cosh(Du).
 \tag{3}
\]
此族有单调似然比，故 \(g_L\) 随 u 下降。另有一个方便计算尾概率的分解。\(T_m(1+y/2)=\cosh(mhu)\) 中 \(T_m\) 表示第一类 Chebyshev 多项式。由其 m 个根和常数项 1，
\[
  \cosh(mhu)=\prod_{j=1}^m(1+y/s_j),\qquad
  s_j=4\sin^2\!\frac{(2j-1)\pi}{4m}.
\]
将 y 换成 zy 后除回原式即得 J 是独立 Bernoulli 之和，成功率 \(y/(s_j+y)\)，均值为 \(m\tanh(hu/2)\tanh(Du)\)。这只是标量恒等式，不要求 Wilson 场独立。

固定 P，取 h 随格距趋零，保持 D 不变或趋于所指定的值。由 (3) 的单项系数，
\[
 \Pr_u(J=l)\longrightarrow\frac{(Du)^{2l}}{(2l)!\cosh(Du)}.
\]
即 \(2J\) 趋于均值参数 Du 的 Poisson 变量在偶数上的条件律。选 \(0<E_-<E_*<E_+\)，置 \(L=\lfloor DE_*/2\rfloor\)。先细化，再扩盒，\(1-g_L(E_-)\) 与 \(g_L(E_+)\) 均为 \(O(e^{-cD})\)。例如在内层极限用普通 Poisson 的 Chernoff 界，偶数条件至多乘 2，指数率可取任意小于 \(E_*\log(E_*/u)-E_*+u\) 的正常数，其中 \(u=E_-\) 或 \(E_+\)。有限格时 \(L\ge m\) 可先截全，固定 P 足够细时有 \(L<m\)。

每个固定 P 只读 \(L=O(P)\) 阶，时间平移总跨度 \(Lh\to0\)。本式保留宽 w 的原词。阶数随 P 增长，**固定阶差分上界不会自动给整个和的统一控制**。对径范数可能非常小，直接对有噪声的矩做高阶相减会损失精度。

## 3　能窗两边的计数与试验

任意 (3) 的截断，或下一节的不等距版，都有 \(0\le g\le1\) 且 g 递减。写 \(H_g=\int g\,d\Sigma\)，则
\[
 g(E_-)N_{E_-}\preceq H_g
 \preceq g(E_+)M_0+(1-g(E_+))N_{<E_+}\preceq M_0 .                \tag{4}
\]
两侧只比较标量乘子。特别地，若 \(\operatorname{tr}M_0=O(1)\)，则 \(\operatorname{tr}H_L\to0\) 可以排除 \(E_-\) 以内的输出，反之 \(E_+\) 以内的输出消失也使 \(\operatorname{tr}H_L\to0\)。能窗两端分开，未假定端点无原子。

**付费上端。** 设 \(0\preceq Q\preceq I\) 是任意预置的标签矩阵，\(D_0\succ0,\ \operatorname{tr}D_0=1\)。有
\[
 \begin{split}
 \operatorname{tr}N_{E_-}
 &\le \sqrt{K\,\operatorname{tr}Q^2}
        +\operatorname{tr}[(I-Q)H_g]/g(E_-),\\
 (\operatorname{tr}N_{E_-})^3
 &\le \frac{K}{g(E_-)}\,(\operatorname{tr}\sqrt{H_g})^2
 \le \frac{K}{g(E_-)}\operatorname{tr}(D_0^{-1}H_g).
 \end{split}                                                     \tag{5}
\]
第一行对 Q 项用 Hilbert–Schmidt Cauchy，余项用 (4)。第二行对 \(N=N_{E_-}\) 的谱应用 Hölder，\((\operatorname{tr}N)^3\le(\operatorname{tr}N^2)(\operatorname{tr}\sqrt N)^2\)。再用 (4) 的特征值序。末步对 \(D_0^{1/2}\) 与 \(D_0^{-1/2}\sqrt{H_g}\) 用 Cauchy，取 \(D_0\) 趋于正比于 \(\sqrt{H_g}\) 的矩阵可达下确界。若 \(H_g=0\) 则费用为零。

对 \(H_g=V^*V\)，中间费用是局域输出映射 V 的核范数平方，计入奇异值大小。第一行取秩 r 的试投影只花 \(\sqrt{rK}\)，余量为实际投影外各阶读数的正和。第二行可直接预置 \(D_0^{-1}\) 的特征方向与系数，验证时两行都只需局域词的二次型。用同批噪声读数求最优方向会有选择偏差。若只选 \(Q=0\)，第一行退化成直接读低窗，不能由代数宣告动力学增益。

对[原幂率递推](../rank-shift/RANK.md)的每个最终词、好宏布局，若 \(K\le P^{-\alpha+o(1)}\)，则任意 \(b<\alpha<2j+1\) 的 \(P^{b+o(1)}\) 核范数平方上端就足够。也可用同阶试投影并另证余量趋零。负能差小于 \(-E_-\) 的质量在极限中为零，因任一更晚固定时距 v 的上端给该尾至多 \(C(v)e^{-(v-\tau)E_-}\)。继承[去导数、空间聚类、开根及支撑相](../real-crossing/SPECTRUM.md)的全部量词，结果为 \(\Delta\ge E_-/4^{(j-1)(j+2)/2}\)。单个词或一个相的试验不承担这些量词。

**可否证下端。** 取 \(B=H_g-g(E_+)M_0\)。从 (4) 得
\[
 n_+(C^*BC)\le\operatorname{rank}N_{<E_+}
 \tag{6}
\]
对任意试列 C 成立。若所读压缩矩阵为 \(\widetilde B=C^*BC+R+F\)，其中 \(n_+(R)\le q,\ \|F\|\le\epsilon\)，置 \(J_0=\widetilde B-\epsilon I\)。则
\[
 \operatorname{tr}J_0>0\ \Longrightarrow\
 \operatorname{rank}N_{<E_+}
 \ \ge\ \frac{(\operatorname{tr}J_0)^2}{\operatorname{tr}(J_0^2)}-q .
\]
正子空间与 R 的非正子空间求交，再在正特征值上用 Cauchy 即得。误差须独立证明。[Alpöge、Furman 的 ζ 论文 v2，页 5，引理 3.1–3.2](https://arxiv.org/pdf/2608.13637v2#page=5)给出正惯性拉回和含坏方向的秩迹法，首页说明 Claude 贡献。这里的压缩作用在实际准备的局域标签，所数为带权跃迁向量张成的方向。单张词表的方向数可以与全热谱计重数完全不同。

## 4　缺少某些时距时，按平方距离插值

这一步来自 [OpenAI 数学原稿 §3.3，页 19](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Uniform-marked-polygon-estimates-and-sharp-finite-bridge-moments-September-26-2026/main.pdf#page=19)把插值误差写成独立指数等待时间概率的办法。GitHub 固定文件与本地原稿的 Git blob 均为 69fdf897a06b1245a574219ae16061b421309232。对有限热圆必须保留反向弧，下面改用整数几何等待时间。

任取互异 \(0<b_i\le D\)，置 \(r_i=(1-b_i/D)^2\)，\(c_i=\prod_{j\ne i}(1-r_j)/(r_i-r_j)\)，取 \(H_g=\sum_i c_i M(\tau+b_i)\)。尽管有负系数，每个绝对能差上的乘子恰为
\[
 g(u)=\frac{\sum_i c_i\cosh(D\sqrt{r_i}\,u)}{\cosh(Du)}
     =\Pr\{K_u<2Y\},                                           \tag{7}
\]
其中 \(K_u\) 为参数 Du 的 Poisson 在偶数上的条件律，\(Y=\sum_i Y_i\)，各 \(Y_i\) 独立且 \(\Pr(Y_i=k)=(1-r_i)r_i^{k-1}\) 对 \(k\ge1\)，与 \(K_u\) 独立。证明为
\[
 \sum_{l\ge0}\left(\sum_i c_i r_i^l\right)z^l
  =\frac{1-\prod_i[(1-r_i)z/(1-r_i z)]}{1-z}
  =\sum_{l\ge0}\Pr(Y>l)z^l .
\]
第一等号可按部分分式或对 \(1/(1-rz)\) 在 \(r=1\) 的插值余项验证。比较双曲余弦系数即得 (7)。添任何一个节点只会增加 Y，故矩阵按正序增加。\(K_u\) 对 u 有单调似然比，故 (4)–(6) 仍成立。选 \(r_i=(i/m)^2,\ i=0,\ldots,L\) 恰为 (2) 截断，因为第 l 项系数是关于 \(i^2\) 的 l 次多项式，\(i<l\) 时为零。

另一种布局取 \(b_i=s(n+i),\ 0\le i<n,\ s>0,\ n\to\infty,\ n=o(P)\)，格点就近取整且保持互异。\(E(2Y/D)=\sum_i[b_i(1-b_i/(2D))]^{-1}\to(\log2)/s\)，方差为 \(O(1/n)\)。固定 u 时 \(K_u/D\to u\)，故阈值在 \((\log2)/s\)。这种布局不需要紧邻对径，测量时仍须承担带符号插值的误差。

## 5　核性文献给了什么，双侧分组能多读什么

[Dybalski 0706.4049，式 (1.2)–(1.4)](https://arxiv.org/pdf/0706.4049#page=2)的 \(N^\natural\) 将两边绝对能量受限、已减真空的泛函限制到一个局域代数，再对远隔平移的联合范数要求 p 核性。[同作者 0803.1468，定理 3.7](https://arxiv.org/pdf/0803.1468#page=10)验证了空间维数至少三的无质量自由标量场也满足此条件。因此不能从该核性直接推出 (5) 的次幂成本。原热圆的 i 可处于高绝对能量，(1) 截的是能差。

[0905.2050 的条件 \(C^\flat\)(b)，式 (1.13)、(3.3)](https://arxiv.org/pdf/0905.2050#page=10)则要求所有充分多的远隔、真空中心化局域有界算符的乘积，压到两侧绝对能量不超过 E 后，算子范数趋零。该文[定理 4.1](https://arxiv.org/pdf/0905.2050#page=15)在有质量自由场中证明这一条。把它无条件移入当前问题会带入很强的低能信息。以下是独立的反向检验。

设在一个真空相中有空间聚类、真空循环性和局域性。取 \(n=k+l,\ k=\lfloor n/2\rfloor,\ l=\lceil n/2\rceil,\ n\ge2\)，在相互远隔位置用同一个中心化局域有界词 A 组成两组积 F、G。令 \(\mu_A\) 为 \(A\Omega\) 的能量测度。只看 \(P_E F G^*P_E\) 在 \(f(H)F\Omega,g(H)G\Omega\) 之间的矩阵元，f、g 为实非负光滑函数，在正半轴的支撑含于 \([0,E)\)。若按组中各叶逐次拉远，则
\[
 \langle f(H)F\Omega,F G^*g(H)G\Omega\rangle
 \longrightarrow
 \left(\int f\,d\mu_A^{*k}\right)\left(\int g\,d\mu_A^{*l}\right).
 \tag{8}
\]
将 f、g 延成光滑紧支撑函数，作两次实时间 Fourier 展开。每个固定时间对上，距离充分大后不同叶的局域算符可重排，按叶聚类给各自特征函数的幂。算子范数和 Fourier 绝对可积给支配收敛。只需逐次分离的极限，可用对角选择使最小间距发散。若 \(\mu_A((0,E/l))>0\)，右侧可严格为正。因此 (3.3) 加这些前提会给 \(\Delta\ge E/\lceil n/2\rceil\)，甚至只需这些特定制备的消失。独立两能级格点上，n 个翻转的两侧最大激发数最少恰为 \(\lceil n/2\rceil\)，可核分组常数。

**原格上只读局域词的版本。** 令 F、G 各由同宽词的空间平移组成，B 为在同一时间带中插入 F、\(G^*\) 两组的联合核。带内空间位置分离，B 由一次带积分给出，不是两个转移核相乘。取两个额外间距 b、c，读
\[
 W(b,c)=Z^{-1}\operatorname{Tr}\!\left[
 T^{P-2\tau-w-b-c}F^*T^{\tau-w+b}B T^{\tau-w+c}G\right].           \tag{9}
\]
先固定所有物理间距与有限项数，依原次序细化、扩盒，再将叶逐次拉远。按原分离矩和逐相空间聚类，极限为
\(\int C_\xi(\tau+b)^k C_\xi(\tau+c)^l\,d\lambda(\xi)\)，其中 \(C_\xi\) 是该相同一叶的反射两点读数。局域词可先做整叶正阶时间差去掉各相真空，保留正能支撑。此处须有足够的分离矩使相平均可过上述极限。

对每个固定 n′ 选 \(b_i=s(n'+i),\ 0\le i<n'\)，用 (7) 的系数同时加权 (9) 两臂。固定项数先送 P，\(c_i\to d_i=\prod_{j\ne i}b_j/(b_j-b_i)\)。对 \(u\ge0\)，\(\sum_i d_i e^{-b_i u}=\Pr(\sum_i\mathrm{Exp}(b_i)>u)\)，其中参数是速率，直接由部分分式得出。因此两臂加权后的极限为
\[
 \int \left(\int g_\infty\,d\nu_\xi^{*k}\right)
       \left(\int g_\infty\,d\nu_\xi^{*l}\right)d\lambda(\xi),
 \quad C_\xi(\tau+b)=\int e^{-bu}d\nu_\xi(u).
\]
这里 \(g_\infty\) 表示固定 n′ 的指数等待时间尾。最后送 n′，均值趋于 \(E=(\log2)/s\)，方差趋零。任一 \(0<e<E/l\) 上，该读数的下极限至少为 \(\int\nu_\xi([0,e])^{k+l}d\lambda(\xi)\)。若它消失，沿[原稠密词与支撑传递](seed5-jets.md)可排除 \((0,E/l)\)。此式由局域词给出一个可否证的必要响应，未将有限热圆的外端替换成真空，也未证明响应的消失。与 (2) 的单臂正矩阵不同，(9) 的单个有限格读数可以有符号。

## 6　否证对照与复算

取活跃二能级间隔 2，局域词只翻转这一位。旁观系统有单重真空和 \(\lfloor e^{P/2}\rfloor\) 个能量 \(3/4\) 的态。两因子均可用常数基向量作真空、在其正交补赋相应激发能，使构型转移正值。词在旁观空间取恒等，带宽 w 时附加该因子的 \(T^w\)。所有 M、\(H_L\) 均不变，局域窗 \(E=1\) 为空。但对每个固定幂 M，充分大 P 时[全谱序号事件 (1)](../rank-shift/RANK.md)包含真空，故坏质量趋一。这个正转移对照只区分两种计数。它没有构造一套完整 Wilson 稠密词都看不见的物理扇区。

[最小复算](seed8-sources.py)用 Python 和 NumPy。有理数检验 135 组差分与平方插值、76 项几何尾，另验独立 Bernoulli 卷积。五个能差、四列的例子中，真实低窗迹为 2.1，(5) 的最优和预置核性上端约 3.18305、3.30573，两列压缩给方向数下端 1.95431，故至少两维。固定 \(D=6,u=.9,L=2\)，\(m=8,32,128\) 时读数 .485601、.462288、.460862，偶 Poisson 极限 .460767。取 \(P=40,M=P^3\) 的旁观例，坏质量至少 .9999546。双臂用 \(d\mu=e^{-u}du,\tau=1,\ k=2,l=3,\ s=1/2\) 复算，n′ 为 4、16、64 时加权值 .0115566、.0122208、.0124360，极限 .0125137。这些是代数及数值对照，没有四维原格数据的误差保证。
