# 稀疏墙可以表示十月构造的哪些场

在十月固定版本的基本表示 \(SU(2)\) Wilson 家族中，对每个固定阶 \(d\)、每个固定标签范数球 \(\|v\|\le A\) 和每个 \(\eta>0\)，充分小的格距满足
\[
 \sup_{p,o,U,\ \|v\|\le A}|O_{N,p}(v,o;U)|\le a_N^{-d-\eta}. \tag{1}
\]
这里 \(p\) 遍历构造的所有物理周期，\(U\) 遍历整个配置空间。这个界覆盖真实的四阶应力张量迹以及每个固定有限正时间场词。结合稀疏墙的时间传播估计，每个这样的词都可用只读正时间墙链接的函数逼近，反射半范数的误差小于任意固定次格距幂。另有一个可直接从原格点数据测量的代理，把插入平移到最近空间网格交点，其反射半范数误差为 \(O(a_NR)\)。下文引用的十月代码固定在 `3456e5e75cf8d4cd558955a5c7638fba2d68f464`。墙的两个推论为本项目的纸面推导。[实际构造见证](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/Construction.lean#L15-L37) · [墙内空时间段的估计 (5)](finite_column_patches.md)

## 匹配系数与全配置上界

公开插入等于同一个格点家族的 `C.seen`，其值就是 `C.O`。将定义展开，记 \(T=C.\mathrm{factory}(d,N,p)\)，\(D=C.\mathrm{localSection}(d)\)，\(\theta_N\) 为内部阈值，\(q_i\) 为标签基底中第 \(i\) 个分量的阈值幂次。以 \(D_i(o,U)\) 表示固定局部支架在基向量上的取值，则
\[
 O_{N,p}(v,o;U)=a_N^{-d}\sum_i \theta_N^{-q_i}(T^{-1}v)_i D_i(o,U). \tag{2}
\]
原构造先在固定参考层选标签，\(T^{-1}\) 恰是把它拉回该 \((N,p)\) 截断裸坐标的逆线性映射。这个式子保留了低阶场与恒等算符混合的可能性。[公开 Wilson 适配器](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/WilsonBridge.lean#L20-L30) · [有限家族的场](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Construction.lean#L35-L46) · [裸插入与精确逆变换](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Insertion.lean#L73-L87) · [局部基底展开](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Next/MULTISOURCE/Stencil.lean#L34-L56)

`terminal_ball` 证明对任意 \(\kappa>0\)，所有 \(p\) 和整个固定标签球最终有 \(\|T^{-1}v\|\le \exp(\kappa\,\mathrm{scale}(N))=a_N^{-\kappa}\)。其证明逐级迭代校准条件中对同一个源的逆向界，并证明各级列范数的对数和为 \(o(\log a_N^{-1})\)。固定标签空间是有限维的，两种坐标范数只相差固定因子。阈值的倒数和任意固定次幂同样至多为 \(a_N^{-\kappa}\)。直接从定义也可看出，\(\theta_N^{-1}=\sqrt{\widehat\beta_N}\exp[-(\log\log\widehat\beta_N)^2]\le\sqrt{\widehat\beta_N}\)，其中 \(\widehat\beta_N=\bar\beta+c\log(1/a_N)\)。[原始逆向估计](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Work/D01.lean#L65-L94) · [各级对数预算](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Work/D01.lean#L21-L35) · [阈值定义](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L77-L85) · [格距的对数](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L115)

支架函数在覆盖格的紧群配置空间连续，固定有限基底故有一个常数 \(B_d\)，在每种周期、锚点与所有配置上给 \(|D(v,o;U)|\le B_d\sum_i|v_i|\)。将这个全域界用于式 (2)，把 \(\eta\) 分给逆变换、阈值和固定常数，就得到 (1)。原代码另将相同结论装入 `Tucked.up`。其 `clothed` 条款显式量化了每一个 \(U\)；其中的全域上界在 \((N,p)\) 上属于 `Sluggish`，即对任意 \(\eta>0\)，充分大的 \(N\) 对所有 \(p\) 至多为 \(a_N^{-\eta}\)。[全配置范数界与缩放等式](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/RELAY_DIFFERENCE/RawTop.lean#L120-L140) · [全配置量词](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/RELAY_DIFFERENCE/RawTop.lean#L25-L29) · [实际主插入的证明](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Hits.lean#L47-L75) · [体积量词](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Sluggish.lean#L12-L38) · [阈值缩放与有界标签](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Sluggish.lean#L127-L153)

物理场空间是固定标签空间除以混合表的零空间。构造选了线性右逆 `S.representative`。在选定的抽取和相上，令 \(J\) 为满足平移 Ward 恒等式的应力张量，\(c=\langle \sum_\mu J_{\mu\mu}\rangle_{\rm selected}\)。取固定四阶标签 \(v_\Theta=S.\mathrm{representative}_4(\sum_\mu J_{\mu\mu}-c\,\mathbf 1)\) 即给真实中心化迹的一个格点代表。也可先提升未中心化的迹再减 \(c\) 倍格点恒等元，两种代表投影到同一场。固定好最终混合表和指定相后，\(v_\Theta,c\) 都与 \(N,p\) 无关。因此局部迹振幅至多为 \(a_N^{-4-\eta}\)，含两个迹的点积至多为 \(a_N^{-8-\eta}\)，两式的 \(\eta\) 都可任取正值。参考标签的数值系数可以是非构造性选择；简单裸面能量的归一化还需单独匹配。[商空间的右逆](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Null.lean#L74-L91) · [选定相的中心化迹](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/TraceExtension/WilsonTrace.lean#L44-L53) · [与应力迹的算符等式](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/HeadlineSpec.lean#L83-L93) · [公开层次的精确识别](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/HierarchyBridge.lean#L27-L45)

## 正时间涂抹词与含时间链接的插入

令 \(t\) 为有 \(k\) 个槽的固定光滑紧支撑测试，支撑在点彼此分离的正半时空。在适合这个支撑的周期上，原代码中的随机变量为
\[
 F_{N,p}(U)=a_N^{4k}\sum_{x_1,\dots,x_k}
 t(a_Nx_1,\dots,a_Nx_k)\prod_{j=1}^kO_{N,p}(v_j,x_j;U). \tag{3}
\]
坐标取周期格的中心代表。若支撑包含在 \([-H,H]^{4k}\)，非零格点组数至多为 \((2H/a_N+2)^{4k}\)。故 \(a_N^{4k}\sum_x|t(a_N x)|\le C_t\)，且 \(\|F_{N,p}\|_\infty\le C_t a_N^{-\sum_j d_j-\eta}\)，任意固定 \(\eta>0\) 最终成立。每个标签的支架是独立于格距和周期的有限集合；其时间方向扩大至多 \(s a_N\)，其中 \(s\) 只依赖所取的有限组标签。每个测试的支撑与两个反射平面有正物理距离，支架最终完全落在相应半圆内。张量反射、共轭和词序反转按原构造处理。[实际场词和权重](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extraction/Banks.lean#L23-L46) · [支架的反射平面余量](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extraction/Banks.lean#L44-L60) · [反射插入的逐配置等式](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extraction/Pairs.lean#L15-L19) · [加倍涂抹与有限格反射型相等](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extraction/Pairs.lean#L101-L110)

令 \(I,J\) 为包含两个词完整时间支撑的弧，要求两弧之间留下两段有固定正物理宽度的空隙。固定全部墙 \(Y\) 后，逐空间盒考虑。给定 \(I\) 上的一条完整内部历程、端点为 \(x_-,x_+\)，\(J\) 内历程 \(y\) 的条件密度正比于
\[
 K_1(x_+,y_-)\, d\Lambda_J(y)\,K_2(y_+,x_-).
\]
\(K_1,K_2\) 是两段空隙的真实转移核，含内部时间链接的规范投影。正测度 \(d\Lambda_J\) 含 \(J\) 内完整的磁面、时间面和其时间链接，故可在 \(J\) 内读任意局部插入。换一条 \(I\) 历程后，对数密度比在 \(J\) 历程间的振幅至多为 \(\Delta(K_1)+\Delta(K_2)\)，\(\Delta\) 为核的对数交比直径。归一化后的总变差距离因此至多为 \(\tanh[(\Delta_1+\Delta_2)/4]\le\tanh(\Delta_1/4)+\tanh(\Delta_2/4)\)。这个界在每一个固定墙上成立。将各盒的条件分布逐个替换，再对原 Wilson 平衡律取期望，才使用空隙收缩的均值界。固定紧支撑涉及的盒数至多为 \(O(a_N^{-3})\)，此因子及式 (3) 的多项式振幅均被 \(O_\epsilon(\exp[-a_N^{-1+\epsilon}])\) 吸收。[投影后的核与空隙估计](finite_column_patches.md) · [双端交比的直接证明](column_elimination.md)

将正时间支撑向两侧各扩大固定正物理距离，取仍严格落在正半圆内的窗口。在触及的盒中，给定窗口内的墙并用独立 Haar 自由端点，由窗口 Wilson 权的归一化积分定义 \(F^w\)。它是规范不变、只依赖正时间墙链接的可测函数，\(\|F^w\|_\infty\le\|F\|_\infty\)。给定完整墙 \(Y\) 后的窗口历程及自由窗口历程，都是同一双端固定桥族的混合。上式控制内支撑在任意两种双端值下的差；对两段缓冲分别取均值，得到 \(\|Q-F^w\|_{L^1(\mu_Y)}=o(a_N^m)\)，其中 \(Q=\mathbb E(F\mid Y)\)，任意固定 \(m>0\)。对固定的正时间词令 \(\Theta F=\overline{F\circ\vartheta}\)，\(\vartheta\) 对链接作时间反射。场词的反射半范数满足
\[
 \|[F]-[F^w]\|_{\rm OS}^2=
 \mathbb E\,\mathrm{Cov}(\Theta F,F\mid Y)
 +\mathbb E[(\Theta Q-\Theta F^w)(Q-F^w)]=o(a_N^m). \tag{4}
\]
这里条件协方差按双线性定义，共轭已经包含在 \(\Theta\) 中。第一项用两段空隙比较；第二项以 \(2\|F\|_\infty\|Q-F^w\|_1\) 控制。墙集合在反射下不变，故条件期望与反射可交换，墙边际也继承有限格点反射正性。对任意固定有限组可作相同的双词估计，得到各个 Gram 矩阵元的误差。该论证保留真实 Wilson 链接和时间层内的联合观测量。[实际 Wilson 反射正性](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Slice/Reflection.lean#L98-L114) · [Osterwalder–Seiler 原文](https://doi.org/10.1016/0003-4916(78)90039-8)

## 可直接采样的交点代理

取相邻空间墙间距为 \([R,2R]\) 个格点。对每个空间锚点 \(\mathbf x\)，以确定的破平规则取三个坐标上最近墙的交点 \(\pi(\mathbf x)\)。只移动空间坐标，沿格边最多走 \(3R+O(1)\) 步。给每个交点补上空间半径 \(s+1\) 的链接及其整个时间列，足以放下前述有限标签的完整支架。若 \(s\) 固定，新增链接密度为 \(O((s+1)^3/R^3)\)，加上原墙的 \(O(1/R)\) 后总密度仍趋于零。定义 \(F^\pi\) 为在 (3) 中将每个 \(O(t_i,\mathbf x_i)\) 换成 \(O(t_i,\pi(\mathbf x_i))\) 所得的词，仍用原来的求和权。实现时可按交点对权重先求和。单场测试在 \((t,z)\) 的权重是 \(a_N^4\sum_{\pi(\mathbf x)=z} f(a_Nt,a_N\mathbf x)\)。一旦给定插入的裸支架和系数，代理只要求在这些位置读取原来的链接。

设插入点组在固定分离紧集内，反射后的两组彼此也分离。每移动一步，联合矩的变化为 \(a_N\) 乘以在那个槽的实际一阶格点差分。十月实际选取的 `fundedRun` 对每个固定标签组、间距下界及每种固定差分给出独立于所有周期的上界。只要 \(a_NR\to0\)，沿整条移动路径的物理间隔仍大于原下界的一半。逐步相加以及对固定测试的归一化权重求和即得
\[
 |\langle [F],[G]\rangle_{\rm OS}-\langle [F^\pi],[G^\pi]\rangle_{\rm OS}|=O(a_NR).
\]
对 \(\|[F]-[F^\pi]\|_{\rm OS}^2\)，左右两组各有一个差。将每侧分别沿上述空间格路径展开，每一项是不同槽组的混合二阶差分乘 \(a_N^2\)，总项数至多为 \(O_k(R^2)\)。其二阶差分适用同一原始定理，于是
\[
 \|[F]-[F^\pi]\|_{\rm OS}=O(a_NR). \tag{5}
\]
常数可以依赖固定场词、测试和最小物理间隔。这里实际读取的是交点小邻域，其余墙链接均可不参与 (5) 中的计算。只用局部关联的空间正则性就有此结果，甚至可以任取 \(R\to\infty,\ a_NR\to0\)。原位置的条件协方差及式 (4) 中的超多项式抑制则用到了 Wilson 链在空时间段的动力学，速率和可用的 \(R\) 来自该输入。[选中的实际 Run](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Headlines.lean#L19-L26) · [真实格点差分的定义](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L12-L16) · [任意固定差分的全周期界](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L48-L52) · [每个实际 Run 满足该界](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Literal.lean#L42-L62)

作为能立即实施的有限格标量测量，可在同样的交点读取中心在 \(x\) 的 24 个有向象限基本面，计算
\[
 E_N(x)=\frac{1}{24a_N^4}\sum_{\mu<\nu}\sum_{\sigma,\tau=\pm1}
 \left(1-\tfrac12\operatorname{ReTr} U_{\sigma\mu,\tau\nu}(x)\right).
\]
此量在格点旋转与反射下为标量，一格邻域即足够，逐配置满足 \(0\le E_N\le 2a_N^{-4}\)。可以用同一条配置上的全空间涂抹和交点加权涂抹做配对读数。式 (4) 的原位置时间条件估计直接适用于它。将这一具体探针的交点读数与物理 \(\Theta\) 作定量识别，需给出它到固定参考标签的匹配（含归一化及恒等元减项），或对两者差的反射范数作界。式 (5) 已对真实 \(v_\Theta\) 成立；裸 \(E_N\) 自身的交点位移误差可直接测量，也可另证其空间差分界。[基本面与 Wilson 能量](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L20-L32)

## 两次极限、点迹和谱的余项

固定适合支撑的物理周期，先沿全部格距序列取极限，然后按原构造选定的体积子序列趋于无穷。对任何固定正时间测试，(4) 或 (5) 都把相同的混合 Schwinger 表 Gram 元传给墙代理。每个固定物理时间平移可先作用于测试；点词也可直接在趋向该点的格点组上计算。详细的 `PositionsUV` 定理在固定周期的任何模周期无碰点给出完整格距序列的点核极限，即使某两点有相同空间坐标也可使用。[公开的两次极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L75-L90) · [固定周期点核定理](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Profiles.lean#L25-L36) · [趋向同一点的任意网格取点](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Strings.lean#L52-L58)

对体积子序列还有一个直接推论。取分离构型空间中的紧集 \(K\) 及仍保持正间距的紧邻域。所有充分大物理盒都包含该邻域，且给同一周期距离下界 \(r>0\)。用 `FixedBounds` 在邻域内对一阶网格差分作界，再在每个固定周期取 `PositionsUV` 极限，所得有限体积核 \(f_p\) 在 \(K\) 附近有共同的局部 Lipschitz 常数；可沿坐标折线比较附近两点，在取极限前每步代价至多 \(Ca_N\)。在其中一点 \(x\) 用半径 \(h\) 的光滑单位质量测试涂抹，与 \(f_p(x)\) 的误差对大 \(p\) 一致为 \(O(h)\)。原有序涂抹收敛使该涂抹值趋向混合表的涂抹值，而混合表在该邻域光滑。先取原体积子序列，再令 \(h\downarrow0\)，即得 \(f_p(x)\to S(x)\)。由共同的连续模量和有限网覆盖得到在 \(K\) 的一致收敛。由此可处理时间轴上的分离点迹及正时间点词的 Gram；此推论组合了实际 Run 的一致差分界和两次原有极限。[分离紧集的大体积共同余量](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extraction/Gaps.lean#L129-L152) · [格点局部 Lipschitz 证明](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Region.lean#L32-L54) · [同一家族的有序涂抹及固定体积点核](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L26-L39)

对一个固定 Gram 方向，若其极限范数正，除以相应范数趋于一个有限倍数。若每个截断都重新选择几乎为零的方向或对增长的场词组取最小广义特征值，相对误差还需要控制分母，或直接证明相对于 Gram 型的算子不等式。格点律的体积极限给混合表。指定纯相中的场由同一标签投影并用该相中心化，正时间差分可在混合谱中消去所有零能贡献。完整质量隙仍要求对所有固定正时间词有共同的正能谱阈值。上面的两个代理只把这些词在各固定时间的 Gram 交给墙，剩下的谱条件是墙关联本身在增长的物理时间上排除任意低的正能量。[点词稠密性与相选择](phase_words.md) · [正时间差分与谱阈值](positive_time.md) · [临界模型的墙对照](flat_patch_cost.md)
