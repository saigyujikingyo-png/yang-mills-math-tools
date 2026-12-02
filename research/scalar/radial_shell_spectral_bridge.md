# 完整 Wilson 球壳的交换亲和度与指定相的物理谱隙

如果两张完整球壳的交换亲和度亏量在**物理**间隔 \(D\) 上以 \(e^{-\gamma D}\) 衰减，壳内外任意一致有界的局域函数，其连通相关至多以 \(e^{-\gamma D/2}\) 的量级传播。这个二分之一在一个可精确求和的紧群 Wilson 环域上已是尖锐的。要把它用于十月构造中的物理 Hamiltonian，还要控制真正重整化场在壳上的条件均值，或证明有界局域函数在其反射范数下逼近了这些场。本文给出这两种独立的充分条件，以及在有多相时可以从同一外壁取两份样本的版本。四维弱裸耦合沿所选连续轨道的所需壳估计仍待证明。[十月有限格及连续极限接口](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L17-L88) · [实际 Wilson 反射正性](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Slice/Reflection.lean#L98-L114) · [Osterwalder–Seiler](https://doi.org/10.1016/0003-4916(78)90039-8)

## 两张真分隔壳及一个有限格不等式

在周期四维 Wilson 格上，把每条空间或时间边作为变量，同属一个方格面的边相邻。以周期距离度量边中点到固定中心的距离。取两张不交闭合壳 \(A,B\)，其余区域从内到外记 \(I,J,O\)。例如按半开径向区间划分，若壳宽大于一个格距，则任何一张作用面均不能从 \(I\) 跨过 \(A\) 抵达 \(J\)，也不能从 \(J\) 跨过 \(B\) 抵达 \(O\)。这是因为同一方格四个边中点的直径至多为一个格距。取最外半径小于半周期并为两个场词留足空间。所有微观支架须分别落在 \(I,O\)。固定完整壳后，乘积 Haar 测度与全部 Wilson 面因子给出条件独立，积分掉 \(J\) 后有 Markov 链 \(I-A-B-O\)。一般形状只需同样的方格面分隔。这个论证适用于任意正裸耦合。[Wilson 面与测度定义](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L24-L87)

设 \(J(a,b)\) 为在**原周期测度**中两壳的联合密度。取两份独立配置，将第二端点互换。对独立的壳 Haar 参考测度写
\[
 d=J(a,b)J(a',b'),\qquad n=J(a,b')J(a',b),\qquad
 M=(d+n)/2,\qquad s=(d-n)/(d+n).
\]
零分母处取零。亲和度 \(\mathcal A=\int\sqrt{dn}=\mathbb E_M\sqrt{1-s^2}\)，其中根号中的 \(d,n\) 表示两密度的乘积。取内外复局域函数 \(F,G\)，令 \(f(a)=\mathbb E[F\mid A=a]\)、\(g(b)=\mathbb E[G\mid B=b]\)，以及
\[
 W=(\overline{f(a)}-\overline{f(a')})(g(b)-g(b')),\qquad
 \operatorname{Cov}(F,G)=\mathbb E[\bar FG]-\mathbb E[\bar F]\mathbb E[G].
\]
Markov 性使 \(\operatorname{Cov}(F,G)=\operatorname{Cov}(f,g)\)。在 \(d\) 下展开四项得 \(\mathbb E_d W=2\operatorname{Cov}(F,G)\)，交换外端后 \(W\) 变号，\(|W|^2\) 不变。故
\[
 2\operatorname{Cov}(F,G)=\mathbb E_M[sW],\qquad
 \boxed{\,|\operatorname{Cov}(F,G)|
 \le \tfrac12\sqrt{1-\mathcal A^2}\,\big(\mathbb E_d|W|^2\big)^{1/2}. \,} \tag{1}
\]
最后一步用了 Cauchy–Schwarz 及 \(\mathcal A^2\le\mathbb E_M(1-s^2)\)。对有界函数，最后的平方根至多为 \(4\|F\|_\infty\|G\|_\infty\)。对重整化场可直接检验该矩。先按 \(d\) 抽四端，分别从其两份内区和两份外区抽取正确条件场。在固定同一四端后把这整套抽样独立重复两次，记单套的差分乘积为 \(V_i\)。则 \(\mathbb E[V_1\bar V_2]=\mathbb E_d|W|^2\)。这个复本几何比普通周期构型上的四个分离点多了条件复制。原来的 `FixedBounds` 只界定相互分离位置的原始场词矩。[原始量词和距离约束](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L48-L52) · [原场的微观支架和振幅](wall_fields.md)

如果另有两副本总变差 \(\mathrm{TV}(d,n)\le e^{-\eta D+o(D)}\) 的动力学估计，则 \(\mathbb E_M|s|=\mathrm{TV}(d,n)\)，上面同一个精确式直接给 \(|\operatorname{Cov}|\le\|W\|_\infty\mathrm{TV}(d,n)/2\)。此时对有界函数保留完整指数 \(\eta\)。若直接获得两壳间最大相关系数 \(\rho\) 的物理指数，对有界代表同样保留该指数。单凭亲和度换算成任一种这样的线性相关，下面的紧群例子给出了极限。

实际测量的壳变量必须与上式的条件均值相匹配。向较少的壳读数投影会使亲和度**增大**。若两壳的联合读数逐级生成全部相关壳变量，在 \(M\) 下令 \(s_j=\mathbb E_M[s\mid\mathcal D_j]\)，则 \(\mathcal A_j=\mathbb E_M\sqrt{1-s_j^2}\downarrow\mathcal A\)。因此某个有限投影亲和度接近一还须控制余项。若只关心 \(F,G\)，可分别取 \(\hat f,\hat g\) 为局部读数对 \(f,g\) 的条件均值，对 \(\hat f,\hat g\) 使用投影亲和度，再加上
\[
 \|f-\hat f\|_2\,\|g-\mathbb E g\|_2+
 \|\hat f-\mathbb E\hat f\|_2\,\|g-\hat g\|_2 .                    \tag{2}
\]
这给出了有方向的截断误差。两壳顶点互不相交时，两边的顶点规范作用可分别作。对规范不变词，可保留每张壳图的完整规范轨道。按连通分量选树，余弦边对应的全部基本环 holonomy 矩阵还需保留其共同共轭类。单独读各个环的迹会丢失颜色相对方向。例如两条共基点的 \(SU(2)\) 环可各有零半迹，两环乘积的半迹仍可分别为 \(-1\) 或 \(0\)。若壳图绕过周期，还须保留图本身的绕环自由度。只留时间边甚至未必割断作用图。具体四维绕过路径见下表。[有限几何与环矩阵复核](radial_shell_spectral_bridge.py)

## 平直时间反射、四项差及选相

固定物理步长 \(h>0\)。对正时间盒中的任一原场词 \(F\)，取 \(Y=(1-\tau_h)F\)，其中 \(\tau_t\) 是**原平直时间**平移。微观取同一格步的相应整数倍使其趋至指定物理间距。令 \(C_F(t)=\langle(\Theta F)\tau_t F\rangle\)，\(\Theta\) 是包含复共轭、反转时间及相应标签作用的原时间反射。在有限周期测度及各平移不变相中 \(\mathbb E Y=0\)。在每一重构的正能表示内，
\[
 G_Y(t)=\langle(\Theta Y)\tau_tY\rangle
 =C_F(t)-2C_F(t+h)+C_F(t+2h)
 =\int_{[0,\infty)} e^{-tE}(1-e^{-hE})^2\,d\nu_F(E).                 \tag{3}
\]
四项来自两端各一次差分，两个交叉项相等。若 \(F\) 本身含两个物理插入，就是四项真正的四点表。式 (3) 消去整个 \(\ker H\)，包括同相中可能存在的其他零能向量，并给每个 \(E>0\) 严格正的谱权。它能证明的谱结论为 \(\operatorname{spec}H\subset\{0\}\cup[m,\infty)\)，真空唯一性是另一个命题。时间半群的正谱始终取自平直的 \(\Theta\)，球面只承担条件分隔。[反射 Gram](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Words.lean#L119-L124) · [时间平移的重构](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/OS/Dynamics.lean#L56) · [Osterwalder–Schrader](https://doi.org/10.1007/BF01645738)

**充分条件。** 取原构造在固定正时间物理开盒内逐相稠密的全标签词族。给每个词取趋于无穷的物理时距 \(t_n\)，可取某个格步 \(\ell>0\) 的整数倍。式 (1) 中使用 \(F_{\rm in}=\overline{\Theta Y}\)、\(G_{\rm out}=\tau_{t_n}Y\)。把内壳置于包住 \(\Theta Y\) 全支架的固定球外，把外壳置于刚好尚未接触远词的地方，可使壳间最短物理厚度 \(D_n=t_n-O_F(1)\)。每个 \(n\) 先取足够大但固定的原物理周期 \(P\)，在该周期内先取原构造格距序列 \(a\to0\)，再沿原选择的 \(P\to\infty\)。记这种先后上极限为 \(\mathcal L\)。若对每个稠密词有同一个 \(m>0\) 满足
\[
 \mathcal L\left[\tfrac12\sqrt{1-\mathcal A_{a,P,n}^{\,2}}\,
          \|W_{a,P,n}\|_{L^2(d)}\right]\le e^{-m t_n+o_F(t_n)},      \tag{4}
\]
则每个支撑相，包括构造指定的相，均有上述谱空窗。常数和选择的一列 \(t_n\) 均可依词而定。充分的分项预算是 \(\mathcal L(1-\mathcal A)\le e^{-\gamma D_n+o_F(t_n)}\)，\(\mathcal L\|W\|_2\le e^{s_Ft_n+o_F(t_n)}\) 及 \(\liminf D_n/t_n=\sigma_F>0\)。此时可取任何共同的 \(0<m\le\inf_F(\gamma\sigma_F/2-s_F)\)。有限格 (1) 只使用普通正测度，传递到 (3) 后才使用反射正性。固定内壳所需的量词，也避免了在一个固定厚度上同时控制任意大面积球壳。自由有质量标量中，后种亲和度可以随壳面积增长而趋零。[自由模型的面积效应](radial_shell_threshold.md) · [构造中的极限次序](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L71-L88)

证明分三步。第一，(1)、(4) 及原始分离表的极限给出混合表 \(0\le G_Y(t_n)\le e^{-mt_n+o_F(t_n)}\)。若 (3) 的混合非负测度在 \((0,m)\) 有质量，某个紧子区间 \([e_1,e_2]\subset(0,m)\) 会贡献至少 \(c e^{-e_2t_n}\)，与此矛盾。第二，对每个相字符 \(i\)，令 \(z=e^{-\ell E}\)，将 \((1-e^{-hE})^2d\nu_{F,i}\) 推到 \([0,1]\)。其整数幂矩都是同一相的四项分离读数，依 \(i\) 连续，其相平均等于混合矩。紧相空间中零次矩有界，一致多项式逼近给出每个连续测试函数积分的同样性质。对支于软谱开区间的非负测试函数，混合积分为零。满支撑和连续性使每个相的积分都为零。这里仅在**严格空窗已经得到**后才选相，有限精度的小正数不能这样传。第三，在每个相内，以局部稠密词生成物理向量，谱投影在各生成向量上为零，连续性给出整个物理空间上的零投影。[满支撑条款](https://github.com/yang-mills-group/YM/blob/319ecd5274241200b27bb5b143a59133fd670ea6/submissions/openai-20261028/checks/AcceptanceSpec.lean#L63) · [逐相满射](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Projection.lean#L17-L25) · [逐相局部稠密性](local_word_density.md) · [相连续矩的证明](phase_support.md)

在有正能谱条件和 Poincaré 协变的物理表示中，这也给不变质量的下端。平移联合谱在闭前光锥中且在 Lorentz 变换下不变。非零光状动量可经 boost 使时间分量落入任意小的正能窗；类时动量可移到静止系，其能量就是不变质量。因此联合谱的非零部分必在 \(p_0^2-|\mathbf p|^2\ge m^2\) 上。

## 用有界局域函数在反射范数下逼近

以下版本不要求重整化裸场有一致普通 \(L^2\) 矩。假设给每个稠密词 \(F\) 有一列规范不变的微观正时间函数 \(B_j=B_{j,a,P}\)。对每个固定 \(j\)，其支架在一个固定有界的严格正时间物理盒内，\(\sup_{a,P}\|B_j\|_\infty\le M_j<\infty\)，而且
\[
 \lim_{j\to\infty}\mathcal L\,
 \mathbb E_{a,P}\!\left[\Theta(F_a-B_j)(F_a-B_j)\right]=0.           \tag{5}
\]
如果壳亏量条件对这些 \(B_j\) 各自成立，且公共物理指数为 \(2m\)（取 \(D_n/t_n\to1\)），则 (4) 的结论仍成立。\(M_j\) 可以任意增长，(5) 没有收敛速度要求。一个易验的更强条件是局部代表有一致可积的 \(|F_a|^2\)，于是可截断振幅，用普通 Cauchy–Schwarz 控制 (5)。源构造的分离反射矩本身并未给出这种一致可积性。[裸场上界及微观支架](wall_fields.md) · [普通方差与正时范数的区别](physical_field_buffer.md)

为说明为什么可以先固定 \(j\) 排除软谱，取一个物理半步 \(\ell/2\)，每格选择逼近它的整数格步并以此生成全部非负整数平移。对固定原词及全部 \(B_j\)、这些函数的平移以及混合 Gram 元作可数对角抽取。每个固定有限族在足够大的物理周期上都落在同一正半圆。其原词范数由相互分离的已知表界定，代理范数至多为 \(M_j\)，交叉项由有限格反射 Cauchy–Schwarz 界定。先逐个固定周期抽取网格子列，再沿原物理周期列抽取子列。实际原词的所有 Gram 极限及 (5) 都保留。

在共同极限的反射 Gram 空间上，向前半步 \(S\) 在生成域上对称，平移恒等式给 \(\|Sv\|^2=\langle v,S^2v\rangle\)，故它通过零范数商。每个生成向量的正向轨道范数有界，原词来自连续正能半群，单个代理至多为 \(M_j\)，有限和用三角不等式。对非零轨道，\(\|S^nv\|^2\le\|S^{n-1}v\|\|S^{n+1}v\|\)，若第一步增加，此后至少几何增长。末端出现零时同一不等式向前回推。因此 \(S\) 延拓为自伴压缩，\(T=S^2\) 为正压缩，在原词时间平移的闭线性张成上与真实 \(e^{-\ell H}\) 的对应限制酉等价。对固定 \(B_j\) 取 \(Y_j=(1-\tau_\ell)B_j\)。由有界版本 (1) 和壳率，\((1-T)B_j\) 的正谱投影在 \(e^{-m\ell}<T<1\) 上为零。此投影有界，(5) 使 \(B_j\to F\)，故 \((1-T)F\) 同有该空窗。在开区间里 \(1-T>0\)，原 \(F\) 的该投影亦为零。此论证允许代理随格距改变，并未要求代理本身是已登记的连续场。对有限周期的平直反射和原时间平移可查固定提交。[反射和真实场的配对](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extraction/Pairs.lean#L101-L110)

## 让两份内场共用更远的第三张壁

单个相即使有隙，混合两份独立配置时可能带入不同相的长程信号。有限真格上可再取一张完整的封闭壁 \(Z\)，包住两个词和两张原壳。先从原平衡律抽 \(Z\)，再条件独立地抽两个壁内场。在给定同一个 \(Z\) 时对内外两壳应用 (1)，令 \(\mathcal A_Z,d_Z,W_Z\) 为相应条件量。对时间差分的零均值函数 \(F,G\) 定义
\[
 b_F=\mathbb E|\mathbb E[F\mid Z]|^2,\qquad
 b_G=\mathbb E|\mathbb E[G\mid Z]|^2 .
\]
条件协方差的分解给
\[
 |\mathbb E[\bar F G]|
 \le \tfrac12\mathbb E_Z\!\left[\sqrt{1-\mathcal A_Z^2}
                           \,\|W_Z\|_{L^2(d_Z)}\right]+\sqrt{b_Fb_G}.   \tag{6}
\]
每个 \(b\) 是同一张真实外壁上两份独立条件内场的共轭乘积均值。可直接以 (6) 整个右边替代 (4)。另一种足够的顺序是对**每个固定** \(t_n\)，先 \(a\to0\)、再按原子列 \(P\to\infty\)，之后才放远 \(Z\) 并证明剩余项消失，最后 \(t_n\to\infty\)。若用随 \(t_n\) 选取的有限壁，则要控制其实际剩余项的衰减率。

在一个已有的无限格经典 Gibbs 律上，这个远壁余项有简洁的充分条件。给定逐级扩大球外的全部变量和仅给定对应完整壁，对内部函数的条件均值相同。外部 \(\sigma\)-代数向下趋至尾 \(\mathcal T\)，对普通 \(L^2\) 函数反向鞅收敛给 \(b_F\to\|\mathbb E[F\mid\mathcal T]\|_2^2\)。若尾分解的条件律几乎处处平移不变，\(F=(1-\tau_h)F_0\) 的该项为零。有界代理也可如此使用。十月构造中的相字符分解和经典样本空间的尾分解属于不同对象，将这一充分条件用于该构造需要另证相应的条件收敛，或直接测量 (6)。[Lanford–Ruelle 关于无穷远可观测量的原文](https://www.ihes.fr/~ruelle/PUBLICATIONS/%5B26%5D.pdf)

## 固定厚度的另一种充分条件与可复核反例

对真正嵌套的完整壳，内壳到下一壳的条件核记 \(K_j(a,db)\)，连续多壳组成 Markov 链。若每个厚度 \(h_0\) 的物理层都满足对几乎所有**两种内边界** \(a,a'\) 有 \(\operatorname{Aff}(K_j(a,\cdot),K_j(a',\cdot))\ge A_0>0\)，则这一步的总变差收缩系数至多 \(q=\sqrt{1-A_0^2}<1\)。这是对 \(|\sqrt p-\sqrt q|(\sqrt p+\sqrt q)\) 作 Cauchy–Schwarz 的结果。逐层作用给 \(k\) 层后的实条件均值振幅至多 \(q^k\operatorname{osc}(G)\)，因而 \(|\operatorname{Cov}(F,G)|\le\operatorname{osc}(F)\operatorname{osc}(G)q^k/4\)，复函数拆实虚部。每层若在格距取整后至多厚 \(h_0+o(1)\)，可接到前述有界代表判据，给物理指数 \(-\log(q)/h_0\)。这里的逐边界下界实际比单步平均交换强。写 \(\pi\) 为内壳边际，原交换亲和度恰好等于 \(\int \pi(da)\pi(da')\operatorname{Aff}(K_j(a,\cdot),K_j(a',\cdot))^2\)。这一平均本身不可作统一收缩系数相乘。高温 Wilson 的完整壳最大相关已有另一条局部作用比较，其已证耦合区间与连续弱裸耦合之间仍有距离。[四维 Wilson 壳的高温估计](radial_shell_wilson_contraction.md)

| 确定性检验 | 结果及其检验对象 |
|---|---|
| 真 \(12^4\) 周期方格作用图 | 穷举 \(124416\) 个方格面、\(82944\) 条边。内外壳起始半径 \(1.25,3.75\)，两壳各宽 \(1.25\) 格，跨越任一整壳的作用面数为零。只保留时间边时，一条仅经共面空间边的路径从内区到达外区。 |
| 紧群 \(\mathbb Z_2\) Wilson 环域 | \(3\times3\) 方格去中央面，选树后穷举全部 \(2^9\) 构型。内环符号 \(X\) 均匀，八个带作用的独立面符号 \(p_j\) 的均值为 \(\tanh\beta\)，外环 \(Y=X\prod p_j\)。故 \(r=\mathbb E[XY]=(\tanh\beta)^8\)，\(\mathcal A=1-r^2/2\) 精确成立。两条顶点不交的环，各自一个环量已生成该环的规范轨道。取 \(\tanh\beta=3/4\)，\(r=0.1001129150\)，\(\mathcal A=0.9949887021\)，(1) 的协方差上端为 \(0.1004872299\)。更一般的平面格环域把 8 换成其间面数，二状态正转移链取 \(r=e^{-mD}\) 还给线性距离上的尖锐半率。 |
| 稀有慢模 | \(\pi=(1-p,p)\)，\(K=\lambda I+(1-\lambda)\mathbf1\pi^\mathsf T\)。经 \(n\) 步的交换亏量精确为 \(2(\sqrt{J_{00}J_{11}}-J_{01})^2\le2p(1-p)\)，其中 \(J=\operatorname{diag}(\pi)K^n\)，由 \(J_{00}\le1-p,J_{11}\le p,\det J\ge0\) 得界。归一化稀有指标的相关恰为 \(\lambda^n\)。取 \(p=10^{-7},\lambda=0.9999\)，单步平均亏量不足 \(2\times10^{-7}\)，相关仍达 \(0.9999\)。 |
| 有隙两相混合 | 两个正二状态平衡链的自旋均值分别为 \(\pm0.8\)，共同第二特征值 \(\lambda=0.7\)。等混合给 \(C(t)=0.8^2+(1-0.8^2)\lambda^t\)，普通交换亏量趋 \(0.8^4/2=0.2048\)。四项差精确等于 \((1-0.8^2)(1-\lambda^h)^2\lambda^t\)，恢复各相的正谱隙 \(-\log0.7\)。 |
| 同壁条件抽样 | 在平稳的无偏二状态正链上固定左右两个端点作为共同外壁，取相距三步的一阶反射时间差。真实相关为 \(0.03087\)。外壁余项 \(\sqrt{b_Fb_G}\) 从附加距离 1 时的 \(0.0487167\) 降到距离 16 时的 \(1.05129\times10^{-6}\)。逐端点矩阵乘法核验了 (6)；靠近场时，遗漏的有符号外壁协方差为 \(-0.0251888\)。 |

根目录运行 `python3 -B -m scalar.radial_shell_spectral_bridge`，只需 NumPy。程序另核验一个不对称的复读数 Markov 链，直接比较内外场和两层条件均值的复协方差。二状态模型、二维紧群及四维有限作用图检验分别针对指数、规范分隔与几何，不给出四维连续轨道的数值质量。[复算程序](radial_shell_spectral_bridge.py) · [确定性原始结果](radial_shell_spectral_bridge.json)
