# 全四级场在真实 Wilson 条件分布下的普通方差与小球概率

本篇给出比 [反射和紫外首项证明](CONTACT.md) 更强的原格结论。它也适用于迹和任意非零四级参考标签模单位方向。只需十月原 Run 的 Wilson 权、裸场定义及前向系数估计，不使用红外质量隙或三点条件。

## 结论

沿用 [LABELS](LABELS.md) 的记号。对四级标签 \(v\)，物理动量 \(p\in(2\pi/P)\mathbb Z^4\)，定义
\[
 Z(v,p)=a^4\sum_{x\in(a\mathbb Z/P\mathbb Z)^4} e^{-ipx} O(v,x/a,U).
\]
以下方差为普通概率方差 \(\mathbb E|X-\mathbb EX|^2\)。存在不依赖格距和周期的 \(\delta>0\)，使任意 \(\epsilon>0\) 下，格距充分小时对所有原周期和所有标签有
\[
 \boxed{\displaystyle
 P^{-4}\operatorname{Var} Z(v,p)\ \ge\ c_\epsilon a^{-4+\epsilon}
               \|v^\circ\|_1^2\quad (|ap|\le\delta).}                    \tag{N1}
\]
这是一条 21 维协方差矩阵下界。对有单位分量的标签，在零频按方差理解。更强地，取下文的一组相互间隔的固定格步立方，令 \(\mathscr B\) 为这些立方中释放的链接以外的全部配置。(N1) 对给定任意 \(\mathscr B\) 的条件方差也成立。其条件版本的上界为 \(C_\epsilon a^{-4-\epsilon}\|v^\circ\|_1^2\)。无条件上界没有由此得到。

还可取任意有限个实的 \(C^\infty_c(\mathbb R^4)\) 四级标签值函数 \(v_1,\dots,v_d\)，要求 \(v_j^\circ\) 在函数空间实线性无关。令
\[
 Z_j=a^4\sum_x O(v_j(x),x/a,U),\qquad Z=(Z_1,\ldots,Z_d).
\]
各充分大的物理周期容纳其支撑后，有
\[
 \begin{split}
 c_\epsilon a^{-4+\epsilon} I_d
 &\preceq\operatorname{Cov}(Z\mid\mathscr B)
       \preceq C_\epsilon a^{-4-\epsilon}I_d,\\
 \sup_{b\in\mathbb R^d}\mathbb P\bigl(|Z-b|\le R\mid\mathscr B\bigr)
 &\le C_{\epsilon,d}(1+R)^d a^{2d-\epsilon}\qquad(R\ge0).               \tag{N2}
 \end{split}
\]
常数允许依赖这组固定测试。第二式对任意依赖外部配置的中心也成立。任意复方向可先取实部或虚部中模单位非零的一项。故任意非零联合光滑时空测试下，原迹或剪切的完整时间和，即使扣去任意常数或上述外场估计，也不会在普通概率下紧。这里谈的是真实代表的普通概率律。所给连续理论在分离支撑上的 Wightman 和 OS 读数并未被否定。

## 固定立方内的条件下界

设 \(D(w,o,U)\) 为 (L1) 的无单位部分，先单独考察一个大但固定的格步立方 \(\Lambda\)，释放两端都在其中的所有边，给定其余边。设 \(I_\Lambda\) 为模板涉及某条释放边的全部锚点。对 \(w_o\) 满足
\[
     \max_{o\in I_\Lambda}\|w_o-w\|_1\le\eta\|w\|_1,\qquad w=w^\circ
\]
有某个固定 \(\eta>0\) 使
\[
 \operatorname{Var}\left(\sum_{o\in I_\Lambda}D(w_o,o,U)\ \middle|\ 
                    U_{\Lambda^c}\right)
           \ge c (1+\beta)^{-q}\|w\|_1^2.                               \tag{N3}
\]
\(U_{\Lambda^c}\) 指全部未释放边。对全空间用 (L5) 的固定 \(q\)，对 \(w\in\mathcal E\) 可用 \(q=2\)，即使小扰动 \(w_o-w\) 含其他方向也无碍。证中只取足够大的 \(\beta\)，阈值与外场无关。[原时钟](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L77-L85) 和 [Selected.represents 与 Conv.band](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L213-L240) 确保 \(\beta\) 与 \(\log(1/a)\) 同阶，且先于全部周期成立。

**固定的内层几何。** 放入一个小立方 \(Q\)，中心有 (L5) 的 \(\mathcal B\)。预留足够的固定边界宽度，使每个碰到 \(\mathcal B\) 的模板都包含于 \(Q\) 内。只对 \(\mathcal B\) 的边作右乘指数变化。若 \(Q\) 的内面全部价格足够小，则经树规范后，其所有内边都落在单位的固定小邻域。确切地，[价格即弦长平方的一半](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L112-L130)，用固定树定规后每条剩边是有限个共轭面及逆面的乘积。这由立方的初等方格同伦得到，所需面数有仅依赖 \(Q\) 的上界。定规可任意延拓到其余顶点。它将右乘指数变量逐边作正交伴随变换，导数范数保持。在精确单位配置，初始导数恰为 (L5)，因为碰到 \(\mathcal B\) 的所有锚点均已计入。故由连续性与有限维紧性，存在固定 \(\gamma,\eta>0\)，在所有上述内面价格小于 \(\gamma\) 时，函数
\[
               f(U)=\sum_{o\in I_\Lambda}D(w_o,o,U)
\]
对 \(\mathcal B\) 的右乘变量有一至 \(q\) 阶导数范数之和至少 \(c\|w\|_1\)。其固定小邻域的 \(q+1\) 阶导数至多 \(C\|w\|_1\)。未碰到 \(\mathcal B\) 的项可以任意大，只改变零次项。

**任意外场下有好立方。** 在边长 \(L\) 的 \(\Lambda\) 内布置 \(J\ge c_Q L^4\) 个互不碰面的 \(Q\)。记 \(S\) 为含有释放边的所有面价和。条件密度为 \(Z^{-1}\exp(-\beta S)\) 乘积 Haar，见 [Wilson 原权](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L29-L58)。若每个 \(Q\) 都有某面价格至少 \(\gamma\)，则 \(S\ge J\gamma\)。反过来，将所有释放边限制在单位附近的一固定小球中。跨边界的面价总和至多 \(C L^3\)，内部的总和可由球半径取小压至 \(c_Q L^4\gamma/4\)。先取足够大的固定 \(L\)，使前者也至多 \(c_Q L^4\gamma/4\)。该乘积球 Haar 质量 \(b_L>0\) 与外场和格距无关。由此全坏的条件概率至多 \(b_L^{-1}e^{-\beta J\gamma/2}\)。当 \(\beta\) 足够大时，某个 \(Q\) 的好事件 \(E\) 有条件概率至少 \(1/(2J)\)。这一步也覆盖 [Gauge.Simple](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Lie.lean#L178-L183) 只假设李代数单纯、群本身可不连通的情况。

**不付小球体积。** 固定上一步的 \(Q\) 和外场，记条件律为 \(\mu\)，指数扰动为 \(U\exp X\)，其余边不动。取 \(r=c_0(1+\beta)^{-1/2}\)，取扰动空间中半径 \(r\) 球的归一 Lebesgue 测度 \(dm_r\)。对每个 \(U\) 保留半球
\[
 H_U=\{X: D_X S(U)[X]\le0\}.
\]
由于只有固定多个面改变，矩阵表示下 \(S\) 对这些变量的 Hessian 一致有界。在此半球
\(S(U\exp X)\le S(U)+Cr^2\)。对任意复数 \(z\)，固定 \(X\) 的右移保持 Haar，故
\[
 \int|f-z|^2d\mu\ \ge\
 c\int_E d\mu(U)\int_{H_U}|f(U\exp X)-z|^2dm_r(X).                       \tag{N4}
\]
确切地，将右边的密度由原点换到移后点至多付 \(e^{C\beta r^2}\)，再固定 \(X\) 变元并舍掉指示函数。没有要求半球依赖 \(U\) 的映射保持 Haar。

将 \(X=rY\)，在单位半球上取 \(q\) 阶 Taylor 多项式。任意方向半球上的多项式 \(L^2\) 范数统一下控其全部系数范数，因为非空开集上消失的多项式恒零，方向参数紧。特别是任意 \(z\) 都不能抵消一次至 \(q\) 次系数。由好事件内的导数界，内积分的平方根至少为
\(c r^q\|w\|_1-C r^{q+1}\|w\|_1\)。
取 \(c_0\) 小，在 (N4) 中代入并对 \(z\) 取下确界即得 (N3)。

## 密集立方、逐频下端和条件概率

把上述固定大立方按固定格步周期摆放，间隔大于单面及所有模板的直径。周期边界留出同样间隔的余带。可以取固定正比例的立方数，且任一固定物理开盒中有与其体积乘 \(a^{-4}\) 同阶的完整立方。给定外部全部链接，原 Wilson 权分解成各立方上的独立条件律。每个锚点只依赖至多一个立方，故总量变成一个外部常数加独立和。

在 (N1) 中，每立方取中心锚点 \(x_0\)，令 \(w=e^{-ipx_0}L_{N,p_{\rm vol}}v\)，其余权与 \(w\) 之差至多 \(C_L a|p|\|w\|_1\)。这里 \(p_{\rm vol}\) 只表示原周期指标。取 \(\delta\) 小，(N3) 可用。同一立方的方差上界为 \(C_L\|w\|_1^2\)，因为原固定多项式在紧配置空间有界。于是
\[
 c a^{-4}(1+\beta)^{-q}\|L_{N,p_{\rm vol}}v\|_1^2
 \ \le\ P^{-4}\operatorname{Var}(Z(v,p)\mid\mathscr B)
 \ \le\ C a^{-4}\|L_{N,p_{\rm vol}}v\|_1^2 .                              \tag{N5}
\]
(L2) 和全方差公式给 (N1)。这也通过离散 Parseval 直接给 [CONTACT 的开盒结论](CONTACT.md)，此处甚至对每个单独格频成立。

在 (N2) 中，任一实单位向量 \(u\) 给 \(v(x)=\sum_j u_jv_j(x)\)。由固定支撑、有限维独立性与一致的一阶导数界，存在仅依赖这组测试的两正常数，使某个固定下界半径的球上 \(\|v^\circ(x)\|_1\) 至少为另一正常数。在这个球中的完整立方，\(w=L_{N,p_{\rm vol}}v(x_0)\) 有下界 \(c a^\zeta\)，而最大权差至多 \(C_L a^{1-\zeta}\)，其中 \(\zeta>0\) 任意小。用 (N3) 后相加得 (N2) 的下端。上端用全部涉及支撑的立方至多 \(Ca^{-4}\) 个及每立方绝对摆幅至多 \(C_\zeta a^{-\zeta}\)。

最后写条件中心化的独立向量和为 \(\sum X_i\)，\(|X_i|\le M=C_\zeta a^{-\zeta}\)，协方差为 \(\Sigma\)。若 \(|t|\le1/(2M)\)，用独立同分布副本 \(X_i'\) 和 \(1-\cos v\ge v^2/4\) 在 \(|v|\le1\) 的界，有
\[
 |\mathbb E(e^{it\cdot\sum X_i}\mid\mathscr B)|
       \le \exp(-t^{\mathsf T}\Sigma t/4).
\]
取 \(b_0=C_d(R+M)\) 及 \(C_d\) 充分大。函数
\(\prod_{j=1}^d(\sin(x_j/b_0)/(x_j/b_0))^2\)
在半径 \(R\) 球内有正下界，其 Fourier 变换支撑在 \(|t|\le1/(2M)\) 中且至多 \(C_d b_0^d\)，由一维区间指示函数卷积即见。平移后积分得任意中心的小球概率至多
\(C_d (R+M)^d/\sqrt{\det\Sigma}\)。取 \(\zeta\) 及方差下端所用的幂损失足够小，得到 (N2)。

## 物理读法

任一固定物理应力方向，商中模单位非零即可应用 (N1)–(N2)。无迹部分由 (U1) 的非退化 Maxwell 张量保证，迹由 (U1) 的带对数缩放保证。二者的尺度不同，不能用固定系数相消。特别是十月指定中心化迹取[原代表截面](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Null.lean#L74-L91) 后可直接使用，不用把它认作某个裸单面。还可取 \(v\) 为真实标签间任意非零方向，并按 (N2) 同时检验一组有限线性无关的联合测试。

对于一个要在全格时间和上作普通均方匹配的估计，只要其可用信息漏掉上述密度的相互隔开微观立方，便有 (N2) 的不可逼近下界。即使允许依赖外部配置的任意可测非线性估计，误差也无法保持紧。若只要求在固定正物理间隔保留反射配对，这个障碍不适用。估计也不排斥能读到每个释放立方的构造。
