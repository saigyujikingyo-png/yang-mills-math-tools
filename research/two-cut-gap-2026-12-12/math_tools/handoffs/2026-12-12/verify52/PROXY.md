# 双切口与有界局域代理的独立审计

**条件结论。** 若在同一条构造轨迹和同一热圆上，对某一固定正宽度内的全部分离生成词都有 [CUT (2)、(7)、(8)](../two-cut-gap/CUT.md) 的统一输入，且弱误差按指定顺序消失，则可用有界代理和对数凸插值传递共同物理率 \(g>0\)。这一归约没有证明实际各向同性细化格族的 (2) 或 (8)。强耦合端、纯电端和另造的共享符号模型不能代入该缺口。

## 一　两处切口与条件预测

在每排切口，给定搬运边界 \(Y_0\) 的时间键 \(\tau_v\)，同一顶点发出的所有空间边共用一个框架。记 \(Y_e=\tau_{\partial_- e}(Y_0)_e\tau_{\partial_+ e}^{-1}\)，反方向切口按同一约定取逆键。两端点所在空间片不同，所以两排的框架可独立选。两弧内部积分只用各自内部链接、端片磁权与内部面。改变边界顶点框架时也改变该弧其他相接键，积 Haar 不变。故两弧边缘 \(\alpha,\zeta\) 分别在各自端点顶点群下不变。用 \(Y\) 换元后得到
\[
 dP(X,Y)=Z^{-1}e^{\beta X\cdot Y}\,d\alpha(X)d\zeta(Y).
\]
未要求两弧等长，未删掉任一弧的边缘密度。若内部词先取规范平均，要在整个支架顶点群上平均。分离两弧的支架不共顶点时，可以独立平均而保存两词的乘积期望。

取实、有界、中心化且在两端各自规范不变的 \(f\)。\(g(y)=E[f(X)\mid Y=y]\) 的分子、分母同时对 \(X\) 作顶点群换元，得到 \(g(\tau Y_0)=g(Y_0)\)。因而 \(g(Y_0)\) 也等于原圆给定未搬运两片的预测。相邻的双片信息并不嵌套。递推 \(f_{j+1}=E[f_j\mid X_{-j-1},X_{j+1}]\) 用的是给定第 \(j\) 对端片后内部与外部条件独立，再投到外一层。这个步骤不能单靠塔式性质。同一顶点上逐边另选框架通常会改变闭走线。复算中的有限符号群仅检查这层区别。

给定 \(G=\sqrt\beta(X+Y)+\xi\)，高斯平方中 \(-\beta X\cdot Y\) 恰消去跨缝项，而 \(|X|^2=|Y|^2=D\)。两边因子分别为 \(e^{\sqrt\beta G\cdot X}d\alpha\) 与 \(e^{\sqrt\beta G\cdot Y}d\zeta\)。因此条件独立，且条件均值 \(H\) 有一个处处规范不变的版本。这里不需要对数凹假设。[Klartag–Ordentlich 定理 1.1 式 (19)](https://arxiv.org/pdf/2406.03427#page=5) 给单个加性高斯信道的方差收缩。这里两端的因子 \(2\) 要另证。

## 二　核、误差和 Hermite 投影

**CUT (1)–(2)。** \(\eta_j=0,\lambda_j>0\) 时在系数空间按常数方向和均值零超平面分解。常数的二次型为负，交叉项为零，故负惯性恰为一等价于均值零部分非负。冗余列在多项式本身恒等为零时进入公共核。对 \(\eta_j>0\)，\(\|p\|_\Box^2\) 一般并非一个二次型，单个惯性检验不再等价。若好集质量为 \(1-\omega>0\)，以好集均值作常数预测，坏集另付 \(4\omega\|p\|_\Box^2\)，好集上 Dirichlet 型先乘 \(1-\omega\) 再由全域型上控。

**CUT (3)–(5)。** 记 \(u=E f^2,v=E g^2\)，则 \(Efg=v=E[E(f\mid G)E(g\mid G)]\)。这里最后一个等式必须使用条件独立。故
\[
 4qv\le \|H\|^2=2E[(f+qg)h]-\|H\|^2,\qquad
 \|f+qg\|^2=u+(2q+q^2)v .
\]
用 (4) 下估被减的平方项，配方后左端乘子是
\[
 4q(1+\lambda)-2q-q^2=(1+2\lambda)^2-(q-1-2\lambda)^2 .
\]
取 \(q=1+2\lambda\)，得到 (5)。若直接有无误差的光滑型不等式，可由有界读数的 \(L^2\) 稠密性得到规范不变子空间的最大相关上端。高斯线性等号例可在此时延拓，单步不需 \(\lambda\le1\)。对有限次矩且 \(\epsilon>0\) 的版本，误差仍含读数上确界，不能直接宣称全 \(L^2\) 最大相关有同一数值上界。

**CUT (6)。** 单边标准高斯的归一化 Hermite 多重指标 \(\nu\) 在平移 \(s\) 下的零次响应为 \(s^\nu/\sqrt{\nu!}\)，其一次响应是对 \(s\) 的四个偏导。固定 \(n\ge1\)，多项式恒等式是
\[
 \sum_{|\nu|=n}\frac{s^{2\nu}}{\nu!}=\frac{|s|^{2n}}{n!},\qquad
 \sum_{|\nu|=n}\left|\nabla_s\frac{s^\nu}{\sqrt{\nu!}}\right|^2
     =(n+3)\frac{|s|^{2n-2}}{(n-1)!}.
\]
后式由每个方向令 \(\nu=\omega+e_i\)，再用 \(\sum_i(\omega_i+1)=n+3\)。以 \(\ell=n-1\) 改写便是原稿的 \(\ell+4\)。当 \(|s|^2\le m/8\) 时两尾合计至多
\[
 \sum_{\ell\ge m}(\ell+5)|s|^{2\ell}/\ell!
 \le2(m+5)(e/8)^m<2(m+5)2^{-m}.
\]
这是标量输入时 Hilbert–Schmidt 范数平方的上端，亦控制算子范数平方。输入取 Hilbert 空间值时，对应算子张量上恒等映射，算子范数不变。

令 \(\mathsf R_e\) 为一边的零、一次响应映射，\(\mathsf S_e=\mathsf R_e\Pi_m\)。从有界 Hilbert 值函数到带五个分量的 Hilbert 空间，Bessel 给 \(\|\mathsf R_e\|\le1\)，尾估计给 \(\|\mathsf S_e-\mathsf R_e\|\le\delta\)。逐边作差时尚未处理的其余变量取上确界，已处理的分量取平方和，误差合计
\[
 \delta\sum_{k=0}^{D-1}(1+\delta)^k=(1+\delta)^D-1.
\]
这里没有使用 \(\Pi_m\) 在上确界范数下收缩。全部响应同时受控的原因是每一步都输出 Hilbert 值。取总次数而非每个实坐标分别限次，保证投影与四元数左右乘法给出的正交变换交换。平方和差和中心化常数坐标的方差差各至多 \((2+\epsilon)\epsilon\|H\|_\infty^2\)。原响应集包含常数和混合导数，故相加得 (4) 的 \((1+\lambda)\) 倍余项。

**CUT (7)–(8)。** \(r_j=(1+2\lambda_j)^{-1}\)。传递弱误差时利用
\[
 \sum_j (1-r_j^2)\prod_{i>j}r_i^2=1-\prod_j r_j^2.
\]
因此 \(\eta_j\) 只取最大值。复读数拆实、虚部后，保守地将 (7) 右端乘二足够。若只在 \([L/8,3L/8]\) 支付 \(\lambda_j\ge ca\)，有 \(\sum\log(1+2\lambda_j)\ge cR/2+o_a(1)\) 对每个固定 \(R\) 成立。固定 \(R\) 先让 \(L\epsilon,\max\eta_j\to0\)，再取 \(R\) 的外极限。式 (7) 左端为协方差平方，取根后才与 \(R/2\) 的时间长相配。对每个 \(\sigma<g\) 得到远端率 \(\sigma\)，末尾再令 \(\sigma\uparrow g\)。若误差仅在外极限消失而没有足够的指数率，不能据此插值。

[模型对照](../two-cut-gap/MODELS.md) 的 (9) 包括两根空间边和两端各六根受搬运影响的边，系数为 \((2+12)/(3\gamma)\)。纯电角向部分需至少四根非平凡边，径向部分以 \(z\ge z(1-z)\) 比较，(10) 的系数为 3。把 (11) 接入 (7) 时采用 \(\min(1,3/(\beta D_{k,l}))\)，不改变 \(\beta=\tau/a\) 的极限。在这条仅去时间截止的模型线上，四边方环给 \(r_\beta^4\)，由 [DLMF 10.40.1](https://dlmf.nist.gov/10.40.E1) 得同一 \(6/\tau\)。三次见证的 Jacobian 有一条径向奇异值 \(3(1-z)/4\) 和三条切向奇异值 \((3-z)/4\)，给原稿 \(B\)。共享符号模型的局部相同来自每个缺边方环对 Haar 未读边积分为零。共同符号使方环均值方差不消失，梯度费用却按 \(1/M\) 下降。它专门检验从小支架推广到全体多项式的风险。

## 三　同一格族上的有界代理

本节只核对十月源码的同一见证，版本为 [3456e5e7](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)。没有把有界代理假设加到任意抽象转移或任意其他构造上。

1. [Run.Ties、again、realized](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Cross.lean#L65-L95) 为同一 \(R.\mathrm{family}\) 保留 Tabs、Scrim、Wcmain 和精化后的 Final。[Final.room](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Spec/Closed.lean#L20-L72) 给出同一提取顺序的 Ordered 与 CellHyp。这个同一性要在调用构造时保留。单独取一份抽象 Final 并不直接给出 Scrim。
2. 对给定有限标签集，先固定足够细的中心尺度 \(J\)，大于各标签的参考层。按 [FinalG.inTime 与 grilled](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/South/FinalG.lean#L48-L83) 的选择用 Tabs 取 \(m\ge J\)。[Dine.dine](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/South/Dine.lean#L49-L81) 在细层 \(k\) 上选定后取得跨 \(N,p\) 的统一上确界。[Origin 与 budgets_at](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Next/UV_STRESS/Atom.lean#L31-L78) 结合给出，在 \(f.\mathrm{late}\) 上
   \[
   \|B_\varepsilon\|_\infty\le M_\varepsilon,\qquad
   \mathcal R_J(U)\le C,\quad
   \mathcal R_J(B_\varepsilon-U)\le\varepsilon,\quad
   \mathcal R_J(B_\varepsilon)\le C+\varepsilon.
   \]
   \(\mathcal R_J\) 是同一原律的全副本 [rootTest](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Cells/Tiling.lean#L220-L228)。最后一项用其半范数性质。这里 \(C\) 与 \(\varepsilon\) 无关，\(M_\varepsilon\) 可以很大。自共轭标签直接使用，复标签拆成两个自共轭标签后合成。[late](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extraction/Orders.lean#L43-L61) 允许精细网格阈值依赖已经固定的周期。
3. **只用一个中心尺度。** 对支撑分离的两词及其反射，设一个展开项有至多 \(m_0\) 个槽，所有槽之间物理距离至少 \(r>0\)。先择 \(a_l<r\)，再取 \(J\ge l\) 使 \(6m_0 a_J<a_l\)，然后才择 \(\varepsilon\)。依 [Cohort.staff 与 cohort 的固定层步骤](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Cohort.lean#L17-L66) 平移粗平铺，使每槽距胞边界至少 \(3a_J\)，且位于不同胞内。将原子及其差按原点函数作字面平移，反射时用 [Placement 的方向变换与 offset](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/RELAY_DIFFERENCE/Placement.lean#L228-L246)，再用 [planted](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Cells/Embedded.lean#L25-L39) 得到各槽费用之积。不能仅凭某个固定 \(J\) 的 Origin 就声称代理满足 [Affords](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Rent.lean#L16-L28) 所要求的所有更细尺度。
4. 对 \(d\) 个原子的乘积词作逐项差分，每项恰有一个差因子。反射平方有两个差因子，故 \(\|F-B\|_{\rm OS}\le d\varepsilon(C+1)^{d-1}\) 对 \(\varepsilon\le1\) 成立。有限线性组合按绝对系数相加。紧支撑分离涂抹词的格求和有归一化 \(a^{4d}\)，绝对系数和一致有界。两侧独立求和时，反射支撑与原支撑之间的正时间缓冲保证跨侧分离。分别减同一热圆上的各自均值只会将差词平方减去 \(|E(F-B)|^2\)。这些估计对固定正向平移后仍成立。
5. [generic](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Space/Configurations.lean#L63-L66) 要求每个坐标轴上都互异，同一位置点与其时间镜像通常不在该集。先用 [Ordered.reads](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extraction/Limits.lean#L26-L46) 对两侧独立涂抹的乘积测试函数传极限。固定 \(s\) 的格点平移取偶数步 \(2q\) 使 \(2qa\to s\)，移动测试函数与固定目标的差由一致连续性、共同紧支撑及上一步统一分离矩上界控制。这样两次极限只需应用于固定测试。必要时再借极限表在分离点的光滑性收缩涂抹支撑。直接处理点词还可用 [uv53 第 4 节](../uv53/README.md) 所列同一轨迹的更强固定周期点核和统一一阶差分界。

## 四　长距指数率返回固定时间

对每个固定 \(\varepsilon\) 选用同一热圆内的同一中心化代理 \(B\)，随 \(a,R\) 变化允许。支持包在正时间区间 \([u,v]\) 的细格层内，吸收两端磁半权，记带插入的弧核为 \(A_B\)，时间层数为 \(L\)。几何反射加复共轭给 \(A_B^*\)。若读数减了均值，弧核也相应减去原均值乘裸弧核。于是
\[
 C_B(t)=E[(\Theta B)\tau_t B]
 =\frac{\operatorname{Tr}(A_B^* T^{2u+t}A_B T^{L-2v-t})}{\operatorname{Tr} T^L}
 =\frac{\sum_{i,k}|(A_B)_{ik}|^2\lambda_i^{2u+t}\lambda_k^{L-2v-t}}{\operatorname{Tr}T^L}.
\]
取两段空弧长度均为正，有限盒内足以安排。即使 \(A_B\) 不自伴，等式仍成立。由 Hölder，\(C_B(t)\le C_B(0)^{1-t/T_*}C_B(T_*)^{t/T_*}\)。选偶数 \(T_*\) 使 \(aT_*=R/2+O(1)\)，等价地把正负两侧从反射墙各移约 \(R/4\)。对 \(t=2q\)，\(C_B(2q)\) 是 \(\tau_q B\) 的反射平方。

若输入是双切口 (7)，直接用于这两份相隔半周的有界模板。若输入是整圆粗片两色的最大相关上界，先按相邻保留片把两份模板分别包入两段不交弧，给定保留片后两弧独立，故可同时换成两端片条件均值，上确界不增。用两色交替投影及 Chebyshev 的有限传播，粗片距离只因包围支撑而损失有界物理长度。单独两张远片的最大相关估计一般不等于两段弧之间的同一估计。

记 \(\sigma<g\)。先固定 \(\varepsilon\)，对每个充分大的固定 \(R\) 得 \(\limsup_{a\to0} C_B(T_*)\le C_\varepsilon e^{-\sigma R/2}\)，常数与 \(R\) 无关，可吸收固定的支撑损失。在固定 \(s\) 的平方根估计中，\(C_\varepsilon\) 只付 \(q/T_*\) 次幂，随外极限趋于一。近端用 \(C_B(0)^{1/2}\le C_F(0)^{1/2}+O_F(\varepsilon)\)，固定距离端把 \(B\) 换回 \(F\) 也只损失 \(O_F(\varepsilon)\)。于是
\[
 C_F(s)^{1/2}\le O_F(\varepsilon)
 +\big(C_F(0)^{1/2}+O_F(\varepsilon)\big)e^{-\sigma s/2}.
\]
最后 \(\varepsilon\downarrow0,\ \sigma\uparrow g\)。这个次序只要求原读数的分离矩极限，完全不需代理本身有极限。若先在长距端把误差换成 \(e^{-gR/2}+\varepsilon\)，其 \(2s/R\) 次幂将趋于一，指数率会消失。

若直接中心化适用于全部正时间分离词，上式迫使混合表中每个中心化向量的零能投影也为零。对每个固定分离点词，复原其点值后，由 [相分解、字符连续性和满支撑](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Phase/Mixture.lean#L78-L147)，相均值相对混合均值的平方偏差的平均不超过混合中心化长距极限，因而为零。连续性把这一结论传给所有支撑相。若初始读数仅是时间差分，直接按[相支撑检验](../../../../scalar/phase_support.md)传正能窗，不额外断言各相均值相同。要从每个词推到完整物理空间，仍应采用[同一表上稠密生成词与正半群的识别](../../../../scalar/phase_words.md)。当共同率只覆盖某一固定正宽度，可用[混合表的小开盒稠密性](RESISTANCE.md)或[逐相局部词稠密性](../../../../scalar/local_word_density.md)完成传递。

复算使用[本目录脚本](check.py)的 `finite_os`、`hermite` 和 `frame_test`。它们分别验证非对称实插入的正向反射平方、四元数单边的总次数系数、两张方环上的共同顶点换框。均为有限代数复核。
