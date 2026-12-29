# 第 104 轮独立审计　片置换群的颜色条件与共同单步映射

2026 年 12 月 14 日。审计对象为[覆盖稿 §5.1–5.2](../physical-atlas104/README.md)和[导数稿 §3.2、§4](../physical-firstaudit104/README.md)。原群记作 \(G\)，原忠实表示维数 \(r\)，\(D=\dim G\)，\(\mathfrak g\) 非阿贝尔单。辅助群记作 \(K\)，把 \(H\) 留给对数物理尺度。路径均相对[十月固定版本的 YM 目录](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM)。

**可交付的归约。** 只为小盒导数使用覆盖时，辅助群的需求可以停在下文的有限步条件 (L)。在这个条件下，取一只辅助方盒逐 \(N\) 选裸中心，用同盒三个分支事件完成两侧校准。无需辅助群上的全历史选择、不同周期之间的调参比较、热迹上下界、重构或极限唯一性。原群的热表、裸移位比较和小盒积分仍采用前轮纸面结果。这一路线不处理覆盖稿中还要放大原盒、跨盒或取固定层极限的其他结论。

| 内容 | 证明范围 |
| --- | --- |
| 用全群保持的理想替换全部李理想，推出不变型、Casimir 与斜率比例 | [Cover.lean](Cover.lean) 在原十月颜色坐标内证明。输入为分片的线性同构、逐片括号、片间可达性与度量归一。具体矩阵半直积到这些输入的识别见 §1 的纸面证明 |
| 单步使用的若干原引理 | [source_cases.py](source_cases.py) 从锁定的源码抽出局部声明，在临时模块改前提并编译。§2 说明覆盖范围 |
| 选中心的连续实变量引理 | `FixedBand.center` 已编译。§4 构造满足引理条件的数值试验 |
| 同一映射与重新定价，二阶绕圈校准、位移响应 | §3–6 为纸面推导。完整十月生产模块在新前提下的重编译仍缺，故把 (L) 明列为可独立核验的入口 |

## 1　一个足够的群条件

令 \(E\) 是有限阿贝尔群，\(q=|E|\)。在 \(\bigoplus_{z\in E}\mathbb C^r\) 上取
\[
 K=G^E\rtimes E,\qquad ((g,\pi)v)(z)=g_z v(z+\pi).
\]
再直和 \(l\ge0\) 份只读置换的同维表示，令 \(a=q(1+l)\)。取 \(a c_G>128\)。表示忠实，因每块的非零位置确定 \(\pi\)，原表示又忠实。有限并紧闭。第一块中每个非平凡平移所在的矩阵块与单位块错开。故任意单位出发的一参数子群一直留在 \(\pi=0\) 的部分。对此曲线在零求导得到逐块生成元，附加各块导数为零。反过来任意这样的直和指数逐块都在群中，正是 `Gauge/Lie` 的 `Generates` 定义。由 `Gauge/Colors` 的 `colorIso` 和 `trace_color` 得线性同构 \(e:\mathfrak k\to\mathfrak g^E\)，若 \(\iota_z\) 为单片嵌入，则
\[
 e([x,y])_z=[(ex)_z,(ey)_z],\qquad
 \langle x,y\rangle_K=a^{-1}\sum_z\langle (ex)_z,(ey)_z\rangle_G .
 \tag{C1}
\]
纯平移共轭把 \(\iota_i x\) 送到 \(\iota_j x\)，取平移 \(i-j\)。这里 \(e\) 无需保持未经缩放的内积，任意正交颜色基均可。

以下记 `Joint` 为存在非零括号，且每个同时受所有 \(\mathrm{ad}_x\) 与所有 \(\mathrm{Ad}_u\) 保持的实线性子空间都是零或全空间。对上面的 \(K\)，任意这种非零子空间取 \(x\ne0\)，取 \(x_i\ne0\)。原单代数中心为零，故某个 \([\iota_i y,x]\) 在第 \(i\) 片非零且仅在该片有值。子空间与该片交为非零李理想，包含全片，再依次移到每一片。由此得 `Joint.ofSheets`。\(q>1\) 时单片仍是非平凡李理想，十月 `Gauge.Simple` 本身不成立。

### 1.1　`Joint` 的三个推论

1. 全部括号的张成空间受群共轭保持，非零而且是理想，故为全空间。内积下每个 \(\mathrm{ad}_x\) 斜自伴，所以中心等于该张成空间的正交补，因而为零。见 `perfect, linear_zero, center`。
2. 对实双线性型 \(B\) 只要求 \(B(\mathrm{Ad}_u x,\mathrm{Ad}_u y)=B(x,y)\) 对全群成立。微分得 \(B([x,y],z)=-B(y,[x,z])\)，由反对称性也等于 \(B(x,[y,z])\)。轮换得 \(B([x,y],z)=B(z,[x,y])\)，由第 1 项得对称。写成 \(B(x,y)=\langle Ax,y\rangle\)。\(A\) 自伴且与两种作用都可交换，任一非零特征空间由 `Joint` 充满全空间。因此 \(B\) 为标量倍内积。复值型取实部、虚部即可。见 `velocity, infinitesimal, symmetric_scalar, real_scalar`。
3. 负 Killing 型受全群保持。其系数恰为 `Gauge.casimir`，因为该定义在正交基上取平均。非零括号给该系数严格正。对 \(X=\iota_i x\)，\(\mathrm{ad}_X\) 仅在第 \(i\) 片非零。由矩形线性映射的迹循环律或分块迹公式，
\[
 -\mathrm{tr}_{\mathfrak k}(\mathrm{ad}_{\iota_i x}\mathrm{ad}_{\iota_i y})
 =-\mathrm{tr}_{\mathfrak g}(\mathrm{ad}_x\mathrm{ad}_y).
\]
取 \(x=y\ne0\)，用 (C1) 约去其模平方得
\[
                C_A(K)=a C_A(G),\qquad c_K=a c_G.                 \tag{C2}
\]
见 `pin_killing, scale`。这里没有额外的 \(q\) 因子。

**反向对照。** 在 \(\mathfrak{su}(2)^2\) 上只读第一片的内积，满足全部无穷小不变等式，却不满足交换两片的不变等式。复算用两个三维向量积代数，把一般实双线性型的 36 个坐标全部保留。六个生成元对应的线性约束秩为 34，加入交换两片后为 35。该反例也说明单独保留无穷小不变的 `bilinear_real` 会导致错误推广。

## 2　单性在哪些地方真的被使用

在新命题里，原有的 `Gauge.Simple` 保持原义，辅助数据的前提另取 `Gauge.Joint`。只替换参数的调用中，`Simple.nontrivial_color`、`trace_adjoint`、`casimir_pos`、`slopeConstant_pos` 分别有同形的新版本。全群等式必须在微分之前保留。

| 十月源码中的位置 | 本地替换 |
| --- | --- |
| `Gauge/Casimir` 30、99、118、142 | 不把普遍李理想命题用于 \(K\)。§1 的 `stable` 只用于交换子张成和受全群保持的特征空间。负 Killing 型的全群等式由 `killing_full` 给出 |
| `Push/FINITE_DETECTION/NoLinear` 32–43，`Next/STATIONARY/Joint/OnShell` 77–100 | `center_trivial, color_fixed_at, color_fixed` 分别由 `center` 或 `linear_zero` 推出 |
| `Push/STRESS_FLUX/Color` 42、68–86 | `linear_zero` 的前提足够。`bilinear_real` 改用全群不变。`bilinear_invariant` 在实线性泛函作用后仍保有该假设 |
| `Push/LOOP_COEFFICIENT/Color` 37、76，`Next/MAXWELL/Simple` 46、72，`UVNext/FREE_STRESS_CERTIFICATE/Color` 42、90，`Extra/WEAK_SCALING_ACTLAW/Color` 30、67 | 前一个调用均由 `perfect` 或 `linear_zero` 给出。后一个调用分别取原 `hi, H, hi, hB` 输入 `real_scalar` |
| `FullVolume/Scalar` 26，`Extra/MULTISOURCE_TRAJECTORIES/Collision` 39 | 仅需非零矩阵括号，改取 `matrices` |
| `Next/STATIONARY/Films/LeadingRay` 405–408 | 对 `iris s` 使用 `iris_tones s hs`，其中 \(v\) 取遍全部群元 |
| `AnalyticBridge/VERIFIED_RESET_STEP/Projection` 36–39 | 对 `labelForm` 使用同段的 `h` 直接读出标量系数。`hessian_color` 把整个群的共轭作用移到两条 `wedge` 上。若把 `h` 先交给 `bilinear_infinitesimal`，就丢失了片平移条件 |

上表第 2–5 行的 16 条局部声明在 `Cases.lean` 临时模块重验。原型中 `G.Simple` 改为 `G.Joint`，另在 `bilinear_real` 改不变性的输入。两个非零矩阵括号调用保留原证明主体，只把 `h.1` 改为 `h.matrices`。第 6–7 行的领域专用对象仍按原文作纸面识别。

以 `FullVolume/Stage/Radars` 和 `FullVolume/Gain/Motion` 两个文件为根，扫描原文件行首 `import YM.…` 的可达图，得 5,399 个模块。其中显式 `.ideals`、`invariant_scalar`、`bilinear_real` 计 21 个位置。覆盖稿另列的 `RG08/Rudder/Loop/Console` 第 60 行不在这两个根的文字可达图内。若另需它，`RG08/Rudder/Sym/Lien` 第 28 行起的 `dressed` 第一项正是全群式，经 `both_pair` 得到所需的两色等式。

另对显式绑定为 `G.Simple` 或 `H.Simple` 的变量名查直接投影和模式拆解。[audit.py](audit.py) 的 `unpacking` 筛出 13 处。其中 `Gauge/Casimir` 23、38 和上表第 5 行两处确实读原定义。其余 9 处逐条回读后，均为重用的局部变量或 `by_cases` 的命名，位置随脚本保留。导入图和词法扫描只用于缩小人工复核范围，无法排除隐式参数、自动化证明或其他解构方式对旧定义的依赖。

## 3　只取单步数据

以下给出可独立采用的入口。取与某份原群比较历史 \(G'\) 共有的奇块长 \(L_i\ge3\)，记 \(d_0=1,d_{i+1}=L_i d_i\)，辅助基底整边 \(R\in16\mathbb N\) 充分大，\(G'\) 以 \(2R\) 为固定锚点。写
\[
 c=c_K,\quad n_i=R d_i,\quad b_i=\bar\beta+c\log d_i,\quad
 M(x)=\exp[(\log\log x)^2].
\]
阶段 \(J_i\uparrow\infty\) 每步至多升一。原表和 \(G'\) 之间仍按[同群尺度律](../../2026-12-13/physical-renorm91/SCALING.md)比较。

**有限步条件 (L)。** 下列数据对全部充分高的顶层 \(N\) 成立。在原参考 \(x_i=b_i\) 和正移参考 \(x_i=b_i+u\) 分别使用。正移部分只要求 \(u=h+O(1)\)，从第 \(m\) 层到 \(N\) 层，\(d_m=(\log h)^{A+o(1)}\) 或 \(d_m=h^{\delta+o(1)}\)，\(A\ge10\) 固定，\(\delta>0\) 足够小，\(J_m=J_{m+1}\)。数据可以依赖 \(N\)，全部估计对这些层一致。

1. 使用[原局部核与路径预算](../../2026-12-12/physical-rg83/INPUT.md)的真实 Wilson 启动、逐场核推前、`Lives (spatial A).bake`、非负归一密度和原活动预算。两种参考值共用各步分支和预测器、路径与 \(\alpha_i=\mathrm{kin.alpha}(N,i)\)，噪声随实际输入强度取值。每个参考系各自的掩膜、路径读数及布局在改变实际裸值前固定。保留
\[
 L_i+J_i+C_i+\sigma_i^{-1}+\lambda_i^{-1}\lesssim 1+\log b_i,
 \quad |\alpha_i+c\log L_i|+1\le d_i^{\rm err}
             \le J_{i+1}^{-2}\log L_i.                           \tag{C3}
\]
\(C_i,\sigma_i,\lambda_i\) 分别为路径大小、指数宽度和直接项下端。支集指数为 100。第一式的右侧是旧 \(b_i\)。
2. 取 \(w(x)=x^{-1/32}\)，\(\gamma_i=x_i w(x_i)\)，\(y_i=w(x_i)^{-1}\sqrt{\beta_i/x_i}\)。对 \(17/20\le w(x_i)y_i\le23/20\) 的每个实输入和范数至多 \(1/8\) 的活动，在固定输入布局上有同一单步映射
\[
 (\beta_{i+1},A_{i+1})\longmapsto
   (\beta_{i+1}+\alpha_i+e_i,\ A_i),\qquad
 |e_i|\le f_i\le Cx_i^{-1/10},\qquad \|A_i\|\le1/8.               \tag{C4}
\]
启动也落入同一小球。若 \(\xi_i\) 为活动差范数，\(s_i=|y_i-\tilde y_i|\)，则对同一份数据的任意两输入
\[
 \xi_N\le s_N/16,\qquad
 \xi_i\le\max(s_{i+1},\xi_{i+1})/16,\qquad
 |e_i-\tilde e_i|\le8f_i\max(s_{i+1},\xi_{i+1}).                 \tag{C5}
\]
3. 要接导数稿，再保留 `bootP, incomeP` 的局部级数与 `Hits.jingle` 的实值识别。在正移部分用到八阶时，允许在数值换元里取 \(w(x)=x^{-3/256}/256\)。§4–5 的中心与校准只需前两项。

(L) 量化于各有限盒的输入，未要求同一只盒中不同 \(N\) 的输出收敛。接下来解释在十月证明中如何定位它。这些位置提供重做生产证明的一条路线，不能把原 `Gauge.Simple` 版本直接套在 \(K\) 上。

### 3.1　比完整选择早的生产入口

取 `Branch/Pick` 137 的 `Axial.viable`，其假设只有紧矩阵群和正惩罚。按 `R2I/Campaign/Clock` 61–72 取阶序 \(4,6+i,2+i,100\)，令 \(v=d=1/1024\)，取 \(q_{\rm gain}\) 满足 `choir`，以 `Jams.ball_on` 得 \(t\) 使 `sphere` 成立。这里 \(q_{\rm gain}\) 与片数 \(q\) 无关。

只向 `FullVolume/Stage/Radars` 74–76 的 `radars` 要求辅助群版本。该处的量词先给 `Sheet` 和 `WithStage`。依 `PhysicalNext/UNMASKED_THROUGH_LAUNCH/Dome` 81–85，后者把支集指数固定为 100。取 `FullVolume/Stage/Unfound` 28–39 所用的简单 `Tariffs, Scope, Tariff`，并取 \(PB(i)=i+2\)。在入场下限以上，对**每一**份 `Rolls`，事先付完各表和延迟以后，对**每一**份合格的 `Bar, Wait, Levels` 和满足 `Paid, AsDivisors` 的整格，得到 `Directed` 及 `B.a=a` 等式、`Factor`、跨度费用、`Degree, Savvy, Roofing, AtTop`。可在延迟选完后进一步提高 `betaEntry`，并按 [CLOCK §2–3](../../2026-12-13/physical-renorm91/CLOCK.md) 与 \(G'\) 逐阶段共选奇数块长和停留步数，再选 \(R,2R\)。在 \(K\) 侧可直接用零等待。`Poetry` 所需的 (C3) 首式只须对固定阶段 \(j\)，使所有 \(i\le j\) 的有限张表及 \(L_j\) 被 \(\log x\) 控制，故加一个有限的阶段门槛就够了。`PCalc/Loop` 110 的 `kinetic` 与 `RG/History` 114 的 `driftSmall` 给 (C3) 末式。

还有一处方便核验的细节。`FullVolume/Stage/Trading` 22–34 的 `company` 同时给两份 `Sheltered`，参数为 \((1/16,1/16,1/8)\) 和 \((t,t,1/8)\)。同一处第 23 行给每个目标的 `halo = 500`。`Stage/Radars` 37、66–69 选其中同一份目标 \(R'\) 装入 `Factor.target` 槽，对照 `PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Roost/Foundry` 26–48 的字段次序。若沿证明保留这个等式，正移计价时 [SUFFIX §3](../../2026-12-13/physical-renorm91/SUFFIX.md) 的局部 `maxFixed` 可直接取 \(144\cdot500+1930=73930\)。只用 `radars` 的导出命题时，仍有 `Release.base` 的跨度费用供 SUFFIX 原证明使用。

正移计价按 SUFFIX §2–4 的局部拆解，或 [PRICE](../../2026-12-13/physical-renorm91/PRICE.md) 的数值改写。使用同一份旧路径和预测，逐层取 \(x_i=b_i+u\)。原参数表、核、格边数不变。`Degree` 和 `Savvy` 对 `betaEntry` 以上全称，见 `FullVolume/Sym/Prices` 84 和 `Sym/Shorn` 32–35。两份 `Sheltered` 都要转移。移位覆盖预算只多固定的 \((1+\log h)^2\) 量级，\(d_m\) 足够支付。这里共用的是重新定价以后对全实段固定的映射。新旧计价的映射不必相同。

### 3.2　无需额外数值前缀的启动

令启动常数 \(a_0=1/1024\)。`FullVolume/Rise/Yes` 47–56 的 `sunsets` 对每个阶段 \(j\) 给出一个数 \(X_j\)。当 \(x\ge X_j\)，对任何 `Levels` 及层号，只要该层阶段表为指定的 `profile j`，参考强度等于 \(x\)，就有**整份** `Purch` 的 `permits, debit, height`。这正是第 77 行起 `quotes` 在 `collect_upper` 后获得的全称式。

在上一小节选延迟时额外要求 \(\mathrm{betaEntry}(j)\ge X_j\)。高层 \(N\) 满足
\[
        X_{J_N}\le b_{N-1}\le b_N\le x_N.
\]
第一步来自旧 `Paid.pays` 在 \(N-1\) 的取值。因此正移计价的顶层也有整份 `Purch`，包括刚好 \(m=N\) 的情形。可任取正移量 \(u\)，不用把它取成首个块长对数的整数倍。

在 `FullVolume/Rise/Lemon` 21–38，`plenty` 只通过 `he A.bar A.asks _ A.B.valid N` 取得这份 `Purch`。另一项由 `direct≤1` 与 `permits` 给出。随后 `speaks` 用 `Allows, AtTop`，`columns` 还读 `debit, height`。`Table/Whiz` 30–54、70 起的 `at_top, cycle, instruct` 对所固定的 \(N\) 只读这些结论。由此可把这些证明对 `Tent.Credit` 的调用展开到本层，不必假定新延迟满足旧时钟的全程 `Credit`。

### 3.3　比较时必须固定哪些选择

* `FullVolume/C/Ribbon` 30–44 的 `Chord.acquires` 先固定 `tone`，并对每个输入布局选择同时满足两份退役估计的 `order`。`Table/Vola` 34–66 的 `passage` 给定输入 `Team` 后先选一个输出 `Team`，再对该输入布局的所有 `Director` 提供代表。用 `Table/Whiz.cycle` 从顶层下降即可得到一套 `Circle`。不允许每个裸参数重新选布局。
* `Table/Vola.register` 接受的是 `Lives (spatial A).bake`，无须试验数据具有真实历史。`Orbit/Stardust` 33、52、65 的 `gloss, savory, staff` 也是这一层次。逐场推前用 [FLIGHT §1–3](../../2026-12-13/physical-real89/FLIGHT.md) 的 `W.at_turn` 与 `Return.settled`。`C/Songbook.supplier` 的输入包含完整 `PeriodFuture`。因而下文截断过的试验，不能只凭常值曲线对它调用 `supplier`。对实际无截断的真实轨道可另保留完整登记。
* `Table/Mirth.switchyard`、`Table/Aces.espy` 允许剥掉场无关标量，不改变 `reading` 或 `drum`。`Gain/Motion` 26–36、`Gain/Rate` 78–101 给 `bootN, bootD, termsN, ticket`。\(\mathrm{glint}=1/128\)，故实际活动界为 \(4a_0\) 或 \(d\)，收缩系数至多 \(8/128\)。`Table/Vola.Delta` 定义中明确减去同一步的 \(\alpha_i\)。`Table/Mirth.fn` 与 `Sym/Purse.chores` 给
\[
 f_i=\frac{v\,\mathrm{Time.credit}(K,P_i)x_i^{-11/10}}
              {x_i^{-1}M(x_i)^2}\le C x_i^{-1/10}.
\]
于是有 (C4)–(C5)。活动代表取值于实际的 `Home` 空间，解析及范数比较在其等距嵌入的完备化中进行。

## 4　每个有限顶层自己选中心

### 4.1　射击只求存在

固定充分高的旧层 \(m_0\)。设
\[
 E_i=\sum_{k=m_0}^{i-1}d_k^{\rm err},\qquad
 w_i^*=b_i/16 .
\]
由 (C3)，提高 \(m_0\) 可使 \(E_i<w_i^*\) 对全部 \(i\ge m_0\) 成立，且 \(E_i=o(b_i)\)。确实
\(\sum_{m_0\le k<i}\log L_k=(b_i-b_{m_0})/c\)，对 \(J_{k+1}^{-2}\) 先分出有限首段即可。另要求 \(f_i\le1\)。

每个 \(N\ge m_0\) 对实数 \(t\) 造有限步试验。置 \(r_N(t)=t\)，记 \(\pi_i\) 为截到 \([-w_i^*,w_i^*]\) 的投影。实际送进启动或一步计算的强度取 \(\widehat\beta_i=b_i+\pi_i(r_i)\)，对应平方根坐标记为 \(\widehat y_i\)。从顶层启动取得活动 \(A_N\)。在 \(i+1\to i\) 步，以 \((\widehat y_{i+1},A_{i+1})\) 求 (C4) 的 \(A_i,e_i\)，设
\[
 r_i=r_{i+1}+\alpha_i+c\log L_i+e_i .                              \tag{C6}
\]
要保留右侧第一个**未经截断**的 \(r_{i+1}\)。即使上一层试验不是真实推前，(L) 也允许以新强度和所得活动继续计算。所有输入的平方根都严格在准入区间内。由 (C5) 逐步得 \(r_i,A_i\) 连续。由 (C3)–(C4)，\(|r_i-r_{i+1}|\le E_{i+1}-E_i\)。

故 \(|r_{m_0}(t)-t|\le E_N\)。在 \([-E_N,E_N]\) 两端取值夹住零，选 \(t_N\) 使 \(r_{m_0}(t_N)=0\)。再从底向上用同一个差界，得
\[
 |r_i(t_N)|\le E_i<w_i^*,\qquad m_0\le i\le N.                    \tag{C7}
\]
这一步在 `FixedBand.center` 中证明。于是这条特定试验从未真正截断，逐层使用的输入正是上一步的输出，(L) 的逐点推前等式使其成为真实 Wilson 轨道。令
\[
               A_N^K=b_N+t_N=c\log d_N+o(\log d_N).
\]
此处不需要 \(N\) 与 \(N+1\) 两次射击有相同解，也不需要 \(t_N\) 收敛。

### 4.2　同一顶层裸值的高段与移位段

令 \(h\to\infty\)，\(j\) 为 \(b_j\ge200(1+h)\) 的首层，取 \(N\ge j\)。在旧计价上把 \(A_N^K\) 换为 \(A_N^K+h\)。按 (C5)，两条轨道的温度差 \(D_i\) 与平方根坐标差 \(s_i\) 满足
\[
 |D_i|=\gamma_i(w_i+w'_i)s_i,\qquad
 w_i=\sqrt{\beta_i/b_i},\qquad \gamma_i=b_i^{31/32}.
\]
只要输入层有 \(\xi_{i+1}\le s_{i+1}/8\)，
\[
 |D_i-D_{i+1}|\le a_i|D_{i+1}|,\quad
 a_i=\frac{8 f_i}{(17/10)\gamma_{i+1}},\quad
 \sum_{i\ge j}a_i=O(b_j^{-11/160}).
\]
最后一式用 \(b_{i+1}-b_i\ge c\log3\)。从 \(D_N=h\) 先得 \(|D_i|\le2h\)，联同 (C7) 即知输出仍在准入区，再得 \(s_{i+1}\le2s_i\)，故下一个活动差仍小于 \(s_i/8\)。因此旧计价上 \(D_j=h+O(h^{149/160})\)。这个比较只在同一套单步映射中使用。

现在对 \(A_N^K+h\) 启用新计价 \(x_i=b_i+h\)，一直运行到 (L) 指定的 \(m<j\)。不同计价之间只用 [SUFFIX §6 的 (U4)](../../2026-12-13/physical-renorm91/SUFFIX.md) 在 \(i\ge j\) 的逐步同裸值比较。它要求两边实际输出有路径和活动预算，噪声之外的核相同，\(x_i\asymp b_i\lesssim1+\log n_i\)。前两项由 (L) 给出，最后一项只在高段使用。每个新输出尚未核实准入时，(C3)–(C4) 先给它的绝对值为 \(O(b_i)\)，就可作该步 (U4)，推出它与旧计价移位轨道在本层相差至多 \(e^{-\sqrt{n_i}}\)，因而再次准入。这里没有拿 (C5) 直接比较两种活动空间。

在 \(j\) 处新轨道相对 \(x_j\) 的偏差为 \(o(h)\)。往下到 \(m\)，按 (C3)–(C4) 各步偏差变化至多 \(d_i^{\rm err}\)，总和 \(o(h)\)，故准入保持。在每一步与旧**中心**作差，共同的 \(\alpha_i\) 消去，残差和 \(\sum_{m\le i<j}O(b_i^{-1/10})=O(h^{9/10})\)。由 (C7) 得
\[
            \beta'_m=h+O(h^{149/160}+b_m).                       \tag{C8}
\]
固定参考 \(x_i=b_i+h\)，实际裸位移从 \(h\) 换成 \(h+\sigma\)、\(|\sigma|=o(h)\) 时，同证得右侧首项换为 \(h+\sigma\)。可把 200 预先提高到 400 留余量。以上各界统一于 \(N\ge j\)，使得下面校准时 \(h\) 可以随 \(N\) 发散。

## 5　同一只辅助方盒校准两个方向

本节只用有限格实积分。取 \(E\) 中四个独立的二阶元 \(\tau_0,\ldots,\tau_3\)。导数稿 §3 的 \(E=C_{2112}\times C_8\times C_{16}\times C_{64}\) 已经具备，可分别取四个循环群的半周。若另一个任务所用的 \(E\) 不具备此性质，可在构造之初取 \(E\times C_2^4\)，旧标号在新增因子取零，覆盖份数及概率公式中的权按新 \(q\) 重算。

令 \(p_0,p_s,p_l\) 是原格 \(K\) 的片分支平坦且绕圈分别为
\[
 (0,0,0,0),\quad (0,\tau_1,\tau_2,\tau_3),\quad
 (\tau_0,\tau_1,\tau_2,\tau_3)
\]
的概率。相应的覆盖分量数分别为 \(q,q/8,q/16\)，每份形状按基底边计为 \(1^4,(1,2,2,2),2^4\)。在辅助群的顶层裸值 \(a\beta\) 下，按[覆盖稿 (4)–(6)](../physical-atlas104/README.md)，精确有
\[
 \mathcal T_N(\beta):=2\log Z^G_N(R;(2R)^3;\beta)
                          -\log Z^G_N(2R;(2R)^3;\beta)
           =\frac{16}{q}\log\frac{p_s}{p_l}.                     \tag{C9}
\]
\(Z^G_N\) 的格距为 \(1/d_N\)。目标是 \(2R\) 方盒的半时长检验，空间三轴也必须先加倍。只在时间圈加二阶元会把空间错留在 \(R^3\)。

### 5.1　正移位时的实值估计

令 \(a\beta=A_N^K+h\)，\(h\to\infty,\ h=o(b_N)\)。我们证明
\[
 \mathcal T_N((A_N^K+h)/a)=
       \tfrac D2\log h+\mathbf1_{D=3}\log\log h+O(1).             \tag{C10}
\]
这里既没有用 \(K\) 的热迹上端，也没有预用原物理表的概率下端。

**第一步，先找一个有正质量的事件。** 由 (C2)、(C7)，\(\beta\sim c_G\log d_N\)。覆盖稿 (7) 对非平坦片分支给
\[
 \Pr(\text{有非平坦分支面})
 \le (Rd_N)^4\exp[-a\beta/8+C\log(a\beta)]
 =O_L(b_N^{-L})\quad(\forall L>0).
\]
故由同稿 (6)，\(p_0\ge1/(2q^4)\)。这是原格的概率，尚未使用粗格积分。

**第二步，读出粗格。** 在 (C8) 取 \(d_m=(\log h)^{A+o(1)}\)，\(A\ge10\) 充分大且固定，\(n=Rd_m\)。置 \(B=\beta'_m/a\)，\(\epsilon=B^{-1/2}\)，\(\rho=\epsilon n^5\)。粗格要求分支全平坦、有指定绕圈，并要求每张提升 \(G\) 面弦距至多 \(\rho\)。记概率为 \(\widetilde p_v\)，\(v=0,s,l\)。由覆盖稿 (4)，粗格各面 \(q_K\le\rho/\sqrt a\) 足够保证面条件，反过来所取域的 \(q_K\le\sqrt{q/a}\,\rho\) 充分小使所有掩膜全开。

说明这里的概率误差对变动的 \(h\) 也足够。粗格面失效可直接用 [HOLONOMY §2](../../2026-12-13/physical-renorm91/HOLONOMY.md) 的指数矩，门槛 \(t=x_m^{-1/2}M(x_m)\) 大于上述两个弦距尺度。总费用至多
\[
 \Pr\{\exists f:q_K(U_f)>\rho/\sqrt a\}
       \le\exp\{C n^4\log h-c_1\lambda_m n^{10}\}=O_L(h^{-L}).
\]
因 \(b_m=O(\log\log h)\)，由 (C3) 有 \(\lambda_m^{-1}=O(1+\log\log\log h)\)。该估计只在本节的对数幂边长使用。

绕圈误读用[导数稿 §5.1](../physical-firstaudit104/README.md)所述两端平坦的二维片比较。具体地，对 \(i>m\) 用移位预算 \(x_i\) 及原 \(d_i\) 上的反射网格，取 \(\delta_i=10^{-4}/(i-m)^2\)，见证大小至少 \(n d_i/d_m\)。即使只用 [BANDS §2](../../2026-12-13/physical-renorm91/BANDS.md) 的较弱逐点费用 \(\Phi_i=c_2 M(x_i)/(1+\log x_i)^P\)，有
\[
 \log n_i=O(\delta_i n d_i/d_m),\qquad
 \log(1/\delta_i)=O(1+\log x_i).
\]
第一式由 \(d_i/d_m\ge3^{i-m}\) 及 \((\log z)/z\) 的最终单调性得出，第二式由 \(x_i\gtrsim i\) 得出。连接树的位移计数和层和因此仍至多 \(C\exp(-c_3\Phi_m n)\)。该估计和顶层非平坦上端一起给
\[
          |p_v-\widetilde p_v|=O_L(h^{-L})\qquad(\forall L>0).     \tag{C11}
\]
顶层项可如此吸收是因为 \(h=o(b_N)\) 且一开始取 \(ac_G>128\)。仅知道逐个固定 \(h\) 的 \(o_N(1)\) 不足以作这次吸收。

**第三步，分子相除。** 在第二步的域上，直接项按 (C1) 逐片分拆，行平方按路径字逐片提升。具体地，正交投影逐块作用，路径输运把末片的颜色搬回出发片。各行系数对颜色为实标量，色内积给 \(1/a\)，故各分量强度正是 \(B\)。未分拆的正则活动、三次、四次和 loop 的全盒上端是
\[
     O\!\left(n^4\{x_m^{-11/10}
       +h(1+\log b_m)^C(\rho^3+\rho^4)+M(x_m)^{O(1)}\rho^2\}\right)
       =o(1).
\]
按路径宽度把字截到 \(\lceil(1+\log x_m)^6\rceil\) 只多 \(o(1)\)。所有分子有相同的平坦场 Haar 系数 \(q^{-3n^4-1}\) 及相同的归一化。用 \(m_v=q,q/8,q/16\) 表示分量数，\(Z_v^{(0)}\) 为单个提升 \(G\) 分量的直接项加行平方积分，得
\[
      \frac{\widetilde p_v}{\widetilde p_0}
       =\frac{(Z_v^{(0)})^{m_v}}{(Z_0^{(0)})^q}\exp(o(1)).
\]
只在原单代数 \(G\) 的分量上用[短盒稿 §3–4 的 (13)、(14)](../physical-curvature104/README.md)。三只形状、同一组行系数满足
\[
 Z_v^{(0)}\asymp F_{V_v}\,M_*(h),\qquad
 M_*(h)=h^{D/2}(\log h)^{\mathbf1_{D=3}},\qquad V_v=n^4 q/m_v ,
\]
其中 \(\log F_V\) 与 \(V\) 成正比，故
\[
       \widetilde p_v/\widetilde p_0\asymp M_*(h)^{m_v-q}.          \tag{C12}
\]
第一步和 (C11) 使 \(\widetilde p_0\) 有正下界。于是 (C12) 先给 \(\widetilde p_s,\widetilde p_l\) 的固定负幂下界，才用 (C11) 转回 \(p_s,p_l\) 的对数。因为 \((16/q)(m_s-m_l)=1\)，(C9) 给出 (C10)。需要的误差次数可以依赖全部片数。这个办法也适用于导数稿的四种固定覆盖形状，可直接以粗分量估计提供其 (F7) 所需的下界。

### 5.2　排除两侧逃逸

令 \(B_N^{G'}\) 为 \(G'\) 在 \(2R\) 方盒的中心裸值，记 \(\Delta_N=A_N^K-aB_N^{G'}\)。由 (C2)、(C7) 和原群 `Selected.running`，\(\Delta_N=o(b_N)\)。

* 若沿子列 \(\Delta_N\to-\infty\)，在 (C10) 取 \(h=-\Delta_N\)。左侧在原群中心 \(B_N^{G'}\) 上有界，由[原群 (Q1)](../../2026-12-12/physical-axis84/RECTANGLE.md) 或固定盒热迹收敛。右侧趋无穷，矛盾。
* 若沿子列 \(\Delta_N\to+\infty\)，取 \(h=\log(2+\Delta_N)\)。此时原群正位移为 \(k=(\Delta_N+h)/a\to\infty\) 且 \(k=o(\log d_N)\)。按[原群 SUFFIX (U1)](../../2026-12-13/physical-renorm91/SUFFIX.md)，\(\mathcal T_N(B_N^{G'}+k)\ge (D/4-o(1))\log k\)。这里以同一最大特征值归一，\(2S(R)-S(2R)\ge S(R)\)，\(N\ge j(k)\) 由小阶条件保证。而 (C10) 只给 \(O(1+\log\log(2+\Delta_N))\)，矛盾。

所以
\[
                       A_N^K-aB_N^{G'}=O(1).                      \tag{C13}
\]
校准发生在固定 \(R\)，结论不含对所有辅助周期取上确界。两次推导都只用原群的热迹不等式。

## 6　接口回接与限制

用 (C13) 替代导数稿 (F5)，把 (F6) 的 \(G'\) 锚点改成 \(2R\)，辅助基底边仍为 \(R\)。\(\Gamma_{G'A_0}\) 也按该新锚点取。设 \(H=\log(1/u)\)，\(\gamma=a_{p_0}-\Gamma_{G'A_0}+c_G\log(2R)\)。对每个固定 \(H\) 和局部实位移 \(s\)，精确有
\[
 \begin{split}
  \beta_N(H+s)&=B_N^{G'}+\gamma+c_G(H+s),\\
  a\beta_N(H+s)-A_N^K&=c_K(H+s)+a\gamma-\Delta_N .
 \end{split}
\]
最后两项有界且不依赖 \(s\)，不需要知道它们的极限。每次在同一有限格作 (C9) 一类覆盖恒等式。原群 \(G'\) 到原指定表的换算仍要[短盒稿 §1.1](../physical-curvature104/README.md)的半缝识别。两种群之间未套用同群尺度律。

导数用 \(d_m=H^{\delta+o(1)}\)，\(h=c_K H\)。由 (C8) 有
\[
 B_N(s)=\beta'_m(H+s)/a=c_G(H+s)+O(H^{149/160}+\log H).
\]
共同解析映射的实输入约束可在 \(|s|\le2+c_0H^{1-\nu}\) 上按 §4.2 检验。对 \(w(x)=c_w x^{-\nu}\) 及 \(\gamma_i=x_iw(x_i)\)，\(f_i/\gamma_{i+1}\) 的尾和为 \(O(H^{-1/10+\nu})\)。在 \(s\) 的固定实中心用 \(t/R_H\) 为幂级数变量，\(R_H=c_0H^{1-\nu}\)。记输入强度差束的系数范数为 \(Q_i\)，平方根坐标、活动的差束范数为 \(U_i,V_i\)。由二项展开和 `Pulse` 的系数预算，在 \(U_i+V_i\le1/4\) 时有
\[
 U_i\le2Q_i/\gamma_i,\quad V_N\le U_N/64,\quad
 V_i\le(U_{i+1}+V_{i+1})/64,\quad
 \|\Delta\beta'_i-\Delta\beta'_{i+1}\|
    \le4f_i(U_{i+1}+V_{i+1}).
\]
以 \(Q_N=c_K R_H\) 起步，取 \(5c_K R_H/\gamma_m<1/4\)。归纳给 \(V_i\le c_K R_H/\gamma_i,\ Q_i\le2c_K R_H\)。由 `Hits.jingle` 识别实值，再求和给
\[
       |B_N(s+t)-B_N(s)-c_G t|
                       \le C R_H H^{-1/10+\nu}\quad (|t|\le R_H).
\]
因此 (L) 第 3 项给导数稿 (F9)。原宽度 \(\nu=1/32\) 允许三阶。八阶的数值换元取 \(\nu=3/256,c_w=1/256\)，原 `fire, thaw` 保留，恰有
\[
       128\,x^{1/256}w(x)=\tfrac12 x^{-1/128},
       \qquad 1/10-8\nu=1/160>0 .
\]
这里仅重做 `Table/Atlas` 到 `Gain/Rate` 这一条数值换元。`Gain/Quotes.clipS` 等明确使用 \(31/32\) 的全程射击估计不挪用。这也是只从有限层选中心的好处。

**结论边界。** (C13) 给 (F5) 在本问题需要的固定锚点版本。其余导数链仍须导数稿的无旗积分、固定形状误差和差分恢复。仅接受原十月单李代数的已编译结果时，(L) 的生产推广仍是独立的待核项。这里没有给出辅助群完整 `Run/Campaign/Pillars/Funded/Selected`，也没有给冷端共同谱隙。

## 7　复算

从项目根运行。第一条只用 Python 3 标准库。第二条增加十月源码核验。第三条还会用 Lean 4.32.0 和已装有锁定 Mathlib 依赖的 Lake 工程。将环境变量 `YM` 指向解压后包含 `Gauge` 的 `YM/` 目录，`CORE` 指向上述工程根。可用本项目的 `VerifiedCore`。

~~~sh
D=math_tools/handoffs/2026-12-14/physical-coveraudit104
python3 -B "$D/check.py"
python3 -B "$D/check.py" --ym "$YM"
python3 -B "$D/check.py" --ym "$YM" --lean "$CORE"
~~~

脚本不修改十月源码及依赖工程。第三条在本目录创建一次性临时目录，缺少的局部 Mathlib 模块从已装源文件编译，随后编译原 `MatrixGroup, Lie, Colors, Casimir`、本目录 `Cover.lean` 和临时 `Cases.lean`。复算使用固定版本 `leanprover/lean4:v4.32.0` 和 Mathlib `81a5d257c8e410db227a6665ed08f64fea08e997`。临时模块按 `source_cases.py` 从已校验的声明生成。检查 23 条主定理和 16 条局部接口的 `#print axioms` 输出，依赖只允许 `propext, Classical.choice, Quot.sound`。本地重编译结果见 [CHECKS.txt](CHECKS.txt)。未重新编译 5,399 个生产模块，也未作内核的独立重放。

可否证的关键分别为 §1 的两片反例、§3 中固定一个输入 `Team` 后是否存在同时适合所有准入输入的输出 `Team`、以及 (C9) 的空间加倍计数。复算脚本另检验把同一个二阶元误作两根独立空间绕圈时，空间覆盖度只有四。有限枚举与源码定位不代表四维 Wilson 场的数值抽样。
