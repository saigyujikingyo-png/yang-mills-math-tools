# 晚态、时间表与物理尺度审阅

审阅窗口：2026-12-03 19:53—21:49 UTC。本文冻结于各发行包所列提交；后续 net-time、net-step、ritz 等路线由主审另行审阅。这里全文读取 12 个 README、14 份核心证明文件；对外围卡仅按 README 评价，不能视为其全部分析证明的独立认证。审阅完成于 2026-12-04。

## 一、结论先行

这一段出现了三类实质推进：

1. **原 Wilson 动力学终于进入某个无界晚阶定理。** time-plan 证明固定裸耦合、固定空间环境与固定列数下，一块有限局部释放保留晚态的指数率。它严格强于只看有限几个时间矩，但允许条件方差占比趋于零，尚不提供质量隙。
2. **“时间表越做越大”被替换成可证明的覆盖条件。** height-table 给出同一源、物理有界高度、总高度发散时，整个表的最小损失趋于真实源的谱底函数。因而可以严格区分覆盖了低能的扩表与仅仅堆列数。
3. **对误判的防护变得更具体。** GRID 校准拟合本身的指数收益；SCALE 保留零成本方向；radial-window 修正四位置的一个常数，并证明改变几何尺度可让无隙模型产生固定正份额。

没有看到这几个新包撤回 MONIC 的明确文字。已检索本次 26 份正文中的 MONIC/monic、勘误、撤回等词；这只是局部检索，不能据此声称仓库所有分支均未修正它。值得明确传递的已确认勘误来自 radial-window 对 sector-cost 的四位置渐近系数，见第六节。

## 二、time-plan：晚态局部可见性已经有解析定理

核心来源：[SEVEN](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/12fb5c26fc5f5ec0248b63087ef2091b568941dc/research/time-plan-2026-12-03/math_tools/handoffs/2026-12-03/time-plan/SEVEN.md)、[WINDOW](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/12fb5c26fc5f5ec0248b63087ef2091b568941dc/research/time-plan-2026-12-03/math_tools/handoffs/2026-12-03/time-plan/WINDOW.md)、[LIMITS](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/12fb5c26fc5f5ec0248b63087ef2091b568941dc/research/time-plan-2026-12-03/math_tools/handoffs/2026-12-03/time-plan/LIMITS.md)；补充 [KERNEL](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/701afc1b2bdac7a29db61e00f8022c4e35fac473/research/half-budget-2026-12-03/math_tools/handoffs/2026-12-03/half-budget/KERNEL.md)。

设同一时间真空中正自伴转移为 P，源为 v=sgn(Pxz−Pyz)，c_j=(v,P^jv)，并定义

\[
\rho_n=\frac{c_{2n+1}}{c_{2n}},\quad
w_n=P^n(P-\rho_n)v,\quad
W_n=\|w_n\|^2
 =\frac{c_{2n}c_{2n+2}-c_{2n+1}^2}{c_{2n}}.
\]

满足文中非退化谱条件时，中心两张基本面共七条链接、相邻两个时间片的释放条件方差有

\[
\left(\frac{V_{\mathcal B}(w_n)}{W_n}\right)^{1/n}\to1 .
\]

给定过去及中心片外场的较大条件方差也有同一结论。证明使用真实 Wilson 局部联合密度、条件投影恒等式以及有限球谐反演；不是把待证质量隙预先作为输入。

我检查了证明的关键连接：条件恒等式把晚态响应分成正谱决定的 A_n 与反演误差；A_n 与 sqrt(W_n) 有相同 n 次根率；固定 β 的近似精度可选成 exp(−o(n))，有限反演范数因此只支付 exp(o(n))。固定列数的整个窗口版本保留同一组系数，控制最坏线性组合，明显强于各列分别控制。

**范围不可省略：**

- β 固定，列数 k 固定。k 随 n 增长并不由此定理覆盖。
- 空间可以是固定有限盒；对已经构成、满足同一 Markov/DLR 结构的无限空间时间真空也有陈述。该点不等于给所有盒统一收敛速度，更不等于连续极限。
- 若扣掉顶谱方向，剩余 w_n 可能读到第二个谱点。孤立顶原子须按文中分支处理，不能把余项谱率直接认作原源质量。
- 条件密度比较与反演范数不是实际采样复杂度保证。

最重要的反例在 LIMITS 中已做出。取

\[
d\mu(x)=6(1-x)^5\,dx,\qquad
c_j=\binom{j+6}{6}^{-1},\qquad 0<x<1.
\]

它无隙，而

\[
\frac{\langle w_n,(1-P)w_n\rangle}{W_n}
 =\frac{16n+44}{(2n+7)(2n+9)}\sim\frac4n.
\]

因此相对份额可以趋零且 n 次根仍趋 1。这里“保指数率”的信息很有价值：局部释放不会额外制造一个虚假的指数衰减；它并没有证明这个共同指数率小于 1。

### 物理尺度接续仍要支付的项

LIMITS 得到对变化参数的代价型下界

\[
\frac{V(w_n)}{W_n}\ge e^{-C(\beta_n+L_n)},\quad
L_n=\log\frac{4\|Y_n\|}{A_n}.
\]

裸步数下只需 β_n+L_n=o(n)。若物理时间是 t_n=n a_n，连续质量判别要的是相对于 t_n 的次指数代价，例如 β_n+L_n=o(n a_n)，并须把实际有限扫误差一起计入。把 o(n) 直接代成 o(n a_n) 会漏掉最关键的尺度价格。

## 三、half-budget：先扣除拟合本身的谱率

核心来源：[GRID](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/701afc1b2bdac7a29db61e00f8022c4e35fac473/research/half-budget-2026-12-03/math_tools/handoffs/2026-12-03/half-budget/GRID.md)、[AUDIT](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/701afc1b2bdac7a29db61e00f8022c4e35fac473/research/half-budget-2026-12-03/math_tools/handoffs/2026-12-03/half-budget/AUDIT.md)。

令 Q=e^{-hH}，固定物理步 h，B 为谱支撑顶端。用旧指数集合 E⊂{0,…,L−1} 拟合 x^L，残差 R_L 的 Lebesgue 基准为

\[
U_{L,E}=\frac1{2L+1}
\prod_{j\in E}\left(\frac{L-j}{L+j+1}\right)^2 .
\]

在文中同相、稠密源、正权覆盖以及谱密度在 (0,B) 几乎处处为正等条件下，

\[
(R_L/U_{L,E})^{1/(2L)}\to B .
\]

这是应当保留的“拟合成本校准”。例如无隙均匀谱与完整旧表给

\[
R_L=U_{L,E}
=\frac1{(2L+1)\binom{2L}{L}^{2}},
\]

不除基准时原始 2L 次根趋 1/4，会读出纯粹由多项式消去产生的假质量。除基准后回到 1。

本结论比 MONIC 字样是否延用更重要：任何拟合后的谱判别都必须写出基准成本和覆盖假设。谱密度前提不能套给任意固定动量源、孤立原子谱或任意裸格词。文中用连续 Lorentz 协变与稠密源的论证提供了一条申请这些输入的路线，尚非自动支付真实 Wilson 连续匹配。

## 四、height-table：目前最清楚的“有限表如何覆盖真实谱底”

核心来源：[HEIGHT](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d2d141694a21e324c2a2597394e36ab5e9055151/research/height-table-2026-12-03/math_tools/handoffs/2026-12-03/height-table/HEIGHT.md)、[COST](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d2d141694a21e324c2a2597394e36ab5e9055151/research/height-table-2026-12-03/math_tools/handoffs/2026-12-03/height-table/COST.md)。

### 4.1 高度和有界会制造良性的有限表正损失

在该文规定的同一物理零角源、固定共同导数阶 l、α=2l 下，令实际互异正高度为 r_i，S=Σr_i。标准标量表

\[
C(t)_{ij}=\Gamma(\alpha)(r_i+r_j+t)^{-\alpha}
\]

满足

\[
RD+DR=(\alpha-1)J+hC(h)\succeq\alpha hC(h),
\]

其中 R=diag(r_i)、D=C(0)−C(h)、J=∫_0^hC(t)dt。取 D^{-1} 的迹得到真实物理整表的界

\[
A-B_h\succeq\frac{\alpha h}{2S+\alpha h}A.
\]

证明的关键是先对每个质量分量做非减密度倾斜，再保留完整交叉相加；奇异真实 Gram 也允许。标准矩阵上用迹，不能直接把真实矩阵中的零模扔掉后任意计数。

这个下端本身并不表示有隙。无质量源取 h=1、α=2，r_i=1,1/2,1/4,…，所有表的 S≤2，损失仍至少 1/3。无限多列并没有覆盖低能。

### 4.2 同一源、物理有界高度、总高度发散，给出反方向定理

设固定源族 v_r=e^{-rH}v，v 可以是分布源，但 r>0 时可进入 Hilbert 空间。假设

\[
\|v_r\|^2\le C_Lr^{-a}\quad(r\downarrow0),\qquad
0<r_i\le L,\qquad S\to\infty .
\]

每行高度去重，行与行不必嵌套。若同一源的正谱底为 m，则

\[
\inf_{0\ne w\in\operatorname{span}\{v_{r_i}\}}
\frac{\langle w,(1-e^{-hH})w\rangle}{\|w\|^2}
\longrightarrow1-e^{-hm}.
\]

我实读的证明利用右半面解析函数 F(z)=⟨f,e^{-zH}v⟩，在中心 u>L、半径 u 的圆盘中用零点 r_i 的有限 Blaschke 乘积，得到

\[
\operatorname{dist}\big(v_u,\operatorname{span}\{v_{r_i}\}\big)
\le (2/u)^{a/2}\sqrt{C_u}\,e^{-S/u}.
\]

先固定 u 并令 S→∞，再令 u→∞。这个次序避免了不必要的 u 一致误差要求。固定正缓冲时可吸收更小缓冲进源，避免零附近增长条件。

**这是一条有用的覆盖准入定理。** 它明确说明应选择怎样的扩表，才能把全表最差损失连到真实源谱底。它仍未给 Wilson 左端指定一个统一正数，也未控制实际逼近系数的条件数、测量成本或截断误差。

diagonal-return-cost 的 README 还给出另一种假阳性：若导数阶随表增长，固定源条件失效，无质量模型也可保留正损失。这里需要冻结母源、固定导数阶、固定 h，不能只冻结表的格式。

### 4.3 可吸收的外部数学语言

Fricain–Lefèvre 的 *L²-Müntz spaces as model spaces* 直接讨论 Mellin 变换、Hardy 再生核与 Blaschke 条件。此次读取作者 PDF 前三页，并非全篇核查。它可为高度表的完备性与逼近代价提供继续搜索的语言；项目的上述圆盘证明自足，并未把 Hardy 完备性无条件移给 Wilson。

作者 PDF：https://pro.univ-lille.fr/fileadmin/user_upload/pages_pros/emmanuel_fricain/Muntz-model.pdf

另查 Brudnyi–Yomdin 的 *Norming Sets and Related Remez-type Inequalities*（只读摘要），用于定位 GRID 的大测度集合多项式控制的研究方向；本报告对具体公式的核对依赖项目给出的证明，不声称读完该论文。https://arxiv.org/abs/1312.6050

## 五、sector-cost：该把哪种成本带入动力学证书

核心来源：[SCALE](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/600ad6d320b40690fa607981b4cae2b5c1e845ca/research/sector-cost-2026-12-03/math_tools/handoffs/2026-12-03/sector-cost/SCALE.md)。

对目标 W、旧观测 O、新试词 Z，令 A=W*W，C=O*O，U=O*W，R=O*Z，J=Z*Z。旧预测成本与新创新成本为

\[
N=U^*C^\dagger U,\quad
K=J-R^*C^\dagger R,\quad
E=E_0-U^*C^\dagger R.
\]

共享新系数 t 时完整下界矩阵是

\[
M(t)=N+2t\operatorname{sym}E-t^2K .
\]

我检查的重点不是再找一个形式上的 Schur 补，而是文中保留了两种此前容易漏掉的坏方向：

- K=0 的方向必须参加最小化。文中的二维例子在所有 K>0 的方向可给总份额 1，纯零成本方向却给 0；把它剔除会把真正下界 0 报成 1。
- A 奇异时，除非 Y ker(W)=0 或先指定合法截面，不能随意把目标的零列商掉。试词仍可能随零列变化。

文中还把逆矩阵成本改写成训练后冻结的线性见证。固定 X,t，V=U−tR，

\[
M(t)\succeq
2t\operatorname{sym}E_0-t^2J+
X^*V+V^*X-X^*CX .
\]

这适合实际证书：训练集拟合 X,t，独立验证原始相关矩阵的同时误差，然后只用冻结的二次式作下界。原始统计的联合置信、平衡、热真空误差仍另付。若只在旧观测尚未覆盖的 N≤ηA 扇区攻新响应，可用给定 Lagrange 对偶计价；必须保留所有交叉，不能把时间损失与空间捕获直接相加。

## 六、径向线：已确认的一处勘误及重要的无隙对照

核心来源：[RADIAL](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/600ad6d320b40690fa607981b4cae2b5c1e845ca/research/sector-cost-2026-12-03/math_tools/handoffs/2026-12-03/sector-cost/RADIAL.md)、[ORDER](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/600ad6d320b40690fa607981b4cae2b5c1e845ca/research/sector-cost-2026-12-03/math_tools/handoffs/2026-12-03/sector-cost/ORDER.md)、[SCALES](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/29c48fda8f1d4bd5cf319c02af308e524a8d3465/research/radial-window-2026-12-03/math_tools/handoffs/2026-12-03/radial-window/SCALES.md)、[RATE](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/29c48fda8f1d4bd5cf319c02af308e524a8d3465/research/radial-window-2026-12-03/math_tools/handoffs/2026-12-03/radial-window/RATE.md)、[MERGE](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/29c48fda8f1d4bd5cf319c02af308e524a8d3465/research/radial-window-2026-12-03/math_tools/handoffs/2026-12-03/radial-window/MERGE.md)。

### 勘误应在主报告显式保留

四位置核

\[
P_1(x)=K_0(x)-\frac94K_0(2x)+\frac32K_0(4x)-\frac14K_0(8x)
\]

的正确小 x 系数为

\[
P_1(x)/x^2\to\frac94\log2.
\]

600ad6d3 原稿的积分指数权漏了一个因子，原 (log2)^3 的上端与等价不成立。29c48fda 已给无需浮点相消的有理反例。四位置系数没有变，直接用该核计算的矩阵元素无须更改；所报衰减阶与无穷乘积的前两项不因此改变。

### 径向滤波有用，但几何必须固定

在同一物理匹配、同一零角源、同一正缓冲和完整圈表条件下，新滤波 d_m(x) 严格单调，由全表最弱份额读谱底。m=1、尺度比 a=2 时

\[
d_1(x)=\frac{K_0(x)-2K_0(2x)+K_0(4x)}{K_0(x)}
\sim\frac94x^2.
\]

高阶系数的绝对和可一致小于 8，这是误差预算上的好消息；无穷尾仍须按同一个完整分母控制。不能在单个有限 Wilson 格直接假定径向正性，文中已有带符号空间行的反例。

更有战略意义的是 RATE 的反例：旧两距离法若固定几何，无质量最弱份额缓慢趋零；若让尺度比随表增长，例如 a_k=sqrt(log k)，无质量模型的份额可趋 1/2。故“晚阶上保持固定正份额”只有在物理几何也冻结、覆盖条件也正确时才有质量含义。

## 七、外围 README 所展示的推进顺序

以下仅是摘要级记录，不代表其所有附属证明已复核：

| 阶段 | 对主线的贡献 | 未支付部分 |
|---|---|---|
| current-band / return-width | 显式给出给定层宽、边数能负担的最大捕获；说明固定窄支架无法随晚态覆盖 | 这些主要是能力上限，不是所需正响应 |
| window-cut | 把旧观测扣除与实际短臂权重、联合交叉写进同一成本 | 真正移动半空间的 Wilson 质量门槛 |
| half-shift | 利用特定物理源将半空间捕获转为条件质量判据 | 真实 Wilson 捕获达到门槛 |
| boost-trial / character-shift | 固定裸格、固定有限列的非共振给体积无关的一步正损失，且有极小显式数 | 晚态、增长列数与去格距的一致性；极小固定数不能直接迭代成连续质量 |
| height-table | 审查实际物理高度怎样覆盖真实谱底 | 同一 Wilson 扩表上的统一正下端 |
| diagonal-return-cost | 强调同向交叉、空间代价与导数增长反例 | 同一可覆盖扇区的空间收益 |
| sector-cost / radial-window | 将奇异成本、冻结见证、径向强滤波与无隙对照并入 | 各向同性真实场的共同正余量 |

## 八、建议主控实际串接的四项合同

现在不宜再把“多造一个充分不等式”作为主要产出。可以把现有工具排成一份可检查的证书：

1. **物理源与覆盖合同。** 同一母源、同一 h、同一相、固定导数阶；每行实际高度≤L且去重总和趋于无穷。或使用已经单独证明的另一种全谱稠密覆盖。
2. **晚态可见性合同。** time-plan 支付局部释放保率，但按物理时间收集全部反演、表示截断和短扫代价，明确是否仍为次指数。
3. **同一向量上的增益合同。** 用 sector-cost 的完整矩阵，在旧观测未覆盖的同一扇区证明新响应；保留零成本/奇异方向，训练参数冻结后验证。
4. **真实 Wilson 正余量合同。** 最后必须给一个独立于扩表、扩盒、细化的正下端，或在正确校准后的率上证明严格分离。前三条不能替代这一条。

其中第一条已出现比“理论上终将覆盖”更可审的定理，第二条已含真实 Wilson 的无界晚阶分析。第四条仍是尚未跨过的动力学门槛。研究方向比前期更明确，但目前不应把“全空间已允许”“指数率未损失”或“有限表正损失”写成“全谱质量已正”。

## 九、独立有限复算范围

四个脚本先读后执行，并逐对象与发布 JSON 完全一致：

| 包 | 重放脚本 | 本次结果 |
|---|---|---|
| time-plan | controls.py | 孤立原子、无隙 Gaussian 对照及符号切口次数一致 |
| half-budget | grid.py | 510 个表、8670 个值、12 个原子拟合行一致 |
| height-table | height.py | 54 个圆盘检查、336 个高度检查一致 |
| radial-window | radial.py | 40 组案例、144 个消失配对一致 |

完整解析输出见同目录 REPLAY.json；源文件与阅读层级见 SOURCES.json。没有启动 Wilson 生产链、没有运行 Lean、没有将有限代数复算当作完整场论证明。

