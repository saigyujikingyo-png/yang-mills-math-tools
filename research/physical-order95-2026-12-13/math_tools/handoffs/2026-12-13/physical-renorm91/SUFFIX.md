# 在原固定周期上移参考强度并截取时钟

固定十月构造给出的 \(G.\mathrm{Simple},\ \kappa>0\) 及同一份 Run、Campaign、Pillars、Funded。设 \(c=c_G>0\)，\(J_i\) 为层 \(i\) 的阶段，\(\mathscr L_j\) 为阶段 \(j\) 的奇块长，\(L_i=\mathscr L_{J_{i+1}}\)，\(d_0=1,\ d_{i+1}=d_iL_i\)，\(b_i=\bar\beta+c\log d_i\)。原盒整边为 \(R_p\)，原中心裸参数 \(B_{N,p}\)，固定 \(p\) 记 \(R=R_p\)。

## 1　目标和依赖

令 \(h\to+\infty\)，\(j=j(h)\) 为 \(b_j\ge C_0(1+h)\) 的首层，\(C_0=200\)。对所有 \(N\ge j\) 及原固定 \(p\)，以 \(B_{N,p}+h\) 作真实 Wilson 裸参数。将证可用原各步 \(L_i,J_{i+1},\kappa\) 与标签核，从 \(N\) 推至一个 \(m=m(h)\)，满足 [HOLONOMY (H1)](HOLONOMY.md)。每步所用噪声参数是新轨道的实际输入强度。由此有
\[
 \liminf_{h\to\infty}\ \inf_{N\ge j(h)}
 \frac{S^{\rm bare}_{N,p,h}(R/2;R,R,R)}{\log h}\ \ge\ D/4.          \tag{U1}
\]
这允许 \(N\) 远大于 \(j(h)\)，亦允许 \(h\) 随 \(N\) 变化。

还用到一项一致性。固定同一 \(G,\kappa,\bar\beta,\mathscr L_\bullet,\mathrm{profile},\mathrm{first}\) 与第 89 轮 [AR (A6)](../physical-real89/AR.md) 所用的 \(v\)，允许换阶段停留长度、实际实现和路径，始终取同一物理 \(R\) 为原周期之一。若
\[
 \lim_{i\to\infty}\ \inf_{\text{该族}} J_i=+\infty,                                       \tag{U2}
\]
则 (U1) 中还可对这一族取下确界，每份历史取自己的 \(j(h)\)。单一固定历史由 Fits.deep 自动满足 (U2)。

本文沿 [第 90 轮 REBASE](../physical-infra90/REBASE.md) 的单步证明拆包，只要十月功用中的启动和推进。关键变化为让新时钟从 \(m(h)\) 起数，并把所需体积费用缩至单步确实使用的大小。这样无需放大原周期。第 6 节把热配准误差做成与 \(N\) 无关的指数尾。以下为纸面证明，含对原 Lean 证明的字段拆解，未编译新的 Lean 实例。

## 2　截取位置

由 OPE/Therm/Request 的 Poetry，全程
\[
 L_i\le\log b_i,\quad 10^5(J_i+1)\le\log b_i,\quad
 \sigma_i^{-1}+\lambda_i^{-1}+C_i\lesssim\log b_i.                  \tag{U3}
\]
取 \(m_0\) 为 \(d_{m_0}\ge(\log h)^{10}\) 的首层。由 \(d_i=e^{(b_i-\bar\beta)/c}\) 与 (U3)，跨越阈值的 \(\log L\) 至多 \(O(1+\log\log\log\log h)\)。再取 \(m\ge m_0\) 为首次 \(J_m=J_{m+1}\) 的层。在 \(m_0\) 后 \(O(1+\log\log\log h)\) 步内必可找到。事实上，在该步数内 (U3) 和 \(b_{i+1}=b_i+c\log L_i\) 先给 \(b_i=b_{m_0}+o(b_{m_0})\)，若步步严格上升，取步数常数足够大即违反 (U3)。因此
\[
 d_m=(\log h)^{10+o(1)},\quad
 b_m=(10c+o(1))\log\log h,\qquad b_j=C_0 h+o(h),\qquad m<j.
\]
均一致于上述族。仅这段选择 \(m\) 的证明甚至无需 (U2)。

置 \(u=\lfloor h/(c\log L_0)\rfloor c\log L_0,\ x_i=b_i+u\)。所截部分在新层号 \(a\ge0\) 的数据为
\[
 i=m+a,\quad d'_a=d_i/d_m,\quad R'_p=R_p d_m,\quad
 \bar\beta'=x_m,\quad b'_a=x_i,\quad J'_a=J_i,\quad L'_a=L_i .
\]
所以新层的格边数仍是 \(n_i=R_p d_i\)。保留所有原周期编号，新时钟的物理单位只用于数值记账，推前后读原盒 \(R_p\) 中的场。取新 Sheet.first 为 \(J_m\)，保留全部阶段的 profile、floorL、kernel、Rolls.L、Protection.theta 和各数值表，包括新起点以下的值。Price/Intent 的 Large、Protection 中依赖 first 的假设均由旧者涵盖。新 \(J'_0=J'_1\) 给 Paid.firstZero、firstOne。

## 3　只让体积支付单步的需要

把原 delay 记 \(W\)。新 \(W'\) 保留 betaEntry，令 scaleEntry 恒零、growth 恒一。Wait 取全零，Bar.value 取 \(x_m\)。对每个阶段 \(q\) 定义
\[
 W'.\mathrm{shells}(q)=
 \max_{\substack{a\le q\\q\le a+1}}
    \mathrm{Trio.maxFixed}((\mathrm{target}_{qa}).\mathrm{halo}).
\]
这里索引范围就是 Push/PRICE_COMPILER/Basic 第 27 行的 StepStages，包含可能低于 first 的数值。简写 Repeat/ 为 PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/。按 Repeat/Trio/Reps 第 22–27 行、Meadow/Reframe 第 49 行、Meadow/Mantel 第 75 行和 Deck/Roused 第 42 行，
\[
 \mathrm{maxFixed}(b)=2(4(18(b+10)+8+2)+200+5)=144 b+1930.
\]
按 Repeat/Roof/Income 第 25 行的 agenda，\(\mathrm{halo}_{qa}+5\le\mathrm{span}_{qa}\)。按 Funded.hasSky 的 fee 及 PhysicalNext/V9_JOINT_ENDPOINT_LOAD/Heir/Fusion 第 58 行、Planned/ATOM_REGULAR_ESTIMATE/Geometry 第 50 行，
\[
 (\mathrm{supportExponent}_a+2)(2\,\mathrm{span}_{qa}+13)^4
                   \le\log\mathscr L_q .
\]
两项都对全部 StepStages 成立。因此 \(W'.\mathrm{shells}(J_{i+1})\le C(1+\log L_i)\)。原 delay 本身可能远大于这个数。

记 \(\mathcal B(x)=\lceil(\log x)^2\rceil\)。对 \(i\ge m\)，
\[
 \begin{split}
  W'.\mathrm{shells}(J_{i+1})(1+\mathcal B(x_i)+\mathcal B(x_{i+1}))
   &\lesssim (1+\log L_i)\big[1+\log^2(1+h)+\log^2 b_i\big]\\
   &=o(d_i)
 \end{split}
\]
一致成立。末行利用 \(d_i\ge d_m\) 与 \(d_i=\exp((b_i-\bar\beta)/c)\) 分别处理含 \(h\) 项和其余项，含 \(h\) 项也可先用 \(1+\log L_i=O(d_i^{1/4})\)。这给每个原 \(p\) 的 Paid.volume 和 Fits.sizeT。新 Bar.ready 用原 \(m\) 步的 pays 及 \(J_{m+1}=J_m\)。Bar.threshold、pays 由旧门槛，paysHigher 和 periods 由非负性，run 由 \(J'\) 不跳级且发散。Fits.fitsPatch、blocks 的格边数和算子完全未变，Gentle 的分母仅减去固定的 \(\log d_m\)，其余 Fits 各项直接继承。原 AsDivisors 要求任一格边长整除任意远处的某一周期，放大所有周期 \(d_m\) 倍仍成立。故新时钟确有 Paid。

## 4　单步生产的逐项转移

以下解释如何在此新时钟上得到 PCalc/Band 的 Directed.Program。Org/Input 第 42–56 行 Alloy 中，数值表 post、θ、delay、bar、asks 及 Directed 对象 \(B\) 单独保留。Stock.Priced 是另一个域。Overlay/Schedule 第 90–95 行中其第一项由 betaEntry 不变及 first 提高仍成立。第二项要求全程标量账，本文没有这项，也未使用它。具体是将 Repeat/Roost/Foundry 的第 51–59 行及所用单步证明中的 Alloy 记号展开，把每次用到的 \(B,W\) 与表分别给出。不可直接调用需要完整 Alloy 的封装定理。下面列出该展开及改变 first 后需要核对的部分。

* PCalc/Band 第 26–36 行 Directed 的类型不含 Stock.Priced。新 \(B\) 的 Horizon.H、towers 和 Kin.alpha、path、stationary 在 \((N',a,p)\) 处取旧 \((N'+m,a+m,p)\) 的值。PREC/Stacks 第 119 行起的 Suffices 对同一阶段、核、格边长全保留。PCalc/Loop 第 93 行起 Kin.Planned 的 links、peak、initial、gap、critical、classicalPart、kinetic 同理。cap 的 Bounds.two 和 retains 的 FiniteBound.wave_price 中右端含 \(\Lambda=2M(x)^{\theta}\)，其中 \(M(x)=\exp[(\log\log x)^2]\)，随 \(x\ge b_i\) 上升，其余不变。旧 chart 及 LocalRatio 保留，按新 permissions 作 recipe，以同一新 Kin 给 bases。这里没有把旧活动硬塞入新掩膜。
* Pressure/Seeds 第 142 行 Testing.query 只取 kernel、profile 和 MapPrices。JointLoad 下的 Programs 只取 profile，Repeat/Rent 的 Targets、Expenses、Register 展开到 AnalyticNext/CONNECTED_ACTIVITY_JETS_E6/IssuePlan 第 89–94 行的 Purchase，只用 query、各表、长度和 StepStages。故能保留原 scout、shape、target、settles 等数值及证明。Repeat/Roof/Income 的 agenda 保留，range、pipes、peak、jewels 对应 Opera.Treble、Roof/Gates.Pew、Height.Rich、Census/Coffer.Tenement，均用原 betaEntry 以上的全称估计。Pew 的 first 约束只缩小所需范围。
* Repeat/Venue 第 41–51 行 Touring.hearing 见 PhysicalNext/V9_JOINT_ENDPOINT_LOAD/Psalm/Madrigal 第 38–44 行。Earlier 的 agrees、matins、gates 只用 profile、query、floorL，pre 展开到 AnalyticBridge/VERIFIED_RESET_STEP/Inherited 第 22 行，仍只用 profile 和 floorL。Funded、Offers、Secured、Listens 在 Calendar 第 86、112 行、Heir/Hiring 第 60–65 行、Folio/Season 第 57–63 行、Psalm/Stage 第 17–22 行均以 first≤粗阶段为前提，结论不读 first，均为 betaEntry 以上全称命题。marked 不变。Touring.sustains 见 Psalm/Wages 第 66 行，full 为所有格边长上的 Bid.Sworn，取原 \(N'+m,a+m\)。income 见 Repeat/Rent 第 88–92 行，仍按原 betaEntry。starts 见下节。
* Touring.machine 在 AnalyticBridge/VERIFIED_RESET_STEP/Downstream 第 41–49 行。ready 按新 recipe，coverage 不变，shops、cubic 均对 betaEntry 以上成立。Pressure/Seeds 第 161–163 行的 Ringing 和 SectorNext/GAUSSIAN_SECTOR_CHANGE/Handoff 第 92–93 行的 Cosmos 都把 first 约束放在前提。这里 Machine.prices 是 UVNext/COUPLING_RESET/Prices 第 66–69 行的 PricedReset。Sensor 不变，其余一项在阶段 \(a=J_i,\ q=J_{i+1}\) 乘以 \(x>0\) 后为
  \[
    2(\mathrm{cost}_{qa}+1)x^{-1/10}
           \le\eta_a\,\mathrm{radius}_{qa}M(x)^2 .
  \]
  由旧 \(b_i\) 单调转到新 \(x_i\)，右边系数为正。
* Repeat/Roof/Honey 第 22–26 行 WorksIn 的 Pollened、Yearling.Acre、Pane.Planks 和 Roof/Porch 的 Autumn.allot 都是原 betaEntry 上方的全称命题。Autumn.sizes 第 47 行只需本文所取 shells 和 growth≥1。Honey.volumic 从 Paid.volume 和此 sizes 得局部格边长，按第 3 节重算。AsDivisors 已核。
* 依 Repeat/Roost/Foundry 的 offering，Repeat/Rain/Glazing 的 glazing 以这些字段、局部 \(B\)、曲线、合法性、格边长和表等式给 Use.Offering。Machine、Offering、Origins 和 Use.supplier 在 Downstream 直接以 Directed 为参。由 Use.from_menu 得 Origins，再依原 worksNow 的证明用 UVNext.CouplingReset.program 及上面重验的 PricedReset。此处只保留其中通向 Program 的推前，未转用 Org.Assembly.wcmain 或其后的极限。原证明中用于全程积分估计的 Stock.consumes 不在上述单步作用链上。另见 [PRICE](PRICE.md)，该页只改一处标量倍率，给保留原 Stock.Tabs 全部结论的第二种付费办法。

## 5　启动

FullVolume/Gain/Motion 第 49–60 行的 Plato.Lead 是 Planned/RECIPE_STARTUP_PORT/Layout 第 43 行逐 \(N\) 的顶路径等式，按 \(N'+m\) 取得。Plato.Clever 则为 FullVolume/Rise/Yes 第 76 行的 Tent.Credit，它量化于一切满足原 delay 的 Bar、Wait、Paid。不能把此量词直接移到 \(W'\)。第 47–50 行的 Purch 和 Extra/WILSON_STARTUP/Cake 第 43–48 行的 Start.Allows 只读顶层阶段数据、参考强度及由二者决定的单层预算。

对每个 \(N=N'+m\)，另造一个原 delay 的数值时钟。原首阶段重复 \(k=u/(c\log L_0)\) 个额外步，再照搬原前 \(N\) 步。它在 \(N+k\) 层的阶段是 \(J_N\)，参考强度正是 \(x_N\)。原 Bar、零 Wait 下前缀的 pays、paysHigher 只会变松，首阶段例外按其定义处理。前缀后把当前阶段延至可进入下一阶段，此后逐段同样做。Price/Length 的 Bar.allocated、enters 给每段入场门槛、体积和 \(\log L\le(\log d)/J\) 的最终上端。最初有限步以充分大的递增四倍数周期覆盖体积、掩膜及 patch 费用。run 的零窗口自动满足，各阶段均有延续，Gentle 由 \(J\to\infty\)。与 Repeat/Pane/Divisors 的 Wait.engine 同一核算，得到原 delay 的 Paid。因此可逐个 \(N'\) 在相同单层数值上取得 Purch。由 cap.metric 的 \(\mathrm{direct}\le1\) 及 Purch.permits 得 Start.Allows，见 FullVolume/Rise/Lemon 第 21–23 行。PhysicalNext/SERVICE/Mixer 第 39–43 行 origins 给新 Touring.starts。此数值时钟不用于任何真实场推前。

## 6　相同裸启动的向下比较

这里给一个也用于 [时钟比较](SCALING.md) 的引理。在同一串格边数 \(n_i,\ n_{i+1}\ge3n_i\) 和完全相同各步核（除实际噪声强度外）上，比较两条由同一裸 Wilson 参数开始的轨道。它们的活动代表、掩膜和标量允许不同。设比较段两种参考强度均与 \(b_i\) 可比，且 \(b_{i+1}\lesssim b_i\lesssim1+\log n_i\)，两者实际 \(|\beta_i|\lesssim b_i\)。假定均有 Lives 级的路径和活动预算，\(C_i+\sigma_i^{-1}\lesssim 1+\log b_i\)，支集指数有共同正下端。若首个比较层的 \(n_i\) 充分大，则每层的实际强度及归一密度之差满足
\[
 E_i=|\beta_i-\tilde\beta_i|+
       \|\log\rho_i-\log\tilde\rho_i\|_\infty
                 \le e^{-\sqrt {n_i}}.                             \tag{U4}
\]
只要求核中的分支概率和预测器相同，未要求两种后验先验地相等。

证明用 [第 89 轮 DYNAMICS (D5)–(D7)](../physical-real89/DYNAMICS.md)。取单位颜色，平坦场对两条同向边同色混合负对数二阶导 \(H_i(x)\)，读数为
\(\mathcal B_i=-\frac12\sum_x \mathrm{lift}(x)_1^2 H_i(x)\)。
在此范围重述 (D5) 的一致性。方向、平移平均可由原顶层和各步核取到。平坦附近无旗且行全开，气体为 1。对每项的二阶矩阵，常量方向消失使加权位置差平方的和化为横向一次仿射方向的二阶型。正则项对局部常量的消失由同色局部规变，仿射消失见 RG/Activities 第 28–35、66–74 行。必须绕回的支集覆盖数至少 \(c n_i/(1+\log^2 b_i)\)，二阶导用 RG/Masks 的 dirBound、supBounds，代价至多单项预算除以阈值平方。对路径先用覆盖格坐标，仿射型由 metric_zero 和 loop_jets 合计为实际 \(\beta_i\)，坐标折回的误差只来自长度 \(\gtrsim n_i\) 的槽。保留一半支集指数和路径宽度，另一半吸收多项式费用，得到
\[
 |\mathcal B_i-\beta_i|\le C b_i^A
            \exp[-c_1 n_i/(1+\log^2 b_i)] .
\]
此处只需 \(|\beta_i|\lesssim b_i\)，不使用尚未检查的输出带。常数依赖于共同预算上端和支集指数下端。对指定历史及下述辅助族，Funded.fixed 给后者为 100。

在 \(i+1\to i\) 步，单输出边归一噪声对输入强度的对数导数绝对值 \(\le 2\kappa\)。以完全相同的细场及标签为积分变量，输出对数密度差至多 \((1+8\kappa n_i^4)E_{i+1}\)。平坦输出下的两套后验也有至多两倍的对数比，故全变差至多 \(C(1+n_i^4)E_{i+1}\)，大量时用概率界。对不同输出边，\(H_i(x)\) 正是单边价格一阶导的后验协方差乘 \(-(\kappa\beta_{i+1})^2\)。同边项因位置权为零不计。单边导数一致有界，位置平方总和为 \(O(n_i^6)\)。因而
\[
 E_i\le C(n_i b_{i+1})^A E_{i+1}+
        C b_i^A e^{-c_1 n_i/(1+\log^2 b_i)} .
\]
由顶层 \(E_N=0,\ \sqrt{n_{i+1}}\ge\sqrt3\sqrt{n_i}\) 向下归纳即得 (U4)。该估计不在固定 \(N\) 后另取 \(p\to\infty\)。

## 7　准入的次序

[第 90 轮 OFFSET §1](../physical-infra90/OFFSET.md) 从相同 \(B_{N,p}+h\) 在原计价上运行至 \(j\)，给
\[
  \beta_i^{h}=\beta_i^0+h+O(b_i^{-11/160}h),\qquad j\le i\le N.
\]
所用常数对 (U2) 的族一致。按 [AR (A5)–(A7)](../physical-real89/AR.md)，活动差有固定因子 \(1/16\)，\(f_i\le v b_i^{-1/10}/2,\ b_{i+1}-b_i\ge c\log3\)，尾和仅需 \(v,c\)。原中心在 \([3b_i/4,5b_i/4]\)，\(C_0=200\) 在新旧两种宽带中都留有固定正余量。

用第 4–5 节的 Program.begins 以同一裸参数启动。按 PCalc/Band 第 51–81 行、Shoot/Criteria 第 63–106 行，每次以单点区间调用 advances，上一条 Curve 限制到该点即可。只在输入已准入后做这一步。输出有 Lives、逐点 link，以及
\[
 |(\beta'_i-x_i)-(\beta'_{i+1}-x_{i+1})|
                    \le\mathrm{drift}_{J_{i+1}}.                  \tag{U5}
\]
在 \(i\ge j\)，单步 (U5) 和 \(x_i\asymp b_i,\ b_{i+1}/b_i\to1\) 先给 \(|\beta'_i|\le C b_i\)，便可做 (U4) 的这一归纳步，于是输出也在带内。到达 \(j\) 后
\[
 |\beta'_j-x_j|\le |\beta_j^0-b_j|+|h-u|+o(h).
\]
由 Selected.steps、reaches 望远镜，
\[
 |\beta_j^0-b_j|\le\sum_{i<j}\mathrm{drift}_{J_{i+1}}
    \le\sum_{i<j}J_{i+1}^{-2}\log L_i=o(h).
\]
先去掉有限首段，再用 (U2) 和 \(\log d_j=O(h)\)。该族共有 \(\mathscr L_\bullet,\mathrm{first}\) 且 \(J_i\le\mathrm{first}+i\)，故首段费用有共同上端。又 \(0\le h-u<c\log L_0\)。故由 (U5) 逐步运行至 \(m\) 始终有
\[
 |\beta'_i-x_i|=o(h)< x_i/4,\qquad m\le i\le j.
\]
至此 \(x_m\sim h\)，原 (U3) 给 [HOLONOMY (H1)](HOLONOMY.md) 的小系数，各层原算子的局部性不变。由其 (H2) 得 (U1)。

