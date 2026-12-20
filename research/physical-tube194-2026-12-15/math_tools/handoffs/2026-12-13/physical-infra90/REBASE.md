# 正裸位移可以上移参考强度

本页只购买逐步推前和活动上端，保留原物理裸作用与全部区块核。没有为辅助时钟重新购买 OPE、提取、普通相或相对标量的全程收敛。特别要区分十月源码的原引理和本页的纸面拆包。十月 `Org.Alloy` 含有一张用于后续标量的 `Stock.Priced`。我们从单步生产的证明中去掉这张未用的票，**没有**说十月的 `fundedRun` 已经对新时钟成立。下文指出所用字段和复原方法，未在 Lean 内重新编译拆包版本。

## 1　目标

固定指定 `Run`、其 `Campaign` 与 `Funded`。给定 \(h\) 充分大，取
\[
           u=k c_G\log L_0,\qquad k=\lfloor h/(c_G\log L_0)\rfloor,\quad
           x_i=b_i+u.
\]
则对每个充分大 \(N\)，在所有充分大原 \(p\) 上，裸端 \(B^0_{N,p}+h\) 可以沿原 \(L_i,J_i,\kappa\)、同一原盒逐层推到 0，保留 `Lives`、精确等式及 \(x_i/2\le\beta_i'\le 2x_i\)。活动预算按 \(x_i\) 计。常数与 \(h\) 无关的 [UV (U1)](../../2026-12-12/physical-axis84/UV.md) 单轴版本随之适用，取 \(v\) 足够大，得到
\[
   (4/d_v)^3 \limsup_N\limsup_p {H_{N,p,h}(4/d_v)\over R_p^3}
                     \le C x_v^{P_0}.                            \tag{B1}
\]
对 \(h\) 的固定非负紧集用 [OFFSET](OFFSET.md) 的原计价 \(u=0\) 和提高后的固定 \(v\) 下端即可。

## 2　单步生产实际要用什么

以下源码路径相对十月快照的 `YM/`。原 `Org/Input.lean` 42–56 行列出
\[
   A=({\rm post},\theta,{\rm delay},{\rm bar},{\rm asks},
                           {\rm prices},B).
\]
其中 `prices` 是 `Stock.Priced delay`，`B` 是 `PCalc/Band.lean` 的 `Directed`。前者未参与后者的类型。以下仅沿一条单步路线拆开字段。

* `PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Roost/Foundry.lean` 26–59 行的 `Factor` 保留数值数据、`Roof.Sheltered`、`settles`、`WorksIn` 和 `AsDivisors`。其 `offering` 是 `Rain.glazing`，使用 `pledging, inn, floor, settles`。`originsHere` 由 `Use.from_menu` 使用 `machine.ready` 和 `conducts.starts`。`worksNow` 只将这些传给 `Use.supplier` 和 `UVNext.CouplingReset.program`。
* `Roof/Income.lean` 的 `Sheltered` 和 `Venue.lean` 的 `Touring` 分解见第 4 节。`Rain/Glazing.lean` 的输入使用相同 `B` 的局部曲线、局部有效表示、注册数据、`WorksIn`、图表等式、周期整除及 `Roof` 给出的其余局部对象。其局部数值门槛沿 `B.valid.pays` 和 `B.valid.volume` 取得，读数按 `B.a`、`B.M`、`B.kin`、`B.bake`。`AnalyticBridge/VERIFIED_RESET_STEP/Downstream.lean` 的 `Machine`、`Offering`、`Origins` 和 `supplier` 甚至直接以 `B` 为输入。这里用的 `Machine.prices` 是一次复位不等式 `PricedReset`，下面确实重验它。
* `PCalc/Band.lean` 的 `Program.begins, advances` 和 `Directed.links` 给出 `Shoot/Criteria.lean` 的 `Issues`，每次可取单点区间。所需只是单点的 `Lives`、`Starter.raw`、`Relays.link` 与 `drift`。不需要射击、胜者选择、解析弧或任何收敛证明。

在这条路线中，将依赖 \(A\) 的记号一律展开为 `post, θ, delay, bar, asks, B` 即可，所有同一对象的等式保持。`Overlay/Schedule.lean` 中 `Stock.Priced` 第二项用于 `Stock.consumes` 的后半段，控制随物理标度增长的全程费用。`Org/Input.lean` 76 行在 `Assembly.wcmain` 明确使用此项，与 `MergeProof/Inns`、`FullVolume/Hearth` 一样不在上面的单步推前中。`MergeProof/Stove` 另用 `Stock.consumes(...).grows`，该项仅由 `Stock.Priced` 第一项给出，我们也保留第一项。这里依赖证明中的实际字段，不能把带有更强结构输入的 Lean 定理直接套给一个欠字段的实例。[字段核查](audit.py) 仅辅助核对源码，不是上述数学判断的形式化证明。

## 3　参考强度的记账

保留原 `metals, rolls, post, θ`。令 \(W\) 为原 `delay`，\(W'\) 的 `betaEntry`、`shells` 与原来相同，`scaleEntry` 置零，`growth` 置一。新 `Bar.value` 为 \(\bar\beta+u\)，`Wait` 取全零门槛与全零窗口。只删去有限多个原周期，其余保持原顺序。因此每个固定边长的整除见证仍在任意远处，`AsDivisors` 保持。`Calendar.op` 只用原 `kernel`、块长、\(J_{i+1}\) 和格边长，完全保持。

旧 `Bar.threshold` 蕴含新值以上的全部小量。`Calendar.Fits` 除覆盖尺寸外直接由原数据和此阈值得到。令 \(B(x)=\lceil(\log x)^2\rceil\)。每个固定 \(u\) 有
\[
   \sup_i {1+B(x_i)+B(x_{i+1})\over
                    1+B(b_i)+B(b_{i+1})}<\infty .
\]
原 `Roof.Autumn.sizes` 保证使用到的 \(W.\mathrm{growth}\ge1\)。所以 `Paid.volume` 与 `Fits.sizeT` 可同时由原 \(p=0\) 的预算乘上固定常数，再丢掉有限个小周期满足。没有将上式比值提高到原来可能任意大的 `growth` 次幂。`Paid.pays` 和新 `paysHigher` 显然。原 \(J\) 取遍 `first` 以上全部整数，全零窗口的 `run` 自动满足。由此确有 \(W'\) 的完整 `Paid`。`Stock.Priced` 的第一项只用 `betaEntry`，保留。第二项对 \(W'\) 无此推论，因此第 2 节的拆包有实际必要。

`PREC/Stacks.lean` 的 `Horizon.Suffices` 全部沿用，只将周期号回填为原下标。`PCalc/Loop.lean` 的 `Kin.Planned` 保留原 `alpha, path, stationary`。唯一改变的上端为
\(\Lambda_i=2M_i^{\theta(J_i)}\)，其中 \(M_i=\exp[(\log\log x_i)^2]\)，随 \(x_i\) 非减，原 \(b_i\) 已远大于 \(e\)。`RG/PathActions.lean` 的 `Bounds.two` 是以 \(\Lambda_i\) 为上端的绝对和，`FiniteBound.wave_price` 的右端正比于 \(\Lambda_{i+1}\)。故 `cap, retains` 仍真。所有其他射影、隙、平坦、有限体积及漂移条件均未改变。按 `Use.Machine.ready` 改用新 `permissions` 生成 `recipe`，路径仍为 `kin.path`。这给所需的 `Directed`。特别是从未把原活动本身装入新掩膜。

## 4　局部购买的逐项检查

数值数据原样保留。各项列在下面，`Repeat/` 表示 `PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/`。

| `Factor` 内使用的部分 | 延迟表字段及见证 |
|---|---|
| `settles, shape, scout` | 与时钟的参考强度和周期无关。 |
| `WorksIn` | `Repeat/Roof/Honey` 四项中，`Boulevard/Dawn.Pollened`、`Yearling/Headwind.Acre`、`Pane/Calls.Planks` 都是 `betaEntry` 以上的全称命题。`Roof/Porch.Autumn` 的 `allot` 同样，`sizes` 只另需原 `shells` 和 `growth≥1`。 |
| `Sheltered.agenda, range, pipes, peak, jewels` | `agenda` 与延迟无关。`Repeat/Opera.Treble`、`Roof/Gates.Pew`、`Height/Hip.Rich`、`Census/Coffer.Tenement` 用 `betaEntry` 以上的所有实数。 |
| `Touring.hearing, sustains` | `PhysicalNext/V9_JOINT_ENDPOINT_LOAD/Psalm/Madrigal.Cadence` 的 `Funded, Offers, Secured, Listens` 以及 `Psalm/Wages.Sustained` 均以 `betaEntry` 为准，其他项不随 \(W\) 变。 |
| `Touring.full, income` | `Bid.Sworn` 对所有格边长成立，新 `Horizon` 仍相同。`Repeat/Rent.Receiving` 只读 `betaEntry`。 |
| `Use.Machine` 除 `prices` | `ready` 由新 recipe。`Opened`、`cubic`、`Pressure/Seeds.Ringing`、`SectorNext/GAUSSIAN_SECTOR_CHANGE/Handoff.Cosmos` 只读 `betaEntry`，`coverage` 未变。 |
| `Touring.starts` | 下一节独立复原。 |

`UVNext/COUPLING_RESET/Prices.lean` 66 行的 `PricedReset` 第一项 `Sensor` 不变。第二项乘实际参考强度后写为
\[
       2(q.\mathrm{cost}_{ji}+1)x^{-1/10}
        \le \eta_i q.\mathrm{radius}_{ji}M(x)^2 .
\]
原 \(x=b_m\) 上成立，左端下降，右端上升。这里 \(i=J_m,\ j=J_{m+1}\)，所有系数不变。

## 5　启动的资格只用一个有限前缀

不能从 `Tent.Credit W` 直接推出 `Tent.Credit W'`。前者量化于所有按原 \(W\) 付费的时钟，正好可以在所需的单个数值上用。`FullVolume/Rise/Yes.lean` 的 `Purch G a c N` 展开只读 \(a.\mathrm{params}(N)\)、\(a.\mathrm{clock.hatBeta}(N)\) 及二者确定的 `BudgetPoint`、`allowance`、`forcedAllowance`。`Campaign.gains.Clever` 给原 \(W\) 上的 `Credit`。

逐个固定 \(N\)。另造一个只为取这张数值证明的原 \(W\) 时钟，`Bar` 用原 \(\bar\beta\)，窗口全零。将原首阶段多重复 \(k\) 步，再复制原 \(J_0,\ldots,J_N\) 相应的步。\(N+k\) 层的阶段和参考强度正是所需的 \(J_N,x_N\)。前缀的 `pays`、`paysHigher` 由原记录及累计尺度增加给出，首阶段不用后者。

为核对此前缀可以完整付费，留在最后阶段，直至累计对数尺度足以进入下一阶段，往后逐个阶段同样做。按 `Price/Length.lean` 的 `Bar.allocated` 和 `Bar.enters`，每个固定阶段 \(j\) 可等到本阶段以后永远满足其两项门槛、\(\log L(j)\le(\log d)/j\) 和 `Bar.bill` 不大于 \(d\)。最初有限多步用增大周期覆盖全部体积、掩膜及 patch 费用。最后阶段在等候时已付的两项门槛仍成立，体积费用在该阶段也最终不大于 \(d\)。新时钟的 `Gentle` 由 \(1/j\to0\) 给出，其他 `Fits` 和 `blocks` 同 `Repeat/Pane/Divisors.Wait.engine`。任取充分大且严格递增的 4 倍周期，得到完整原 \(W\) 的 `Paid`。此时只取 `Purch`，不需要在这个数值时钟上构造 `Horizon` 或核推前历史。

原 `Campaign.gains.Lead` 给 `Planned.Port.AtTop`，移到第 3 节的新 `Kin` 仍成立。按 `FullVolume/Rise/Lemon.plenty`，`cap.metric` 给 `direct≤1`，故刚取得的 `Purch.permits` 给 `Start.Allows`。按 `PhysicalNext/SERVICE/Mixer.origins`，取得 `Service.simpleOrigins`。第 4 节的最后一格完成。

## 6　辨认同一裸启动

以 \(j\) 为 \(b_j\ge C_0 h\) 的首层，取 \(N\ge j\)。对同一原盒、同一 \(B^0_{N,p}+h\)，比较原预算 [OFFSET](OFFSET.md) 的上段与第 2–5 节新预算的解。原段在 \(i\ge j\) 有原 \(b_i\) 的严格带内余量。因 \(u\le h\le b_j/C_0\)，也在新宽带严格内部。

两边顶层的场律完全相等。对每个固定 \(h,N\)，从 \(i=N\) 向下归纳，在 \(i\ge j\) 上两边温度差及对应场律的对数密度差上确界均为 \(O_{h,N}(e^{-c_{h,N}R})\)。若输入已有此界，核的预测和标签机制相同，温度只进入输出边噪声及其归一。噪声的单边对数密度对温度的导数有界，乘边数 \(O_{h,N}(R^4)\) 后仍指数小，输出对数密度差同样成立。平坦输出的后验标签律也具有这个对数比界。按 [D5–D7](../physical-real89/DYNAMICS.md)，平坦二阶混合响应是有界单边读数的协方差乘噪声强度平方，温度差与后验差使其逐项指数小。位置二次矩的和只损失 \(O_{h,N}(R^6)\)。两套活动各自在此量上以指数小误差给出各自的 \(\beta_i\)，所以新温度差仍指数小。D5 在此只需对固定 \(i,N,h\) 有随 \(R\) 的指数尾，来自 `Lives.valid` 的 `metric_zero`、`loop_jets`、正则仿射消失、固定正宽度和支集指数，不依赖选择底层目标。每次只在上一层准入后使用精确输出，再用严格余量确认新一层准入。

由 [THERMAL (T2)](THERMAL.md)，新 \(j\) 层满足 \(\beta'_j=b_j+h+o(h)+o_{p\to\infty}(1)\)。从 \(j\) 往下，(T3) 仍沿用同一原时钟的漂移费用，而且
\[
       \sum_{i<j} J(i+1)^{-2}\log L_i=o(h).
\]
先去固定有限首段，再用 \(J(i)\to\infty\) 和 \(\log d_j=O(h)\)。故一路有 \(\beta'_i=x_i+o(h)+o_{p\to\infty}(1)\)，\(i\le j\)，因为 \(|h-u|\le c_G\log L_0\)。取 \(h\) 大、每个固定 \(N\) 再取 \(p\) 足够大即可归纳至 0。上段未累积任何随 \(N\) 增长的漂移误差。

## 7　统一的旧短时输入

\(L_i,J_i\) 及各层指标原封不动。由原 `Poetry`，所有原 \(\log b_i\) 的固定幂次上端也都是 \(\log x_i\) 的相同上端。按 [UV §1,3](../../2026-12-12/physical-axis84/UV.md) 把 \(b_i\) 全换为 \(x_i\)，其增量相同，\(L_i\to\infty\) 和 \(L_i\le\log x_i\) 未变。首个 \(d_{m-1}\ge d_v x_m^{D+A+3}\) 的层有 \(x_m=O(x_v)\)，\(d_m\le C d_v x_v^{D+A+5}\)。所有实际使用的层均在该层之上，\(J_m\to\infty\) 统一于 \(u\ge0,\ v\to\infty\)。几何求和与强制标签的全部固定幂次上端一并保留。因先固定 \(u,v\)，只用 \(N>m\)，不需要证明随 \(u\) 变化的浅格界。得 (B1)。

**限度。** 辅助场律在有限体积上的温度不要求与旧法完全相同，比较仅为固定 \(N\) 放大 \(p\)。此做法不能把 \(u\) 改为任意负值；那时 `pays`、`loopCap` 和 `PricedReset` 的单调性方向都不再有利。
