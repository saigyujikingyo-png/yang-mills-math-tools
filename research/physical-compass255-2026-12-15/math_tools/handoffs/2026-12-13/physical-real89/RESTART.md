# 跨盒比较一　只在同一盒里使用收缩估计

这一组证明处理 [AR](AR.md) 留下的跨盒问题。目标是比较同一 \(N\) 和实目标、不同原盒 \(p,p'\) 的实际裸参数。主要手段是从高于待测层 \(i\) 的 \(j\) 层，取**同路径的正局部初值**，仅向下运行到 \(i-1\)。每一步仍是原构造选定的 `T.L.prim` 与原概率核。这个局部初值不充当另一份实际历史。全程不在不同盒上比较活动范数。

## 1　从任意中间层启动的范围

固定 \(N,p\)，取 \(1\le i\le j\le N\)。保留每个层 \(t\) 上
`R.alloy.B.kin.path N t`、原 `clip`、原预算和时钟。除 \(\beta_t\) 外，只需指定同一布局上的活动。用 [AR](AR.md) 的记号，\(\gamma_t=b_t^{31/32}\)，\(r=1/16\)。称
\[
       \frac{17}{20}\le w_t=\sqrt{\beta_t/b_t}\le\frac{23}{20}
                                                                    \tag{C1}
\]
为允许区。这是 `mild` 对实际平方根坐标 \(y_t=b_t^{1/32}w_t\) 的条件。真实竞争者的 (A1) 在两端均留有固定相对余量。

以下逐项给出所用十月接口，避免从仅对整条获胜轨迹的断言外推。

1. `FullVolume/Table/Vola.lean` 中 `Pass.register` 对任意 `Team`、任意 `Home` 中范数不超过一的向量、带内 \(\beta\) 和任意标量 \(v\) 给 `Lives (spatial A).bake` 与带条件。这个版本的 `retain` 恒真，不能从中推断原 `PeriodFuture`。`Flight` 的定义见 `FullVolume/C/Ribbon.lean`，它恰准许这样的输入。`Pass.passage` 对每个给定的输入 `Team` 产生一个对该队伍全部输入共同的输出 `Team`。因此可从 \(j\) 到 \(i-1\) 逐步向下选择，无须另有一个相连的顶层启动证明。
2. 每个 `Flight` 用原 `Chord.moment`。由 [FLIGHT (F1)](FLIGHT.md) 的逐步计算，输出的 `eval` 逐点等于按输入 \(\beta\) 的原核推前。关键是 `Boulevard.lays` 的第二投影、`Marlin.carries` 与 `Return.settled`，其中没有 `PeriodFuture` 前提。`Chord.spores` 有这个附加前提，不能直接用于试验。因此从严格正输入开始各层逐点严格正。输入标量只给与场无关的乘子。
3. `FullVolume/Table/Mirth.lean` 的 `switchyard` 和 `Table/Aces.lean` 的 `espy` 把给定 `Director` 的输出活动和 `Delta` 与 `reading`、`drum` 对齐。尤其允许把输入标量送到零，不改变输出活动与 \(\beta\)。`FullVolume/Gain/Rate.lean` 的 `termsN` 只需 (C1) 和活动范数 \(\le1\)，给输出范数 \(\le d\le1/256\) 及
   \[
       |\beta_{t-1}-\beta_t-\alpha(N,t-1)|\le f_{t-1}.              \tag{C2}
   \]
   \(\alpha(N,t-1)\) 不含 \(p\)。`ticket` 只需同队伍两输入各自满足 (C1) 和范数 \(\le1/8\)，即给下节的 (C4)。真轨迹的各层活动在所用范数内，见 `Contest.sparkN`、`bootN` 和 `termsN`。更换同时保持这些活动的置换，不改变其 `Show` 范数。
4. 所有这些都是单步陈述。以下每次向下使用前都要先核实当前输入在 (C1) 内。无须许诺某个任意初值能到达第零层。

## 2　一个完全局部、无零点的起始密度

若 \(j<N\)，取正则活动全部为零。对每站点 \(x\)，在
`Progress/DIRECTED_RECIPE/Pellets.lean` 的 `sleepK` 中选
\[
             a_x=\operatorname{sleepK}\big((\{x\},\{x\}),0\big).
\]
令 \(K_{a_x}(U)=e^{-b_j}{\bf1}_{\{x\in{\rm flags}(U)\}}\)，其余强制活动全为零。`tile_exact`、`tile_test` 给该地址的真实支集、库存均为 \(\{x\}\)，测试就是这一旗。故满足规变、Borel、读取和许可条件。单点覆盖数为一，按 (P9) 每站点费用 \(e^{s_j^{\rm supp}-b_j}\le w_j^{\rm forced}/8\)，这里 \(w_j^{\rm forced}=e^{-M_j^{1/5}}\)。由 `Poetry` 及 \(M_j=b_j^{o(1)}\) 对充分大的 \(j\) 成立。

这个初值可与该盒的真竞争者第 \(j\) 层放在**同一个** `Team` 内。真活动在所有 `sleepK` 上为零，由 `FullVolume/Shroud/Script.lean` 的 `sturdy` 及其证明。该引理在 `include hp` 之前，对任意竞争者适用。对每个带符号平移，取一个保留真活动的编号置换。其在 \(a_x\) 上的像和希望的 \(a_{s x+c}\) 具有相同的支集、库存及等价的全部测试，值都恒为零。若两者不同，交换这两个目标编号。不同 \(x\) 对应不同目标单点，故这些交换互不干扰。这样所得置换仍保留真活动，也按要求搬运初值。`Team` 只要求对每个变换给一个这样的置换。由 `FullVolume/Table/Vars.lean` 的 `corresponds` 和 `Show.budget`，两输入都在同一 `Home` 中，初值的范数 \(\le1/8\)。这里没有要求该初值本身继续满足 `HasSlots` 的零槽条件，`register`、`passage` 也没有这个前提。

依 `RG/Activities.lean` 的精确旗覆盖，唯一非零的标签集就是所有旗的单点编号。因此取标量零时，此初值的密度恰为
\[
     \boxed{\quad
       \exp[-\mathcal A^{\rm path}_j(U)-b_j\,\#\mathrm{flags}(U)]
              \quad}                                              \tag{C3}
\]
其中路径作用按原 \(N,j\) 和本次 \(\beta_j\) 取。即使有旗也严格正。两盒在相同 \(N,j,\beta_j\) 时，这一式在覆盖格上的局部规则完全相同。下方的有效活动无需具有这种跨盒同一性。

若 \(j=N\)，改用 `T.L.start` 的真正 Wilson 启动，允许 (C1) 中的裸值，`Lyrics.origins` 及 `bootN` 适用。在同一盒比较两个顶层启动，按 `Pass.cycle` 所给顶层公共 `Team` 即可。此情形不用 (C3)。

## 3　不同起始活动间的稳定性

在同一 \(N,p\) 和共同队伍上比较两条这样的实段，或一条实段与真竞争者。令 \(D_t=\beta'_t-\beta_t,\ u_t=|y_t'-y_t|\)，\(\xi_t\) 是活动差范数。只要两输入都在 (C1) 且活动范数 \(\le1/8\)，有
\[
 \begin{split}
  |D_t|&=\gamma_t(w_t+w_t')u_t,\\
  \xi_{t-1}&\le r\max(u_t,\xi_t),\\
  |D_{t-1}-D_t|&\le8 f_{t-1}\max(u_t,\xi_t).
 \end{split}                                                      \tag{C4}
\]
取 [AR (A7)](AR.md) 的 \(a_{t-1}=8 f_{t-1}/((17/10)\gamma_t)\)，则从 \(j\) 往下
\[
 \begin{split}
     \xi_t&\le\max(u_t/8,r^{j-t}\xi_j),\\
     |D_{t-1}-D_t|
       &\le a_{t-1}|D_t|+8 f_{t-1}r^{j-t}\xi_j.                    \tag{C5}
 \end{split}
\]
首式在 \(j\) 自明。若 \(\xi_t\le u_t\)，则 \(|D_{t-1}|\ge(1-a_{t-1})|D_t|\)，故在输出也在 (C1) 时 \(u_t\le2u_{t-1}\)，进而 \(\xi_{t-1}\le u_{t-1}/8\)。若 \(\xi_t>u_t\)，由归纳假设直接得 \(\xi_{t-1}\le r^{j-t+1}\xi_j\)。第二式只要求截至 \(t\) 的状态在 (C1)，可以用来核实下一步的准入。

因为 \(\sum a_k<\infty\)、\(f_k\to0\)，有历史常数 \(C\) 和
\[
           \omega_j=\sum_{k=0}^{j-1} f_k r^{j-1-k}
                                      \longrightarrow0,\qquad
              |D_t|\le C(|D_j|+\omega_j\xi_j).                    \tag{C6}
\]
将一端取成真竞争者，另一端取成 (C3)，起始 \(\beta_j\) 在真值周围任意给定固定倍数的 \(\omega_j\) 内。由 (A1) 的严格余量、(C6) 及 \(b_t\ge\bar\beta>0\)，对充分大 \(j\) 逐步归纳可把两段一直走到 \(i-1\)，(C1) 两端仍各留一半余量。这一步关于 \(N,p,i\) 一致。

**在指定第 \(i\) 层命中。** 固定 \(j<N\) 足够大，可以选择 (C3) 的起始 \(\beta_j\)，使第 \(i\) 层 \(\beta_i\) **恰与本盒真值相同**。确实，初始 \(\beta_j\) 取真值时差至多 \(C\omega_j/4\)。改变这一初始实数而不变 (C3) 的活动，初始活动差为零，(C5) 右端第二项消失，故第 \(i\) 层系数关于初始系数连续严格递增，两点割线斜率至少 \(\prod_k(1-a_k)>0\)。取充分大的固定倍数及介值定理即可。若 \(j=N\)，第一盒直接用原裸值。第二盒在下页用第一盒已选好的同一初始系数，暂不要求它在 \(i\) 命中第二盒。

