# 实际调参弧的两个量词

本文的 AR 指十月构造实际采用的实调参。记 \(b_i=\bar\beta+c_G\log d_i\)，先固定同一份 `fundedRun`、\(G.\mathrm{Simple}\) 和惩罚 \(\kappa>0\)。盒索引 \(p\) 的整边为 \(R=\mathrm{period}(p)\)。\(N\) 是顶层，\(i=0\) 是已构造的最粗层，格距 \(1/d_i\)。记
\[
             J=[3\bar\beta/4,5\bar\beta/4].
\]
按原 `Campaign` 的同一套 `T.L.tunes`，把第零层的 \(\beta_0\) 取成 \(z\in J\)，记第 \(i\) 层的系数为 \(\beta_i(N,p;z)\)，特别
\(B_{N,p}(z)=\beta_N(N,p;z)\) 是真实原作用的裸参数。只在 \(z=\bar\beta\) 认作原十月指定历史。其余实射击只作有限格比较，不能把原历史的支撑相转给它们。文件名与字段见[来源](SOURCES.md)。

## 1　固定实盒的原层律在整个区间上一致收敛

**命题 A。** 固定 \(p,i\)。原盒上 \(X_i\) 对乘积概率 Haar 的密度，沿全部 \(N\to\infty\) 在 \(J\) 上一致按上确界范数收敛。有限个固定层的联合律相应按全变差收敛。极限连续依赖实参数 \(z\)。

1. `Funded.jewel` 给原 run 的 `Jewel.primary` 和 `Jewel.curves`。`Contest.born` 给 \(J\) 上每个实数的 `Contest`，`Winter.unique` 在同一 \(p,N,z\) 唯一到 \(i=N\)。`Contest.bound` 给
   \[
        \tfrac34 b_i\le\beta_i(N,p;z)\le\tfrac54 b_i.             \tag{A1}
   \]
   `Competes` 保留启动、精确一步推前、同一层系的路径与活动预算，`Poetry` 约束的是未改动的时钟。这些正是[原核输入](../../2026-12-12/physical-rg83/INPUT.md)所用参数条件。未把 `Selected.reaches` 的中心值等式改成对另一中心的断言。中心历史自身在 `Jewel.primary` 下是上述竞争者。`Winter.analytic` 的复盘只给较小窗口，本节实收敛用 `Winter.convergence`，后者可取任意竞争者列。
2. 先取 \(z_N\to z\)，竞争者逐 \(N\) 取上一步的解。`Winter.convergence` 给固定 \(p,i\) 的 \(\beta_i\) 和 `Window.coats` 的共同完成空间收敛。`alignment` 给同一 `Show` 中的实际代表与真实 `activities` 完全相等。正则和强制活动的站点、支集、库存及编号都用固定布局。对任意两项取差，完成空间距离趋零给
   \[
      \sum_\alpha\sup_{\rm healthy}|E_\alpha-E'_\alpha|
          +\sum_\nu\sup|K_\nu-K'_\nu|\longrightarrow0.            \tag{A2}
   \]
   具体说，`Show.budget` 将差的范数乘以该层两笔固定预算，给正则每锚点和强制每站点的指数加权和上端。取零阶读数，丢去不小于一的指数再加总全盒。每个强制支集非空，至少被计一次。对下确界报价可先加任意小的宽限。正则项在不健康时的掩膜相同。
3. 固定层的路径数据由 `Winter.paths` 及 `Rios` 给加权绝对差消失。`PathActions` 的取舍和健康判定由该层点、截断和原场决定。同编号槽上的面颜色一致有界，二次行平方先用两行和的上端乘行差。对三、四次原子及 loop 直接求和，再乘固定体积，得到剥去标量后的指数差一致趋零。令 \(C\) 同时界住两项的强制活动绝对和。在固定场上，气体只对一批共同允许的有限指标集合求和，绝对值不超过 \(e^C\)，差不超过
   \(e^{2C}\sum_\nu\sup|K_\nu-K'_\nu|\)。
   后式把每个乘积逐因子替换，再对未替换因子取绝对和。未要求气体分项为正。
4. 剥去 \(v_i(Rd_i)^4\) 后，未归一密度一致有界且 Cauchy。它非负，因为真实原核严格为正。在固定的全边单位小邻域无旗，气体恰为一，指数有统一下界，故积分有统一正下界。归一保留一致收敛。联合层只须从最高固定层向下施加有限步真实核。给输入后标签机制固定，最终边噪声在有界参数集上按密度一致连续，故在全变差中也可传递。这个论证没有要求极限 `cloud` 自身还是一个合法有限活动列表。
5. 任意趋同目标的两条子列可以交错并在缺少的 \(N\) 填中心 \(z\)。同 \(N\) 有两种取值时分别与常值 \(z\) 的互补子列交错即可。故每条这样的子列有同一极限。对角化得极限关于 \(z\) 连续，\(J\) 紧性再给一致收敛。

## 2　裸参数差的双 Lipschitz 界与完整细化极限

**命题 B。** 有与 \(p,N\) 无关的 \(0<c\le1\le C<\infty\)，在 \(J\) 上对 \(z'>z\) 有
\[
       c(z'-z)\le\beta_i(N,p;z')-\beta_i(N,p;z)
              \le C(z'-z),\qquad 0\le i\le N.                  \tag{A3}
\]
固定 \(p\) 后，
\[
      B_{N,p}(z)-B_{N,p}(\bar\beta)\longrightarrow D_p(z)
                                                               \tag{A4}
\]
在 \(J\) 上一致成立，极限仍有 (A3)。这是一条实变量上的**相对位移**结论，裸参数中心值随 \(N\) 发散。

证明用 `Contest.beauty` 证明中调用 `ticket` 的前一步，保留第 \(i+1\) 层本身的差。若提前代为全层最大值，会丢失可和性。记
\[
 \gamma_i=b_i^{31/32},\quad
 w_i=\sqrt{\beta_i/b_i},\quad y_i=w_i b_i^{1/32},\quad
 D_i=\beta_i'-\beta_i,\quad t_i=|y_i'-y_i|.
\]
\(\xi_i\) 记同一 \(N,p\) 下 `jar` 的范数，\(f_i\) 记 `fn`。由 `dueP`、`riseB`、`bootD`、`forthB` 和局部 `ticket`（也见 `Window.curls`）得
\[
 \begin{split}
  17/20\le w_i\le23/20,\qquad
  D_i&=\gamma_i(w_i+w_i')(y_i'-y_i),\\
  \xi_N&\le t_N/16,\qquad
  \xi_i\le \tfrac1{16}\max(t_{i+1},\xi_{i+1}),\\
  |D_i-D_{i+1}|&\le8 f_i\max(t_{i+1},\xi_{i+1}).                \tag{A5}
 \end{split}
\]
末行的 `owed` 差恰为 \(D_i-D_{i+1}\)，因为同一 \(N,i\) 的 \(\alpha(N,i)\) 相同。记 \(v>0\) 为该份 `Plato` 的既定常数，\(M_i=\exp((\log\log b_i)^2)\)，则
\[
 f_i=\frac{v\,\mathrm{Time.credit}(G,P_i)b_i^{-11/10}}
                 {(b_i^{-1/2}M_i)^2}
       \le \tfrac12 v b_i^{-1/10}, \qquad
 2\sum_{k<i} f_k\le\gamma_i/128.                                \tag{A6}
\]
前式用 `Time.credit` 的上端和实际 `plain.t`，后式为 `Search.radiusB`，两者作用不同。
令 \(a_i=8 f_i/((17/10)\gamma_{i+1})\)。于是
\[
    0\le a_i\le 5/272<1/50,\qquad
    \sum_{i\ge m}a_i\le C_0 b_m^{-11/160}.                      \tag{A7}
\]
因 \(b_{i+1}\ge b_i+c_G\log3\)，可用指数 \(1/10+31/32=171/160\) 的积分上端。若 \(\xi_{i+1}\le t_{i+1}/8\)，(A5) 给
\[
          |D_i-D_{i+1}|\le a_i|D_{i+1}|.
\]
进而 \(t_{i+1}\le[23/(17(1-a_i))]t_i\le2t_i\)，这里用了 \(\gamma_{i+1}\ge\gamma_i\)。也覆盖 \(D_{i+1}=0\) 情况。故 \(\xi_i\le t_i/8\)。从顶向下归纳完成，非零差不变号，连乘可取
\(c=\prod_i(1+a_i)^{-1}\)，\(C=\prod_i(1-a_i)^{-1}\)。
特别
\[
       |D_N-D_m|\le C C_0 |z'-z|\, b_m^{-11/160}.                \tag{A8}
\]
对固定 \(m,p\) 用 `Winter.convergence`，再令 \(m\to\infty\)，得 (A4)。这里没有把固定 \(m\) 的收敛率当作关于 \(p\) 一致。

**可用的窗口。** 所有 \(p,N\) 的实际裸参数区间都覆盖以各自中心为中点、半径 \(c\bar\beta/4\) 的区间。固定 \(p\)，若裸偏移 \(\epsilon_N\to\epsilon\) 且 \(|\epsilon|<c\bar\beta/4\)，则最终有唯一 \(z_N\in J\) 代表这一偏移，且 \(z_N\to D_p^{-1}(\epsilon)\)。[矩形结论](WINDOW.md)因而也给这些固定裸偏移的完整极限。另一个推论是若两套固定 \(p,p'\) 的裸中心差落在此窗口并有极限，则在任何共同实矩形上，按这一位移改写的一侧与另一侧的热表相同。此推论只涉及裸作用，未把两套粗读数混同。

**仅用同盒票据还不能跨盒。** [跨盒证明](LIMIT.md) 另用可重启的真实正积分和仿射规约。 直接比较两个不同 \(p\) 时 `ticket` 的输入空间不同，(A5) 失去依据。仅有逐项 \(|\mathrm{owed}_i|\le f_i\) 给的粗比较为
\[
       |B_{N,p}(\bar\beta)-B_{N,p'}(\bar\beta)|
                     \le 2\sum_{i<N} f_i .
\]
(A6) 本身不使右边有界。举数值反例，令 \(b_i=b+i\)，\(f_i=\varepsilon b_i^{-1/10}\exp[-2(\log\log b_i)^2]\)，
\(\beta_i(z)=z+i+\sigma\sum_{k<i}f_k\)，\(\sigma=\pm1\)，\(\alpha=-1\)，\(\xi_i=0\)。取足够大的 \(b\) 和足够小的 \(\varepsilon\)。这满足 (A1)、(A5)、(A6) 的不等式和同一实射击中心，两个符号的顶层差却无界。这里只反证**这些数值不等式**足以跨盒的说法，它没有实现 Wilson 动力学或完整时钟。

## 3　同一裸位移的解析响应

(A4) 还能在 \(J\) 每个实点附近按各阶导数取极限。下面的盘半径为 \(r=\gamma_0/64\)，这是 `beamWidth`。对任意实 \(z_*\in J\)，在复盘 \(|z-z_*|<r\) 上有裸位移 \(B_{N,p}(z)-B_{N,p}(z_*)\) 的解析延拓，模上界为 \(C r\)，与 \(p,N,z_*\) 无关。固定 \(p,z_*\) 后它们在每个严格内紧盘上与全部导数同时收敛。这里不把另一个中心的竞争者当作新的 `Selected`，也没有解析延拓场变量或正测度。

证明。以 \(z_*\) 的竞争者制作 `Contest.vault`。`Rally.payable` 的条件仅为输入线性束 \(h\) 具有范数 \(r\le\gamma_i/64\)，给出范数 \(\le1/16\) 的系数束解。实参数 \(z=z_*+r x\in J,\ |x|\le1\) 的每个真实竞争者满足 `track`，其 `weightA` 至多 \(2r/\gamma_0=1/32\)。于是 `sense`、`Rally.south` 确认该系数束在 \(x\) 处的取值正是实际差。即 `Contest.score` 证明中的 `ask` 只用于将第零层差写成 \(r x\)，可用任一满足此差的竞争者。超出 \(J\) 时只用系数束，不声称有实试射。

记第 \(i\) 层 pitch 与活动的差束为 \(u_i,v_i\)。写 \(U_i=\|u_i\|\)、\(V_i=\|v_i\|\)，范数是系数绝对和。令
\[
 d_i=\gamma_i(2w_i u_i+b_i^{-1/32}u_i^2),\qquad
                     w_i=\sqrt{\beta_i(N,p;z_*)/b_i}.
\]
则 \(d_0=h\)，\(d_i\) 在实弧上给 \(\beta_i(z)-\beta_i(z_*)\)。由 `Rally.danceB` 的固定点等式、`Pulse.liftD` 对零输入和 `layN`，
\[
 \begin{split}
 (17/10-1/16)\gamma_i U_i\le \|d_i\|
                  &\le (23/10+1/16)\gamma_i U_i,\\
 V_N\le U_N/64,\qquad V_i&\le (U_{i+1}+V_{i+1})/64,\\
 \|d_i-d_{i+1}\|&\le4 f_i(U_{i+1}+V_{i+1}).
 \end{split}
\]
其中 `lum` 的价格为 \(2 f_i\)。若 \(V_{i+1}\le U_{i+1}/8\)，末式至多 \(a_i\|d_{i+1}\|\)，进而 \(U_{i+1}\le2U_i,\ V_i\le U_i/8\)。仍可由顶层向下归纳。故 \(\|d_N\|\le Cr\)，且
\(\|d_N-d_m\|\le C C_0 r b_m^{-11/160}\)。系数绝对和界给所述复盘的一致模上端。由 (A4) 在实子区间上的收敛及正规族唯一性得内紧盘和全部导数收敛。各实点的盘在重叠处由实弧唯一粘合。特别中心处裸导数在 \([c,C]\) 内，且有完整极限。这仍不表示热压的两层极限关于 \(z\) 解析。
