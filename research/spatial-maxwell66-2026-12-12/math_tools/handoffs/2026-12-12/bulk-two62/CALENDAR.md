# 同一条十月 Run 上的逐步强尺度界

本页按 [上一轮 SOURCE](../bulk-loop61/SOURCE.md) 的指定十月提交和 [uv53 §2](../uv53/README.md) 中保留的实际 Run 取值。以下新断言为纸面证明，未在 Lean 中形式化。它加强 (216)，不必更换轨迹或假定任何未保留的延迟选择。

## 1　逐步不等式

设 \(m+1\to m\) 为其中任一步，\(j=J(m+1)\)，\(L=\mathrm{block}(m)\)，\(x=\widehat\beta_m\)，\(b=x+c_G\log L=\widehat\beta_{m+1}\)，\(c_G\) 为正的 slopeConstant。则
\[
 \boxed{\qquad 2 L^{j+2/5}\le b^{1/8} .\qquad}                      \tag{331}
\]
具体而言，若 \(P\) 是第 \(j\) 段的 profile，\(u=P.\mathrm{supportExponent}\)，就连乘上 \(e^{3u/4}\) 后的左边仍可用同一右端。这里只对 [Run][run] 上实际给定的步骤作判断。一个只满足抽象 History 而无相应收据的日历不在定理范围内。

先核对使该选择有效的字段。

* 同一 [Run][run] 保留 [Alloy 和 Bolt][alloy]、Bandage 及 [Issue.trail][trail]。其 Levels 来自 Alloy.B.a。由 [Directed.valid][paid] 和 [Paid.lengths、pays][wait]，\(L\) 恰为这份 Rolls 的 \(L(j)\)，且 \(x\ge\mathrm{delay.betaEntry}(j)\)，这里另用了 [Calendar.Fits.sameFactor][fits]。同处有 \(x>1,\ j\ge4\)。\(b\) 的等式是 [scale_succ][scale] 与 [hatBeta][fits]。
* [Bandage.stamp][stamp] 正是 [Graces.Comply][comply]，涉及同一个 Delay 和 Rolls。在 [StepStages][steps] 中允许 \(i=j\)，所以在 Comply 中可取 \(i=d=j\)，不论本步从 \(m+1\) 到 \(m\) 时 \(J\) 是否跳变。其中 [Targets][target] 取 [Testing.query][query] 的 [top][seeds] 为 \(P\)。相应目标记为 \(Q\)，由 [Target][rate] 取 \(\varepsilon=Q.\varepsilon>0,\ \rho=Q.\mathrm{rate}\)，有 \(4\varepsilon<u\) 和 \(-1/2<\rho<0\)。

令 \(H=\mathrm{host}(G,P,j)\)。按 [Graces][comply] 和 [Doors.rate][expenses]，\(\mathrm{coinFee}=L^{-2/5}/H\)。[factor、atomTiles][factor] 给
\[
 |\mathrm{vigors}|=e^{(u+2)\mathrm{atomTiles}}
                         \,\mathrm{atomPrice}\ge e^{u+2}.
\]
这里 \(\mathrm{atomTiles}\ge1\)，[price][base] 至少为一，所以 [atomPrice][atoms] 至少为一。再由 [orbitCost][orbit] 至少为一和 host 定义可得 \(H\ge e^{u+2}\)。

用 Comply 第一项，它对每个原始 Rep 和 Cloud 同时成立。写 \(M\) 为 [mass][budget]，\(c\) 为 crest 的 coverNumber。按 [marvel][marvel]、[poster][poster]、[betaF][beta] 的定义，这一项展开为
\[
       2 L^j M e^{-\varepsilon c} b^{\rho/4}
                                   \le L^{-2/5} M/H.                \tag{332}
\]
这里可以同时取得 \(M>0\) 和 \(c\le1\)，理由如下。

1. 取历史中任一有限格上的 [Rep][rep] 作辅助测试，只在其 [BudgetPoint][budget] 将 \(B\) 换成足够大的正整数，使一个站点的 \(B\) 球覆盖该格。此处的全称量词没有 Lawful 或 Conv 条件，BudgetPoint 只要求 \(B>0\)。按 [covers 与 coverNumber][cover]，全格连通，任何支持均可由一个这样的球覆盖。
2. 按 [Wing、Leaf][leaf] 取 gasKey(0)、恒零 ingredient、weight 为一。恒零函数局域、可测、规范不变，非零触发的资格要求为空，gasKey 的 blank 恒真。取两份相同的 Leaf 作 [Cloud][cloud]，两项相等约束均成立。此时 \(0\le c\le1,\ M=e^{u_{\rm test}c}>0\)，其中 \(u_{\rm test}\) 是辅助预算的正指数。对这个测试使用 (332) 不会改变历史中的真正场、预算及其权重。

约去正 \(M\)，用 \(H e^{-\varepsilon c}\ge e^{3u/4}\) 及 \(b^{-\rho/4}\le b^{1/8}\)，即得 (331) 和所述加强。该证明只用了原收据的第一项，没有估计其余复杂费用。

## 2　从原 Wilson 层出发的许多步

固定物理周期，令 \(N\to\infty\)，\(\beta=\beta_{N,p}(N)\)，\(\ell=\log(2+\beta)\)。从 \(N\) 开始依次向下，记
\[
 L_i=\mathrm{block}(N-i),\quad J_i=J(N-i+1),\quad
 T_0=1,\quad T_i=\prod_{s=1}^i L_s,\quad
 \beta_i=\beta_{N,p}(N-i),\quad 1\le i\le r ,
\]
并设 \(\beta_0=\beta,\ T=T_r,\ K=J_r\)，\(n_r\) 为最终粗格周期。固定 \(A>0\)，若 \(T\le\beta^A\)，则一致地
\[
 \begin{gathered}
  N-r\to\infty,\quad K\to\infty,\quad
  K\le J_i\le K+r-i,\qquad
  2^{J_i^2}\le L_i\le(2\beta)^{1/(8(J_i+2/5))},\\
  \max_{0\le i\le r}|\beta_i-\beta|\le C_G\log T,\qquad
  \prod_{i=1}^r C(J_i+3)^a \le T^{o(1)}
                   \quad\text{对任意固定 } C\ge1,\ a\ge0 .
 \end{gathered}                                                     \tag{333}
\]
确实由 [Selected、Conv、Transfer][choice] 得 \(\widehat\beta_N\asymp\beta\)，[scale_succ][scale] 给
\(\widehat\beta_{N-r}=\widehat\beta_N-c_G\log T\to\infty\)，故 \(N-r\to\infty\)。[Fits][fits] 给层次、单调性和每步的漂移上限，求和即可得 \(\beta_i\) 界。下端 \(2^{J_i^2}\) 见 [SOURCE §2](../bulk-loop61/SOURCE.md)，上端由 (331)。末项取对数，按 \(\sup_{j\ge K}\log(C(j+3)^a)/(j^2\log2)\to0\) 即得。

特别地，任意固定步数都有 \(T=\beta^{o(1)}\)。更一般地，对每个固定 \(A>0\)，取符合 \(T_r\le\beta^A\) 的最大 \(r\)。则
\[
             r\longrightarrow\infty,\qquad
             \log T_r=(A+o(1))\log\beta .                            \tag{334}
\]
这是因为每个固定步数最终都满足，且上述 \(N-r\to\infty\) 使下一步仍存在，(331) 给 \(\log L_{r+1}=o(\log\beta)\)。还可直接用 \(K\to\infty\) 推出 \(r=O(\ell/K^2)\)。由 (333) 的 \(L_i\) 上下端比较还有 \(J_i\le C\ell^{1/3}\)。这些断言仅涉及实际日历及 \(\beta_i\)，不暗示中间层为原 Wilson 积分。

[run]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Cross.lean#L27-L53
[alloy]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Org/Input.lean#L47-L62
[trail]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extra/SOURCE_HISTORIES/Issue.lean#L100-L102
[paid]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PCalc/Band.lean#L24-L35
[wait]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Price/Intent.lean#L145-L154
[fits]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L64-L118
[choice]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L213-L240
[scale]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L122-L127
[stamp]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Stage/Iris.lean#L20-L35
[comply]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Graces/Aspire.lean#L20-L39
[steps]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/PRICE_COMPILER/Basic.lean#L26-L30
[target]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Rent.lean#L26-L29
[seeds]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Pressure/Seeds.lean#L89-L96
[query]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Pressure/Seeds.lean#L140-L143
[beta]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Pressure/Seeds.lean#L22-L25
[rate]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/AnalyticNext/CONNECTED_ACTIVITY_JETS_E6/OptionCost.lean#L62-L76
[expenses]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extra/SOURCE_HISTORIES/Reserve.lean#L29-L31
[marvel]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Blush/Confetti.lean#L26-L30
[poster]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Daisy/Corral.lean#L28-L30
[rep]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L165-L171
[budget]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Masks.lean#L125-L146
[cover]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Support.lean#L46-L71
[leaf]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Lotus/Postcards.lean#L22-L65
[cloud]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Blush/Sails.lean#L71-L75
[factor]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/LOCAL_SPLITTING/Funding.lean#L19-L32
[atoms]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/LOCAL_SPLITTING/Atoms.lean#L157-L162
[base]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Next/FOUNDATIONS/Primary.lean#L125-L130
[orbit]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extra/SOURCE_HISTORIES/Motion.lean#L120-L125
