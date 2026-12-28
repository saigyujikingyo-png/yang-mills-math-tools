# 把任意一列格距的子列嵌入可购入的时钟

本页在十月来源上重做存在性证明的一处参数选择。原指定历史 \(A\) 固定不变。所有辅助历史只负责比较同一有限格 Wilson 积分。

## 1　量词

固定同一 \(G.\mathrm{Simple}\) 和一个正惩罚，可预先固定一个物理整边 \(R_*\ge16\)，为 4 的倍数。对于**任意**给定至多可数个发散到 \(+\infty\) 的实数列 \(t^{(i)}_n\)，存在同一份历史 \(B\)，具有十月的 Run、Campaign、Pillars、Funded、Poetry 和 Selected，且 \(R^B_0=R_*\)，使对每个 \(i\) 都有 \(M_k,n_k\to\infty\) 严格增加并满足
\[
                    \log d_{M_k}^B-t^{(i)}_{n_k}\longrightarrow0 . \tag{K1}
\]
各 \(i\) 的子列可不同。既可以输入另一份真实历史的 \(\log d_n^A\)，也可同时输入一个任意待检验的实数列。没有要求在每个指定位置都逐一命中。以下给出构造。

## 2　原证明留出的两个选择

Lean 路径相对十月 YM/。R2I/Campaign/Clock 第 55 行起的 allFactor 是存在命题。单凭结论不能任意指定 \(L,J\)。检查其证明与 R2I/Campaign/Bardo 的 plentiful 后，可以在证明中保留下列自由度。

* 依 Clock 第 61–75 行，先取核、阶序、\(q,\theta_1,a'=1/1024,t\) 等，再由 plentiful 取得 \(s,T,Y,K'\) 与长度下限。FullVolume/Roll/Fiscal 第 22 行的 bountyV 用 PhysicalNext/UNMASKED_THROUGH_LAUNCH/Merchant 第 36 行的 raise，只替换 floorL。Clock 使用的 \(l\sqcup R\) 已包括后续 Dense.bulletin 的要求。Bardo 第 24 行的 plentiful 在这个界上给出 Nonempty (Rolls M.p) 和**对每一个**这样的 Rolls 的后续全称购买。故可按 Price/Intent 第 55 行 Rolls.eventually_large 在每个阶段 \(q\) 取充分大的奇数 \(\mathscr L_q\)，只须保持单调。原 profile、kernel 和 pre-L 门槛都在此前已定。
* Clock 第 84–105 行固定所选 Rolls 后，依次取工资、PostCost、Protection、各项延迟、Bar 和包括全部稠密性要求的 Wait \(Y\)。直至使用 Wait.engine 前，全部在读取 \(t^{(i)}\) 以前固定。plentiful 的末段结论对满足等待下限的 Wait 及其**每一个**满足 Paid 和 AsDivisors 的 Levels 成立。Clock 处具体体现为对 \(H\) 传入 \(Y,hYT.\mathrm{ready},hYT.\mathrm{range},hYT.\mathrm{minL},a,ha,hp\)，所得 Directed 带 \(B.a=a\) 的等式。因此只要重做 Wait.engine 的最后一次时钟选择即可。余下的单步、曲线、全体提取、覆盖、强度和其他条件按原 Clock 证明逐项取得，取 \(\Lambda\equiv\mathrm{True}\)。R2I/Campaign/Accepted 第 40–87 行的 engage 和 selectRun 组装步骤给所需 Run、Campaign、Pillars、Funded，保持 Levels 等式。FullVolume/Cross、Source/Construction 的 Makes.wilson 给 Selected。

这样取得的辅助历史拥有本文所用的同一批输入。未声称它等于 Independent/ConstructionRun 用 choose 选定的对象。所取 Decal 可固定为原构造的同一个 Decal。本文不使用原构造额外的 ActualRunNativeComponentRecipe.Attached。

## 3　使每一段的窗口确实合法

写 \(q_0=\mathrm{first}\)，各阶段 \(q\ge q_0\) 的步数为 \(r(q)\ge1\)，累计 \(u(q)=\sum_{q_0\le j<q}r(j)\)。令
\[
 J_0=q_0,\quad J_i=q\quad(u(q)<i\le u(q)+r(q)).
\]
这使第 \(i\to i+1\) 个细化倍率恰为 \(\mathscr L_q\) 当 \(u(q)\le i<u(q)+r(q)\)。这里只在选择过程中向后递推，已固定的前段不再改动。

按 Price/Length 的 Bar.enters，对每个 \(q>q_0\) 给一个有限门槛 \(n(q)\)，只要 \(i\ge n(q)\) 且 \(s\ge i\log3\)，就有该阶段所需的 betaEntry、scaleEntry、
\(\log\mathscr L_q\le s/q\) 和 \(\mathrm{bill}(q,s)\le e^s\)。要求前一段结束时 \(u(q)\ge n(q)\)。取 \(s=\log d_i\)，则每个高阶段全段可付，Gentle 也已给出。首阶段 pays 由 Bar.ready，paysHigher 不需，Bar.allocated 给 bill 最终 \(\le e^s\)。在此前首阶段的有限多个离散 \(s=i\log\mathscr L_{q_0}\) 用同一大 \(R_*\) 付足 bill，并要求 \(R_*\ge \max(16,Y.\mathrm{minLength})\)。这一步与实际首段长度及目标列均无关。余段无须再提高任何周期。此 bill 已包含 coverSize、patch、volume，参见 Price/Length 的 Bar.bill。取 \(R_p=4(M_0+p+1),\ M_0=R_*/4-1\)，严格增加，任一格边长均整除任意远处的某些周期。

按 Wait.lead 给每阶段 \(q\) 一个 \(c(q)\)，若 \(k\ge c(q)\) 且 \(k\log3\le s\le k\log\mathscr L_q\)，则 readyHere 达标，window 至多 \(k/2\)。要求
\[
 r(q)\ \ge\ 20(1+u(q)+c(q)+n(q+1)).
                                                                    \tag{K2}
\]
可取 \(k=u(q)+\lfloor r(q)/2\rfloor\)。过去所有倍率至多 \(\mathscr L_q\)，故 \(s=\log d_k\) 落在该区间，且以 \(k\) 为中心的左右 \(k/2\) 个整数位置均在本段。取整时 (K2) 留有余量。余下 Fits、Paid 及 BlockControl 如 PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Pane/Divisors 第 80–134 行。这里直接核对 Paid.run，没有把可能依赖位置的 window 当常数。

## 4　两段长度的选择

自 \(q_0\) 起，把阶段分为相邻的两段一组。依第 2 节选 \(\mathscr L_q\) 交替为足够大的 \(3\) 的幂和 \(5\) 的幂，严格递增。低于 \(q_0\) 的数值也可先依序取得。于是每组 \(\alpha=\log\mathscr L_q,\ \beta=\log\mathscr L_{q+1}\) 的比为无理数。这些倍率在第 2 节的相应位置固定，与目标列无关。现在给第 \(j\) 组安排一个目标列 \(t^{(i)}\)，使每列无穷次出现。

已有前缀至 \(u=u(q)\)。以 \(\eta=1/j\)，可选满足 (K2) 首段下限的有限多个整数 \(r\)，使 \(r\alpha\bmod\beta\) 在长 \(\beta\) 的圆周上为 \(\eta\)-网。简证为取两个旋转点距离正且小于 \(\eta\)，用它们的正整数指标差作新步长，沿正或负的小步走满一圈，再任意平移起始指标。对这些有限候选各取第二段 (K2) 的下限并取最大。选该目标列中足够大的新指标 \(n\)，使
\[
                   z=t^{(i)}_n-\log d_u^B
\]
超过全部 \(r\alpha\) 加上该最大下限乘 \(\beta\) 再加 \(2\beta\)。按网选首段 \(r\)，选第二段整数 \(r'\) 达下限且 \(|r\alpha+r'\beta-z|\le\eta\)。在两段结束时得到所需逼近。继续此构造，即得 (K1)。

改变的是实际存在证明中允许自由安排的整段长度。没有把原末级倍率事后换成一个未经购买的整数，也未要求原给定阶段的倍率对数具有任何数论稠密性。

