# 从有限参考层传到真正的短圆，保留绝对对数误差

## 1　固定几何与两种密度

取 [CIRCLE](CIRCLE.md) 的 \(p,R,k,m,B,x=x_m\)，先用 \(B>3\)。原格 \(N\) 任选，须大于
\[
            j=m+\lceil x^{22}\rceil .                               \tag{9}
\]
保持同一 \(N,p\) 的层系、十月路径和核。允许在第 \(j\) 层重启，用第 89 轮 [RESTART (C3)](../../2026-12-13/physical-real89/RESTART.md) 的正初值
\[
       \exp[-\mathcal A_j^{\rm path}(U;\widetilde\beta_j)
                       -b_j\,\# {\rm flags}(U)] .
\]
这里路径含原来的截断及其它已指定项，只有正则活动置零，强制活动按单点计。沿同一 [FLIGHT](../../2026-12-13/physical-real89/FLIGHT.md) 向下到 \(m\)，取实际局部核及各自的实系数 \(\widetilde\beta_i\)。选择重启系数令 \(\widetilde\beta_m=\beta_m\)。该选择存在。以下用 \(\widetilde W\) 表示这样得到的第 \(m\) 层未归一密度，或它的任意正数倍。令
\[
 \mathcal L_k(W)=
 \log\int_{E_k} W(V^{[k]})^{1/k}\,dV
     -\frac1k\log\int_{E_1} W(V)\,dV .                              \tag{10}
\]
两积分以各自的 Haar 测度计算，\(E_k\) 是 (1) 后的同一局部判定。每项有限且严格正。则
\[
 \boxed{\quad
 |\mathcal L_k(\widetilde W)-[S(s)-S(R)/k]|
         \le C\{R^{3-B}x^{65}+e^{-c x^2}\}.
       \quad}                                                       \tag{11}
\]
归一化的第一被积函数与真实短圆推到 \(m\) 的律的总变差也至多同阶。本轮只对 **限制积分** 作保证，不需证明重启律自身的异常概率。特别不能丢掉 (10) 的第二项。第 \(j\) 层以下只有有限多个尺度，射击中心和路径仍可依赖原列 \(N\)。本文后面单独处理如何把这种依赖变成允许的误差区间。

## 2　同时控制两个带符号表示的密度比

真层 \(m\) 密度乘任一正标量记为 \(W\)。两份输入同队伍，活动半范数均不超过 \(1/8\)。第 89 轮 (C4)–(C6) 连同命中给
\[
             \xi_m\le r^{j-m}/4,\qquad r=1/16 .                     \tag{12}
\]
\(D_m=0\) 在这里至关重要。十月 FullVolume/Table/Tabs.lean 的
\(\texttt{Show.budget}\)（第 80 行）以及 Salute.lean 中的
\(\texttt{Cash}\)（第 21 行）给出对逐项差的 [P9](../../2026-12-12/physical-rg83/INPUT.md) 预算。两套活动均用同一套编号。对正则部分锚点求和，逐场价差至多 \(C n_m^4\xi_m\)。按同一 \(\beta_m\) 计价的路径部分完全相消。

两种密度都从正起点按实际核推前至少一步。故 [P8](../../2026-12-12/physical-rg83/INPUT.md) 同样适用，系数均为 \(O(b_m)\)。在 \(E_k\) 对应的重复场或 \(E_1\) 上，两边可用同一支分割同时用 [P10](../../2026-12-12/physical-rg83/GAS.md)，各支短气体分别为 \(g_I,\widetilde g_I\)，下端均为 \(e^{-x^{21}}/2\)。这一过程仅使用 P8、正性、读取范围、P9 和填充，不从参考律调用 P14–P18。

给一支的旗集 \(F_I\) 有 \(|F_I|\le C x^4\)。对两份短标签乘积作望远镜，将一个位置换成绝对差，其它位置以两套上界的和替换。每个有效标签必覆盖一旗，故先求这一差标签之和再对余项放掉约束，得到
\[
  |g_I-\widetilde g_I|
     \le |F_I|\xi_m w_m \exp(2|F_I|w_m),
              \qquad w_m=e^{-M_m^{1/5}} .                          \tag{13}
\]
这一步在无限可数编号下仍由绝对收敛成立。\(x\asymp b_m\) 保证多项式乘 \(w_m\) 趋零。P10 的全局乘积余项只付两次。取对数后逐支收取分母，支数不超过 \(n_m^4\)，于是存在一个与场无关的数 \(c_0\)，使
\[
 \sup_{V\in E_k}
 \left|\log\frac{\widetilde W(V^{[k]})}{W(V^{[k]})}-c_0\right|
    \le C e^{-c x^4}
       + C n_m^4 \xi_m (1+x^4 e^{x^{21}})\le C' e^{-c' x^4}.        \tag{14}
\]
\(c_0\) 只来自长四方体上两套表示的标量，对全部 \(k\) 相同。代入 (10)，第一项里的 \(c_0/k\) 正好消去。再用 (2) 在 \(k\) 及 1 的结论，便是 (11)。这一论证从未拿全格所有支的最小值相乘后作分母。

## 3　瞄准已知的 \(b_m\)，不用真流的中间温度

对每个 \(p\)，令 \(N\to\infty\)。只在这一步之后比较不同的 \(p\)。用十月
\(\texttt{RG/History.Running}\) 在 \(m\to\infty\) 的一致估计，
\(\sup_{N>j}|\beta_m-b_m|=o(b_m)\)。[OFFSET (I1)](../../2026-12-13/physical-infra90/OFFSET.md)
的可用位移区间包含 \([-b_m/401,b_m/401]\)，对足够大的 \(p\) 其割线斜率在 \(1\pm Cb_m^{-11/160}\) 内。故有唯一的
\[
  h_{N,p}=o(b_m)=o(\log R),\qquad
                  \beta_m^{h_{N,p}}=b_m .                         \tag{15}
\]
先固定 \(p\) 时这是有界区间上的实射击。OFFSET 的固定层一致收敛以及斜率下端给 \(h_{N,p}\to h_p\)。这里没有把 \(o(b_m)\) 当成 \(o(1)\)。

这个真格轨道到第 \(m\) 层为止仍享有 (C3) 的公共输入资格。先保留完整标量，以 \(\texttt{Lyrics.origins}\) 在顶层取得完整 \(\texttt{Lives}\)，按十月 \(\texttt{Shoot/Criteria.lean}\) 第 99–106 行的 \(\texttt{Issues.advances}\) 逐步应用到一点区间，至 \(m\) 为止。重启实段本身只用空间条件。在
\(\texttt{FullVolume/C/Songbook.lean}\) 的 \(\texttt{supplier}\) 中仅用一点区间的
\(\texttt{Issues}\)，由 \(\texttt{sails_singleton}\) 与 OFFSET 的每一步相同。
\(\texttt{FullVolume/Shroud/Script.lean}\) 第 25–34 行
\(\texttt{sturdy}\) 在 \(j<N\) 只调用 \(j+1\) 到 \(j\) 这一步的
\(\texttt{continues.2.1}\)、\(\texttt{owns}\)、\(\texttt{core}\) 及固定的保护空间。
把这一局部证明用于刚才的一点区间，得到同样的
\(\texttt{HasSlots}\)，不需要延伸到 0 层。再用 RESTART 的单点零槽换位。
两个重启段之间可直接用 (C4)，因为对平移置换的局部调整与起点实数无关。
原移位轨道统一有 \(\beta_i^h/b_i=1+o(1)\) 对 \(i\ge m\)。由 (C6)，命中 \(b_m\) 的重启段也如此。故 (12)–(14) 对新中心成立。

检查 (2) 用到的热价。记 \(a_p=\lim_N(B_{N,p}-B_{N,\infty})\)，此处 \(a_p\) 与第 91 轮 UV 页的偏移记号反号。用第 89 轮
[C14–C17](../../2026-12-13/physical-real89/LIMIT.md) 及第 91 轮
[R1](../../2026-12-13/physical-renorm91/SCALING.md)，本次辅助裸值的固定盒热极限就是原联合热表在
\[
     T=R\alpha_p,\quad \alpha_p=\exp[-(h_p+a_p)/c_G]=R^{o(1)}
                                                                    \tag{16}
\]
上的值，时间也同乘 \(\alpha_p\)。\(a_p=o(1)\)。若最短热时 \(\alpha_p s/2\ge1\)，用 Q1 在极限表上得 \(S(s/2)\le C T^3\)。若它小于 1，按 [U7](../../2026-12-13/physical-renorm91/UV.md)，同一上端可换为
\(C k^3+L_0(\alpha_p s/2)\)。两种至多为 \(R^{3+o(1)}\)。每个固定盒内 \(k\) 取值有限，因此移位后的原格对所有充分大的 \(N\) 同样成立，可令 \(N\) 下限依赖 \(p\)。在 (4) 仍可把该项吸收进 \((n_i^4/k)\log b_i\)，在 (11) 只把第一项换为 \(R^{3-B+o(1)}\)。这些步骤不调用 \(N,p\) 同时增长、位移也无界时的假想连续性模量。第一和第二层用同一历史，\(\alpha_p\) 是从辅助盒回到原表的长度改算，不改变指定相。
