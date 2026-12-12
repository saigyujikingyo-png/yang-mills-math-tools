# 可直接检验的原动力学量

采用 [HALF](HALF.md) 的 \(I,F,G_d,\Theta,c_*\) 和 [ORDER](ORDER.md) 的 \(A,B,B_{\rm col}\)。本页区分三种结论。整弧强制下端已经在真实原圆上成立。由此可以检验指定后验上哪些尺度的局部更新仍需证明。所有比较都保留给定物理盒后再细化的次序。

## 1　指定读数，规格不丢格距

令 \(f\) 分别为 [SHELL](SHELL.md) 或 [BRIDGE](BRIDGE.md) 的原加权和，\(\alpha=\lambda a>0\)。写 \(M_f=\|f\|^2\)。前一类用 \(Y=E_0\)，后一类用 \(Y=W\)，两类均用各自定义的 \(W\)。由 (N6)、(P4) 和三角不等式
\[
   \sqrt W\le
    \begin{cases}
       \sqrt{V_0}+z(\sqrt{M_f}+\sqrt W), &z=1-e^{-\alpha},
                          \quad\text{单层壳},\\
       \sqrt{V(0)}+\alpha(\sqrt{M_f}+e^{\alpha}\sqrt W),
                          &\text{连续桥}.
    \end{cases}                                                   \tag{644}
\]
例如对壳，把 \(w_j=1+zG_j\) 放在以 \(V_j-V_{j+1}\) 为权的二范数中，再用 \(\sum G_j^2(V_j-V_{j+1})\le M_f+E_0\)。桥的证明相同。故在任意固定 \(\lambda>g_1\) 时，(631) 或 (632) 给沿这些盒的 \(a^2 M_f\) 趋于无穷，指先在每个充分大的固定盒细化再让测试半径增大。于是
\[
   \limsup\frac{W}{a^2 M_f}\le\lambda^2,\qquad
   \limsup\frac{E_0}{a^2 M_f}\le\lambda^2/2
                    \quad\text{在壳的情形}.                       \tag{645}
\]
这里也可以只取 \(a^2 M_f\) 有正下端的固定物理盒，保留 (644) 的 \(\sqrt V\) 项。

对基本 \(SU(2)\)，(634)、(618)、(621)、(637) 给
\[
    \frac{\Gamma_1(f)^2}{C Y}\le{\cal B}_{\rm col}(f)
            \le {\cal B}_1(f)\le C'\Gamma_1(f)\le C''Y .           \tag{646}
\]
对任意群仍有左端。因 \(Y/(a^2 M_f)\) 有界，在这些指定读数上，真实 Gibbs 整色更新、全单边更新和原全梯度三者除以 \(a^2 M_f\) 有无严格正的共同下端是等价的，数值阈值会变。尤其沿同一提取，三者中任一的规格化值趋零，另两者也趋零。这里的级别是 \(a^2\)，不附带 \(\beta\) 的额外幂及全图原边数。结合 [实际盒更新 (615)](BATH.md)，也得到
\[
    \sum_D\langle f,(I-Q_D)f\rangle\le C s^2 Y .
\]
对 \(T\) 以内二进制盒按 [第 65 轮 (597)](../bulk-five65/REFRESH.md) 的 \(1/(sa)\) 累加，上端为 \(CTY/a\)。未验收仍会留下不更新的方向，故没有写逆号。

(646) 的单向阈值可直接使用。若已核得 \({\cal B}_1(f)\) 或 \({\cal B}_{\rm col}(f)\ge\kappa a^2M_f\)，则 \(\Gamma_1(f)\ge(\kappa/C')a^2 M_f\)。按 [原桥 (P5)–(P8)](../innovations64/BRIDGE.md) 或 [原壳 (N8)–(N9)](../innovations64/SHELL.md) 的量词，对所有所需的固定 \(\lambda\) 使用时，充分的率分别为 \(\sqrt{\kappa/(2C')}\)、\(\sqrt{\kappa/(12C')}\)。这些率需要真实的下端输入。原热浴与物理时间演化没有被等同。

## 2　一份有界带词的条件相关下端

取 [整弧 (630)](HALF.md) 的 \(f\)，支撑在弧内，与 \(G_d\) 严格分离。令 \(A_I,B_I,B_{{\rm col},I}\) 为只动弧内边的生成元，仍在整圆律上计算。\(P_I\) 是给其余全部原边后的条件期望。令
\[
  g=G_d-P_I G_d,\qquad h=f-P_I f,\qquad
  M=\langle h,g\rangle=G_* E F(G_d-\Theta G_d)
                         \ge c_*G_*e^{-g_1d}.
\]
\(P_I\) 的像为每个生成元的零谱空间。对固定有限格，这可由条件密度严格为正、每个自由原边都更新及乘积 Haar 的逐坐标常数性得到。条件边界任取时，密度与乘积 Haar 比的平凡上下界在同一有限格一致，保证下式的逆在正谱上存在，不把此界带入尺度比较。

取 \(X=A_I,B_I\) 或 \(B_{{\rm col},I}\)，有
\[
 \begin{split}
 \langle f,X f\rangle
      &\ge \frac{c_*^2 G_*^2 e^{-2g_1 d}}
                 {\langle g,X^{-1}g\rangle},\\
 \langle f,X f\rangle
      &\ge \frac{G_*^2}{t}
             \big(c_* e^{-g_1d}-\|e^{-tX}g\|\big)_+^2,
                                    \qquad t>0 .                 \tag{647}
 \end{split}
\]
首式用 Cauchy。后式先减去 \(\langle h,e^{-tX}g\rangle\)，再对 \(I-e^{-tX}\) 用 Cauchy，利用 \(I-e^{-tX}\preceq tX\)、\(\|h\|\le G_*\)、\(\|g\|\le1\)。实际需检验的衰减只有一根有界带词。
\[
 \begin{split}
     \|e^{-tX}g\|^2
        &=\langle G_d,e^{-2tX}G_d\rangle-E\,G_d\,\Theta G_d,\\
     \langle g,X^{-1}g\rangle
        &=\int_0^\infty
                \big(\langle G_d,e^{-sX}G_d\rangle-E\,G_d\,\Theta G_d\big)\,ds .
 \end{split}                                                       \tag{648}
\]
因为镜像项就是 \(\|P_IG_d\|^2\)。这两式均使用同一真实平衡圆及上述更新，保留所有真空项的正确消去。并且由 (634) 在正谱上取逆，
\[
   \langle g,B_{{\rm col},I}^{-1}g\rangle
           \asymp \|g\|^2+\langle g,A_I^{-1}g\rangle .
\]
例如在固定 \(R,d\) 能核得 (648) 第一行在 \(t=t_*/a^2\) 时不超过 \(c_*^2 e^{-2g_1 d}/4\)，则 (647) 给
\[
            \langle f,X f\rangle
             \ge \frac{c_*^2 e^{-2g_1d}}{4t_*}\,a^2 M_f .
\]
这个检验不需要计算 \(f\) 的导数。固定 \(R\) 的费用仍须控制 \(t_*\)。即使对每个固定 \(R\) 都能验证，也不自动给 \(R\) 一致的 (P5)。反过来，任一沿细化在此规格下局部能量趋零的前缀，会迫使 (648) 的第一行对每个这样的 \(t_*\) 都保留至少 \(c_*^2e^{-2g_1d}-o_R(1)\)。

## 3　必须出现的正低谱与有限传播

取 \(p\) 种不共面颜色在 \(I\) 中更新，\(P=I_{\rm op}-B_{{\rm col},I}/p\)。给定外弧后，\(P\) 是正自伴 Markov 算子。令 \(m\ge1\) 使 \(f\) 的边支撑沿共面邻接扩张 \(m-1\) 次仍与 \(G_d\) 的支撑不交。对普通时间空距 \(D>0\) 可取 \(m=D/a-O(1)\)。更新一色时只有直接碰当前读数的原边要更新，其条件分布只读邻面。因而每步支撑至多扩张一格，且未碰远带前
\(\langle P v,G_d\rangle=\langle v,G_d\rangle\)。这也对 \(P_I G_d\) 成立，后者本来被 \(P\) 固定。故对任意次数至多 \(m\)、\(Q(1)=1\) 的多项式有
\[
                           \langle h,Q(P)g\rangle=M .
\]
对 \(0<\eta<1\)，取 \(Q(x)=T_m(2x/(1-\eta)-1)/T_m(2/(1-\eta)-1)\)。在 \([0,1-\eta]\) 它的模至多 \(\operatorname{sech}(2m\operatorname{artanh}\sqrt\eta)\)，其余部分至多一。记 \(L_\eta=\mathbf1_{(0,p\eta)}(B_{{\rm col},I})\)，则
\[
 \boxed{\quad
    \|L_\eta h\|\,\|L_\eta g\|
       \ge G_*\Big(c_*e^{-g_1 d}
               -\operatorname{sech}(2m\operatorname{artanh}\sqrt\eta)\Big).
 \quad}                                                           \tag{649}
\]
\(h,g\) 与零谱正交，所以只需要**正**低谱。用到了 [FOLDED](../innovations64/FOLDED.md) 的有限传播多项式方法，此处更新的是同一普通原作用下弧内的真实分色单边热浴，观测是正窗给出的带词和指定后验。

固定一个有正物理厚度的短前缀，让 \(d\to\infty\)，取 \(b=6+d\) 并让 \(R\) 足够大，使 (629) 的几何满足。此时 \(ma=d-O(1)\)。取 \(\eta=(a\lambda/2)^2,\ \lambda>g_1\)，先在每盒细化。对充分大的 \(d\)，(649) 右端至少 \(\tfrac12 c_* G_* e^{-g_1 d}\)。因此一个正窗强制这个有界带词在单位色更新的 \(a^2\) 级正低谱内有非零权。若沿指定提取能排除该权，便可排除该窗。只能从低谱权反推局部更新的慢障碍，不能从快谱尾界 (640)、(641) 排除这一障碍。
