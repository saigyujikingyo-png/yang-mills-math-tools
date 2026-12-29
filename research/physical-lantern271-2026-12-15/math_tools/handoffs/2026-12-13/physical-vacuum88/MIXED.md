# 原混合表的四点修正与移动相

这一页在原混合表上给出门槛，不要求事先确认某一个相有纵向原子。记 \(6<N\le10\)，\(f_N=2\,\mathrm B(6,N-6)/(1920\pi^2)\)，并置
\[
 b_\xi(R)=\beta_\xi([0,R^{-2}]),\qquad
 b(R)=\int b_\xi(R)d\mu,\qquad
 b_2(R)=\int b_\xi(R)^2d\mu,\qquad
 b_{\max}(R)=\sup_\xi b_\xi(R).
\]
\(F_{\xi,N}\) 是该相的静止自旋二量，\(F_N\) 是混合的同一量。注意 \(b_2\) 是相内平方再平均，可以从原混合四点上取得。本页采用的假设只有混合 \(b(R)\) 在所取列上满足 [LOGPLANE (L1)](LOGPLANE.md)。例如实际未选相纵向权有任意正的对数幂慢尾时即适用。在此条件下
\[
 \boxed{\begin{aligned}
  \liminf_R\frac{\int b_\xi(R)F_{\xi,N}(R)\,d\mu}{b(R)}
      &\ge f_N,\\
  \liminf_R F_N(R)\,\frac{b_2(R)}{b(R)^2}
      &\ge f_N,\\
  \liminf_R F_N(R)\,\frac{b_{\max}(R)}{b(R)}
      &\ge f_N .
 \end{aligned}}                                                   \tag{Y1}
\]
特别对 \(N=8\)，常数为 \(1/(40320\pi^2)\)。若
\(b_2(R)\le C b(R)^2\)，
则 \(\liminf F_N(R)\ge f_N/C\)。即使没有这项上界，只要 \(b\) 满足所述条件，仍有 \(F_N(R)\gtrsim b(R)\)。当所有支撑相均无纵向原子时，还必须有
\[
                             F_N(R)/b(R)\longrightarrow\infty .
 \tag{Y2}
\]
因而若混合读数 \(F_N(R)/b(R)\) 在某列有界，且该列满足所述纵向变化条件，就存在真正的支撑相有纵向原子。更精确地
\[
              \max_\xi c_\xi\ \ge\
                    f_N\limsup_R b(R)/F_N(R).
 \tag{Y3}
\]
这里可能是零测相。这个结论没有把该相宣称为混合真空中的独立粒子。

## 一　哪些量随相连续

由 [Completed.depends 与 at_boundary](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Extension.lean#L50-L75)，固定应力 Wightman 测试的两点随相连续，且混合量按相积分。由 (B3) 可在 \(p\cdot n\) 离零和 \(|\mathbf p|\) 位于固定正环的区域恢复 \(d\beta_\xi\) 的任一紧光滑测试。具体取固定非负空间窗 \(\chi(\mathbf p)\)，支撑于 \(1<|\mathbf p|<2,\ p_3<0\)，再除以
\(\int\chi(\mathbf p)d\lambda_s(p)>0\)
和 \((p\cdot n)^4\)，乘所需的 \(\varphi(s)\)。在所用紧质量段附近均可光滑延拓为紧支撑四动量测试。下端包括 \(s=0\)。由 (B5) 与紧光滑逼近可得正测度对紧连续测试的连续性。故固定 \(R\) 的 \(b_\xi(R)\) 上半连续，\(c_\xi=\inf_R b_\xi(R)\) 也上半连续。相空间紧性和单调性给
\[
                        b_{\max}(R)\downarrow\max_\xi c_\xi .
\]
例如若左端的极限大于右端，取中间值，所有相应的上水平闭集非空、递减，紧性使交集非空，矛盾。自旋二在严格正质量窗内同样由曲率的静止投影恢复，故 \(F_{\xi,N}\) 可测。由共同的 (B5) 与 \(N>6\)，每个固定 \(R\) 的各量均有限。

## 二　为何可以在每个半径重新衡量各相

在指定列上定义概率
\[
                         d\pi_R(\xi)=b_\xi(R)\,d\mu(\xi)/b(R).
\]
对任意固定 \(\varepsilon>0\)，有
\[
            \pi_R\{F_{\xi,N}(R)<f_N-\varepsilon\}\longrightarrow0 .
 \tag{Y4}
\]
证明的关键是 [LOGPLANE](LOGPLANE.md) 与 [TANGENT](TANGENT.md) 允许沿半径列更换相。这里只对量词作如下说明。固定的原场分量、有限阶 Wightman 半范数、原 Ward 和谱锥、(B5)、(T2) 均逐相一致。原相唯一真空只在每个半径的该相使用。若改成 \(\xi_j,R_j\)，上述证明仍先在每个自己的 Hilbert 空间中取向量，随后使用这些空间的 Hilbert 超积。得到的低段一粒子 Gram、真实双旋度的壳极限和正负频支撑只依赖沿该列的 (L1) 与 \(\sup F_{\xi_j,N}(R_j)<\infty\)。并未在极限空间再使用唯一真空，也没有将 \(\xi_j\) 的 Wightman 场直接当成某一固定相。因此若这两个列条件满足，仍有
\[
                  \liminf_j F_{\xi_j,N}(R_j)\ge f_N .           \tag{Y5}
\]

若 (Y4) 失败，存在固定 \(a>0\)，在某子列上坏集的 \(\pi_R\) 质量至少 \(a\)。先删去 \(b_\xi(R)<(a/4)b(R)\) 的点，损失至多 \(a/4\)。对 \(0<\delta<1\) 有
\[
 \mathbb E_{\pi_R}\big[b_\xi(R^\delta)/b_\xi(R)\big]
                         \le b(R^\delta)/b(R).
\]
对每个 \(\delta=2^{-j},\,j\ge1\) 固定足够大的界 \(C_j\)，使在充分晚的半径上超过 \(C_j\) 的概率不大于 \(a2^{-j}/8\)。这由 (L1) 和 Markov 得到。又对 \(\theta\uparrow1\) 有
\[
 \lim_{\theta\uparrow1}\limsup_R\mathbb E_{\pi_R}
     \left[\frac{b_\xi(R^\theta)-b_\xi(R^{1/\theta})}{b_\xi(R)}\right]=0 .
\]
可选 \(\theta_j\uparrow1\)，使第 \(j\) 个差商超过 \(2^{-j}\) 的概率在充分晚时不大于 \(a2^{-j}/8\)。在第 \(k\) 步取足够晚的坏半径使以上前 \(k\) 个条件都适用，删去例外后仍可选到坏相 \(\xi_k\)。沿该列，\(b_{\xi_k}(R_k)\) 下界来自混合 \(b\)，上界由 (B5) 给出。由单调性，计数多个幂窗确保完整的 (L1)。于是 (Y5) 与坏相选择矛盾。这也说明不能简单对每个固定相应用极限后偷换成 \(\pi_R\) 极限。

设 \(G_R=\{\xi:F_{\xi,N}(R)\ge f_N-\varepsilon\}\)。由 (Y4)，\(\int_{G_R} b_\xi(R)d\mu=(1-o(1))b(R)\)。一方面
\[
             \int b_\xi F_{\xi,N}d\mu
                  \ge(f_N-\varepsilon)(1-o(1))b(R),
\]
另一方面 Cauchy–Schwarz 给
\(\mu(G_R)b_2(R)\ge(1-o(1))b(R)^2\)。
与 \(F_N(R)\ge(f_N-\varepsilon)\mu(G_R)\) 合并，令 \(\varepsilon\downarrow0\) 得 (Y1)。最后一行也可由 \(b_2(R)\le b_{\max}(R)b(R)\) 得到。再用第一节的紧性即得 (Y2)、(Y3)。

## 三　无需选择相的四点读法

固定一个 \(R\)。取非负光滑函数 \(\varphi_j(s)\) 由上逼近 \(\mathbf1_{[0,R^{-2}]}\) 在非负半轴的限制，窗均在固定紧集。用第一节的正环，选真实或复的 Schwartz 测试 \(f_j\)，使
\[
       \|T_{nn}(f_j)\Omega_\xi\|^2
                            =\int\varphi_j(s)d\beta_\xi(s).
\]
可将 \(\varphi_j\) 和 \(\chi\) 都取为光滑平方后再开根，四动量测试只在未来壳附近规定。负频延拓可使实空间测试为实。记 \(D_j=T_{nn}(f_j)^\dagger T_{nn}(f_j)\)。相内对四维平移作归一体积均值，谱定理使所有非零四动量消失，零动量只留本相真空。因此
\[
       b_2(R)=
        \lim_{j\to\infty}\lim_{L\to\infty}\frac1{(2L)^4}
          \int_{[-L,L]^4}
              \omega_{\rm mix}\bigl(D_j\,\alpha_x(D_j)\bigr)\,d^4x .
 \tag{Y6}
\]
先对固定 \(j\) 过 \(L\) 极限。相积分可用逐相一致的固定四点范数支配，再以 (B5) 过窗极限。若要求紧支撑测试，先固定 \(j,L\) 以光滑紧截断逼近 \(f_j\) 即可。这是同一原混合边界表上的读法，没有要求在有限格距上直接制备某个字符。最后才作 \(R\to\infty\) 和 (Y1) 的比较。

## 四　其它原标签的混合修正

将 \(b_\xi(R)\) 换为 [LABELS (G2)](LABELS.md) 中同一个真实标签的 \(\beta_{Y,\xi}([0,R^{-2}])\)，其余 \(F_N\) 均不变。若混合的这个 \(b\) 满足 (L1)，则 (Y1) 的常数可以换为 [POLAR (G4)](POLAR.md) 中的 \(r_j f_N\)。对于 \(j\ge2\) 可换成任意大的固定常数。理由是 (G2) 的正环恢复和共同多项式界给同一上半连续性与可测性，(G4) 的静止旋转比较在每个固定有限等级都有与相无关的常数。其余分块与有序矩只用这些共同界，所以仍适用于移动的相。用同一概率 \(\pi_R\) 重复 (Y4) 即可。特别当 \(j\ge2\) 时，\(F_N(R)/b(R)\to\infty\) 于该列成立，因 \(b_{\max}\) 有共同上界。此处只需标签极化版本，不对移动相调用 (J3) 中依赖单相波函数的 Taylor 系数。
