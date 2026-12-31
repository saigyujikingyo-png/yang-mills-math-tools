# 允许盒外的转动任意，检验单盒实际承担的墙费用

接 [IA1–13](Arcs.md)、[IS1–17](Score.md) 的原史和记号。这一版本对给定的 \(g\) 除总能量外不设支撑条件。令 \(\mathcal A_R[F]\) 表 [WA1](Wall.md) 中只取至少一个切向端点属于 \(F\) 的项目。\(F\) 中带层号。取 \(0<\alpha<1/4\) 固定，\(\mathscr F_\alpha\) 为任一改层上任意位置的半边长 \(\lceil L^\alpha\rceil\) 方盒。对任意固定 \(p,\epsilon>0\)，存在 \(c,\eta>0\) 使
\[
 \boxed{\quad
 \nu\{ E\le c/\ell,\quad
                     \max_{F\in\mathscr F_\alpha}\mathcal A_R[F]\ge\epsilon L\}
                   \le C k^{-\eta} .
 \quad}                                                           \tag{IL1}
\]
这里 \(\nu=|u(q)v(S_gq)|\,dq\,d\Lambda_c(g)\)，两端为任意固定正热窗单位列。没有要求候选清单信息小、轴独立、盒外恒等或下端不参与控制。按任一固定个数的盒取并仍有同一结论，改动可以同时分布在许多层。若控制能吸收绝大部分实际长条费用到这些盒中，合 WA3 即可得 WI3。更一般地，固定 \(B\) 和比例 \(\eta_0>0\)，在至多 \(B\) 只盒的并能承担 \(\ge\eta_0\mathcal A_R\) 的配对上，\(E\le c_{p,\alpha,B,\eta_0}/\ell\) 给 WI3，不要求其余部分总角平方小。

## 1　取一只对数截断

用 [RB9](../physical-fourpath286/Interpolation.md) 在原下端同时对所有 \(E\le c/\ell\) 取 \(r=\ell\)。给定 \(0<\gamma<1/8\)，先将 \(c\) 依 \(\gamma\) 缩小，得到
\[
 \mu_{\rm all}=\rho\sum_{i,\text{各层}}4\theta_i^2\mathbf1_{\theta_i>\gamma}
                    \le C_p\beta E e^{-6\ell}=o(1),
 \quad
 \rho\sum_{i,\text{各层}}\theta_i^2\le C_p\beta E .                 \tag{IL2}
\]
失效概率在 IA2 下任意高幂可付。给定控制及 \(g\)，若 IL1 有多个成功盒只选首个。记其中心为 \(o\)，半边长 \(w=\lceil L^\alpha\rceil\)。使用 IA3 中的 \(Q\)，同心半边长 \(4n\)，\(n=\lceil L^{1/4}\rceil\)，\(D\) 为不超过 \(\min(n,R)\) 的最大二幂。此次不要求外环为空。在 \(Q\) 上
\[
 \rho m/D^2\le C_p(\gamma^2+\mu_{\rm all}+E\ell).
\]
若 \(D\asymp n\)，则逐点用 \(\theta^2\le\gamma^2+h^2\)，若 \(D\asymp R\) 则用 IL2。面数上端仍为 \(O(L)\)。

选
\[
 \chi(i)=\left[\frac{\log(n/\max(1,|i-o|_\infty))}
                     {\log(n/(2w))}\right]_0^1 .
\]
于是 \(0\le\chi\le1\)，半径 \(2w\) 内等于一，半径 \(n\) 后为零，且
\[
   \sum_{e=ih}|\chi_i-\chi_h|^2\le\frac{C_\alpha}{\log L},
   \qquad
   \rho(1+\log D)\sum_e|\chi_i-\chi_h|^2\le C_\alpha .             \tag{IL3}
\]
直接按每圈 \(O(r)\) 条边及对数的一步差 \(\le 1/r\) 求和即可。\(A=\operatorname{pr}_\gamma(\operatorname{Im}g)\)，实际转动和 IA4 完全保留。式 IS1–2 中把接缝速度改为 \(\chi A\)。这是用于测试导数的速度，原配对仍按整个 \(g\) 连接。

## 2　固定所有外部转动后的逐式核验

IA3 检查的是 \(Q\) 内及其邻域的两端真实补齐。IA4–13 在 \(Q\) 上只用共同的两端过去墙、未来切向键和实际 \(G_r\)，不使用外环条件。把 \(\chi\) 插到角场时，所有出现的 \(\partial\chi\) 误差作如下修改。

1. **IS3–9。** 每个被搬运的角模 \(\le\gamma\)，每档法向点数 \(O(s^2)\)。故所有由切向 \(\nabla\chi\) 产生的额外项，在 IS3 第二三行的总平方和里至多 \(C_\alpha\gamma^2\)，由 IL3 直接得到。IS8 的同项在每个二幂档的弧权 \(\int \sum_{l\in P_u} du/(s u)\) 至多常数，故也至多 \(C_\alpha\gamma^2\)。接缝混合面一阶和二阶的梯度判据换为
\(\rho\|\partial_V(\chi A)\|_2^2\le C(\rho E+\rho\gamma^2\|\nabla\chi\|_2^2)\)。法向差没有新的切向项。于是 IS9 仍成立，常数可依赖 \(\alpha\)。
2. **IS11–12。** 先对未乘截断的 \(X\) 使用 IS11，其后由 \(|B_i-1|\le2\) 和 IL3 支付切向 \(\nabla\chi\)，IS12 保留。特别
\[
 \rho\int_*\sum_{e=ih}
             |\operatorname{Im}B_h|^2 |(\partial_Y X)_e|^2
                                             \le C_p b_* .         \tag{IL4}
\]
3. **IS13。** 把 \(\chi\) 换到第一个梯度时，\(\nabla\chi\) 乘 \(X_h\) 的项用 Cauchy、IA5 及 IL3，费用 \(C_{p,\alpha}\gamma\)。\(\nabla\chi\) 乘 \(\operatorname{Im}B_h\) 的项用 IL4 和 IL3，费用 \(C_{p,\alpha}\sqrt{b_*}\)。接着对 \(P=\chi\operatorname{Im}B\) 与 \(\chi A_r\) 用 IA8 取差，同样付 \(C_p\sqrt{b_*}\)，不使用 \(\chi A_r=A_r\)。剩下的量为
\[
 \begin{aligned}
 \rho r^{-2}\langle\chi A_r,A_r-X_r\rangle
 &=\rho r^{-2}\sum_i\chi_i|A_r(i)-X_r(i)|^2
             +\rho\langle\partial_Y(\chi X),\partial_Y X\rangle\\
 &=K_{\chi,r}
             +\rho\sum_{e=ih}(\chi_i-\chi_h)
                         \langle Y_eX_h,(\partial_Y X)_e\rangle ,
 \\
 K_{\chi,r}&=\rho r^{-2}\sum_i\chi_i|A_r(i)-X_r(i)|^2+
                  \rho\sum_{e=ih}\chi_i|(\partial_Y X)_e|^2 .
 \end{aligned}
\]
最后一项积分后按 IA9 及 IL3 付 \(C_{p,\alpha}\gamma\)。于是
\[
        \rho(S_1'(0)-S_0'(0))=2\int_*K_{\chi,r}
                               +O_{p,\alpha}(\sqrt{b_0}).         \tag{IL5}
\]
这里没有 \(D/n\) 损失。IS15–17 的 Jacobian 与条件浓缩计算不变。

## 3　接长条

取 \(s\le\min(w,D)/32\) 的档。\(q\le20s\)，长条任一端在 \(F\) 内时整条切向直段都在半径 \(2w\) 内，故 IS14 只须把 \(K_r\) 改成 \(K_{\chi,r}\)。对 \(s>w/32\) 的档，按两端角和及各端固定平移的点数，
\[
 \frac{\beta}{L s^2}
   E_{r,q}\sum_{\text{触及 }F}|\delta^q G_r|^2
              \le Cs^{-2}(\rho w^2\gamma^2+\mu_{\rm all}).
\]
二幂求和后至多 \(C_p(\gamma^2+\mu_{\rm all})\)。若 \(D<w\)，还须支付 \(s>D/32\) 的档，这时 \(D\asymp R\)，由 IL2 付 \(C_p E\ell\)。得
\[
       \mathcal A_R[F]/L\le C_p\left(\int_*K_{\chi,r}
                              +\gamma^2+\mu_{\rm all}+E\ell\right).
\]
按 IS17 先定导数门槛，再选小 \(\gamma,c\)，两端覆盖与 IA2 即得 IL1。选择 \(F\) 可读 WA1 所需的过去墙而且不改动它。将 \(F\) 的检验写进构词时，仍只用 WA3，实际补齐场及导数检验不读入词。

## 4　用角平方的实测量扩大半径

给定 \(1/4\le\alpha<\alpha'<1/2\) 两个固定数，在已校正的全表上另要求
\[
               \rho\,m_{\rm all}\le c_0 L^{1-2\alpha'} .           \tag{IL6}
\]
则 IL1 的 \(F\) 半径仍可取 \(\lceil L^\alpha\rceil\)，\(c_0\) 和 \(c\) 依门槛取得充分小。确实选 \(n=\lceil L^{\alpha'}\rceil\)，\(D\) 为不超过 \(\min(R,\sqrt L/n)\) 的最大二幂。于是 \(n^2D^2\le L\)，
\[
     \rho m_{\rm all}/D^2\le C_p E\ell+C c_0 .
\]
IL3 右侧的常数允许依赖 \(\alpha'-\alpha\)，因为对数过渡段仍有固定比例的长度。法向截断和所有 \(s>D/32\) 的整档都可由上式支付。弧积分、Jacobian 及余下的低档判据不变。

**不用空环，也不用幂次间隔。** 另一种检验允许 \(n\ge1\) 任取，令 \(F\) 为同心半边 \(n\) 核心，\(Q\) 半边 \(4n\)。沿 \(E\le c/\ell\) 和 \(128\le D\le\min(n,R)\)，\(n^2D^2\le C_0'L\)，改查
\[
 \frac{\rho(1+\log D)}{n^2}\sum_{i\in Q}\theta_i^2
             +\frac{\rho m_{\rm all}}{D^2}\le c_0 .              \tag{IL7}
\]
这里 \(F,n,D\) 仍可后选。用 IS1 的线性截断，过渡区 \(2n\) 至 \(3n\)。在任一 \(X_r\) 或搬运的 \(X_r\) 上，\(\rho\int_*\sum|\nabla\chi|^2|X_r|^2\le Cc_0\)，因 \(\|X_r\|_2^2\le m_Q\)。对法向点、档或弧步平均的版本，仍是每档至多常数质量。故 IS3、IS8、IS12 的所有切向截断新增平方和都至多 \(Cc_0\)。把 \(\chi\) 换到第一个梯度时，\(\nabla\chi\) 乘 \(\operatorname{Im}B\) 的部分分为 \(\operatorname{Im}G_r\) 和 \(\operatorname{Im}(B-G_r)\)。前者按 IL7，后者按 IA5 及 \(r/n\le D/n\)，由 Cauchy 共付 \(C_p(\sqrt{c_0}+D/n)\)。可取 \(D/n\le\lambda\) 充分小，这只是将已有 \(D\) 减少一只固定倍数，IL7 以原来的 \(c_0\) 预先乘足够小常数即可。其它边界项均少于 \(C_p\sqrt{c_0}\)。低档若触及 \(F\) 则整条都在半径 \(2n\) 内，高档直接按 IL7。若减小后的 \(D<4096\)，则全部费用 \(\le C\beta m_{\rm all}/D^2\)，这里放大固定常数，事件为空。这给出只用总角与局部角平方和的后选删失。例子是 \(n\asymp L^{1/4}\)，若局部角平方均值 \(\le c_0/(\rho\ell)\)，\(\rho m_{\rm all}\le c_0\sqrt L\)，就不需要空环。

## 5　未覆盖的形状

对全部 \(E\le c/\ell\) 只证明了 IL1 给定小常数和给定 \(\alpha\) 的删失。条件不足时，剩余分支须在每个这样的小盒中都没有达到门槛的墙费用，却有全体费用 \(>\epsilon L\)。在 \(E\ell\to0\) 的范围，若两端有不消失的质量，则在该质量上
\(\max_F\mathcal A_R[F]/L\to0\) 依有限测度概率成立。对固定小 \(c>0\)，不能把 IL1 当成已经对所有 \(\epsilon\downarrow0\) 同时成立。这里利用的是 \(|Q|D^2=O(L)\) 的真面价上端，尚无将它无损延伸到 \(\asymp L^2\) 个面的论证。若只有 \(E=o(1)\)，IL2 的大角尾也未自动满足。
