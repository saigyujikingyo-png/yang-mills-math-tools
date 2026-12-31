# 多项式份数与固定两份的四维判据

2026-12-17。RT32–45。沿 [共同输入](../physical-stride168/INPUT.md)、[RT19–22](RETURN.md)。\(m\) 为格上辅助时长。\(k=1,2\)，\(N=n-k\ge1\)，\(\mathcal H=H^{(k)}\)，
\[
 p_f(m)=\langle f,(1-e^{-m\mathcal H}) f\rangle ,\quad
 Q_m(f)=\langle f,e^{-\mathcal H}R_m(\mathcal H) f\rangle ,\quad
 W_m=\sqrt m\,D e^{-\mathcal H}(1+m\mathcal H)^{-1} f .
\]
\(Q_m(f)\) 与 [DK16](../physical-dirac170/SHELL.md) 的回归残量不同。由 [SH37](../physical-shell169/DUAL.md) 和 [OD7–9](../physical-order166/README.md)，不带 \(\Omega\) 时
\[
 \tfrac12[p_f(m)-p_f(1)]\le Q_m(f)\le p_f(m),\quad
 \sqrt m\,\langle f,\delta W_m\rangle=Q_m(f),\quad
 m\|\delta W_m\|^2+\sum_{j=0}^d\|D^jW_m\|^2\le C_d Q_m(f).
 \tag{RT32}
\]
把两份被测场视为两个不连通分支，OD7–9 的球积局部导数和 Hessian 度数不变，即可用于 \(k=2\)。若 \(f\) 有界，\(\sqrt m\,\delta W_m=e^{-\mathcal H}(I-(1+m\mathcal H)^{-1})f\) 的逐场范数还至多 \(2\|f\|_\infty\)。

## 1　所有读数、所有时长共用的份数

有限格、\(\beta\) 充分大，若
\[
                          N\ge C\beta^2 V,                        \tag{RT33}
\]
则对固定中央色、任意前 \(k\) 份的 \(f\in L^2\)、所有 \(m\ge1\) 同时有
\[
 c Q_m(f)\ \le\ \langle f,(I-T_n^m)f\rangle\ \le\ C p_f(m).
 \tag{RT34}
\]
左端用 \(y_0=0,\ Y\le12k\beta V\)，故 RT17 对所有场成立，\(B=NV/256\)，\(\Omega\le C\)。按 RT19、30，
\(\mathcal G(W_m)/N\le C L^2\mathcal N(W_m)/N\)，RT21 的分母至多 \(C Q_m\)。右端用 [XC2](../physical-exchange170/SHELL.md)、[OD51–52](../physical-order166/README.md) 的热浴比较，或 [XC23](../physical-exchange170/DILUTE.md) 的上端证明，固定色也适用。

若每对独立均匀抽中央色，则无条件可将 RT34 中 \(Q_m(f)\) 换成 \(p_f(m)\)。若用固定中央色且 \(f\) 在各份分别全格平移不变，也可换成 \(p_f(m)\)。只需补 \(p_f(1)\)。事实上固定色一步压缩的损失至少
\[
 c\,{n-k\over k(n-1)}\sum_{\alpha\le k}\|(I-P_{C,\alpha})f\|^2 .
 \tag{RT35}
\]
固定匹配后，每个外配位置都可单独保留 \(I-[T_C]_1\) 的下端，其余因子以 \(I\) 放大。由交换对称、[DK34](../physical-dirac170/STEP.md) 和 \(J\) 差平方三角，\(I-[T_C]_1\succeq c(I-P_C)\)。再平均所选位置和匹配即得。四个颜色求和后按 DK34 的完整扫描比较，再用 \(1-\prod_\alpha e^{-x_\alpha}\le\sum_\alpha(1-e^{-x_\alpha})\)。平移不变版本在二次型中四项相等。没有对固定色任意高频给出这一加强。

## 2　原真号只需 \(O(V)\) 份

现在固定 [普通 S1](../physical-dirac170/AUDIT.md) 无界支和同一提取，原号 \(h=e_A\)，\(k=1,\ f=h\)，
\[
 p(m)=p_h(m),\qquad m_A=\min\{m\ge1:p(m)\ge1/4\}.
\]
沿用 [DK15](../physical-dirac170/SHELL.md)，\(p(1)=O(1/X)\)，
\(cXL^2\log X\le m_A\le e^{C\beta L^3}=e^{o(V)}\)。
则对 \(n\ge C V\) 的**固定色**原重配核及独立随机色版本，
\[
 \boxed{\quad
 \mathcal D_{m_A}(Jh)\ge c,\qquad
        1-\Gamma_{m_A}^{(n)}\ge c .
 \quad}                                                           \tag{RT36}
\]
这里对 RT21 取 \(k=2,\ f=Jh\)。在两份辅助扩散下 \(p_f(m)=2p(m)\)，\(\|f\|_\infty\le\sqrt2\)。[SH6](../physical-shell169/DUAL.md) 的逐对符号核算只读头两份的首末号，适用于同一 \(T_n^m\)。于是后一条由前一条得到。单份的 \(\mathcal D_{m_A}(h(U_1))\ge c\) 也成立。式中 \(n\) 在每个有限格上预选，直到第 \(m_A\) 步都不补抽。

**取截断的理由。** 在 \(k\le2\) 份测量上，令 \(\tau(U)\in[0,1]\) 光滑、支撑在 RT17 内，且在 \(1-\tau\) 和 \(D\tau\) 的联合支撑上总概率至多 \(\epsilon\)。设 \(\tau\) 的前 \(d\) 阶缩放导数的逐场总欧氏范数有固定上端，\(\Omega\le C\) 在 \(\tau\) 支撑成立，\(N\ge L^2\)。用 \(W=\tau W_m\)，令
\[
 q=\tau\,\delta W_m,\qquad b=-D\tau\cdot W_m.
\]
由 RT32、Cauchy，\(\sqrt m\,E|b|\le C\sqrt{m\epsilon}\) 对有界 \(f\) 成立，\(\sqrt m\|(1-\tau)\delta W_m\|_1\le C\epsilon\)，并有
\[
 m E\Omega|q|^2+\mathcal N(W)+\mathcal G(W)/N\le C.
 \tag{RT37}
\]
这里及下文 \(\|f\|_\infty\le2\)。RT22 允许把 \(b\) 只按一范处理。取 \(y_0=0\)，使 \(\tau\) 在 \(Y\le A V\) 为一，在 \(Y\ge 2 A V\) 为零，过渡宽度为 \(A V\)。[SH34](../physical-shell169/SHELL.md) 即 [U72](../physical-uniform147/README.md) 的无源版给
\(E e^{Y/2}\le C^{6kV}\)，故 \(A\) 取大后 \(\epsilon\le e^{-cV}\)。在过渡区 \(\|D Y\|\le C\sqrt V\)，\(j\ge2\) 时 \(|D^jY|\le C_j\sqrt V\)，因为非零分量只来自固定邻域。故导数条件成立。\(N\ge C V\) 则支撑内 \(s^2/B\le C\)。\(m=m_A\) 时 \(m\epsilon=o(1)\)，由 RT32、37、22 得 RT36。此项**不依赖**压强渐近展开。

## 3　若用既有作用均值上端，可减到 \(o(V)\)

以下一项另以 [DA1](../physical-audit149/README.md) 在无源普通圆上的逐裸斜率为输入。设
\[
 \lambda_\beta=(1+\log\beta)^{C_{\rm DA}}/\beta^2,\qquad
 y_0=kV(9/2+c_{\rm vac}/\beta).
\]
在同史限序中 \(L\gg\beta^j\) 对每个固定 \(j\) 成立。保持格数不变，以 \(t\) 为 \(\beta S\) 的倾斜参数，\(|t|\le1/4\)，则
\[
 \log E e^{t(Y-y_0)}
 \le C V(t^2+\lambda_\beta |t|),\qquad
 \Pr(|Y-y_0|\ge r)\le 2e^{-c r^2/V}
       \quad(CV\lambda_\beta\le r\le c_0 V).
 \tag{RT38}
\]
确实第一式的左边对 \(t\) 的导数为 \(kV\beta A_L(\beta(1-t))-y_0\)，由 DA1 至多按绝对值 \(CV(|t|+\lambda_\beta)\) 收取，积分后选 \(t=\pm c r/V\)。没有给指定裸点比热求导加上端。

令 \(r=A[V\lambda_\beta+\sqrt{V\log(e m_A)}]\)，固定 \(A\) 充分大。取 \(\tau=1\) 在 \(|s|\le r\)，\(\tau=0\) 在 \(|s|\ge 2r\)。则 \(\epsilon\le C(e m_A)^{-3}\)，导数条件同上。因 \(r=o(V)\)，RT17 在支撑内成立。只需
\[
 N\ge C\left(L^2+V\lambda_\beta^2+\log(e m_A)\right)                \tag{RT39}
\]
即可使 \(s^2/B\) 有界。故 RT36 仍成立。特别由 DK15，充分晚时右端至多固定常数倍
\[
                  V(1+\log\beta)^{2C_{\rm DA}}/\beta^4=o(V).
 \tag{RT40}
\]
若只使用 [U2](../physical-uniform147/README.md)，同法可换成 \(C_\eta V/\beta^{5/2-\eta}\)，\(\eta>0\) 任意预定小量。以上都是充分份数。当真实 \(m_A\) 较小时仍可取 [XC25](../physical-exchange170/DILUTE.md) 的 \(2m_A+2\)，对应每对独立随机色。RT36–40 不把改后的 \(T_n\) 等同于 \(n=2\)。

## 4　固定两份、预定整色、真 \(m_A\) 的读数

这里始终 \(n=2,k=N=1\)。令 \(f=h=e_A\)，\(v=Jh\)，\(m=m_A\)。保持 RT38 的输入和中心，取固定小 \(\alpha>0\) 使 \(|s|\le2\alpha V\) 满足 RT17，包括 [RT19 后](RETURN.md) 缩小的 \(a_0\)。令 \(\tau=1\) 在 \(|s|\le\alpha V\)，\(\tau=0\) 在 \(|s|\ge2\alpha V\)。按 RT38，截断的 \(\epsilon\le e^{-c_\alpha V}\)。用 \(W=\tau W_m\) 和下列两张**单份**表
\[
 \begin{split}
 E_{\rm loc}&=\sum_{j=0}^d E_\rho e^{C_*s^2/M_0}|D^j W|^2,\\
 E_{\rm sp}&= E_\rho e^{C_*s^2/M_0}
       \sum_{\theta\ne0}\frac{|\widehat {a(W)}(\theta)|^2}
                                   {4\sum_\nu \sin^2(\theta_\nu/2)}.
 \end{split}                                                       \tag{RT41}
\]
只有第一份的原四维真律、\(H_0\) 和格动量。不测角向谱、双份壳或补空间的投影。零格动量已通过时间边的整体换元补回，费用体现在总作用量的指数权上。特征未归一的常数 \(C_*\) 只需固定充分大，不把它解释为最优指数。

令 \(R>0\) 为任意固定数。把 \(\delta W\) 分成
\(q={\bf1}_{|s|\le R\sqrt V}\,\tau\delta W_m\) 及其余 \(b\)。因为 \(\sqrt m\,\|\delta W_m\|_\infty\le2\)，RT22 及 RT32 直接给
\[
 \boxed{\quad
 1-\Gamma_m\ \ge\ c\mathcal D_m(Jh)\
 \ge\ c'\,\frac{[\,Q_m(h)-C\Pr(|s|>R\sqrt V)-o(1)\,]_+^2}
                    {e^{C R^2}+E_{\rm loc}+E_{\rm sp}} .
 \quad}                                                           \tag{RT42}
\]
这里 \(Q_m(h)\ge1/8-o(1)\)。\(o(1)\) 来自 \(\epsilon+\sqrt{m\epsilon}\)，沿原 DK15 足够。也可直接用 RT21 得
\[
 1-\Gamma_m\ge c\,
 \left[\, E_{\rm loc}+E_{\rm sp}
             +m E_\rho e^{C_*s^2/M_0}|\delta W|^2\,\right]^{-1}.
 \tag{RT43}
\]
如果另给中心 \(y_0'\) 与原 \(y_0\) 相差 \(o(V)\)，RT42–43 对新中心逐字成立。允许选择**同一格上确定的**中位数或均值。该情形用固定 \(\alpha V/2\) 的尾即可。若不采用 DA1，U2 的主项也足以得到此固定比例尾。以上给出可直接证伪的必要条件。若 \(1-\Gamma_{m_A}\to0\)，则对每个这样的中心，要么任一固定 \(R\) 的尾都不能压到足够小，要么在尾有足够小的子列上 RT41 之和必须无界并趋于无穷。没有从 \(s=o(V)\) 推出 \(s=O(\sqrt V)\)，也没有给出这张加权表的原史上端。

**只看同边迹也可以。** 令 \(t_x=\sum_{x(i)=x} D_i W_i\)。对任一确定的单位复相位 \(\gamma_x\)，
\[
 E e^{C s^2/M_0}\Big|\sum_x\gamma_x(a_x-t_x)\Big|^2
 \le C'\mathcal N(W) .                                           \tag{RT44}
\]
这里左端的指数常数选取 RT20 证明实际所需的一档，右端 \(C_*\) 再略大，RT17 随之固定。把相位乘入 \(W_i\)，对 \(e^{C s^2/(2M_0)}(\gamma_{x(i)}W_i)_i\) 用 OD7。附加导数由 \(|s|\|D Y\|/M_0\le C'|s|/\sqrt{M_0}\) 支付，再将固定幂吸收到稍大的指数。用 RT26 的非零频求和，得到
\[
 E_{\rm sp}(a;\ C)\le C'[\,\mathcal N(W)+E_{\rm sp}(t;\ C_*)\,].  \tag{RT45}
\]
因此 RT42 或 RT43 的非零格动量表分别可由同边球 Laplace 的迹替换。\(W\) 含截断时应对 \(\tau\) 也求导。这个替换不需要 \(m_A\le V\)。与 [DK19](../physical-dirac170/SHELL.md) 的角向表各有适用范围。这里付了较强的总能量权，未要求其余非固定角向根快混合。
