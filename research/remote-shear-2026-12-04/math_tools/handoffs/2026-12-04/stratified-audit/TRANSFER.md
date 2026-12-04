# 空间亏损在同一分母上夹住真时间亏损

取中心化的连续真空点剪切 \(O=T_{11}-T_{22}\)；沿 \(z=e_3\) 移动，固定 \(b>0\)。两端真实时间方向上的差给
\[
 F(t,z)=\sum_{j=0}^{2}(-1)^j {2\choose j}w(r(jb)),\qquad
 r(s)=\sqrt{(t+s)^2+z^2},\quad f(t)=F(t,0),\quad h=r(0)-t.
\]
横向两张量指标在 \(t,z\) 平面旋转下固定。对该正时距径向核，谱表示给出 \(w'\le0,\ w''\ge0\)。第 39 轮用点谱密度 \(EJ(E)\) 的 \(J\) 非负非减，又得 \(-w'(r)\le r w''(r)/3\)。原双端滤子保持时间方向。[点剪切的壳与曲率证明](../oblique-shear/POINT.md)

**较晚同点配对的上界。** 写 \(d(s)=r(0)+s-r(s)\)。导数 \(r'(s)\in[0,1]\)、\(r''(s)\ge0\)，故 \(d\) 凹且非减，\(d(0)=0\)。对 \(s>0\)，
\[
 \frac{w(r(s))-w(r(0)+s)}s
 =\frac{d(s)}s\int_0^1(-w')\big((1-u)r(s)+u(r(0)+s)\big)\,du .
\]
右端的两因子皆非负非增。取 \(s=b,2b\) 即得
\[
                         F(t,z)\le f(t+h).                          \tag{1}
\]
此式适用于所有 \(t,b>0\)、\(z\ge0\)。减凸的径向核已足够，低能谱权无需作估计。即使 \(w''\) 随能量谱剧烈变化，比较仍使用同一个 \(h\)。在仅给减凸径向核或第 39 轮的 \(EJ(E)\) 类时，此上端可逼近。取 \(d\mu_m(E)=E1_{E\ge m}\,dE\)，固定 \(t,b,z\)，当 \(m\to\infty\) 时两种二差都由相同的 \(w_m(r(0))\) 主导。

**同分母的下界。** 记 \(q=z^2/r(0)^2\)。在 \(q<3/4\)，
\[
 \partial_s^2 w(r(s))\ge
 \left(1-\frac{4z^2}{3r(s)^2}\right)w''(r(s))
 \ge (1-4q/3)w''(t+h+s).
\]
第二步用 \(r(s)\le t+h+s\)、\(w''\) 非增。对 \(s=s_1+s_2,\ 0\le s_1,s_2\le b\) 积分给
\[
           A f(t+h)\le F(t,z)\le f(t+h), \qquad A=1-4q/3.          \tag{2}
\]
在 \(EJ(E)\) 的较宽类别，核 \(w(r)=r^{-2}\) 在 \(b\downarrow0\) 使下端系数恰好达到。此标量核用来检查曲率条件的常数。实际 Ward 应力的物理输入另见上述壳证明。

将 \(D=f(t)>0,\ N=D-f(t+h)\) 及 \(S=D-\operatorname{Re}F(t,z)\) 代入，得
\[
        A N+(1-A)D\ \ge S\ge N,\qquad
        f(t+h)-\operatorname{Re}F(t,z)\in[0,(1-A)f(t+h)].           \tag{3}
\]
误差以晚端 \(f(t+h)\) 给定，可直接乘入齐次行。取 \(\eta\in(0,1)\)，当 \(A\eta D-\operatorname{Re}F\ge0\) 时已有 \(f(t+h)\le\eta D\)。固定 \(b,h\) 后，\(f\) 属同一正谱乘子 \((1-e^{-bE})^2\) 的 Laplace 变换，\(f(t+h)/f(t)\uparrow e^{-hm_*}\)，\(m_*\) 为该点剪切非真空谱底。单次测量只约束该时刻的真时间损失。若同一相在 \(t_j\to\infty\) 的子列通过，便有 \(m_*\ge-\log\eta/h\)。用 \(m_*\le m_2\) 和原项目的逐相 Ward 传递即得 \(\Delta_\xi\ge-\log\eta/(2h)\)。若 \(z\) 固定，\(h\sim z^2/(2t)\)，式 (3) 的归一误差至多 \(4z^2/[3(t^2+z^2)]\)，故乘 \(2t/z^2\) 后仍趋零。[剪切到全谱的传递](../../../../scalar/shear_gap_transfer.md)

**可在整格同点采样的检查。** 有 \(0<h<\ell\) 时取 \(\theta=h/\ell\)。\(f\) 递减、凸，故使用一对原时距及同一个滤宽就有
\[
 A f(t+\ell)\le F(t,z)\le(1-\theta)f(t)+\theta f(t+\ell).           \tag{4}
\]
若还用对数凸性，右端可改为 \(f(t)^{1-\theta}f(t+\ell)^\theta\)。线性版可在每条原链先形成带符号量。右不等式也给 \(N_\ell=[f(t)-f(t+\ell)]\le S/\theta\)。[两盒已有原矩的读取](MEASURE.md)

**归一误差与极限顺序。** 实际有限读者可带共同校准倍数 \(\lambda>0\)，令
\[
   \widetilde Q=A\eta\widetilde D-\operatorname{Re}\widetilde F,\quad
   Q=A\eta D-\operatorname{Re}F,\quad
   |\lambda\widetilde Q-Q|\le e_t D .
\]
给出的是一个对同一条线性组合的误差界；若只有逐原矩绝对误差，可用真实二差系数 \((1,-2,1)\) 逐项计费。所需的相对量是误差除以同一个 \(D\)，亦可用已经认证的 \(D\) 下端来计。由 \(\widetilde Q\ge0\) 及式 (2) 得
\[
          \frac{f(t+h)}{D}\le \eta+\frac{e_t}{A}.
\]
因此某无界子列上 \(\eta+\limsup e_t/A<1\) 已足够。先对每个固定的 \(t,z,b\) 检验原 Wilson 截面，走完固定物理周期细化、所选扩盒和真空匹配，再取 \(t_j\to\infty\)，可直接使用逐布局的齐次极限符号。若把空间尺寸和 \(t\) 同取，\(D\to0\) 令单纯绝对收敛失去约束。[原 Wilson 标签与两步提取](../../../../scalar/ward_diagonal_stencil.md) · [真实应力的两盒绕卷反例](MAXWELL.md)

若原表只能先匹配混合态，用同一个固定相分解 \(\nu(d\xi)\) 对式 (2) 的配对逐项线性平均。对 \(\bar f(t)\) 用相同 Laplace 商，得到混合正谱在 \(0<E<-\log\eta/h\) 没有权重。把固定正缓冲 \(t_0\) 与双端滤子吸收入各相正谱，置 \(x=e^{-\ell E}\)。若每个固定分离 Ward 词的相矩连续、混合给其相平均，且相测度满支撑，则对 \([0,1]\) 任意连续非负窗函数的谱积分仍连续。理由是各固定阶矩连续且总质量共界，故多项式一致逼近成立。混合积分为零的低能窗随之在每一相都为零，包括指定相。这一步传递精确的空窗。若先按 \(t\) 或测得的分层事件改变相权，或只有有限误差的低能权平均，则需另给选相匹配。两盒取得的 \(A\) 上事件是各自原场事件，其标签本身不能选择连续真空相。[构造的相平均与满支撑原条款](https://github.com/yang-mills-group/YM/blob/319ecd5274241200b27bb5b143a59133fd670ea6/submissions/openai-20261028/checks/AcceptanceSpec.lean#L55) · [固定分离词的相连续性及反例](../../../../scalar/phase_support.md)
