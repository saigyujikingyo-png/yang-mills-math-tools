# 真时长只须查格动量和流线频率都低的有限表

2026-12-17，ZR85–96。沿 [ZR1–5](CURRENT.md)、[ZR53–55](LIFT.md) 及 [ZR70–78](FREQUENCY.md)。本页的最后一个检验不测 \(\nu\)、作用指数矩、端点或任何路径的带内概率。沿确定性流的重新计时只用于构造对偶试验，原核仍是 (29) 两份固定整色，实际步数 \(m=m_A\)。

## 1　有限表

固定 \(0<\epsilon\le1\)。取 \(U\sim\rho,\ b=\sigma_A\) 的独立公平实符号。按原 \(m\) 算 \(W\) 和流线 \(X_t\)，仍令 \(a(t)=a(W)(X_t)\)，即每个 \(4^4\) 粗胞的 \(DY\) 与 \(W\) 收缩。改用参数
\[
 \lambda(t)=1+|a(t)|_{\ell^2},\quad
 B_\gamma^0=\int_0^1\lambda(t)\,dt,\quad
 u(t)=\int_0^t\lambda(v)\,dv/B_\gamma^0,\quad
 A(u)=B_\gamma^0\,a(t)/\lambda(t).
 \tag{ZR85}
\]
\(A\) 是胞向量，以下不表示硬号。对 \(A\) 作空间酉 Fourier，再取时间正弦，记
\(\mathfrak a_{\theta k}=\sqrt2\int_0^1\widehat A(\theta,u)\sin(\pi k u)\,du\)。定义两项非负读数
\[
 \begin{split}
 {\cal S}_{\epsilon}&=
 \sum_{\omega_\theta\le\epsilon^2}
    \left(\sum_{1\le k\le\epsilon\sqrt m}
       \frac{d_k |\mathfrak a_{\theta k}|}{\omega_\theta+d_k^2}\right)^2,\\
 {\cal J}_{\epsilon}&=
 \sum_{\omega_\theta\le\epsilon^2}
    \left(\sum_{1\le k\le\epsilon\sqrt m}
       \frac{\sqrt{\omega_\theta}|\mathfrak a_{\theta k}|}
            {\omega_\theta+d_k^2}\right)^2,
 \qquad d_k=k\pi/\sqrt m,\quad
 \omega_\theta=4\sum_\mu\sin^2(\theta_\mu/2).
 \end{split} \tag{ZR86}
\]
两和都含零格动量。该项在 \(\mathcal J_\epsilon\) 严格为零，在 \(\mathcal S_\epsilon\) 为 \((\sum_k\sqrt m|\mathfrak a_{0k}|/(\pi k))^2\)。取 \(\epsilon\sqrt m\ge 8\)。对原符号、原单份真律的**无条件平均**有
\[
 \boxed{\qquad
 1-\Gamma_{m_A}\ \ge\
 \frac{c\,\exp[-C(\epsilon^{-2}+E{\cal S}_\epsilon)]}
        {1+\epsilon^{-2}+E{\cal J}_\epsilon}
              - C e^{-cV}.
 \qquad} \tag{ZR87}
\]
\(c,C\) 不依赖 \(\epsilon\)。这里可以分别给零动量和非零动量指定不同的上端。亦可用更小的 [ZR74](FREQUENCY.md) 有信号集合上的分位数。准确地令
\(\delta=\mathbb P_*\{\mathcal S_\epsilon\le S,\ \mathcal J_\epsilon\le D\}\)。若 \(\delta>0\)，则
\[
 \boxed{\qquad
 1-\Gamma_{m_A}\ \ge\
   \frac{c\delta^2\,\exp[-C(S+\epsilon^{-2}/\delta)]}
        {1+\epsilon^{-2}+D}
    -Ce^{-cV}.
 \qquad} \tag{ZR88}
\]
特别，若在原史子列上 \(1-\Gamma_{m_A}\to0\)，对**每个**固定 \(\epsilon>0\) 都必须有
\[
      \mathcal S_\epsilon+\mathcal J_\epsilon
                \longrightarrow\infty\quad\text{依 }\mathbb P_*\text{ 概率}.
 \tag{ZR89}
\]
\(\mathbb P_*\) 由 \(I_\gamma^2\) 改权，密度有绝对上端，其定义不需要第二份场。原律平均版 ZR87 连此改权也不需要。这里没有给所列低频表断言统一上端。

## 2　先改参数，才可截掉高频

回忆 [ZR50](MARK.md) 的 \(\nu\ge1+|a|^2\)。记 \(T_\gamma=\int_0^1\nu(X_t)\,dt\)，则由 ZR5、51、74
\[
  1\le (B_\gamma^0)^2\le\int\lambda^2\le 2T_\gamma,\qquad
  \sup_u |A(u)|\le B_\gamma^0,\qquad E_* T_\gamma\le C .
 \tag{ZR90}
\]
给改参数的未知 \(P(u),F(u)\) 解
\[
 A(u)=P'(u)/\sqrt m+\nabla_{\rm lat}^* F(u).
\]
拉回 ZR53 用 \(p(t)=P(u(t)),\ J_t=u'(t)F(u(t))\)。所以
\[
 \int_0^1 |J_t|^2dt\le {2T_\gamma\over(B_\gamma^0)^2}
                                  \sup_u |F(u)|^2 .
 \tag{ZR91}
\]
这就是新参数的费用。若仅按 \(\nu\) 本身改时间，通常还要另控 \(\int\nu^2\)，本页用 \(\lambda^2\le 2\nu\)。

空间频率 \(\omega_\theta>\epsilon^2\) 上全部取 \(P=0,\ F=K_* A_{\rm high}\)。逐时 \(|F|\le B_\gamma^0/\epsilon\)。在 \(\omega_\theta\le\epsilon^2\) 上，将 \(A_{\rm low}\) 对 \(u\) 作周期二的奇延拓，取原函数 \(G(u)=\int_0^u A_{\rm low}(v)dv\)，为周期二的偶函数，Lipschitz 常数至多 \(B_\gamma^0\)。取 \(K=\lfloor\epsilon\sqrt m/2\rfloor\)，在周期二上用
\[
 h_K(v)=Z_K^{-1}\left(\frac{\sin(K\pi v/2)}{\sin(\pi v/2)}\right)^4,\qquad
 \int_{-1}^1 h_K\,dv=1,\qquad
 \int_{-1}^1 |v| h_K(v)\,dv\le C/K .
 \tag{ZR92}
\]
最后一式用 \(Z_K\ge c K^3\)，来自 \(|v|\le1/(2K)\)。分子商四次方按 \(C\min(K^4,|v|^{-4})\) 积分。核为非负偶三角多项式，最高频率 \(2K-2\)，因为平方的商为有限几何和模平方。卷积乘子模至多一。

对高时间频率部分（含平滑截频的过渡）取
\[
 P_{\rm fast}=\sqrt m\,(G-h_K*G),\qquad F_{\rm fast}=0,\qquad
       \sup_u |P_{\rm fast}|\le C B_\gamma^0/\epsilon .
 \tag{ZR93}
\]
它的导数除 \(\sqrt m\) 恰为 \(A_{\rm low}-h_K*A_{\rm low}\)。偶函数周期均值为零，故其 \([0,1]\) 时间均值为零。这里用的是整只胞向量的 Lipschitz 界。没有对各格动量分别付同一个 \(B_\gamma^0\)。

留下 \(h_K*A_{\rm low}\)，它是有限正弦和，频率与空间支持均在 ZR86。用 ZR77 给出的余弦 \(P_{\rm slow}\) 和正弦 \(F_{\rm slow}\)，按时间三角、空间 Parseval，
\[
 \sup_u |P_{\rm slow}|^2\le2\mathcal S_\epsilon,\qquad
 \sup_u |F_{\rm slow}|^2\le2\mathcal J_\epsilon .
 \tag{ZR94}
\]
最后只调 \(\widehat P(0)\) 的常项，使其为 \(\int_0^1 Y(X_{t(u)})du/\sqrt M-l\)。这使 ZR53 总量约束成立。可取最近的允许整数，使该常项绝对值不超过 \(1/2\)，例外集合的 \(\mathbb P_*\) 质量至多 \(Ce^{-cV}\)。事实上 \(Y\le12\beta V\)，而沿 ZR5 原律 \(Y>A_0 M/2\) 的平均时间长至多 \(Ce^{-cV}\)（[SH34](../physical-shell169/SHELL.md)，\(A_0\) 取够大）。改参数后在 \(dt\) 下只多乘 \(\lambda/B_\gamma^0\)，由 ZR90 的 Cauchy 仍为 \(Ce^{-c'V}\)。将这部分按 \(12\beta V\) 乘回，再按 Markov 和 \(\mathbb P_*\) 的有界密度即得。未用起点作用紧。

## 3　传回有信号的线

三组相加并用 ZR90–91、93–94，除上述极小例外外有
\[
 \sup_t|p(t)|^2\le C(T_\gamma/\epsilon^2+\mathcal S_\epsilon),
 \qquad
 \int |J_t|^2dt\le C T_\gamma(\epsilon^{-2}+\mathcal J_\epsilon).
 \tag{ZR95}
\]
这两个上端由构造得到。没有要求真实辅助扩散轨道满足类似上端。故 ZR75 在这些线上
\[
 C_\gamma\le C\,T_\gamma(1+\epsilon^{-2}+\mathcal J_\epsilon)
               \exp[C(T_\gamma/\epsilon^2+\mathcal S_\epsilon)] .
 \tag{ZR96}
\]
在 ZR88 的事件内删去 \(T_\gamma>4C/\delta\) 的部分，ZR90 使其质量至多 \(\delta/4\)。若极小例外也不超过 \(\delta/4\)，余下 \(\delta/2\) 质量直接代入 ZR76 即得 ZR88。否则 \(\delta\le C e^{-cV}\)，上式平凡。取 \(S=C'(1+E\mathcal S_\epsilon),\ D=C'(1+E\mathcal J_\epsilon)\)，由有界密度和 Markov 可让 \(\delta\ge1/2\)，即 ZR87。ZR89 直接由 ZR88 推出。

ZR87–89 检查的是**重计时后**的低频。若不改参数，单用时间二范去控制 \(G-h_K*G\) 只有 \(K^{-1/2}\) 的逐时上端，ZR93 便不能在 \(K\asymp\sqrt m\) 使用。ZR79–80 仍可检测允许高而极窄峰的轨道，不要求先满足 ZR95。两者可以择优。
