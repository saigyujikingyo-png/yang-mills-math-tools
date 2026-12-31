# 让动量偏置也趋于零

[SH11d–e](../physical-shape127/README.md) 给固定偏置下截断指数矩的正余量。这里在无斜率负性假设的原峰、两个横整数同时为零以后，用相近的分母与圆盘内的精确距离给出**随偏置变化的速率**。还允许窗口和模数同时变化。先在纯概率上证明。

## 1　分母靠近上端时的圆盘距离

沿 [S15](Angular.md) 的设定，把可用最简分母上端改成 \(\lfloor A T\rfloor\)，固定 \(1\le A\le 2\)。实际由 [S8](Seams.md) 可用 \(A=1+\epsilon\)，适当减小 \(\epsilon\)。取
\[
    P=2\pi k/T,\qquad P_H=\min(|P|,H),\qquad
    0<\gamma\le1,\quad H\le T,\quad
    \Lambda=\gamma H\exp[-\pi/(2A\gamma)] .
\]
当 \(\gamma H\) 足够大时，对一切 \(1\le Q\le T/H\) 及 \(r\bmod Q\) 都有
\[
 \boxed{\qquad
       E_\nu[{\bf1}_{k\equiv r\ (Q)}\cosh(\gamma P_H)]
                      \ge c\, e^{c\Lambda}/Q.
        \qquad}                                                  \tag{S31}
\]
常数只依赖 S15 的 \(\sigma\)，不随偏置、\(Q,H\) 变化。此处只用零能量频率。分母上端取 \(T\) 时令 \(A=1\)。

条件化到一余类，概率至少 \(1/(2Q)\)。在 \(p\) 为 \(Q\) 倍数且 \(Q<p\le AT\) 时，条件律的特征函数 \(E e^{isP}\) 在 \(s=T/p\) 上模至多 \(2Qe^{-\sigma T}\)，同 S16。若条件律的 \(\tau=P_{\rm cond}\{|P|\ge H\}\ge e^{-\gamma H/2}\)，则条件期望至少 \(e^{\gamma H/2}/2\)，够用。否则暂删该尾，得到有限和
\[
     F(s)=E_{\rm cond}[{\bf1}_{|P|<H}e^{isP}],
       \qquad \|F\|_{|\Im s|<\gamma}
                   \le 2 E_{\rm cond}\cosh(\gamma P_H).
\]
原点至少 \(1/2\)，节点上模至多 \(e^{-b\gamma H}\)，取 \(0<b<\min(1/2,\sigma/2)\) 并增大 \(\gamma H\) 即可。取 \(N=\lfloor a\gamma H\rfloor\)，\(a\le1/32\)。从 \(Q\lfloor AT/Q\rfloor\) 开始，递减步长
\(Q\lfloor\gamma T/(8NQ)\rfloor\)，取 \(N\) 个节点的分母。因 \(NQ\le\gamma T/32,\ Q\le\gamma T/8\)，各 \(p_i\ge(A-\gamma/4)T>Q\)。故 \(s_i=T/p_i\) 满足
\[
        1/A\le s_i\le1/A+\gamma/3,\qquad
        |s_i-s_j|\ge\gamma |i-j|/(64N).
\]
把条带按 \(z=\tanh(\pi s/(4\gamma))\) 送到圆盘，记节点为 \(z_i\)。用 \(D_j(z)=(z-z_j)/(1-z_j z)\)。关键是保留分母
\[
   |D_j(z_i)|=\tanh\!\left(\frac{\pi|s_i-s_j|}{4\gamma}\right)
                     \ge \tanh(\pi/256)\, |i-j|/N.               \tag{S32}
\]
因 \(\tanh\) 在正轴凹。若先丢掉分母，只用欧氏距离，会多付随 \(\gamma\downarrow0\) 发散的费用。

将 \(F\) 换到圆盘后仍记为 \(F\)，令
\[
      G(z)=\sum_{i=1}^N F(z_i)
                  \prod_{j\ne i}\frac{D_j(z)}{D_j(z_i)} .
\]
由 \(|D_j|\le1\)、S32 和 \((i-1)!(N-i)!\) 分母，\(\|G\|\le C^N e^{-b\gamma H}\) 且 \(C\) 绝对。减小 \(a\) 令 \(a\log C<b/2\)，有 \(\|G\|\le1/8\)。对 \((F-G)/\prod_j D_j\) 用最大模，圆周半径先固定再趋一。于是
\[
   1/2\le \|G\|+(\|F\|+\|G\|)\prod_j z_j .
\]
因 \(-\log \tanh u=\log[(1+e^{-2u})/(1-e^{-2u})]\ge2 e^{-2u}\)，得
\[
   -\sum_j\log z_j
         \ge 2 e^{-\pi/6}N e^{-\pi/(2A\gamma)}
         \ge c\Lambda.
\]
乘回条件质量得 S31。条带内的函数只来自截过整数的有限概率和。没有对未截的场或真格平移假定复缝解析性。

## 2　原峰本身和局部负带

取 \(\mathcal B_0=\{-2DT\le\mu\le-dT/2,\ l=0\}\) 为 [S21](Angular.md) 固定带。在 \(x=1\) 对 S21 用的 \(\nu\) 应用 S31 并撤筛，得
\[
 E_{p_1}[{\bf1}_{\mathcal B_0,\ k\equiv r\ (Q)}
                       \cosh(\gamma P_H)]
                    \ge \frac{c_m}{T Q}e^{c_m\Lambda}.           \tag{S33}
\]
特别，取 \(H=T^{1-\beta},\ \gamma=\pi/(2A\alpha\log T)\)，固定 \(\alpha>0,\ \beta\ge0,\ \alpha+\beta<1\)。则每个 \(Q\le T^\beta\) 的每个余类，上式左边对数至少为
\[
                  c_{m,\alpha}\,T^{1-\beta-\alpha}/\log T .
\]
动量截在 \(H\) 以内，故这个偏置读数不受单个无穷大整数的振幅支配。若能从同一原场推出这样的对数对所有下穿候选为 \(o(T^{1-\beta-\alpha}/\log T)\)，即可排除所用反设。此处没有获得这条反向估计。

再用 [S22–26](Windows.md) 的局部窗。取同一 \(\nu\) 及泄漏常数 \(\kappa>0\)，取 \(0<\gamma\le1,\ \gamma<\kappa/2\)。带外费用至多 \(e^{-(\kappa-\gamma)H}\)，因读数有上限 \(e^{\gamma H}\)。设
\(\mathcal B_z=\{|\mu-z|\le H,\ l=0,\ k\equiv r\ (Q)\}\)。
乘回 \(m_H\ge T^{-3}/2\)，取 \(H\ge C_m\log T\)，得
\[
 \begin{aligned}
    E_{p_x}[{\bf1}_{\mathcal B_z}\cosh(\gamma P_H)]
        &\ge c_m T^{-3} e^{c_m\Lambda}/Q,\\
    \log E_{p_1}[{\bf1}_{\mathcal B_z}\cosh(\gamma P_H)]
        &\ge c_m\Lambda-TI_n(x)-\delta(H+C_m W)-O_m(\log T).
 \end{aligned}                                                    \tag{S34}
\]
第二行只用于 T1 左段的 \(x\)，第一行也适用于 S28 的选窗。

固定任意小 \(\gamma>0\)，令 \(H=c_0R\)。在充分慢的 \(R=\eta_n T\) 上，第二行的负项为 \(o(R)\)。也可随后固定足够小的 \(\eta=\eta(m,\gamma)>0\)，令 \(R=\eta T\)，负项至多 \(O_m(\eta^2 T)+o_n(T)\)，正项是 \(c_{m,\gamma}\eta T\)。因此这两种情形在深于 \(-B_nL-c_mR\) 的同一局部带内都有
\[
           E_{p_1}[{\bf1}_{\mathcal B_z}\cosh(\gamma P_H)]
                                         \ge e^{c_{m,\gamma}R}.
                                                                  \tag{S35}
\]
较大 \(\gamma\) 由单调性。若要 \(\gamma=\gamma_n\downarrow0\) 和 \(\eta_n\downarrow0\) 同用，S34 要求比较 \(\Lambda\) 与 \(R^2/T+\log T\)。没有假定任意给定的 \(\gamma_n\) 都能吸收慢子列的费用。

S35 给一个直接可查的尾概率版本。令 \(\gamma\) 先给定，S35 右侧的指数记为 \(bR\)。按 \(P_H\) 的单位区间分成至多 \(2+H\) 格。必有一格 \([h,h+1]\) 满足
\[
  p_1\{\mathcal B_z,\ h\le P_H\le h+1\}
         \ge e^{bR-\gamma(h+1)}/(2+H).
\]
于是充分晚时 \(bR/(2\gamma)\le h\le H\)，该段概率至少 \(e^{-\gamma h}\)。末格可含被截到上限的所有根。特别在固定 \(\eta(m,\gamma)\) 版本，有 \(|k|\ge c_{m,\gamma}T^2\)，并可把按实际物理动量阈值计的指数损失系数 \(\gamma\) 预先任取小。这比只说明按 \(T\) 计的损失系数可任取小多一步。它排除在所有这些深负带上有统一严格正斜率的纯指数动量尾上端，例如对一切 \(h\in[c_{m,\gamma}R,H]\) 有 \(p_1\{\mathcal B_z,\ |P|\ge h\}\le e^{o(R)-2\gamma h}\)。尚无这种同史动力学界。
