# 从零总动量到任意窄的动量盒

取 [GOOD (725)](GOOD.md) 的同一选表和任意固定偶数 \(\ell\ge4\)，\(F={\bf1}_{(0,\lambda'\ell]}({\cal L})\)。原格联合动量按 \(2\pi n/R\) 编号，\(n\in(\mathbb Z/L\mathbb Z)^4\) 每个坐标取最短整代表。以下记 \(\Pi[n]=\Pi_{2\pi n/R}\)，其维数在复化后的空间计算。只在原四维平移上分解，原时间平移字符仍属 Euclidean 四维。以下结论并未断言 Minkowski 粒子有相应的色散式。

**结论。** 存在固定 \(c_0>0,\ c_\ell>0\)，对所有整数 \(1\le b_\alpha\le c_0R\) 同时有
\[
 \boxed{\quad
  \#\left\{n:\ |n_\alpha|< b_\alpha\ (1\le\alpha\le4),\
         \dim\Pi[n] F\ge c_\ell R^{4\ell-4}\right\}
                       \ge c_\ell\prod_{\alpha=1}^4 b_\alpha .
 \quad}                                                           \tag{771}
\]
\(b_\alpha=1\) 就是要求该坐标动量恰为零。若只计空间三维零位，让原时间轴 \(b_4=\lfloor c_0R\rfloor\)，得至少 \(c'_\ell R^{4\ell-3}\) 维。更一般，在指定的 \(d\) 个方向为零的扇区中，若**其余方向不受限**，维数下端为 \(c'_\ell R^{4\ell-d}\)。这里不排斥其余方向碰巧也为零。

## 1　精确 Fejér 权

令 \(B_*=\prod_\alpha b_\alpha\)，
\[
 \omega_n=\prod_\alpha (1-|n_\alpha|/b_\alpha)_+,\qquad
 K(z)=\sum_n\omega_n e^{2\pi i n z/R}
        =\prod_{\alpha=1}^4\frac1{b_\alpha}
           \left|\sum_{s=0}^{b_\alpha-1}
                          e^{2\pi i s z_\alpha/R}\right|^2 .
                                                                    \tag{772}
\]
这是原细格上非负的 Fourier 多项式，\(\sum_n\omega_n=B_*\)。对原格 \(a\) 足够小没有 Nyquist 重数。取
\(r_0=1/(1+K_0)\)，其中 \(K_0\) 为 (691) 的有限动量半径。选 \(c_0>0\) 足够小，在 \(|z|\le r_0\) 内每个几何和的模至少 \(b_\alpha/2\)，故 \(K(z)\ge B_*/256\)。

沿用 [ACTIVE (721)](ACTIVE.md) 的两次 Jensen。设 \(\mu_t(p)=\|\Pi_p H_t G\|^2\)。因 (772) 的实空间权非负，以它乘每个位移的 Jensen 下端，得
\[
 \begin{split}
 \sum_n \omega_n\|H_t\Pi[n]V\|_{\rm HS}^2
     &\ge \operatorname{avg}_{z\in\mathbb T_a}
                    K(z) (E H_tG\,\tau_z H_tG)^\ell\\
     &=\sum_n\omega_n \mu_t^{*\ell}(2\pi n/R)
       \ge c_\ell\, B_* R^{-4} e^{-2\lambda_{g_2}\ell t}.
 \end{split}                                                       \tag{773}
\]
最后一步先利用 \(\omega_n\ge0\) 及卷积各项非负，只留 \(|p|\le K_0\) 的输入频率。再回实空间，该截断的关联函数为实，在 \(|z|\le r_0\) 上至少为 \(\tfrac12 b_* e^{-2\lambda_{g_2} t}\)。其余 \(z\) 的贡献非负。没有将单个非零动量的复相位直接放进 Jensen。

## 2　每个频率的上端与坏列

对任一 \(n\)，有
\[
 \begin{split}
 \|\Pi[n]V\|_{\rm HS}^2&\le C_\ell R^{-4},\\
 \|\Pi[n]V_{\rm bad}\|_{\rm HS}^2
       &\le C_\ell R^{-4}\{\delta+(1+\log n_S)/n_S\},
                 \qquad n_S=\lfloor R/(8D_0)\rfloor .
 \end{split}                                                       \tag{774}
\]
确实把 [GOOD §2](GOOD.md) 中按 \(S\) 的平均换成
\(\operatorname{avg}_{z\in S}e^{-2\pi i n z/R}\tau_z\)，在 \(\Pi[n]\) 上仍为恒等。展开模平方后，取绝对值就与 (727) 的计算相同。省掉坏列限制便得第一行。\(V\) 的常数分量在 \(n=0\)，由 (704) 和子表缩放至多 \(C_\ell R^{-2\ell}=o(R^{-4})\)。由此 (773) 中可以先取一个足够大的固定 \(t\)，以 (774) 的第一行和 \(e^{-2\lambda'\ell t}\) 支付高动力学谱。再取小 \(\delta\)，最后取大物理盒，就有
\[
       \sum_n\omega_n\|F\Pi[n]V_{\rm good}\|_{\rm HS}^2
                          \ge c_\ell' B_* R^{-4}.                 \tag{775}
\]
各步骤均只收到 \(B_*\) 的相同倍率。故这些选择可对所有盒宽同时作出。

幅度大于 \(c_\ell'R^{-4}/2\) 的项至少有 \(c''_\ell B_*\) 个，因为 \(\omega_n\le1\) 且单项有 (774) 上端。由 [GOOD (728)](GOOD.md) 的普通 Gram 算子范数 \(C_\ell R^{-4\ell}\)，这些项分别给 (771)。特别当 \(b_\alpha=1\) 时 (775) 只有一项，直接给 (724)。也可按固定有限图角次数作 (732) 的截断，要求各单频上端而非零位时，先投到该频限制在单位网格上的字符，仍能使用同一估计。

## 3　单词和方向删除

对 \(\ell=1\) 不要求动量环绕零点。直接以 (691) 和 \(E\|\widehat g(p)\|^2\le C/R^4\) 得
\[
 \#\left\{p:\ |p|\le K_0,\quad
        \Pi_p\,{\bf1}_{(0,\lambda_{g_2}]}({\cal L})G\ne0\right\}
                                  \ge c R^4.                      \tag{776}
\]
单词有每轴的差，不能从 (776) 推出零动量下端。偶张量则由 (771) 给每个小动量盒的联合结论。若某个动量盒内允许每个字符任意删除 \(o(R^{4\ell-4})\) 维，或各字符共删除 \(o(B_* R^{4\ell-4})\) 维，则同一正低窗仍迫使总剩余维数为 \(\Omega_\ell(B_* R^{4\ell-4})\)。删除量按物理体积计，不包含随裸格距发散的额外项。
