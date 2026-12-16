# 比逆对数幂更强的传递

沿用 [SHORT (K1)、(K2)](SHORT.md)，令 \(x=\log R,\ b(x)=\beta([0,e^{-2x}])\)。本页逐相成立。若前提逐相一致，则结论也逐相一致。所有指数都是先固定再取 \(x\to\infty\)，\(\log\) 是自然对数。

## 一　由自旋二的上界推出纵向尾上界

若对某个 \(N\ge10,\ a>0,\ 0<\alpha<1\) 有
\[
             \limsup_{x\to\infty} x^{-\alpha}
                          \log F_N(e^x)\le-a,
\]
则
\[
 \boxed{\displaystyle
     \limsup_{x\to\infty} x^{-(1+\alpha)/2}
                 \log\big(H(e^x)+b(x)\big)
                          \le -\sqrt{\frac{a}{1+\alpha}} .}       \tag{K7}
\]
若只知道 \(F_N(e^x)\lesssim x^{-a}\)，则 [SHORT](SHORT.md) 中给定的某个固定有限 \(P\) 使
\[
 \boxed{\displaystyle
      H(e^x)+b(x)\ \le C\exp[-c x^\gamma],
           \qquad \gamma=\min(1/2,a/(2P)),\quad c>0 .}           \tag{K8}
\]
若 \(a>P\)，(K8) 中的 \(x^{1/2}\) 还可换为 \(\sqrt{x\log x}\)。例如静止剪切的临界对数矩
\(\int_{(0,1/2]}|\log s|^a s^{-3}d\sigma(s)<\infty\)
已足够给 (K8)。确实在 \(s\le e^{-x}\) 上用
\(R^6(1+R\sqrt s)^{-N}\le C_N s^{-3}\)，其余低端使用 \(R\sqrt s>e^{x/2}\)，高端用 (B5)。同样，将对数权换为 \(\exp[a|\log\sqrt s|^\alpha]\)，可由 \(s\le e^{-2(1-\epsilon)x}\) 和余段分开估计，令 \(\epsilon\downarrow0\)，得到 (K7) 的前提。

若 \(b(x)\le C e^{-c x^\gamma}\)，\(0<\gamma<1\)，则 \(c_{\rm pole}=\beta(\{0\})=0\)，且对每个 \(0<c'<c\)
\[
       \int_{(0,1/2]} \exp(c'|\log\sqrt s|^\gamma)
                           s^{-2}(d\sigma+d\rho)<\infty .
\]
在 \(|\log\sqrt s|\) 的整数带上求和即可。由 (B4) 在 \(s=e^{-2(x-\sqrt x)}\) 处分开，所保留的上界和对数首项也传给 \(H(e^x)\)。高段有 \(e^{-c_0 e^{\sqrt x}}\) 的小量，余下的指数核由 (B5) 控制。反向对 \(b(x)\) 的正下界也可用 (B4)。这些结论在零谱窗已经为空时仍成立。

## 二　证明及可变常数

先证 (K8)。在 (K2) 取 \(w=t x^{1-\gamma}\)，常数 \(t\) 充分大。则
\[
       C(x/w)^P\sqrt{F_N(e^x)}
                  \le C' t^{-P}x^{P\gamma-a/2}\le1/4 .
\]
有 \(x^\gamma-(x-2w)^\gamma\to 2\gamma t\)，且 \(w\ge t x^\gamma\)。取 \(c>0\) 足够小，使乘 \(e^{c x^\gamma}\) 后前一尺度的系数仍不超过 \(1/2\)，余项有界。由 \(b\) 在固定紧区间有界，迭代即得。若 \(a>P\)，改取 \(w=t\sqrt{x\log x}\)，则前系数的对数至多为
\(-(a-P)\log x/2+O(1)\)，
而
\(\sqrt{x\log x}-\sqrt{(x-2w)\log(x-2w)}\sim t\log x\)。
再选小 \(c>0\) 即可。

为保留 (K7) 的常数，先说明 (K2) 的轻微变式。对任何固定 \(0<\epsilon<1/4\)，可以用依赖 \(\epsilon\) 的 \(P_\epsilon,C_\epsilon\) 写成
\[
 b(x)\le C_\epsilon (x/w)^{P_\epsilon}\sqrt{F_N(e^x)}
      \big[b(x-(1+\epsilon)w)+e^{-(1-\epsilon)w}\big].          \tag{K9}
\]
只需在 [SHORT](SHORT.md) 中改用 \(\tau=\epsilon w/200\)，取 \(K_2>10000/\epsilon\)，并增大 \(C_0\)。此时平方协方差误差的开方为
\(e^{-w} Z^{10}=e^{-(1-\epsilon/20)w}\)，
近对同样，孤立项仍有 \(e^{-4w}\)。其余步骤仅使 \(\lambda=\kappa_\epsilon (w/x)^3\) 的常数改变。最后选 \(m>4+1/\epsilon\)，在
\(s>e^{-2(x-(1+\epsilon)w)}\)
上提取 \(e^{-(m-4)\epsilon w}\) 即得 (K9)。\(m\) 是纵向平滑权的可选阶数，未改变左端或静止剪切的 \(N\)。

令 \(\gamma=(1+\alpha)/2\)，取 \(w=t x^\gamma\)。将 (K9) 乘 \(e^{c x^\gamma}\)，则前尺度加权量的系数对数为至多
\[
      \left[-a/2+c(1+\epsilon)t\gamma+o(1)\right]x^\alpha.
\]
这里 \(\log x=o(x^\alpha)\)，且 \(2\gamma-1=\alpha\)。余项在 \(c<(1-\epsilon)t\) 时有界。所以只要
\[
               c^2<\frac{a(1-\epsilon)}{2(1+\epsilon)\gamma}
\]
就可选 \(t\) 满足两项要求。迭代后先容许 \(c\) 逼近该上端，再令 \(\epsilon\downarrow0\)。这给 (K7) 的常数。所有递归都在 \(x\) 上严格向下，步长最终至少为一。没有把 \(\epsilon\) 作为半径的函数。

## 三　可证伪的自旋二下界

由 (K7) 的逆否，若 \(1/2<\gamma<1\)，且
\[
          \limsup_{x\to\infty}
                  x^{-\gamma}\log H(e^x)\ \ge -c
                      \qquad (0\le c<\infty),
\]
则
\[
 \boxed{\displaystyle
          \limsup_{x\to\infty} x^{-(2\gamma-1)}
                     \log F_N(e^x) \ \ge\ -2\gamma c^2 .}        \tag{K10}
\]
若 \(H(e^x)\) 甚至不受任何 \(C e^{-c\sqrt{x}}\) 控制，则不可能有 \(F_N(e^x)=O(x^{-P})\)。这些是对实际同相读数的限制。它们不要求 \(H\) 单调或慢变，并且允许自旋二的正测度有离散部分。达到这些量级仍可能无共同正隙。
