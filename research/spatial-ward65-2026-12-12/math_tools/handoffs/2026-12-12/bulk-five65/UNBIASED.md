# 中间量的无偏修正须支付多少二矩

[THERMAL (557)](THERMAL.md) 的下界不限于正概率重生。以下只要求保住一张有限测试表的总相关。允许 \(Y\) 为任意实际粗化的离散或连续输出，含共享站点、标签、部分原边及附加消息。没有把实际粗场替换成同参数 Wilson 场。

## 1　可测试的方向及度量

取 (558) 的 \(N\asymp V/\tau_0^3\) 个方向，记 \(h=(h_1,\ldots,h_N)\)，可按 (562) 末段取规范不变版本。它们是实的有界原片函数，\(|h_i|\le2\)，\(E h_i=0\)。令 \(X'=X_{\tau\varepsilon}\) 用真实平稳片律 \(\mu\)，有
\[
    E_\mu e^{v\cdot h(X')}\le e^{2|v|^2},\qquad
       \sum_i E[h_i(X_0)h_i(X')]\ge N b_\tau,\qquad
             b_\tau=c_2 e^{-C_7\tau/\tau_0} .                     \tag{564}
\]
单独的 \(h_i\) 二矩下端来自真实时间半群。第一式则要求整张表的共同上端。这里两者都已在原 Wilson 律上证明。

给任意辅助联合律 \(\mathbb Q\)，只要求 \(X'\) 的边缘仍为 \(\mu\)。给定 \(Y\) 后产生任意随机向量 \(A\in\mathbb R^N\)，要求 \(A\perp X'\mid Y\)。允许共享的 \(Y\) 含连续信息，允许另有实权 \(W\) 直接读 \(X'\)、\(Y\)、\(A\) 或其他变量。只要求
\[
       E_{\mathbb Q}\big[W A\cdot h(X')\big]\ge N b_\tau/2.
\]
则
\[
 \boxed{\quad
  \big(1+I_{\mathbb Q}(Y;X')\big)
        \left(\frac1N\sum_{i=1}^N E_{\mathbb Q}|W A_i|^2\right)
        \ \ge\ c N b_\tau^2 .
 \quad}                                                            \tag{565}
\]
当 \(W=1\) 时，\(A_i\) 本身可为方向各异的有符号无偏估计。若每个方向单独调用核，只要共用同一 \(Y\)，可各自对种子取条件期望再合成向量，二矩只会减小。若 \(A=h(\widehat X)\) 是给定 \(Y\) 后独立解码的另一片，左侧二矩因子至多为 \(4 E_{\mathbb Q} W^2\)，即使 \(W\) 使用了远端原数据仍成立。若允许每个方向各取一个能直接读 \(X'\) 的任意修正，则需将该向量方向所携带的额外信息也计入。

**证明。** 取 \(u(A)=A/|A|\)，在零处取零。在 \(u\) 与 \(X'\) 的独立积律上，按 (564) 给定 \(u\) 后有
\(\Pr(|u\cdot h|>z)\le2e^{-z^2/8}\)，故
\[
          E_{\mathbb Q_u\otimes\mu}\exp\{(u\cdot h)^2/16\}\le3.
\]
对相对熵的变分下端及数据处理给
\[
           E_{\mathbb Q}(u\cdot h)^2
              \le16\{\log 3+I_{\mathbb Q}(u;X')\}
              \le16\{\log 3+I_{\mathbb Q}(Y;X')\}.
\]
将目标相关写成 \(E_{\mathbb Q}[W|A|(u\cdot h)]\) 用 Cauchy 即证。更一般，若 \(1<p\le2,\ q=p/(p-1)\)，利用 \(|u\cdot h|\le2\sqrt N\) 把 \(q\) 阶矩压至二阶，再用 Hölder 得
\[
       \big(1+I_{\mathbb Q}(Y;X')\big)
       \left(E_{\mathbb Q}\frac{|W A|^p}{N^{p/2}}\right)^{1/(p-1)}
                         \ge c_p N b_\tau^q .                     \tag{566}
\]
这些式子只用一侧方向的可读性。无需共同乘积先验或任意粗层上有相同的单步作用。

若要求的是原条件均值的无偏恢复，一项充分条件为
\(E_{\mathbb Q}[W A_i\mid X']=E[h_i(X_0)\mid X']\)。若只求近似，记两侧差为 \(r_i(X')\)。当
\[
          \left(N^{-1}\sum_i E_\mu|r_i|^2\right)^{1/2}
                                                \le b_\tau/4
\]
时，因 \(|h_i|\le2\)，仍达到 (565) 的相关要求。对正概率重生，真实与所造两片联合律的总变差至多 \(b_\tau/16\) 也足够，用单个函数 \(N^{-1}\sum_i h_i(x)h_i(x')\) 的模不超过四即可。

在 (563) 的 \(\tau=o(\beta^{3/2}\ell^{-6})\) 范围，选择该页的 \(\tau_0\)，则 (565) 右端至少 \(\varepsilon^{-3+o(1)}\)。若总可读信息仅为 \(\varepsilon^{-o(1)}\)，每方向平均二矩就不能也为 \(\varepsilon^{-o(1)}\)。逐层给出消息时可用链式法则
\[
      I(Y_1,\ldots,Y_r;X')=\sum_{j\le r} I(Y_j;X'\mid Y_{<j}).
\]
若使用独立于 \(X'\) 的公共种子 \(U\)，将它首先加入 \(Y\)，后续按给定 \(U\) 的条件信息计费。若另用一串乘法权 \(W=\prod_j W_j\)，且在逐次包含先前权的增加信息下有 \(E[W_j^2\mid\text{过去}]\le1+\delta_j\)，则 \(E W^2\le\exp(\sum_j\delta_j)\)。对有界解码表、总可读信息 \(\varepsilon^{-o(1)}\)，(565) 迫使 \(\sum_j\delta_j\ge(3-o(1))\log(1/\varepsilon)\)。这里用了条件二矩上端，仅有各权的边缘二矩时不能相乘。

## 2　要求所有两片统计均无偏时

再设 \(A=h(\widehat X)\) 的同一 \(\widehat X\) 满足 \(\widehat X\perp X'\mid Y\)，且对于所有有界可测 \(F\)
\[
      E_{\mathbb Q}[W F(\widehat X,X')]
                                 =E[F(X_0,X')].
\]
令 \(Y\) 只有 \(M\) 个可能值。允许 \(W\) 有符号、直接读取 \(X'\)。则
\[
 \boxed{\quad
          \log M+\log E_{\mathbb Q} W^2
                   \ge I_\infty(X_0;X')
                   \ge c(V/\tau_0^3)e^{-C\tau/\tau_0}.
 \quad}                                                            \tag{567}
\]
证明先令 \(p\) 为目标两片联合律，\(q\) 为 \((\widehat X,X')\) 的 \(\mathbb Q\) 边缘律。若二矩有限，\(dp/dq=E_{\mathbb Q}[W\mid\widehat X,X']\ge0\)。按 \(dp/dq\) 重新加权整个 \((\widehat X,X',Y)\) 联合律，记为 \(\tilde{\mathbb Q}\)。于是
\[
 \begin{split}
        I_p(\widehat X;X')
          &\le H_{\tilde{\mathbb Q}}(Y)
                         +I_{\tilde{\mathbb Q}}(\widehat X;X'\mid Y)\\
          &\le \log M+D(\tilde{\mathbb Q}\Vert\mathbb Q)
           =\log M+D(p\Vert q)\le\log M+\log E_{\mathbb Q}W^2 .
 \end{split}
\]
第二行先给定 \(Y\) 用 \(\mathbb Q\) 的条件积律作参考，最后用 Jensen 和条件平方收缩。(567) 采用对数基数，不能把这里的 \(\log M\) 一般地换成原 \(H_{\mathbb Q}(Y)\)，因为倾斜可能集中到先前的稀有标签。可数报告的平均熵形式可直接用 (565)。

这些限制来自在趋零物理时距上恢复一整张高频表。只需少量固定物理读数或 [COMPRESS (542)](COMPRESS.md) 的慢方向时，并无保留 (564) 相关的义务。本页不排除这类目标的有效中间修正。
