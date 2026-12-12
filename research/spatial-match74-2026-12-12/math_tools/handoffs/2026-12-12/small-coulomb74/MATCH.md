# 同一有限项的生成元与耦合约定

本页只比较 [FINITE (Q9)](FINITE.md) 中 \(c_Q+2A_K\) 和已发表一圈公式的数值。格和的证明及其误差没有使用这些文献的显示小数。外部常数按原表展示的十进数处理，比较本身不提供对原文未显示位的证明。

## 1　规范化

按 [van Baal 综述式 (9)](https://arxiv.org/pdf/hep-ph/0008206#page=10)，慢常值坐标取 \(C_i^a\) 乘 \({\rm i}\sigma_a/2\)，动能带 \(g^2/(1+\alpha_1 g^2)\)，非交换势的有序双轴和带 \((1/g^2+\alpha_2)/4\)。本轮取单位虚四元数，\(\beta=4/g_0^2,\ t=\beta^{-1/3}\)。由 [第 73 轮 BREAK (30)](../spatial-anisotropy73/BREAK.md) 的坐标，\(C_i=2t x_i\) 至共同符号，且 \(g_0^2=4t^3\)。所以
\[
 -\frac{g_0^2}{2}\Delta_C=tK,\qquad
 \frac1{4g_0^2}\sum_{ij}|C_i\times C_j|^2
      =2t\sum_{i<j}|x_i\times x_j|^2=t Q .
\]
在 \(t^4\) 读修正，分别是 \(-4\widetilde\alpha_1 K\) 和 \(4\widetilde\alpha_2 Q\)。这里先把共同的耦合对数提出，且已另计对易的两种四次势。根切片的慢坐标和背景场坐标可能相差伸缩，故不逐项等同两种约定的动能及曲率系数。一阶伸缩给 \(K,Q\) 的变化成 \((-2,4)\) 比例。压缩到 \(H=K+Q\) 的同一能级 \(E\) 时，\([K]_E=2E/3,\ [Q]_E=E/3\)，因此应比较
\[
             c_Q+2A_K
         \qquad\text{与}\qquad 4(\widetilde\alpha_2-2\widetilde\alpha_1).
                                                                    \tag{Q15}
\]
相应的对数系数同为 \(11/(3\pi^2)\)。

## 2　从 \(\overline{\rm MS}\) 换到 \({\rm MS}\)

[1989 年论文式 (13)–(16)](https://lorentz.leidenuniv.nl/research/vanbaal/DECEASED/HOME/JOUR/PLB224_397.pdf#page=5) 采用最小减除 \({\rm MS}\)。记
\[
   \ell_{\rm MS}=\frac{11}{12\pi^2}\log(\Lambda_L/\Lambda_{\rm MS}),
       \qquad \widetilde\alpha_i=\alpha_i+\ell_{\rm MS}.
\]
[Lüscher 和 Weisz 式 (1.2)、(2.1)–(2.3)](https://arxiv.org/pdf/hep-lat/9502001#page=4) 给 Wilson 裸耦合到 \(\overline{\rm MS}\) 的换算。以 \(\alpha=g^2/(4\pi)\) 写 \(s=1\) 的一次匹配系数为 \(d_1(1)=-\pi/(2N)+k_1 N\)，其中 \(k_1=2.135730074078457(2)\)。转为 \(1/g^2\) 后常数为 \(-d_1(1)/(4\pi)\)。从 \({\rm MS}\) 到 \(\overline{\rm MS}\) 多减 \(\log(4\pi)-\gamma_{\rm E}\)，即 \(\log(\Lambda_{\overline{\rm MS}}/\Lambda_{\rm MS})=(\log(4\pi)-\gamma_{\rm E})/2\)。故对 \(N=2\)，
\[
 \ell_{\rm MS}=\frac1{16}-\frac{k_1}{2\pi}
        +\frac{11}{24\pi^2}(\log(4\pi)-\gamma_{\rm E})
        \ \simeq\ -0.18667932424951 .                              \tag{Q16}
\]
老文献中 \(-0.1866792\) 的显示精度不足以比较末几位。

## 3　指数和小数的核查

[1989 年期刊版第 400 页表 1](https://lorentz.leidenuniv.nl/research/vanbaal/DECEASED/HOME/JOUR/PLB224_397.pdf#page=4) 把 \(\alpha_2\) 印成 \(7.5714590\times10^{-2}\)。这里采用 [2000 年综述式 (11)](https://arxiv.org/pdf/hep-ph/0008206#page=11) 的
\[
         \alpha_1=0.021810429,\qquad \alpha_2=0.0075714590 .
\]
若沿用期刊表的指数，(Q15) 右侧会多出 \(0.272572524\)。采用综述和 (Q16) 后，[certificate.py](certificate.py) 给出
\[
\begin{split}
  0.60251970099803
    &<4(\alpha_2-2\alpha_1-\ell_{\rm MS})<0.60251970099805,\\
  5.64887\cdot10^{-9}
    &<4(\alpha_2-2\alpha_1-\ell_{\rm MS})-(c_Q+2A_K)
                                     <5.65114\cdot10^{-9}.
\end{split}                                                        \tag{Q17}
\]
比较范围限于这些显示数。即使给两个 \(\alpha_i\) 各半个最末位，组合的余量为 \(4.2\cdot10^{-9}\)，仍略小于观察到的差。未据此判定误差应归到哪一份常数，也未用数值接近代替两个独立推导之间的解析恒等。

为说明 (Q17) 的有理复算，脚本按 (Q16) 给换算结果额外留 \(\pm10^{-15}\)，覆盖 \(k_1\) 的括号变化及 \(\pi\)、对数的有理取整。对 \(n=256\) 用
\[
 0<\gamma_{\rm E}-
 \left(\sum_{j=1}^n\frac1j-\log n-\frac1{2n}
              +\frac1{12n^2}-\frac1{120n^4}\right)<\frac1{252n^6}.
\]
这个余项界可直接验证。将 \(H_n-\log n-\gamma_{\rm E}\) 写成
\(\int_0^\infty e^{-nt}(1/t-1/(e^t-1))\,dt\)，两侧的相邻差相同且都趋零。对 \(t>0\) 有
\(0<1/(e^t-1)-1/t+1/2-t/12+t^3/720<t^5/30240\)。
分别把两个正差乘 \(t(e^t-1)\)。第一份从 7 次起，\(t^m/m!\) 的系数为
\((m-6)(m-5)(m-3)(m+8)/720\)。第二份从 9 次起，系数为
\((m-8)(m-7)(m-5)(m-3)(m^2+8m+36)/30240\)。各项均正，积分即得。
