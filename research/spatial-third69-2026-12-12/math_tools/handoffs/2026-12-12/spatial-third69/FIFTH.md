# 五次项的涨落和六次项的极限

写 \(V_j\) 为真实面作用在常值背景的 \(j\) 次齐次项，按 [LOCAL](LOCAL.md) 取 \(Z,Y\)。在试分布支撑上把非线性作用
\(-\sum_{j\ge3}\tau^{j-2} V_j(Z+\tau Y)\)
展开。在三次与四次齐次式进入 [WICK](../spatial-pressure68/WICK.md) 后，剩下的为
\[
 \begin{split}
  &\tau^3 B_5+\tau^4 B_6+\mathcal E,\\
 B_5&=-V_5(Z)-\partial_Y V_4(Z)-\tfrac12\partial_Y^2 V_3(Z),\\
 B_6&=-V_6(Z)-\partial_Y V_5(Z)-\tfrac12\partial_Y^2 V_4(Z)-V_3(Y).
 \end{split}                                                      \tag{11}
\]
\(\partial_Y\) 对物理边变量求导，方向 \(Y\) 固定。每一面在实李坐标上的固定阶导数有界，或直接在支撑的紧集上作有限 Taylor，故
\(E_\gamma[1_{\psi>0}|\mathcal E|]\le CN\tau^5=o(1)\)。由 [LOCAL (10)](LOCAL.md)，\(B_6/N\) 在二范数中趋于与固定形状、背景无关的常数。本页证明
\[
                     E |B_5|^2 \le CN\log^2(2m).                   \tag{12}
\]
因此 \(\tau^3 B_5\to0\) 于二范数，覆盖 \(m\tau\asymp1\) 的情形。

## 1　不收缩的部分

\(B_5\) 是由 \(Z^5,Z^3Y,ZY^2\) 三类项逐点相加，允许各因子有固定移位。一次正规项是平移不变线性泛函，因输入中没有零动量而消失。即使把 Gaussian 写在全边空间，常值输入也已先被投影掉。

记 \(K=RR^*\)，按 [OUTPUT (3)](../spatial-pressure68/OUTPUT.md) 有 \(\operatorname{Cov}Y\preceq C K\)。五次正规项的平方范数只需在张量对称化前估算。每个 \(Z\) 与自己的另一份配对，每个 \(Y\) 的两个输入按原次序与自己的另一份配对。于是平方上端分别为
\[
 C\sum_{x,x'} a_x\bar a_{x'}\,
       \prod_{\rm factors} K_{\rm factor}(x,x').
\]
其中 \(a_x\) 有界，\(K_{\rm factor}\) 是对应坐标的协方差，\(Y\) 的二次系数 Gram 等于其协方差的一半。保留移位和分量后取子矩阵合同，逐项积对半正定序单调，故可将每个 \(Y\) 的协方差换成同一坐标 \(C K\)。移位升到原盒的跨界取向是固定酉因子。每个核至多 \(C(1+\operatorname{dist}(x,x'))^{-2}\)，最少三份核，求和至多 \(CN\)。

## 2　一对收缩后的三次正规项

以下用 [LOCAL (8)–(9)](LOCAL.md)，略去不影响绝对值的相位。两个 \(Z\) 在同一顶点收缩给有界系数，剩余 \(Z^3\) 用三核可和，\(ZY\) 用两核的 \(O(N\log(2m))\) 平方上端即可。单个 \(Y\) 无内部收缩。一个 \(Z\) 与一个 \(Y\) 中的一腿收缩后，另一腿的系数 \(l(k)\) 满足
\[
 |l(k)|\le \frac C{\kappa_k}
         \frac1N\sum_q \kappa_q^{-2}\kappa_{k-q}^{-1}
                                     \le C'/\kappa_k .
\]
最后一步对两个因子用指数 \(3/2,3\) 的 Hölder。因此得到的一次场协方差在 Fourier 序上由 \(C\kappa^{-2}\) 的标量核支配。可以把所有剩余边场的协方差也按同一标量核支配，再用 §1 的两核或三核界。

若收缩的是两个 \(Y\) 之间的一对，剩余两腿系数 \(b(k,l)\) 满足
\[
 |b(k,l)|\le\frac C{\kappa_k\kappa_l}\frac1N
       \sum_q\frac{1}{\kappa_q^2\kappa_{k-q}\kappa_{l+q}}
              \le\frac{C'\log(2m)}{\kappa_k\kappa_l}.
\]
末步用 \(2/(ab)\le a^{-2}+b^{-2}\) 再对移位倒平方用 Cauchy。第三根 \(Z\) 的动量为 \(-k-l\)，因为本地张量在共同扭转下不变且已对全部位置求和。因此三次系数的平方和至多
\[
  C N\log^2(2m)\ \frac1{N^2}
         \sum_{k,l}\frac1{\kappa_k^2\kappa_l^2\kappa_{k+l}^2}
                                  \le C' N\log^2(2m)
\]
由归一 Young 即得。以上各类只有固定个求和次序，故得 (12)。
