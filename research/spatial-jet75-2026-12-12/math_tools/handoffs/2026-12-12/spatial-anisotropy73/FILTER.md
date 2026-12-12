# 读数精度的一个改进

[LOCAL (18)](LOCAL.md) 取极晚时间步以获得小到任意固定阶的截断余项。以下是只求至四阶的另一种确定性方法，能显式控制相关期望上的绝对误差。假设与 (19) 相同。用一枚基本面时令 \(p_*=2/3\)，用 [LARGE](../small-numeric73/LARGE.md) 中相应的绕轴词时令 \(p_*=0\)。局域两面词也取 \(p_*=2/3\)。一律以真空中心化、归一后的精确相关为准。

任取 \(\varepsilon>0\)，存在有限个与 \(\beta,L\) 无关的实系数和一组相距
\(k=\lfloor1/\kappa\rfloor\) 的采样时距，用每项绝对误差
\[
                      O(\beta^{-1-p_*-\varepsilon})                 \tag{33}
\]
即可将 \(L\delta_\gamma\) 算到误差 \(o(\alpha^4)\)。这里的系数可依赖慢算子 \(H\) 的有限段高能级。它们只是存在性对照，(18) 不需要这些谱值。

取 \(\Delta=2^{2/3}(e_T-e_0)>0\)，\(0<\sigma<\varepsilon/(2\Delta)\)，
\(n=\lceil\sigma\log\beta/\kappa\rceil\)。选 \(D>\Delta+(2+p_*)/\sigma\) 避开 \(H-E_0\) 的所有谱值。对慢隙的每个不同真值 \(\Delta<d<D\)，置
\[
                P(z)=\prod_{\Delta<d<D}
                 \left(\frac{z-e^{-d}}{e^{-\Delta}-e^{-d}}\right)^8
                      =\sum_{j=0}^J a_j z^j .
\]
乘积有限，因为慢算子有紧预解。定义
\(B_i=\sum_{j=0}^J a_j C_\gamma(n+(j+i)k)\), \(i=0,1\)。
真谱中同簇的另一个表示被原对称性消掉。对每个在乘积内的 \(d\)，对应真隙的 \(k\) 步特征值为 \(e^{-d}+O(\beta^{-1/3+o(1)})\)，由 (1126) 和取整误差给出。因此这些根上的 \(P\) 值为 \(O(\beta^{-8/3+o(1)})\)。其余高能在 \(n\) 步后贡献至多 \(O(\beta^{-\sigma D})\)，使用 (1126) 到 \(D\) 上方的第一个慢簇并用全部剩余权至多一。在 \(B_i\) 中，目标项为
\[
        p_\gamma P(e^{-k\delta_\gamma}) e^{-(n+ik)\delta_\gamma}
                              \ \ge\ \beta^{-p_*-\sigma\Delta-o(1)}.
\]
相对它，其余项至多
\(O(\beta^{p_*-8/3+o(1)}+\beta^{p_*-\sigma(D-\Delta)+o(1)})=o(\beta^{-1})\)。
(33) 的误差乘 \(\sum |a_j|\) 后也为该项的 \(o(\beta^{-1})\)。于是两个带误差的 \(\widehat B_i\) 均正，且
\[
       (L/k)\log(\widehat B_0/\widehat B_1)
                              =L\delta_\gamma+o(\alpha^4).           \tag{34}
\]
因为 \(L/k\asymp\beta^{-1/3}\)。同一批有限格权有界时，(24)、(28)、(32) 均保持。

这里的前提是每个所需相关已按指定精度取得，包括真空去均值和归一费用。式 (33) 不是蒙特卡罗链长度的推论。大 \(D\) 所需系数的大小也没有作数值优化。
