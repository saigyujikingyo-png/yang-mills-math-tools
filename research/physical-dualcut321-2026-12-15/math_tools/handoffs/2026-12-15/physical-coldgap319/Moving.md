# 平台与偏移窗中的整数谱计数

接 [中央窗 Z1–5](../physical-peaklaw318/Central.md) 的相同条件及记号，并用 [E1](../physical-plateau313/Exponential.md)。

## 4　移动窗直到谱顶附近

再用 [#302 L5–8](../physical-peakturn302/Negative.md) 的非零斜率证明。其 L5–7 对 \(s>0\) 不变，因消零因子 \(1-\cos(\beta s)\) 同样严格正。故 \(s>0,b_j=0\) 时该芽也必仿射。L8 在两个慢时长给出计数
\((|J_s|+o(1))e^{S(A-x_ns)}\)。当 \(A_*-x_*s>0\) 时仍与相邻时长注入矛盾，若小于零则正整数计数本身不可能。因此零曲率只可能发生在 \(s=A_*/x_*\)。

给定 \(\delta>0\)，在 Z5 及竖段证明中把每条根减去 \((A_n(x)/x-\delta)z\)。实频段 Z2 未变，所有可能的零曲率芽现在斜率均严格正。对一切 \(u\le(A_n(x)/x-\delta)S\)，用核 \(K(\mu-u)\) 积分，移路后多出的模因子为
\(\exp[y(u-S(A_n(x)/x-\delta))]\le1\)。得到
\[
 \left|\sum_i e^{x\mu_i} K(\mu_i-u)-h_n K(-u)\right|
                         \le C_\delta e^{SA}/\sqrt S.              \tag{Z6}
\]
在原 \(S=T,x=1\) 处，先以 E1 取至多 \(\lfloor h_n\rfloor\) 份指数窄全零核心。\(K\) 和 \(K'\) 有界，该批根对 Z6 左端和式的贡献为 \(h_nK(-u)+O(h_ne^{-cT})\)。保留正核在单位窗的下端得
\[
 \sup_{u\le(a-\delta)T}
         \rho_T\{|\mu-u|\le1\}\le C_{m,\delta}/\sqrt T.           \tag{Z7}
\]
若 \(a-q\) 有固定正下端，整个谱顶也在此范围内，因 \(A_n(T)\le qT+\Delta/T\)。只限制 \(q/a<1\) 有固定余量就够，不需 \(q/a<1/2\)。若 \(q/a\to1\)，Z7 只覆盖离边缘固定线性距离的区域。对每条反例列都能按上法取得带固定常数的子列，故 Z1 和 Z7 的最终常数可统一。Z6 中的核半径可以依赖所取首簇子列。
