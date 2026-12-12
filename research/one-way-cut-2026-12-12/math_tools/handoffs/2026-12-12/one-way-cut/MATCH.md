# 对称删除计数的大压力区域

保留工具侧 [MATCH (33)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/f567c8e15846298d44bd451ec648a16f24fa8676/research/count-sewing-2026-12-12/math_tools/handoffs/2026-12-12/count-sewing/MATCH.md) 的两条真实时间臂、实际计数概率及倾斜。这里把 \(z<c^2\) 的充分范围扩大到 \(z<1/4\)，无需假定恰在平衡点。

## 一　原式及加强

每臂预置 m 个删除位置，计数先验为 \(a_k=a_{m-k}\)，\(c=a_0=a_m>0\)。给定原热能量时两次计数独立，设 \(T_k=2k/m-1\)，\(x=m(\lambda+aE)/2\)，a 为格距，\(E_*\) 取中心热分布。写
\[
 A(x)=\sum_k a_k e^{T_k x},\quad
 D=E_* A^2,\quad M=E_*\cosh^2 x,\quad
 4z=E_*(A')^2/D .
\]
其中 \(z=v+b^2\)，\(v\) 为两次后验计数比例的协方差，\(b=E[K/m]-1/2\)。两臂必须按相同终端条件独立。未配平时不能用 v 替代 z。原式
\(J=F(R)+F(R-2ma)-2F(R-ma)\)，
\(t=\tanh(J/4)\)，
\(M\ge M_*=(1-t)^{-1}\)。置 \(x_*=\operatorname{arcosh}\sqrt{M_*}\)，
\[
 G(x)=A(x)^2-A'(x)^2,\qquad W=4c^2(M_*-1).
\]
那么
\[
 \boxed{\quad
     \frac{W}{W+G(x_*)}\ \le\ 4\inf_\lambda z(\lambda)
     \ \le\ 4v(\lambda_0)
     \ \le\ 1-\frac1{A(x_*)^2}
     \ \le\ t .\quad}                                             \tag{18}
\]
\(\lambda_0\) 为真 \(b=0\) 处。左端至少为 \(4c^2t\)，中间计数不空时通常更强。

证明。由对称性
\[
 G(x)=\sum_{i,j}a_i a_j(1-T_iT_j)\cosh((T_i+T_j)x).
\]
系数非负，总和为一。\(A^2\) 亦有同类型的展开，系数换成 \(a_i a_j\)。当 \(|b'|\le2\)，函数 \(\cosh(b'x)\) 作为 \(y=\cosh^2 x\) 的函数凹。写成 \(\cosh(|b'|\operatorname{arcosh}(2y-1)/2)\)，因 \(0\le p\le1\) 时 \(\sinh(pz)/\sinh z\) 递减。故 \(E_*G\le G(\operatorname{arcosh}\sqrt M)\)。另一方面，所有非零双曲正弦项同号，\(E_*(A')^2\ge4c^2(M-1)\)。代入 \(4z=E_*(A')^2/(E_*(A')^2+E_*G)\)。凹函数 \(G(\operatorname{arcosh}\sqrt M)\) 在 \(M=1\) 取一，除以 \(M-1\) 后递减，故可以换成 \(M_*\)。

\(\log D\) 的 \(\lambda\) 导数为 \(2mb\)，端点均有正权，故 \(\lambda_0\) 唯一且最小化 D。取使 \(M=M_*\) 的 \(\lambda_*\)，有 \(D(\lambda_0)\le D(\lambda_*)\le A(x_*)^2\)。用 \(G\ge1\) 即得右端。最后 \(W+G(x_*)\le A(x_*)^2\le M_*\) 给出原 (33)。若仅端点与中间正中一项有权，且平衡后的中心热分布使 \(x=\pm x_*\) 等概，两次 Jensen 和导数下端同时取等。这可以用对称两点能量表构造，未要求 Wilson 作用取等。

## 二　接近小亲和度的反演

\(G\) 中 \(|T_i+T_j|=2\) 的系数正好为零，故每个固定 m 有
\(G(x_*)\le\cosh((2-2/m)x_*)\)。还可使 m 任意增长。令 \(d=|T_i+T_j|\)，则
\(0\le1-T_iT_j\le2-d\)。对 \(x>0\)，由 \(w e^{-wx}\le1/(ex)\) 得
\[
 G(x)\le 1+e^{2x}/(2ex).
\]
因此对 \(c\ge c_0>0\)，(18) 最左端在 \(J\to\infty\) 一致趋一。对给定先验它关于 J 严格递增，由零趋一。实测任一 \(U<1/4\) 若是同事件 z 的上端，即可反解
\[
           4c^2(M_*-1)(1-4U)\le 4U G(x_*) .                      \tag{19}
\]
没有按体积或 m 额外计费。举例 \(a_0=a_2=1/4,\ a_1=1/2\) 时，\(G=(1+\cosh x)/2\)，(18) 给
\(4z\ge(\sqrt{M_*}-1)/(\sqrt{M_*}+1)\)。
\(U=1/8\) 已超过旧的 \(c^2\)，仍然推出 \(M_*\le9,\ J\le 2\log17\)。这与 \(t=8/9\) 对应。

如果要把观测的上端直接换成反幂级的压力条件，仍须在真实长时、原空间及同一两臂的混合律上取得相应的 z 上端。小 J 时的通用最差斜率没有利用热谱更强的限制。
