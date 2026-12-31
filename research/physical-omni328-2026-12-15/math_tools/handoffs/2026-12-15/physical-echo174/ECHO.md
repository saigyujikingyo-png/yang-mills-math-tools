# 相对两块连续同号的原圆检验

2026-12-17，EC26–33。沿[工作圆 EC1–9](SETUP.md)和[切口 EC10–15](BRIDGE.md)，取 [EC16](PROPAGATION.md) 的固定几何。这里给出与 EC23 可分别使用的另一上端。只要原方盒内的联合频率，计算读数时不必对角化传递。

## 1　比较对象

允许任意指定一份忽略的对手名单 \({\cal H}\subset[M]\)，记 \(B=1+|{\cal H}|\)，取 \(J\subset J_0\setminus{\cal H}\)。用相对两组连续胞定义
\[
 \begin{aligned}
 C(J,{\cal H})&=X_c\Pr\{B_0\in J,\ B_{m/2}\in[M]\setminus{\cal H},
                                             \ B_{m/2}\ne B_0\}\\
 &=\sum_{j\in J,\ k\in[M]\setminus({\cal H}\cup\{j\})}
             \|H_j^N W_{g_*}H_k^N\|_{\mathrm{HS}}^2,\qquad
             g_*=1/2-s .
 \end{aligned}
 \tag{EC26}
\]
\(B_h=j\ge1\) 要求该处每个胞都报 \(j\)，所以两块各自一致，却彼此不同。两段空弧等长给出平方和。下文写 \(c_*=C(J,{\cal H})\le C\)，后一个常数由 EC4–6 得。此处 \(c_*\) 可以为零。

对任意正整数 \(R\)，可以在 \(J\) 中再删 \(O(R)\) 个号，记余下的指标为 \(J'\)。本页证明
\[
 \boxed{\quad
 XL^2\ell \sum_{j\in J'}\|{\cal D}F_j\|^2
 \le C\big(\sqrt{R c_*}+B^Q R^{1-Q}+X^{-D}\big).
 \quad}
 \tag{EC27}
\]
删号对所有辅助时长同时有效。常数与 \({\cal H},J,R\) 无关。为保留 \(O(X^\eta)\) 的删号预算，可取
\[
 R=\left\lceil \min\{X^\eta,(B^{2Q}/c_*)^{1/(2Q-1)}\}\right\rceil,
\]
零分母时第二项为无穷。于是 EC27 右边可换成常数倍的
\[
 {\cal U}(J,{\cal H})
     = B^{Q/(2Q-1)}c_*^{(Q-1)/(2Q-1)}
               +B^Q X^{-\eta(Q-1)}+X^{-D}.
 \tag{EC28}
\]
若需要最后两项同时 \(\le C X^{-D}\)，取 \(\eta(Q-1)\ge D\) 并固定 \(B\)，或对 \(B\le C X^\delta,\ 0\le\delta<\eta\) 预先取 \(Q(\eta-\delta)\ge D+\eta\)。

## 2　任意两处都有未忽略的不同号

从 EC15 剩下的事件开始。先取源组 \(h\) 和另一组 \(l\)，要求 \(B_h=j\in J\)，\(B_l=k\in[M]\setminus({\cal H}\cup\{j\})\)。令 \(g,\bar g\) 是两组的短、长空隙，\(g\le g_*\le\bar g,\ g+\bar g=1-2s\)。以 EC26 同一对手范围定义
\[
            A(t)=\sum_{j,k}\|H_j^N W_t H_k^N\|_{\mathrm{HS}}^2 .
\]
按真迹及 Cauchy，所求概率乘 \(X_c\) 至多 \(\sqrt{A(g) A(\bar g)}\)。\(A(\bar g)\le C\)，因为把包含两组及长空隙的弧留下，将短空隙也换成长空隙，EC3 后的换弧界仍给错率 \(O(1/X)\)，新周长 \(2(s+\bar g)\le2\)。

对短空隙，取固定非负整数
\(a=16N(m/2-\min\{|h-l|,m-|h-l|\})\)，
则 \(g+ad=g_*+O(1/L)\)。在 EC9 的主投影上 \(\nu_j^a\ge2^{-a}\)，其余部分可用 EC9。故
\[
 \begin{aligned}
 \|H_j^N W_g H_k^N\|_{\mathrm{HS}}
 &\le 2^a\|H_j^{N+a}W_g H_k^N\|_{\mathrm{HS}}
                    +C X^{-\eta(N-1)/2}\\
 &\le 2^a\|H_j^N W_{g_*}H_k^N\|_{\mathrm{HS}}
                    +C(X^{-\eta(N-1)/2}+L^{-1}).
 \end{aligned}
 \tag{EC29}
\]
第二行用 \(H_j^a\le W_{ad}\) 的逐点支配，\(a=0\) 时略过这一项。最后用固定正时长上 \(\sup_{\lambda\le C}|\lambda|e^{t\lambda}\le C_t\) 和两端 EC6 的核范数。为使 \(O(X^2)\) 个平方误差求和后开根仍不超过 \(CX^{-D}\)，本页在 EC16 外取
\[
                  \eta(N-1)\ge2D+4,\qquad L\ge X^{D+2}.
\]
后一项在原限序可以做到，并不限制物理层的增长。于是对固定 \(h,l\) 有
\[
 X_c\,\Pr\{B_h\in J,\ B_l\in[M]\setminus{\cal H},\ B_l\ne B_h\}
              \le C(\sqrt{c_*}+X^{-D}).
 \tag{EC30}
\]
换弧只为这一步提供常数上界，读数 EC26 仍在原周长上。

## 3　没有这样的对手时

剩下的事件在每个方向的前 \(Q+r\) 个近邻组中，都至少有 \(Q\) 个报零或报忽略名单内的号。固定两侧各 \(Q\) 处，按这些子集取有限并。用
\[
 D=W_s-\sum_{k\notin{\cal H},\,1\le k\le M}H_k^{2N}
\]
作这些位置的插入核。原概率为 \(O(B/X)\)，故 EC3 给 \(\|D\|_{\mathrm{HS}}^2\le C B\)。按 EC21 的原四分之一周切法，取每个方向从源组一端出发的传递 \(R_\pm\)，每侧含 \(Q\) 个 \(D\) 及空弧。原质量至多
\(C(d_j^-+d_j^+)\)，其中 \(d_j^\pm=\|H_j^N R_\pm\|_{\mathrm{HS}}^2\)。只需处理任一侧，记其传递为 \(R_{\rm side}\)。

定义 \(Tf=(H_j^N f)_{j\in J}\)，\(\|T\|_{\rm op}^2=\|\sum_{j\in J}H_j^{2N}\|_{\rm op}\le C\)，因为该和核逐点非负并受 \(W_s\) 支配。考虑正半定分块算子
\[
 G=T R_{\rm side} R_{\rm side}^* T^*,\qquad d_j=\operatorname{Tr}G_{jj}.
\]
本节的 \(d_j\) 只表示该对角质量。由四分之一周切法，
\(0\le R_{\rm side}R_{\rm side}^*\le W_{g_*}\) 逐点成立。由于 \(J\cap{\cal H}=\varnothing\)，
\[
 \sum_{j\ne k}\|G_{jk}\|_{\mathrm{HS}}^2\le c_*,\qquad
              \lambda_n(G)\le C B^Q n^{-Q}
              \quad(n\ge1,\ \text{降序}).
 \tag{EC31}
\]
后式只用 \(Q\) 个 Hilbert–Schmidt 因子。每个在前 \(a-1\) 条右奇异方向的垂直空间上范数至多 \(C\sqrt{B/a}\)。要求进入各因子前的向量都满足此约束，原输入至多被加上 \(Q(a-1)\) 条线性条件。相乘后平方得到 EC31。每个分块左乘任意 \([0,1]\) 标量并相应右乘，两个界仍成立。

按 \(d_j\) 降序去掉前 \(4R\) 个号，不足则全去。令 \(u\) 为第 \(4R\) 大，若为零即已结束。以 \(w_j=\min(1,u/d_j)\) 缩放每个对角质量，零质量不动。即左右各乘分块 \(\sqrt{w_j}\)，所得为 \(\widetilde G\)。其迹 \(U\ge4Ru\) 仍盖住未删质量。每个对角块半正定，Hilbert–Schmidt 范数不超过迹。因此
\[
 \begin{aligned}
 \|\widetilde G\|_{\mathrm{HS}}^2&\le c_*+uU\le c_*+U^2/(4R),\\
 U&\le\sqrt R\|\widetilde G\|_{\mathrm{HS}}+C B^Q R^{1-Q}
 \le \sqrt{R c_*}+U/2+C B^Q R^{1-Q}.
 \end{aligned}
 \tag{EC32}
\]
这一步丢掉的只是有限个原坐标。对所有源位置、两侧和上述有限子集同时取删号并集，仍至多 \(C R\) 个。代 EC30、EC32 进 EC15 得 EC27。这里没有对不同切口的未知条件概率作乘法估计。

## 4　能排除的速率

在 EC25 中可将 \(J\) 换成 \(J'\)，将 \({\cal V}(J)+X^{-D}\) 换成 \({\cal U}(J,{\cal H})\)，也可同时取两种上端的较小者。故
\[
 \boxed{\quad
 m_A\ge {c XL^2\ell\over {\cal U}(J,{\cal H})}
       \qquad\text{若 }p(J^c)\le1/10.
 \quad}
 \tag{EC33}
\]
额外 \(O(X^\eta)\) 删号的质量趋零，给 \(1/8\) 留有余地。固定任意 \(\delta>0\)，取 \(Q\) 足够大，\((2+\delta)(Q-1)/(2Q-1)\ge1\)。固定 \(B\) 时，若 EC26 的**原概率**为 \(O(1/(X\ell^{2+\delta}))\)，EC33 多一幂 \(\ell\)。若为 \(O(X^{-3-\delta})\)，多一幂 \(X\)。

若 \(m_A\le C_0 XL^2\ell\)，则对任意预先固定大小的忽略名单，仍须有 \(cX\) 个不同原号 \(j\) 各自满足
\[
 c/X^2\le\Pr\{B_0=j,\ B_{m/2}\in[M]\setminus({\cal H}\cup\{j\})\}
                   \le C/X^2 .
\]
证明同 EC25 后的分位数论证，对 \(C(\{j\},{\cal H})\) 排序即可。这里没有要求所有 \(j\) 共用一个对手。对 \(|{\cal H}|\le X^\delta\) 且 \(\delta<\eta\)，按 EC28 加大 \(Q\)，上述速率至少迫使 \(C(J,{\cal H})\ge c B^{-Q/(Q-1)}\)。因此把极少数长期对手单独去掉仍能作试验。

## 5　同一批号的物理方差

上述两类下端可落在完全相同的号上。对每个 \(j\in J_0\)，
\[
       C(\{j\},{\cal H})\le C(\{j\},\varnothing)
                           \le C(v_j+X^{-D-2}) .
 \tag{EC34}
\]
第一项只在 \(j\notin{\cal H}\) 时使用。证明时先按 EC9 将源 \(H_j^N\) 换成 \(\nu_j^NP_j\)。平方误差求和受
\(\|\sum_k H_k^{2N}\|_{\rm op}\|W_{g_*}\|_{\rm op}^2
\|H_j^N(I-P_j)\|_{\mathrm{HS}}^2\)
控制。无主根时已经完成。其余用 \(W_{g_*}f_j\ge0\) 和逐点非负核的乘法，
\[
 \sum_{k\ne j}\|H_k^N W_{g_*}f_j\|^2
 \le \left\|\left(\sum_{k\ne j}H_k\right)^N W_{g_*}f_j\right\|^2
 =\|(W_d-H_j)^N W_{g_*}f_j\|^2 .
\]
展开幂包含全部恒定对手词，其他词均非负。EC18–20 把 \(s,2N\) 换成 \(d,1\) 即得 EC34。故 EC33 后那批原号自动满足 \(v_j\ge c/X\)。再用 EC23 去掉 \(v_j>C'/X\) 的号，取 \(C'\) 足够大，仍留正比例。即使物理热迹的偏差来自非零动量，或仅有各号自身的标量移动，也不能支付这些逐号要求。
