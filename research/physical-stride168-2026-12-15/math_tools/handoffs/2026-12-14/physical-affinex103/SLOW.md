# 允许两端对数迹差缓慢增大

沿用 [FLAT (8)](FLAT.md)，在同一张表上仅先假设 \(J_n\to0\)。
定义
\[
 j_n=\max\left(2^{-n},\ \sup_{i\ge0}2^{-|i-n|}J_i\right),\qquad
        \ell_n=\log(1/j_n).
\]
于是 \(j_n\to0\)，相邻两项之比在 \([1/2,2]\)，\(\ell_n\to\infty\)。
这不会要求原观测误差或实际热谱随尺度单调。

## 1　仅用 \(J_n\to0\) 时的两项限制

对全部充分晚的 \(n\)，有绝对常数 \(C\) 使
\[
 \boxed{\quad
 a_n\le C\left(d_n+\sqrt{j_n}\right)
            \left(1+\frac{a_{n-1}}{\ell_n}\right),\qquad
 \frac{M_n(1)}{K_n(1)}
 \le C J_n\big(1+\sqrt{2K_n(1)J_n}\big)^{6/(31c)} ,
 \quad c=1-1/\sqrt2 .\quad}                                       \tag{40}
\]
第二项是 [ANGLE (5)、(7)](ANGLE.md) 固定 \(v=1\)。
第一项用 FLAT §1 到 (12) 为止的证明。其中 (9)、(10) 是中心热根的绝对常数恒等式和估计，(11) 以及 (12) 前的横轴移动不要求 \(d_n\) 有上界。取
\(\delta=\min(1,\ell_n/(256a_{n-1}))\)，零分母时取一。
则 \(J_n e^{128\delta a_{n-1}}\le\sqrt{j_n}\)，在 (12) 的两端取对数，得
\((47/16)\delta a_n\le8\alpha_n+C\sqrt{j_n}\)。即得第一项。

## 2　全体正紧形状的延伸

若再给
\[
                        d_n=o(\ell_n),                              \tag{41}
\]
则 \(a_n,b_n=o(\ell_n)\)，且
\[
 \boxed{\quad
    \gamma_n=O_\epsilon(j_n^{1-\epsilon}),\qquad
    \log(h_{n+1}/h_n)=O_\epsilon(j_n^{1-\epsilon}),\qquad
    Z_n(\mathbf v)/h_n\longrightarrow1 .
    \quad}                                                        \tag{42}
\]
最后一项在每个正紧形状集上一致，前两项对任意固定 \(0<\epsilon<1\)。
例如若 \(\log(1+K_n(1)J_n)=o(\ell_n)\)，则由 ANGLE (7) 有 (41)。

首先 (40) 除以 \(\ell_n\)，利用 \(\ell_{n-1}/\ell_n\to1\)，得到
\(a_n/\ell_n\le o(1)(1+a_{n-1}/\ell_{n-1})\)，故它趋零。
由 FLAT §1 的平移五层比较有 \(b_n=o(\ell_n)\)。
改变空间轴时，每个固定正紧盒内所用的无量纲首指数及左端角度费用都是 \(o(\ell_n)\)，所有固定平移亦然。
所以 FLAT §2 的六项估计仍成立，原来的固定因子统一改为 \(e^{o(\ell_n)}\)。由 (41) 和 ANGLE (5)，
\(M_n(1)\le h_n\exp[-\ell_n+o(\ell_n)]\)。
而在 (13) 两端，由 (9) 及 \(\gamma_n=o(\ell_n)\)，读数各为相应的 \(h\) 乘 \(e^{o(\ell_n)}\)。
因此相对差至多 \(\exp[-\ell_n+o(\ell_n)]\)。以 \(t=24,32\) 分离线性项和常数项，给 (42) 的第二条，且
\[
              |\gamma_{n+1}-16\gamma_n|\ll_\epsilon j_n^{1-\epsilon}.
\]
因 \(\ell_n\le n\log2\)，从未来倒推没有末项，几何和用
\(j_{n+k}\le2^k j_n\) 即得第一条。

最后说明紧形状上的上端如何避免误用有界正规族。先用 FLAT §4 的逐轴伸长，得到任一固定正紧盒上 \(Z_n/h_n\le e^{o(\ell_n)}\)。
对目标空间上任一固定 \(t>0\)，取 \(p_i=e^{\alpha_n-w_i}\)。
在 \(p_i>1/2\) 上有
\[
 \frac1{h_n}\sum |p_i^t-1|
          \le e^{o(\ell_n)}
                 \left(\frac1{h_n}\sum_{p_i>1/2}(p_i-1)^2\right)^{1/2}
          =o(1)
\]
由 (10) 和 \(p_i\le e^{o(\ell_n)}\)。
在 \(p_i\le1/2\) 上，时长一的总和除 \(h_n\) 为 \(O(j_n)\)，在 \(t/2\) 时为 \(e^{o(\ell_n)}\) 的量级或更小。若 \(0<t<1\)，在两者间用 Hölder，若 \(t\ge1\)，直接用时长一。故这一部也趋零。由 (10) 的计数和 \(\gamma_n\to0\)，得目标空间的结论。

同理，对任何固定 \(0<\sigma\le1\)，\(M_n(\sigma)/h_n\) 至多为 \(j_n\) 的某个严格正幂。用 (R2) 在紧形状内搬运，额外的 \(e^{o(\ell_n)}\) 因子可吸收。于是每个固定分母的平移缝都能按 \(o(h_n)\) 去掉。由 FLAT §4 的有理换向，在稠密的有理空间和任意正时间已得 (42)。在稍大一只固定的有理网格上，先由顶点和逐轴凸性给真正的局部一致上端，再得内部局部一致 Lipschitz 界，完成证明。

## 3　与两节点有号差合用

若在 (41) 之外有某个固定 \(\eta>0\) 使
\[
                  L_n(5/4)=O(j_n^\eta),
\]
则 [TWO (34)](TWO.md) 的 \(\mathcal S_n\to0\)，故有严格初值。
这里 \(L_n\) 是 [COUNT (18)](COUNT.md) 的奇标记热权，在 (20) 的右边只多付 \(e^{o(\ell_n)}\)。
(40) 和 (42) 本身均未把相对余量变成绝对余量。若 \(K_n(1)J_n\) 无界，不能凭 \(M_n(1)/K_n(1)\to0\) 直接得到这一结论。
