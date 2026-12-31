# 对任意同时变化的四边统一扣去零模

本页把 [THERMODYNAMICS (T1)–(T3)](THERMODYNAMICS.md) 推到有限边与无穷边的共同紧化。尤其允许最长边与最短边的比任意慢地发散。使用同一指定极限和 (T1) 中含 \(\Lambda_G\) 的 \(L(X)\)。

## 1　压强和热迹的加性公式

取 \(\mathbf b=(r,\mathbf a)\in[1,\infty]^4\)，\(V_b=rV_s,\ V_s=a_1a_2a_3\)。无限体积的倒数取零。若四边均有限，置 \(\mathcal P(\mathbf b)=G(\mathbf b)/V_b\)。若至少一根边无穷，置
\[
       \mathcal P(\mathbf b)=\frac D{\pi^2}
      \sum_{\substack{\ell\in\mathbb Z^4\setminus\{0\}\\
                       \ell_i=0\ {\rm 若}\ b_i=\infty}}
                    \left(\sum_{i:\ b_i<\infty} b_i^2\ell_i^2\right)^{-2}.
\]
则 \(\mathcal P\) 在倒边长的紧立方体上连续，并有
\[
 \boxed{\displaystyle
          \sup_{\mathbf b\in[1,\infty]^4}
          \left|X^4 P(X\mathbf b)-\frac{L(X)}{V_b}
                                  -\mathcal P(\mathbf b)\right|
                            \ \longrightarrow\ 0 .}                 \tag{T7}
\]
所有倍率均有限时，还有
\[
 \boxed{\begin{aligned}
  \frac{S(rX;X\mathbf a)-L(X)-f_{\mathbf a}(r)}{rV_s}&=o(1),\\
  \frac{H(rX;X\mathbf a)-L(X)-f_{\mathbf a}(r)
                         +r f_{\mathbf a}'(r)}{rV_s}&=o(1)
 \end{aligned}}                                                     \tag{T8}
\]
一致于 \(r,a_i\ge1\)。特别在有界形状上误差绝对趋零。任一固定正下端可替代 1。四边都有限时 \(L(X)/V_b\) 虽只是一项，在向无穷边过渡时未必趋零。

## 2　用时间凸性消去长端误差

先证真压力余项趋于极限形状的值。给定 \(X_j\downarrow0\) 及有限 \(\mathbf b_j\to\mathbf b\)，收敛均按倒边长计。在极限形状的无穷边数上归纳。零根即 (T1)。若有无穷边，不妨换轴使 \(\mathbf b_j=(r_j,\mathbf a_j),\ r_j\to\infty\)。置
\[
       U_j(w)=\frac{S(wX_j;X_j\mathbf a_j)-L(X_j)}{V_{s,j}},
                    \qquad w>0 .
\]
由 [PRESSURE (P2)](../../2026-12-12/physical-thermal85/PRESSURE.md)、
\[
 \frac{U_j(w)}{w}=
   X_j^4 P(wX_j,X_j\mathbf a_j)-\frac{L(X_j)}{wV_{s,j}}
                        -X_j^4P(\infty,X_j\mathbf a_j).
\]
固定 \(w\ge1\)，前两项合并后用归纳假设，末项用 (T2)，故
\[
 U_j(w)\longrightarrow U(w)
      :=w\big[\mathcal P(w,\mathbf a)-\mathcal P(\infty,\mathbf a)\big].
\]
若 \(\mathbf a\) 全有限，则 \(U(w)=f_{\mathbf a}(w)/V_s=O_{\mathbf a}(1+\log w)\)。若另有无穷边，级数由至多三维的可和序列支配，故两种情形都有 \(U(w)/w\to0\)。

\(U_j\) 凸且非增。固定 \(w\ge2\) 且 \(r_j\ge w\) 时，
\[
 U_j(w)+(r_j-w)\frac{U_j(w)-U_j(w/2)}{w/2}
                 \le U_j(r_j)\le U_j(w).
\]
除以 \(r_j\)，先取 \(j\) 的上、下极限，再令 \(w\to\infty\)，得 \(U_j(r_j)/r_j\to0\)。又用一次 (T2)，归纳完成。若 \(\mathbf b_j\) 已有无穷边，直接用 (T2) 和该部分的级数连续性即可，两类指标可以分开。

上述沿任意形状序列的结论也证明了 \(\mathcal P\) 在整个紧立方体上的连续性。确实，对任一 \(\mathbf b_j\to\mathbf b\)，可逐项选 \(0<X_j<1/j\) 使该点实际压强余项与 \(\mathcal P(\mathbf b_j)\) 相差 \(<1/j\)，再应用已得序列结论即可。紧性遂给 (T7)。若将正下端改为 \(\lambda\)，以 \(\lambda X\) 作共同尺度，利用 \(L(\lambda X)-L(X)\to0\) 和 \(\mathcal P(\lambda\mathbf b)=\lambda^{-4}\mathcal P(\mathbf b)\)。

## 3　热导数

由 (T7) 减去无穷时间端即得 (T8) 首式。为得导数误差，对每个 \(r,a_i\ge1\)，将时间倍率写为 \(zr\)，以 \(z\in[1/2,2]\) 为变量，同时除以 \(rV_s\)。首式保证实际与显式函数一致接近。显式函数在此区间二阶导有共同上端。具体地，
\[
 0\le f_{\mathbf a}''(u)
  =\frac{3D}{2u^2}
     +2D\sum_{k\ne0}
       \frac{\omega_k^2 e^{-u\omega_k}}{(1-e^{-u\omega_k})^2},
              \qquad \omega_k=2\pi|k/\mathbf a|.
\]
每个求和项至多 \(C u^{-2}e^{-u\omega_k/2}\)。含零频的指数和至多 \(C\prod_i(1+a_i/u)\)，逐坐标用等比和。于 \(u=zr\) 乘 \(r/V_s\) 后有统一上界。真实函数只需凸性。取 \(z=1\) 的左右固定步长差商，先令 \(X\to0\)，再令步长趋零，便得
\[
   \sup_{r,a_i\ge1}
          \frac{|\partial_r S(rX;X\mathbf a)- f_{\mathbf a}'(r)|}{V_s}
                                                          \to0 .
\]
这里 \(\partial_r\) 对倍率求导。代入 \(H=S-r\partial_r S\) 得 (T8) 熵式。对含无限边的每体积热量，若按正时间压强差商取导，可直接对 (T2) 的显式级数作同样凸逼近。本页对熵只主张有限横格的 (T8)。

## 4　横向边全部相对变长时

令 \(t\downarrow0,\ V=\prod_i L_i,\ W=V/t^3,\ \min_i L_i/t\to\infty\)，每个 \(L_i\) 有限且正。置 \(A=D\pi^2/45\)。按 (T7)，第一轴固定 \(w>0\)、其余倍率 \(\mathbf L/t\to\infty\)，取减去无穷时间端后的结果，得到
\[
 \begin{split}
       S(wt;\mathbf L)&=L(t)+ A W w^{-3}+o(W),\\
       H(wt;\mathbf L)&=L(t)+ 4 A W w^{-3}+o(W).                 \tag{T9}
 \end{split}
\]
凸差商给第二式，二式均对 \(w\) 在正紧集一致。此前 [SHORT (I16)](SHORT.md) 的 \(L(t)/W\to0\) 条件恰可在保留首项时去掉。例如三根倍率取 \((\gamma L(t))^{1/3}\)，任意固定 \(\gamma>0\)。此时 \(S(t;\mathbf L)/W\to A+1/\gamma\)，\(H(t;\mathbf L)/W\to4A+1/\gamma\)。仅从三根倍率发散不能推出未经此修正的热迹系数。

将 \(t=(3AV/E)^{1/4}\) 并仍要求 \(t\to0,\ \min_iL_i/t\to\infty\)。按 [STATISTICS §2](STATISTICS.md) 的上下两端检验，进一步有
\[
        \log N_{\mathbf L}(E)
               = L(t)+4(AV/27)^{1/4}E^{3/4}+o(V/t^3).             \tag{N3}
\]
确实，Chernoff 比较只读 \(S((w-z)t)-S(wt)\)，两次 \(L(t)\) 精确相消，且 \(W\to\infty\)。用热概率反推出窗口内的态数下端时，归一项 \(S(wt)\) 保留完整 \(L(t)\)，上端 \(tE+S(t)\) 也是如此。这里的误差以 \(V/t^3\) 计，即使 \(L(t)\) 更大也适用。

(T7)–(N3) 的裸位移形式统一按 (R1) 缩放。它们不能用于固定 \(X\) 加大所有边后论证指数下降，因 (T7) 中的小误差只在 \(X\downarrow0\) 时控制。
