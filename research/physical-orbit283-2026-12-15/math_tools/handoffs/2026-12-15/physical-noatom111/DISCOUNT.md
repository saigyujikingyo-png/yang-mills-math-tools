# 缩短所需的未来层数

沿用[未来压强上界](FUTURE.md)的假设及 \(S=(x,y,z)\)，\(x\) 为最长边，三边至少一。记
\[
   d_n=a_n(S)/V_S,\qquad p_n^{(x)}=\mathcal P_n(\infty,\infty,\infty,x),
   \qquad
   B_n=\max\left\{d_n,\ \sup_{j\ge0}(j+1)^3\,4^{-j}\,p_{n+j}^{(x)}\right\}.
                                                                    \tag{N39}
\]
这里 \(p_n^{(x)}\) 是把唯一有限边与最长边 \(x\) 对齐的三向无限压强。\(d_n\) 与主稿按单根读取的 \(d_i\) 无关。因为 \(p_n^{(x)}\le d_n\le b_n\to0\)，\(B_n\to0\)。**这个带权上界也可用在 (N29)–(N31)**。在 (N28) 中将 \(C_G(2x)/4\) 换为 \(C_G(16x)/256\)。可随时把 \(B_n\) 放大到另一列趋零的上界。

于是 \(B_n=O(a_n(S))\) 所需的子列一定出现得足够频繁。对任意 \(\epsilon>0\)，从任何充分晚的 \(n\) 出发，存在
\[
          n\le m\le n+\big(\tfrac14+\epsilon\big)\log_2 X_n,
                  \qquad B_m\le C_{S,\epsilon}\,a_m(S).
                                                                    \tag{N40}
\]
故对任何 \(2\le T_m\le\sqrt{X_{S,m}(1)}\) 且 \(T_m\to\infty\)，有
\[
 \max_{\ n\le m\le n+(\frac14+\epsilon)\log_2 X_n}
      \frac{\log^2(2T_m)}{T_m^2}
         [X_{S,m}(1)-X_{S,m}(T_m)]\longrightarrow\infty .
                                                                    \tag{N41}
\]
下标 \(m\) 在此明示取第 \(m\) 层。只要沿一列起点否定 (N41) 即可验收。在 \(b_n\to0\) 下无严格初值会有 \(X_n\to\infty\)，故这些时间可在全尾选取。没有把最大值改成任意指定的单层。

## 1　倒长度上端中保留对数

先核 (N28) 的变式。按 (N39)，(N33) 与 (N34) 的第一处不等式原封成立，只须 \(B_n\ge d_n\)。对实 \(t>x\) 记 \(\ell_t=\log_2(t/x)\)，\(j=\lfloor\ell_t\rfloor\)，则
\[
       \frac{t\mathcal P_n(\infty,\infty,\infty,t)}{B_n}
           \le\frac{t\,16^{-j}p_{n+j}^{(x)}}{B_n}
           \le\frac{4x^2}{t(1+j)^3}.
                                                                    \tag{N42}
\]
这里 \(2^j\le 2^j x\le t\) 且 \(2^j>t/(2x)\)。(N35) 的证明只须 (N42) 在无穷端趋零，仍成立。

对 \(t\ge16x,\ \ell=\ell_t\ge4\) 取
\[
    \tau=t/\ell,\quad t'=2t,\quad
    r=2+\frac1{\ell-1},\quad M=2+\frac2\ell,\quad
    k(t)=\frac{1024x^2}{t\ell}.
\]
有 \(\log_2(\tau/x)=\ell-\log_2\ell\ge\ell/2\)，故 (N20) 所用的修正满足
\[
 \limsup_{q\to\infty}\limsup_n \frac{C_n}{W B_n}
        \le(r-1)\frac{32x^2}{t\ell^2}\le\frac{64x^2}{t\ell^2}.
\]
核对倍率，\(1-r/M=(\ell-2)/[2(\ell-1)(\ell+1)]\ge 1/(4\ell)\)，且 \(M=k(t)/k(2t)\le5/2\)。故在每个固定步，\(q\) 充分大且随后 \(n\) 充分晚时，
\[
                 v>k(t)\quad\Longrightarrow\quad
                       v'>v/M>k(2t).
\]
向前走 \(N\) 步，(N36) 的证明中二阶质量尾的上端改成 \((5/2)^{2N}\,2C_G(2^N t)\)，仍趋零。负端由 (N42) 直接给出。得 \(\nu_t(\mathbb R)=2 C_G(t)\)，支撑在 \([-k(t),k(t)]\)，先对有理 \(t\) 后由连续性扩至 \(t\ge16x\)。因为 \(t k(t)\to0\)，[解析引理](SECTOR.md) 可用。

从起点转到 \((16x,qy,qz)\)，在 (N37) 中取 \(\alpha=16/(yz)\)。正侧趋零时同样推出 \(C_G(16x)\le\alpha^2 \rho(\{0\})/2\)，给出所说的 (N28) 变式。之后只需 \(X_S B_n^2\gtrsim1\) 和 \(a_n(S)\le V_S B_n\)，按 (N10) 后者已保证前者，故 (N29)–(N31) 不变。

## 2　从任意晚层找出合格层

任选 \(0<\gamma<2\)，使 \(1/(2\gamma)<1/4+\epsilon\)。在 \(j\ge0\) 取 \(2^{-\gamma j}d_{n+j}\) 的最大点 \(j_0\)，\(m=n+j_0\)。对 \(k\ge0\) 即有 \(d_{m+k}\le 2^{\gamma k} d_m\)。由压强单调，\(p_{m+k}^{(x)}\le d_{m+k}\)，故
\[
          (k+1)^3 4^{-k}p_{m+k}^{(x)}
                         \le (k+1)^3 2^{-(2-\gamma)k} d_m .
\]
右端的系数有一致上界，得 \(B_m\le C_\gamma d_m\)。

另一方面 \(d_n\gtrsim_S X_n^{-1/2}\)，来自 (N1)–(N2)，且 \(d_{n+j_0}=O_S(1)\)。从 \(d_n\le 2^{-\gamma j_0}d_{n+j_0}\) 得 \(j_0\le\log_2 X_n/(2\gamma)+O_{S,\gamma}(1)\)。这给出 (N40)，再应用 (N31) 得 (N41)。单位立方中 \(p_n^{(x)}=p_n\)，\(d_n=b_n\)。
