# 短时端只损失固定次对数

[四轴证明](RECTANGLE.md) 可直接使用 \(k=1\) 的壳递推。此时只需首次 (B1)，无需先知道 (V5)。以下统一选择各层弧长，使 [Q1](RECTANGLE.md) 成为显式幂次的物理端上界。写
\[
                 L(s)=1+\log(1/s),\qquad 0<s\le1.
\]
有固定有限指数 \(P\) 与常数 \(C\)，对任意原格矩形，四边都至少 \(s\) 时成立
\[
       H_{u_i;\perp}\le C s^{-3} L(s)^P\prod_{a\ne i}u_a,
 \qquad
       p(\mathbf u)-p_\infty\le C s^{-3} L(s)^P\sum_{a=1}^4 u_a^{-1}.
                                                                    \tag{U1}
\]
\(P\) 只要求是固定次数，下文没有优化数值。原空间 \(R^3\) 时 \(u_i\) 可取任意实数 \(\ge s\)，由同一热谱的单调性。所得是上端，没有计算热压的渐近主项。

## 1　弧长与最浅可用层

本页接 [AREA](AREA.md) 后的固定层版本，始终 \(x_j=b_j\)。设 \(A\) 足够大，吸收 (V1) 及 (Q8) 的全部固定多项式次数。取 \(D>1000+A\) 为固定整数。改用
\[
    l(j)=\max\{l:d_l\le d_{j-1}/b_j^D\},\quad
    \lambda_j=1/d_{l(j)},\qquad
 b_j^D\le\lambda_j d_{j-1}\le b_j^D\log b_j .                      \tag{U2}
\]
从固定大层以后都可用。十月 Fits.monotoneL、Fits.mono 和 Fits.sameFactor 给出 \(L_i=d_{i+1}/d_i\) 不减。[B5](RECURSION.md) 前的参数检验已给 \(L_i\to\infty\)。故 \(l(j)\) 不减，任何同一个值至多连续出现两次。确实，阈值 \(d_{j-1}/b_j^D\) 连续两步的增长率之积至少 \(L_{j-1}L_j/2\)，大于 \(L_{l(j)}\)。又 \(l(j)\to\infty\)。

当 \(l(j)=l(j-1)\) 时取 \(r_j=\lambda_j/20000\)，否则取 \(r_j=\lambda_j/20\)，仍用 \(\rho_j=r_j/100\)。从固定大层以后 \(r_{j+1}/r_j\le1/1000\)，\(r_j d_{j-1}\gg b_j^{301}\)。各个根、种子、局部修补、保护带和方壳都留有原定余量。顶层 (V4) 只要求 \(b_N^{63}\ll \lambda_j d_N\) 对 \(N\ge j\) 成立，由 (U2) 及 \(d_N/b_N^{63}\) 最终递增即得。每两步 \(\lambda_{j+2}/\lambda_j\to0\) 仍保证对任意固定 \(C_0\)
\[
      \sum_{j>m}(1+C_0)^{j-m} b_j^A\lambda_j
                      \le C_1 b_m^A\lambda_m .                    \tag{U3}
\]

对 \(\theta=4/d_v\) 取充分大 \(v\)，\(m\) 为超过固定下端后
\[
                        d_{m-1}\ge d_v b_m^{D+A+3}
\]
的首层。则 \(l(m)\ge v\)，\(b_m^A\lambda_m\le o(1)\theta\)，且
\[
       b_m=O(b_v),\qquad d_m\le C d_v b_v^{D+A+5}.                 \tag{U4}
\]
事实上上一步未满足，乘两步的 \(L\) 至多 \((\log b_m)^2\)，取对数得 \(b_m\le b_v+C\log b_m+C\)，故 (U4)。过去单轴证明的 \(m\ge2v\) 只用于共同整除，此处由 \(l(m)\ge v\) 替代。所有 \(j>m\) 的 \(q,p\) 仍是偶整数。

## 2　小于停止层的裸格

若 \(N<m\)，不能用随 \(v\) 任意增长的有限层常数。记 \(\alpha=\theta d_N/2\)，由 (U4) 有 \(\alpha\le C b_v^{P_0}\)、\(\beta_N\le C b_v\) 及 \(\log^+(1/\alpha)\le C b_v\)。对原单边电核 \(k_\beta\) 有
\[
        \log^+\operatorname{Tr}k_\beta^\alpha
                  \le C_G\bigl(1+\log(2+\beta)+\log^+(1/\alpha)\bigr).
                                                                    \tag{U5}
\]
按原酉矩阵实化的点积作 Taylor 展开至 \(l\) 阶。把次数相同的单项式合并，秩至多 \(C_G(l+1)^{d}\)，\(d\) 是矩阵实坐标数。绝对值尾至多 \(e^{-\beta}\sum_{h>l}\beta^h/h!\le C e^{-l}\) 对 \(l\ge C'(1+\beta)\) 成立，故算子范数尾也满足。电核算子范数至多一。按这些秩将奇异值分组，首段至多 \(C(1+\beta)^d\)，其余各段上端为 \(C(l+2)^d e^{-\alpha l/2}\)。后者的和至多 \(C(1+\alpha^{-d-1})\)，即得 (U5)。

依 [AREA §4](AREA.md) 的电核张量积和真空下端，此时
\[
 H_{\theta;\perp}\le 2S_\perp(\theta/2)
       \le C\, d_N^3 V_\perp\bigl[\alpha\beta_N+
                          1+\log(2+\beta_N)+\log^+(1/\alpha)\bigr]
       \le C\theta^{-3} b_v^{P_1} V_\perp .                       \tag{U6}
\]
仅第一轴的热时长 \(\theta\) 可以用非整格正谱幂，横截面必须是真实原格。若 \(N<v\) 且热时长 \(\ge\theta\)，仍由此式和单调性处理。

## 3　长于停止层的熵递推

在 (Q2) 中按 \(k\) 归纳，目标加强为 \(H\le C\theta^{-3} b_v^{P_k} V_\perp\)。第一轴取 \(t_1=\theta\)，其余长度均为 \(\theta\) 的正整倍数或 \(R\)。常数不依赖 \(v\) 和倍数。\(N<m\) 已由 (U6) 给出。\(N\ge m\) 时，(Q3) 或 (Q3a) 需要估计的横截面少了一根变动轴，采用归纳界在 \(v+1\) 处的版本，\(\theta/\theta_{v+1}=L_v\le\log b_v\)。每次输出散度除以输出四维体积后，新加项至多 \(C\theta^{-4}b_v^{P'_k}\)，因为本轴长度至少 \(\theta\)。故 (Q4) 细化为
\[
          D_\nu/R^4\le C\left[ H/(\theta V_\perp)
                                   +\theta^{-4} b_v^{P'_k}\right].
\]
\(k=1\) 时只用 (B1)，可把末项保留作余量。原尺度的固定几何常数以及 (V1) 的 \(A\) 不依赖 \(v\)。代入 (Q8) 至 (Q11)，使用 (U3) 后
\[
           Y\sum_{j>m} e_j
        \le C b_m^A\lambda_m
               \bigl[H/\theta+\theta^{-4} b_v^{P'_k} V_\perp\bigr],
               \qquad Y=\prod_{h=2}^k t_h .
\]
本层不等式的 \(Y\) 来自把热片铺满，而非来自局部散度比较。由 (U4) 可吸收右边的热熵项。停止层上完整胞 \(D_m\) 的树变量由原 \(X_m\) 的边读出，种子与之独立。所需原边数至多 \(C d_m^4 V_\perp(\rho_m+1/d_{m-1})\le C d_m^4 V_\perp\theta\)。因此该层的互信息至多
\[
 C d_m^4 V_\perp\theta\log(2+b_m)
       \le C\theta^{-3} b_v^{P''}V_\perp.
\]
归纳仅有四步，所得指数有限。对一般 \(s\) 取 \(v\) 为 \(4/d_v\le s/16\) 的首层，则 \(d_v\le C s^{-1}\log b_v\)，\(b_v\le C L(s)\)。用 [Q12](RECTANGLE.md) 取整，热熵的最后比较 \(2a_*[p(a_*,\perp)-p(2a_*,\perp)]\) 带回一因子 \(a_*\)，恰消去 \(1/a_*\)。这就给出 (U1)。有界 \(v\) 由 [Q1](RECTANGLE.md) 放大常数覆盖。

## 4　同空间格的计重数上端

令 \(\mathcal N_R(E)\) 计真空归一物理能量 \(\le E\) 的全部原谱重数，空间为 \(R^3\)。由指数检验，任意 \(0<s\le1\) 都有
\[
       \log\mathcal N_R(E)\le sE+C R^3 s^{-3}L(s)^P.
\]
取 \(s=(1+E/R^3)^{-1/4}\)，得到
\[
 \boxed{\quad
 \log\mathcal N_R(E)\le
        C R^3(1+E/R^3)^{3/4}\!
                 \left(1+\log(1+E/R^3)\right)^P .
 \quad}                                                           \tag{U7}
\]
重数按完整投影后的非零转移谱计，含固定格的真空。该式控制固定物理空间的高能增长，不能把 \(E\) 取小后当作去掉近真空重数的结论。
