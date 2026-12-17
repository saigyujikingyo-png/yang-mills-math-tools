# 从短弧到任意固定正物理周期

[延拓](BRIDGE.md)与本页的条件递推对任意十月群成立。[局部估计](LOCAL.md)单独说明群假设。取 \(v\ge0\)，时间 \(t\) 是 \(4/d_v\) 的正整倍数，\(t\le R\)。沿用[十月原时钟](../physical-rg83/INPUT.md)，令
\[
 x_j=b_j+\log(2R),\qquad L_j=d_{j+1}/d_j,\qquad j\ge m\ge2v .
\]
取 \(b_m\) 足够大且 \(\log(2R)\le b_m^K\)（\(K\ge1\) 预定）。除 \(L_j\ge3\) 外还有 \(L_j\to\infty\)。原 YM/RG/History.lean 的 Fits.logCost、Stage.columns_ge 给出 \(\log L_j\ge J_{j+1}^2\log2\)，Fits.deep 给 \(J_{j+1}\to\infty\)。本页先取 \(N\ge m\)，粗格在末节处理。

## 1　尺度与要付的局部估计

对 \(j>m\) 定义
\[
 \lambda_j=1/d_{\lfloor j/2\rfloor},\qquad
 r_j=\begin{cases}\lambda_j& j\text{ 偶},\\
                   \lambda_j/5& j\text{ 奇}.\end{cases}           \tag{B5}
\]
取 \(m\) 还使 \(\lambda_m\le t/100\)。充分大 \(m\) 后 \(r_{j+1}\le r_j/5\)。又 \(b_j=O(j^2)\)，由 \(b_{j+1}-b_j\le c_G\log\log b_j\) 归纳可得。故 \(x_j^a\) 对任何固定 \(a\) 仅随 \(j\) 多项式增长。两列 \(d_{\lfloor j/2\rfloor}\)、\(d_j/d_{\lfloor j/2\rfloor}\) 均快于任何固定指数增长。

短圆顶层 \(X_N\) 按 \(P_t\) 抽样，逐层用同一方体原局部核 \(K_j\) 和参数到第 \(m\) 层。每个 \(t d_j\) 都是整格步，所读的局部 patch 小于周期，故能在短格上按局部公式抽样。这里没有在短格上假设十月层表示。只要各核输出的整个读锥都留在一条弧内，就与长圆同一弧在相同输入下有相同条件律。重叠标签共用，读锥不交的两组条件独立，见 [CELLS](../physical-rg83/CELLS.md)。

令 \(B_N(c)\) 为原时间 \(c\) 完整空间片，\(B_j(c)\) 在 \(j<N\) 时取第 \(j\) 层起点时距不超过 \(w_j\) 的全部正边，中心 \(c\) 为该层格点。取
\[
 w_j=\sum_{k=j+1}^N\frac{\lceil x_k^{300}\rceil}{d_{k-1}},
 \qquad w_j\le C x_{j+1}^{300}/d_j .                              \tag{B6}
\]
对 \(j>m\)，\(C_j(c)=B_{j-1}(c)\)，此时 \(c\) 要取第 \(j-1\) 层格点。两带的共同顶层读锥在时间方向留在半径 \(O(x_j^{301}/d_{j-1})=o(r_j)\) 内，宽度和由 \(d_{k+1}/d_k\ge3,\ x_{k+1}/x_k\to1\) 得到。只有共同读锥需要控制，较粗的宽带无需由较细的窄带独立生成。

所需长圆估计如下。将长圆分成 \(p=R/(2\lambda_j)\) 条等长弧，中心 \(c_i\) 为第 \(j-1\) 层格点，\(B_i=B_j(c_i),\ C_i=C_j(c_i)\)。取 \(a_j\in[.49r_j,.51r_j]\) 为第 \(j\) 层格步整数倍。\(Y_i\) 是 \(B_j(c_i-a_j),B_j(c_i+a_j)\) 两条带。在 (B1) 所用延拓律 \(\nu\) 和未改变的原核下，要求
\[
       \sum_{i=1}^p I_\nu(B_i:Y_i\mid C_i)
             \le x_j^A D(\nu\Vert P_R)+e^{-c_0 x_j^2}.             \tag{B7}
\]
常数 \(A,c_0>0\) 固定。短长圆每弧步数相同且 \(q=t/(2\lambda_j),p\) 都是偶整数。可把切割平移至任意给定中心，重复平移保留嵌入格。每弧的三个带和保护带都留有严格余量。因此 (B4) 给
\[
 I_{P_t}(B_j(c):Y\mid C_j(c))
       \le D_j:=2x_j^A\lambda_j H_t/t+e^{-c_0x_j^2}/p.             \tag{B8}
\]

## 2　端片逐层换回真带

令 \(\eta_j\) 是允许中心 \(c\) 上 \(I_{P_t}(B_j(c):A\mid C_j(c))\) 的上确界。\(A\) 可取顶层距 \(c\) 至少 \(r_j\) 的全部场及与中心读锥不重叠的独立随机输入。实际只需这些外部场。取时间 \(c\pm a_j\) 的两张原片为 \(Z_N\)。由完整 Gauss 的原场 Markov 分割，给定这两片后内外独立。\(B_j,C_j\) 的读锥和随机输入在内，故该上确界至多为相应的 \(I(B_j:Z_N\mid C_j)\) 的上确界。

令 \(Z_k^\pm=B_k(c\pm a_j)\)，\(Z_k=(Z_k^+,Z_k^-)\)，\(j\le k\le N\)。逐次用链式法则
\[
 I(B_j:Z_N\mid C_j)\le I(B_j:Z_j\mid C_j)
       +\sum_{k=j+1}^N I(B_j:Z_k\mid C_j,Z_{k-1}).
\]
右边每个和项至多 \(2\eta_k\)。把两端依次展开，保留本端 \(Z_{k-1}^\pm\) 在条件里，其余条件全部挪到与本端比较的变量一侧，例如
\[
 I(B_j:Z_k^-\mid C_j,Z_{k-1},Z_k^+)
 \le I(Z_k^-:B_j,C_j,Z_{k-1}^+,Z_k^+\mid Z_{k-1}^-).
\]
右边另一侧的全部顶层读锥都在距负端 \(>r_k\) 外，因为 \(r_k\le r_j/5\)，各带读锥半宽 \(o(r_j)\)。两组核随机输入互异。该端中心为第 \(j\) 层格点，亦为第 \(k-1\) 层格点。于是
\[
          \eta_j\le D_j+2\sum_{k>j}\eta_k,\qquad
       \sum_{j>m}\eta_j\le\sum_{j>m}3^{j-m-1}D_j .                \tag{B9}
\]
没有在短圆上把粗层当成 Markov 场。

## 3　吸收未知热熵

在短圆用同一链式不等式，记 \(X=X_N|_{t/4}\) 为完整空间片，
\[
 \begin{split}
 I_{P_t}(B_N(0):X)&\le I_{P_t}(B_m(0):X)+\sum_{j>m}\eta_j,\\
 I_{P_t}(B_m(0):X)&\le C (R d_m)^3 x_{m+1}^{300}\log(2+b_m).
 \end{split}                                                       \tag{B10}
\]
若 \(m<N\)，由原输出的独立噪声条件密度上界对概率 Haar 得到第二行，见 [P2](../physical-rg83/THEOREM.md)。若 \(m=N\)，用顶层单片的单边密度上界。由[真实四分之一时距](../physical-cone83/ENTROPY.md)，\(H_t\le 2 I_{P_t}(B_N(0):X)-S(t)\)。因此只需
\[
          \frac4t\sum_{j>m}3^{j-m-1}x_j^A\lambda_j\le\tfrac12 ,    \tag{B11}
\]
便可把 (B9) 里未知的 \(H_t\) 全部吸收。对任意固定 \(\tau>0\)，\(t\ge\tau\) 时只须将 \(m\) 的常数下端取得足够大，因 \(d_{\lfloor j/2\rfloor}\) 快于任意指数，且多项式界在所有合格 \(R\) 上一致。另一项 \(\sum 3^{j-m-1}e^{-c_0 x_j^2}\) 一致有界。由此
\[
 H_t\le C (R d_m)^3 x_{m+1}^{300}\log(2+b_m)+C.                   \tag{B12}
\]

取 \(K>1\)，依 \(R\) 取满足各要求的首个 \(m\)。\(b_m=O_{K,\tau,v}(1+\log(2R)^{1/K})\)，\(d_m=R^{o(1)}\)。如 \(v\le N<m\)，直接对第 \(N\) 层用 (B10) 的薄片估计。对任意固定 \(\tau>0\) 先选 \(v\) 使 \(4/d_v\le\tau\)。当 \(N\ge v\) 先用该整格周期，再由 \(H_u\) 对正实 \(u\) 递减推广到所有 \(u\ge\tau\)。若 \(N<v\)，对一个时间格步的热谱用单边迹类光滑度单独处理，完整证明见 [AREA §4](AREA.md)。因此 (B7) 一旦成立，就有
\[
        0\le J_R(u)\le S(u)\le H_u
          \le C_{\tau,\epsilon} R^{3+\epsilon}
              \qquad(\tau\le u\le R,\ N\ge v).                   \tag{B13}
\]
首个上界只用 \(S(2R-u)\le S(R)\)。这统一地涉及真正的短周期，仍不足以在 \(u\asymp\log R\) 处取得 \(R^{3-\delta}\) 上端。
